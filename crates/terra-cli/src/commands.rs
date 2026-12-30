use crate::config::{
    apply_render_cli_overrides, is_cli, resolve_job_config, DemMethod, InitialReliefKind,
    ObjMeshMode, RenderOptionsSpec, SimulationJobConfig,
};
use crate::presets::{
    build_graben_uplift_map, build_ridge_fault_uplift_map, preset_config, PRESET_CATALOG,
};
use clap::ArgMatches;
use rayon::prelude::*;
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::time::Instant;
use terra::delaunay::triangulate;
use terra::io::{
    load_terrain_output_json, save_stats_report_json, save_terrain_output_json, try_write_dem_obj,
    try_write_image, try_write_obj, write_heightmap, HeightmapBitDepth, SimulationStatsReport,
};
use terra::noise::{ErosiveNoise, SdNoise};
use terra::poisson_disc_sampler::PoissonDiscSampler;
use terra::{
    rasterize_barycentric, rasterize_gaussian, render_shaded_terrain, ConstantUplift, DiscUplift,
    FluvialErosion, FlowGraph, NoiseUplift, PiecewiseUplift, Rect, SmoothUplift, TerrainConfig,
    TerrainGenerator, TerrainOutput, Triangle, Uplift, Vec2,
};

pub fn run_generate_or_erode(
    matches: &ArgMatches,
    is_erode: bool,
    quiet: bool,
) -> Result<(), String> {
    if is_erode
        && !is_cli(matches, "input")
        && !is_cli(matches, "fractal")
        && !is_cli(matches, "preset")
        && !is_cli(matches, "config")
    {
        return Err(
            "`terra erode` requires an input terrain source: pass `--input <heightmap.png|tiff>` or `--fractal` (or `--preset` / `--config`)"
                .to_string(),
        );
    }

    let job = resolve_job_config(matches, is_erode)?;

    if is_erode
        && job.initial_heights.kind == InitialReliefKind::Heightmap
        && job.initial_heights.image_path.is_none()
    {
        return Err("`terra erode` heightmap mode requires `--input <path>`".to_string());
    }

    if let Some(save_cfg_path) = matches.get_one::<PathBuf>("save-config") {
        job.save_json(save_cfg_path)?;
        if !quiet {
            println!("Saved configuration to {}", save_cfg_path.display());
        }
    }

    let snapshot_steps = parse_snapshot_steps(matches.get_one::<String>("snapshots"))?;

    // Determine output destinations; default to `output/terrain.png` if no explicit artifact flag was passed
    let explicit_shaded = matches.get_one::<PathBuf>("output").cloned();
    let heightmap_path = matches.get_one::<PathBuf>("heightmap").cloned();
    let obj_path = matches.get_one::<PathBuf>("obj").cloned();
    let graph_json_path = matches.get_one::<PathBuf>("save-graph").cloned();
    let stats_json_path = matches.get_one::<PathBuf>("save-stats").cloned();
    let has_save_config = matches.contains_id("save-config") && is_cli(matches, "save-config");

    let shaded_path = if explicit_shaded.is_none()
        && heightmap_path.is_none()
        && obj_path.is_none()
        && graph_json_path.is_none()
        && stats_json_path.is_none()
        && !has_save_config
    {
        Some(PathBuf::from(if is_erode {
            "output/eroded.png"
        } else {
            "output/terrain.png"
        }))
    } else {
        explicit_shaded
    };

    let (terrain_cfg, uplift) = job.build_terrain_config_and_uplift()?;
    let generator = TerrainGenerator::new(job.seed);

    if !quiet {
        println!(
            "Simulating {:.1}x{:.1} km terrain (min_distance={:.1} m, max_steps={}, dt={:.0} yr, seed={})...",
            terrain_cfg.domain_width * 1e-3,
            terrain_cfg.domain_height * 1e-3,
            terrain_cfg.min_distance,
            terrain_cfg.max_iterations,
            terrain_cfg.dt,
            job.seed
        );
    }

    // Pre-build deterministic sample mesh ONLY if intermediate snapshots were requested
    let snapshot_mesh = if !snapshot_steps.is_empty() {
        let mut sampler = PoissonDiscSampler::with_seed(job.seed as u64);
        let dom = sampler.sample_domain(
            terrain_cfg.domain_width,
            terrain_cfg.domain_height,
            terrain_cfg.min_distance,
            terrain_cfg.poisson_attempts,
            true,
        );
        let tris = triangulate(&dom.points);
        Some((dom.points, tris))
    } else {
        None
    };

    let snap_base_path = shaded_path
        .clone()
        .unwrap_or_else(|| PathBuf::from("output/terrain.png"));
    let mut snapshot_error: Option<String> = None;

    let t0 = Instant::now();
    let output = generator.simulate_with_observer(
        &terrain_cfg,
        uplift.as_ref(),
        |iter_1_based, solver, _stats| {
            if snapshot_error.is_none() && snapshot_steps.contains(&iter_1_based) {
                if let Some((ref pts, ref tris)) = snapshot_mesh {
                    let snap_out = build_snapshot_output(&terrain_cfg, pts, tris, solver);
                    let snap_file = derive_snapshot_path(&snap_base_path, iter_1_based);
                    let dem = build_dem(&snap_out, &job.render, terrain_cfg.min_distance);
                    let bmp = render_shaded_terrain(
                        &snap_out,
                        &dem,
                        job.render.raster_width,
                        job.render.raster_height,
                        &job.render.to_render_config(),
                    );
                    if let Err(e) = try_write_image(&snap_file, &bmp) {
                        snapshot_error = Some(format!(
                            "Failed to write snapshot '{}': {e}",
                            snap_file.display()
                        ));
                    } else if !quiet {
                        println!("  [snapshot iter {iter_1_based}] -> {}", snap_file.display());
                    }
                }
            }
        },
    );
    let sim_elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    if let Some(err) = snapshot_error {
        return Err(err);
    }

    if !quiet {
        println!(
            "Completed {} iterations on {} nodes ({} triangles) in {:.1} ms | elevation: {:.1} m .. {:.1} m",
            output.history.len(),
            output.points.len(),
            output.triangles.len(),
            sim_elapsed_ms,
            output.min_height(),
            output.max_height(),
        );
    }

    if let Some(ref graph_path) = graph_json_path {
        save_terrain_output_json(graph_path, &output)
            .map_err(|e| format!("Failed to save stream graph '{}': {e}", graph_path.display()))?;
        if !quiet {
            println!("Wrote stream graph JSON: {}", graph_path.display());
        }
    }

    if let Some(ref stats_path) = stats_json_path {
        let report = SimulationStatsReport::from_output(&output, sim_elapsed_ms);
        save_stats_report_json(stats_path, &report)
            .map_err(|e| format!("Failed to save stats JSON '{}': {e}", stats_path.display()))?;
        if !quiet {
            println!("Wrote simulation stats JSON: {}", stats_path.display());
        }
    }

    export_visual_artifacts(
        &output,
        &job.render,
        Some(terrain_cfg.min_distance),
        shaded_path.as_deref(),
        heightmap_path.as_deref(),
        obj_path.as_deref(),
        quiet,
    )
}

pub fn run_render(matches: &ArgMatches, quiet: bool) -> Result<(), String> {
    let input_path = matches.get_one::<PathBuf>("input").unwrap();
    let output = load_terrain_output_json(input_path)
        .map_err(|e| format!("Failed to load stream graph '{}': {e}", input_path.display()))?;

    let mut render_opts = RenderOptionsSpec::default();
    apply_render_cli_overrides(matches, &mut render_opts);

    let explicit_shaded = matches.get_one::<PathBuf>("output").cloned();
    let heightmap_path = matches.get_one::<PathBuf>("heightmap").cloned();
    let obj_path = matches.get_one::<PathBuf>("obj").cloned();

    let shaded_path = if explicit_shaded.is_none() && heightmap_path.is_none() && obj_path.is_none()
    {
        Some(PathBuf::from("output/rendered.png"))
    } else {
        explicit_shaded
    };

    export_visual_artifacts(
        &output,
        &render_opts,
        None,
        shaded_path.as_deref(),
        heightmap_path.as_deref(),
        obj_path.as_deref(),
        quiet,
    )
}

pub fn run_uplift(matches: &ArgMatches, quiet: bool) -> Result<(), String> {
    let pattern = matches.get_one::<String>("pattern").unwrap().as_str();
    let width = *matches.get_one::<usize>("width").unwrap();
    let height = *matches.get_one::<usize>("height").unwrap();
    if width == 0 || height == 0 {
        return Err("Image width and height must be >= 1".to_string());
    }
    let seed = *matches.get_one::<i32>("seed").unwrap();
    let scale = *matches.get_one::<f64>("scale").unwrap();
    let octaves = *matches.get_one::<u8>("octaves").unwrap();
    let persistence = *matches.get_one::<f64>("persistence").unwrap();
    let axis = if matches.get_one::<String>("axis").unwrap() == "x" {
        0u8
    } else {
        1u8
    };
    let bands = *matches.get_one::<usize>("bands").unwrap();
    let depth = if matches.get_one::<String>("bit-depth").unwrap() == "8" {
        HeightmapBitDepth::Bit8
    } else {
        HeightmapBitDepth::Bit16
    };
    let out_path = matches.get_one::<PathBuf>("output").unwrap();

    let (values, fixed_range): (Vec<f64>, Option<(f64, f64)>) = match pattern {
        "constant" => (ConstantUplift::new(1.0).generate(width, height), Some((0.0, 1.0))),
        "noise" => (
            NoiseUplift::new(1.0, seed, scale).generate(width, height),
            Some((0.0, 1.0)),
        ),
        "disc" => {
            let r = matches
                .get_one::<f64>("disc-radius")
                .copied()
                .unwrap_or_else(|| 0.36 * (width.min(height) as f64));
            let map = DiscUplift::uniform_disc(
                1.0,
                width as f64 * 0.5,
                height as f64 * 0.5,
                r,
                0.08,
            )
            .generate(width, height);
            (map, Some((0.0, 1.0)))
        }
        "smooth" => (
            SmoothUplift::new(1.0, axis).generate(width, height),
            Some((0.0, 1.0)),
        ),
        "piecewise" => (
            PiecewiseUplift::new(1.0, axis, bands).generate(width, height),
            Some((0.0, 1.0)),
        ),
        "ridge" => (build_ridge_fault_uplift_map(width, height, 1.0), Some((0.0, 1.0))),
        "graben" => (build_graben_uplift_map(width, height, 1.0), Some((0.0, 1.0))),
        "fbm" => {
            let noise = SdNoise::new(seed);
            let mut grid = vec![0.0; width * height];
            grid.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| {
                    for (x, cell) in row.iter_mut().enumerate() {
                        let n = noise.fbm2d(
                            x as f64 * scale,
                            y as f64 * scale,
                            octaves.max(1),
                            2.0,
                            persistence,
                        );
                        *cell = (0.5 + 0.6 * n).clamp(0.0, 1.0);
                    }
                });
            (grid, Some((0.0, 1.0)))
        }
        "ridged" => {
            let noise = SdNoise::new(seed);
            let mut grid = vec![0.0; width * height];
            grid.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| {
                    for (x, cell) in row.iter_mut().enumerate() {
                        let mut sum = 0.0;
                        let mut amp = 1.0;
                        let mut amp_sum = 0.0;
                        let mut freq = 1.0;
                        for _ in 0..octaves.max(1) {
                            let r = 1.0 - noise.get(x as f64 * scale * freq, y as f64 * scale * freq).abs();
                            sum += amp * r * r;
                            amp_sum += amp;
                            amp *= persistence;
                            freq *= 2.0;
                        }
                        *cell = (sum / amp_sum.max(1e-9)).clamp(0.0, 1.0);
                    }
                });
            (grid, Some((0.0, 1.0)))
        }
        "billowy" => {
            let noise = SdNoise::new(seed);
            let mut grid = vec![0.0; width * height];
            grid.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| {
                    for (x, cell) in row.iter_mut().enumerate() {
                        let mut sum = 0.0;
                        let mut amp = 1.0;
                        let mut amp_sum = 0.0;
                        let mut freq = 1.0;
                        for _ in 0..octaves.max(1) {
                            let b = noise.get(x as f64 * scale * freq, y as f64 * scale * freq).abs();
                            sum += amp * b;
                            amp_sum += amp;
                            amp *= persistence;
                            freq *= 2.0;
                        }
                        *cell = (sum / amp_sum.max(1e-9)).clamp(0.0, 1.0);
                    }
                });
            (grid, Some((0.0, 1.0)))
        }
        "erosive" => {
            let noise = ErosiveNoise::new(seed);
            let mut grid = vec![0.0; width * height];
            grid.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| {
                    for (x, cell) in row.iter_mut().enumerate() {
                        *cell = noise.get(x as f64 * scale, y as f64 * scale);
                    }
                });
            (grid, None)
        }
        other => return Err(format!("Unsupported pattern '{other}'")),
    };

    write_heightmap(out_path, width, height, &values, fixed_range, depth)
        .map_err(|e| format!("Failed to write map '{}': {e}", out_path.display()))?;

    if !quiet {
        println!(
            "Wrote {}x{} '{}' map ({:?}) -> {}",
            width,
            height,
            pattern,
            depth,
            out_path.display()
        );
    }

    Ok(())
}

pub fn run_presets(matches: &ArgMatches, quiet: bool) -> Result<(), String> {
    if let Some(name) = matches.get_one::<String>("export") {
        let cfg: SimulationJobConfig =
            preset_config(name).ok_or_else(|| format!("Unknown preset '{name}'"))?;
        if let Some(out_path) = matches.get_one::<PathBuf>("output") {
            cfg.save_json(out_path)?;
            if !quiet {
                println!("Exported preset '{name}' -> {}", out_path.display());
            }
        } else {
            let json = serde_json::to_string_pretty(&cfg)
                .map_err(|e| format!("JSON serialization error: {e}"))?;
            println!("{json}");
        }
        return Ok(());
    }

    println!("Available Cordonnier et al. (2016) simulation presets:\n");
    println!(
        "  {:<17} {:<20} DESCRIPTION",
        "PRESET", "PAPER REFERENCE"
    );
    println!("  {}", "-".repeat(92));
    for p in &PRESET_CATALOG {
        println!("  {:<17} {:<20} {}", p.name, p.paper_ref, p.summary);
    }
    println!("\nExample:");
    println!("  terra generate --preset cordillera --samples 25000 -o output/cordillera.png");
    println!("  terra presets --export canyon -o canyon.json");
    Ok(())
}

fn export_visual_artifacts(
    output: &TerrainOutput,
    render_opts: &RenderOptionsSpec,
    known_min_distance: Option<f64>,
    shaded_path: Option<&Path>,
    heightmap_path: Option<&Path>,
    obj_path: Option<&Path>,
    quiet: bool,
) -> Result<(), String> {
    let rw = render_opts.raster_width.max(2);
    let rh = render_opts.raster_height.max(2);

    let need_dem = shaded_path.is_some()
        || heightmap_path.is_some()
        || (obj_path.is_some() && render_opts.obj_mode == ObjMeshMode::Dem);

    let approx_spacing = known_min_distance.unwrap_or_else(|| {
        let n = output.points.len().max(1) as f64;
        ((output.domain_width * output.domain_height) / n).sqrt()
    });

    let dem = if need_dem {
        Some(build_dem(output, render_opts, approx_spacing))
    } else {
        None
    };

    if let Some(path) = shaded_path {
        let dem_ref = dem.as_ref().unwrap();
        let bmp = render_shaded_terrain(output, dem_ref, rw, rh, &render_opts.to_render_config());
        try_write_image(path, &bmp)
            .map_err(|e| format!("Failed to write shaded PNG '{}': {e}", path.display()))?;
        if !quiet {
            println!("Wrote shaded relief PNG ({rw}x{rh}): {}", path.display());
        }
    }

    if let Some(path) = heightmap_path {
        let dem_ref = dem.as_ref().unwrap();
        let range = render_opts
            .max_elevation_override
            .map(|max_h| (output.min_height().min(0.0), max_h));
        write_heightmap(path, rw, rh, dem_ref, range, render_opts.bit_depth())
            .map_err(|e| format!("Failed to write heightmap '{}': {e}", path.display()))?;
        if !quiet {
            println!(
                "Wrote {:?} DEM heightmap ({rw}x{rh}): {}",
                render_opts.bit_depth(),
                path.display()
            );
        }
    }

    if let Some(path) = obj_path {
        match render_opts.obj_mode {
            ObjMeshMode::Delaunay => {
                try_write_obj(path, &output.points, &output.heights, &output.triangles)
                    .map_err(|e| format!("Failed to write Delaunay OBJ '{}': {e}", path.display()))?;
                if !quiet {
                    println!(
                        "Wrote Delaunay 3D mesh OBJ ({} verts, {} faces): {}",
                        output.points.len(),
                        output.triangles.len(),
                        path.display()
                    );
                }
            }
            ObjMeshMode::Dem => {
                let dem_ref = dem.as_ref().unwrap();
                try_write_dem_obj(
                    path,
                    dem_ref,
                    rw,
                    rh,
                    output.domain_width,
                    output.domain_height,
                )
                .map_err(|e| format!("Failed to write DEM grid OBJ '{}': {e}", path.display()))?;
                if !quiet {
                    println!("Wrote regular DEM grid OBJ ({rw}x{rh}): {}", path.display());
                }
            }
        }
    }

    Ok(())
}

fn build_dem(
    output: &TerrainOutput,
    render_opts: &RenderOptionsSpec,
    approx_spacing: f64,
) -> Vec<f64> {
    let rw = render_opts.raster_width.max(2);
    let rh = render_opts.raster_height.max(2);

    match render_opts.dem_method {
        DemMethod::Barycentric => rasterize_barycentric(
            &output.points,
            &output.triangles,
            &output.heights,
            output.domain_width,
            output.domain_height,
            rw,
            rh,
        ),
        DemMethod::Gaussian => {
            let sigma = render_opts
                .gaussian_sigma
                .unwrap_or(approx_spacing * 0.85);
            rasterize_gaussian(
                &output.points,
                &output.heights,
                sigma,
                output.domain_width,
                output.domain_height,
                rw,
                rh,
            )
        }
    }
}

fn build_snapshot_output(
    config: &TerrainConfig,
    points: &[Vec2],
    triangles: &[Triangle],
    solver: &FluvialErosion,
) -> TerrainOutput {
    let mut fg = FlowGraph::from_mesh(
        points,
        triangles,
        solver.heights().to_vec(),
        Rect::new(0.0, 0.0, config.domain_width, config.domain_height),
        Some(solver.flow_graph().is_external.clone()),
    );
    fg.enable_lake_overflow = config.enable_lake_overflow;
    fg.routing = config.routing;
    fg.update();

    TerrainOutput {
        domain_width: config.domain_width,
        domain_height: config.domain_height,
        points: points.to_vec(),
        triangles: triangles.to_vec(),
        heights: solver.heights().to_vec(),
        drainage_areas: fg.drainage_areas,
        cell_areas: fg.cell_areas,
        lake_water_level: fg.lake_water_level,
        flow: fg.flow,
        base_flow: fg.base_flow,
        is_external: fg.is_external,
        history: Vec::new(),
    }
}

fn parse_snapshot_steps(raw: Option<&String>) -> Result<HashSet<usize>, String> {
    let mut steps = HashSet::new();
    let Some(s) = raw else {
        return Ok(steps);
    };
    for part in s.split(',') {
        let trimmed = part.trim();
        if trimmed.is_empty() {
            continue;
        }
        let step: usize = trimmed
            .parse()
            .map_err(|_| format!("Invalid snapshot step '{trimmed}' in --snapshots '{s}'"))?;
        if step == 0 {
            return Err("Snapshot step numbers are 1-based and must be >= 1".to_string());
        }
        steps.insert(step);
    }
    Ok(steps)
}

fn derive_snapshot_path(base: &Path, iter_1_based: usize) -> PathBuf {
    let stem = base
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("terrain");
    let ext = base
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("png");
    let filename = format!("{stem}_iter_{iter_1_based:04}.{ext}");
    match base.parent() {
        Some(p) if !p.as_os_str().is_empty() => p.join(filename),
        _ => PathBuf::from(filename),
    }
}
