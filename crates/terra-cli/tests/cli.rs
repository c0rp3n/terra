use std::fs;
use std::path::PathBuf;
use std::process::Command;
use terra::io::{
    load_terrain_output_json, read_normalized_grid, GlacialStatsReport, SimulationStatsReport,
};

const TERRA_BIN: &str = env!("CARGO_BIN_EXE_terra");

fn temp_test_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "terra_cli_test_{}_{}",
        name,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("failed to create temp test directory");
    dir
}

#[test]
fn cli_presets_list_export_and_config_override_precedence() {
    let dir = temp_test_dir("presets_config");

    // 1. `terra presets` lists all built-in paper profiles
    let list_out = Command::new(TERRA_BIN)
        .arg("presets")
        .output()
        .expect("failed to execute terra presets");
    assert!(list_out.status.success());
    let stdout = String::from_utf8_lossy(&list_out.stdout);
    assert!(stdout.contains("cordillera"));
    assert!(stdout.contains("canyon"));
    assert!(stdout.contains("noise3d-cliffs"));

    // 2. Export `canyon` preset to JSON config
    let cfg_path = dir.join("canyon.json");
    let exp_out = Command::new(TERRA_BIN)
        .args(["presets", "--export", "canyon", "-o"])
        .arg(&cfg_path)
        .output()
        .expect("failed to export preset");
    assert!(exp_out.status.success());
    assert!(cfg_path.exists());

    // 3. Run `generate --config canyon.json` overriding `--samples`, `--iterations`, and `-j 2`
    let shaded_path = dir.join("canyon_override.png");
    let stats_path = dir.join("canyon_stats.json");
    let saved_cfg_path = dir.join("resolved_canyon.json");
    let gen_out = Command::new(TERRA_BIN)
        .args([
            "-j",
            "2",
            "generate",
            "--config",
        ])
        .arg(&cfg_path)
        .args([
            "--samples",
            "1200",
            "--iterations",
            "6",
            "--raster-size",
            "64",
            "--save-config",
        ])
        .arg(&saved_cfg_path)
        .arg("-o")
        .arg(&shaded_path)
        .arg("--save-stats")
        .arg(&stats_path)
        .output()
        .expect("failed to run generate with --config");
    assert!(
        gen_out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&gen_out.stderr)
    );
    assert!(shaded_path.exists());
    assert!(saved_cfg_path.exists());

    let stats_bytes = fs::read(&stats_path).unwrap();
    let report: SimulationStatsReport = serde_json::from_slice(&stats_bytes).unwrap();
    assert_eq!(report.iterations_executed, 6);
    assert!(
        (1_050..=1_350).contains(&report.node_count),
        "Expected ~1,200 nodes from --samples 1200, got {}",
        report.node_count
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_full_pipeline_uplift_generate_erode_and_render_roundtrip() {
    let dir = temp_test_dir("full_pipeline");

    // 1. `terra uplift`: synthesize a 16-bit TIFF ridge uplift map
    let uplift_tif = dir.join("ridge_uplift.tiff");
    let up_res = Command::new(TERRA_BIN)
        .args([
            "-q",
            "uplift",
            "--pattern",
            "ridge",
            "--width",
            "128",
            "--height",
            "128",
            "--bit-depth",
            "16",
            "-o",
        ])
        .arg(&uplift_tif)
        .output()
        .expect("failed to run terra uplift");
    assert!(
        up_res.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&up_res.stderr)
    );
    let (uw, uh, ugrid) = read_normalized_grid(&uplift_tif).unwrap();
    assert_eq!((uw, uh), (128, 128));
    assert!(ugrid.iter().any(|&v| v > 0.9));

    // 2. `terra generate`: load 16-bit TIFF uplift, save snapshots, 16-bit PNG DEM, Delaunay OBJ, graph JSON, stats JSON
    let shaded_png = dir.join("gen_shaded.png");
    let dem_png = dir.join("gen_dem16.png");
    let delaunay_obj = dir.join("gen_delaunay.obj");
    let graph_json = dir.join("gen_graph.json");
    let stats_json = dir.join("gen_stats.json");

    let gen_res = Command::new(TERRA_BIN)
        .args([
            "-j",
            "4",
            "generate",
            "--size-km",
            "30",
            "--samples",
            "1400",
            "--uplift-image",
        ])
        .arg(&uplift_tif)
        .args([
            "--uplift-rate",
            "0.0005",
            "--target-height",
            "2100",
            "--thermal",
            "noise3d",
            "--iterations",
            "6",
            "--snapshots",
            "2,6",
            "--raster-size",
            "72",
            "--bit-depth",
            "16",
            "-o",
        ])
        .arg(&shaded_png)
        .arg("--heightmap")
        .arg(&dem_png)
        .arg("--obj")
        .arg(&delaunay_obj)
        .arg("--save-graph")
        .arg(&graph_json)
        .arg("--save-stats")
        .arg(&stats_json)
        .output()
        .expect("failed to run terra generate");
    assert!(
        gen_res.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&gen_res.stderr)
    );

    assert!(shaded_png.exists());
    assert!(dem_png.exists());
    assert!(delaunay_obj.exists());
    assert!(graph_json.exists());
    assert!(stats_json.exists());
    assert!(dir.join("gen_shaded_iter_0002.png").exists());
    assert!(dir.join("gen_shaded_iter_0006.png").exists());

    let loaded_graph = load_terrain_output_json(&graph_json).unwrap();
    assert_eq!(loaded_graph.domain_width, 30_000.0);
    assert!(loaded_graph.max_height() > 100.0);

    // 3. `terra erode`: erode the exported 16-bit PNG heightmap and output an 8-bit TIFF DEM
    let eroded_png = dir.join("eroded_shaded.png");
    let eroded_tif = dir.join("eroded_dem8.tif");
    let erode_res = Command::new(TERRA_BIN)
        .args(["erode", "--input"])
        .arg(&dem_png)
        .args([
            "--elevation-scale",
            "1800",
            "--samples",
            "1100",
            "--iterations",
            "5",
            "--raster-size",
            "64",
            "--bit-depth",
            "8",
            "-o",
        ])
        .arg(&eroded_png)
        .arg("--heightmap")
        .arg(&eroded_tif)
        .output()
        .expect("failed to run terra erode");
    assert!(
        erode_res.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&erode_res.stderr)
    );
    assert!(eroded_png.exists());
    assert!(eroded_tif.exists());

    // 4. `terra render`: re-render `graph_json` with Gaussian DEM + Alpine style + regular DEM grid OBJ
    let rerender_png = dir.join("rerender_gaussian.png");
    let dem_grid_obj = dir.join("dem_grid.obj");
    let render_res = Command::new(TERRA_BIN)
        .args(["render", "--input"])
        .arg(&graph_json)
        .args([
            "--dem-method",
            "gaussian",
            "--gaussian-sigma",
            "800",
            "--style",
            "alpine",
            "--no-sea-border",
            "--raster-size",
            "48",
            "--obj-mode",
            "dem",
            "-o",
        ])
        .arg(&rerender_png)
        .arg("--obj")
        .arg(&dem_grid_obj)
        .output()
        .expect("failed to run terra render");
    assert!(
        render_res.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&render_res.stderr)
    );
    assert!(rerender_png.exists());
    let obj_text = fs::read_to_string(&dem_grid_obj).unwrap();
    assert!(obj_text.lines().filter(|l| l.starts_with("v ")).count() == 48 * 48);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_jobs_flag_preserves_byte_exact_determinism_and_validates_errors() {
    let dir = temp_test_dir("determinism_and_errors");

    let run_with_jobs = |jobs: &str| -> (Vec<u8>, Vec<u8>) {
        let png = dir.join(format!("shaded_j{jobs}.png"));
        let dem = dir.join(format!("dem_j{jobs}.png"));
        let out = Command::new(TERRA_BIN)
            .args([
                "-q",
                "-j",
                jobs,
                "generate",
                "--preset",
                "graben",
                "--samples",
                "2200",
                "--iterations",
                "12",
                "--raster-size",
                "96",
                "-o",
            ])
            .arg(&png)
            .arg("--heightmap")
            .arg(&dem)
            .output()
            .expect("failed to run terra generate");
        assert!(out.status.success());
        (fs::read(&png).unwrap(), fs::read(&dem).unwrap())
    };

    let (png_j1, dem_j1) = run_with_jobs("1");
    let (png_j4, dem_j4) = run_with_jobs("4");
    assert_eq!(png_j1, png_j4, "Shaded PNG bytes differed between -j 1 and -j 4");
    assert_eq!(dem_j1, dem_j4, "16-bit DEM PNG bytes differed between -j 1 and -j 4");

    // Invalid `-j 0` and missing `erode` input must return non-zero exit codes cleanly
    let bad_jobs = Command::new(TERRA_BIN)
        .args(["-j", "0", "presets"])
        .output()
        .unwrap();
    assert!(!bad_jobs.status.success());
    assert!(String::from_utf8_lossy(&bad_jobs.stderr).contains("--jobs"));

    let bad_erode = Command::new(TERRA_BIN).arg("erode").output().unwrap();
    assert!(!bad_erode.status.success());
    assert!(String::from_utf8_lossy(&bad_erode.stderr).contains("error:"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_glacial_pipeline_presets_exports_and_parallel_determinism() {
    let dir = temp_test_dir("glacial_pipeline");

    // 1. `terra glacial --list-presets` & `terra presets --export glacial-cycle`
    let list_out = Command::new(TERRA_BIN)
        .args(["glacial", "--list-presets"])
        .output()
        .expect("failed to run terra glacial --list-presets");
    assert!(list_out.status.success());
    let list_stdout = String::from_utf8_lossy(&list_out.stdout);
    assert!(list_stdout.contains("alpine-valley"));
    assert!(list_stdout.contains("piedmont"));
    assert!(list_stdout.contains("glacial-cycle"));

    let exported_cfg = dir.join("glacial_cycle.json");
    let exp_out = Command::new(TERRA_BIN)
        .args(["presets", "--export", "glacial-cycle", "-o"])
        .arg(&exported_cfg)
        .output()
        .expect("failed to export glacial-cycle preset");
    assert!(exp_out.status.success());
    assert!(exported_cfg.exists());

    // 2. Chained 2016 -> 2023 workflow: generate a fluvial mountain DEM, then glaciate it with `terra glacial --input`
    let init_dem = dir.join("fluvial_base16.png");
    let gen_res = Command::new(TERRA_BIN)
        .args([
            "-q",
            "generate",
            "--preset",
            "cordillera",
            "--samples",
            "900",
            "--iterations",
            "10",
            "--raster-size",
            "48",
            "--heightmap",
        ])
        .arg(&init_dem)
        .output()
        .expect("failed to generate initial DEM");
    assert!(gen_res.status.success());
    assert!(init_dem.exists());

    let ice_png = dir.join("glaciated_ice.png");
    let bedrock_png = dir.join("glaciated_bedrock.png");
    let eroded_dem = dir.join("glaciated_dem.tiff");
    let ice_map = dir.join("ice_thickness.png");
    let mesh_obj = dir.join("glaciated_mesh.obj");
    let stats_json = dir.join("glacial_stats.json");
    let saved_cfg = dir.join("resolved_glacial.json");

    let glac_res = Command::new(TERRA_BIN)
        .args(["-j", "2", "glacial", "--input"])
        .arg(&init_dem)
        .args([
            "--elevation-scale",
            "2900",
            "--dx",
            "100",
            "--ela",
            "1450",
            "--ice-model",
            "blatter",
            "--blatter-iters",
            "14",
            "--iterations",
            "8",
            "--snapshots",
            "4,8",
            "--raster-size",
            "64",
            "--save-config",
        ])
        .arg(&saved_cfg)
        .arg("-o")
        .arg(&ice_png)
        .arg("--bedrock-output")
        .arg(&bedrock_png)
        .arg("--heightmap")
        .arg(&eroded_dem)
        .arg("--ice-map")
        .arg(&ice_map)
        .arg("--obj")
        .arg(&mesh_obj)
        .arg("--save-stats")
        .arg(&stats_json)
        .output()
        .expect("failed to run terra glacial");
    assert!(
        glac_res.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&glac_res.stderr)
    );

    assert!(ice_png.exists());
    assert!(bedrock_png.exists());
    assert!(eroded_dem.exists());
    assert!(ice_map.exists());
    assert!(mesh_obj.exists());
    assert!(stats_json.exists());
    assert!(saved_cfg.exists());
    assert!(dir.join("glaciated_ice_iter_0004.png").exists());
    assert!(dir.join("glaciated_ice_iter_0008.png").exists());

    // Ice-rendered PNG and ice-free bedrock PNG must differ when active ice is present
    let report: GlacialStatsReport =
        serde_json::from_slice(&fs::read(&stats_json).unwrap()).unwrap();
    assert_eq!(report.nx, 48);
    assert_eq!(report.ny, 48);
    assert_eq!(report.iterations_executed, 8);
    assert!(report.max_ice_thickness > 5.0);
    assert_ne!(fs::read(&ice_png).unwrap(), fs::read(&bedrock_png).unwrap());

    // 3. Byte-exact determinism between `-j 1` and `-j 4` on `terra glacial`
    let run_glacial_jobs = |jobs: &str| -> (Vec<u8>, Vec<u8>) {
        let p_png = dir.join(format!("det_ice_j{jobs}.png"));
        let p_dem = dir.join(format!("det_dem_j{jobs}.png"));
        let out = Command::new(TERRA_BIN)
            .args([
                "-q",
                "-j",
                jobs,
                "glacial",
                "--preset",
                "piedmont",
                "--grid-size",
                "64",
                "--blatter-iters",
                "12",
                "--iterations",
                "6",
                "-o",
            ])
            .arg(&p_png)
            .arg("--heightmap")
            .arg(&p_dem)
            .output()
            .expect("failed to run deterministic glacial job");
        assert!(
            out.status.success(),
            "stderr: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        (fs::read(&p_png).unwrap(), fs::read(&p_dem).unwrap())
    };

    let (g_png1, g_dem1) = run_glacial_jobs("1");
    let (g_png4, g_dem4) = run_glacial_jobs("4");
    assert_eq!(g_png1, g_png4, "Glacial shaded PNG bytes differed between -j 1 and -j 4");
    assert_eq!(g_dem1, g_dem4, "Glacial bedrock DEM bytes differed between -j 1 and -j 4");

    let _ = fs::remove_dir_all(&dir);
}
