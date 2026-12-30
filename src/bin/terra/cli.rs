use crate::presets::PRESET_NAMES;
use clap::{value_parser, Arg, ArgAction, Command};
use std::path::PathBuf;

pub fn build_cli() -> Command {
    Command::new("terra")
        .version(env!("CARGO_PKG_VERSION"))
        .about("Large-scale tectonic uplift, fluvial stream-power, and thermal erosion simulator (Cordonnier et al. 2016)")
        .subcommand_required(true)
        .arg_required_else_help(true)
        .arg(
            Arg::new("jobs")
                .short('j')
                .long("jobs")
                .global(true)
                .value_name("N")
                .value_parser(value_parser!(usize))
                .help("Number of parallel worker jobs in the Rayon thread pool (default: all logical cores)"),
        )
        .arg(
            Arg::new("quiet")
                .short('q')
                .long("quiet")
                .global(true)
                .action(ArgAction::SetTrue)
                .help("Suppress informational progress and summary output"),
        )
        .subcommand(build_generate_cmd())
        .subcommand(build_erode_cmd())
        .subcommand(build_render_cmd())
        .subcommand(build_uplift_cmd())
        .subcommand(build_presets_cmd())
}

fn build_generate_cmd() -> Command {
    let mut cmd = Command::new("generate")
        .about("Generate terrain via coupled tectonic uplift, implicit stream-power incision, and thermal erosion")
        .arg(
            Arg::new("preset")
                .long("preset")
                .value_name("NAME")
                .value_parser(PRESET_NAMES)
                .help("Initialize parameters from a built-in Cordonnier et al. (2016) preset")
                .help_heading("Presets & Config"),
        )
        .arg(
            Arg::new("config")
                .long("config")
                .value_name("FILE")
                .value_parser(value_parser!(PathBuf))
                .help("Load simulation configuration from a JSON file (CLI flags override file settings)")
                .help_heading("Presets & Config"),
        )
        .arg(
            Arg::new("save-config")
                .long("save-config")
                .value_name("FILE")
                .value_parser(value_parser!(PathBuf))
                .help("Save the resolved simulation configuration to a JSON file")
                .help_heading("Presets & Config"),
        );

    cmd = add_domain_and_detail_args(cmd);
    cmd = add_uplift_args(cmd);
    cmd = add_stream_power_and_hydrology_args(cmd);
    cmd = add_initial_height_args(cmd);
    cmd = add_thermal_args(cmd);
    cmd = add_simulation_export_args(cmd);
    add_render_args(cmd)
}

fn build_erode_cmd() -> Command {
    let mut cmd = Command::new("erode")
        .about("Apply fluvial stream-power and thermal erosion to an existing heightmap or fractal terrain (Paper Sec. 6.4)")
        .arg(
            Arg::new("preset")
                .long("preset")
                .value_name("NAME")
                .value_parser(PRESET_NAMES)
                .help("Initialize parameters from a built-in Cordonnier et al. (2016) preset")
                .help_heading("Presets & Config"),
        )
        .arg(
            Arg::new("config")
                .long("config")
                .value_name("FILE")
                .value_parser(value_parser!(PathBuf))
                .help("Load simulation configuration from a JSON file (CLI flags override file settings)")
                .help_heading("Presets & Config"),
        )
        .arg(
            Arg::new("save-config")
                .long("save-config")
                .value_name("FILE")
                .value_parser(value_parser!(PathBuf))
                .help("Save the resolved simulation configuration to a JSON file")
                .help_heading("Presets & Config"),
        )
        .arg(
            Arg::new("input")
                .long("input")
                .value_name("IMAGE")
                .value_parser(value_parser!(PathBuf))
                .help("Input heightmap image (.png, .tif, .tiff) to erode")
                .help_heading("Input Relief"),
        )
        .arg(
            Arg::new("elevation-scale")
                .long("elevation-scale")
                .value_name("METERS")
                .value_parser(value_parser!(f64))
                .help("Vertical elevation span (meters) mapped to normalized [0, 1] input heightmap pixels (default: 1500.0)")
                .help_heading("Input Relief"),
        )
        .arg(
            Arg::new("elevation-offset")
                .long("elevation-offset")
                .value_name("METERS")
                .value_parser(value_parser!(f64))
                .help("Base elevation offset (meters) added to input heightmap pixels (default: 0.0)")
                .help_heading("Input Relief"),
        )
        .arg(
            Arg::new("fractal")
                .long("fractal")
                .action(ArgAction::SetTrue)
                .help("Initialize from a procedural multi-octave fBm fractal terrain instead of --input (Paper Fig. 14)")
                .help_heading("Input Relief"),
        )
        .arg(
            Arg::new("amplitude")
                .long("amplitude")
                .value_name("METERS")
                .value_parser(value_parser!(f64))
                .help("Peak amplitude in meters when --fractal is active (default: 1600.0)")
                .help_heading("Input Relief"),
        )
        .arg(
            Arg::new("frequency")
                .long("frequency")
                .value_name("PER_M")
                .value_parser(value_parser!(f64))
                .help("Base spatial frequency in 1/meters when --fractal is active (default: 1/14000)")
                .help_heading("Input Relief"),
        )
        .arg(
            Arg::new("octaves")
                .long("octaves")
                .value_name("COUNT")
                .value_parser(value_parser!(u8))
                .help("fBm octave count when --fractal is active (default: 6)")
                .help_heading("Input Relief"),
        )
        .arg(
            Arg::new("persistence")
                .long("persistence")
                .value_name("FLOAT")
                .value_parser(value_parser!(f64))
                .help("fBm amplitude persistence when --fractal is active (default: 0.55)")
                .help_heading("Input Relief"),
        );

    cmd = add_domain_and_detail_args(cmd);
    cmd = add_uplift_args(cmd);
    cmd = add_stream_power_and_hydrology_args(cmd);
    cmd = add_thermal_args(cmd);
    cmd = add_simulation_export_args(cmd);
    add_render_args(cmd)
}

fn build_render_cmd() -> Command {
    let cmd = Command::new("render")
        .about("Rasterize, hillshade, and export a saved stream-graph JSON without re-running the erosion solver")
        .arg(
            Arg::new("input")
                .long("input")
                .required(true)
                .value_name("GRAPH_JSON")
                .value_parser(value_parser!(PathBuf))
                .help("Path to a stream-graph JSON file saved via `terra generate --save-graph`"),
        );

    add_render_args(cmd)
}

fn build_uplift_cmd() -> Command {
    Command::new("uplift")
        .about("Generate and export procedural tectonic uplift or noise maps as 8/16-bit PNG or TIFF images")
        .arg(
            Arg::new("pattern")
                .long("pattern")
                .default_value("noise")
                .value_parser([
                    "constant",
                    "noise",
                    "disc",
                    "smooth",
                    "piecewise",
                    "ridge",
                    "graben",
                    "fbm",
                    "ridged",
                    "billowy",
                    "erosive",
                ])
                .help("Procedural uplift or noise pattern to synthesize"),
        )
        .arg(
            Arg::new("width")
                .long("width")
                .default_value("512")
                .value_name("PX")
                .value_parser(value_parser!(usize))
                .help("Output image width in pixels"),
        )
        .arg(
            Arg::new("height")
                .long("height")
                .default_value("512")
                .value_name("PX")
                .value_parser(value_parser!(usize))
                .help("Output image height in pixels"),
        )
        .arg(
            Arg::new("seed")
                .long("seed")
                .default_value("2016")
                .value_name("INT")
                .value_parser(value_parser!(i32))
                .help("Deterministic PRNG / Perlin seed"),
        )
        .arg(
            Arg::new("scale")
                .long("scale")
                .default_value("0.008")
                .value_name("FLOAT")
                .value_parser(value_parser!(f64))
                .help("Spatial frequency per pixel for noise patterns"),
        )
        .arg(
            Arg::new("octaves")
                .long("octaves")
                .default_value("5")
                .value_name("COUNT")
                .value_parser(value_parser!(u8))
                .help("Number of octaves for fbm/ridged/billowy noise patterns"),
        )
        .arg(
            Arg::new("persistence")
                .long("persistence")
                .default_value("0.5")
                .value_name("FLOAT")
                .value_parser(value_parser!(f64))
                .help("Amplitude persistence across octaves"),
        )
        .arg(
            Arg::new("disc-radius")
                .long("disc-radius")
                .value_name("PX")
                .value_parser(value_parser!(f64))
                .help("Disc radius in pixels for --pattern disc (default: 0.36 * min(width, height))"),
        )
        .arg(
            Arg::new("axis")
                .long("axis")
                .default_value("y")
                .value_parser(["x", "y"])
                .help("Gradient axis for smooth and piecewise uplift patterns"),
        )
        .arg(
            Arg::new("bands")
                .long("bands")
                .default_value("5")
                .value_name("COUNT")
                .value_parser(value_parser!(usize))
                .help("Step band count for --pattern piecewise"),
        )
        .arg(
            Arg::new("bit-depth")
                .long("bit-depth")
                .default_value("16")
                .value_parser(["8", "16"])
                .help("Grayscale output bit depth (8 or 16)"),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .required(true)
                .value_name("IMAGE")
                .value_parser(value_parser!(PathBuf))
                .help("Output image file path (.png, .tif, or .tiff)"),
        )
}

fn build_presets_cmd() -> Command {
    Command::new("presets")
        .about("List built-in Cordonnier et al. (2016) simulation presets or export one to JSON")
        .arg(
            Arg::new("export")
                .long("export")
                .value_name("PRESET")
                .value_parser(PRESET_NAMES)
                .help("Export the named preset's full JSON configuration"),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .value_name("FILE")
                .value_parser(value_parser!(PathBuf))
                .help("Write exported JSON preset to FILE instead of stdout"),
        )
}

fn add_domain_and_detail_args(cmd: Command) -> Command {
    cmd.arg(
        Arg::new("width")
            .long("width")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Physical domain width in meters (Paper default: 50000.0)")
            .help_heading("Domain & Mesh Detail"),
    )
    .arg(
        Arg::new("height")
            .long("height")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Physical domain height in meters (Paper default: 50000.0)")
            .help_heading("Domain & Mesh Detail"),
    )
    .arg(
        Arg::new("size-km")
            .long("size-km")
            .value_name("KM")
            .value_parser(value_parser!(f64))
            .conflicts_with_all(["width", "height"])
            .help("Square domain side length in kilometers (shorthand setting both --width and --height)")
            .help_heading("Domain & Mesh Detail"),
    )
    .arg(
        Arg::new("min-distance")
            .long("min-distance")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .conflicts_with("samples")
            .help("Minimum Poisson-disc node spacing in meters (default: 400.0)")
            .help_heading("Domain & Mesh Detail"),
    )
    .arg(
        Arg::new("samples")
            .long("samples")
            .value_name("COUNT")
            .value_parser(value_parser!(usize))
            .help("Target number of mesh sample nodes N (auto-computes --min-distance, e.g. 10000, 40000, 160000)")
            .help_heading("Domain & Mesh Detail"),
    )
    .arg(
        Arg::new("poisson-attempts")
            .long("poisson-attempts")
            .value_name("K")
            .value_parser(value_parser!(usize))
            .help("Bridson Poisson-disc candidate attempts per active point (default: 30)")
            .help_heading("Domain & Mesh Detail"),
    )
    .arg(
        Arg::new("seed")
            .long("seed")
            .value_name("INT")
            .value_parser(value_parser!(i32))
            .help("Deterministic simulation seed (default: 2016)")
            .help_heading("Domain & Mesh Detail"),
    )
}

fn add_uplift_args(cmd: Command) -> Command {
    cmd.arg(
        Arg::new("uplift")
            .long("uplift")
            .value_name("PATTERN")
            .value_parser([
                "constant",
                "noise",
                "disc",
                "smooth",
                "piecewise",
                "ridge",
                "graben",
                "zero",
            ])
            .help("Procedural tectonic uplift distribution (default: noise for generate, zero for erode)")
            .help_heading("Tectonic Uplift"),
    )
    .arg(
        Arg::new("uplift-image")
            .long("uplift-image")
            .value_name("IMAGE")
            .value_parser(value_parser!(PathBuf))
            .help("Load painted uplift map (.png, .tif, .tiff) scaled into [0, --uplift-rate]")
            .help_heading("Tectonic Uplift"),
    )
    .arg(
        Arg::new("uplift-rate")
            .long("uplift-rate")
            .value_name("M_PER_YR")
            .value_parser(value_parser!(f64))
            .help("Peak tectonic uplift rate U in meters/year (Paper default: 5.0e-4)")
            .help_heading("Tectonic Uplift"),
    )
    .arg(
        Arg::new("uplift-map-size")
            .long("uplift-map-size")
            .value_name("SIZE")
            .help("Resolution of procedural uplift grid (`N` or `WxH`, default: 512x512)")
            .help_heading("Tectonic Uplift"),
    )
    .arg(
        Arg::new("uplift-scale")
            .long("uplift-scale")
            .value_name("FLOAT")
            .value_parser(value_parser!(f64))
            .help("Perlin frequency scale for --uplift noise (default: 0.008)")
            .help_heading("Tectonic Uplift"),
    )
    .arg(
        Arg::new("disc-radius")
            .long("disc-radius")
            .value_name("PX")
            .value_parser(value_parser!(f64))
            .help("Disc radius in uplift-map pixels for --uplift disc")
            .help_heading("Tectonic Uplift"),
    )
    .arg(
        Arg::new("uplift-axis")
            .long("uplift-axis")
            .value_name("AXIS")
            .value_parser(["x", "y"])
            .help("Gradient axis for smooth/piecewise uplift (x or y)")
            .help_heading("Tectonic Uplift"),
    )
    .arg(
        Arg::new("bands")
            .long("bands")
            .value_name("COUNT")
            .value_parser(value_parser!(usize))
            .help("Number of stepped uplift bands for --uplift piecewise")
            .help_heading("Tectonic Uplift"),
    )
}

fn add_stream_power_and_hydrology_args(cmd: Command) -> Command {
    cmd.arg(
        Arg::new("k")
            .long("k")
            .value_name("COEFF")
            .value_parser(value_parser!(f64))
            .conflicts_with("target-height")
            .help("Stream-power erodibility coefficient k (Paper default: 5.61e-7 y^-1)")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("target-height")
            .long("target-height")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Auto-calibrate erodibility k from Paper Sec. 6.4 scaling law `h_max = 2.244 * u / k`")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("m")
            .long("m")
            .value_name("EXP")
            .value_parser(value_parser!(f64))
            .help("Drainage area exponent m in stream power law (default: 0.5)")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("n")
            .long("n")
            .value_name("EXP")
            .value_parser(value_parser!(f64))
            .help("Slope exponent n in stream power law (default: 1.0)")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("dt")
            .long("dt")
            .value_name("YEARS")
            .value_parser(value_parser!(f64))
            .help("Implicit time step in years (default: 2.5e5 for generate, 3.5e4 for erode)")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("iterations")
            .short('i')
            .long("iterations")
            .value_name("STEPS")
            .value_parser(value_parser!(usize))
            .help("Maximum number of solver iterations (default: 200 for generate, 15 for erode)")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("convergence")
            .long("convergence")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Early-stop threshold on max |h(t+dt) - h(t)| in meters")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("routing")
            .long("routing")
            .value_name("MODE")
            .value_parser(["steepest", "lowest"])
            .help("Downhill local stream-tree routing rule (default: steepest)")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("no-lake-overflow")
            .long("no-lake-overflow")
            .action(ArgAction::SetTrue)
            .conflicts_with("lake-overflow")
            .help("Disable O(N + M log M) internal lake pass overflow routing")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("lake-overflow")
            .long("lake-overflow")
            .action(ArgAction::SetTrue)
            .help("Explicitly enable internal lake pass overflow routing")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("unpinned-boundary")
            .long("unpinned-boundary")
            .action(ArgAction::SetTrue)
            .conflicts_with("pin-boundary")
            .help("Keep initial perimeter elevations instead of pinning external nodes to 0 m")
            .help_heading("Stream Power & Hydrology"),
    )
    .arg(
        Arg::new("pin-boundary")
            .long("pin-boundary")
            .action(ArgAction::SetTrue)
            .help("Pin external perimeter river-mouth nodes to sea level 0 m")
            .help_heading("Stream Power & Hydrology"),
    )
}

fn add_initial_height_args(cmd: Command) -> Command {
    cmd.arg(
        Arg::new("init")
            .long("init")
            .value_name("MODE")
            .value_parser(["zero", "fractal", "heightmap", "canyon"])
            .help("Initial elevation surface prior to iteration 0 (default: zero)")
            .help_heading("Initial Relief"),
    )
    .arg(
        Arg::new("init-image")
            .long("init-image")
            .value_name("IMAGE")
            .value_parser(value_parser!(PathBuf))
            .help("Initial heightmap image (.png, .tif, .tiff) when --init heightmap is selected")
            .help_heading("Initial Relief"),
    )
    .arg(
        Arg::new("init-amplitude")
            .long("init-amplitude")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Peak initial elevation in meters for fractal or heightmap initial relief")
            .help_heading("Initial Relief"),
    )
    .arg(
        Arg::new("init-frequency")
            .long("init-frequency")
            .value_name("PER_M")
            .value_parser(value_parser!(f64))
            .help("Base spatial frequency in 1/meters for --init fractal")
            .help_heading("Initial Relief"),
    )
    .arg(
        Arg::new("init-octaves")
            .long("init-octaves")
            .value_name("COUNT")
            .value_parser(value_parser!(u8))
            .help("fBm octave count for --init fractal")
            .help_heading("Initial Relief"),
    )
    .arg(
        Arg::new("init-persistence")
            .long("init-persistence")
            .value_name("FLOAT")
            .value_parser(value_parser!(f64))
            .help("fBm persistence for --init fractal")
            .help_heading("Initial Relief"),
    )
}

fn add_thermal_args(cmd: Command) -> Command {
    cmd.arg(
        Arg::new("thermal")
            .long("thermal")
            .value_name("MODE")
            .value_parser(["uniform", "noise3d", "height", "stratified", "none"])
            .help("Thermal talus slope ceiling mode (default: uniform)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("talus-angle")
            .long("talus-angle")
            .value_name("DEG")
            .value_parser(value_parser!(f64))
            .help("Maximum talus angle in degrees for uniform or stratified talus bands (default: 30.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("min-angle")
            .long("min-angle")
            .value_name("DEG")
            .value_parser(value_parser!(f64))
            .help("Minimum talus angle in degrees for --thermal noise3d (default: 6.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("max-angle")
            .long("max-angle")
            .value_name("DEG")
            .value_parser(value_parser!(f64))
            .help("Maximum cliff angle in degrees for --thermal noise3d (default: 54.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("thermal-freq")
            .long("thermal-freq")
            .value_name("PER_M")
            .value_parser(value_parser!(f64))
            .help("3D Perlin spatial frequency in 1/meters for --thermal noise3d (default: 1/3500)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("thermal-octaves")
            .long("thermal-octaves")
            .value_name("COUNT")
            .value_parser(value_parser!(u8))
            .help("3D Perlin octave count for --thermal noise3d (default: 4)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("thermal-persistence")
            .long("thermal-persistence")
            .value_name("FLOAT")
            .value_parser(value_parser!(f64))
            .help("3D Perlin persistence for --thermal noise3d (default: 0.75)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("low-angle")
            .long("low-angle")
            .value_name("DEG")
            .value_parser(value_parser!(f64))
            .help("Low-elevation talus angle in degrees for --thermal height (default: 18.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("high-angle")
            .long("high-angle")
            .value_name("DEG")
            .value_parser(value_parser!(f64))
            .help("High-elevation summit cliff angle in degrees for --thermal height (default: 62.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("threshold-height")
            .long("threshold-height")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Cliff transition elevation in meters for --thermal height (default: 1100.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("transition-width")
            .long("transition-width")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Smooth transition band thickness in meters for --thermal height (default: 250.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("cliff-angle")
            .long("cliff-angle")
            .value_name("DEG")
            .value_parser(value_parser!(f64))
            .help("Hard-rock cliff angle in degrees for --thermal stratified (default: 68.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("band-height")
            .long("band-height")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Vertical rock stratum period in meters for --thermal stratified (default: 150.0)")
            .help_heading("Thermal Talus Erosion"),
    )
    .arg(
        Arg::new("cliff-fraction")
            .long("cliff-fraction")
            .value_name("FLOAT")
            .value_parser(value_parser!(f64))
            .help("Cliff fraction [0.05, 0.95] per stratum band for --thermal stratified (default: 0.45)")
            .help_heading("Thermal Talus Erosion"),
    )
}

fn add_simulation_export_args(cmd: Command) -> Command {
    cmd.arg(
        Arg::new("save-graph")
            .long("save-graph")
            .value_name("FILE")
            .value_parser(value_parser!(PathBuf))
            .help("Save vector stream graph JSON for instant re-rendering via `terra render`")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("save-stats")
            .long("save-stats")
            .value_name("FILE")
            .value_parser(value_parser!(PathBuf))
            .help("Save run metadata and per-step convergence diagnostics as JSON")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("snapshots")
            .long("snapshots")
            .value_name("STEPS")
            .help("Comma-separated 1-based iteration numbers to snapshot as shaded PNGs (e.g. `1,10,50,200`)")
            .help_heading("Outputs & Rendering"),
    )
}

fn add_render_args(cmd: Command) -> Command {
    cmd.arg(
        Arg::new("output")
            .short('o')
            .long("output")
            .value_name("PNG")
            .value_parser(value_parser!(PathBuf))
            .help("Write shaded relief RGB PNG image")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("heightmap")
            .long("heightmap")
            .value_name("IMAGE")
            .value_parser(value_parser!(PathBuf))
            .help("Write normalized DEM grayscale heightmap (.png, .tif, or .tiff)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("bit-depth")
            .long("bit-depth")
            .value_name("BITS")
            .value_parser(["8", "16"])
            .help("Bit depth for --heightmap output (8 or 16, default: 16)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("obj")
            .long("obj")
            .value_name("OBJ")
            .value_parser(value_parser!(PathBuf))
            .help("Write 3D Wavefront .obj terrain mesh")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("obj-mode")
            .long("obj-mode")
            .value_name("MODE")
            .value_parser(["delaunay", "dem"])
            .help("Mesh topology for --obj export: raw `delaunay` stream graph or regular `dem` grid (default: delaunay)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("raster-size")
            .long("raster-size")
            .value_name("PX")
            .value_parser(value_parser!(usize))
            .conflicts_with_all(["raster-width", "raster-height"])
            .help("Square DEM and shaded image resolution in pixels (default: 512)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("raster-width")
            .long("raster-width")
            .value_name("PX")
            .value_parser(value_parser!(usize))
            .help("DEM and shaded image width in pixels")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("raster-height")
            .long("raster-height")
            .value_name("PX")
            .value_parser(value_parser!(usize))
            .help("DEM and shaded image height in pixels")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("dem-method")
            .long("dem-method")
            .value_name("METHOD")
            .value_parser(["barycentric", "gaussian"])
            .help("DEM surface reconstruction method (Paper Sec. 6.2, default: barycentric)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("gaussian-sigma")
            .long("gaussian-sigma")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Kernel radius sigma in meters for --dem-method gaussian (default: 0.85 * min_distance)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("style")
            .long("style")
            .value_name("PALETTE")
            .value_parser(["cartographic", "alpine"])
            .help("Shaded relief color style (`cartographic` or `alpine`, default: cartographic)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("exaggeration")
            .long("exaggeration")
            .value_name("FLOAT")
            .value_parser(value_parser!(f64))
            .help("Vertical exaggeration factor for hillshading normals (default: 2.2)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("max-elevation")
            .long("max-elevation")
            .value_name("METERS")
            .value_parser(value_parser!(f64))
            .help("Fixed upper elevation ceiling in meters for hypsometric color scaling and heightmaps")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("river-threshold")
            .long("river-threshold")
            .value_name("MULT")
            .value_parser(value_parser!(f64))
            .help("Minimum drainage area (in multiples of mean Voronoi cell area) to draw rivers (default: 10.0)")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("no-rivers")
            .long("no-rivers")
            .action(ArgAction::SetTrue)
            .conflicts_with("rivers")
            .help("Disable river network overlay on shaded relief PNG")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("rivers")
            .long("rivers")
            .action(ArgAction::SetTrue)
            .help("Enable river network overlay on shaded relief PNG")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("no-lakes")
            .long("no-lakes")
            .action(ArgAction::SetTrue)
            .conflicts_with("lakes")
            .help("Disable submerged lake surface overlay on shaded relief PNG")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("lakes")
            .long("lakes")
            .action(ArgAction::SetTrue)
            .help("Enable submerged lake surface overlay on shaded relief PNG")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("no-sea-border")
            .long("no-sea-border")
            .action(ArgAction::SetTrue)
            .conflicts_with("sea-border")
            .help("Disable ocean-blue sea-level border frame on shaded relief PNG")
            .help_heading("Outputs & Rendering"),
    )
    .arg(
        Arg::new("sea-border")
            .long("sea-border")
            .action(ArgAction::SetTrue)
            .help("Enable ocean-blue sea-level border frame on shaded relief PNG")
            .help_heading("Outputs & Rendering"),
    )
}
