<p align="center">
    <img src="info/terra-banner.png">
</p>
<p align="center">
    <strong>An open-source large-scale terrain generation and geomorphological erosion simulation library & CLI in Rust.</strong>
</p>

`terra` implements the coupled tectonic uplift, implicit fluvial stream-power incision, lake overflow pass routing, and thermal talus erosion model of **Cordonnier et al. (2016)** (*Large Scale Terrain Generation from Tectonic Uplift and Fluvial Erosion*, Eurographics 2016), accelerated across multi-core CPUs with `rayon` while maintaining strict thread-count determinism.

## Workspace Architecture

The project is organized as a multi-crate Cargo workspace under `crates/` so independent subsystems compile concurrently:

| Crate | Responsibility |
| :--- | :--- |
| `terra-math` | Scalar math helpers (zero external dependencies) |
| `terra-noise` | Deterministic 2D/3D gradient Perlin, fBm, and erosive noise (zero external dependencies) |
| `terra-types` | Core geometry (`Vec2`, `Vec3`, `Rect`, `Triangle`), `Bitmap`, `HashGrid`, CSR `MeshTopology`, and simulation DTOs |
| `terra-uplift` | Tectonic uplift patterns (`Constant`, `Noise`, `Disc`, `Smooth`, `Piecewise`, `Custom`, `Zero`) and bilinear sampling |
| `terra-mesh` | Seeded Bridson Poisson-disc sampling, Delaunay triangulation, and parallel clipped Voronoi cell areas |
| `terra-hydrology` | Parallel stream-tree routing, $O(N + M \log M)$ lake overflow saddle-pass routing, DFS subtree drainage areas, and `Slope` |
| `terra-hydraulic` | Particle-droplet hydraulic erosion on regular grids and triangle meshes |
| `terra-erosion` | Implicit backward-Euler `StreamPowerEquation`, parallel subtree `FluvialErosion`, and hybrid pull/Dijkstra `ThermalErosion` |
| `terra-sim` | High-level `TerrainGenerator` and `TerrainConfig` simulation orchestrator |
| `terra-render` | Parallel row-band barycentric & Gaussian DEM rasterisers, Lambertian hillshading, and river/lake overlays |
| `terra-io` | 8/16-bit grayscale PNG & TIFF heightmap I/O, Delaunay & DEM-grid Wavefront `.obj` writers, and stream-graph JSON serialization |
| `terra` | Umbrella library facade re-exporting all sub-crates, integration benchmarks, and examples |
| `terra-cli` | Command-line binary (`terra`) providing `generate`, `erode`, `render`, `uplift`, and `presets` subcommands |

## Command-Line Interface (`terra`)

Build and run the `terra` CLI via Cargo:

```bash
cargo build --release --bin terra
```

### Subcommands

- **`terra generate`** — Simulate mountain range formation from procedural or user-painted tectonic uplift maps:
  ```bash
  # Run the Cordonnier (2016) cordillera preset at ~40,000 sample nodes across 8 worker jobs
  terra -j 8 generate --preset cordillera --samples 40000 \
      --raster-size 1024 --style alpine \
      -o output/cordillera.png \
      --heightmap output/cordillera_dem16.tiff \
      --obj output/cordillera.obj \
      --save-graph output/cordillera_graph.json

  # Custom 60x60 km continent driven by a painted 16-bit uplift image with 3D Perlin rock strength
  terra generate --size-km 60 --min-distance 250 \
      --uplift-image my_uplift.png --uplift-rate 0.0005 --target-height 2400 \
      --thermal noise3d --min-angle 8 --max-angle 54 \
      --iterations 220 --snapshots 10,50,220 \
      -o output/custom_range.png
  ```

- **`terra erode`** — Carve realistic river drainage networks, lakes, and stratified canyon walls into an existing heightmap or procedural fractal terrain without tectonic uplift (Paper Sec. 6.4):
  ```bash
  # Erode an existing heightmap with stratified canyon rock bands
  terra erode --input plateau.png --elevation-scale 1400 \
      --samples 30000 --iterations 25 --dt 40000 \
      --thermal stratified --talus-angle 22 --cliff-angle 68 --band-height 150 \
      -o output/canyon_shaded.png --heightmap output/canyon_eroded.png

  # Erode a procedural fBm mountain terrain
  terra erode --fractal --amplitude 1600 --iterations 12 -o output/fractal_eroded.png
  ```

- **`terra render`** — Re-rasterize (`barycentric` or `gaussian` kernel), re-style (`cartographic` or `alpine`), and export a saved stream-graph `.json` to PNG, 8/16-bit DEM PNG/TIFF, or Wavefront `.obj` (`delaunay` or regular `dem` grid) in milliseconds without re-running the solver:
  ```bash
  terra render --input output/cordillera_graph.json \
      --dem-method gaussian --raster-size 2048 --style cartographic \
      -o output/cordillera_gaussian.png --obj output/cordillera_grid.obj --obj-mode dem
  ```

- **`terra uplift`** — Synthesize procedural tectonic uplift or noise maps (`constant`, `noise`, `disc`, `smooth`, `piecewise`, `ridge`, `graben`, `fbm`, `ridged`, `billowy`, `erosive`) as 8-bit or 16-bit PNG/TIFF images:
  ```bash
  terra uplift --pattern ridge --width 1024 --height 1024 --bit-depth 16 -o my_uplift.png
  ```

- **`terra presets`** — List all built-in Cordonnier et al. (2016) presets or export one to a JSON configuration file (`--config`):
  ```bash
  terra presets
  terra presets --export summit-cliffs -o summit_cliffs.json
  terra generate --config summit_cliffs.json --samples 50000 -o output/summit.png
  ```

## Benchmarks & Tests

```bash
cargo test --release
cargo bench --bench erosion
```

## License

[GPLv3](LICENSE.md)

## References
- Guillaume Cordonnier, Jean Braun, Marie-Paule Cani, Bedrich Benes, Éric Galin, Adrien Peytavie, and Éric Guérin. *Large Scale Terrain Generation from Tectonic Uplift and Fluvial Erosion*. Computer Graphics Forum (Proc. EUROGRAPHICS 2016), 35(2), pp. 165–175. `10.1111/cgf.12820` (`hal-01262376`).
- Jean Braun and Sean D. Willett. *A very efficient O(N), implicit and parallel method to solve the stream power equation governing fluvial incision and landscape evolution*. Geomorphology, 180, pp. 170–179, 2013.
