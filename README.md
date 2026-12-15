# stratum

A multi-layer geoscience workbench in Rust: pull live earth-observation data,
overlay it with bundled catalogues, run thermodynamic equilibrium paths and
phase-diagram calculations against it, and compile the whole study — figures,
numbers and provenance receipts — into a citable PDF.

stratum is the successor to [palikoi](https://github.com/bnelabs/palikoi),
built after a brutally honest review of that project. The review's core
complaint — *"the app keeps saying 'go to the website for data or maps'"* —
was partly wrong (palikoi does fetch), but the underlying gap was real:
there was no single machine-readable surface where an agent (or a human) can
ask for data, computation and provenance in one call. stratum's answer is a
single binary with an MCP stdio server, a study-graph format, and SHA-256
receipts for every number that ends up in a paper.

## What it does

- **Layers from anywhere, resolved live.** USGS FDSN seismicity, NASA GIBS
  MODIS imagery, SRTM/Terrarium hillshade, NASA EONET open volcano events,
  bundled Smithsonian GVP volcano and Bird (2003) plate-boundary catalogues,
  and — new in v0.3 — **STAC search** (Element 84 Earth Search) plus a
  **cloud-optimized GeoTIFF reader** that pulls only the byte ranges a window
  needs (Sentinel-2 L2A bands, projected UTM and geographic CRSs, tiled and
  strip layouts, DEFLATE and predictor-2 compression, 8/16/32-bit samples).
- **Thermodynamics that come from the literature.** THERMOCALC ds6.36
  endmember data (H18-corrected, as distributed in burnman) embedded in the
  binary, HP2011 Gibbs energies, subregular solution models for feldspar,
  clinopyroxene, olivine, garnet, biotite and melt, and a two-level LP +
  column-generation minimiser that lets melt nucleate on a real melting path.
  Validation anchors against published Al2SiO5, plagioclase-jadeite and
  hydrous-basalt solidus behaviour live in `crates/core/tests`.
  See [docs/CALIBRATION.md](docs/CALIBRATION.md).
- **A study is a document.** A `StudyDoc` JSON lists layers, analyses
  (whole-rock P–T paths, phase diagrams), figures and a paper spec. Running
  it pins every layer, every computation and every figure behind a receipt;
  `stratum verify` re-derives the digests.
- **A paper, not a screenshot.** The study bundle compiles to an A4 journal
  PDF (typst) whose every number is traceable to a receipt: map panels with
  live seismicity over satellite backdrops, phase-amount charts, melting
  curves, and a provenance appendix.
- **Viewers for humans.** A WASM canvas viewer served by an ~80-line static
  server, a native egui window, and a headless software orthographic globe
  renderer. See [docs/VIEWERS.md](docs/VIEWERS.md).
- **An interface for agents.** `stratum mcp` speaks MCP over stdio; the MCP
  tool surface and `stratum verify` expose study state and provenance as
  data. No Python, no Jupyter, no server stack: one static binary.

## Quick start

```
cargo build --release --workspace
./target/release/stratum demo --out out/demo     # 7 layers, 2 analyses, 6 figures, 15 receipts, ~9 min
./target/release/stratum verify out/demo
./target/release/stratum paper out/demo --out out/demo/paper.pdf
./target/release/stratum mcp                     # MCP stdio server
./target/release/stratum stac 14.5 37.5 15.2 38.0 --collection sentinel-2-c1-l2a
./target/release/stratum cog --url <cog.tif> --west 14.5 --south 37.5 --east 15.2 --north 38.0
```

## Repository layout

| crate | role |
|---|---|
| `stratum-core` | thermodynamics (ds6.36/HP2011), solution models, LP + column-generation solver, receipts |
| `stratum-data` | live sources: USGS, GIBS, EONET, STAC, COG/GeoTIFF + DEFLATE, Terrarium/SRTM hillshade, bundled catalogues |
| `stratum-sim` | study-graph execution, raster pinning, figure dispatch |
| `stratum-viz` | publication SVG charts and map panels, no GUI dependency |
| `stratum-paper` | typst PDF compilation from a study bundle |
| `stratum-view` | software orthographic globe rasterizer |
| `stratum-web` | wasm canvas viewer |
| `stratum-gui` | egui desktop window |
| `stratum-cli` | `demo`, `run`, `verify`, `paper`, `pack`, `globe`, `serve`, `stac`, `cog`, `mcp` |

## Honest limitations

- Melt is ideal-mixing; solid solutions carry only symmetric binary
  subregular W (no asymmetric Redlich–Kister, no ternary terms).
- 34-endmember subset of ds6.36: no amphibole/epidote/Ti–Cr–Mn phases.
- PS1994 water EOS validity ~500–1700 K, ≲5 GPa; liquids suppressed below
  800 K.
- The Smithsonian GVP webservice has been intermittently down (403/HTML), so
  the live volcano feed is NASA EONET; the GVP catalogue is bundled.
- Element 84 Earth Search hosts no DEM collections; the COG reader is
  demonstrated on Sentinel-2 bands (Copernicus GLO-30 COGs use a
  floating-point predictor this reader does not yet undo).
- The GUI has never run on a real GPU machine; it is verified headless.

## License

Apache-2.0.