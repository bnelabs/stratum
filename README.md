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
  binary, HP2011 Gibbs energies, asymmetric (van-Laar / Redlich–Kister)
  solution models with site-based (Temkin) ideal mixing for feldspar,
  clinopyroxene, olivine, garnet, biotite, epidote and amphibole, a real melt
  activity model (burnman liq_G25w composites), a CoRK CO2 fluid, and a
  two-level LP + column-generation minimiser that lets melt nucleate on a real
  melting path. Validation anchors against published Al2SiO5,
  plagioclase-jadeite, garnet–biotite Kd, decarbonation and hydrous-basalt
  solidus behaviour live in `crates/core/tests`.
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
  server, a native egui window verified on a real GPU (Apple M1 / Metal), and a
  headless software orthographic globe renderer.
  See [docs/VIEWERS.md](docs/VIEWERS.md).
- **An interface for agents.** `stratum mcp` speaks MCP over stdio; the MCP
  tool surface and `stratum verify` expose study state and provenance as
  data. No Python, no Jupyter, no server stack: one static binary.

## Quick start

```
cargo build --release --workspace
./target/release/stratum demo --out out/demo     # 8 layers, 2 analyses, 7 figures, 17 receipts
# wall time is dominated by live-service latency and cache state: ~2.6 min
# measured 2026-12-16; 4.7 min warm-cache on 2026-12-23 (baseline code
# measured 5.0 min the same day, so the workbench is not the variable)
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

- The solver is multi-stable: several self-consistent equilibria coexist at
  one P–T point. Paths record every basin (`basins` in results) and track
  the one nearest the previous point; the AI harness picks by geological
  context, not by lowest objective alone. The inner solver is variational
  (R7, `minimize_mixing`) — the old Boltzmann fixed point double-counted
  the ideal entropy (2T, measured in `docs/CALIBRATION.md` F11).
- The melt activity model is a truncated burnman liq_G25w (9 of 12 endmembers;
  the hm/ek/ti liquids are deferred), which over-stabilises melt by ~11–15
  kJ/mol at basaltic composition and pushes the sustained solidus high.
- H2O and CO2 are separate pure fluid phases; H2O–CO2 mixing is not modelled.
- Cr2O3 and MnO are outside the component basis (rank-deficiency is handled
  for TiO2/CO2, not for Cr/Mn).
- Epidote and amphibole enter as ideal joins: the ig51 ep_H11 / amp_G16 models
  need Fe3+/Na/K/Ti outside the Fe2+ basis stratum carries.
- The Smithsonian GVP webservice has been intermittently down (403/HTML), so
  the live volcano feed is NASA EONET; the GVP catalogue is bundled.
- The decarbonation anchor reproduces the burnman/cork reference within ±50 °C
  but lands ~43 °C low (a calcite/quartz high-temperature EoS discrepancy).
- macos x86_64 is a documented release gap (no rustup on the Mac, no osxcross
  on the server); see [docs/RELEASES.md](docs/RELEASES.md).

## Documentation

- [docs/TUTORIAL.md](docs/TUTORIAL.md) — a worked example from STAC search to
  compiled paper, with the receipt chain explained.
- [docs/VIEWERS.md](docs/VIEWERS.md) — the wasm, native and headless viewers;
  the real-GPU (Apple M1) verification and captures.
- [docs/RELEASES.md](docs/RELEASES.md) — the release matrix, SHA-256 sums and
  the macos x86_64 gap.
- [docs/CALIBRATION.md](docs/CALIBRATION.md) — the thermodynamic models and
  their validation anchors.
- [docs/CITIES.md](docs/CITIES.md) — the 12-city real-world campaign and its flaws.
- [docs/COMPETITORS.md](docs/COMPETITORS.md) — honest comparison with Perple_X,
  THERMOCALC, burnman and MELTS.
- [docs/AI.md](docs/AI.md) — the MCP contract for AI harnesses.

## License

Apache-2.0.