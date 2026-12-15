# Changelog

## Unreleased — T1: raster reader completeness

- **Floating-point predictor (tag 317=3).** The COG reader now undoes the
  libtiff floating-point byte-plane predictor — whole-row prefix accumulation
  followed by plane de-interleaving, mirroring libtiff's `fpAcc` exactly — so
  Copernicus GLO-30 COGs (float32, tiled, DEFLATE, predictor 3) read directly.
  Validated bit-exact against the system libtiff 4.7.0 (the reference
  implementation of the predictor and the library GDAL used to write the COG)
  on a GLO-30 tile over Etna; the reference patch is stored in the test suite.
  (ImageMagick's Q16 pipeline clamps float samples to [0, 1] on import, so it
  cannot serve as ground truth for elevation-scale values; libtiff can.)
  New synthetic-COG test generator: an in-test tiled COG writer (stored-block
  deflate, clipped edge tiles) round-trips float32 + predictor 3 bit-exact
  under both compressed and uncompressed layouts.
- **Copernicus GLO-30 demo layer.** New `cog-dem-glo30` layer reads the AWS
  Open Data GLO-30 tile `Copernicus_DSM_COG_10_N37_00_E014_00_DEM` over HTTPS
  range requests; new `fig-dem` figure plots it under the Etna seismicity.

## v0.3.0

Thermodynamics from the literature, live satellite data over range requests,
and a paper that can defend both.

- **THERMOCALC ds6.36 thermodynamics.** Replaced the hand-swept v0.1/v0.2
  constant table with the 34-endmember ds6.36 subset (H18-corrected, as
  distributed in burnman) embedded in the binary; HP2011 Gibbs energies for
  solids and liquids, PS1994 ideal-gas water. (`stratum-core::thermo`)
- **Real solution models.** Six solution groups (feldspar, clinopyroxene,
  olivine, garnet, biotite, melt) with symmetric subregular binary
  interaction parameters ported from the burnman ig51G25 activity models;
  excess terms enter both the column pseudo-energy and the internal
  chemical potentials. Melt remains ideal-mixing (documented).
- **Column generation.** The LP/chemical-potential fixed point is degenerate
  at the subsolidus vertex; melt now enters when its optimally-mixed column
  has negative reduced cost. The demo hydrous basalt melts from 0 to ~22 wt%
  across 800–1300 °C at 5 kbar with mass-balance residuals ~1e-16.
- **Liquid cutoff at 800 K** (`LIQUID_MIN_T_K`): the liquid EOS is an
  extrapolation far below its calibration window and previously produced a
  spurious ~500 °C melt.
- **Validation suite** (`crates/core/tests/validation.rs`): Al2SiO5
  invariant-region crossings, sil–ky boundary pressure dependence,
  ab–(jd+q) pressure solve, Gibbs monotonicity and entropy/volume sanity,
  hydrous basalt solidus window. Reference values recorded in
  docs/CALIBRATION.md.
- **STAC search.** `stratum stac W S E N` queries any STAC API (default:
  Element 84 Earth Search) and returns items with per-asset hrefs.
- **Cloud-Optimized GeoTIFF reader.** `stratum cog --url ...` reads a window
  of a COG/GeoTIFF over HTTPS range requests: tiled and strip layouts,
  8/16/32-bit samples, signed/unsigned/float, DEFLATE (zlib-wrapped and raw),
  predictor-2 horizontal differencing (sample-width carry), edge-tile strides,
  geographic and UTM-projected geotransforms (Snyder forward projection),
  nodata handling, percentile stretch with sqrt gamma. The new
  `cog-s2-etna` demo layer and `fig-cog` figure put a live Sentinel-2
  backdrop under the Etna seismicity plot.
- **NASA EONET live layer.** Open volcano events fetched at study time
  (the Smithsonian GVP webservice has been returning 403/HTML); the GVP
  Holocene catalogue remains bundled.
- **Demo grows to 7 layers / 6 figures / 15 receipts**, all verified.
- Cleanups: dead scratch probes and debug instrumentation removed; the
  `phase:` figure selectors retargeted to the renamed solution groups;
  warning-free workspace build.

## v0.2.0

- Two-level solution-phase solver with multi-start, damped Boltzmann jumps
  and LP polish; four melt endmembers; recalibrated muscovite/anorthite.
- Terrain hillshade layer (SRTM via OpenTopoData), GIBS MODIS truecolor with
  JPEG decode, `fig-sat` satellite backdrop figure.
- WASM canvas viewer (`stratum serve`), native egui window (`stratum-gui`),
  headless software orthographic globe (`stratum globe`), static bundle pack
  (`stratum pack`).
- Receipts for every layer, analysis, figure and study artifact;
  `stratum verify` re-derives digests.

## v0.1.0

- First vertical slice: bundled catalogues, live USGS/GIBS layers, whole-rock
  equilibrium paths, SVG figures, typst paper, MCP stdio server, receipt
  chain.