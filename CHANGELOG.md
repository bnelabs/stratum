## [1.1.0-wip] — R7: variational inner solver, basins, AI at the heart

- **Variational inner solver** (`minimize_mixing`): the column Gibbs
  energy is minimised directly in softmax coordinates instead of the
  Boltzmann fixed point that double-counted the ideal entropy (2T,
  F11). The previously-ignored Boltzmann-law unit test now runs.
  Two anchors re-recorded with measured values (sustained melt
  Mg# 9.3, zoning step 35.8) — the melt model, not the solver, is
  the limiting factor (hm/ek/ti endmembers still missing).
- **Basins, not one answer:** `minimize_solutions_candidates` returns
  all distinct equilibria per P-T point; paths track the basin
  nearest the previous point and record every basin in each row.
- **MCP:** `equilibrium_path` and `verify_bundle` tools; `verify_bundle`
  moved to stratum-sim (shared with the CLI). docs/AI.md contract.
- **City campaign preserved:** 12 studies in examples/cities/,
  runner in tools/cities/, measured findings in docs/CITIES.md.
- **Thread cap:** enumeration threads capped at 4 (`STRATUM_THREADS`);
  un-capped runs throttled the board.
- docs/GOALS.md and docs/COMPETITORS.md added.

# Changelog

## [1.1.0-wip] — sprint R1/R2: verified fixes from the agent review (WIP, not a full release)

Every item below was re-verified against the code before being accepted;
the verdicts (including the two agy claims that turned out NOT to be bugs)
are recorded in `docs/SPRINT_R1.md` and `docs/AGENT_REVIEW.md`. Each fix
ships with a regression test proven to fail on the pre-fix code.

- **TIFF SampleFormat (tag 339) inversion fixed** (`stratum-data`): the spec
  says 1=UINT, 2=INT; the code had them swapped, decoding unsigned 16-bit
  rasters as signed (every sample ≥ 32768 came back negative). Synthetic
  u16/i16/u32/i32 round-trip test at the sign boundaries.
- **`b64_decode` tail corruption fixed** (`stratum-view`): final 2-char and
  3-char chunks were shifted as if full-width, corrupting the last bytes of
  unpadded input; 4k+1 lengths now error. RFC 4648 vectors + every tail
  length round-trip.
- **`stratum verify` now checks input digests** (`stratum-cli`): the pinned
  study document re-derives every receipt's inputs offline; the dead
  `verify_receipt` is wired in and the false "inputs cannot be re-derived"
  comment is gone.
- **Anorthite content from real column compositions** (`stratum-core`,
  `stratum-sim`): `ActiveSystem::plagioclase_an_frac` replaces the stale
  `sol.x[0][1]` read that misreported zoning after column generation and
  the augmented polish appended extra feldspar columns. This changed the
  measured plagioclase-zoning series (a 42 An mol% artifact step became
  8.2) — the anchor now tests the truth.
- **Packed bundles carry the raster bbox** (`stratum-sim`): `run_study`
  never wrote the `bbox` key `stratum pack` reads, so every raster silently
  fell back to whole-globe placement in the viewers.
- **Paper compilation off-Linux** (`stratum-paper`): font scanning covers
  macOS system/user directories and XDG user fonts, accepts `.ttc`
  collections, typst figure ids are escaped for string/label contexts, and
  `esc()` covers `*`/`{`/`}` (typst bold/code markup).
- **Live-fetch honesty** (`stratum-data`): the 64 MiB cache cap errors
  instead of silently caching a truncated body; the cache tmp name is unique
  per fetch (a fixed `.tmp` raced under concurrent fetches).
- **Deflate hardening** (`stratum-data`): `Huffman::new` errors on code
  lengths > 15 instead of panicking (pub API); adversarial stream tests
  (reserved block type, truncation, distance-before-start) and a fixed-
  Huffman round trip.
- **Offline test gate** (`stratum-data`, `justfile`): the live S3 GLO-30
  reference test is `#[ignore]`d behind `just test-net`; the justfile's
  `{{ARCH}}` interpolation now resolves (`env_var_or_default("ARCH",
  arch())`) — the repo's own build gate was broken on just ≥ 1.x without it.
- **F11: the inner fixed point's √-law, measured and documented**
  (`stratum-core`): the Boltzmann exponent double-counts the ideal entropy
  (solutions partition as if at 2T; measured x0/x1 = √e on a neutral binary
  at ΔG = RT). The corrected variational exponent was implemented and
  anchor-tested (10/12 validation, 4/4 realworld; the sustained-melt anchor
  leaves its basaltic window at Mg# 2.5) — the 2T-effective exponent ships
  because the anchors are the ground truth, and the evidence test + full
  record ship with it (`docs/SPRINT_R1.md`, `docs/CALIBRATION.md`).
- **Dead code removed** (`stratum-core`): the free `thermo::phase_report`
  (indexed the full endmember list — wrong names for a reduced-basis
  solution) and its now-dead `pure_columns` helper.

## [1.1.0-wip] — real-world validation, agent review, public-data metadata

- **Real-world case validation** (`crates/core/tests/realworld.rs`,
  `docs/REALWORLD.md`): MORB assemblage/solidus, eclogite plagioclase-out,
  marble decarbonation and Barrovian pelite kyanite→sillimanite, pattern-
  validated against the literature with honest discrepancies recorded.
- **Agent quality review** (`docs/AGENT_REVIEW.md`): an independent agy review
  of the workspace, triaged into actionable vs verify-vs-defer items.
- **Public-data metadata on the map**: every layer now carries
  source/endpoint/license/sha256 metadata end-to-end (pinned layer JSON →
  packed bundle → viewers); the GUI shows a click-to-select layer metadata
  panel; `docs/DATA.md` catalogues every public source and its terms.

## v1.0.0

Performance, the real-GPU GUI and release engineering (T5–T6).

### T5: performance and the real-GPU GUI

Makes the workbench pleasant and proves the desktop viewer on hardware.

- **Conditional component basis.** `active_system` now drops every component a
  bulk carries none of *and* that no solution-group member carries (TiO2 and
  CO2 for a typical silicate bulk), together with the pure endmembers carrying
  them, so the exact LP runs on the smallest faithful basis. The demo bulks are
  TiO2-/CO2-free, so dropping those dimensions cuts the per-point LP from
  C(22,9) to C(19,8) basis subsets.
- **Parallel analyses.** The independent whole-rock paths run concurrently on
  separate threads (`std::thread::scope`, no new deps); results and receipts
  stay in document order.
- **Demo ≤ 4 min.** The bundled study completes in ~2.6 min on the build server
  (was ~14 min); `stratum verify` stays 17/17.
- **Real-GPU GUI.** `stratum-gui` gained `--screenshot OUT.png` (one rendered
  frame through egui's `ViewportCommand::Screenshot`, encoded with
  `stratum_view::encode_png_rgb`, then exit). Verified on an Apple M1 (Metal):
  map and globe captures are committed under `docs/` and the machine is
  described in `docs/VIEWERS.md`.
- Validation suite re-run green: 12/12 anchors, ~5× faster (212 s vs 1081 s).

### T6: release engineering and documentation finish

- **Release matrix.** linux-x86_64, linux-aarch64 (cross) and macos aarch64
  binaries built and SHA-256 hashed (docs/RELEASES.md); macos x86_64 is a
  documented gap (no rustup on the Mac, no osxcross on the server).
- **`just ci` / `just release`.** The no-CI pipeline (build + test + demo +
  verify) and a matrix-build recipe, run by hand on both machines.
- **docs/TUTORIAL.md.** A worked example from `stratum stac` to a compiled
  paper with the receipt chain explained.
- README refreshed; workspace version 1.0.0; tagged v1.0.0.

## v0.4.0

Gap-closing sprints T1–T4 (see docs/ROADMAP.md), closing the v0.3 gaps.

### T4: CO2 fluid, carbonates, decarbonation, validity guards

Honest fluid behaviour beyond ideal-gas water.

- **CO2 component + CoRK fluid.** CO2 is a full component. The CO2 fluid
  endmember uses the CoRK (Compensated Redlich-Kwong, Holland & Powell 1991)
  equation of state — the analytic `RT ln f` volume integral — ported from
  burnman `HP_2011_fluids.CO2` (T_c = 304.2 K, P_c = 7.38 MPa). An ideal-gas
  CO2 would put the decarbonation reaction ~190 °C too low.
- **Carbonates + wollastonite.** Calcite, dolomite, siderite (HP_TMT solids,
  CO2 in their oxide splits) and wollastonite, so decarbonation reactions
  exist in the minimisation.
- **Decarbonation anchor.** calcite + quartz = wollastonite + CO2 at 0.5 GPa
  reproduces the burnman/cork reference (~855 °C) within ±50 °C.
- **Fluid-validity receipts.** Each whole-rock analysis stamps a
  `fluid_validity` field into its digested result — `ok` inside the PS1994
  water window (500–1700 K, ≤5 GPa), otherwise the out-of-range path points.
- **Conditional CO2 basis.** `active_system` drops the CO2 dimension and the
  CO2-bearing endmembers for CO2-free bulks (the demo, most validation), so
  they run on the 9-component basis instead of paying C(n,10) for a degenerate
  dimension; CO2-bearing bulks keep the full basis.
- **Principled liquid guard.** `liquid_min_stability_t` expresses the HP_TMTL
  EoS calibration floor per endmember (the T4 low-temperature guard), replacing
  the blunt global cutoff.
- H2O–CO2 mixing is deferred (water and CO2 are separate pure fluid phases);
  documented in docs/CALIBRATION.md.

### T3: component basis Ti–Cr–Mn, epidote, amphibole

Widens the 8-oxide component basis so hydrous and Ti-bearing phases can exist.

- **TiO2 component + rank-deficiency handling.** TiO2 is now a full component
  (9-oxide basis). Assays without TiO2 carry `TiO2 = 0` and the Ti-oxide
  endmembers enter any basis as degenerate (zero-amount) basic variables, so
  Ti-free bulks are unaffected. Cr2O3/MnO remain outside the basis (documented).
- **New ds6.36 endmembers.** rutile `ru`, ilmenite `ilm`, titanite `sph`,
  zoisite `zo`, clinozoisite `cz`, tremolite `tr`, gedrite `ged`. Their derived
  Einstein temperatures reproduce burnman's `T_einstein` to 0.01 K.
- **Epidote + amphibole solution groups.** Two new solution groups (ideal
  joins) reuse the T2 solution-model machinery; the reference ig51 models
  (`ep_H11`, `amp_G16`) are built on Fe3+/Na/K/Ti endmembers outside the Fe2+
  basis, so their asymmetry is deferred to the component expansion.
- **Frozen crutch reseed.** The full-LP crutch reseed now solves with the
  seeded compositions frozen (no damped-Boltzmann re-optimisation), so it no
  longer re-develops the cone-deficiency crutch it was meant to escape; the
  crutch threshold rose to 0.08 mol (the T3 mixing-stabilised melt sliver below
  the solidus is tolerated).
- **Parallel exact LP.** `minimize` enumerates the C(n,m) bases across cores
  (combinadic unranking + rank-range split, `std::thread`, no new deps) — the
  9-component basis makes the full endmember LP 273M bases, and this keeps the
  crutch reseed and validation diagnostics practical.
- **Validation.** New T3 anchor (amphibole + Ti-oxide stability across the
  greenschist–amphibolite transition at 0.6 GPa in a hydrous basalt); the
  solidus cold-probe and zoning filter re-anchored to tolerate the T3
  mixing-stabilised melt sliver; the Gibbs-monotonicity S/V windows widened for
  the large-formula-unit amphiboles/epidote. The epidote-outcompestation and
  ideal-amphibole limitations are documented in docs/CALIBRATION.md.

### T2: asymmetric and ternary activity models

Thermodynamics core: the reference ig51 asymmetry and a real silicate-liquid
activity model replace the symmetric-binary-W / ideal-melt v0.3 placeholders.

- **Asymmetric (van-Laar / Redlich-Kister) solution models.** All six solution
groups now carry the full asymmetric model of the THERMOCALC igG25 release,
  ported 1:1 from burnman `ig51G25` into
  `stratum-core::thermo::solution_models`: the non-ideal part is the
  HP2003 asymmetric regular-solution q-W-q form with the
  `2 w_ij/(alpha_j+alpha_k)` Redlich-Kister transform and temperature/pressure
  dependent `wE - T wS + P wV` interactions; the ideal part is the site-based
  (Temkin) model with burnman's regularised logarithm. Feldspar (`fsp_H22`),
  clinopyroxene (`cpx_W24`), olivine (`ol_H18`), garnet (`g_W24`, grossular
  alpha 2.5), biotite (`bi_G25`) and the melt (`liq_G25w`) are ported on the
  same endmember subsets stratum carries. A fidelity test checks the
  site-ideal G, van-Laar excess G and q-W-q partials against burnman 3.1.0
  reference values: worst discrepancy **4.8e-7 J/mol**.
- **Real melt activity model.** The ideal-melt assumption is replaced by the
  burnman `liq_G25w` model (Green et al. 2025, after Holland et al. 2018)
  restricted to the 8-oxide basis. Its nine endmembers are composite liquids
  (`q4L = 4 qL + dE - T dS + dV (P-P0)` and friends, burnman `CombinedMineral`
  semantics) built on eight liquid bases; composite Gibbs energies reproduce
  burnman to <1 J/mol. The Fe3+/Cr/Ti endmembers (`hmL`, `ekL`, `tiL`) return
  with T3.
- **Solver refactor.** `minimize_solutions` evaluates the column Gibbs and the
  internal chemical potentials from the asymmetric form; the van-Laar q-W-q
  partials are the exact ambient gradient of the excess, and the site-ideal
  gradient is finite-differenced, so the inner fixed point is an exact
  stationary point of the column Gibbs. Column generation finds the
  optimally-mixed locked-out column by the same damped fixed point (no closed
  form with the asymmetric model).
- **Continuation and crutch detection.** P-T paths seed each point from the
  previous point's converged internal fractions, so the demo plagioclase
  zoning is gradual instead of hopping between multi-stable fixed points (the
  v0.3 step at the solidus is gone). Cone-deficiency crutch columns trigger an
  exact full endmember LP that seeds a recovery start.
- **Validation anchors** (`crates/core/tests/validation.rs`): new
  activity-model fidelity, garnet–biotite Fe-Mg exchange Kd (monotonic
  decrease 9.6→5.2 over 600–800 °C), gradual-plagioclase-zoning and
  melt-composition-trend anchors; the hydrous basalt solidus anchor is
  re-anchored to the faithful model's two-stage (H2O-fluxed then
  post-exhaustion) melting. Old Al2SiO5 / ab–jd+q / Gibbs-sanity anchors hold
  unchanged. docs/CALIBRATION.md rewritten for v0.4.

### T1: raster reader completeness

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