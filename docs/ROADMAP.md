# stratum roadmap — gap-closing sprints T1…T6

This document is the standing plan for closing every gap and limitation listed
in `README.md` / `CHANGELOG.md` / `docs/CALIBRATION.md`. It is written to be
handed to a fresh agent session verbatim: everything a new session needs is
here.

## Context a fresh session must know

- Repo: `https://github.com/bnelabs/stratum`, Apache-2.0. Local working copy
  convention: edit on the laptop at `/tmp/stratum` (clone if missing), then
  `rsync -a --exclude target --exclude out --exclude cache --exclude .git
  /tmp/stratum/ ubuntuserver:/home/komedi/stratum/` and build/test on the
  server. **`.git` exists only on the server.**
- Build/test on `ubuntuserver` (24-core i9-12900KF, 61 GiB, RTX 3090);
  `source ~/.cargo/env` before cargo. **No GitHub CI minutes** — all builds,
  tests and releases run on ubuntuserver or the laptop.
- Languages: Rust only for the app (plus WASM). No Python/Java in shipped
  code; Python heredocs for inspection/testing are acceptable.
- Laptop: Apple M-series, Homebrew rust (native aarch64-apple-darwin builds
  work; no rustup cross-targets).
- State at the start of this plan: tag `v0.3.0` (commit `ab7601a`), release
  `v0.3.0` published with linux-x86_64 + macOS arm64 binaries. Demo: 7 layers,
  2 analyses, 6 figures, 15 receipts, `stratum verify` 15/15, ~9 min wall.
- Verification mantra: every number in a paper must trace to a receipt; every
  viewer path must be verified with a real artifact (headless PNG, Chrome
  screenshot, Xvfb capture); every decode path must be checked against an
  independent ground truth (ImageMagick/libtiff on the server).

## The gaps, restated

1. Melt is ideal-mixing (no melt activity model).
2. Solid solutions carry only symmetric binary subregular W — no asymmetric
   Redlich–Kister terms, no ternary terms.
3. 34-endmember subset of ds6.36: no amphibole, no epidote group, no
   Ti–Cr–Mn phases (8-oxide basis SiO2, Al2O3, CaO, MgO, FeO, Na2O, K2O, H2O).
4. PS1994 water EOS validity ~500–1700 K, ≲5 GPa, used unchecked.
5. `LIQUID_MIN_T_K = 800` is a blunt cutoff for liquid EOS extrapolation.
6. Copernicus GLO-30 COGs use the floating-point predictor (TIFF tag 317=3);
   the COG reader refuses them.
7. Smithsonian GVP webservice returns 403/HTML; live volcano feed is EONET and
   the bundled GVP Holocene catalogue ages silently.
8. Element 84 Earth Search hosts no DEM collections; there is no true-DEM COG
   path (only Terrarium/SRTM hillshade + Sentinel reflectance).
9. The egui GUI has never run on a real GPU machine.
10. Demo wall time ~9 min; analyses run serially.
11. No cross-platform release matrix beyond linux-x86_64 + mac arm64.

## Sprint plan

Each sprint ends with: green `cargo test --release --workspace`, zero-warning
`cargo build --release --workspace`, a regenerated demo bundle with
`stratum verify` all-green, a commit on the server, and (where noted) a tag.

### T1 — Raster reader completeness (quick, self-contained)

Goal: make the COG reader trustworthy on real DEM products.

- Implement the libtiff floating-point predictor undo (tag 317=3) in
  `crates/data/src/cog.rs`; validate against ImageMagick ground-truth patches
  on a Copernicus GLO-30 tile (the ocean-speckle float filter and percentile
  stretch already exist; reuse them).
- Add a synthetic-COG unit test generator (write a tiny tiled DEFLATE COG in
  the test, read it back, assert values) so the reader is regression-tested
  without network.
- Promote DEM delivery: add a `cog-dem` demo layer from Copernicus GLO-30 and
  compare hillshaded output against the Terrarium layer in a figure note.
- Acceptance: `stratum cog` on a Copernicus tile reproduces the libtiff
  decode within ±1 LSB on ≥95% of in-range pixels (checked by a test that
  stores the reference patch); demo gains a DEM-COG layer; `verify` green.

### T2 — Activity models: asymmetric and ternary (thermodynamics core)

Goal: replace symmetric-binary-W with the reference ig51 asymmetry where it
matters most, and give melt a real activity model.

- Port asymmetric (Redlich–Kister) and available ternary terms from burnman
  `ig51G25.py` for feldspar, garnet and biotite into
  `stratum-core::thermo::solution_interactions` (keep the 6×12×12 tensor but
  allow per-group asymmetric parameter lists; refactor the solver's excess
  term to evaluate μ from the asymmetric form).
- Port a melt activity model (burnman's ds6 melt model if present; otherwise
  a two-sublattice or Holland–Powell-style melt model fitted to the same
  endmembers) and replace the ideal-melt assumption; update
  `minimize_solutions` column generation accordingly.
- Re-anchor validation: add ≥3 new published-diagram anchors (plagioclase
  An-isopleth crossing shapes, garnet–biotite Fe/Mg exchange Kd sanity, a
  melt-composition trend along the demo basalt path).
- Acceptance: the demo plagioclase zoning is gradual, not a step function;
  new validation tests pass; old anchors still hold within their stated
  windows; CALIBRATION.md rewritten for the new models.

### T3 — Component basis: Ti–Cr–Mn, epidote, amphibole

Goal: widen the 8-oxide basis so hydrous and Ti-bearing phases can exist.

- Extend the component set to include TiO2 (and Cr2O3, MnO as optional
  trace components with explicit rank-deficiency handling — revisit the
  oxide-neutral endmember discipline and the implicit-oxygen trick; document
  the chosen component basis in CALIBRATION.md).
- Add endmembers from ds6.36 for: rutile, ilmenite, titanite (optional),
  zoisite/clinozozoite (epidote group), and one or two amphiboles
  (tremolite/gedrite-class); extend solution groups (epidote solid solution,
  amphibole group) with their W/asymmetry from ig51 where available.
- Acceptance: a pelitic and a mafic test bulk reproduce published
  epidote-out / amphibole-in reaction positions within ±30 °C at 0.6 GPa;
  demo unaffected or deliberately upgraded (state which in CHANGELOG).

### T4 — Fluids: CO2, decarbonation, validity guards

Goal: honest fluid behaviour instead of ideal-gas water alone.

- Add a CO2 component and an H2O–CO2 fluid mixing model (ds6 fluid model or
  symmetric subregular with published W); keep PS1994 pure-water path with an
  explicit validity check that stamps a warning into the receipt when T/P fall
  outside 500–1700 K / ≲5 GPa.
- Add calcite/dolomite endmembers so decarbonation reactions exist; anchor
  against a published decarbonation curve (e.g. calcite + quartz =
  wollastonite + CO2) within ±50 °C at 0.5 GPa.
- Replace `LIQUID_MIN_T_K` with a principled low-T guard: extrapolation
  variance check or a fitted minimum-stability T per liquid endmember.
- Acceptance: decarbonation anchor test passes; receipts carry fluid-validity
  flags; CALIBRATION.md documents the fluid model and its range.

### T5 — Performance and the real-GPU GUI

Goal: make the workbench pleasant and prove the desktop viewer on hardware.

- Parallelise independent analyses with `std::thread` (no new deps) and cache
  solved assemblages per (bulk, T, P) within a run; target demo ≤ 4 min.
- Run `stratum-gui` on the Mac (real GPU): capture screenshots of map and
  globe views, fix any wgpu/egui issues found, commit the screenshots under
  `docs/` and describe the machine in VIEWERS.md.
- Optional UX: surface receipt warnings (fluid validity, liquid cutoff) in the
  GUI side panel and the wasm viewer.
- Acceptance: `stratum demo` ≤ 4 min on the server; Mac GUI screenshots in
  `docs/`; zero warnings; verify green.

### T6 — Release engineering and documentation finish

Goal: boring, repeatable releases and a workbench a stranger can use.

- Release matrix: linux-x86_64, linux-aarch64 (cross or server), mac aarch64,
  mac x86_64 (cross via `cargo build --target x86_64-apple-darwin` on the
  Mac if the toolchain allows, else document the gap); each with SHA-256.
- `just ci` recipe running build + test + demo-verify + `stratum verify` on
  both machines; document it as the no-CI pipeline.
- Write `docs/TUTORIAL.md`: one worked example from `stratum stac` to a
  compiled paper, with the receipt chain explained.
- Refresh README badges/links; tag `v0.4.0` after T1–T4 land, `v1.0.0` after
  T5–T6.
- Acceptance: `just ci` green on server and Mac; release page lists the full
  matrix; tutorial reproduced end-to-end by a fresh session following only
  the docs.

## Sequencing and dependencies

T1 is independent. T2 before T3 (solution-model machinery is reused for
epidote/amphibole groups). T3 before T4 (new components needed for
decarbonation endmembers). T5 independent but last-heavy. T6 continuous.
Recommended order: T1 → T2 → T3 → T4 → T5 → T6, releasing v0.4.0 after T4.