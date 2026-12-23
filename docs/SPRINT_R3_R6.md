# stratum sprint series R3–R6 — closing the remaining gaps

Date: 2026-12-23. Baseline: `b452614` (post-R1/R2), 33 tests green + 2
deliberately ignored, workspace tidy, master pushed.

Rules carried over from R1 (docs/SPRINT_R1.md): every claim verified against
the code before being acted on; every fix ships with a test proven to fail on
the pre-fix code; every sprint ends with a green gate and a real-world case;
brutally honest records including what does NOT ship; no fake arguments.

Recon facts grounding this plan (2026-12-23):

- The T5 "optional UX" item — surfacing receipt warnings in the GUI side
  panel and the wasm viewer — is unshipped (no receipt/warning surface in
  `crates/gui/src/main.rs` or `crates/web/src/lib.rs`).
- No Mac is reachable from this server (no ssh alias); the macOS font fix
  and real-GPU GUI verification remain documented gaps, not claimable wins.
- The Smithsonian GVP webservice still returns 403 today (re-checked);
  the bundled-catalogue limitation stands.
- `crates/viz`, `crates/paper`, `crates/sim`, `crates/cli`, `crates/gui`,
  `crates/web` have zero tests; their pure seams (SVG writers, typst
  emission, bundle execution, verify paths) are testable offline on this
  server (fonts exist here — paper compiled in 0.08 s during R2).

## R3 — test coverage with regression value

Targets (each test must be able to fail meaningfully):

- `stratum-viz`: line_chart well-formedness, legend/axis escaping of
  source-derived labels, null-gap series handling, map_panel raster bbox
  placement (a raster covers its bbox, not the figure extent), point/line
  projection, empty-input figures.
- `stratum-paper`: compile_from_bundle on a synthetic bundle (PDF magic,
  figure references, "(not rendered)" path for missing figures); typst
  escaping of `*`, `{`, `}`, quotes and ids that would break markup;
  receipt appendix completeness.
- `stratum-sim`: run_study on a bundled-only, offline study end-to-end —
  receipt chain re-verifiable (inputs re-derived from study.json exactly as
  `stratum verify` does), production an_pct path, figure dispatch errors
  (unknown layer / analysis / selector), bundle file layout.
- `stratum-cli`: verify_bundle failure paths (tampered result, missing
  study.json, digest mismatch message quality).
- `stratum-data`: parse_geojson / stac / eonet parsers on synthetic
  fixtures (missing geometry, empty features, malformed coordinates).

Acceptance: `cargo test --release --workspace` green; each new test shown to
catch its class of bug (mutation or pre-fix revert where a fix exists).

## R4 — solver structural rework (the queued F11 item)

- R4a: warm-start / dual-simplex outer LP to replace or prune the C(n,m)
  brute force; exactness preserved (anchors 12/12), per-minimize and demo
  wall-time measured against the R2 baseline (284 s demo, 210 s suite).
- R4b: inner stationarity by damped Newton on the softmax parametrisation at
  fixed μ (removes the orbit problem that motivated the unshipped adaptive
  relaxation); re-run the full anchor suite with the CORRECTED (Boltzmann)
  exponent. Ship whichever configuration passes 12/12 + 4/4 with evidence;
  if the corrected exponent still misses the sustained-melt anchor, keep the
  2T scheme and record the measurement (the anchors remain ground truth).
- Acceptance: anchors + realworld green either way; demo time ≤ the R2
  measurement; the F11 record updated with the new decision.

## R5 — viewer and UX gaps

- Surface receipt notes/warnings (fluid validity, liquid cutoff, model
  scope) in the GUI side panel and the wasm viewer (the unshipped T5 item).
- wasm: batch the per-byte FFI pixel writes; GUI: stop reloading textures
  every repaint (cache by layer id).
- Verification with real artifacts per AGENTS.md: serve the wasm viewer with
  `stratum serve`, screenshot through the obscura CDP service (headless
  browser work on this server uses obscura, never a substitute engine);
  headless globe PNG for the native path.

## R6 — honesty sweep, repository tidy, release hygiene

- Re-review every R1–R5 diff with fresh eyes; record own mistakes found.
- Water-EOS receipt relabel (the code header is honest; make the receipt
  label honest too).
- Consolidate stale documents: ROADMAP.md gets an explicit completed-status
  header (T1–T6 all landed); SPRINT records kept as history; CHANGELOG
  updated per sprint; README refreshed where measured facts moved.
- Release hygiene: `just release` runs `test-net` before hashing; tags and
  the release matrix updated if a version is cut; remote branches pruned so
  master is the only branch; workspace tidied (`just tidy`).
- Acceptance: clean `git status`, single branch, green gate from a clean
  tree, pushed.
