# stratum agent quality review

An independent quality review of the stratum workspace produced by the **agy**
agent CLI (v1.5.31) against the committed tree, triaged below. The other agent
CLIs (codex, claude code, opencode, dsh) are not yet on paid subscriptions on
this machine, so agy is the reviewing agent; `pi` — the harness this work was
built with — is the author.

## Agent assessment (agy)

### Strengths

1. Clean crate boundaries and a minimal dependency footprint (heavy crates
   isolated in leaves).
2. High-fidelity thermodynamic EOS and asymmetric solution-model math, pinned
   against BurnMan 3.1.0 reference numbers.
3. Cross-encoder deterministic provenance (canonical JSON, quantised floats).
4. Libtiff-pinned floating-point COG predictor (synthetic round-trip + a
   bit-exact Copernicus GLO-30 reference patch).
5. Self-contained data packaging and candid model-scope documentation.

### Weaknesses / risks

1. Brute-force C(n,m) basis enumeration in the exact LP; per-analysis threads
   each invoke a multi-threaded `minimize`, oversubscribing the CPU;
   `active_system` keeps all major-oxide dimensions even for a 3-component bulk.
2. 0% test coverage in 7 of 9 crates; one live-network test not `#[ignore]`d.
3. Incomplete receipt verification (`inputs_sha256` never checked, figure
   receipts omit their input data) and brittle live caching (silent 64 MiB
   truncation, a fixed `.tmp` filename that races under concurrent fetches).
4. Portability (paper fonts scanned only under `/usr/share/fonts`, so PDF
   compilation fails off-Linux) plus path-traversal / SSRF / unescaped Typst
   markup.
5. Viewer performance (wasm per-byte FFI pixel writes, `load_texture` every
   repaint) and hand-rolled parser bounds gaps (deflate).

### Correctness concerns — triage

| concern | agy claim | triage |
|---|---|---|
| Boltzmann fixed-point double-counts ideal entropy | exponent should use `gs[i] - RT·ln x[i]` | real subtlety; all anchors pass — investigate, low priority |
| stale `sol.x` after augmented polish | `sol.x[k]` not updated → `an_pct` misreports | real; verify, fix if quick |
| free `thermo::phase_report` reduced-basis mismatch | indexes full `pure_columns()` vs reduced `ActiveSystem` | real (interacts with T5 `active_comp`); fix |
| water EOS labelled PS1994 but is ideal-gas | `RT·ln(P/P0)` | verify; relabel receipt or implement real-gas |
| TIFF `SampleFormat` inverted (tag 339) | `sfmt==1` decoded as signed; spec says 1=UINT | verify against spec; fix if real |
| `b64_decode` corrupts final bytes | padding shift on non-multiple-of-3 | rasters render in the viewers — verify, likely minor |
| `render_globe` swapped trig / dropped bbox | sin/cos of phi0 swapped | globe renders correctly — verify, likely minor |
| packed bundles drop raster bbox | `run_study` never writes `bbox` | GUI showed regional placement — verify |
| Typst stray quote + hardcoded figure ref | cosmetic | fix if quick |

## Triage summary

The review confirms the thermodynamic core and the provenance discipline are
the project's strongest assets, and independently surfaces the two structural
costs already tracked in `docs/CALIBRATION.md` / `docs/ROADMAP.md`: the
brute-force LP enumeration and the thin test coverage outside `stratum-core`.
The genuinely actionable items (the reduced-basis `phase_report`, the stale
`sol.x`, the receipt-verification gaps, the off-Linux font path) are queued;
the rest are verified-or-deferred rather than silently accepted.

## Verification verdicts (sprint R1, 2026-12-23)

Every triaged claim was re-verified against the code before being acted on.
Full evidence and the regression tests: `docs/SPRINT_R1.md`. Verdicts:

| claim | verdict | outcome |
|---|---|---|
| stale `sol.x` after augmented polish | **real** | fixed: `ActiveSystem::plagioclase_an_frac` computes An% from actual column compositions (F4); the artifact is measurable — a 42 An mol% step in the zoning series became 8.2 |
| free `thermo::phase_report` reduced-basis mismatch | **real** | dead code (nothing called it); removed together with its `pure_columns` helper (F9) |
| water EOS labelled PS1994 but is ideal-gas | **real, cosmetic** | the code header is already honest ("PS1994-style ideal gas", `thermo.rs:16,191`); the receipt relabel belongs to the fluid-model follow-ups, not a silent edit |
| TIFF `SampleFormat` inverted | **real** | fixed + tested: 1=UINT/2=INT per TIFF 6.0; unsigned 16-bit rasters had every sample ≥ 32768 sign-flipped (F1) |
| `b64_decode` corrupts final bytes | **real, understated** | both the 2-char and 3-char tails were mis-shifted, and 4k+1 lengths were silently accepted; fixed + tested (F2) |
| `render_globe` swapped trig | **NOT a bug** | `globe.rs:33-35` matches Snyder's orthographic projection exactly; the renders confirm it |
| packed bundles drop raster bbox | **real** | fixed at the producer: `run_study` now pins `bbox` into the layer JSON that `pack_bundle` reads (F5) |
| Boltzmann fixed-point double-counts ideal entropy | **real** | measured x0/x1 = 1.6487 = √e on a neutral binary at ΔG = RT; corrected exponent implemented and anchor-tested (10/12 + 4/4, sustained-melt anchor out of window at Mg# 2.5); 2T-effective exponent ships with the evidence test and the full record (F11) |
| receipt verification incomplete (`inputs_sha256` never checked) | **real** | fixed: `verify` re-derives inputs from the pinned study document; `verify_receipt` wired in (F3) |
| figure receipts omit their input data | **real** | same fix: figure/layer/analysis inputs are all re-derivable from study.json (F3) |
| brittle live caching (64 MiB truncation, `.tmp` race) | **real** | fixed: cap errors instead of truncating; unique tmp name per fetch (F7) |
| off-Linux font path | **real** | fixed: macOS system/user + XDG roots, `.ttc` accepted; mac-hardware verification deferred (documented gap) (F6) |
| path traversal / SSRF / unescaped Typst markup | **partly real** | typst id escaping + `esc()` gaps (`*{}`) fixed (F6); SSRF is inherent to a tool whose job is fetching user-named URLs (documented, not fixable); bundle path traversal accepted — a bundle is a local, trusted artifact |
| deflate bounds gaps | **mostly not real** | the copy/repeat/truncation paths are all guarded; the one real gap was the `pub` `Huffman::new` panic on lengths > 15 — hardened + adversarial tests (F10) |
| one live-network test not `#[ignore]`d | **real** | fixed: `#[ignore]` + `just test-net`; bonus finding — the justfile's `{{ARCH}}` broke the repo's own gate on just 1.60, fixed with `env_var_or_default("ARCH", arch())` (F8) |
| 0% test coverage in 7 of 9 crates | **real, improved** | data +5 tests, view +2, core +3 (F11 evidence, F4 regression, and the existing suite); sim/cli/paper/gui/web/viz still uncovered — queued, not claimed |
| brute-force LP / thread oversubscription | **real, accepted** | documented cost; the demo meets its ≤ 4 min budget; a warm-start simplex is the queued structural fix |
| wasm per-byte FFI writes, `load_texture` per repaint | **real, deferred** | viewer performance work is outside R1's scope; recorded here so it is not lost |