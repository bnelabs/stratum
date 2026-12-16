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