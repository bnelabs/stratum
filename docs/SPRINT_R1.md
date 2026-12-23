# Sprint R1 — verified review findings and fixes

Date: 2026-12-23. Baseline: `53523e8` (v1.0.0 line), 27 tests green
(7 core unit + 12 validation + 4 realworld + 4 data unit), zero warnings.

This sprint executes the un-triaged items of `docs/AGENT_REVIEW.md`. Every
claim was re-verified against the code before being accepted; the verdicts
below carry file:line evidence. Two agy claims turned out to be **not bugs**
and are reported as such — the review is only as honest as its false
positives.

## Verified findings

### Confirmed real (fix in this sprint)

| # | finding | evidence | fix |
|---|---|---|---|
| F1 | TIFF `SampleFormat` (tag 339) inverted: spec says 1=UINT, 2=INT; code treats 1 as signed | `crates/data/src/cog.rs:379` comment "1 int, 2 uint"; `:600` `if sfmt == 1 { u as i16 }`, `:614` `1 => u as i32` | swap 1/2 handling; synthetic round-trip test with explicit signed 16-bit COG |
| F2 | `b64_decode` corrupts final 2-char and 3-char chunks (shifts assume a full 4-char chunk); a 1-char chunk is silently accepted | `crates/view/src/lib.rs:105-117`: pushes `n>>16` unconditionally; for len-3 chunks the correct bytes are `n>>10`, `n>>2` | length-aware decode; error on len-1; round-trip unit tests for all tail lengths |
| F3 | `stratum verify` never checks `inputs_sha256`; `verify_receipt` is dead code; the comment "inputs cannot be re-derived offline" is false — `study.json` carries every analysis/figure/layer input | `crates/cli/src/main.rs:296-336` (only outputs checked); `crates/core/src/receipt.rs:103` unused; `crates/sim/src/lib.rs:404` writes study.json | re-derive inputs from study.json in verify_bundle; use `verify_receipt` |
| F4 | `an_pct` misreported after augmented polish: pure-endmember columns appended with `col_group = k` never update `sol.x[k]`, which `an_pct` reads | `crates/core/src/solver.rs:883-905` (aug columns, no x update); `crates/sim/src/lib.rs:96-100` (`100.0 * sol.x[0][1]`) | compute an_pct from actual column compositions (CaO/(CaO+2(Na2O+K2O)) per fsp column, amount-weighted); unit test with an augmented synthetic solution |
| F5 | packed bundles drop the raster bbox: `pack_bundle` reads a `bbox` key that `run_study` never writes, so every raster silently falls back to whole-globe | `crates/cli/src/tools.rs:77-93` (`value.get("bbox")` → `unwrap_or((-180,-90,180,90))`); `crates/sim/src/lib.rs:164-176` (layer JSON has no bbox) | write `bbox` into the pinned layer JSON when a raster bbox is known |
| F6 | paper compilation is Linux-only for fonts; typst figure `id` interpolated unescaped; `esc()` misses `*`, `{`, `}` (typst bold/code markup) | `crates/paper/src/lib.rs:58` (roots = /usr/share/fonts, /usr/local/share/fonts); `:195` (`image("figures/{id}.svg")`, `<fig-{id}>`); `:93-96` escape set | add macOS + XDG/user font roots; sanitize/escape id; extend esc() |
| F7 | live fetch silently truncates at 64 MiB and races on a fixed `.tmp` cache name | `crates/data/src/live.rs:44-46` (break without error); `:50` (`path.with_extension("tmp")`) | error on overflow; unique tmp name (pid+nanos) |
| F8 | live-network test not `#[ignore]`d: offline `cargo test` fails | `crates/data/src/cog.rs:1029` `glo30_fp_predictor_matches_reference` fetches S3 | `#[ignore]` + `just test-net` recipe |
| F9 | dead, misleading free `thermo::phase_report`: indexes the full endmember list, wrong names for a reduced `ActiveSystem` solution; nothing calls it | `crates/core/src/thermo.rs:1123`; all call sites use the method | delete |
| F10 | `Huffman::new` panics (index out of range) on code length > 15 — unreachable from `inflate` today but `pub` | `crates/data/src/deflate.rs:66` `counts[l as usize]` with `l: u8` | return Err; adversarial tests (truncated stream, reserved block type, bad length symbol) |

### Confirmed structurally, decision by evidence (F11)

The Boltzmann fixed point puts the site-ideal gradient **inside** the
softmax exponent (`crates/core/src/solver.rs:651,672,757`:
`mu_i = c[j] - dot + mu_exc + gs`). At the fixed point `ln x_i` appears on
both sides, so for simple ideal mixing the equilibrium ratio obeys
`x1/x2 = exp(-Δμ/2RT)` instead of the variational-correct
`exp(-Δμ/RT)` — the ideal entropy is effectively double-counted (agy's
claim, verified algebraically against `site_ideal_g = RT Σ l_i x_i`).

Procedure: (1) decisive unit test — neutral 2-endmember model, Δμ = RT,
true minimiser x1/(1-x1) = e/(1+e) ≈ 0.7311, current scheme predicts
√e/(1+√e) ≈ 0.6226; (2) remove `gs` from the three exponents (keep it in
objective/gain evaluations, where it belongs); (3) run the full anchor
suite + demo. **Keep the fix only if every published anchor still passes
inside its documented window** (plagioclase–jadeite, garnet–biotite Kd,
Al2SiO5, decarbonation, solidus). Otherwise revert, record the measured
deviation, and defer with evidence. The seed (`prev_x`) staleness noted in
F4's investigation is a heuristic seed only — the damped loop re-converges;
documented, not "fixed".

### Verified NOT bugs (reported honestly)

- **Globe trig "swapped"** (`crates/view/src/globe.rs:33-35`): matches
  Snyder's orthographic projection exactly — x = cosφ·sinΔλ,
  y = cosφ0·sinφ − sinφ0·cosφ·cosΔλ, z = sinφ0·sinφ + cosφ0·cosφ·cosΔλ.
  Not swapped; the renders confirm it.
- **Deflate bounds gaps**: the overlap-copy (`dist > out.len()` + per-byte
  push), repeat-symbol overshoot (`i > hlit+hdist` check) and truncation
  (`fill`) paths are all guarded; only the `pub` `Huffman::new` panic (F10)
  is real.

### Known costs, deliberately not sprinted

- Brute-force C(n,m) vertex enumeration in `minimize`
  (`crates/core/src/solver.rs:216`) with per-analysis thread
  oversubscription: documented in ROADMAP/AGENT_REVIEW; the demo meets its
  ≤4 min budget, so the cost is accepted, not hidden.
- Water EOS is ideal-gas in pressure but *honestly labelled* as such in the
  code header (`crates/core/src/thermo.rs:16,191`); the receipt relabel is
  cosmetic and deferred to the fluid-model work in ROADMAP T4 follow-ups.

## Acceptance

1. `cargo build --release --workspace` zero warnings; `cargo test --release
   --workspace` green **offline** (network test ignored); `just test-net`
   green online.
2. New regression tests fail on the pre-fix code (each fix ships with the
   test that proves it).
3. Full demo regenerated on the server: `stratum demo` → `stratum verify`
   (now including input digests) → `stratum paper` → all green.
4. `stratum pack` output carries real rasters bboxes (no whole-globe
   fallback for Terrarium/GIBS/COG layers).
5. `docs/AGENT_REVIEW.md` updated with the verification verdicts; CHANGELOG
   updated; workspace tidied per the repo's own `just tidy` discipline.
