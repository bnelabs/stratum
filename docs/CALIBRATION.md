# stratum thermodynamic calibration (v1, simplified)

stratum ships its reference thermodynamics **inside the binary** so that a
fresh install works without any download or hash-pinning ritual — the single
largest friction point identified in the palikoi review.

## What is embedded

- An 8-oxide component set: SiO2, Al2O3, CaO, MgO, FeO, Na2O, K2O, H2O.
  Oxygen is implicit: every endmember formula is oxide-neutral, so no O
  component is carried (this also removes the K–H rank deficiency that a
  closed K–H–O system otherwise has).
- 13 endmembers: quartz, kyanite, albite, anorthite, muscovite, sanidine,
  diopside, hedenbergite, forsterite, fayalite, pyrope, almandine and pure
  water in excess.
- Linear Gibbs energies `G(T, P) = hf + slope*T + V*(P - 1e8 Pa)` with
  simplified (hf, slope, V) pairs in `crates/core/src/thermo.rs`.

## Known limitations (stated openly in the generated paper)

1. **No solid solution.** Endmembers are pure phases; plagioclase and
   garnet appear as fixed stoichiometric endmembers, not as solutions.
2. **No melt and no amphibole.** The system is sub-solidus by construction.
3. **T-invariant assemblage over 500–1000 °C in the bundled demo.** With the
   simplified entropy terms the controlling reaction
   `muscovite + quartz -> sanidine + kyanite + H2O` does not flip inside the
   demo window. The figures therefore show constant phase amounts; this is
   reported as-is, not hidden.
4. Mass-balance residuals are ~1e-17 mol (exact rational arithmetic on the
   simplex basis), which is a solver property, not a calibration property.

## Validation

- `cargo test -p stratum-core` checks oxide-vector positivity, mass balance
  of a solved assemblage, and plagioclase stability in an andesitic bulk.
- Every study bundle carries SHA-256 receipts; `stratum verify DIR`
  re-derives all digests from the stored artifacts.

## Upgrade path (v2)

Replace the embedded table with a ported HP2018/ds6-style dataset plus
ideal-mixing or activity models for plagioclase, garnet and mica, and add a
melt phase. The study graph, receipts and paper pipeline do not change: only
`stratum-core::thermo` and the composition matrix are replaced.