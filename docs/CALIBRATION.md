# stratum thermodynamic calibration (v0.2, simplified)

stratum ships its reference thermodynamics **inside the binary** so that a
fresh install works without any download or hash-pinning ritual — the single
largest friction point identified in the palikoi review.

## What is embedded

- An 8-oxide component set: SiO2, Al2O3, CaO, MgO, FeO, Na2O, K2O, H2O.
  Oxygen is implicit: every endmember formula is oxide-neutral, so no O
  component is carried (this also removes the K–H rank deficiency that a
  closed K–H–O system otherwise has).
- 21 endmembers: quartz, kyanite, albite, anorthite, muscovite, sanidine,
  diopside, hedenbergite, forsterite, fayalite, pyrope, almandine, pure
  water in excess, and four simplified anhydrous silicate-liquid components
  (melt-albite, melt-anorthite, melt-diopside, melt-forsterite).
- Five ideal-mixing solution phases: plagioclase (ab–an), clinopyroxene
  (di–hed), olivine (fo–fa), garnet (py–al) and melt. Solution phases are
  computed with a two-level scheme: the exact dual LP over pseudo-columns,
  with each column's composition and Gibbs energy recomputed every iteration
  from Boltzmann-weighted internal fractions `x_i ~ exp(-(c_i - a_i.mu)/RT)`
  (`stratum-core::solver::minimize_solutions`).
- Linear Gibbs energies `G(T, P) = hf + slope*1000*T + V*(P - 1e8 Pa)` with
  `slope` in kJ/mol/K, i.e. endmember entropies of 40–440 J/mol/K.
  (v0.1 omitted the factor of 1000 on `slope`, which froze every assemblage;
  fixed in v0.2.)

## Known limitations (stated openly in the generated paper)

1. **No excess mixing parameters.** Solutions are ideal; plagioclase, garnet
   and mica joins are therefore stoichiometric sinks, not true solutions.
2. **No amphibole, no epidote group, no Ti–Cr–Mn** (outside the 8-oxide basis).
3. **Steep plagioclase join.** With ideal mixing and the embedded formation
   energies, the anorthite content flips over a narrow temperature window
   (An100 → An40 → resorbed within ~100 °C in the demo basalt) instead of the
   gradual zoning real plagioclase shows. Reported as-is.
4. **Melt onset is dry-calibrated.** The demo hydrous basalt begins melting
   near ~900–950 °C at 5 kbar; water is present as an excess pure phase and
   does not lower the solidus through activity–composition relations.
5. Mass-balance residuals are ~1e-16 mol (exact rational arithmetic on the
   simplex basis), which is a solver property, not a calibration property.

## Validation

- `cargo test -p stratum-core` checks oxide-vector positivity, mass balance
  of solved assemblages, plagioclase stability in an andesitic bulk, and that
  ideal mixing can stabilise a member the pure LP excludes.
- Every study bundle carries SHA-256 receipts; `stratum verify DIR`
  re-derives all digests from the stored artifacts.

## Upgrade path (v0.3)

Replace the embedded table with a ported HP2018/ds6-style dataset plus
subregular excess parameters for plagioclase, garnet and mica, an
amphibole/epidote group and a Ti–Cr component set. The study graph, receipts
and paper pipeline do not change: only `stratum-core::thermo` and the
composition matrix are replaced.