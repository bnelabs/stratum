# stratum thermodynamic calibration (v0.3, THERMOCALC ds6.36 / HP2011)

stratum ships its reference thermodynamics **inside the binary** so that a
fresh install works without any download or hash-pinning ritual — the single
largest friction point identified in the palikoi review.

## Provenance

- Endmember table: `assets/tc_ds636_subset.tsv`, extracted from the
  `minerals/HPx_ds636.py` dataset of the public `geodynamics/burnman`
  repository (THERMOCALC internal-consistent dataset **ds6.36**, H18-corrected
  as distributed with Weller et al. 2024 / Green et al. 2025). 34 endmembers
  are carried, in 16 columns: identity, `H_0`, `S_0`, `V_0`, a cubic heat
  capacity polynomial `cp0..cp3`, the `n`/`m` Holland–Powell ordering
  parameters, molar mass, and a 3-parameter Mie–Grüneisen–type EOS set
  (`a_0`, `K_0`, `Kprime_0`, `Kdprime_0`, `dKdT_0`) plus the oxide split.
- Gibbs energies are evaluated with the **HP2011 formulation**
  (`stratum-core::thermo`): solids with the HP_TMT expression, liquids with
  the HP_TMTL expression, pure H2O as an ideal gas after Holland & Powell
  (1991, PS1994 constants).
- Solution interaction parameters: symmetric **subregular binary W** values
  taken from the burnman `ig51G25.py` activity models for six groups —
  feldspar, clinopyroxene, olivine, garnet, biotite and melt
  (`stratum-core::thermo::solution_interactions`, a 6×12×12 tensor).

## Solution scheme

Two-level minimisation (`stratum-core::solver::minimize_solutions`):

1. An exact dual LP over pseudo-columns for the outer (phase-amount) problem.
2. For every solution column, internal fractions are re-solved from
   Boltzmann-weighted reduced chemical potentials,
   `x_i ~ exp(-(c_i - a_i.mu)/RT)`, and the symmetric excess term
   `sum_j W_ij x_j` is added to the column pseudo-energy; the column's
   Gibbs energy uses the closed-form mixing gain `-RT ln sum_i exp(...)`.
3. Multi-start over initial simplex vertices, damped Boltzmann jump with
   backtracking, and an LP re-solve polish step.
4. **Column generation**: a locked-out solution phase enters only when its
   optimally-mixed column has a negative reduced cost,
   `sum_i x_i c_i + RT sum_i x_i ln x_i - a.mu < 0`. This is the criterion
   that lets melt nucleate on the melting path instead of waiting for the
   LP/chemical-potential fixed point to drift.

Liquids are suppressed below `LIQUID_MIN_T_K = 800 K`: the liquid EOS is an
extrapolation far below its calibration window and otherwise produces a
spurious ~500 °C melt in hydrous sub-solidus paths.

## Validation anchors (`crates/core/tests/validation.rs`)

Reproduced against published phase diagrams (values printed by the tests):

- and–ky, sil–ky and sil–and invariant-region crossings at 0.4 GPa:
  512 °C, 524 °C, 573 °C (Holland–Powell ds6 topology).
- albite = jadeite + quartz crossing solved in pressure: ~700 °C boundary
  rising with pressure (assert window 0.8–2.2 GPa at 400–700 °C).
- sil–ky boundary at 1 GPa rises over 400–1500 °C.
- Gibbs sanity: dG/dT < 0, dG/dP > 0, almandine S(900 K) ≈ 816 J/mol/K,
  forsterite V(900 K, 1 kbar) ≈ 4.45e-6 m3/mol.
- Hydrous basalt (demo bulk, 5 kbar): no melt at 850 °C, melt onset near
  ~1060 °C, consistent with amphibole-free hydrous basalt solidus estimates.

Mass-balance residuals of solved assemblages are ~1e-16 mol: a property of
the exact LP basis arithmetic, not of the calibration.

## Known limitations (stated openly in the generated paper)

1. **Binary W, not asymmetric Redlich–Kister.** The ds6/ig51 models carry
   ternary and asymmetric terms; stratum keeps only the symmetric binary
   subregular part. Garnet and biotite joins are therefore smoother and less
   accurate than the reference models.
2. **Melt is ideal-mixing** (no melt W tensor applied): melt compositions on
   the demo path are stoichiometric sinks, not a true silicate liquid model.
3. **PS1994 water validity** ~500–1700 K and ≤ ~5 GPa; the demo basalt path
   sits at the top of that range at 5 kbar.
4. **34-endmember subset** of ds6.36: no amphibole, no epidote group, no
   Ti–Cr–Mn phases (outside the 8-oxide component basis SiO2, Al2O3, CaO,
   MgO, FeO, Na2O, K2O, H2O).
5. **Low-temperature and–ky inversion** near 500 °C at 0.4 GPa is an artefact
   of the truncated heat-capacity range, reported as-is by the validation
   test window rather than hidden.
6. The ab–(jd+q) crossing is a *pressure* solve; its absolute pressure window
   is asserted loosely (0.8–2.2 GPa) because the truncated dataset shifts the
   jadeite EOS by a few kbar.

## Receipts

Every study bundle carries SHA-256 receipts for layers, analyses, figures and
the study graph; `stratum verify DIR` re-derives all digests from the stored
artifacts, so any number quoted in the paper can be traced back to the exact
computation that produced it.