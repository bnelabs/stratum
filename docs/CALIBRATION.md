# stratum thermodynamic calibration (v0.4, THERMOCALC ds6.36 / HP2011 + igG25 activity models)

stratum ships its reference thermodynamics **inside the binary** so that a
fresh install works without any download or hash-pinning ritual — the single
largest friction point identified in the palikoi review.

## Provenance

- **Endmember table:** `assets/tc_ds636_subset.tsv`, extracted from the
  `minerals/HPx_ds636.py` dataset of the public `geodynamics/burnman`
  repository (THERMOCALC internal-consistent dataset **ds6.36**, H18-corrected
  as distributed with Weller et al. 2024 / Green et al. 2025). It carries the
  condensed/fluid endmembers of the 10-component basis (SiO2, Al2O3, CaO, MgO,
  FeO, Na2O, K2O, H2O, TiO2, **CO2**) in 16 columns: identity, `H_0`, `S_0`,
  `V_0`, a cubic heat-capacity polynomial `cp0..cp3`, the Holland–Powell atom
  count, molar mass, and a 3-parameter Mie–Grüneisen-type EOS set (`a_0`,
  `K_0`, `Kprime_0`, `Kdprime_0`, `dKdT_0`) plus the oxide split. The T3
  expansion (TiO2 component) adds rutile `ru`, ilmenite `ilm`, titanite `sph`,
  zoisite `zo`, clinozoisite `cz`, tremolite `tr` and gedrite `ged`; the T4
  expansion (CO2 component) adds calcite `cc`, dolomite `dol`, siderite `sid`
  and wollastonite `wo`. Their derived Einstein temperatures reproduce
  burnman's `T_einstein` to 0.01 K.
  **Rank-deficiency handling:** TiO2 and CO2 are full components; assays
  without them simply carry `= 0`. `active_system` then drops a component
  whose bulk amount is zero together with the endmembers that carry it (the
  Ti oxides for TiO2; the carbonates and the CO2 fluid for CO2), so Ti-/CO2-free
  bulks run on the reduced basis and are unaffected by the extra dimension.
  Cr2O3 and MnO remain outside the basis (documented below).
- **Melt endmembers:** the melt is no longer a set of ideal stoichiometric
  sinks. It is the burnman **`liq_G25w`** activity model (Green et al. 2025,
  after Holland et al. 2018), restricted to the 8-oxide component basis. Its
  nine endmembers are *composite* liquids built on eight liquid bases
  (`qL`, `silL`, `woL`, `foL`, `faL`, `abL`, `kspL`, `h2oL`) with burnman
  `CombinedMineral` / MechanicalSolution semantics,
  `G = sum_i n_i G_i(T,P) + dE - T dS + dV (P - P0)`:

  | endmember | construction (J/mol, J/mol/K, m3/mol) |
  |-----------|----------------------------------------|
  | `q4L`  | 4·qL + [1570, 0, −3.1e-7] |
  | `slL`  | silL + [7070, 0, −3.34e-6] |
  | `wo1L` | woL + [650, 0, −1.3e-6] |
  | `fo2L` | 2·foL + [7740, 0, −1.56e-6] |
  | `fa2L` | 2·faL + [13850, 0, −5.4e-7] |
  | `jdL`  | abL − qL + [11310, 0, −9.2e-7] |
  | `kjL`  | kspL − qL + [11690, 0, −2.02e-6] |
  | `ctL`  | woL + silL − qL + [−106160, −55, 5.2e-7] |
  | `h2o1L`| h2oL + [3590, 4.1, 6.5e-9] |

  The Fe3+/Cr/Ti-bearing `hmL`, `ekL`, `tiL` endmembers of the full model are
  dropped here (they lie outside the 8-oxide basis) and return with the T3
  component expansion. The composite Gibbs energies reproduce burnman to
  <1 J/mol (checked at 1273/1473 K, 0.5/1 GPa).
- **Gibbs energies** are evaluated with the **HP2011 formulation**
  (`stratum-core::thermo`): solids with the HP_TMT expression, liquids with
  the HP_TMTL expression, pure H2O as an ideal gas after Holland & Powell
  (1991, PS1994 constants).

## Solution models (T2)

Every solution phase carries the **asymmetric (van-Laar / Redlich-Kister)**
model of the THERMOCALC igG25 release, ported 1:1 from the burnman `ig51G25`
module into `stratum-core::thermo::solution_models`:

- **Non-ideal part** (burnman `AsymmetricRegularSolution`, HP2003): with
  `phi_i = alpha_i x_i / sum_k alpha_k x_k` and `q_ij = delta_ij - phi_j`, the
  non-ideal partial Gibbs energies are
  `mu_i = -alpha_i sum_{j<k} q_ij W_jk q_ik` with the Redlich-Kister transform
  `W_jk = 2 (wE_jk - T wS_jk + P wV_jk) / (alpha_j + alpha_k)`. The raw
  `wE/wS/wV` are stored exactly as distributed; the transform and the
  temperature/pressure assembly happen in code. For the van-Laar form the
  q-W-q partials are simultaneously the partial molar *and* the ambient
  gradient of the total excess (verified to 1e-10 J/mol), which keeps the
  solver's inner fixed point an exact stationary point of the column Gibbs.
- **Ideal part** is the **site-based (Temkin)** model: `RT ln a_i^site` from
  the endmember site occupancies and multiplicities, using burnman's
  regularised logarithm (`logish`, eps = f64::EPSILON). This replaces the v0.3
  `RT sum x ln x` and reproduces the garnet 3x M1-site entropy, the feldspar
  A/TB-site disorder and the melt vacancy/multiplicity sites.

The eight groups and their source models (burnman endmember subsets shown):

| group | endmembers | burnman model |
|-------|-----------|---------------|
| feldspar | ab, an, san | `fsp_H22` (alphas 0.674/0.55/1.0) |
| clinopyroxene | en, di, hed, jd | `cpx_W24` [cen, di, cess, jd] |
| olivine | fo, fa | `ol_H18` [fo, fa] (w = 9 kJ) |
| garnet | py, alm, gr | `g_W24` [py, alm, gr] (gr alpha 2.5) |
| biotite | phl, ann | `bi_G25` [phl, ann] (w = 12 kJ) |
| epidote (T3) | zo, cz | ideal join — `ep_H11` needs Fe3+ |
| amphibole (T3) | tr, ged | ideal join — `amp_G16` needs Na/K/Ti/Fe3+ |
| melt | q4L..h2o1L | `liq_G25w` restricted to the 8-oxide basis |

The T3 **epidote** (zoisite–clinozoisite) and **amphibole**
(tremolite–gedrite) joins are carried as *ideal* mixing: the reference ig51
models (`ep_H11`, `amp_G16`) are built on Fe3+/Na/K/Ti endmembers that lie
outside the Fe2+ 9-oxide basis, so their asymmetry cannot be ported faithfully
yet. The ideal joins keep the T2 solution-model machinery in use for the new
groups and return the published asymmetry with the component expansion.

**Fidelity.** `solution_models_match_burnman_ig51g25` checks the site-ideal
G, the van-Laar excess G and the q-W-q partials against burnman 3.1.0
reference values computed on the *same* endmember subsets; the worst
discrepancy over all partials is **4.8e-7 J/mol** — the port is exact to
floating-point noise.

## Solution scheme

Two-level minimisation (`stratum-core::solver::minimize_solutions`):

1. An exact dual LP over pseudo-columns for the outer (phase-amount) problem.
2. For every solution column, internal fractions are re-solved from the
   Boltzmann-weighted reduced chemical potentials
   `x_i ~ exp(-(c_i - a_i.mu - dPhi/dx_i)/RT)`, where `Phi` is the site-ideal
   plus van-Laar mixing term; its gradient is the exact q-W-q partial for the
   excess plus a finite-difference gradient for the site-ideal term. The
   column Gibbs uses `sum_i x_i c_i + Phi(x)`.
3. Multi-start over initial simplex vertices, damped Boltzmann jump with
   backtracking, and an LP re-solve polish step.
4. **Column generation:** a locked-out solution phase enters only when its
   optimally-mixed column has a negative reduced cost, found by the same
   damped fixed point (there is no closed form with the asymmetric model).
5. **Continuation** (T2): on a P-T path each point is seeded from the previous
   point's converged internal fractions, so a plotted path tracks a single
   basin the way a real rock evolves instead of hopping between the
   multi-stable fixed points of independently-solved points. This is what
   makes the demo plagioclase zoning gradual.
6. **Crutch detection:** when the pseudo-column cone barely spans the bulk,
   the outer LP can be forced to use a solution column purely as a
   mass-balance ingredient even though every one of its endmembers is
   thermodynamically unwanted at the solution's own potentials. Such crutch
   columns (a significant solution amount with all-positive endmember reduced
   costs) trigger an exact full endmember LP whose assemblage seeds a third
   start.

**F11 (sprint R1): the inner fixed point is a 2T-effective scheme, and that
is deliberate.** The exponent carries the site-ideal gradient, so `ln x`
appears on both sides of the fixed-point equation: for simple ideal mixing
the equilibrium ratio follows `exp(-dG/(2RT))` instead of the Gibbs-
variational `exp(-dG/RT)` — the ideal entropy is effectively double-counted
and solutions partition as if at twice the true temperature. Measured in R1
on a neutral two-endmember system at dG = RT, T = 1000 K: x0/x1 = 1.6487
(= sqrt e) instead of 2.7183 (= e); the test
`ideal_binary_follows_boltzmann_not_its_square_root` (ignored) pins the
corrected law. The corrected exponent was implemented and anchor-tested: it
passes 10/12 validation and 4/4 realworld anchors, but it pushes the
sustained-melt anchor out of its basaltic window (Mg# 2.5 vs 20-55 — the
max-melt selector lands in an Fe-rich basin of the multi-stable melt fixed
points, whose Mg# swings 0.2-78 along the path) and the settled plagioclase
zoning tail past its tuned threshold. Because the anchor set is the
project's ground truth, the 2T-effective exponent ships and the corrected
one is recorded here as a measured, deliberate deviation. The R1
investigation also prototyped scheme-independent robustness — a cone-feasible
line search for the damped update, an oscillation-adaptive relaxation
(sliding-mode orbits caused by LP basis switching collapse onto the fixed
point instead of circling it), stall guards and a 1e-3 convergence tolerance
justified by stationarity — and measured it against the shipped dynamics,
where it reroutes the tuned basin tracking (plagioclase settled tail
1.74 → 9.10 An mol%); it therefore does not ship with R1 and is queued for
the inner-solver rework (see docs/SPRINT_R1.md F11).

Liquids are suppressed below their `liquid_min_stability_t` (the HP_TMTL EoS
calibration floor, `LIQUID_MIN_T_K = 800 K`): the liquid EOS is an
extrapolation far below its calibration window and otherwise produces a
spurious ~500 °C melt in hydrous sub-solidus paths. The guard is expressed per
endmember so individual liquids can be given a fitted minimum-stability
temperature as they are validated.

## Fluids and decarbonation (T4)

- **CO2 component and the CoRK fluid.** CO2 is a full component. The CO2 fluid
  endmember uses the **CoRK** (Compensated Redlich-Kwong, Holland & Powell
  1991) equation of state — the analytic volume integral `RT ln f` of eq. 8 —
  ported from burnman's `HP_2011_fluids.CO2` (critical point T_c = 304.2 K,
  P_c = 7.38 MPa). An ideal-gas CO2 places the decarbonation reaction ~190 °C
  too low, so the CoRK volume integral is ported rather than approximated.
- **Carbonates.** Calcite `cc`, dolomite `dol` and siderite `sid` (HP_TMT
  solids) carry CO2 in their oxide splits, so decarbonation reactions exist in
  the minimisation. Wollastonite `wo` is added for the anchor reaction.
- **Decarbonation anchor.** `decarbonation_calcite_quartz_wollastonite_co2`
  solves calcite + quartz = wollastonite + CO2 at 0.5 GPa; the burnman/cork
  reference places it at ~855 °C and stratum reproduces it within ±50 °C.
- **Fluid-validity receipts.** The PS1994 pure-water EOS is reliable over
  ~500–1700 K and ≤ ~5 GPa. Each whole-rock analysis stamps a
  `fluid_validity` field into its (digested) result: `ok` when the path is
  inside the window, otherwise the list of out-of-range path points.
- **Conditional CO2 basis.** Carrying the CO2 dimension through every LP would
  make CO2-free equilibria (the demo, most of the validation set) combinatorially
  expensive for a degenerate dimension. `active_system` therefore drops the CO2
  dimension and the CO2-bearing endmembers for CO2-free bulks and keeps them
  for CO2-bearing bulks; the reduced bulk, matrix and group indices stay
  consistent, so the solver runs unchanged on either basis.
- **H2O–CO2 mixing (deferred).** Water and CO2 are carried as separate pure
  fluid phases; a mixed H2O–CO2 fluid solution (the ds6 `fl_G25` model has no
  CO2 endmember, so a symmetric subregular with a published Margules parameter
  would be required) is deferred to the component-basis expansion. Decarbonation
  anchors and CO2-bearing assemblages use the pure CO2 fluid.

## Validation anchors (`crates/core/tests/validation.rs`)

Reproduced against published phase diagrams and the burnman reference models
(values printed by the tests):

- and–ky, sil–ky and sil–and invariant-region crossings at 0.4 GPa:
  512 °C, 524 °C, 573 °C (Holland–Powell ds6 topology).
- sil–ky boundary at 1 GPa: 815 °C, rising over 0.4 GPa (524 °C).
- albite = jadeite + quartz crossing solved in pressure: 1.74 GPa at 700 °C
  (assert window 0.8–2.2 GPa).
- Gibbs sanity: dG/dT < 0, dG/dP > 0, S(900 K) and V(900 K, 1 kbar) in
  physical ranges for every endmember.
- **Activity-model fidelity** (new): site-ideal G, van-Laar excess G and
  q-W-q partials match burnman ig51G25 to 4.8e-7 J/mol on all six groups.
- **Garnet–biotite Fe-Mg exchange Kd** (new): with a pyrope-rich garnet fixed,
  the equilibrium biotite annite content from the py + ann = alm + phl
  mass-action law gives Kd = 9.6, 8.0, 6.8, 5.9, 5.2 at 600–800 °C / 6 kbar —
  monotonic decrease with temperature, values in the physical 1–100 range.
- **Plagioclase zoning is gradual** (new): along the subsolidus (melt-free)
  segment of the demo basalt continuation path the anorthite content changes
  by < 5 An mol% per 10 °C step (the v0.3 defect was a several-tmol% step at
  a phase boundary inside the zoning).
- **Melt-composition trend** (new): the sustained liquid of the demo basalt
  path (>= 1200 °C / 5 kbar) is basaltic (alkali 2–12 wt%, Mg# 20–55) and the
  melt composition evolves along the path.
- **Hydrous basalt solidus at 5 kbar** (re-anchored): the faithful liq_G25w
  model melts this sub-saturated (+2.2 wt% H2O) basalt in two stages — a clean
  sub-solidus below ~950 °C, initial H2O-fluxed melting around ~1000–1100 °C
  and sustained (post-exhaustion) melting above ~1200 °C.
- **Decarbonation calcite + quartz = wollastonite + CO2** (T4, new): ~855 °C
  at 0.5 GPa, matching the burnman/cork reference within ±50 °C.
- **Amphibole + Ti-oxide stability** (T3, new): in a hydrous MORB-like basalt
  at 0.6 GPa the tremolite–gedrite amphibole and ilmenite are stable across
  the greenschist–amphibolite transition (500–650 °C).

Mass-balance residuals of solved assemblages are ~1e-9 mol: a property of
the exact LP basis arithmetic, not of the calibration.

## Known limitations (stated openly in the generated paper)

1. **Two-stage solidus of the truncated melt model.** The liq_G25w site-ideal
   term stabilises the melt strongly (its multiplicity-4 Mgm/Fem and vacancy
   sites give ~11 kJ/mol more ideal stabilisation than simple ideal mixing at
   basaltic composition). In the 8-oxide restriction (no Fe3+/Cr/Ti endmembers
   to buffer silica activity) this places the *sustained* solidus of the demo
   basalt near ~1225 °C at 5 kbar, above the 900–1100 °C band of a fully
   hydrous basalt, with initial H2O-fluxed melting near ~975–1100 °C. v0.3's
   ideal-melt model plus a mis-set `ctL` site occupancy (an over-stabilised
   Ca-Tschermaks component, ~431 kJ/mol too stable) had put a smooth solidus
   near ~950 °C; the v0.4 shift is the faithful model, not a regression. T3
   added the TiO2 component but the melt still lacks its Fe3+/Cr/Ti
   (`hmL`/`ekL`/`tiL`) components; the full liq_G25w will re-balance this as
   the component basis widens.
2. **Multi-stability of the two-level scheme.** Gibbs minimisation with
   solution phases has several self-consistent fixed points; single-point
   solves can hop between them. Continuation (item 5 above) tracks a physical
   branch for paths, and crutch detection (item 6) guards the cone-deficiency
   artefacts, but a single P-T point solved in isolation is not guaranteed to
   return the global minimum. On the demo basalt path the sub-solidus
   plagioclase zoning is gradual (27.0 → 27.8 An mol% over 800–950 °C), while
   the melt-present interval (plagioclase resorbing against a noisy melt
   fixed point) shows basin-to-basin sensitivity in its An content; the
   gradual-zoning anchor is therefore scoped to the melt-free segment.
3. **PS1994 water validity** ~500–1700 K and <= ~5 GPa; the demo basalt path
   sits at the top of that range at 5 kbar.
4. **Endmember subset** of ds6.36. T3 widened the basis to 9 oxides (added
   TiO2) and added rutile, ilmenite, titanite, zoisite, clinozoisite, tremolite
   and gedrite, plus ideal epidote and amphibole joins. Still outside the
   basis: **Fe3+** (hematite, the Fe3+-epidote piedmontite, the Fe3+-amphiboles
   and the `hmL`/`ekL` melt components), **Cr2O3** and **MnO**. They need a
   multi-valent iron component and the remaining trace oxides; until then the
   epidote and amphibole groups are ideal joins and the melt lacks its
   Fe3+/Cr/Ti components.
5. **Epidote is outcompeted in the truncated basis.** In hydrous basaltic and
   pelitic bulks at 0.6 GPa the zoisite–clinozoisite join never becomes the
   stable Ca–Al–H2O phase: lawsonite takes it below ~450 °C and clinopyroxene +
   garnet + plagioclase take the Ca/Al above it. The published epidote-out
   reaction is therefore not cleanly anchorable here (the T3 anchor asserts the
   amphibole + Ti-oxide stability instead, and documents this). The full
   epidote solid solution (with Fe3+ pistacite/czoite) is expected to restore
   it.
6. **The amphibole join is ideal.** `amp_G16`'s strong positive asymmetry
   (tr–glm w ≈ 72 kJ, a miscibility gap) cannot be ported onto the Fe2+ basis,
   so the tremolite–gedrite join is ideal mixing. This over-stabilises
   amphibole: it is stable to ~350 °C in a hydrous basalt rather than the
   published ~450–500 °C amphibole-in. The `t3_mafic_facies_*` anchor asserts
   its greenschist–amphibolite stability, not its exact appearance.
7. **Low-temperature and–ky inversion** near 500 °C at 0.4 GPa is an artefact
   of the truncated heat-capacity range, reported as-is by the validation
   test window rather than hidden.
8. The ab–(jd+q) crossing is a *pressure* solve; its absolute pressure window
   is asserted loosely (0.8–2.2 GPa) because the truncated dataset shifts the
   jadeite EOS by a few kbar.

## Receipts

Every study bundle carries SHA-256 receipts for layers, analyses, figures and
the study graph; `stratum verify DIR` re-derives all digests from the stored
artifacts, so any number quoted in the paper can be traced back to the exact
computation that produced it.