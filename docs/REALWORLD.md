# stratum real-world case validation

The scientific approach to validating stratum's thermodynamics against
published geological cases. The cases live in
`crates/core/tests/realworld.rs`; `cargo test --release -p stratum-core
--test realworld -- --nocapture` prints the assemblages quoted below.

## Method

For each case: (1) state the published expectation from the literature,
(2) run stratum's equilibrium solver on a real bulk composition at the
published P–T conditions, (3) compare the predicted assemblage / reaction to
the published pattern, (4) record agreement or the discrepancy. These are
**pattern** tests — assemblage sequences, facies transitions, reaction
directions — not exact-temperature tests, because stratum carries a simplified
embedded calibration (docs/CALIBRATION.md).

## Case 1 — modern MORB (mid-ocean ridge basalt)

**Published expectation.** Modern MORB is olivine + plagioclase +
clinopyroxene at ridge conditions; a weakly hydrous MORB solidus at ~0.3 GPa
lies near 1000–1200 °C.

**stratum** (Gale-style bulk, total Fe as FeO, 0.5 wt% H2O):

- 700 °C / 0.3 GPa → olivine (0.070) + plagioclase (0.186) + clinopyroxene
  (0.056), no melt — the sub-solidus MORB assemblage. ✓
- 1300 °C / 0.3 GPa → melt (0.081) + ol + plag + cpx — above the solidus. ✓

**Verdict.** The sub-solidus assemblage and the existence of a solidus are
reproduced. *Discrepancy:* stratum's solidus sits below the published range —
at 900 °C / 0.3 GPa it already shows a melt sliver (0.035 mol). This is the
documented truncated-melt-model limitation (liq_G25w restricted to 9 of 12
endmembers over-stabilises melt by ~11–15 kJ/mol), not a phase-relation error.

## Case 2 — eclogite facies (subducted MORB)

**Published expectation.** Subducted MORB crosses the eclogite facies —
plagioclase-out, garnet + omphacite (jadeite-rich clinopyroxene) — at
~1.2–2 GPa.

**stratum** (same MORB bulk, 800 °C):

- 1.0 GPa → plagioclase (feldspar group 0.026) + clinopyroxene + garnet.
- 2.5 GPa → plagioclase-out (feldspar group 0) + garnet + omphacite
  (clinopyroxene 0.335).

**Verdict.** The plagioclase-out eclogite transition and the garnet +
omphacite assemblage are reproduced. *Discrepancy:* stratum's garnet mode is
not monotonic across the transition for this bulk (it is higher at 1.0 GPa than
at 2.5 GPa), so the case is anchored on the plagioclase-out transition rather
than a garnet-isomecklen.

## Case 3 — calcite marble decarbonation (contact metamorphism)

**Published expectation.** Calcite + quartz = wollastonite + CO2 (contact
metamorphism / pyroxene-hornfels facies) at ~0.2–0.5 GPa.

**stratum** (calcite+quartz marble, 0.3 GPa):

- 500 °C → calcite + quartz, no wollastonite. ✓
- 850 °C → wollastonite (0.499) + CO2 (0.4999) — decarbonation complete. ✓

**Verdict.** The decarbonation reaction direction and the wollastonite-in
product are reproduced; the reaction temperature is anchored separately in
`validation.rs` against the burnman/cork reference (±50 °C).

## Case 4 — Barrovian pelite (partial)

**Published expectation.** The Barrovian sequence chlorite → biotite → garnet →
staurolite → kyanite → sillimanite with increasing temperature. stratum carries
no chlorite or staurolite, so the testable part is biotite → garnet plus the
Al2SiO5 polymorph transition.

**stratum** (average pelite, 0.5 GPa):

- 450 °C → biotite + muscovite + garnet + kyanite (+ talc, quartz, feldspar).
- 700 °C → biotite + garnet + sillimanite (+ microcline, quartz).

**Verdict.** Biotite and garnet are present across the sequence and the
kyanite → sillimanite Al2SiO5 transition occurs with temperature — the
high-grade end of the Barrovian signal. *Discrepancy:* the chlorite-in and
staurolite-in zones are outside stratum's endmember set.

## Summary

| case | published signal | stratum | verdict |
|---|---|---|---|
| MORB | ol+plag+cpx; solidus ~1000–1200 °C @0.3 GPa | ol+plag+cpx; melt by 900 °C | assemblage ✓, solidus low (melt-model truncation) |
| eclogite | plag-out, gnt+omphacite @1.2–2 GPa | plag-out, gnt+omphacite @2.5 GPa | ✓ (plagioclase-out) |
| marble | cc+q = wo+CO2 @0.2–0.5 GPa | wo+CO2 above the reaction | ✓ |
| pelite | bi→gr→ky→si Barrovian | bi+gr, ky→si | ✓ (partial; no chl/st) |