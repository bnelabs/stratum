# Competitors — what stratum is and is not better at

Compared on real capabilities, not on synthetic benchmarks. Every
row is checked against the source in docs/CALIBRATION.md or the
project's own docs; where a claim is unmeasured it says so.

| | stratum | Perple_X | THERMOCALC | burnman | MELTS / pMELTS |
|---|---|---|---|---|---|
| Engine | Rust, two-level LP + variational inner (R7) | Gibbs minimisation, C/Fortran | Gibbs minimisation, Fortran | Python | Gibbs minimisation, Java/Fortran |
| Thermo data | ds6.36 / HP2011, embedded | Own dataset (HP92 etc.), editable | ds6.36 | ds6.36 (stratum's source) | Own melt dataset |
| Solution models | asymmetric igG25, site-ideal; amphibole/epidote **ideal joins** | Extensive, user-editable | Extensive | ig51G25 (stratum's source) | Melt only |
| Scope | Metamorphic + hydrous melt | Metamorphic, P-T-X, pseudosections | Metamorphic, single volume | Mantle, melt, dynamics | Magmatic melt, fractionation |
| Live earth data | USGS, GIBS, STAC, COG DEM, EONET | None | None | None | None |
| AI harness | MCP stdio, receipts, study JSON | None (GUI/CLI) | None | Python API | None |
| Paper output | typst PDF, receipt appendix | Plots only | Plots only | Plots only | Plots only |
| Install | One static binary | Build + dataset setup | Licence + dataset | Python env | Java / build |

Honest positioning:

- **Thermodynamics:** stratum is a subset of Perple_X/THERMOCALC.
  Fewer phases, ideal amphibole/epidote joins, truncated melt
  (9 of 12 endmembers), no Cr/Mn/Fe3+, no H2O-CO2 mixing. Where they
  disagree, they are more likely right. Do not claim superiority
  on phase equilibria alone.
- **Workbench:** stratum is the only one that goes live data ->
  equilibrium -> figures -> citable PDF with SHA-256 receipts, in
  one binary, driven by an AI harness. That is the claim to defend.
- **Validation:** stratum's anchors are in crates/core/tests
  (12 validation, 4 realworld, 12 cities). Perple_X/THERMOCALC
  anchors are published phase diagrams; burnman reference numbers
  are the local check (docs/CALIBRATION.md). Cross-checking stratum
  against burnman on the same bulk is the cheapest real comparison
  and is still only done for solution-model partials, not full
  paths — a known gap.
