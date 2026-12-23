# City campaign (2026-12-23, R7 record)

12 hand-picked localities (2 per country, volcanic arc + quiet craton
for contrast), each a 4-layer study: USGS M2+ seismicity within
100 km, Copernicus GLO-30 DEM window, bundled GVP + plate boundaries,
and one equilibrium path (700-900 °C, 4 kbar, 3 steps) for a
**literature-average** rock. Studies are preserved in
`examples/cities/*.study.json`; rerun with `tools/cities/run.sh`.

All 12 ran, verified 7/7 receipts, and produced a paper. That proves
the pipeline works globally. It does not prove the thermodynamics:
the rocks are literature averages, not local analyses, and 3 points
over 200 °C cannot locate a solidus.

Measured (from the bundles, re-derived 2026-12-23):

| city | rock | melt >0.5 wt% first at | max melt wt% | largest An step |
|---|---|---|---|---|
| italy-naples | Vesuvius tephrite | 800 °C | 17.0 | **71** |
| italy-catania | Etna hawaiite | 900 °C | 11.0 | 20 |
| brazil-brasilia | mafic granulite | 900 °C | 19.9 | 26 |
| russia-moscow | granite-gneiss | 900 °C | 23.5 | 2 |
| brazil-saopaulo | TTG gneiss | - | 0.0 | 1 |
| china-beijing | sanbonite-granulite | - | 0.0 | 0 |
| china-tengchong | basaltic andesite | - | 0.0 | 8 |
| russia-petropavlovsk | Klyuchevskoy basalt | - | 0.0 | 4 |
| turkey-istanbul | Marmara pelite | - | 0.0 | 0 |
| turkey-kayseri | Erciyes andesite | - | 0.0 | 1 |
| usa-anchorage | Aleutian basaltic andesite | - | 0.0 | 2 |
| usa-seattle | Rainier andesite | - | 0.0 | 6 |

Findings, not excuses:

1. **Naples An 72.6 -> 1.8 -> 72.9** across 700/800/900 °C. That is a
   basin hop, not zoning. The two-level scheme is multi-stable; the
   path now records every basin per row (`basins` in results) instead
   of pretending one is true everywhere.
2. **Dry basalts (Klyuchevskoy, Anchorage, Rainier) show no melt by
   900 °C** — expected, their solidus is higher. The campaign design
   (top 900 °C) could not test it. Next run: 700-1300 °C, 11 steps.
3. **Quartz + olivine coexisting** in several basaltic bulks at
   700 °C. Subsolidus, possible — but a flag to check against
   experimental data, not a pass.
4. Runner bugs found by the campaign itself: DEM tile names need
   `N40_00_E014_00` zero-padding; `LayerSource` is externally tagged
   (`{"Live": {...}}`) while analyses/figures use `kind` — mixed
   tagging is a real UX inconsistency for AI harnesses.
