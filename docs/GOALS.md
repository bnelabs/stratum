# Goals (R7, 2026-12-23)

1. **Solver:** variational inner solver shipped; every path row
   records all distinct basins. Done when validation + realworld
   pass with `basins` present in results. (Done R7.)
2. **AI at the heart:** MCP exposes `equilibrium_path` and
   `verify_bundle`; docs/AI.md states the basin/context rules.
   Done when a harness can run a path and verify it without the
   CLI. (Done R7.)
3. **Real cases only:** no synthetic-only claims. City campaign
   preserved in examples/cities; next run 700-1300 °C, 11 steps,
   with local analyses where available. (Open.)
4. **Competitors:** docs/COMPETITORS.md honest table; next:
   burnman cross-check of one full basalt path (not just partials).
   (Open.)
5. **Release:** 1.1.0-wip stays WIP until R4b/R5/R6 equivalents
   land, Linux binaries built by hand, single branch, `git status`
   clean, tests run with `taskset -c 0-3 --test-threads=1` so the
   board stays under 70 °C. (Open.)
