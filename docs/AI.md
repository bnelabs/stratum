# AI harness contract

`stratum mcp` is an MCP stdio server (protocol 2024-11-05). Any
harness (pi, agy, codex, ...) attaches and drives the same engine
as the CLI. Tools:

| tool | input | output |
|---|---|---|
| `list_layers` | - | bundled + live layer sources |
| `fetch_layer` | `url` | sha256, point/polyline counts |
| `run_study` | `study_json`, `out_dir` | bundle summary |
| `equilibrium_path` | `oxides` (wt%), T/P range, `steps` | rows, each with `basins` |
| `verify_bundle` | `bundle_dir` | receipt verification result |
| `build_paper` | `bundle_dir`, `out_pdf` | PDF path |

Rules for the AI — these exist because the solver is multi-stable:

1. **Never report one basin as truth.** Every path row carries
   `basins`: coexisting equilibria with objective, melt wt% and
   An%. Pick by context — water content, deformation, cooling
   rate, locality, tectonic setting — and say which basin you
   picked and why. Lowest objective is a starting point, not a
   geological argument.
2. **Units are fixed:** T in °C, P in kbar, oxides in wt%, melt
   in wt% of bulk. Convert before calling; do not convert after.
3. **Trust receipts, not prose.** After `run_study`, call
   `verify_bundle` before quoting numbers. A number without a
   receipt is a guess.
4. **Stay in the model domain:** 10-oxide basis, PS1994 water
   500-1700 K / <=5 GPa, no Cr/Mn/Fe3+, H2O and CO2 as separate
   pure fluids. Outside that, say so instead of extrapolating.
5. **Study JSON tagging is mixed:** `LayerSource` is externally
   tagged (`{"Live": {...}}`); `Analysis`/`FigureSpec` use
   `kind`. See examples/cities/*.study.json for a working shape.
