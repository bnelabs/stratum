# stratum tutorial — from a STAC search to a compiled paper

One worked example, end to end, that a fresh session can reproduce by following
only this document. It searches a public STAC catalogue for scenes over Mount
Etna, reads a Copernicus DEM window out of one, runs the bundled Etna/Toluca
study, packs a viewer bundle, compiles the paper and verifies the receipt chain.

There is no CI, so every step is a plain command you run yourself — on the
build server or on a Mac with a Rust toolchain.

## 0. Build

```sh
just build          # = cargo build --release --workspace
export PATH="$PWD/target/release:$PATH"
```

`just ci` runs the whole release gate (build + test + demo + verify) if you
want to check the tree first. It is the no-CI pipeline and is meant to be run
by hand on both the build server and the Mac.

## 1. Find scenes with STAC

`stratum stac` queries a public STAC API for items overlapping a bbox. Etna
sits at about 14.5°E, 37.75°N:

```sh
stratum stac 14.0 37.5 15.0 38.0 --limit 5
```

It prints one line per item — `datetime  collection  bbox  href`. The `href`
is a COG/GeoTIFF URL you read in the next step. Add `--collection C` to narrow
to one collection or `--endpoint URL` to query a different STAC API.

## 2. Read a COG window

`stratum cog` reads a window of a COG/GeoTIFF — including the Copernicus GLO-30
float32 tiles that use the libtiff floating-point predictor (TIFF tag 317 = 3)
— and renders it to a PNG:

```sh
stratum cog --url <href-from-step-1> \
    --west 14.0 --south 37.5 --east 15.0 --north 38.0 \
    --grid 512 --out out/cog
```

Writes `out/cog/cog.png` and reports the decoded elevation range.

## 3. Run a study

The bundled vertical slice couples live seismicity (NASA EONET, USGS), plate
boundaries, a DEM (Copernicus GLO-30 COG), reflectance (Sentinel-2 COG, MODIS
truecolor via NASA GIBS) and two whole-rock equilibrium paths (Nevado de
Toluca, hydrous basalt):

```sh
stratum demo --out out/demo
```

It writes a self-contained, replayable bundle to `out/demo/`:

```
out/demo/
  study.json      the study document (layers, analyses, figures)
  results.json    every analysis result table
  receipts.json   the receipt chain (see step 6)
  layers/         one pinned JSON (+ optional raster PNG) per layer
  figures/        one SVG per figure
  paper.pdf       the compiled paper
```

A ~2.6-minute run on the 24-core build server (the equilibrium paths run
concurrently; each point is an exact column-generation LP). To run your own
study instead, write a `STUDY.json` and `stratum run STUDY.json --out out/<bundle>`.

## 4. Pack a viewer bundle

```sh
stratum pack out/demo --out bundle.json
```

Collapses every layer — points, polylines and base64 rasters — into one
portable JSON (~1.4 MB for the bundled demo) that the wasm viewer, the native
GUI and the MCP server all consume.

## 5. Compile the paper

```sh
stratum paper out/demo --out paper.pdf
```

The demo already wrote `out/demo/paper.pdf`; this recompiles it on demand from
the bundle.

## 6. Verify the receipt chain

```sh
stratum verify out/demo
# verified 17 of 17 receipts
```

### The receipt chain, explained

Every step that produces a number writes a **receipt**
(`stratum_core::receipt::make_receipt`):

- it records the step id, the producer kind (`stratum-data/1` for layers,
  `stratum-gibbs/1` for analyses, `stratum-viz/1` for figures, …), the
  canonical JSON of its **inputs** and of its **outputs**, and a SHA-256 of
  each;
- `stratum verify` re-reads the bundle, recomputes each input/output digest and
  checks it against the stored receipt, so any drift between a published number
  and the artifact behind it is caught;
- the paper's figures and numbers cite the receipt that produced them, so
  "every number in a paper traces to a receipt" holds by construction.

That chain is what makes a study replayable: re-running the same inputs
reproduces the same hashes, and a mismatch localises exactly which step changed.

## 7. Look at it

```sh
stratum-gui bundle.json                              # native map view
stratum-gui bundle.json --globe                      # native globe view
stratum-gui bundle.json --globe --screenshot shot.png  # headless GPU capture
stratum globe out/demo --out globe.png               # software globe, no GPU
stratum serve out/demo --web web --port 8622         # wasm browser viewer
stratum mcp                                          # MCP stdio server
```

The native GUI (`stratum-gui`) renders through egui/wgpu on the real GPU; on an
Apple M1 that is the Metal backend. `--screenshot` captures one rendered frame
and exits, so a GPU capture is scriptable. See `docs/VIEWERS.md` for the
machine details and the committed map/globe captures.