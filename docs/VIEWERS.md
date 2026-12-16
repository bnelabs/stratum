# stratum viewers (v0.2, unchanged interface in v0.3)

Three ways to look at a study bundle, all fed by the same layer JSON that the
paper and the MCP server consume. Nothing re-derives data: viewers only render
what `stratum run` / `stratum demo` already wrote to the bundle directory.

## 1. WASM browser viewer (`stratum serve`)

```
stratum pack out/<bundle> --out bundle.json     # optional; serve packs in memory
stratum serve out/<bundle> --web web --port 8622
# open http://127.0.0.1:8622/
```

- `web/index.html` + `crates/web` compiled to `wasm32-unknown-unknown`.
- Interactive equirectangular canvas map: drag to pan, wheel to zoom,
  per-layer checkboxes. Raster backdrops (SRTM hillshade, MODIS truecolor)
  are decoded in Rust and blitted through an `ImageData`; points and
  polylines are drawn with the canvas 2D API from the same Rust module.
- The static server is ~80 lines of `std::net::TcpListener` in
  `crates/cli/src/tools.rs`: it serves `web/` plus a freshly packed
  `bundle.json`. No threads, no dependencies.
- Rebuild the wasm after changing `crates/web`:

```
cargo build -p stratum-web --release --target wasm32-unknown-unknown
wasm-bindgen target/wasm32-unknown-unknown/release/stratum_web.wasm \
    --out-dir web --target web
```

Verified end-to-end in Chrome via an SSH port-forward (raster backdrop, live
USGS seismicity, plate boundaries, layer toggles all render).

## 2. Native desktop window (`stratum-gui`)

```
stratum-gui bundle.json          # map view
stratum-gui bundle.json --globe  # start on the globe
stratum-gui bundle.json --globe --screenshot out.png   # capture one frame + exit
```

- `crates/gui`: egui + eframe (winit/wgpu). Side panel toggles layers;
  central panel shows the first visible raster layer as an equirectangular
  backdrop with point/polyline overlays in bundle space; "render globe"
  switches to the software orthographic globe.
- `--screenshot OUT.png` requests a single rendered frame through egui's
  `ViewportCommand::Screenshot` (egui 0.31 delivers it as
  `Event::Screenshot`), encodes it with `stratum_view::encode_png_rgb` and
  closes the window, so a real-GPU capture is scriptable with no screen
  interaction.
- **Verified on a real GPU machine: an Apple M1, macOS 27.2, Metal 4.** The
  egui/wgpu window renders through the Metal backend; the captured map and
  globe views are committed as [`gui-map.png`](gui-map.png) and
  [`gui-globe.png`](gui-globe.png) (2360×1498, Retina 2×). The machine is an
  Apple M1 (8-core, 16 GiB) running macOS 27.2 with Metal 4; this closes the
  v0.3 gap "the egui GUI has never run on a real GPU machine." It was
  previously also verified headless on the build server under Xvfb with
  `import -window root`.

## 3. Headless globe renderer (`stratum globe`)

```
stratum globe out/<bundle> --out globe.png --lon 15 --lat 38 --size 720 \
    [--raster LAYER_ID]
```

- `crates/view` rasterizes an orthographic projection in pure Rust:
  inverse Snyder orthographic for texture lookup, Lambert shading with a
  northwest light, Bresenham polylines and disk points for the front
  hemisphere. Output is a PNG, so it is verifiable on a machine with no GPU
  and no display — which is exactly where v0.2 is built.
- `--raster` wraps a bundle raster (SRTM/MODIS/Sentinel-2 COG window) around
  the sphere. In v0.3 the bundle can additionally carry a Sentinel-2 COG
  window as a raster backdrop; the viewers need no changes because a raster
  is always just `{png, bbox}` in the bundle.

## Design note: why a software globe instead of a GPU globe

The original v0.2 plan called for an egui+wgpu globe with live shading. The
build server is headless and has no CI, so a GPU-only viewer would be
unverifiable between commits. `stratum-view` therefore rasterizes the globe
in software; the egui window blits the result (and the same projection code
feeds the wasm viewer). When a GPU machine enters the picture, swapping the
software rasterizer for a wgpu pipeline touches `crates/view` only — the
bundle format and the layer model do not change.

## Layer model

`stratum pack` serializes each bundle layer as
`{id, title, citation, color, points[[lat,lon]], polylines, raster_b64,
raster_bbox}`. Rasters are base64 PNG inside the bundle JSON so a study is
one portable file (1.4 MB for the bundled Etna/Toluca demo).