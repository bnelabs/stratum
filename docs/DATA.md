# stratum public data sources

Every public data source stratum pulls, where it comes from, on what terms, and
how it reaches the map — so a reader never has to leave the app for the data.

| source | what | endpoint | license / terms | layer type |
|---|---|---|---|---|
| USGS FDSN | earthquakes M2+ | `earthquake.usgs.gov/fdsnws/event/1/query` | USGS public domain | Live (GeoJSON points) |
| NASA EONET | open volcano events | `eonet.gsfc.nasa.gov/api/v3/events` | NASA public | Live (points) |
| NASA GIBS | MODIS truecolor imagery | `gibs.earthdata.nasa.gov/wmts/...` | NASA public domain | GibsImagery (raster) |
| AWS Terrain Tiles / SRTM30 | terrain hillshade | `s3.amazonaws.com/elevation-tiles-prod/terrarium`, `api.opentopodata.org/v1/srtm30m` | public domain (SRTM) | Terrarium (raster) |
| Copernicus DEM GLO-30 | 30 m DEM | `copernicus-dem-30m.s3.amazonaws.com/...` (AWS Open Data) | Copernicus DEM / ESA, open access | CogDem (COG raster) |
| Element 84 Earth Search | STAC search (Sentinel-2 etc.) | `earth-search.aws.element84.com/v1/search` | Sentinel-2 / ESA open | Live STAC + CogDem |
| Macrostrat | stratigraphic columns / units | `macrostrat.org/api/v2/...` | Macrostrat (see its terms) | Live (points) |
| Smithsonian GVP | Holocene volcanoes | bundled catalogue | Smithsonian GVP | Bundled |
| Bird (2003) | plate boundaries | bundled catalogue | Bird (2003) | Bundled |

## How a source reaches the map

1. `stratum demo` / `stratum run` resolve each layer (`stratum_data::load_layer`),
   pin it (SHA-256) and write `layers/<id>.json` carrying the layer's
   **source / endpoint / license / citation / sha256** metadata.
2. `stratum pack` collapses the pinned layers — points, polylines, base64
   rasters **and the same metadata** — into one portable `bundle.json`.
3. The viewers (`stratum serve` wasm, `stratum-gui`) render the layers on the
   map. Clicking a layer in the GUI shows its full metadata (source, endpoint,
   license, sha256, bbox, citation), so the data is "dressed on the map" with
   all of its meta details inside the app.
4. `stratum mcp` exposes the same layers and provenance as data for agents.

## Adding a source

A new public source is a `LayerSource` variant (or a `Live` / STAC URL) plus a
`source_meta` entry in `crates/data/src/lib.rs`, so its provenance travels with
it. No viewer changes are needed — the metadata is simply more fields in the
bundle.