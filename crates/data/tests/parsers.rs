//! Regression tests for the offline GeoJSON parser (`stratum-data`).
//!
//! Live feeds are unpinnable in tests, but their parsing is pure: this is
//! where a coordinate-order swap or a silently dropped feature would hide.

use stratum_data::live::parse_geojson;

#[test]
fn parses_features_with_lon_lat_order_and_labels() {
    let feed = serde_json::json!({
        "type": "FeatureCollection",
        "features": [
            {
                "type": "Feature",
                "geometry": { "type": "Point", "coordinates": [14.997, 37.748] },
                "properties": { "place": "Etna", "mag": 2.5 }
            },
            {
                "type": "Feature",
                "geometry": { "type": "Point", "coordinates": [-122.0, 44.0] },
                "properties": { "name": "Anonymous" }
            }
        ]
    });
    let layer = parse_geojson(serde_json::to_vec(&feed).unwrap().as_slice()).unwrap();
    assert_eq!(layer.points.len(), 2);
    // GeoJSON is [longitude, latitude]: a swap would put Etna in the
    // southern hemisphere
    assert!((layer.points[0].lat - 37.748).abs() < 1e-9);
    assert!((layer.points[0].lon - 14.997).abs() < 1e-9);
    assert_eq!(layer.points[0].label, "Etna");
    assert_eq!(layer.points[0].magnitude, Some(2.5));
    assert_eq!(layer.points[1].label, "Anonymous");
    assert_eq!(layer.points[1].magnitude, None);
}

#[test]
fn malformed_features_are_errors_or_skips_never_silent_drops() {
    // missing geometry array -> hard error
    let feed = serde_json::json!({ "features": [ { "properties": {} } ] });
    let err = parse_geojson(serde_json::to_vec(&feed).unwrap().as_slice()).unwrap_err();
    assert!(err.contains("geometry"), "{err}");

    // non-numeric coordinates -> skipped, not misread as zero-zero
    let feed = serde_json::json!({
        "features": [
            { "geometry": { "coordinates": [["a", "b"]] }, "properties": {} },
            { "geometry": { "coordinates": [1.0, 2.0] }, "properties": {} }
        ]
    });
    let layer = parse_geojson(serde_json::to_vec(&feed).unwrap().as_slice()).unwrap();
    assert_eq!(layer.points.len(), 1, "bad coordinates must skip, not zero-fill");
    assert!((layer.points[0].lat - 2.0).abs() < 1e-9);

    // no features array at all -> error
    let err = parse_geojson(b"{\"type\":\"FeatureCollection\"}").unwrap_err();
    assert!(err.contains("features"), "{err}");

    // label fallback chain
    let feed = serde_json::json!({
        "features": [ { "geometry": { "coordinates": [0.0, 0.0] }, "properties": {} } ]
    });
    let layer = parse_geojson(serde_json::to_vec(&feed).unwrap().as_slice()).unwrap();
    assert_eq!(layer.points[0].label, "event");
}
