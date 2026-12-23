//! Regression tests for the figure writers (`stratum-viz`).
//!
//! The figures are the paper's evidence panels: a silent misprojection, an
//! unescaped source-derived label or a raster stretched over the wrong
//! extent is a wrong number in print. Every assertion here is about
//! geometry or escaping a consumer can see.

use stratum_viz::charts::{line_chart, map_panel, MapLines, MapPoints, MapRaster, Series};

#[test]
fn line_chart_is_wellformed_and_escapes_source_labels() {
    let s = Series::new("plagioclase <An> & melt", 0, vec![(0.0, 1.0), (10.0, 5.0)]);
    let svg = line_chart("Zoning *study*", "T (C)", "An mol%", &[s]).unwrap();
    assert!(svg.starts_with("<?xml"), "not an SVG document");
    assert!(svg.contains("<svg xmlns=\"http://www.w3.org/2000/svg\""));
    // source-derived legend label must arrive escaped, not as markup
    assert!(
        svg.contains("plagioclase &lt;An&gt; &amp; melt"),
        "legend label not escaped"
    );
    assert!(
        !svg.contains(">plagioclase <An> & melt<"),
        "raw label leaked into the document"
    );
    // axis labels go through the same escaping
    assert!(svg.contains("T (C)"), "x label missing");
    assert!(svg.contains("An mol%"), "y label missing");
}

#[test]
fn line_chart_rejects_empty_input() {
    assert!(line_chart("t", "x", "y", &[]).is_err());
    assert!(line_chart("t", "x", "y", &[Series::new("x", 0, vec![])]).is_err());
}

#[test]
fn error_bars_extend_the_rendered_range() {
    let plain = line_chart("t", "x", "y", &[Series::new("x", 0, vec![(0.0, 0.0), (10.0, 10.0)])])
        .unwrap();
    let mut err = Series::new("x", 0, vec![(0.0, 0.0), (10.0, 10.0)]);
    err.errors[1] = Some((0.0, 90.0));
    let barred = line_chart("t", "x", "y", &[err]).unwrap();
    // a +90 error bar on the hot point rescales the y axis; the rendered
    // geometry must move, otherwise the errors are decorative
    assert_ne!(plain, barred, "error bars did not change the rendering");
    assert!(barred.starts_with("<?xml"));
}

#[test]
fn map_panel_raster_covers_its_bbox_not_the_figure_extent() {
    // extent 0..10 in both axes over 760x520:
    //   px(lon) = (lon / 10) * 760 ; py(lat) = 520 - (lat / 10) * 520
    // bbox (2,2)-(4,4) must land at x=152 y=312 with size 152x104.
    let raster = MapRaster {
        png: vec![1, 2, 3],
        west: 2.0,
        south: 2.0,
        east: 4.0,
        north: 4.0,
    };
    let svg = map_panel("t", 0.0, 0.0, 10.0, 10.0, &[], &[], Some(&raster)).unwrap();
    let img = svg
        .lines()
        .find(|l| l.contains("data:image/png"))
        .expect("raster image element");
    assert!(img.contains("x=\"152\""), "bbox west not projected: {img}");
    assert!(img.contains("y=\"312\""), "bbox north not projected: {img}");
    assert!(img.contains("width=\"152\""), "bbox east not projected: {img}");
    assert!(img.contains("height=\"104\""), "bbox south not projected: {img}");
    // the whole-extent fallback (x=0 y=0 w=760 h=520) must not appear on
    // the image element — that was the pre-R1 packed-bundle behaviour
    assert!(
        !img.contains("width=\"760\""),
        "raster fell back to the whole extent: {img}"
    );
}

#[test]
fn map_panel_projects_points_skips_outside_and_validates_extent() {
    let pts = vec![MapPoints {
        color_index: 0,
        points: vec![(5.0, 5.0, "Etna".into()), (50.0, 50.0, "out".into())],
    }];
    let svg = map_panel("t", 0.0, 0.0, 10.0, 10.0, &pts, &[], None).unwrap();
    // (lon 5, lat 5) -> px=380, py=260; the (50,50) point is outside
    assert!(svg.contains("cx=\"380\"") && svg.contains("cy=\"260\""));
    assert!(!svg.contains("cx=\"3800\""), "out-of-extent point drawn");
    let lines = vec![MapLines {
        color: "#ff0000",
        polylines: vec![vec![(1.0, 1.0), (2.0, 2.0)]],
    }];
    let svg2 = map_panel("t", 0.0, 0.0, 10.0, 10.0, &[], &lines, None).unwrap();
    assert!(svg2.contains("<polyline"), "trace not drawn");
    // degenerate extents are rejected, not silently inverted
    assert!(map_panel("t", 10.0, 0.0, 0.0, 10.0, &[], &[], None).is_err());
    assert!(map_panel("t", 0.0, 10.0, 10.0, 0.0, &[], &[], None).is_err());
}
