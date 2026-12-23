use std::path::PathBuf;

#[test]
fn city_studies_are_valid_study_docs() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/cities");
    let mut found = 0;
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().and_then(|e| e.to_str()) != Some("json") {
            continue;
        }
        let doc = stratum_core::types::StudyDoc::load(&path)
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        assert_eq!(doc.format, "stratum-study/1");
        assert_eq!(doc.layers.len(), 4, "{} layers", path.display());
        assert_eq!(doc.analyses.len(), 1, "{} analyses", path.display());
        found += 1;
    }
    assert_eq!(found, 12, "expected the 12-city campaign");
}
