// Written for solidcorex. Apache-2.0.
//! A recorded call identifies its operands by role. Two roles can name the same file.
#![allow(clippy::unwrap_used)]

use std::path::Path;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_rig::calls::{InputError, Judge, Verdict, load, replay};

fn cube(file: &Path, side: f64) {
    let doc = Document::default();
    let size = Length::from_mm(side);
    let body = scx_make::block(&Frame::WORLD, [size; 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    std::fs::write(file, scx_record::encode(&body).unwrap()).unwrap();
}

#[test]
fn load_rejects_a_repeated_role_in_either_order() {
    let root = Path::new(env!("CARGO_TARGET_TMPDIR")).join("role_repeat");
    std::fs::create_dir_all(&root).unwrap();
    cube(&root.join("small.scxb"), 2.0);
    cube(&root.join("large.scxb"), 3.0);
    // Only the call reads the STEP syntax. Loading reads the text.
    std::fs::write(root.join("a.step"), "/* first */").unwrap();
    std::fs::write(root.join("b.step"), "/* second */").unwrap();

    for (op, role, a, b) in [
        ("mass", "body", "small.scxb", "large.scxb"),
        ("step_import", "text", "a.step", "b.step"),
        ("mass", "body", "small.scxb", "a.step"),
        ("boolean", "a", "small.scxb", "small.scxb"),
    ] {
        for (first, second) in [(a, b), (b, a)] {
            let case = format!(
                r#"{{"op":"{op}","operands":[
                    {{"role":"{role}","file":"{first}"}},
                    {{"role":"{role}","file":"{second}"}}]}}"#
            );
            std::fs::write(root.join("case.json"), case).unwrap();
            assert_eq!(
                load(&root, "case.json").unwrap_err(),
                InputError(format!(
                    "duplicate operand role {role}: {first}, then {second}"
                ))
            );
        }
    }
}

#[test]
fn distinct_roles_can_share_a_file_and_volume_changes_stay_advisory() {
    let root = Path::new(env!("CARGO_TARGET_TMPDIR")).join("shared_file");
    std::fs::create_dir_all(&root).unwrap();
    cube(&root.join("cube.scxb"), 2.0);
    let union = r#"{"op":"boolean","options":{"op":"Union"},"expect":{"outcome":"ok"},"operands":[
        {"role":"a","file":"cube.scxb"},{"role":"b","file":"cube.scxb"}]}"#;
    std::fs::write(root.join("union.json"), union).unwrap();
    let union = replay(&root, "union.json", Judge::Full).judged;
    assert_eq!(union.verdict, Verdict::Pass);

    let mass = r#"{"op":"mass","operands":[{"role":"body","file":"cube.scxb"}],
        "options":{"accuracy":1e-8,"density":1.0,"about":null},
        "expect":{"outcome":"ok"},"recorded":{"volume":9.0}}"#;
    std::fs::write(root.join("mass.json"), mass).unwrap();
    let mass = replay(&root, "mass.json", Judge::Full).judged;
    assert_eq!(mass.verdict, Verdict::Pass);
    assert!(mass.changed.iter().any(|c| c.starts_with("volume ")));
}
