// Written for solidcorex. Apache-2.0.
//! Shells, drafts and the faces and edges a point picks in the case lab (`scx_lab::hollow`, rows
//! PF7686 to PF7690), on a plain block with closed volumes; a pick that means no face or two is
//! refused by name.

use scx_lab::run::{ModeReport, run};
use scx_lab::{Mode, Point, load};

/// A 20 x 20 x 10 block at the origin as `b`, then `rest`, in both modes.
fn block(rest: &str) -> Vec<ModeReport> {
    let source = format!(
        "describe(\"block\", \"a block edited\");\n\
         let g = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);\n\
         let b = box(g, 20.0, 20.0, 10.0);\n{rest}"
    );
    let case = load(&source, &Point::new()).unwrap_or_else(|e| panic!("{e}"));
    run(&case, &Mode::BOTH).modes
}

/// `rest` builds a clean body of volume `want` in both modes.
fn builds(rest: &str, want: f64) {
    for m in block(rest) {
        assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
        let v = m.volume.map_or(f64::NAN, |(v, _)| v);
        // the lab integrates to 1e-10 relative
        assert!((v - want).abs() <= 1e-8 * want, "volume {v}, not {want}");
    }
}

/// `rest` is refused as `name` in both modes.
fn refused(rest: &str, name: &str) {
    for m in block(rest) {
        assert_eq!(m.not_made.map(|n| n.name), Some(name.to_string()), "{rest}");
    }
}

#[test]
fn a_shell_keeps_its_wall_inside_the_faces_and_opens_those_picked() {
    // open at the top: the void is 18 x 18 x 9; closed: 18 x 18 x 8
    builds(
        "show(shell(b, [[10.0, 10.0, 10.0]], 1.0));",
        4000.0 - 2916.0,
    );
    builds("show(shell(b, [], 1.0));", 4000.0 - 2592.0);
}

#[test]
fn a_draft_leans_the_faces_picked_in_for_a_positive_angle() {
    // the wall x 20 turned about its foot: a wedge 10 high, 10 tan 10 deep, 20 long
    let wedge = 0.5 * 10.0 * 10.0 * scx_num::fmath::tan(10_f64.to_radians()) * 20.0;
    builds(
        "show(draft(b, [[20.0, 10.0, 5.0]], g, 10.0));",
        4000.0 - wedge,
    );
    builds(
        "show(draft(b, [[20.0, 10.0, 5.0]], g, -10.0));",
        4000.0 + wedge,
    );
}

#[test]
fn a_round_takes_the_edges_at_the_points() {
    // two of the four upright edges, one named twice
    let k = 1.0 - core::f64::consts::FRAC_PI_4;
    builds(
        "show(round(b, edges_at([[0.0, 0.0, 5.0], [20.0, 20.0, 5.0], [0.0, 0.0, 6.0]]), 2.0));",
        4000.0 - 2.0 * k * 4.0 * 10.0,
    );
}

/// The outer edges of a face are one pick, its holes' rims left out (PF11176): the top's four, the
/// bore's rim sharp.
#[test]
fn a_round_takes_the_outline_of_the_face_at_a_point() {
    let k = 1.0 - core::f64::consts::FRAC_PI_4;
    let square = 5.0 / 3.0 - core::f64::consts::FRAC_PI_2;
    builds(
        "let c = subtract(b, cylinder(frame([10.0, 10.0, -1.0], [0.0, 0.0, 1.0]), 3.0, 12.0));\n\
         show(round(c, outline_at([[3.0, 3.0, 10.0]]), 1.0));",
        4000.0 - 90.0 * core::f64::consts::PI - (80.0 * k - 4.0 * square),
    );
    refused(
        "show(round(b, outline_at([[20.0, 3.0, 10.0]]), 1.0));",
        "lab_pick_undecided",
    );
}

#[test]
fn a_pick_that_means_no_face_or_two_is_refused() {
    refused(
        "show(shell(b, [[10.0, 10.0, 10.5]], 1.0));",
        "lab_pick_missed",
    );
    refused(
        "show(shell(b, [[20.0, 10.0, 10.0]], 1.0));",
        "lab_pick_undecided",
    );
    refused(
        "show(round(b, edges_at([[0.0, 0.0, 0.0]]), 1.0));",
        "lab_pick_undecided",
    );
}

/// What `rest` leaves unmet in the first mode.
fn unmet(rest: &str) -> Vec<String> {
    let first = block(rest).into_iter().next();
    first.map_or_default(|m| m.unmet)
}

#[test]
fn a_body_is_held_to_its_volume_and_its_count_of_solids() {
    let two = "let two = union(b, box(frame([40.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 10.0, 10.0, 10.0));\n\
               show(two);\n";
    assert_eq!(
        unmet(&format!(
            "{two}expect(two, #{{ volume: [5000.0, 0.01], solids: 2 }});\n\
             expect(b, #{{ volume: [4000.0, 0.01], solids: 1 }});"
        )),
        Vec::<String>::new()
    );
    // off by more than the allowance, on the shown shape and on one before it
    assert_eq!(
        unmet(&format!(
            "{two}expect(two, #{{ volume: [5000.02, 0.01], solids: 1 }});\n\
             expect(b, #{{ volume: [3999.98, 0.01] }});"
        ))
        .len(),
        3
    );
}

#[test]
fn an_expected_volume_needs_an_allowance() {
    for v in ["4000.0", "[4000.0]", "[4000.0, 0.0]"] {
        let source = format!(
            "describe(\"block\", \"a block\");\n\
             let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 20.0, 20.0, 10.0);\n\
             expect(b, #{{ volume: {v} }});\nshow(b);"
        );
        assert!(load(&source, &Point::new()).is_err(), "{v}");
    }
}
