// Written for solidcorex. Apache-2.0.
//! Placed copies, a thread and bodies side by side (PF9590), each held to its closed form.

use scx_lab::run::{ModeReport, run_mode};
use scx_lab::{Mode, Point, load};

fn run(script: &str) -> ModeReport {
    let source = format!(
        "describe(\"t\", \"t\");\nlet up = [0.0, 0.0, 1.0];\nlet x = [1.0, 0.0, 0.0];\n\
         {script}"
    );
    let case = load(&source, &Point::new()).unwrap_or_else(|e| unreachable!("{e}"));
    run_mode(&case, Mode::Sample)
}

fn clean(script: &str) -> ModeReport {
    let r = run(script);
    assert!(
        r.not_made.is_none() && r.findings.is_empty() && r.undecided == 0 && r.unmet.is_empty(),
        "{:?} {:?} {:?}",
        r.not_made,
        r.findings,
        r.unmet
    );
    r
}

/// A copy stands where it is put: a box cut out of its place leaves nothing beside it.
#[test]
fn a_copy_stands_where_it_is_put() {
    // 2 x 3 x 4 from (1, 0, 0): mirrored in x 5 it spans 7..9, moved by 6 the same, and scaled by
    // a half about the origin it is a box of 3 from (0.5, 0, 0)
    clean(
        "let b = box(frame([1.0, 0.0, 0.0], up, x), 2.0, 3.0, 4.0);
         let there = box(frame([7.0, 0.0, 0.0], up, x), 2.0, 3.0, 4.0);
         let m = mirrored(b, [5.0, 0.0, 0.0], x);
         expect(m, #{ check: \"clean\", volume: [24.0, 1e-9] });
         expect(intersect(m, there), #{ check: \"clean\", volume: [24.0, 1e-6] });
         let s = moved(b, [6.0, 0.0, 0.0]);
         expect(intersect(s, there), #{ check: \"clean\", volume: [24.0, 1e-6] });
         let h = scaled(b, [0.0, 0.0, 0.0], 0.5);
         expect(h, #{ check: \"clean\", volume: [3.0, 1e-9] });
         expect(intersect(h, box(frame([0.5, 0.0, 0.0], up, x), 1.0, 1.5, 2.0)), #{ check: \"clean\", volume: [3.0, 1e-6] });
         show(m);",
    );
}

/// A screw sweep holds its section's area times the way its middle goes round (Pappus): a
/// square of 1 from r 5 to 6, pitch 2, three turns.
#[test]
fn a_screw_holds_its_section_round_the_axis() {
    let v = 3.0 * std::f64::consts::TAU * 5.5;
    clean(&format!(
        "let t = screw(frame([0.0, 0.0, 0.0], up, x), polygon([[5.0, 0.0], [6.0, 0.0], [6.0, 1.0], [5.0, 1.0]]), 2.0, 3.0);
         expect(t, #{{ check: \"clean\", solids: 1, volume: [{v}, 1e-3] }});
         show(t);"
    ));
}

/// Two bodies that share a whole side stay two, each clean, and their volumes add.
#[test]
fn bodies_that_touch_stay_apart_and_are_checked_one_by_one() {
    let two = "let a = box(frame([0.0, 0.0, 0.0], up, x), 1.0, 1.0, 1.0);
               let b = box(frame([1.0, 0.0, 0.0], up, x), 1.0, 1.0, 1.0);
               let all = bodies([a, b]);";
    let r = clean(&format!(
        "{two} expect(all, #{{ check: \"clean\", solids: 2, faces: 12, volume: [2.0, 1e-9] }}); show(all);"
    ));
    assert_eq!(r.counts, Some([12, 24, 16]));
    // a body lost or added is not let through by the total
    let r = run(&format!(
        "{two} expect(all, #{{ solids: 3, volume: [2.0, 1e-9] }}); show(all);"
    ));
    assert_eq!(r.outcome.name, "differs", "{:?}", r.unmet);
}

/// Two shapes are measured to each other: a ball of 1 held 0.5 over a plate, sunk in it, and a
/// wrong distance said.
#[test]
fn two_shapes_are_clear_by_their_distance_or_overlap() {
    let ball = |z: f64, how: &str| {
        run(&format!(
            "let plate = box(frame([-5.0, -5.0, 0.0], up, x), 10.0, 10.0, 1.0);
             let ball = sphere(frame([0.0, 0.0, {z:?}], up, x), 1.0);
             expect(plate, #{{ {how} }}); show(ball);"
        ))
    };
    for (z, how) in [(2.5, "apart: [ball, 0.5, 1e-6]"), (1.999, "overlaps: ball")] {
        let r = ball(z, how);
        assert!(r.unmet.is_empty(), "{z} {how}: {:?}", r.unmet);
    }
    for (z, how, name) in [
        (2.5, "apart: [ball, 0.6, 1e-6]", "differs"),
        (2.5, "overlaps: ball", "stands_otherwise"),
        (1.999, "apart: [ball, 0.001, 0.01]", "stands_otherwise"),
    ] {
        let r = ball(z, how);
        assert_eq!(r.outcome.name, name, "{z} {how}");
    }
}
