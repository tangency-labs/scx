// Written for solidcorex. Apache-2.0.
//! Turned solids (`revolved`, PF7134) by their closed forms: the lab's spindle, a ring off the
//! axis (Pappus), and where the frame puts them.

use scx_lab::run::{Mode, ModeReport, run};
use scx_lab::{Point, Value, load};

const CASE: &str = include_str!("../cases/spindles.rhai");
const PI: f64 = core::f64::consts::PI;

fn both(source: &str) -> Vec<ModeReport> {
    let case = load(source, &Point::default()).unwrap_or_default();
    assert!(!case.nodes.is_empty(), "the script makes no shape");
    let modes = run(&case, &Mode::BOTH).modes;
    assert_eq!(modes.len(), 2);
    modes
}

fn volume(body: &str, want: f64) {
    for m in both(&format!("describe(\"t\", \"t\");\n{body}")) {
        assert!(m.not_made.is_none() && m.findings.is_empty(), "{m:?}");
        let got = m.volume.map_or(f64::NAN, |v| v.0);
        assert!((got - want).abs() <= 1e-8 * want, "{got}, want {want}");
    }
}

/// The volume of the case's one spindle: `pi` times the integral over `[-h, h]` of
/// `(sqrt(R^2 - z^2) - c)^2`, `R` = 109/6 the arc's radius, `c` = 91/6 its centre's distance
/// past the axis, `h` = 10: 309.235462178, the figure the case is written with.
fn spindle() -> f64 {
    let (r, c, h) = (109.0 / 6.0, 91.0 / 6.0, 10.0);
    let root = h * c + r * r * scx_num::fmath::asin(h / r);
    PI * (2.0 * h * (r * r + c * c) - 2.0 * h * h * h / 3.0 - 2.0 * c * root)
}

#[test]
fn a_spindle_and_a_ring_have_their_closed_volumes() {
    assert!((spindle() - 309.235_462_178).abs() < 1e-9);
    let lens = "arc_polygon([[0.0, 10.0], [0.0, -10.0]], [3.0, 0.0])";
    volume(
        &format!("show(revolved(frame([4.0, -2.0, 7.0], [1.0, 2.0, 3.0]), {lens}));"),
        spindle(),
    );
    // a square of side 2 whose middle stands 5 off the axis
    volume(
        "show(revolved(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), \
         polygon([[4.0, 0.0], [6.0, 0.0], [6.0, 2.0], [4.0, 2.0]])));",
        2.0 * PI * 5.0 * 4.0,
    );
}

/// The profile stands at `x` from the frame's z and at height `z`: a cone cut by a box
/// from z = 1 up leaves its tip.
#[test]
fn the_profile_is_drawn_in_the_frames_x_and_z() {
    volume(
        "let c = revolved(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), \
         polygon([[0.0, 0.0], [3.0, 0.0], [0.0, 3.0]]));\n\
         let b = box(frame([-5.0, -5.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 10.0, 10.0, 10.0);\n\
         show(intersect(c, b));",
        PI * 4.0 * 2.0 / 3.0,
    );
}

/// The case loads with a moved copy as the spindles' nodes: a spindle, its turned
/// copy and their join, whose faces descend from the one spindle.
#[test]
fn the_case_joins_a_spindle_with_its_turned_copy() {
    let mut moved = Point::default();
    moved.insert("copy".into(), Value::Text("moved".into()));
    let case = load(CASE, &moved).unwrap_or_default();
    assert_eq!(case.nodes.len(), 3);
    assert_eq!(case.primitives(2).len(), 1);
}

/// A copy turned about a line stands where the turn puts it: a box from (1, 0, 0) to
/// (3, 2, 2), turned a quarter about the line x = 1 along z, spans x -1 to 1 and y 0 to 2, so
/// a box over x > 0 holds half of it.
#[test]
fn a_turned_copy_stands_where_the_turn_puts_it() {
    volume(
        "let b = box(frame([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 2.0, 2.0, 2.0);\n\
         let t = turned(b, [1.0, 0.0, 5.0], [0.0, 0.0, 2.0], 90.0);\n\
         let c = box(frame([0.0, -5.0, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 10.0, 10.0, 10.0);\n\
         show(intersect(t, c));",
        4.0,
    );
}

/// Row `PF9758`: three spindles on the axes, their twelve valleys blended 1, two of them crossed
/// by a spindle's own seam. A valley is one round (or bevel) from corner to corner, so the body
/// has the spindles' faces with the twelve valleys' and the corners', 26 rounded and 18
/// chamfered, wherever the seams stand.
#[test]
fn a_seam_across_a_valley_adds_no_face() {
    for (cut, faces) in [("round", 26), ("chamfer", 18)] {
        for seam_z in [0.0, 60.0] {
            let mut at = Point::default();
            for (k, v) in [
                ("bodies", "axes"),
                ("copy", "none"),
                ("cut", cut),
                ("valleys", "all"),
            ] {
                at.insert(k.into(), Value::Text(v.into()));
            }
            for (k, v) in [("seam_x", 90.0), ("seam_z", seam_z), ("r", 1.0)] {
                at.insert(k.into(), Value::Num(v));
            }
            let case = load(CASE, &at).unwrap_or_default();
            let modes = run(&case, &[Mode::Sample]).modes;
            let [m] = &modes[..] else {
                panic!("{cut} {seam_z}: {} modes", modes.len());
            };
            assert!(m.findings.is_empty(), "{cut} {seam_z}: {m:?}");
            assert_eq!(m.counts.map(|c| c[0]), Some(faces), "{cut} {seam_z}: {m:?}");
        }
    }
}
