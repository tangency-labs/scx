// Written for solidcorex. Apache-2.0.
//! What [`apart`] must not claim of two cylinders: a gap where their axes lean and the walls meet,
//! and a gap all within the records' reach where the axes stand apart (PF8880, review 1289Y).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made::cylinder;

use super::*;

/// The cylinder of radius `r` about the line through `(x, 0, 0)` leaning by `tilt` towards +x,
/// between `z` along it, its vertices recorded to 1e-4.
fn round(x: f64, tilt: f64, r: f64, z: [f64; 2]) -> Brep {
    let doc = Document::default();
    let axis = Vec3::new(tilt.sin(), 0.0, tilt.cos());
    let foot = Point3::new(x, 0.0, 0.0) + axis * z[0];
    let frame = Frame::new(foot, axis, Vec3::Y).unwrap();
    let mm = Length::from_mm;
    let body = cylinder(&frame, mm(r), mm(z[1] - z[0]), &doc).unwrap().body;
    let mut d = body.edit();
    for v in body
        .vertices()
        .map(scx_brep::Vertex::id)
        .collect::<Vec<_>>()
    {
        d.vertex_mut(v).unwrap().accuracy = record(1e-4, 0.0);
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn wall(body: &Brep) -> Face<'_> {
    let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    body.faces().find(round).unwrap()
}

/// The bounds of the walls of `a` and `b`, and whether a record is taken to reach over the gap for
/// each of `asked`.
fn read(a: &Brep, b: &Brep) -> (Option<[f64; 2]>, [bool; 3]) {
    let ops = Operands { a, b };
    let walls = [wall(a), wall(b)];
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let found = apart(ops, walls, &mut Readings::default(), budget, stop).unwrap();
    let pair = [(walls[0].id(), walls[1].id())];
    let reached = [Asked::ToDraw, Asked::Left, Asked::ToHold].map(|asked| {
        let over = reached_over(ops, &pair, asked, false, budget, stop);
        over.unwrap().is_some()
    });
    (found, reached)
}

/// `(10, 0, 0)` is on both walls: the second leans by 0.005 and is as much smaller as its radius
/// is seen shorter there. The radii differ by 1.25e-4, which is no gap.
#[test]
fn walls_that_meet_on_leaning_axes_are_not_apart() {
    let tilt = 0.005_f64;
    let a = round(0.0, 0.0, 10.0, [-0.001, 0.001]);
    let b = round(0.0, tilt, 10.0 * tilt.cos(), [-1.0, 1.0]);
    for (x, y) in [(&a, &b), (&b, &a)] {
        assert_eq!(read(x, y), (None, [false; 3]));
    }
}

/// A plug in a hole, the gap all round 1e-5 under the records' reach where they share an axis.
/// With the axes 2e-5 apart the gap runs from 3e-5 under that reach to 1e-5 past it: the records
/// reach over some of it and not over all of it.
#[test]
fn a_gap_off_centre_is_as_wide_as_its_far_side() {
    let hole = round(0.0, 0.0, 5.0, [-1.0, 1.0]);
    let ops = Operands { a: &hole, b: &hole };
    let loose = Accuracy::new(Length::from_mm(1e-4));
    let zone = hole.resolution().zone().mm();
    let reach = 2.0 * (ops.coincidence(loose, loose) + zone);
    let gap = reach - 1e-5;
    for (off, reached) in [(0.0, [true; 3]), (2e-5, [false, true, false])] {
        let plug = round(off, 0.0, 5.0 - gap, [-1.0, 1.0]);
        for (x, y) in [(&hole, &plug), (&plug, &hole)] {
            let (found, over) = read(x, y);
            let [near, far] = found.unwrap();
            assert!(near <= gap - off && near > gap - off - 1e-11, "{near}");
            assert!(far >= gap + off && far < gap + off + 1e-11, "{far}");
            assert_eq!(over, reached, "off {off}");
        }
    }
}

/// A wall of radius 5 leaning by 4e-8 over a length of 2, in a hole `g` wider: its top stands
/// 8e-8 off the hole's axis. At `g` 4e-8 the two meet, and at 4e-8 past the faces' coincidence they
/// come nearer than that. 2^30 out along x the same: a double there is 2.4e-7 from the next, and the
/// axis is not to be read upright for it (review 1291N).
#[test]
fn a_lean_is_not_lost_far_from_the_origin() {
    let lean = 4e-8;
    for x in [0.0, 1_073_741_824.0] {
        let plug = round(x, lean, 5.0, [0.0, 2.0]);
        let hole = |g: f64| round(x, 0.0, 5.0 + g, [-1.0, 3.0]);
        let meets = hole(4e-8);
        for (a, b) in [(&plug, &meets), (&meets, &plug)] {
            assert_eq!(read(a, b), (None, [false; 3]), "at {x}");
        }
        let ops = Operands {
            a: &plug,
            b: &meets,
        };
        let held = ops.coincidence(wall(&plug).accuracy(), wall(&meets).accuracy());
        let within = hole(held + 4e-8);
        for (a, b) in [(&plug, &within), (&within, &plug)] {
            let (found, over) = read(a, b);
            let [near, far] = found.unwrap();
            assert!(near < held && near > held - 1e-7, "at {x}: {near}");
            assert!(far > held + 1e-7 && far < held + 2e-7, "at {x}: {far}");
            assert_eq!(over, [false; 3], "at {x}");
        }
    }
}
