// Written for solidcorex. Apache-2.0.
//! A wall that keeps within the resolution of a plane for a while past its flat side, and then goes
//! through the plane (#1980).
//!
//! The wall is flat at x = 8 for y = -3 to 3. By y = 9 it is off that plane by a bulge of some millionths of a
//! millimetre, and from there it bends away through the plane, out of the body or into it. A block lies with
//! one side along the flat side and goes past the bulge. How far the block's edges lie on the wall
//! must be told as the two faces' shared strip is, or the edges get corners in the middle of the strip
//! that no section reaches.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_testkit::bodies::net_tube;

/// The section's control points: `x = 8` for `y` from -3 to 3, `8 - away * bulge` at `y = 9`, and from
/// there 3 mm out of the body (`away` 1) or into it (`away` -1) by `y = 13.5`.
fn poles(bulge: f64, away: f64) -> [[f64; 2]; 12] {
    let (near, far) = (8.0 - away * bulge, 8.0 + 3.0 * away);
    [
        [8.0, -1.5],
        [8.0, 1.5],
        [8.0, 4.5],
        [near, 7.5],
        [near, 10.5],
        [far, 13.5],
        [far, 20.0],
        [-8.0, 20.0],
        [-8.0, 0.0],
        [-8.0, -9.0],
        [6.0, -7.5],
        [8.0, -4.5],
    ]
}

fn mid([a, b]: [f64; 2], [c, d]: [f64; 2]) -> [f64; 2] {
    [0.5 * (a + c), 0.5 * (b + d)]
}

/// What the section holds: each span is the parabola on a control point and the middles of its two sides.
fn section_area(poles: &[[f64; 2]]) -> f64 {
    let n = poles.len();
    let cross = |[a, b]: [f64; 2], [c, d]: [f64; 2]| a * d - b * c;
    (0..n)
        .map(|i| {
            let (p, q, r) = (poles[i], poles[(i + 1) % n], poles[(i + 2) % n]);
            let (a, b) = (mid(p, q), mid(q, r));
            (cross(a, q) + cross(q, b)) / 3.0 + cross(a, b) / 6.0
        })
        .sum()
}

/// The section 12 high, its wall one face that starts and ends half way between the control points
/// `start` and `start + 1`.
fn tube(poles: &[[f64; 2]], start: usize) -> Brep {
    tube_cut(poles, start, 0.0)
}

/// [`tube`] with the seam moved on by `past` of the way to the next such place.
fn tube_cut(poles: &[[f64; 2]], start: usize, past: f64) -> Brep {
    solid(&wall(poles, start, past), false)
}

/// The wall of [`tube_cut`].
fn wall(poles: &[[f64; 2]], start: usize, past: f64) -> NurbsSurface<3> {
    let n = poles.len();
    let pole = |k: usize| poles[(start + k) % n];
    let seam = mid(pole(0), pole(1));
    let section = [seam]
        .into_iter()
        .chain((1..=n).map(pole))
        .chain([seam])
        .collect::<Vec<_>>();
    let mut around = vec![0.0; 2];
    around.extend((0..=n).map(|k| k as f64));
    around.extend([n as f64; 2]);
    let points = section
        .iter()
        .flat_map(|&[x, y]| [0.0, 12.0].map(|z| [x, y, z]))
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(2, around).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 12.0, 12.0]).unwrap(),
        Net::new(section.len(), 2, points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    if past > 0.0 {
        net.seam_moved(ParamAxis::U, past).unwrap()
    } else {
        net
    }
}

/// The solid in the wall `net` from z = 0 to 12. `down`: the wall's second parameter runs from the upper end.
fn solid(net: &NurbsSurface<3>, down: bool) -> Brep {
    let cap = |z: f64, up: Vec3| Frame::new(Point3::new(0.0, 0.0, z), up, Vec3::X).unwrap();
    let doc = Document::default();
    let mut caps = [cap(0.0, -Vec3::Z), cap(12.0, Vec3::Z)];
    if down {
        caps.reverse();
    }
    net_tube(net, caps, &doc).unwrap().finish(&doc).unwrap().0
}

/// The box from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|k| Length::from_mm(hi[k] - lo[k]));
    let corner = Point3::new(lo[0], lo[1], lo[2]);
    let at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
    scx_testkit::bodies::made::block(&at, size, &Document::default())
        .unwrap()
        .body
}

/// `a` and `b` combined, the result checked in full.
fn result(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, String> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    if !found.is_clean() {
        return Err(format!("{found:?}"));
    }
    Ok(body)
}

/// The volume of [`result`].
fn combined(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<f64, String> {
    let body = result(a, b, op, proofs)?;
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mass = scx_mass::mass(&body, &spec, &mut scratch, &mut Budget::unlimited(), &stop);
    Ok(mass.unwrap().volume)
}

/// Where the wall's seam lies, as the control point its face starts after.
const SEAMS: [(usize, &str); 4] = [
    (0, "in the flat side"),
    (3, "at the bulge's end, y = 9"),
    (4, "past the bulge, y = 12"),
    (10, "before the flat side, y = -6"),
];

/// Every place of the seam, by the control point its face starts after.
const SEAM_NAMES: [&str; 12] = ["0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11"];

/// A block 3 high whose side `x = side` lies along the wall, from `y` to `y`: inside the body from x = 2, or
/// outside it to x = 14.
struct Laid {
    bulge: f64,
    away: f64,
    side: f64,
    outside: bool,
    y: [f64; 2],
}

impl Laid {
    /// What the wall leaves of the plane `x = 8` between the block's ends, by hand and without the bulge, in
    /// mm2: `s^2 / 9` before y = -3 and `s^2 / 6` past y = 9, `s` the way past either.
    fn beside(&self) -> [f64; 2] {
        let [a, b] = self.y;
        let (before, past) = ((-3.0 - a).max(0.0), (b - 9.0).max(0.0));
        [
            scx_num::fmath::powi(before, 3) / 27.0,
            scx_num::fmath::powi(past, 3) / 18.0,
        ]
    }

    /// The volume by hand. What is thinner than 1e-5 along the block's side may go either way.
    fn wants(&self, op: BooleanOp) -> f64 {
        let body = 12.0 * section_area(&poles(self.bulge, self.away));
        let long = self.y[1] - self.y[0];
        let [before, past] = self.beside();
        let (own, shared) = match (self.outside, self.away > 0.0) {
            (true, true) => (18.0 * long, 3.0 * past),
            (true, false) => (18.0 * long, 0.0),
            (false, true) => (18.0 * long, 3.0 * (6.0 * long - before)),
            (false, false) => (18.0 * long, 3.0 * (6.0 * long - before - past)),
        };
        match op {
            BooleanOp::Union => body + own - shared,
            BooleanOp::Subtract => body - shared,
            BooleanOp::Intersect => shared,
        }
    }

    /// The operations that don't give the body by hand, for the wall's seam at each of `seams`.
    fn faults(&self, ops: &[BooleanOp], seams: &[(usize, &str)]) -> Vec<String> {
        self.faults_in(Proofs::Prove, ops, seams)
    }

    fn faults_in(&self, proofs: Proofs, ops: &[BooleanOp], seams: &[(usize, &str)]) -> Vec<String> {
        let ([a, b], side) = (self.y, self.side);
        let (lo, hi) = if self.outside {
            (side, 14.0)
        } else {
            (2.0, side)
        };
        let tool = block([lo, a, 4.0], [hi, b, 7.0]);
        let room = 1e-5 * 3.0 * (b - a);
        let mut out = Vec::new();
        for &(start, seam) in seams {
            let body = tube(&poles(self.bulge, self.away), start);
            for &op in ops {
                let want = self.wants(op);
                let got = combined(&body, &tool, op, proofs);
                if !got.as_ref().is_ok_and(|v| (v - want).abs() <= room) {
                    out.push(format!(
                        "{proofs:?} {op:?}, seam {seam}: {got:?}, by hand {want}"
                    ));
                }
            }
        }
        out
    }
}

/// The block inside the body, flush with the flat side: its edges leave the wall at y = 9.005, where the
/// wall comes back through the plane. A corner at y = 3, where the wall stops being straight, has no section
/// to it.
#[test]
fn a_block_flush_with_a_flat_side_is_cut_out_past_a_bulge_under_the_resolution() {
    let laid = Laid {
        bulge: 9e-6,
        away: 1.0,
        side: 8.0,
        outside: false,
        y: [-2.0, 10.0],
    };
    let faults = laid.faults(&[BooleanOp::Subtract, BooleanOp::Intersect], &SEAMS);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// The same block, its side 4e-6 inside the wall.
#[test]
fn a_block_a_hair_inside_a_flat_side_joins_the_body_past_a_bulge_under_the_resolution() {
    let laid = Laid {
        bulge: 9e-6,
        away: 1.0,
        side: 8.0 - 4e-6,
        outside: false,
        y: [-2.0, 10.0],
    };
    let faults = laid.faults(&[BooleanOp::Union, BooleanOp::Intersect], &SEAMS);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A block set against the flat side from outside, which the wall goes into past the bulge.
#[test]
fn a_block_against_a_flat_side_joins_the_body_past_a_bulge_under_the_resolution() {
    let laid = Laid {
        bulge: 9e-6,
        away: 1.0,
        side: 8.0,
        outside: true,
        y: [-2.0, 10.0],
    };
    let faults = laid.faults(&[BooleanOp::Union], &SEAMS);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A block that goes past both ends of the flat side, its side 4e-6 outside it.
#[test]
fn a_block_past_both_ends_of_a_flat_side_is_cut_out() {
    let laid = Laid {
        bulge: 3e-6,
        away: 1.0,
        side: 8.0 + 4e-6,
        outside: false,
        y: [-4.0, 11.0],
    };
    let faults = laid.faults(&[BooleanOp::Subtract], &SEAMS);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// The same with the wall going into the body past the bulge, and the block's side 4e-6 inside it.
/// With the seam in the flat side or at the bulge's end this one is refused, with or without #2548.
#[test]
fn a_block_a_hair_inside_a_wall_that_bends_in_is_cut_out() {
    let laid = Laid {
        bulge: 3e-6,
        away: -1.0,
        side: 8.0 - 4e-6,
        outside: false,
        y: [-4.0, 11.0],
    };
    let faults = laid.faults(&[BooleanOp::Subtract], &SEAMS[2..]);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A block that starts on the bulge, past the flat side: its edges lie on the wall from their first point on,
/// though no straight part of the wall is in their reach.
#[test]
fn a_block_that_starts_on_the_bulge_is_joined_and_cut_out() {
    use BooleanOp::{Intersect, Subtract, Union};
    let mut faults = Vec::new();
    for (bulge, away, side, outside) in [
        (3e-6, -1.0, 8.0, false),
        (3e-6, -1.0, 8.0 - 4e-6, false),
        (9e-6, 1.0, 8.0 - 4e-6, false),
        (9e-6, 1.0, 8.0, true),
    ] {
        let y = [4.5, 11.0];
        let laid = Laid {
            bulge,
            away,
            side,
            outside,
            y,
        };
        let ops: &[BooleanOp] = if outside {
            &[Union]
        } else {
            &[Subtract, Intersect]
        };
        for fault in laid.faults(ops, &SEAMS) {
            faults.push(format!("bulge {bulge} away {away} side {side}: {fault}"));
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// What a block outside the wall shares with a bulge 1.1e-5 high: a lens, thicker than the resolution only
/// near y = 9. Its end wall there is no thin sheet's lid.
#[test]
fn a_lens_a_hair_thicker_than_the_resolution_is_built() {
    let laid = Laid {
        bulge: 1.1e-5,
        away: -1.0,
        side: 8.0,
        outside: true,
        y: [4.5, 11.0],
    };
    let faults = laid.faults(&[BooleanOp::Intersect], &SEAMS);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// The wall leaves the block's side from y = 6 on and is 1.1e-5 off it at y = 9: a shallow wedge that opens
/// from the edge the two faces share, no crossing, wherever the seam is.
#[test]
fn a_wall_that_parts_slowly_from_a_blocks_side_does_not_cross_it() {
    let mut faults = Vec::new();
    for y in [[-1.0, 9.0], [-2.0, 10.0]] {
        for (away, outside, op) in [
            (-1.0, false, BooleanOp::Subtract),
            (1.0, true, BooleanOp::Union),
        ] {
            let laid = Laid {
                bulge: 1.1e-5,
                away,
                side: 8.0,
                outside,
                y,
            };
            faults.extend(laid.faults(&[op], &SEAMS));
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A block that ends 0.3 past the strip's last knot, y = 6, where the wall is 8e-6 off it, and 9.52e-6 off at the
/// block's end. The whole side is joined: a gap thinner than the resolution is none.
#[test]
fn a_block_that_ends_past_the_strips_knot_is_joined_to_its_end() {
    use BooleanOp::{Intersect, Subtract, Union};
    let mut faults = Vec::new();
    for from in [-1.0, 4.5] {
        for (away, outside) in [(1.0, true), (-1.0, false), (1.0, false), (-1.0, true)] {
            let laid = Laid {
                bulge: 1.6e-5,
                away,
                side: 8.0,
                outside,
                y: [from, 6.3],
            };
            let ops: &[BooleanOp] = if outside {
                &[Union]
            } else {
                &[Subtract, Intersect]
            };
            for fault in laid.faults(ops, &SEAMS) {
                faults.push(format!(
                    "from {from} away {away} outside {outside}: {fault}"
                ));
            }
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// The wall goes through the block's side between the block's ends and is within the resolution of it on
/// both sides of that: the edge lies on the wall from end to end, and both its parts bound the strip.
#[test]
fn a_block_whose_side_the_wall_goes_through_inside_the_strip_keeps_the_whole_edge() {
    use BooleanOp::{Intersect, Subtract, Union};
    let every: Vec<(usize, &str)> = (0..12).map(|k| (k, SEAM_NAMES[k])).collect();
    let mut faults = Vec::new();
    for y in [[4.5, 6.75], [1.5, 6.75], [1.5, 9.0]] {
        let laid = Laid {
            bulge: 9e-6,
            away: 1.0,
            side: 8.0 - 4e-6,
            outside: false,
            y,
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for fault in laid.faults_in(proofs, &[Union, Subtract, Intersect], &every) {
                faults.push(format!("{y:?}: {fault}"));
            }
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// Past the bulge the wall comes back through the block's side at y = 9.009. The sampled march gives the section
/// from the strip's end to there with an error as large as the way between the two: it is the block's edge.
#[test]
fn a_sampled_section_beside_an_edge_on_the_wall_is_the_edge() {
    use BooleanOp::{Intersect, Subtract, Union};
    let laid = Laid {
        bulge: 9e-6,
        away: 1.0,
        side: 8.0,
        outside: false,
        y: [4.5, 12.0],
    };
    let faults = laid.faults_in(Proofs::Sample, &[Union, Subtract, Intersect], &SEAMS);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// What the block and the body share is the tip past y = 9 alone. Its two sides part from their common edge
/// by less than the resolution for a while: the full check tells that they don't cross.
#[test]
fn the_tip_a_block_cuts_off_past_the_strip_is_clean() {
    let laid = Laid {
        bulge: 3e-6,
        away: 1.0,
        side: 8.0 - 4e-6,
        outside: true,
        y: [4.5, 12.0],
    };
    let faults = laid.faults(&[BooleanOp::Intersect], &SEAMS);
    assert!(faults.is_empty(), "{faults:#?}");
}

/// The wall's seam at y = 6.3, 6.9 or 8.25, between the knot where the strip ends and the bulge's end: at the
/// first two it is within the resolution of the block's side, and so is the wall from the strip to it. Nothing of the
/// wall is left there, and the result is clean.
#[test]
fn a_seam_past_the_strips_knot_leaves_no_strip_of_the_wall() {
    let inside = block([2.0, -2.0, 4.0], [8.0, 11.0, 7.0]);
    for (away, op) in [(1.0, BooleanOp::Subtract), (-1.0, BooleanOp::Union)] {
        let laid = Laid {
            bulge: 1.1e-5,
            away,
            side: 8.0,
            outside: away < 0.0,
            y: [-2.0, 11.0],
        };
        let tool = if laid.outside {
            block([8.0, -2.0, 4.0], [14.0, 11.0, 7.0])
        } else {
            inside.clone()
        };
        let want = laid.wants(op);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for past in [0.1, 0.3, 0.75] {
                let body = tube_cut(&poles(laid.bulge, away), 2, past);
                let got = combined(&body, &tool, op, proofs);
                let right = got.as_ref().is_ok_and(|v| (v - want).abs() <= 4e-4);
                assert!(right, "{proofs:?} {op:?} {past}: {got:?}, by hand {want}");
            }
        }
    }
}

/// Blocks along the flat side and past the bulge: flush and inside, a hair inside, and flush outside.
const PAST: [(f64, bool); 3] = [(8.0, false), (8.0 - 4e-6, false), (8.0, true)];

/// The block of [`PAST`] from y = -2 to 10, with what it holds and what of it is in the tube, by hand.
fn past((side, outside): (f64, bool)) -> (Brep, f64, f64) {
    let laid = Laid {
        bulge: 9e-6,
        away: 1.0,
        side,
        outside,
        y: [-2.0, 10.0],
    };
    let (lo, hi) = if outside { (side, 14.0) } else { (2.0, side) };
    let tool = block([lo, -2.0, 4.0], [hi, 10.0, 7.0]);
    (tool, 216.0, laid.wants(BooleanOp::Intersect))
}

/// The results of `cases` that are not as by hand: a name, the two bodies, the operation and the volume.
fn unlike(cases: &[(String, &Brep, &Brep, BooleanOp, f64)]) -> Vec<String> {
    let mut out = Vec::new();
    for (name, a, b, op, want) in cases {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = combined(a, b, *op, proofs);
            if !got.as_ref().is_ok_and(|v| (v - want).abs() <= 3.6e-4) {
                out.push(format!("{name} {op:?} {proofs:?}: {got:?}, by hand {want}"));
            }
        }
    }
    out
}

/// The block first and the body second.
#[test]
fn a_block_past_a_bulge_gives_the_same_as_the_first_operand() {
    use BooleanOp::{Subtract, Union};
    let all = 12.0 * section_area(&poles(9e-6, 1.0));
    let mut faults = Vec::new();
    for (start, seam) in SEAMS {
        let body = tube(&poles(9e-6, 1.0), start);
        for case in PAST {
            let (tool, own, both) = past(case);
            let name = format!("{case:?}, seam {seam}");
            faults.extend(unlike(&[(
                name.clone(),
                &tool,
                &body,
                Union,
                all + own - both,
            )]));
            // the body holds all of a block inside it: nothing would be left
            if case.1 {
                faults.extend(unlike(&[(name, &tool, &body, Subtract, own - both)]));
            }
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// The wall run the other way round and from its upper end down: the same solid.
#[test]
fn a_wall_run_backwards_is_joined_and_cut_past_a_bulge_as_forwards() {
    use BooleanOp::{Subtract, Union};
    let all = 12.0 * section_area(&poles(9e-6, 1.0));
    let mut faults = Vec::new();
    for (start, seam) in SEAMS {
        let net = wall(&poles(9e-6, 1.0), start, 0.0);
        let body = solid(&net.reversed(ParamAxis::U).reversed(ParamAxis::V), true);
        for case in PAST {
            let (tool, own, both) = past(case);
            let name = format!("{case:?}, seam {seam}");
            faults.extend(unlike(&[
                (name.clone(), &body, &tool, Union, all + own - both),
                (name, &body, &tool, Subtract, all - both),
            ]));
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// The wall as the side of a hole through a plate 10 thick: the material is on its other side.
#[test]
fn a_block_in_a_hole_is_joined_and_cut_past_a_bulge() {
    use BooleanOp::{Subtract, Union};
    let plate = block([-30.0, -30.0, 1.0], [30.0, 30.0, 11.0]);
    let all = 36_000.0 - 10.0 * section_area(&poles(9e-6, 1.0));
    let mut faults = Vec::new();
    for (start, seam) in SEAMS {
        let hole = tube(&poles(9e-6, 1.0), start);
        let body = result(&plate, &hole, Subtract, Proofs::Prove).unwrap();
        for case in PAST {
            let (tool, own, free) = past(case);
            let name = format!("{case:?}, seam {seam}");
            faults.extend(unlike(&[
                (name.clone(), &body, &tool, Union, all + free),
                (name, &body, &tool, Subtract, all - (own - free)),
            ]));
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A slot 1 wide and 1 deep down the flat side and one down the opposite side: the wall is two faces or three,
/// and the block lies along two of them. With the seam at y = 9 or 12 the face beside the slot runs on through the
/// seam, and the block is refused there, with or without #2548: not asked here.
#[test]
fn a_wall_in_several_faces_is_joined_and_cut_past_a_bulge() {
    use BooleanOp::{Subtract, Union};
    let slots = [
        block([7.0, 0.5, -1.0], [9.0, 1.5, 13.0]),
        block([-9.0, 5.0, -1.0], [-7.0, 6.0, 13.0]),
    ];
    let all = 12.0 * section_area(&poles(9e-6, 1.0)) - 24.0;
    let mut faults = Vec::new();
    for (start, seam) in [SEAMS[0], SEAMS[3]] {
        let mut body = tube(&poles(9e-6, 1.0), start);
        for slot in &slots {
            body = result(&body, slot, Subtract, Proofs::Prove).unwrap();
        }
        for case in PAST {
            let (tool, own, both) = past(case);
            let both = if case.1 { both } else { both - 3.0 };
            let name = format!("{case:?}, seam {seam}");
            faults.extend(unlike(&[
                (name.clone(), &body, &tool, Union, all + own - both),
                (name, &body, &tool, Subtract, all - both),
            ]));
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A block that starts past the flat side, at y = 4.5, where the wall only bends away: the two share a strip to
/// the knot at y = 6, and the wall is 1.1e-5 off the block's side at y = 9. The same wherever the seam is, at
/// that knot too, where it ends the strip itself.
#[test]
fn a_block_that_starts_past_the_flat_side_shares_the_strip_to_its_knot() {
    use BooleanOp::{Subtract, Union};
    let every: Vec<(usize, &str)> = (0..12).map(|k| (k, SEAM_NAMES[k])).collect();
    let mut faults = Vec::new();
    for (away, outside, op) in [(1.0, true, Union), (-1.0, false, Subtract)] {
        for to in [8.0, 12.0] {
            let laid = Laid {
                bulge: 1.1e-5,
                away,
                side: 8.0,
                outside,
                y: [4.5, to],
            };
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for fault in laid.faults_in(proofs, &[op], &every) {
                    faults.push(format!("away {away} to {to}: {fault}"));
                }
            }
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A wall with a flat side from y = -3 to 3 that dips `d` past the same plane farther on, over a few hundredths of
/// a millimetre about y = 10.5, and a block against that plane with a window whose side stands in the dip:
/// the two faces share the strip, and the window's edges in the dip bound nothing of it. The results hold what
/// they do by hand, but for the dip; a union may be refused where the two bodies touch along a line.
#[test]
fn a_dip_beside_a_strip_gets_no_stretch_by_the_strip() {
    let mut wrong = Vec::new();
    for d in [1e-7, 4e-7, 3e-6] {
        let c = 0.5;
        let top = (4.0 * d + c) / 3.0;
        let poles = [
            [8.0, -1.5],
            [8.0, 1.5],
            [8.0, 4.5],
            [8.0 - c, 7.5],
            [8.0 + top, 10.5],
            [8.0 - c, 13.5],
            [5.0, 20.0],
            [-8.0, 20.0],
            [-8.0, 0.0],
            [-8.0, -9.0],
            [6.0, -7.5],
            [8.0, -4.5],
        ];
        let plate = block([8.0, -12.0, -2.0], [12.0, 25.0, 14.0]);
        let window = block([7.0, 10.5, 3.0], [13.0, 11.5, 9.0]);
        let plate = result(&plate, &window, BooleanOp::Subtract, Proofs::Prove).unwrap();
        let (body, held) = (12.0 * section_area(&poles), 4.0 * (37.0 * 16.0 - 6.0));
        for start in [0, 2, 4, 8] {
            let tube = tube(&poles, start);
            for (a, b, op, want) in [
                (&tube, &plate, BooleanOp::Union, body + held),
                (&plate, &tube, BooleanOp::Union, body + held),
                (&tube, &plate, BooleanOp::Subtract, body),
                (&plate, &tube, BooleanOp::Subtract, held),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    match combined(a, b, op, proofs) {
                        Ok(got) if (got - want).abs() <= 1e-5 => {}
                        Err(e) if op == BooleanOp::Union && e.contains("NonManifold") => {}
                        got => wrong.push(
                            format!("{d:e} {start} {op:?} {proofs:?} want {want}: {got:?}")
                                .chars()
                                .take(300)
                                .collect::<String>(),
                        ),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}\n{}", wrong.len(), wrong.join("\n"));
}
