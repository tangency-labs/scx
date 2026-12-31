// Written for solidcorex. Apache-2.0.
//! A spline wall that runs beside a block's face within the tolerance and then bends away through it
//! (row PF12231, #1980). The wall starts to bend at a knot and passes the face once, a few microns
//! past that knot. The side of the face it runs along before that was read from its bend past the
//! knot, as if it had come back out of the face there, and the Boolean refused with `Seeds`.
//!
//! Truth: the block holds the wall's bend from `y = 6` to its end at `y = 8`, a parabola's area times
//! the block's height, and `9e-6 - 4e-6` of the wall's strip before it, which is under the resolution.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_testkit::bodies::{made, net_tube};

const HIGH: f64 = 10.0;

/// The column over the closed quadratic spline of `poles`, its knots one apart, the net cut in the
/// middle of the pole `cut` and the next.
fn column(poles: &[[f64; 2]], cut: usize, doc: Document) -> Brep {
    let mut ring: Vec<[f64; 2]> = poles.to_vec();
    ring.rotate_left(cut);
    let (Some(&[a, b]), Some(&[c, d])) = (ring.first(), ring.get(1)) else {
        panic!("a ring of two poles or more")
    };
    let seam = [0.5 * (a + c), 0.5 * (b + d)];
    ring.rotate_left(1);
    let mut section = vec![seam];
    section.extend(ring);
    section.push(seam);
    let mut knots = vec![0.0; 2];
    knots.extend((0..=poles.len()).map(|k| k as f64));
    knots.extend([poles.len() as f64; 2]);
    let rows = section
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, HIGH]]);
    let net = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, HIGH, HIGH]).unwrap(),
        Net::new(section.len(), 2, rows.collect()).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let cap = |z: f64, up: f64| {
        let x = Vec3::new(1.0, 0.0, 0.0);
        Frame::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, up), x).unwrap()
    };
    let tube = net_tube(&net, [cap(0.0, -1.0), cap(HIGH, 1.0)], &doc).unwrap();
    tube.finish(&doc).unwrap().0
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::mass(b, &spec, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .volume
}

/// The wall's section: `x = 5` for `|y| <= 2`, `e` farther out at `y = 6`, and from there on out by
/// `(2 - e) / 2` in `y = 6..8`.
const fn wall(e: f64) -> [[f64; 2]; 12] {
    [
        [5.0, -1.0],
        [5.0, 1.0],
        [5.0, 3.0],
        [5.0 + e, 5.0],
        [5.0 + e, 7.0],
        [7.0, 9.0],
        [7.0, 14.0],
        [-6.0, 14.0],
        [-6.0, 0.0],
        [-6.0, -6.0],
        [4.0, -5.0],
        [5.0, -3.0],
    ]
}

/// The block's face stands this far out of `x = 5`.
const OFF: f64 = -4e-6;
const SIZE: [f64; 3] = [4.0 - OFF, 5.0, 3.0];

fn block(doc: Document) -> Brep {
    block_off(OFF, doc)
}

fn block_off(off: f64, doc: Document) -> Brep {
    let low = Point3::new(5.0 + off, 3.0, 3.0);
    let at = Frame::new(low, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    made::block(&at, SIZE.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

/// What the block holds of the wall `wall(e)`, but for the strip before `y = 6`.
fn held(e: f64) -> f64 {
    SIZE[2] * 2.0 * (e - OFF + (2.0 - e) / 6.0)
}

#[test]
fn a_wall_that_bends_through_a_face_past_a_strip_beside_it_is_cut_there() {
    let e = -9e-6;
    let doc = Document::default();
    let (block, held) = (block(doc), held(e));
    // the strip beside the face, from y = 3 to 6, by the resolution
    let near = 3.0 * SIZE[2] * 1e-5;
    for cut in [0, 5, 10] {
        let column = column(&wall(e), cut, doc);
        let [whole, tool] = [&column, &block].map(volume);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (op, want) in [
                (BooleanOp::Subtract, whole - held),
                (BooleanOp::Union, whole + tool - held),
                (BooleanOp::Intersect, held),
            ] {
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(&column, &block, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{cut} {proofs:?} {op:?}: {e:?}"))
                    .body;
                let found = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
                assert!(found.is_clean(), "{cut} {proofs:?} {op:?}: {found:?}");
                let got = volume(&got);
                assert!(
                    (got - want).abs() < near,
                    "{cut} {proofs:?} {op:?}: {got}, not {want}"
                );
            }
        }
    }
}

/// The same wall 1.1e-5 in at `y = 6`, its net cut there (`cut` 3) or elsewhere: the seam then lies along the
/// block's face inside the gap of up to 7e-6 between the two, where nothing touches. The body is the same
/// wherever the net is cut: the union is not parted along the seam, and holds together with no face
/// crossing another.
#[test]
fn a_seam_inside_the_gap_beside_a_face_is_no_contact() {
    let e = -1.1e-5;
    let doc = Document::default();
    let (block, held) = (block(doc), held(e));
    let near = 3.0 * SIZE[2] * 1e-5;
    for cut in [3, 5] {
        let column = column(&wall(e), cut, doc);
        let [whole, tool] = [&column, &block].map(volume);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (op, want) in [
                (BooleanOp::Union, whole + tool - held),
                (BooleanOp::Subtract, whole - held),
                (BooleanOp::Intersect, held),
            ] {
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(&column, &block, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{cut} {proofs:?} {op:?}: {e:?}"))
                    .body;
                let found = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
                assert!(found.is_clean(), "{cut} {proofs:?} {op:?}: {found:?}");
                let got = volume(&got);
                assert!(
                    (got - want).abs() < near,
                    "{cut} {proofs:?} {op:?}: {got}, not {want}"
                );
            }
        }
    }
}

/// The same wall with its net cut a span earlier, the block's face at `x = 5` or 4e-6 out: a line cut into a
/// face beside the seam stays a contact, and the union is built.
#[test]
fn a_wall_that_touches_a_face_along_a_line_beside_its_seam_is_joined() {
    let doc = Document::default();
    let wall = column(&wall(-1.1e-5), 2, doc);
    for off in [0.0, 4e-6] {
        let block = block_off(off, doc);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&wall, &block, BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("{off} {proofs:?}: {e:?}"))
                .body;
            let found = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
            assert!(found.is_clean(), "{off} {proofs:?}: {found:?}");
        }
    }
}

/// The same union on budgets just short of enough: each says that it ran out, none that the build is at
/// fault. The search that asks which face loses the contact and the one that places the line in the face
/// are among the last to charge, 74 units each: both lie in the last 150 units or so, 500 leaves room, and
/// steps of 25 meet both.
#[test]
fn a_wall_joined_along_a_line_short_of_budget_says_so() {
    let doc = Document::default();
    let (wall, block) = (column(&wall(-1.1e-5), 2, doc), block_off(0.0, doc));
    let stop = Stop::new();
    let join = |limit: u64| {
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&wall, &block, BooleanOp::Union, &mut cx).map(|_| ())
    };
    let (mut short, mut enough) = (0, 1 << 20);
    assert!(join(short).is_err() && join(enough).is_ok());
    while enough - short > 1 {
        let mid = u64::midpoint(short, enough);
        if join(mid).is_ok() {
            enough = mid;
        } else {
            short = mid;
        }
    }
    for limit in (enough.saturating_sub(500)..enough).step_by(25) {
        let e = join(limit).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {enough}: {e:?}");
    }
}
