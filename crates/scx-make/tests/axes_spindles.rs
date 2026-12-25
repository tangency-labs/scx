// Written for solidcorex. Apache-2.0.
//! Three spindles 40 long and 10 across on x, y and z, joined, wherever their seams stand (row
//! PF7383). Two of them touch at two points, where the curves the pair shares cross.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::Turn;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The union's volume: `r^3 / 3` over the directions nearest each axis, `r` how far the
/// spindle on that axis reaches there (Gauss, 40 and 80 points a piece agree to 1e-10).
const UNION: f64 = 3_764.929_775_500;

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    mass(b, &spec, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .volume
}

/// The spindle about `axis`, its seam `turn` degrees round from `from`.
fn spindle(axis: Vec3, from: Vec3, turn: f64, doc: Document) -> Brep {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let out = from * c + axis.cross(from) * s;
    let (lo, hi) = (Point2::new(0.0, -20.0), Point2::new(0.0, 20.0));
    let arc = Segment::arc(Point2::new(-37.5, 0.0), lo, hi, Sense::Forward);
    let region = Region::new(vec![arc, Segment::line(hi, lo)], vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, out.cross(axis), out).unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn union(a: &Brep, b: &Brep, proofs: Proofs, doc: Document) -> Result<Brep, BooleanError> {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).map(|d| d.body)
}

/// The union with the seams of the spindles on x, y and z turned `seams` degrees has its
/// volume and its six tips in both proof modes. At 0 each seam runs through a point where the
/// first two spindles touch: the third union's faces end there, past the point by no more
/// than their trim curves' fit.
fn joined_at(seams: [f64; 3]) {
    let doc = Document::default();
    let [x, y, z] = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let sx = spindle(x, y, seams[0], doc);
    let sy = spindle(y, z, seams[1], doc);
    let sz = spindle(z, x, seams[2], doc);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let two = union(&sz, &sx, proofs, doc)
            .unwrap_or_else(|e| panic!("{proofs:?} {seams:?}, z and x: {e:?}"));
        let all = union(&two, &sy, proofs, doc)
            .unwrap_or_else(|e| panic!("{proofs:?} {seams:?}, and y: {e:?}"));
        let v = volume(&all);
        assert!(
            (v - UNION).abs() <= 1e-9 * UNION,
            "{proofs:?} {seams:?}: {v}"
        );
        assert_eq!(all.faces().len(), 6, "{proofs:?} {seams:?}");
    }
}

#[test]
fn spindles_join_with_their_seams_through_the_crossings() {
    joined_at([0.0, 0.0, 0.0]);
}

#[test]
fn spindles_join_with_their_seams_turned_apart() {
    joined_at([30.0, 60.0, 90.0]);
}

/// At 30, 60 and 45 the sampled search for where a spindle's seam meets another spindle
/// starts beside its way in and steps past its own cell's end.
#[test]
fn spindles_join_where_a_seam_is_searched_from_a_cells_end() {
    joined_at([30.0, 60.0, 45.0]);
}

/// At 10, 20 and 45 the seam dips into the other spindle and out again, and the search
/// starts midway between the two.
#[test]
fn spindles_join_where_a_seam_dips_shallowly() {
    joined_at([10.0, 20.0, 45.0]);
}

/// Two of them alone, the first's seam a tenth of a degree from where the second's touches it:
/// the seam's touch is found 1e-7 along from the exact place, off it by less than rounding, and
/// is no dip to measure (row PF7383: that search did not end). The volume is an integral of
/// `r^3 / 3` as [`UNION`] is, over the angle to the axis alone (20 to 120 points agree to 1e-10).
#[test]
fn a_seam_touching_beside_another_seam_joins() {
    const TWO: f64 = 2_767.778_173_020;
    let doc = Document::default();
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    for turn in [0.1, 0.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (sz, sx) = (spindle(z, x, turn, doc), spindle(x, y, 0.0, doc));
            let two =
                union(&sz, &sx, proofs, doc).unwrap_or_else(|e| panic!("{proofs:?} {turn}: {e:?}"));
            let v = volume(&two);
            assert!((v - TWO).abs() <= 1e-9 * TWO, "{proofs:?} {turn}: {v}");
        }
    }
}
