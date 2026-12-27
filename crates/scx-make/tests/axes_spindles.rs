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
    sized(axis, from, turn, [5.0, 20.0], doc)
}

/// [`spindle`], `ring` in radius at its middle and `half` from there to each tip.
fn sized(axis: Vec3, from: Vec3, turn: f64, [ring, half]: [f64; 2], doc: Document) -> Brep {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let out = from * c + axis.cross(from) * s;
    let (lo, hi) = (Point2::new(0.0, -half), Point2::new(0.0, half));
    let major = (half * half - ring * ring) / (2.0 * ring);
    let arc = Segment::arc(Point2::new(-major, 0.0), lo, hi, Sense::Forward);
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

/// The x spindle's seam a hair beside a point where the first two touch, from 9e-5 to 9e-3 mm: it
/// dips into the z spindle by less than the resolution, between two crossings up to 0.017 mm apart
/// where the pair's curves cross it (row PF8449: read as one touch, the curves went over the seam
/// uncut and the union was refused, `pcurve_loop_winds`). The pair is Full
/// clean, either way round.
#[test]
fn spindles_join_with_a_seam_a_hair_beside_a_touch() {
    let doc = Document::default();
    for turn in [0.001, 0.01, 0.1] {
        joined_at([turn, 0.0, 0.0]);
    }
    let (sz, sx) = (
        spindle(Vec3::Z, Vec3::X, 0.0, doc),
        spindle(Vec3::X, Vec3::Y, 0.01, doc),
    );
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (a, b) in [(&sz, &sx), (&sx, &sz)] {
            let two = union(a, b, proofs, doc).unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let full = scx_check::check(&two, &mut cx, scx_check::Scope::Full).unwrap();
            // Under Prove some checks of two crossing revolutions stay undecided.
            let open = matches!(proofs, Proofs::Prove) || full.undecided.is_empty();
            assert!(full.list.is_empty() && open, "{proofs:?}: {full:?}");
        }
    }
}

/// Two spindles 20 long about one middle, 45 degrees apart, the second wider than the first's 3 mm
/// by a hundredth of a micrometre, the first's seam through the point where they all but touch. The
/// seam lies on the wider wall, within the resolution, across the neck between the two caps of the
/// first: imprinted there it cuts the wider face from its outside, which runs through the tips, to
/// the hole about the far side, and is taken out again (row PF8449: left in, it was a slit). The
/// volume is `r^3 / 3` over the directions nearest each axis (Gauss).
#[test]
fn a_spindle_wider_by_a_hair_keeps_no_slit_across_its_neck() {
    let doc = Document::default();
    let (sin, cos) = fmath::sin_cos(45.0_f64.to_radians());
    let y = Vec3::new(0.0, 1.0, 0.0);
    let a = sized(Vec3::Z, y, 0.0, [3.0, 10.0], doc);
    let b = sized(Vec3::new(sin, 0.0, cos), y, 60.0, [3.0 + 1e-8, 10.0], doc);
    for (p, q) in [(&a, &b), (&b, &a)] {
        let body = union(p, q, Proofs::Sample, doc).unwrap_or_else(|e| panic!("{e:?}"));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let full = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{full:?}"
        );
        assert_eq!(body.faces().len(), 3);
        let v = volume(&body);
        assert!((v - 450.108_02).abs() <= 1e-7 * v, "{v}");
    }
}

/// A seam within a step of a point where two of the spindles touch: the walk from where the
/// seam meets the pair's curve crosses the seam before it ends at that point (row PF7507).
#[test]
fn spindles_join_with_a_seam_beside_a_crossing() {
    joined_at([359.0, 1.0, 0.0]);
    joined_at([3.0, 2.0, 1.0]);
}

/// At 1, 2 and 3 a seam comes into the other spindle a quarter of its patch from the middle:
/// the sampled search finds it from the patch's leaves, as the pin's does (row PF8448), not
/// from the patch whole.
#[test]
fn spindles_join_where_a_seam_comes_in_far_from_a_patchs_middle() {
    joined_at([1.0, 2.0, 3.0]);
}

/// The seams of the x and y spindles both a hair beside one touch, from 9e-5 to 4e-3 mm: where they
/// cross the third pair's curves the survey leaves two seeds beside the touch, and a walk from a seed
/// farther off passes one of them on its own way (row PF8658: the second union stalled there). As far
/// from the touch on its other side too, and with the third seam as near.
#[test]
fn spindles_join_with_two_seams_a_hair_beside_one_touch() {
    joined_at([0.01, 0.01, 0.0]);
    joined_at([0.01, 0.01, 0.01]);
    joined_at([0.001, 0.001, 0.0]);
    joined_at([0.05, 0.05, 0.0]);
    joined_at([0.01, 359.99, 0.0]);
}
