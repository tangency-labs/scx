// Written for solidcorex. Apache-2.0.
//! A wall's own seam ends on a blended edge beside a corner and parts the edge (rows `PF7118`,
//! `PF7209`): the two parts are one edge of the solid and take one round.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A rod of radius 1 and length 6 along x and a rod of radius `rb` from its middle, leaning
/// `lean` degrees off it, their seams where the frames' x directions put them (`turn` degrees
/// round the leaning rod); every edge between the two blended by `size`.
fn blended(
    rods: (f64, f64, f64),
    how: (Size, Section),
    proofs: Proofs,
) -> Result<(Class, f64, usize), String> {
    picked(rods, how, proofs, false)
}

/// [`blended`], its edges picked in the opposite order with `back`.
fn picked(
    (rb, lean, turn): (f64, f64, f64),
    (size, section): (Size, Section),
    proofs: Proofs,
    back: bool,
) -> Result<(Class, f64, usize), String> {
    let doc = Document::default();
    let mm = Length::from_mm;
    let o = Point3::new(0.0, 0.0, 0.0);
    let (c, s) = (fmath::cos(lean.to_radians()), fmath::sin(lean.to_radians()));
    let dir = Vec3::new(c, 0.0, s);
    let (x, y) = (Vec3::new(s, 0.0, -c), Vec3::new(0.0, 1.0, 0.0));
    let t = turn.to_radians();
    let hint = x * fmath::cos(t) + y * fmath::sin(t);
    let fa = Frame::new(Point3::new(-3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), y).unwrap();
    let a = made::cylinder(&fa, mm(1.0), mm(6.0), &doc).unwrap().body;
    let fb = Frame::new(o, dir, hint).unwrap();
    let b = made::cylinder(&fb, mm(rb), mm(1.0 / s + 2.0), &doc)
        .unwrap()
        .body;
    let body = within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let on_a = |q: Point3| {
        let r = fmath::hypot(q.y, q.z);
        ((r - 1.0).abs() < 1e-7 && q.x.abs() < 3.0 + 1e-7)
            || ((q.x.abs() - 3.0).abs() < 1e-7 && r < 1.0 + 1e-7)
    };
    let on_b = |q: Point3| {
        let v = q - o;
        ((v - dir * v.dot(dir)).length() - rb).abs() < 1e-7
    };
    let mut edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                on_a(q) && on_b(q)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    if back {
        edges.reverse();
    }
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let got = within(proofs, |cx| blend(&body, &[ask], cx))
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let class = within(proofs, |cx| {
        scx_check::check(&got, cx, Scope::Full).unwrap().class
    });
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = volume(
        &got,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scratch,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value;
    Ok((class, v, got.faces().count()))
}

fn round(r: f64) -> (Size, Section) {
    (Size::Radius(Length::from_mm(r)), Section::Circle)
}

/// The leaning rod's seam at 90 degrees parts the edge on the end disc beside the rim's corner
/// (12.6 degrees from it at lean 15, 1.3 at lean 16), at 0 in the edge's middle, at 270 beside
/// the other corner. The two parts take one round, on the solid whose volume the quadrature
/// gives. The seven faces are the two rods' walls, the two whole discs, the cut disc and the two
/// rounds.
#[test]
fn a_seam_on_a_rim_leaves_its_round_whole() {
    let cases = [
        (15.0, 90.0, 21.052_627_389),
        (15.0, 0.0, 21.052_627_389),
        (15.0, 270.0, 21.052_627_389),
        (16.0, 90.0, 20.909_976_3),
    ];
    for (lean, turn, truth) in cases {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (class, v, faces) = blended((0.49, lean, turn), round(0.11), proofs).unwrap();
            assert_eq!(
                (class, faces),
                (Class::Solid, 7),
                "{lean} {turn} {proofs:?}"
            );
            assert!((v - truth).abs() < 1e-6, "{lean} {turn} {proofs:?}: {v}");
        }
    }
}

/// An equal chamfer over the parted edge is the chamfer of the same solid with the seam at 180
/// degrees, where it ends on the rods' own crossing and parts nothing on the disc.
#[test]
fn a_seam_on_a_rim_leaves_its_chamfer_whole() {
    let size = Size::Chamfer(Chamfer::Equal(Length::from_mm(0.11)));
    let at = |turn: f64| {
        blended(
            (0.49, 15.0, turn),
            (size.clone(), Section::Chord),
            Proofs::Sample,
        )
        .unwrap()
    };
    let (parted, whole) = (at(90.0), at(180.0));
    assert_eq!((parted.0, parted.2), (Class::Solid, whole.2));
    assert!((parted.1 - whole.1).abs() < 1e-6, "{parted:?} {whole:?}");
}

/// A round wider than the leaning rod (0.4 beside a radius of 0.25), the seam near the rim: the
/// body the seam at 180 degrees gives.
#[test]
fn a_round_wider_than_the_rod_is_the_same_wherever_the_seam_is() {
    let at = |turn: f64| blended((0.25, 15.0, turn), round(0.4), Proofs::Sample).unwrap();
    let (parted, whole) = (at(90.0), at(180.0));
    assert_eq!((parted.0, parted.2), (Class::Solid, whole.2));
    assert!((parted.1 - whole.1).abs() < 1e-6, "{parted:?} {whole:?}");
}

/// The seam 0.21 and 0.25 from the rim's corner, either side of the length its two parts are
/// joined up to (twice the size), and the edges picked in either order: the same solid.
#[test]
fn joined_or_not_and_picked_either_way_the_round_is_the_same() {
    for turn in [74.0, 70.0] {
        for (proofs, back) in [
            (Proofs::Sample, false),
            (Proofs::Sample, true),
            (Proofs::Prove, true),
        ] {
            let rods = (0.49, 15.0, turn);
            let (class, v, faces) = picked(rods, round(0.11), proofs, back).unwrap();
            assert_eq!(
                (class, faces),
                (Class::Solid, 7),
                "{turn} {proofs:?} {back}"
            );
            assert!((v - 21.052_627_389).abs() < 1e-6, "{turn} {back}: {v}");
        }
    }
}
