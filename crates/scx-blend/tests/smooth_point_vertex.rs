// Written for solidcorex. Apache-2.0.
//! An upright cylinder (radius 25, `z` 0 to 30) with a loft from its top circle to the circle of
//! the same radius about (0, 10, 60) joined on top, the joint rounded (rows `PF9555`,
//! `PF9556`). The joint at `z = 30` is an outside corner for `y < 0` and an inside one for `y > 0`;
//! at (25, 0, 30) and (-25, 0, 30) the walls run on into each other, and there the round has no width.
//!
//! The cylinder's seam stands at an angle of 0.6131, the loft's wall is one spline face with its
//! seam at (25, 0) and a knot line through (-25, 0), and the joint has a vertex at or beside the
//! smooth point (-25, 0, 30): a body written elsewhere had it 1.46e-6 mm off, past the knot line,
//! and every round was refused (`trace_tangent_end`) as the closing piece would have crossed the
//! line. Its end belongs on the line, within the tolerance.
//!
//! Truth ([`truth`]): the unrounded body is `37500 pi` (both parts have the section
//! `625 pi`), and the round's volume is the flux of `(0, 0, z - 30)` through the ball's envelope less that
//! through the loft's strip under it, the cylinder's strip giving none. The ball's centre is in
//! closed form from the angle of its foot on the loft; Gauss quadrature, 40 by 12 and 80
//! by 20 points agreeing to 1e-10.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_local::split_edge;
use scx_make::loft::{Loft, LoftRules, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Segment};

/// The radius of both circles.
const R: f64 = 25.0;
/// The angle of the cylinder's seam.
const SEAM: f64 = 0.6131;

/// The unrounded body, the round of 5 on both halves of the joint, and the area of the round's
/// two faces (module docs).
const PLAIN: f64 = 117_809.724_509_617;
const ROUNDED: f64 = 117_809.718_271_596;
const AREA: f64 = 81.515 + 81.305;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

/// The cylinder with the loft of `ring` joined on it, the cylinder's seam at the angle `seam`.
fn joined(ring: &[Segment], seam: f64) -> Brep {
    let doc = Document::default();
    let at = |y: f64, z: f64, x: Vec3| Frame::new(Point3::new(0.0, y, z), Vec3::Z, x).unwrap();
    let foot = at(0.0, 0.0, Vec3::new(cos(seam), sin(seam), 0.0));
    let mm = Length::from_mm;
    let lower = made::cylinder(&foot, mm(R), mm(30.0), &doc).unwrap().body;
    let sections =
        [(0.0, 30.0), (10.0, 60.0)].map(|(y, z)| Profile::new(at(y, z, Vec3::X), ring.to_vec()));
    let upper = run(Proofs::Prove, |cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
    })
    .unwrap()
    .body;
    run(Proofs::Prove, |cx| {
        boolean(&lower, &upper, BooleanOp::Union, cx)
    })
    .unwrap()
    .body
}

/// The joint's edges, with the middle of each.
fn joint(b: &Brep) -> Vec<(EdgeId, Point3)> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let [a, m] = [interval.min(), interval.mid()].map(|t| curve.point(t));
                let on = |p: Point3| (p.z - 30.0).abs() < 1e-6;
                (on(a) && on(m)).then_some((e.id(), m))
            }
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The body with one spline wall and the joint cut `off` mm past (-25, 0, 30) along it.
fn cut_beside_the_smooth_point(off: f64) -> Brep {
    let whole = Segment::circle(Point2::new(0.0, 0.0), R, Sense::Forward);
    let b = joined(&[whole], SEAM);
    let (edge, _) = joint(&b).into_iter().find(|(_, m)| m.x < 0.0).unwrap();
    // the joint's circle runs from the cylinder's seam
    let t = core::f64::consts::PI - SEAM + off / R;
    let cut = run(Proofs::Prove, |cx| split_edge(&b, edge, t, cx))
        .unwrap()
        .done
        .body;
    let near = cut
        .vertices()
        .map(|v| (v.point() - Point3::new(-R, -off, 30.0)).length())
        .fold(f64::INFINITY, f64::min);
    assert!(near < 1e-10, "{off}: {near}");
    cut
}

/// The round of 5 along the edges `edges`.
fn rounded(b: &Brep, edges: Vec<EdgeId>, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    };
    run(proofs, |cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The joint's vertex on the smooth point and 1.4633e-6 mm to either side of it: the half
/// through (0, -25, 30) asked for, the round runs on round the whole joint, Full clean, its volume the truth within the
/// trace's tolerance of 5e-6 mm over the round's area.
#[test]
fn a_vertex_beside_the_smooth_point_takes_the_round() {
    for off in [0.0, 1.4633e-6, -1.4633e-6] {
        let b = cut_beside_the_smooth_point(off);
        assert!((vol(&b) - PLAIN).abs() < 1e-6, "{off}");
        let edges = joint(&b);
        assert_eq!(edges.len(), 3, "{off}");
        let south = edges.iter().filter(|(_, m)| m.y < -20.0);
        let out = rounded(&b, south.map(|e| e.0).collect(), Proofs::Sample);
        assert_eq!(out.faces().count(), 7, "{off}");
        let report = run(Proofs::Sample, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert!(
            report.class == Class::Solid && report.list.is_empty() && report.undecided.is_empty(),
            "{off}: {report:?}"
        );
        let v = vol(&out);
        assert!((v - ROUNDED).abs() <= 5e-6 * AREA, "{off}: {v}");
    }
}

/// Proved (row `PF9555`): each half's rails cross the loft's knot line half way along, and the
/// net joined there runs on over the closing pieces at both its ends. No finding is made; the
/// faces that touch only at the smooth points are left undecided by the check.
#[test]
fn the_round_between_two_smooth_points_is_proved() {
    let o = Point2::new(0.0, 0.0);
    let [p, q] = [R, -R].map(|x| Point2::new(x, 0.0));
    let ring = [(p, q), (q, p)].map(|(a, b)| Segment::arc(o, a, b, Sense::Forward));
    let b = joined(&ring, 0.0);
    let edges = joint(&b);
    assert_eq!(edges.len(), 2);
    let out = rounded(&b, edges.into_iter().map(|e| e.0).collect(), Proofs::Prove);
    assert_eq!(out.faces().count(), 7);
    let report = run(Proofs::Prove, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(
        report.class == Class::Solid && report.list.is_empty(),
        "{report:?}"
    );
    let v = vol(&out);
    assert!((v - ROUNDED).abs() < 1e-6, "{v}");
}
