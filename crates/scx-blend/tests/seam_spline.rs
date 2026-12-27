// Written for solidcorex. Apache-2.0.
//! The pin's ring removal beside a seam a file wrote as a spline (`SeamIso`, `missing_arc`
//! and `extend_line_seam` in `blend/fillet_removal/ring.rs`): the post of radius 4 to `z = 6`
//! under the cap of the ball of radius 5 about `(0, 0, 3)`, the rim between them rounded 1,
//! with the cap's seam meridian (from the round's rail up to the pole) given as a NURBS curve.
//! The round deleted runs that seam on down to the sharp rim as the sphere's meridian and
//! gives the post and cap back, `96 pi + 52 pi / 3`.
//!
//! - **Exact spline**: the seam's own rational NURBS form.
//! - **Fitted spline**: a cubic through points of the meridian, as an exporter writes it;
//!   its end piece run on leaves the sphere, so only the meridian reaches the rim.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, NoClosure, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The post and cap, the cap's frame turned `turn` about the axis, the rim rounded 1.
fn domed_post(turn: f64) -> Brep {
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(turn), sin(turn), 0.0),
    )
    .unwrap();
    let ball = made::sphere(&at, mm(5.0), &doc).unwrap().body;
    let clip = made::block(
        &Frame::new(
            Point3::new(-6.0, -6.0, 6.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(12.0), mm(12.0), mm(3.0)],
        &doc,
    )
    .unwrap()
    .body;
    let cap = with_cx(|cx| boolean(&ball, &clip, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let post = made::cylinder(&Frame::WORLD, mm(4.0), mm(6.0), &doc)
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&cap, &post, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let rims: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            (q.z - 6.0).abs() < 1e-9 && (hypot(q.x, q.y) - 4.0).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges: rims,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

/// The sphere's seam: the edge whose two fins are both on the sphere's face.
fn seam(b: &Brep) -> (EdgeId, FaceId) {
    let dome = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let e = b
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { .. })
                && e.fins().len() == 2
                && e.fins().all(|f| f.face == dome)
        })
        .unwrap()
        .id();
    (e, dome)
}

/// `b` with edge `e` on `curve` over `interval`, its faces' pcurves written anew.
fn respelled(b: &Brep, e: EdgeId, curve: Curve, interval: scx_num::extent1d::Extent1d) -> Brep {
    let mut draft = b.edit();
    draft.edge_mut(e).unwrap().shape = EdgeShape::Curve { curve, interval };
    // The seam's spline has no exact pcurve on the sphere: its faces' pcurves are fitted,
    // as a file's spline seam is read.
    let doc = Document::default();
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        if draft.write_pcurves(f, &doc).is_ok() {
            continue;
        }
        let face = draft.face(f).unwrap();
        let surface = face.surface().clone();
        let loops: Vec<Vec<_>> = face
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let (written, _) = draft
            .fitted_loops(
                &surface,
                &loops,
                &[],
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::new(1 << 24),
                &Stop::new(),
            )
            .unwrap();
        draft
            .edit_face(f, |rec| {
                for (l, w) in rec.loops.iter_mut().zip(written) {
                    for (u, w) in l.uses.iter_mut().zip(w.uses) {
                        u.geom = w.geom;
                        u.bound = w.bound;
                    }
                }
            })
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

fn exact_spline(b: &Brep) -> Brep {
    let (e, _) = seam(b);
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!()
    };
    let form = curve.nurbs_form(*interval).unwrap();
    let ivl = form.curve.domain();
    respelled(b, e, Curve::Nurbs(form.curve), ivl)
}

/// `b` with its seam a cubic through `n` points of the meridian (the seam's own ends among
/// them), as an exporter fits it: not on the sphere between the points.
fn fitted_spline(b: &Brep, n: usize) -> Brep {
    bent_spline(b, n, 0.0)
}

/// As [`fitted_spline`], each inner point moved `bend` (alternately either way) across the
/// meridian's plane, along the sphere (a sideways step `bend` leaves it by about
/// `bend^2 / 10`).
fn bent_spline(b: &Brep, n: usize, bend: f64) -> Brep {
    let (e, _) = seam(b);
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!()
    };
    let data: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = interval.min() + interval.length() * i as f64 / (n - 1) as f64;
            let q = curve.point(t);
            let side = Vec3::new(0.0, 0.0, 1.0).cross(q - Point3::new(0.0, 0.0, 3.0));
            let inner = i > 0 && i + 1 < n;
            let step = match side.normalized() {
                Some(u) if inner => u.as_vec() * if i % 2 == 0 { bend } else { -bend },
                _ => Vec3::new(0.0, 0.0, 0.0),
            };
            let q = q + step;
            [q.x, q.y, q.z]
        })
        .collect();
    let t = parameters(&data, Param::Centripetal).unwrap();
    let fit = interpolate(&data, &t, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap();
    let ivl = fit.domain();
    respelled(b, e, Curve::Nurbs(fit.into()), ivl)
}

fn tori(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

const DOMED_POST: f64 = PI * 16.0 * 6.0 + PI * 4.0 * (15.0 - 2.0) / 3.0;

#[test]
fn a_ring_round_beside_an_exact_spline_seam_comes_off() {
    for turn in [0.0, 1.5] {
        let b = exact_spline(&domed_post(turn));
        let (e, _) = seam(&b);
        assert!(matches!(
            b.edge(e).unwrap().shape(),
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                ..
            }
        ));
        let done = with_cx(|cx| delete_faces(&b, &tori(&b), cx))
            .unwrap_or_else(|err| panic!("turn {turn}: {err:?}"));
        solid(&done.body);
        let v = vol(&done.body);
        assert!(
            (v - DOMED_POST).abs() <= 1e-9 * DOMED_POST,
            "turn {turn}: {v}"
        );
    }
}

/// The fitted seam's control points lie in the meridian's half-plane (the data do), so it runs
/// on as the meridian and the round comes off as for the exact spline.
#[test]
fn a_ring_round_beside_a_fitted_spline_seam_comes_off() {
    for turn in [0.0, 1.5] {
        let b = fitted_spline(&domed_post(turn), 33);
        let done = with_cx(|cx| delete_faces(&b, &tori(&b), cx))
            .unwrap_or_else(|err| panic!("turn {turn}: {err:?}"));
        solid(&done.body);
        let v = vol(&done.body);
        assert!(
            (v - DOMED_POST).abs() <= 1e-9 * DOMED_POST,
            "turn {turn}: {v}"
        );
    }
}

/// A spline seam bent off the meridian's half-plane by more than the tolerance (though on
/// the sphere within its zone) is not taken for the meridian: it keeps its own curve, as
/// before the closed-form seam lines (blend-removal slice 18): its own continuation finds no
/// meet, refused as the exact spline was before them.
#[test]
fn a_spline_seam_off_the_half_plane_keeps_its_own_curve() {
    let b = bent_spline(&domed_post(0.0), 33, 1e-3);
    let err = with_cx(|cx| delete_faces(&b, &tori(&b), cx)).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                why: NoClosure::NoMeet,
                ..
            }))
        ),
        "{err:?}"
    );
}

/// The frustum of radius `5 - z / 5` over `0 <= z <= 10`, its top rim rounded 0.5, its wall's seam
/// a spline: the round taken off, the seam runs on as the wall's ruling, `490 pi / 3`, and in a
/// mirror the same (the ruling read with its slope turned left the cone: `NotEnclosed`).
#[test]
fn a_rim_round_beside_a_cone_s_spline_seam_comes_off_in_a_mirror_too() {
    let post = with_cx(|cx| scx_make::cone(&Frame::WORLD, [mm(5.0), mm(3.0)], mm(10.0), cx))
        .unwrap()
        .body;
    let rim = post
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            matches!(curve, Curve::Circle(_)) && (curve.point(interval.mid()).z - 10.0).abs() < 1e-9
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&post, &[ask], cx)).unwrap().done.body;
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    let e = b
        .edges()
        .find(|e| e.fins().len() == 2 && e.fins().all(|f| f.face == wall))
        .unwrap()
        .id();
    for n in [None, Some(Vec3::Y), Some(Vec3::Z)] {
        let doc = Document::default();
        let mut draft = b.edit();
        if let Some(n) = n {
            let mirror = scx_num::math::Affine::reflection(Point3::ORIGIN, n).unwrap();
            draft.transform(&mirror, &doc).unwrap();
        }
        let at = draft.finish(&doc).unwrap().0;
        let EdgeShape::Curve { curve, interval } = at.edge(e).unwrap().shape() else {
            panic!()
        };
        let form = curve.nurbs_form(*interval).unwrap();
        let ivl = form.curve.domain();
        let at = respelled(&at, e, Curve::Nurbs(form.curve), ivl);
        let done = with_cx(|cx| delete_faces(&at, &tori(&at), cx))
            .unwrap_or_else(|err| panic!("{n:?}: {err:?}"));
        solid(&done.body);
        let (v, want) = (vol(&done.body), 490.0 * PI / 3.0);
        assert!((v - want).abs() <= 1e-9 * want, "{n:?}: {v}");
    }
}
