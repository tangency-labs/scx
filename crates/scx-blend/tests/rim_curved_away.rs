// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered where the face round it curves away and comes back (rows `PF6641`,
//! `PF6216`): the top falls from a crest to a valley and rises past it, the hole goes down beside
//! the crest. The chamfer is held from the edge, each foot its size along its face's own section
//! (ruling D59). Up to 8.266 its chord stays under the top, though its foot is past the valley,
//! and the body stands at the volume its sections give. A wider one's chord comes out of the top
//! short of its foot, first where the hole is farthest from the crest: no such chamfer is there,
//! and it is refused.
//!
//! The top is `z = -6 s^2 + 20 s^4`, `x = 14 s`, `s` in `[-1, 1]`, in two faces that meet
//! smoothly at the crest `x = 0`; the block runs down to `z = -40` and along `y` from -70 to 0;
//! the hole, r 2, is about the vertical axis at `(0.5, -35)`. So the rim is a closed chain of
//! links on two faces whose wedges differ, which is held from the edge. On the hole's wall the
//! rim bends by a radius of `14^2 / 12` = 16.3 at the crest, wider than every size here, so the
//! feet there do not fold.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, PlanError, Size, TraceError, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Findings, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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

/// The block with its hole, and the hole's top rim.
fn waved() -> (Brep, Vec<EdgeId>) {
    let p = |x: f64, z: f64| Point2::new(x, z);
    // the top's quartic, a half each side of the crest, by its controls: over `s` in `[0, 1]`,
    // `-6 s^2 + 20 s^4` has 0, 0, -1, -3, 14
    let falls = [
        (0.0, 0.0),
        (3.5, 0.0),
        (7.0, -1.0),
        (10.5, -3.0),
        (14.0, 14.0),
    ];
    let right: Vec<Point2> = falls.iter().rev().map(|&(x, z)| p(x, z)).collect();
    let left: Vec<Point2> = falls.iter().map(|&(x, z)| p(-x, z)).collect();
    holed(vec![
        Segment::bezier(&right).unwrap(),
        Segment::bezier(&left).unwrap(),
        Segment::line(p(-14.0, 14.0), p(-14.0, -40.0)),
        Segment::line(p(-14.0, -40.0), p(14.0, -40.0)),
        Segment::line(p(14.0, -40.0), p(14.0, 14.0)),
    ])
}

/// The same with a top that hangs over the valley: flat at the crest, down to -0.37 at `x = 7`, up
/// to vertical at `(13.2, 3.7)` and back to `(10, 9)`.
fn overhung() -> (Brep, Vec<EdgeId>) {
    let p = |x: f64, z: f64| Point2::new(x, z);
    let right = [
        p(10.0, 9.0),
        p(16.0, 5.0),
        p(14.0, -3.0),
        p(7.0, 0.0),
        p(0.0, 0.0),
    ];
    let left = [
        p(0.0, 0.0),
        p(-7.0, 0.0),
        p(-14.0, -3.0),
        p(-21.0, -3.0),
        p(-28.0, -3.0),
    ];
    holed(vec![
        Segment::bezier(&right).unwrap(),
        Segment::bezier(&left).unwrap(),
        Segment::line(p(-28.0, -3.0), p(-28.0, -40.0)),
        Segment::line(p(-28.0, -40.0), p(24.0, -40.0)),
        Segment::line(p(24.0, -40.0), p(24.0, 9.0)),
        Segment::line(p(24.0, 9.0), p(10.0, 9.0)),
    ])
}

/// The block of the outline `outline`, its first segments the top, with its hole, and the
/// hole's top rim.
fn holed(outline: Vec<Segment>) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let smooth = vec![false; outline.len()];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let along = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let block = scx_make::extrude_joined(
        &region,
        &[smooth],
        &along,
        scx_make::Span::new(mm(0.0), mm(70.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let up = Frame::new(Point3::new(0.5, -35.0, -50.0), Vec3::Z, Vec3::X).unwrap();
    let hole = scx_make::cylinder(&up, mm(2.0), mm(100.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let holed = boolean(
        &block,
        &hole,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim = holed
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|k| {
                let q = curve.point(interval.min() + interval.length() * f64::from(k) / 4.0);
                (fmath::hypot(q.x - 0.5, q.y + 35.0) - 2.0).abs() < 1e-6 && q.z > -5.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    (holed, rim)
}

/// The rim of `body` chamfered by `d` under `proofs`.
fn chamfered(
    body: &Brep,
    rim: &[EdgeId],
    d: f64,
    proofs: Proofs,
) -> Result<(Brep, Findings), InsertError> {
    chamfered_under(body, rim, d, &Settings::new().with_proofs(proofs))
}

fn chamfered_under(
    body: &Brep,
    rim: &[EdgeId],
    d: f64,
    settings: &Settings,
) -> Result<(Brep, Findings), InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: rim.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let made = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?;
    let made = made.done.body;
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    Ok((made, report))
}

/// Built, Full clean under Sample, at the volume the sections give.
///
/// Truth, apart from the kernel: the block less the hole,
/// `40 x 28 x 70 + 70 int z dx - 4 pi (40 - 6 (1.25 / 14^2) + 20 (3.5625 / 14^4))` (the last
/// bracket the top's mean over the hole's disc), less each size's wedge, by sections in the
/// planes square to the rim, both feet traced by arc length on the faces' equations, Richardson
/// of 100 and 200 steps, Gauss-Legendre round the rim split at the crest.
#[test]
fn a_rim_whose_top_falls_away_and_rises_is_chamfered_at_its_sections_volume() {
    let (body, rim) = waved();
    assert_eq!(rim.len(), 3, "{rim:?}");
    let bare = {
        // 70 times the integral of the top over `[-14, 14]`: `28 (-6 / 3 + 20 / 5)`
        let top = 70.0 * 28.0 * 2.0;
        let disc = -6.0 * 1.25 / 196.0 + 20.0 * 3.5625 / 38_416.0;
        40.0 * 28.0 * 70.0 + top - 4.0 * std::f64::consts::PI * (40.0 + disc)
    };
    for (d, wedge) in [
        (4.0, 165.523_005),
        (6.0, 428.611_886),
        (8.0, 819.689_900),
        (8.2, 865.008_752),
    ] {
        // 8.2 is the last size short of the limit (8.266): under both proofs (row PF5703)
        let proofs: &[Proofs] = if d > 8.1 {
            &[Proofs::Sample, Proofs::Prove]
        } else {
            &[Proofs::Sample]
        };
        for &proofs in proofs {
            let (made, report) = chamfered(&body, &rim, d, proofs).unwrap();
            assert_eq!(report.class, Class::Solid, "{d} {proofs:?} {report:?}");
            if proofs == Proofs::Sample {
                assert!(report.is_clean(), "{d} {report:?}");
            }
            let v = vol(&made);
            assert!(
                (v - (bare - wedge)).abs() < 1e-3,
                "{d} {proofs:?}: {v} {bare} {wedge}"
            );
        }
    }
}

/// Row `PF6641`: past 8.266 the chord crosses the top short of its foot. By the same sections,
/// apart from the kernel, the chord leaves the foot along the top's own tangent at 8.2663 where
/// the hole is farthest from the crest (`x = 2.5`), and comes out of the top by 0.07 at 10 and
/// 0.26 at 12. Such a chamfer was built with its flat through the top, and at 12 and 14 Sample's
/// Full check found nothing wrong. Refused under both proofs, on the top.
#[test]
fn a_chamfer_whose_chord_comes_out_of_its_own_top_is_refused() {
    let (body, rim) = waved();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [8.3, 10.0, 12.0, 14.0] {
            let got = chamfered(&body, &rim, d, proofs).map(|(b, _)| vol(&b));
            let Err(InsertError::Plan(PlanError::Trace { cause, .. })) = &got else {
                panic!("{d} {proofs:?}: {got:?}");
            };
            let TraceError::ChordCrosses {
                face: Some(face), ..
            } = cause
            else {
                panic!("{d} {proofs:?}: {cause:?}");
            };
            let top = body.face(*face).unwrap().surface();
            assert!(!matches!(top, Surface::Cylinder(_)), "{d} {proofs:?}");
        }
    }
}

/// Row `PF6216` (t2 1222aU): what its proof lets through that the feet's tangents did not, this
/// refusal still catches. On the overhung top a foot 14 or 16 from the edge stands past the
/// vertical, its tangent turned through the hole wall's: refused before as leaving the wedge, a
/// question no longer asked of a chamfer held from the edge. Its chord runs over the top's
/// hollow, by 2.3 and 5.8 in the hole's middle section, as it does at 12, where the foot has not
/// turned. None is built.
#[test]
fn a_foot_turned_past_the_wall_is_no_way_round_the_refusal() {
    let (body, rim) = overhung();
    assert_eq!(rim.len(), 3, "{rim:?}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [12.0, 14.0, 16.0] {
            let got = chamfered(&body, &rim, d, proofs).map(|(b, _)| vol(&b));
            assert!(
                matches!(
                    got,
                    Err(InsertError::Plan(PlanError::Trace {
                        cause: TraceError::ChordCrosses { .. },
                        ..
                    }))
                ),
                "{d} {proofs:?}: {got:?}"
            );
        }
    }
}

/// A plate with half a ball of radius 10 cut out of it, or standing on it, whose rim runs through
/// both poles of the ball's own frame, and its volume with the rim chamfered by 1.
///
/// Truth: the foot on the ball is an arc of 1 from the rim, at the angle 0.1; the foot on the plate
/// at the radius 11. All is of revolution about the plate's normal, so the wedge is the frustum of
/// radii 11 and `10 cos 0.1` and height `h = 10 sin 0.1` less the ball's slice of that height: taken
/// from the plate round the pocket, added to it round the dome.
fn half_ball(op: BooleanOp) -> (Brep, f64) {
    let doc = Document::default();
    let at = |o: Point3| Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at(Point3::ORIGIN), mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let plate = scx_make::block(
        &at(Point3::new(-20.0, 0.0, -20.0)),
        [mm(40.0), mm(20.0), mm(40.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let pi = std::f64::consts::PI;
    let (h, r) = (10.0 * fmath::sin(0.1), 10.0 * fmath::cos(0.1));
    let slice = pi * (100.0 * h - h * h * h / 3.0);
    let wedge = pi * h / 3.0 * (121.0 + 11.0 * r + r * r) - slice;
    let half = 2000.0 * pi / 3.0;
    let want = if op == BooleanOp::Subtract {
        32_000.0 - half - wedge
    } else {
        32_000.0 + half + wedge
    };
    let body = boolean(&plate, &ball, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    (body, want)
}

/// The edges of [`half_ball`]'s rim.
fn ball_rim(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|k| {
                let q = curve.point(interval.min() + interval.length() * f64::from(k) / 4.0);
                q.y.abs() < 1e-9 && (fmath::hypot(q.x, q.z) - 10.0).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// How far [`half_ball`]'s chamfer on nets may be off in volume, a regression allowance and not a
/// bound: its face is fitted, and is allowed the resolution's fit accuracy (5e-6) times the cone's
/// area, 4.77e-4.
fn fitted() -> f64 {
    let (h, r) = (10.0 * fmath::sin(0.1), 10.0 * fmath::cos(0.1));
    let cone = std::f64::consts::PI * (11.0 + r) * fmath::hypot(11.0 - r, h);
    Document::default().resolution().approx().mm() * cone
}

/// Row `PF6850`: [`half_ball`]'s rim chamfered by 1, on the body's own faces and on their NURBS
/// image, whose net has no partials at a pole to walk the section by; with nets promoted to closed
/// forms and with them kept.
#[test]
fn a_rim_through_a_poles_net_is_chamfered_at_its_sections_volume() {
    for op in [BooleanOp::Subtract, BooleanOp::Union] {
        let (own, want) = half_ball(op);
        let twin = scx_bodyq::nurbs_twin(&own, &[]).unwrap().body;
        for (body, name) in [(&own, "own"), (&twin, "nurbs")] {
            let rim = ball_rim(body);
            for (proofs, kept) in [
                (Proofs::Sample, false),
                (Proofs::Prove, false),
                (Proofs::Sample, true),
                (Proofs::Prove, true),
            ] {
                let what = format!("{op:?} {name} {proofs:?} kept {kept} {rim:?}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(kept);
                let (made, report) = chamfered_under(body, &rim, 1.0, &settings)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(report.class, Class::Solid, "{what} {report:?}");
                assert!(report.is_clean(), "{what} {report:?}");
                let v = vol(&made);
                let allowed = if name == "own" { 1e-5 } else { fitted() };
                assert!((v - want).abs() < allowed, "{what}: {v} {want} {allowed}");
            }
        }
    }
}

/// `net` as an import may give it: at each side that is one point, the second stored product
/// `w P` moved by a unit in the last place of the pole's distance along `axis`.
fn moved_poles(net: &NurbsSurface<3>, axis: usize, way: f64) -> NurbsSurface<3> {
    let (weighted, weights) = (net.weighted_points().unwrap(), net.weights().unwrap());
    let (rows, cols) = (weighted.nrows(), weighted.ncols());
    let mut stored = weighted.points().to_vec();
    let mut poles = 0;
    for (side, at) in [
        (Boundary::UMin, 1),
        (Boundary::UMax, (rows - 1) * cols + 1),
        (Boundary::VMin, cols),
        (Boundary::VMax, 2 * cols - 1),
    ] {
        if net.boundary_collapsed(side, 0.0).unwrap() {
            stored[at][axis] += way * (10.0_f64.next_up() - 10.0);
            poles += 1;
        }
    }
    assert_eq!(poles, 2);
    let knots = |axis| net.knot_vector(axis).clone();
    NurbsSurface::from_homogeneous(
        knots(ParamAxis::U),
        knots(ParamAxis::V),
        Net::new(rows, cols, stored).unwrap(),
        weights.clone(),
    )
    .unwrap()
}

/// [`half_ball`] on nets whose poles' stored rows are a unit in the last place off one point, either
/// way. At a pole the rim runs along `x`, so a row moved along `y` or `z` stays in the section's plane,
/// and one moved along `x` leaves it. Where a chamfer is made it is the ball's to the fit.
///
/// Two of the twelve are refused before a section is read: the trace's seed takes the net's normal at
/// the pole, which the moved row turns, and finds no wedge there. That is a gap of that reading, and is
/// held here as it is: no other refusal, and no wrong body. Four more were refused as tangent ends
/// until an end was read by the limit its edge comes in to (row `PF7170`).
#[test]
fn a_rim_through_a_pole_moved_by_a_rounding_is_chamfered_at_its_sections_volume_or_refused() {
    for op in [BooleanOp::Subtract, BooleanOp::Union] {
        let (own, want) = half_ball(op);
        let twin = scx_bodyq::nurbs_twin(&own, &[]).unwrap().body;
        for (axis, way) in [0, 1, 2].into_iter().flat_map(|a| [(a, 1.0), (a, -1.0)]) {
            let mut draft = twin.edit();
            let mut changed = 0;
            for face in own.faces() {
                if matches!(face.surface(), Surface::Sphere(_)) {
                    let record = draft.face_mut(face.id()).unwrap();
                    let Surface::Nurbs(net) = &record.surface else {
                        panic!("the ball's twin is a net");
                    };
                    record.surface = Surface::Nurbs(Arc::new(moved_poles(net, axis, way)));
                    changed += 1;
                }
            }
            assert!(changed > 0);
            let (body, _) = draft.finish(&Document::default()).unwrap();
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{op:?} axis {axis} way {way} {proofs:?}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(true);
                let got = chamfered_under(&body, &ball_rim(&body), 1.0, &settings);
                let unread = op == BooleanOp::Subtract && axis != 0 && way < 0.0;
                if unread && let Err(got) = &got {
                    let InsertError::Plan(PlanError::Trace { cause, .. }) = got else {
                        panic!("{what}: {got:?}");
                    };
                    let early = matches!(cause, TraceError::KnifeEdge { .. });
                    assert!(early, "{what}: {cause:?}");
                    continue;
                }
                let (made, report) = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(report.class, Class::Solid, "{what} {report:?}");
                assert!(report.is_clean(), "{what} {report:?}");
                let v = vol(&made);
                assert!((v - want).abs() < fitted(), "{what}: {v} {want}");
            }
        }
    }
}
