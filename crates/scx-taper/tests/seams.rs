// Written for solidcorex. Apache-2.0.
//! The seams of drafted walls (row PF7701): how the walls of one drawn curve at one lean join,
//! read by `scx_bodyq` from the walls' own definition. An ellipse and a closed spline are smooth
//! all round, their rims creases at the angle the lean gives; a line running into an ellipse arc
//! is tangent with a jump of curvature known at every height.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{ContinuityTolerances, Join, JoinTolerances, Limit, Order, continuity, join};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Definition, Surface};
use scx_taper::{Corner, Span, Taper, extrude};

const HEIGHT: f64 = 10.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(120.0, -40.0, 60.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

/// `outer` raised [`HEIGHT`] with the taper `degrees`, positive narrowing upward.
fn raised(outer: Vec<Segment>, frame: &Frame, degrees: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    extrude(
        &region,
        frame,
        Span::new(Length::ZERO, Length::from_mm(HEIGHT)),
        Taper::new(degrees.to_radians(), Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// SolidCraft's tolerances for an edge it hides: half a degree, and a curvature jump that turns
/// the normal by as much over the edge.
fn hides(length: f64) -> JoinTolerances {
    let angle = 0.5_f64.to_radians();
    JoinTolerances {
        gap: Document::default().resolution().zone(),
        angle,
        curvature: angle / length,
    }
}

fn walls_beside(body: &Brep, e: EdgeId) -> usize {
    let drafted = |s: &Surface| match s {
        Surface::Procedural(p) => matches!(p.definition(), Definition::DraftWall(_)),
        _ => false,
    };
    let fins = body.edge(e).unwrap();
    fins.fins()
        .filter(|f| drafted(body.face(f.face).unwrap().surface()))
        .count()
}

/// Every edge of `body`: its walls beside it and how it joins.
fn joins(body: &Brep) -> Vec<(EdgeId, usize, Join)> {
    body.edges()
        .map(|e| {
            let j = join(
                body,
                e.id(),
                &hides(100.0),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            (e.id(), walls_beside(body, e.id()), j)
        })
        .collect()
}

/// The ellipse about the origin of semi-axes `a`, `b` in its four quarters.
fn ellipse(a: f64, b: f64) -> Vec<Segment> {
    let ends = [p(a, 0.0), p(0.0, b), p(-a, 0.0), p(0.0, -b)];
    (0..4)
        .map(|i| {
            Segment::ellipse(
                p(0.0, 0.0),
                Vec2::new(a, 0.0),
                b / a,
                [ends[i], ends[(i + 1) % 4]],
                Sense::Forward,
            )
        })
        .collect()
}

/// The closed cubic spline through `q`, twice continuously differentiable at every point, its
/// derivatives there `d` the periodic solution of `d[i-1] + 4 d[i] + d[i+1] = 3 (q[i+1] - q[i-1])`.
fn closed_spline(q: [Point2; 4]) -> Vec<Segment> {
    let r = |i: usize| (q[(i + 1) % 4] - q[(i + 3) % 4]) * 3.0;
    // for four points: the opposite pairs' sums and differences solve apart
    let d: Vec<Vec2> = (0..4)
        .map(|i| {
            let (even, odd) = (r(i) + r((i + 2) % 4), r((i + 1) % 4) + r((i + 3) % 4));
            let sum = (even * 4.0 - odd * 2.0) * (1.0 / 12.0);
            (sum + (r(i) - r((i + 2) % 4)) * 0.25) * 0.5
        })
        .collect();
    (0..4)
        .map(|i| {
            let j = (i + 1) % 4;
            Segment::cubic(
                q[i],
                q[i] + d[i] * (1.0 / 3.0),
                q[j] - d[j] * (1.0 / 3.0),
                q[j],
            )
        })
        .collect()
}

/// The outward normals of a wall leaning by `lean` and of the caps are `90 - |lean|` apart along
/// one rim and `90 + |lean|` along the other.
fn rims_are_creases(rims: &[Join], lean: f64) {
    let mut angles: Vec<f64> = rims
        .iter()
        .map(|j| {
            let Join::Crease { angle, .. } = j else {
                panic!("{j:?}");
            };
            assert!(angle.hi - angle.lo < 1e-9, "{angle:?}");
            angle.mid()
        })
        .collect();
    angles.sort_by(f64::total_cmp);
    let lean = lean.to_radians().abs();
    for (i, a) in angles.iter().enumerate() {
        let want = if 2 * i < angles.len() {
            FRAC_PI_2 - lean
        } else {
            FRAC_PI_2 + lean
        };
        assert!((a - want).abs() < 1e-9, "{a} for {want}");
    }
}

#[test]
fn the_seams_of_one_drafted_curve_are_smooth_and_its_rims_creases() {
    let spline = [p(20.0, 0.0), p(0.0, 8.0), p(-20.0, 0.0), p(0.0, -9.0)];
    for (what, outer) in [
        ("ellipse", ellipse(20.0, 7.5)),
        ("spline", closed_spline(spline)),
    ] {
        for lean in [5.0, -5.0] {
            for frame in [Frame::WORLD, tilted()] {
                let body = raised(outer.clone(), &frame, lean);
                let all = joins(&body);
                assert_eq!(all.len(), 12, "{what} {lean}");
                let (seams, rims): (Vec<_>, Vec<_>) = all.into_iter().partition(|e| e.1 == 2);
                assert_eq!(seams.len(), 4, "{what} {lean}");
                for (_, _, j) in &seams {
                    assert!(j.smooth() && !j.crease(1e-9), "{what} {lean}: {j:?}");
                }
                let rims: Vec<Join> = rims.into_iter().map(|e| e.2).collect();
                rims_are_creases(&rims, lean);
            }
        }
    }
}

/// The right half of an ellipse closed by straight sides that leave it along its tangents: at
/// `(0, +-b)` the ellipse turns by `b / a^2`, so at the height `z` the drafted wall's section
/// has the radius `a^2 / b - z t` and the wall, bending across its ruling as a cone does, the
/// curvature `cos(lean) / (a^2 / b - z t)`, where the side's plane has none.
#[test]
fn a_line_into_a_drafted_arc_is_tangent_with_the_arcs_own_bend() {
    let (a, b, back) = (6.0, 4.0, 8.0);
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(
            p(0.0, 0.0),
            Vec2::new(a, 0.0),
            b / a,
            [from, to],
            Sense::Forward,
        )
    };
    for lean in [5.0_f64, -5.0] {
        let outer = vec![
            half(p(0.0, -b), p(a, 0.0)),
            half(p(a, 0.0), p(0.0, b)),
            Segment::line(p(0.0, b), p(-back, b)),
            Segment::line(p(-back, b), p(-back, -b)),
            Segment::line(p(-back, -b), p(0.0, -b)),
        ];
        let body = raised(outer, &Frame::WORLD, lean);
        let t = fmath::tan(lean.to_radians());
        let bend = |z: f64| fmath::cos(lean.to_radians()) / (a * a / b - z * t);
        let mut seen = 0;
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
            // the two joints' seams: from (0, +-b) up
            if (p0.z - p1.z).abs() < 1.0 || p0.x.abs().max(p1.x.abs()) > 1e-9 {
                continue;
            }
            seen += 1;
            assert_eq!(walls_beside(&body, e.id()), 1);
            let ask = ContinuityTolerances {
                gap: Length::from_mm(1e-9),
                angle: 1e-9,
                curvature: 1e-9,
                curvature_rate: 1e-9,
                curvature_accel: 1e-9,
            };
            let c = continuity(&body, e.id(), &ask, &mut Budget::unlimited(), &Stop::new());
            let c = c.unwrap();
            assert_eq!(c.proved, Some(Order::G1), "{c:?}");
            let Some(Limit::Refuted {
                order: Order::G2,
                at,
                drop,
            }) = c.limit
            else {
                panic!("{c:?}");
            };
            let want = bend(curve.point(at).z);
            assert!(
                drop.lo - 1e-12 <= want && want <= drop.hi + 1e-12 && drop.hi - drop.lo < 1e-9,
                "{drop:?} for {want}"
            );
            // the largest at the section of least radius
            let most = bend(0.0).max(bend(HEIGHT));
            assert!((c.measured[2].bracket.mid() - most).abs() < 1e-9, "{c:?}");
        }
        assert_eq!(seen, 2, "{lean}");
    }
}
