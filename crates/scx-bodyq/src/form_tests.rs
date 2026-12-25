// Written for solidcorex. Apache-2.0.
//! Drafted walls read through their uses (row PF7701), on pairs of walls no taper makes: two
//! that meet at a kink, and two that meet along a rim that crosses their generator's knots.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::FaceId;
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{DraftWall, Procedural, Surface};

use crate::along::{Claim, Edge, Faces, Proof, angle_claim};

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn wall(g: &Curve, range: Extent1d, slope: f64, heights: Extent1d) -> Surface {
    let w = DraftWall::new(g, range, UP, slope, heights, Length::from_mm(1e-6)).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(w).unwrap()))
}

fn line(from: Point2, along: Vec2) -> Curve2 {
    Curve2::Line(Line2::new(from, along).unwrap())
}

/// `claim` along `curve` over `over` between `a` and `b`, each with its pcurve.
fn proof(claim: Claim, curve: &Curve, over: Extent1d, [a, b]: [(&Surface, &Curve2); 2]) -> Proof {
    let f = FaceId::from_raw(0);
    let faces = Faces::between_read(
        [
            (a.0, f, Some((a.1, Sense::Forward))),
            (b.0, f, Some((b.1, Sense::Reversed))),
        ],
        over,
        1.0,
    )
    .unwrap();
    let edge = Edge::across(curve, over.min(), over.max(), faces);
    let Faces::Uses { sides, net } = &edge.faces else {
        panic!("a wall has no field");
    };
    claim
        .along_uses(&edge, sides, *net, &mut Budget::new(100_000), &Stop::new())
        .unwrap()
}

/// Two walls whose lines turn by `kink` at the origin: their unit normals `(-n + t k) /
/// sqrt(1 + t^2)` are apart by the angle of cosine `(cos(kink) + t^2) / (1 + t^2)` all the way
/// up. A kink is never read as smooth, however small beside the tolerance's own size.
#[test]
fn a_drafted_kink_is_refuted_at_its_own_angle() {
    let t = 0.1;
    for kink in [1.0_f64, 0.01] {
        let k = kink.to_radians();
        let turned = Vec3::new(fmath::cos(k), fmath::sin(k), 0.0);
        let on = |o: Point3, d: Vec3| Curve::Line(Line::new(o, d).unwrap());
        let a = on(Point3::new(-1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let b = on(Point3::ORIGIN, turned);
        let (one, up) = (ext(0.0, 1.0), ext(0.0, 5.0));
        let (wa, wb) = (wall(&a, one, t, up), wall(&b, one, t, up));
        let (pa, pb) = (
            line(Point2::new(1.0, 0.0), Vec2::new(0.0, 1.0)),
            line(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)),
        );
        let seam = on(Point3::ORIGIN, UP);
        let sides = [(&wa, &pa), (&wb, &pb)];
        let apart = fmath::acos((fmath::cos(k) + t * t) / (1.0 + t * t));
        let Proof::Fails(_, drop) = proof(angle_claim(0.9 * apart).unwrap(), &seam, up, sides)
        else {
            panic!("{kink}: not refuted");
        };
        assert!(
            drop.lo - 1e-9 <= apart && apart <= drop.hi + 1e-9,
            "{drop:?} for {apart}"
        );
        let held = proof(angle_claim(1.1 * apart).unwrap(), &seam, up, sides);
        assert!(matches!(held, Proof::Holds(_)), "{kink}: {held:?}");
    }
}

/// A half ellipse as two rational quadratics, cut off its axes, so that its speed steps at the
/// knot between them though the ellipse does not turn there: the wall above it and the wall
/// below it, one lean, are one surface across their shared rim, proved to the curvature
/// through the knot; with another lean below, the rim is a crease at the leans' difference.
#[test]
fn a_rim_across_a_generators_knots_is_proved_through_them() {
    let (a, b) = (4.0, 2.5);
    let at = |t: f64, w: f64| [a * fmath::cos(t) / w, b * fmath::sin(t) / w, 0.0];
    let (t0, t1, t2) = (0.2, 1.0, 2.6);
    let (h0, h1) = ((t1 - t0) / 2.0, (t2 - t1) / 2.0);
    let (w0, w1) = (fmath::cos(h0), fmath::cos(h1));
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let pts = vec![
        at(t0, 1.0),
        at(t0 + h0, w0),
        at(t1, 1.0),
        at(t1 + h1, w1),
        at(t2, 1.0),
    ];
    let weights = vec![1.0, w0, 1.0, w1, 1.0];
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, Some(weights)).unwrap()));
    let over = ext(0.0, 2.0);
    let above = wall(&g, over, 0.1, ext(0.0, 3.0));
    let below = wall(&g, over, 0.1, ext(-3.0, 0.0));
    let leaning = wall(&g, over, 0.2, ext(-3.0, 0.0));
    let rim = line(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
    for claim in [
        // 1e-10 mm, squared
        Claim::Gap(Ivl::from(1e-20)),
        angle_claim(1e-9).unwrap(),
        Claim::Bend(0, 1e-9),
    ] {
        let p = proof(claim, &g, over, [(&above, &rim), (&below, &rim)]);
        assert!(matches!(p, Proof::Holds(_)), "{claim:?}: {p:?}");
    }
    let p = proof(
        angle_claim(0.05).unwrap(),
        &g,
        over,
        [(&above, &rim), (&leaning, &rim)],
    );
    let want = fmath::atan(0.2) - fmath::atan(0.1);
    let Proof::Fails(_, drop) = p else {
        panic!("{p:?}");
    };
    assert!(
        drop.lo - 1e-9 <= want && want <= drop.hi + 1e-9,
        "{drop:?} for {want}"
    );
}
