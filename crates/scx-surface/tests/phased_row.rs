// Written for solidcorex. Apache-2.0.
//! PF1684: a screw wall's row written on another sweep of the same screw up to a phase
//! ([`scx_surface::phased_row`]): two threads on one helix, the second turned and raised.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Definition, Motion, Procedural, Screw, Surface, Sweep, phased_row, row_path};

/// The sweep of the line `o + t d`, `t` in `[0, 1]`, by the screw about `z` of `pitch` over
/// one whole turn.
fn wall(o: Point3, d: Vec3, pitch: f64) -> Arc<Procedural> {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        pitch,
        Extent1d::new(0.0, TAU).unwrap(),
        None,
        res,
    )
    .unwrap();
    let sweep = Sweep::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        m,
    )
    .unwrap();
    Arc::new(Procedural::new(sweep).unwrap())
}

/// `p` turned by `phi` about `z` and lifted `6 phi / 2 pi`: the pitch-6 screw.
fn screwed(p: Point3, phi: f64) -> Point3 {
    let (s, c) = phi.sin_cos();
    Point3::new(p.x * c - p.y * s, p.x * s + p.y * c, p.z + 6.0 * phi / TAU)
}

fn the_screw(p: &Procedural) -> &Screw {
    let Definition::Sweep(w) = p.definition() else {
        unreachable!()
    };
    let Motion::Screw(m) = w.motion() else {
        unreachable!()
    };
    m
}

/// The row at `v = 0.5` of a flank (a line square to the axis) and of a crest (one along it),
/// on the copy started `phi` on along the helix: over the angles both turns reach, the
/// pcurve lifts to the helix point at the angle the first net reads, to the rounding, for
/// phases on and off the nets' stations, the row run either way.
#[test]
fn a_row_lifts_onto_the_phased_wall_at_its_own_angle() {
    for phi in [PI, 0.5 * PI, 1.0] {
        for (o, d) in [
            (Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            (Point3::new(2.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        ] {
            let a = wall(o, d, 6.0);
            let tip = screwed(o + d, phi) - screwed(o, phi);
            let b = wall(screwed(o, phi), tip, 6.0);
            let (ma, q) = (the_screw(&a), o + d * 0.5);
            let at = Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap());
            let lo = ma.param_at(phi);
            for sense in [1.0, -1.0] {
                let row =
                    Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(sense, 0.0)).unwrap());
                let over = if sense > 0.0 {
                    Extent1d::new(lo, TAU).unwrap()
                } else {
                    Extent1d::new(-TAU, -lo).unwrap()
                };
                let got = phased_row(&a, &row, &b, &at, over, 0.0).expect("one helix");
                assert!(got.apart < 1e-14, "{phi} {d:?}: {}", got.apart);
                let Curve2::Nurbs(n) = &got.pcurve else {
                    panic!("a rational line")
                };
                assert_eq!(n.degree(), 1);
                let sb = Surface::Procedural(b.clone());
                for i in 0..=400 {
                    let t = over.min() + (over.max() - over.min()) * f64::from(i) / 400.0;
                    let uv = got.pcurve.point(t);
                    assert_eq!(uv.y, 0.5);
                    let truth = screwed(q, ma.turn_at(sense * t));
                    let miss = (sb.point(uv) - truth).length();
                    assert!(miss < 1e-13, "{phi} {d:?} {sense} t {t}: {miss}");
                }
            }
        }
    }
}

/// Another pitch, or a row that is not an iso line, has no phased pcurve.
#[test]
fn another_screw_or_a_slanted_row_has_none() {
    let (o, d) = (Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let a = wall(o, d, 6.0);
    let b = wall(screwed(o, 1.0), screwed(o + d, 1.0) - screwed(o, 1.0), 7.0);
    let row = Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap());
    let over = Extent1d::new(1.5, TAU).unwrap();
    assert!(phased_row(&a, &row, &b, &row, over, 0.0).is_none());
    let b = wall(screwed(o, 1.0), screwed(o + d, 1.0) - screwed(o, 1.0), 6.0);
    let slant = Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.1)).unwrap());
    assert!(phased_row(&a, &slant, &b, &row, over, 0.0).is_none());
}

/// PF1684: a line on a ruling between the turn's ends (the end face of one thread inside
/// the wall of another) has the exact pcurve `u = param_at(theta)`, `v` affine, so the
/// Boolean writes it without a fit. (A crest's ruling is taken under a whole turn only, the
/// ruling route's own rule.)
#[test]
fn a_line_on_an_inner_ruling_has_its_exact_pcurve() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    {
        let (o, d) = (Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let a = wall(o, d, 6.0);
        let m = the_screw(&a);
        let theta = 1.0;
        let (p, q) = (screwed(o + d * 0.25, theta), screwed(o + d * 0.75, theta));
        let line = Curve::Line(Line::new(p, q - p).unwrap());
        let s = Surface::Procedural(a.clone());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let pc = scx_surface::pcurve_of(&line, &s, over, res).unwrap();
        let Curve2::Line(l) = &pc else {
            panic!("a line: {pc:?}")
        };
        assert_eq!(l.direction().x, 0.0, "{d:?}");
        assert!((l.origin().x - m.param_at(theta)).abs() < 1e-15, "{d:?}");
        for t in [0.0, 0.5, 1.0] {
            let miss = (s.point(pc.point(t)) - line.point(t)).length();
            assert!(miss < 1e-13, "{d:?} {t}: {miss}");
        }
    }
}

/// BB2 (the fine thread's split edge): a pcurve on one screw sweep of a line, written on
/// another sweep of the same line by the same screw that runs the other way over a part of it
/// ([`scx_surface::twin_pcurve`]): the image is the same point of the definition, for a line
/// pcurve and a NURBS one; another screw or another carrier has none within the rounding.
#[test]
fn a_pcurve_on_a_twin_wall_is_the_same_place() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::twin_pcurve;
    let (o, d) = (Point3::new(-8.0, -12.0, 0.2), Vec3::new(16.0, 0.0, 0.0));
    let a = wall(o, d, 1.0);
    // The half from x = 0 back to x = -8.
    let b = wall(Point3::new(0.0, -12.0, 0.2), Vec3::new(-8.0, 0.0, 0.0), 1.0);
    let (sa, sb) = (
        Surface::Procedural(a.clone()),
        Surface::Procedural(b.clone()),
    );
    let nurbs = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.3, 0.1], [2.0, 0.45], [5.5, 0.3]],
        Some(vec![1.0, 0.7, 1.0]),
    )
    .unwrap();
    let line = Curve2::Line(Line2::new(Point2::new(0.5, 0.2), Vec2::new(1.0, 0.05)).unwrap());
    for pc in [Curve2::Nurbs(Arc::new(nurbs)), line] {
        let got = twin_pcurve(&a, &pc, &b).expect("one line, one screw");
        assert!(got.apart < 1e-14, "{}", got.apart);
        for i in 0..=50 {
            let t = f64::from(i) / 50.0;
            let miss = (sa.point(pc.point(t)) - sb.point(got.pcurve.point(t))).length();
            assert!(miss < 1e-12, "{t}: {miss}");
        }
    }
    let other = wall(Point3::new(0.0, -12.0, 0.2), Vec3::new(-8.0, 0.0, 0.0), 2.0);
    let pc = Curve2::Line(Line2::new(Point2::new(0.5, 0.2), Vec2::new(1.0, 0.0)).unwrap());
    assert!(twin_pcurve(&a, &pc, &other).is_none());
    let off = wall(Point3::new(0.0, -11.0, 0.2), Vec3::new(-8.0, 0.0, 0.0), 1.0);
    assert!(twin_pcurve(&a, &pc, &off).is_some_and(|t| t.apart > 0.9));
}

/// BB2 (the fine thread's corner paths): a row of one screw wall lying inside another wall
/// of the same screw, with no pcurve of that wall's to read its height from
/// ([`scx_surface::row_on_wall`]): on a crest (a generator along the axis) and on a flank (one
/// square to it, met a quarter turn on), the pcurve lifts to the helix point at the row's own
/// angle, to the rounding. A wall the helix misses, or one tall enough to hold two of its
/// rows, has none.
#[test]
fn a_row_lying_inside_another_wall_has_its_exact_pcurve() {
    use scx_surface::row_on_wall;
    let a = wall(Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 6.0);
    let ma = the_screw(&a);
    let q = Point3::new(2.0, 0.0, 0.0);
    let row = Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
    let crest = wall(Point3::new(2.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 2.0), 6.0);
    let flank = wall(Point3::new(0.0, 1.0, 1.5), Vec3::new(0.0, 2.0, 0.0), 6.0);
    for (b, phi, v) in [(crest, 0.0, 0.5), (flank, 0.5 * PI, 0.5)] {
        let over = Extent1d::new(ma.param_at(phi), TAU).unwrap();
        let got = row_on_wall(&a, &row, &b, over, 0.0, 1e-5).expect("the helix's row");
        assert!(got.apart < 1e-14, "{phi}: {}", got.apart);
        let sb = Surface::Procedural(b.clone());
        for i in 0..=400 {
            let t = over.min() + (over.max() - over.min()) * f64::from(i) / 400.0;
            let uv = got.pcurve.point(t);
            assert!((uv.y - v).abs() < 1e-15, "{phi} t {t}: v {}", uv.y);
            let miss = (sb.point(uv) - screwed(q, ma.turn_at(t))).length();
            assert!(miss < 1e-13, "{phi} t {t}: {miss}");
        }
    }
    let over = Extent1d::new(0.0, TAU).unwrap();
    let wide = wall(Point3::new(3.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 2.0), 6.0);
    assert!(row_on_wall(&a, &row, &wide, over, 0.0, 1e-5).is_none());
    let tall = wall(Point3::new(2.0, 0.0, -7.0), Vec3::new(0.0, 0.0, 14.0), 6.0);
    assert!(row_on_wall(&a, &row, &tall, over, 0.0, 1e-5).is_none());
}

/// PF1730: [`row_path`] bounds how far the definition's points of a row stand apart between
/// two net `u`: the helix's length `sqrt(rho^2 + lambda^2) |theta1 - theta0|`, the closed form
/// for a flank row at `rho = 1.5` and the pitch 6 (`lambda = 6 / 2 pi`). Every chord between
/// points of the definition at net `u` on that stretch, the end spans past the turn too,
/// is within it, and the length matches the closed form to the rounding.
#[test]
fn a_rows_path_is_the_helix_length_between_its_angles() {
    let w = wall(Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 6.0);
    let m = the_screw(&w);
    let lambda = 6.0 / TAU;
    let speed = (1.5_f64 * 1.5 + lambda * lambda).sqrt();
    for (u0, u1) in [
        (0.0, PI),
        (0.3, 5.9),
        (TAU, TAU + 1e-7),
        (-1e-7, 0.0),
        (2.0, 2.0),
    ] {
        let len = row_path(&w, 0.5, u0, u1).unwrap();
        let truth = speed * (m.turn_at(u1) - m.turn_at(u0)).abs();
        assert!(
            (len - truth).abs() <= 1e-12 * (1.0 + truth),
            "{u0} {u1}: {len} vs {truth}"
        );
        let n = 64;
        for i in 0..=n {
            let u = u0 + (u1 - u0) * f64::from(i) / f64::from(n);
            let (p, q) = (w.point(Point2::new(u0, 0.5)), w.point(Point2::new(u, 0.5)));
            assert!(p.distance(q) <= len, "{u0} {u}: {} > {len}", p.distance(q));
        }
    }
}
