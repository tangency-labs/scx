// Written for solidcorex. Apache-2.0.
//! #2401: a corner of three intersecting ellipses, cut into walls at their minor axes.
//! A radius of six touches both walls exactly where they run on smoothly. Moving one
//! division back keeps the same solid and leaves just one rail on a division.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(
        &doc,
        &settings,
        &mut Scratch::new(),
        &Stop::new(),
        &NoTrace,
    ))
}

/// The corner's twelve arcs at `scale` of its size.
fn arcs(one: bool, scale: f64) -> Vec<Segment> {
    let polar = |deg: f64, r: f64| {
        let (s, c) = deg.to_radians().sin_cos();
        Point2::new(scale * r * c, scale * r * s)
    };
    let r = reach(30.0);
    let mut walls = Vec::new();
    for i in 0..6 {
        let angle = 60.0 * f64::from(i);
        let m = polar(angle + 90.0, 12.0);
        let split = if one && i == 4 { -5.0 } else { 0.0 };
        let p = polar(angle + split, reach(split));
        for (start, end) in [(polar(angle - 30.0, r), p), (p, polar(angle + 30.0, r))] {
            walls.push(Segment::Ellipse {
                centre: Point2::ORIGIN,
                major: Vec2::new(m.x, m.y),
                ratio: 0.5,
                start,
                end,
                sense: Sense::Forward,
            });
        }
    }
    walls
}

/// How far the corner's edges stand from its axis.
fn reach(deg: f64) -> f64 {
    let (s, c) = deg.to_radians().sin_cos();
    1.0 / (c * c / 36.0 + s * s / 144.0).sqrt()
}

/// Same twelve arcs in either storage order. The order is checked on the actual
/// incident faces after the extrusion, before the edge is rounded.
fn corner(one: bool, reversed: bool) -> (Brep, EdgeId, bool) {
    let r = reach(30.0);
    let mut walls = arcs(one, 1.0);
    if reversed {
        walls.rotate_right(1);
    }
    let base = Region::new(walls, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let body = under(Proofs::Prove, |cx| extrude(&base, &Frame::WORLD, span, cx))
        .unwrap()
        .body;
    let at = Point3::new(0.0, -r, 5.0);
    let edge = body
        .edges()
        .find(|e| {
            let p = e.start().point();
            let q = e.end().point();
            (p + (q - p) * 0.5).distance(at) < body.resolution().zone().mm()
        })
        .unwrap()
        .id();
    let first = body.edge(edge).unwrap().uses().next().unwrap().face();
    let left_first = first.uses().any(|u| u.start().point().x < -1.0);
    (body, edge, left_first)
}

/// The corner 10 high, its top smaller by `eps` of its size.
fn tapered(eps: f64) -> Brep {
    let section = |z: f64, scale: f64| {
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        scx_make::loft::Section::new(at, arcs(false, scale))
    };
    let sections = [section(0.0, 1.0), section(10.0, 1.0 - eps)];
    under(Proofs::Prove, |cx| {
        scx_make::loft::loft_piecewise(&sections, scx_make::loft::LoftRules::as_saved(), cx)
    })
    .unwrap()
    .body
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` turned about `axis` at `at`.
fn turned(b: &Brep, at: Point3, axis: Vec3, angle: f64) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    let turn = Affine::rotation(at, axis, angle).unwrap();
    d.transform(&turn, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// Green's theorem in coordinates along the minor and major axes. At ellipse
/// parameter t the foot is (6 cos t, 12 sin t) and its normal makes angle d with
/// the minor axis. Subtract r times the normal to find the centre on the bisector.
/// The part replaced spans two ellipse sectors. The added circular arc contributes
/// its sector and the signed triangle from the origin to its two feet.
fn expected(r: f64) -> f64 {
    let a = PI / 6.0;
    let limit = (a.tan() / 2.0).atan();
    let mut lo = -limit;
    let mut hi = limit;
    let normal = |t: f64| t.sin().atan2(2.0 * t.cos());
    for _ in 0..60 {
        let t = (lo + hi) / 2.0;
        let d = normal(t);
        let x = 6.0 * t.cos() - r * d.cos();
        let y = 12.0 * t.sin() - r * d.sin();
        if y * a.cos() < x * a.sin() {
            lo = t;
        } else {
            hi = t;
        }
    }
    let t = (lo + hi) / 2.0;
    let d = normal(t);
    let centre = (6.0 * t.cos() - r * d.cos()) / a.cos();
    10.0 * (72.0 * (5.0 * limit + t) + r * r * (a - d) + r * centre * (a - d).sin())
}

fn check(body: &Brep, edge: EdgeId, one: bool, r: f64) {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("one division {one}, r {r}, {proofs:?}");
        let got = under(proofs, |cx| blend(body, std::slice::from_ref(&ask), cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body;
        let found = under(Proofs::Prove, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
        assert_eq!(found.class, Class::Solid, "{what}");
        assert!(found.is_clean() && !found.ran_short(), "{what}: {found:?}");
        if proofs == Proofs::Prove {
            assert!(found.is_proved(), "{what}: {found:?}");
        } else {
            // A full check cannot replay the decisions made while building in Sample.
            // Only those recorded decisions may remain unchecked.
            assert_eq!(found.unchecked, scx_brep::op::decided(&got), "{what}");
        }
        if r == 6.0 {
            assert_eq!(got.faces().count(), if one { 14 } else { 13 }, "{what}");
        }
        let v = volume_of(&got);
        let want = expected(r);
        assert!(
            (v - want).abs() < 2e-6,
            "{what}: {v:.10} against {want:.10}"
        );
    }
}

#[test]
fn one_or_both_rails_end_at_the_rims_in_either_wall_order() {
    assert!((expected(6.0) - 1200.2212046255167).abs() < 1e-9);
    for one in [false, true] {
        let (a, ea, left) = corner(one, false);
        let (b, eb, other) = corner(one, true);
        assert_ne!(left, other, "the incident walls must actually change order");
        check(&a, ea, one, 6.0);
        check(&b, eb, one, 6.0);
    }
}

#[test]
fn a_smooth_division_is_neither_a_crossing_nor_a_radius_limit() {
    let (b, e, _) = corner(false, false);
    // Both sides of the division, including the two radii that refute a 5.99 mm limit.
    for r in [
        5.9999, 5.99994, 5.99999, 5.999999, 6.000001, 6.00001, 6.00006, 6.0001, 6.5,
    ] {
        check(&b, e, false, r);
    }
}

/// A move rounds each control point of a wall by itself, so the rulings of a turned wall are
/// parallel in all but their last digits.
#[test]
fn a_turned_corner_is_rounded_as_it_stands() {
    for one in [false, true] {
        let (b, e, _) = corner(one, false);
        for (at, axis, angle) in [
            (Point3::ORIGIN, Vec3::X, 0.6457718),
            (
                Point3::new(500.0, -300.0, 210.0),
                Vec3::new(-0.7, 0.2, 0.4),
                1.234,
            ),
        ] {
            let b = turned(&b, at, axis, angle);
            for r in [5.999999, 6.0, 6.000001] {
                check(&b, e, one, r);
            }
        }
    }
}

/// What the round reads to tell the divisions is part of its work, in every place that asks: one
/// unit less than it took refuses it, and as much builds it with the same count.
#[test]
fn the_divisions_are_paid_for() {
    let (b, e, _) = corner(true, false);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(6.0)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let within = |settings: Settings| {
        let made = blend(
            &b,
            std::slice::from_ref(&ask),
            &mut Cx::new(&doc, &settings, &mut Scratch::new(), &Stop::new(), &NoTrace),
        );
        made.map(|m| m.done.report.work)
    };
    let work = within(Settings::new()).unwrap();
    assert_eq!(within(Settings::new().with_budget(work)).unwrap(), work);
    for less in [1, work / 4, work / 2, 3 * work / 4] {
        let short = within(Settings::new().with_budget(work - less));
        assert!(
            matches!(short, Err(InsertError::Exhausted(_))),
            "{less} less than {work}: {short:?}"
        );
    }
}

/// A wall that really narrows upward, by `eps` of its size: its rail leaves the division. The body
/// is the loft of two corners, so its section at each height is the corner's own, scaled. A size is
/// refused or built right, and those a zone clear of the division are built.
#[test]
fn a_tapered_corner_is_not_read_as_an_extrusion() {
    for eps in [1e-6, 3e-6] {
        let b = tapered(eps);
        let e = b
            .edges()
            .find(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                let mid = p + (q - p) * 0.5;
                (q - p).length() > 9.0 && mid.x.abs() < 1e-3 && mid.y < 0.0
            })
            .unwrap()
            .id();
        // Simpson's rule over the height
        let want = |r: f64| {
            let at = |t: f64| (1.0 - eps * t).powi(2) * expected(r / (1.0 - eps * t));
            (at(0.0) + 4.0 * at(0.5) + at(1.0)) / 6.0
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for r in [5.9999, 5.999999, 6.0, 6.000001, 6.0001] {
                let what = format!("eps {eps}, r {r}, {proofs:?}");
                let ask = BlendAsk {
                    edges: vec![e],
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                };
                match under(proofs, |cx| blend(&b, std::slice::from_ref(&ask), cx)) {
                    Ok(made) => {
                        let v = volume_of(&made.done.body);
                        assert!((v - want(r)).abs() < 2e-6, "{what}: {v} {}", want(r));
                    }
                    Err(e) => assert!((r - 6.0).abs() < 1e-5, "{what}: {e}"),
                }
            }
        }
    }
}
