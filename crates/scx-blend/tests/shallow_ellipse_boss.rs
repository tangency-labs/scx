// Written for solidcorex. Apache-2.0.
//! The foot of a shallow elliptic boss on a plate, rounded at the boss's height (row
//! `PF2463`, SolidCraft's `blend_fit::shallow_ellipse_boss_round_builds_at_and_below_its_height`).
//! A 20 x 20 x 2 plate and an ellipse of semi-axes 4 and 2 on its top, drawn as four quarter
//! conics joined into one wall (as SolidCraft's extrusion joins a drawn ellipse) and extruded
//! 0.3 up, then joined. The wall is one closed NURBS face with one seam, and the foot one
//! closed edge. At a radius equal to the boss's height the round's rail on the wall runs along
//! the wall's top rim, read on or just off the face by rounding: it is a touch, never an exit,
//! also where the march of the closed edge comes back round to its own vertex.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{Span, extrude, extrude_joined};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The ellipse's semi-axes along x and y, the plate's thickness and the boss's height.
const A: f64 = 4.0;
const B: f64 = 2.0;
const PLATE: f64 = 2.0;
const HEIGHT: f64 = 0.3;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plate with the boss joined on it; the ellipse drawn counter-clockwise from (4, 0), or
/// clockwise for `reversed`, and the boss the Boolean's first operand for `boss_first`. With
/// `by_angle` each quarter's ends are the ellipse's points `(A cos t, B sin t)` at its
/// quarter turns, read off the axes by rounding (about `1e-16`), the last ending at `2π`, an
/// ulp short of where the first starts, as a sketch draws them (row `PF2471`).
fn bossed(reversed: bool, boss_first: bool, by_angle: bool) -> Brep {
    let res = Document::default().resolution();
    let p = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]
        .map(|[x, y]| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    let plate = with_cx(|cx| {
        extrude(
            &Region::new(sides, vec![], res).unwrap(),
            &Frame::WORLD,
            Span::new(mm(0.0), mm(PLATE)),
            cx,
        )
    })
    .unwrap()
    .body;
    // the quarter from corner `i` to `i + 1`, its apex the corners' sum (an affine square's)
    let corners = [[A, 0.0], [0.0, B], [-A, 0.0], [0.0, -B]].map(|[x, y]| Point2::new(x, y));
    let at = |t: f64| Point2::new(A * fmath::cos(t), B * fmath::sin(t));
    let mut quarters: Vec<Segment> = (0..4_u32)
        .map(|i| {
            let t = 0.5 * PI * f64::from(i);
            let (a, b) = if by_angle {
                (at(t), at(t + 0.5 * PI))
            } else {
                (corners[i as usize], corners[(i as usize + 1) % 4])
            };
            let apex = Point2::new(a.x + b.x, a.y + b.y);
            let (s, e) = if reversed { (b, a) } else { (a, b) };
            Segment::conic(s, apex, e, FRAC_1_SQRT_2).unwrap()
        })
        .collect();
    if reversed {
        quarters.reverse();
    }
    let top = Frame::new(Point3::new(0.0, 0.0, PLATE), Vec3::Z, Vec3::X).unwrap();
    let boss = with_cx(|cx| {
        extrude_joined(
            &Region::new(quarters, vec![], res).unwrap(),
            &[vec![true; 4]],
            &top,
            Span::new(mm(0.0), mm(HEIGHT)),
            cx,
        )
    })
    .unwrap()
    .body;
    let (a, b) = if boss_first {
        (&boss, &plate)
    } else {
        (&plate, &boss)
    };
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The boss's foot: the one edge on the ellipse at the plate's top.
fn foot(b: &Brep) -> EdgeId {
    let got: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                (p.z - PLATE).abs() < 1e-9 && (fmath::hypot(p.x / A, p.y / B) - 1.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(got.len(), 1, "{got:?}");
    got[0]
}

/// The ellipse's perimeter, by Simpson's rule on its speed (to well under 1e-12 relative).
fn perimeter() -> f64 {
    let speed = |t: f64| fmath::hypot(A * fmath::sin(t), B * fmath::cos(t));
    let n = 20_000;
    let h = 2.0 * PI / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * speed(h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// The rounded body's volume: plate and boss, and the round's section `r^2 (1 - π/4)` swept
/// along the foot (length `L`) plus its moment about the wall `r^3 (5/6 - π/4)` times the
/// foot's whole turn `2π` (the section is the same all round a convex foot).
fn want(r: f64) -> f64 {
    let section = r * r * (1.0 - PI / 4.0);
    let moment = r * r * r * (5.0 / 6.0 - PI / 4.0);
    20.0 * 20.0 * PLATE + PI * A * B * HEIGHT + section * perimeter() + 2.0 * PI * moment
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How far `b`'s volume may lie from its closed form: every face within its rim's recorded
/// accuracy (the zone where none is recorded) of the true boundary moves the volume by at
/// most that times the boundary's area.
fn reach(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-6).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let boundary = area(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value;
    let acc = b
        .faces()
        .filter_map(scx_brep::Face::rim_accuracy)
        .map(|a| a.length().mm())
        .fold(b.resolution().zone().mm(), f64::max);
    acc * boundary
}

/// The foot's round at the boss's height and just under it builds, Full-clean, to its
/// closed form, for either sense of the drawn ellipse and either order of the join.
fn rounds_build(by_angle: bool) {
    for (reversed, boss_first) in [(false, false), (true, false), (false, true), (true, true)] {
        let body = bossed(reversed, boss_first, by_angle);
        let e = foot(&body);
        for r in [HEIGHT, 0.29] {
            let case = format!("reversed {reversed}, boss first {boss_first}, r {r}");
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let b = with_cx(|cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|err| panic!("{case}: {err}"))
                .done
                .body;
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.list.is_empty(), "{case}: {report:?}");
            assert_eq!(report.class, scx_check::Class::Solid, "{case}");
            // under the height the round leaves one check undecided (as on main); at the
            // height none
            if r == HEIGHT {
                assert!(report.undecided.is_empty(), "{case}: {report:?}");
            }
            let (got, want, reach) = (vol(&b), want(r), reach(&b));
            assert!(
                (got - want).abs() <= reach,
                "{case}: {got}, not {want} within {reach}"
            );
        }
    }
}

/// The ellipse drawn from its four axis points (row `PF2463`).
#[test]
fn a_round_as_high_as_a_shallow_ellipse_boss_builds_round_its_foot() {
    rounds_build(false);
}

/// The ellipse drawn from its points at quarter turns, an ulp off the axes: the round's rail
/// on the wall starts and ends where the wall's seam meets its top, read an ulp past the
/// seam's end, and is on the seam there (row `PF2471`).
#[test]
fn a_round_as_high_as_an_ellipse_boss_drawn_by_angle_builds_round_its_foot() {
    rounds_build(true);
}
