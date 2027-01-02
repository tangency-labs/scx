// Written for solidcorex. Apache-2.0.
//! A ruled strip is as wide as asked, at the angle asked, all along its edge (row `PF10352`).
//!
//! Every strip is judged against its own rulings, worked out here from the edge's curve and the
//! face's shape alone: at thousands of places the vector from the edge to the far edge is held
//! against `distance` times the ruling, and the area against an integral of the strip meant.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods,
    clippy::too_many_lines
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surfacing::law::law_extend;
use scx_surfacing::ruled::{
    Corners, MeasuredFold, Ruled, RuledStrip, Rulings, StripError, StripRefusal, StripUnsupported,
    far_handles, fold_measured, ruled_strip,
};
use scx_testkit::bodies::made::{block, cylinder};

/// The approximation tolerance, with room for the measuring's own rounding.
const NEAR: f64 = 5.1e-6;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::default());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A curve in the plane `z = 0` through no more than its control points.
fn plane_curve(knots: &[f64], points: &[[f64; 2]]) -> NurbsCurve<3> {
    let degree = knots.len() - points.len() - 1;
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points.iter().map(|p| [p[0], p[1], 0.0]).collect(),
        None,
    )
    .unwrap()
}

/// The wall `tall` high on `foot`, and its top edge's curve.
fn wall(foot: &NurbsCurve<3>, tall: f64) -> (Brep, FaceId, NurbsCurve<3>) {
    let up = |p: &[f64; 3], z: f64| [p[0], p[1], p[2] + z];
    let rows = foot
        .points()
        .iter()
        .flat_map(|p| [up(p, 0.0), up(p, tall)])
        .collect();
    let surface = NurbsSurface::new(
        foot.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(foot.points().len(), 2, rows).unwrap(),
        None,
    )
    .unwrap();
    let made = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
    let top = NurbsCurve::new(
        foot.knot_vector().clone(),
        foot.points().iter().map(|p| up(p, tall)).collect(),
        None,
    )
    .unwrap();
    (made.body, made.faces, top)
}

/// A wavy edge of four cubic spans, smooth to its second derivative.
fn wave() -> NurbsCurve<3> {
    plane_curve(
        &[0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0],
        &[
            [0.0, 0.0],
            [5.0, 6.0],
            [14.0, 8.0],
            [25.0, -7.0],
            [36.0, -5.0],
            [44.0, 6.0],
            [50.0, 3.0],
        ],
    )
}

fn at(c: &Curve, over: Extent1d, f: f64) -> Point3 {
    c.point(over.min() + (over.max() - over.min()) * f)
}

/// The edge of `b` that runs through `q` at an even two-hundredth of its range, with its curve.
fn edge_on(b: &Brep, q: Point3) -> (EdgeId, Curve, Extent1d) {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let off = (0..=200)
                .map(|i| at(curve, *interval, f64::from(i) / 200.0).distance(q))
                .fold(f64::INFINITY, f64::min);
            Some((off, e.id(), curve.clone(), *interval))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, e, c, i)| (e, c, i))
        .unwrap()
}

/// The strip's edge that has no end on an end of `edge`.
fn far_edge(strip: &Brep, edge: &NurbsCurve<3>) -> (Curve, Extent1d) {
    let ends = [0.0, 1.0].map(|f| jet(edge, f).0);
    let mut far = strip.edges().filter_map(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        [e.start().point(), e.end().point()]
            .iter()
            .all(|p| ends.iter().all(|q| p.distance(*q) > 1e-9))
            .then(|| (curve.clone(), *interval))
    });
    let one = far.next().unwrap();
    assert!(far.next().is_none(), "one far edge");
    one
}

/// The point and derivative of `c` a fraction `f` of the way along.
fn jet(c: &NurbsCurve<3>, f: f64) -> (Point3, Vec3) {
    let d = c.domain();
    let side = if f >= 1.0 {
        scx_nurbs::Approach::Below
    } else {
        scx_nurbs::Approach::Above
    };
    let [p, v] = c
        .derivs::<2>(d.min() + (d.max() - d.min()) * f, side)
        .unwrap();
    (Point3::from_array(p), Vec3::from(v))
}

/// The most the vector from `edge` to the far edge of `strip` is off `d` times `ruling(point,
/// unit tangent)`, at 4001 places of the edge; the strip's far edge read at the same fraction.
fn off_rulings(
    strip: &Brep,
    edge: &NurbsCurve<3>,
    d: f64,
    ruling: &dyn Fn(Point3, Vec3) -> Vec3,
) -> f64 {
    let end = |f: f64| {
        let (p, v) = jet(edge, f);
        p + ruling(p, v * (1.0 / v.length())) * d
    };
    let (far, over) = far_edge(strip, edge);
    let back = at(&far, over, 0.0).distance(end(0.0)) > at(&far, over, 1.0).distance(end(0.0));
    (0..=4000)
        .map(|i| {
            let f = f64::from(i) / 4000.0;
            at(&far, over, if back { 1.0 - f } else { f }).distance(end(f))
        })
        .fold(0.0, f64::max)
}

/// The length of `c`, and how far its tangent turns counter-clockwise in the plane, by its own
/// spans at 2000 places each.
fn length_and_turn(c: &NurbsCurve<3>) -> (f64, f64) {
    let n = 2000 * c.knot_vector().breakpoints().count();
    let mut length = 0.0;
    for i in 0..n {
        // Simpson's rule on each step
        let f = |x: f64| jet(c, (i as f64 + x) / n as f64).1.length();
        length += (f(0.0) + 4.0 * f(0.5) + f(1.0)) / 6.0 / n as f64;
    }
    let d = c.domain();
    let turn = (0..n)
        .map(|i| {
            let (a, b) = (
                jet(c, i as f64 / n as f64).1,
                jet(c, (i + 1) as f64 / n as f64).1,
            );
            (a.x * b.y - a.y * b.x).atan2(a.dot(b))
        })
        .sum();
    (length * (d.max() - d.min()), turn)
}

/// The ruling off a wall's top edge `angle` degrees from its normal towards straight up: `side`
/// 1 for the wall's right of the curve, -1 for its left.
fn leaning(angle: f64, side: f64) -> impl Fn(Point3, Vec3) -> Vec3 {
    let (sin, cos) = angle.to_radians().sin_cos();
    move |_, t| Vec3::new(t.y * side * cos, -t.x * side * cos, sin)
}

fn strip(d: f64, rulings: Rulings, face: FaceId) -> RuledStrip {
    RuledStrip {
        face: Some(face),
        ..RuledStrip::new(d, rulings)
    }
}

fn leaned(angle: f64) -> Rulings {
    Rulings::Angle {
        angle: angle.to_radians(),
        reference: None,
    }
}

/// `rulings` off the wall's top edge, `flip`ped or not, as a unit ruling along the edge.
fn off_the_wall(angle: f64, flip: bool) -> impl Fn(Point3, Vec3) -> Vec3 {
    let lean = leaning(angle, 1.0);
    move |p, t| lean(p, t) * if flip { -1.0 } else { 1.0 }
}

/// The area of the strip meant off the wall's top edge: the width times the length, and half the
/// width squared times the turn on the outer side of it (each ruling stands square to the edge).
fn meant(d: f64, angle: f64, flip: bool, (length, turn): (f64, f64)) -> f64 {
    let side = if flip { -1.0 } else { 1.0 };
    d * length + 0.5 * d * d * angle.to_radians().cos() * turn * side
}

/// Whether the strip carries a debt of this name.
fn owes(s: &Ruled, name: &str) -> bool {
    let warnings = &s.done.report.warnings;
    warnings.iter().any(|w| format!("{w:?}").contains(name))
}

/// Off a wavy wall's top edge, on both sides, at five angles and widths from a thousandth of a
/// millimetre up: every ruling ends where asked, to the approximation tolerance, at 4001 places,
/// and the area is the integral's. (Main gave 156.5 for 29.3 mm2 at 0.5 wide.)
#[test]
fn a_strip_off_a_wavy_edge_is_as_wide_as_asked_all_along() {
    let foot = wave();
    let (b, face, top) = wall(&foot, 20.0);
    let measures = length_and_turn(&foot);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    for d in [0.001, 0.5, 2.0] {
        for angle in [0.0, 30.0, 70.0, 89.0, -45.0] {
            for flip in [false, true] {
                let r = RuledStrip {
                    flip,
                    ..strip(d, leaned(angle), face)
                };
                let s = with_cx(|cx| ruled_strip(&b, &[edge], &r, cx)).unwrap();
                assert_eq!((s.done.body.faces().len(), s.free[0]), (1, true));
                assert!(owes(&s, "RuledFarCurve"));
                // flat, it is proved to lie clear of itself; leaning, it is searched
                assert_eq!(owes(&s, "RuledStripClear"), angle != 0.0, "{d} {angle}");
                let off = off_rulings(&s.done.body, &top, d, &off_the_wall(angle, flip));
                assert!(off <= NEAR.min(1.1e-3 * d), "{d} {angle} {flip}: {off:e}");
                let (got, want) = (area_of(&s.done.body), meant(d, angle, flip, measures));
                // a far edge that far off its place changes the area by no more than along it
                let slack = 2.0 * off * measures.0 + 1e-6 * want;
                assert!(
                    (got - want).abs() <= slack,
                    "{d} {angle} {flip}: {got} {want}"
                );
            }
        }
    }
}

/// The smallest radius the curve `c` in the plane bends with to its left (1) or right (-1).
fn tightest(c: &NurbsCurve<3>, side: f64) -> f64 {
    let d = c.domain();
    let most = (1..40_000)
        .map(|i| {
            let t = d.min() + (d.max() - d.min()) * f64::from(i) / 40_000.0;
            let [_, v, a] = c.derivs::<3>(t, scx_nurbs::Approach::Above).unwrap();
            let (v, a) = (Vec3::from(v), Vec3::from(a));
            side * v.cross(a).z / v.length().powi(3)
        })
        .fold(0.0, f64::max);
    1.0 / most
}

/// A strip is built up to the radius of its edge's tightest bend on its side and refused by name
/// from there on: its rulings have crossed. A leaning strip runs into it by its level part alone.
#[test]
fn a_strip_wider_than_its_edges_bend_is_refused() {
    let foot = wave();
    let (b, face, top) = wall(&foot, 20.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    for flip in [false, true] {
        // the normal is on the curve's right: a bend to the right is on its side
        let radius = tightest(&foot, if flip { 1.0 } else { -1.0 });
        for angle in [0.0, 60.0] {
            let longest = radius / f64::to_radians(angle).cos();
            let any = RuledStrip {
                flip,
                ..strip(1.0, leaned(angle), face)
            };
            let measured = folds_at(&b, edge, &any).unwrap();
            assert!(
                (measured.widest / longest - 1.0).abs() < 1e-6,
                "{measured:?}"
            );
            for (part, folds) in [
                (0.5, false),
                (0.99, false),
                (1.01, true),
                (1.5, true),
                (3.0, true),
            ] {
                let r = RuledStrip {
                    flip,
                    ..strip(part * longest, leaned(angle), face)
                };
                let s = with_cx(|cx| ruled_strip(&b, &[edge], &r, cx));
                println!(
                    "{flip} {angle} {part}: {:?}",
                    s.as_ref().map(|s| s.free.clone())
                );
                if folds {
                    let e = s.unwrap_err();
                    assert_eq!(e, StripError::Refused(StripRefusal::Folds { strip: 0 }));
                } else {
                    let s = s.unwrap();
                    let off =
                        off_rulings(&s.done.body, &top, r.distance, &off_the_wall(angle, flip));
                    assert!(off <= NEAR, "{flip} {angle} {part}: {off:e}");
                }
            }
        }
    }
}

/// What is measured of the strip `r` off `edge`.
fn folds_at(b: &Brep, edge: EdgeId, r: &RuledStrip) -> Option<MeasuredFold> {
    with_cx(|cx| fold_measured(b, &[edge], r, 0, cx)).unwrap()
}

/// The parabola through (0, 0) and (20, 0) with its top at (10, 8) has its centre of curvature
/// there 100/16 = 6.25 below: a strip that far down folds at the top, one that leans by an angle
/// where its level part is that wide, and one on the outside nowhere. So for the edge run the other
/// way, at any size and far out.
#[test]
fn a_strip_off_a_parabola_folds_first_at_its_top() {
    for (scale, out) in [(1.0, 0.0), (0.01, 0.0), (1000.0, 0.0), (1.0, 1e5)] {
        for back in [false, true] {
            let mut points = [[0.0, 0.0], [10.0, 16.0], [20.0, 0.0]]
                .map(|[x, y]| [x * scale + out, y * scale - out]);
            if back {
                points.reverse();
            }
            let foot = plane_curve(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &points);
            let (b, face, top) = wall(&foot, 20.0 * scale);
            let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
            let said = format!("{scale} {out} {back}");
            let want = Point3::new(10.0 * scale + out, 8.0 * scale - out, 20.0 * scale);
            for angle in [0.0, 60.0] {
                let longest = 6.25 * scale / f64::to_radians(angle).cos();
                let r = |part: f64, flip: bool| RuledStrip {
                    flip,
                    ..strip(part * longest, leaned(angle), face)
                };
                let m = folds_at(&b, edge, &r(1.28, back)).unwrap();
                assert!(
                    (m.widest / longest - 1.0).abs() < 1e-9,
                    "{said} {angle}: {m:?}"
                );
                assert!(m.at.distance(want) < 1e-6 * scale, "{said} {angle}: {m:?}");
                assert_eq!(folds_at(&b, edge, &r(1.28, !back)), None, "{said} {angle}");
                let made = |part| with_cx(|cx| ruled_strip(&b, &[edge], &r(part, back), cx));
                // a far edge 20 m long that turns back at its cusps may not be followed at all
                let e = made(1.28).unwrap_err();
                let strays = matches!(e, StripError::Refused(StripRefusal::FarStrays { .. }));
                assert!(
                    e == StripError::Refused(StripRefusal::Folds { strip: 0 })
                        || (scale > 1.0 && strays),
                    "{said} {angle}: {e}"
                );
                // on that size the far edge can't be followed within the tolerance short of the fold
                // either, folded or not
                if scale <= 1.0 {
                    made(0.95).unwrap_or_else(|e| panic!("{said} {angle}: {e}"));
                }
            }
        }
    }
}

/// Two parabolas `y = x^2 / 100` up to the origin and `y = 12 x^2 / 100` after it: tightest just
/// past the joint, 1 / 0.24. With a corner there that turns to the strip's side no strip fits, and
/// the corner sets no limit to one on the other side.
#[test]
fn a_tightest_bend_at_a_joint_and_a_corner_are_measured() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let measured = |after: [[f64; 2]; 2], flip| {
        let [a, z] = after;
        let foot = plane_curve(&knots, &[[-10.0, 1.0], [-5.0, 0.0], [0.0, 0.0], a, z]);
        let (b, face, _) = wall(&foot, 20.0);
        let (edge, ..) = edge_on(&b, Point3::new(0.0, 0.0, 20.0));
        let r = RuledStrip {
            flip,
            ..strip(5.0, Rulings::Normal, face)
        };
        folds_at(&b, edge, &r)
    };
    let origin = Point3::new(0.0, 0.0, 20.0);
    let smooth = [[5.0, 0.0], [10.0, 12.0]];
    let m = measured(smooth, true).unwrap();
    assert!((m.widest - 1.0 / 0.24).abs() < 1e-9, "{m:?}");
    assert!(m.at.distance(origin) < 1e-9, "{m:?}");
    assert_eq!(measured(smooth, false), None);
    let corner = [[5.0, 5.0], [10.0, 12.0]];
    let m = measured(corner, true).unwrap();
    assert_eq!(m.widest, 0.0);
    assert!(m.at.distance(origin) < 1e-9, "{m:?}");
    assert_eq!(measured(corner, false), None);
}

/// Off the top rim of a cylinder of radius 10 a strip that leans in by 60 degrees folds on the
/// axis, `10 / sin 60` wide, wherever along the rim; off a straight edge, along one direction and on
/// handles no width is known, and a place the chain lacks is refused.
#[test]
fn an_arcs_width_is_its_radius_and_a_lines_is_not_known() {
    let c = cylinder(
        &Frame::WORLD,
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &Document::default(),
    )
    .unwrap();
    let rim: Vec<EdgeId> = c
        .body
        .face(c.faces.top)
        .unwrap()
        .uses()
        .map(|u| u.edge().id())
        .collect();
    // from the top's normal, away from the top or back over it
    let inward = |flip| RuledStrip {
        flip,
        ..strip(15.0, leaned(-60.0), c.faces.top)
    };
    let found = [false, true].map(|flip| folds_at(&c.body, rim[0], &inward(flip)));
    let m = found.iter().flatten().next().unwrap();
    assert_eq!(found.iter().flatten().count(), 1, "{found:?}");
    assert!(
        (m.widest - 10.0 / 60f64.to_radians().sin()).abs() < 1e-9,
        "{m:?}"
    );
    assert!((m.at.x.hypot(m.at.y) - 10.0).abs() < 1e-9, "{m:?}");

    let (b, face, top) = wall(&step(), 10.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    let along = strip(5.0, Rulings::Direction(Vec3::new(0.0, 1.0, 0.0)), face);
    assert_eq!(folds_at(&b, edge, &along), None);
    let level = strip(5.0, Rulings::Normal, face);
    let given = RuledStrip {
        handles: vec![Some(vec![Point3::new(1.0, 1.0, 10.0); 2])],
        ..level.clone()
    };
    assert!(folds_at(&b, edge, &level).is_some());
    assert_eq!(folds_at(&b, edge, &given), None);
    assert_eq!(
        with_cx(|cx| fold_measured(&b, &[edge], &level, 1, cx)).unwrap_err(),
        StripError::Refused(StripRefusal::Edges(1))
    );
    let straight = plane_curve(&[0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], [20.0, 7.0]]);
    let (b, face, top) = wall(&straight, 10.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    assert_eq!(folds_at(&b, edge, &strip(5.0, Rulings::Normal, face)), None);
}

/// An edge like a horseshoe, 9 wide at the neck, bending with a radius above 6 inside: a flat
/// strip inside it folds nowhere, but wider than half the neck its two arms run over each other.
#[test]
fn a_flat_strip_whose_arms_meet_is_refused() {
    // 270 degrees of a circle of radius 10, as cubics, its ends going on towards each other
    let k = 4.0 / 3.0 * (std::f64::consts::PI / 8.0).tan() * 10.0;
    let foot = plane_curve(
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        &[
            [-4.5, 14.0],
            [-4.5, 14.0 - k],
            [-10.0, 6.0],
            [-10.0, 0.0],
            [-10.0, -6.0],
            [-6.0, -10.0],
            [0.0, -10.0],
        ],
    );
    let mirrored: Vec<[f64; 2]> = foot
        .points()
        .iter()
        .map(|p| [p[0], p[1]])
        .chain(foot.points().iter().rev().skip(1).map(|p| [-p[0], p[1]]))
        .collect();
    let foot = plane_curve(
        &[
            0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 4., 4., 4., 4.,
        ],
        &mirrored,
    );
    let (b, face, top) = wall(&foot, 20.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    assert!(tightest(&foot, 1.0) > 6.0, "{}", tightest(&foot, 1.0));
    let made = |d: f64| {
        let r = RuledStrip {
            flip: true,
            ..strip(d, Rulings::Normal, face)
        };
        with_cx(|cx| ruled_strip(&b, &[edge], &r, cx))
    };
    for d in [1.0, 4.4, 4.499] {
        let s = made(d).unwrap();
        let off = off_rulings(&s.done.body, &top, d, &off_the_wall(0.0, true));
        assert!(off <= NEAR, "{d}: {off:e}");
        let want = meant(d, 0.0, true, length_and_turn(&foot));
        assert!((area_of(&s.done.body) - want).abs() < 1e-3, "{d}: {want}");
    }
    for d in [4.501, 5.0, 5.9] {
        let e = made(d).unwrap_err();
        assert!(
            matches!(
                e,
                StripError::Refused(StripRefusal::CrossesItself { strip: 0, .. })
            ),
            "{d}: {e}"
        );
    }
}

/// A flat strip along one direction off an arc of radius 10 from 0 to `end` degrees covers 5
/// times the arc's rise up to 90; past that it lies on itself, however narrow (the pin's
/// `a_flat_strip_whose_edge_turns_back_is_refused`, #42061). Out of the arc's plane it does not.
#[test]
fn a_flat_strip_whose_edge_turns_back_is_refused() {
    let made = |end: f64, along: Vec3, d: f64| {
        let (half, w) = ((end / 4.0).to_radians(), (end / 4.0).to_radians().cos());
        // the arc's two exact quarters as a wall 10 high
        let at = |a: f64, r: f64| [r * a.cos(), r * a.sin()];
        let foot = [
            at(0.0, 10.0),
            at(half, 10.0 / w),
            at(2.0 * half, 10.0),
            at(3.0 * half, 10.0 / w),
            at(4.0 * half, 10.0),
        ];
        let weights = [1.0, w, 1.0, w, 1.0];
        let surface = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(
                5,
                2,
                foot.iter()
                    .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 10.0]])
                    .collect(),
            )
            .unwrap(),
            Some(Net::new(5, 2, weights.iter().flat_map(|w| [*w, *w]).collect()).unwrap()),
        )
        .unwrap();
        let b = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
        let mid = at(2.0 * half, 10.0);
        let (edge, ..) = edge_on(&b.body, Point3::new(mid[0], mid[1], 10.0));
        with_cx(|cx| {
            ruled_strip(
                &b.body,
                &[edge],
                &strip(d, Rulings::Direction(along), b.faces),
                cx,
            )
        })
    };
    let x = Vec3::new(1.0, 0.0, 0.0);
    for end in [60.0_f64, 85.0, 89.9] {
        let want = 50.0 * end.to_radians().sin();
        let got = area_of(&made(end, x, 5.0).unwrap().done.body);
        assert!((got - want).abs() < 1e-6, "{end}: {got} {want}");
    }
    for (end, along, d) in [
        (95.0, x, 5.0),
        (120.0, x, 5.0),
        (120.0, x, 1.0),
        (120.0, x, 25.0),
        (120.0, x * -1.0, 5.0),
        (170.0, x, 5.0),
    ] {
        let e = made(end, along, d).unwrap_err();
        assert!(
            matches!(
                e,
                StripError::Refused(
                    // read at the very place the edge runs along the direction, it is known there
                    StripRefusal::CrossesItself { .. } | StripRefusal::RulingAlongEdge(_)
                )
            ),
            "{end} {along:?} {d}: {e}"
        );
    }
    for along in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.5)] {
        assert!(made(120.0, along, 5.0).is_ok(), "{along:?}");
    }
}

/// The handles listed are those of the strip built, and given back they make the same strip; a
/// list still fits when the width or the angle has changed since.
#[test]
fn listed_handles_make_the_same_strip() {
    let foot = wave();
    let (b, face, top) = wall(&foot, 20.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    for d in [0.001, 0.5, 3.0] {
        let r = strip(d, leaned(20.0), face);
        let listed = with_cx(|cx| far_handles(&b, &[edge], &r, cx)).unwrap();
        let made = |d: f64, angle: f64| {
            let r = RuledStrip {
                handles: listed.clone(),
                ..strip(d, leaned(angle), face)
            };
            with_cx(|cx| ruled_strip(&b, &[edge], &r, cx))
                .unwrap()
                .done
                .body
        };
        let off = off_rulings(&made(d, 20.0), &top, d, &off_the_wall(20.0, false));
        assert!(off <= NEAR.min(1.1e-3 * d), "{d}: {off:e}");
        let (far, _) = far_edge(&made(1.1 * d, 21.0), &top);
        let Curve::Nurbs(far) = far else {
            panic!("a spline")
        };
        assert_eq!(far.points().len(), listed[0].as_ref().unwrap().len() + 2);
    }
}

/// The same off an edge whose bend jumps, where the rulings' ends go straight on at the joint and where
/// a slanted reference turns them by 4.3 degrees: the list finds the knots of the strip it is from.
#[test]
fn listed_handles_find_their_knots_where_the_bend_jumps() {
    let (b, face, top) = wall(&jumping(), 20.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    let slanted = Rulings::Angle {
        angle: 0.7,
        reference: Some(Vec3::new(0.3, 0.2, 1.0)),
    };
    for rulings in [Rulings::Normal, slanted] {
        let r = strip(2.0, rulings, face);
        let handles = with_cx(|cx| far_handles(&b, &[edge], &r, cx)).unwrap();
        let given = RuledStrip {
            handles,
            ..r.clone()
        };
        let [fitted, kept] = [&r, &given].map(|r| {
            let made = with_cx(|cx| ruled_strip(&b, &[edge], r, cx)).unwrap();
            let Curve::Nurbs(far) = far_edge(&made.done.body, &top).0 else {
                panic!("a spline")
            };
            far
        });
        assert_eq!(fitted.knots(), kept.knots(), "{rulings:?}");
        assert_eq!(fitted.points(), kept.points(), "{rulings:?}");
    }
}

/// A round bar cut off by the plane `z = 10 + x / 2`: its cut edge is an ellipse round it, closed.
fn cut_bar() -> (Brep, FaceId, FaceId, Vec<EdgeId>) {
    let mm = |x: f64| Length::from_mm(x);
    let doc = Document::default();
    let bar = cylinder(&Frame::WORLD, mm(10.0), mm(40.0), &doc)
        .unwrap()
        .body;
    let frame = Frame::new(
        Point3::new(-60.0, -30.0, -20.0),
        Vec3::new(-0.5, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.5),
    )
    .unwrap();
    let tool = block(&frame, [mm(120.0), mm(60.0), mm(60.0)], &doc)
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&bar, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let at = |q: Point3| -> FaceId {
        b.faces()
            .map(scx_brep::Face::id)
            .find(|f| {
                scx_bodyq::face_normal_at(&b, *f, q, &mut Budget::unlimited(), &Stop::new())
                    .is_ok_and(|n| n.is_some())
            })
            .unwrap()
    };
    let wall = at(Point3::new(0.0, 10.0, 5.0));
    let cut = at(Point3::new(0.0, 0.0, 10.0));
    let rim = b.face(cut).unwrap().uses().map(|u| u.edge().id()).collect();
    (b, wall, cut, rim)
}

/// `f` summed over a full turn, 20 000 steps (a smooth function of a turn: to rounding).
fn round(f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let step = std::f64::consts::TAU / f64::from(n);
    (0..n).map(|i| f(f64::from(i) * step)).sum::<f64>() * step
}

/// Off a closed edge, an ellipse where a plane cuts a round bar. In the plane, outwards and
/// inwards, the strip's area is the length times the width and more or less a disc of its width;
/// inwards up to the ellipse's tightest bend, 8.944. Off the bar's wall every ruling is level and
/// points off the axis, and the area is an integral over the turn.
#[test]
fn a_strip_off_a_closed_edge_is_as_wide_as_asked_all_round() {
    let (b, wall, cut, rim) = cut_bar();
    let made = |r: &RuledStrip| with_cx(|cx| ruled_strip(&b, &rim, r, cx));
    let length = round(|t| (100.0 + 25.0 * t.sin().powi(2)).sqrt());
    for (d, flip) in [
        (0.01, false),
        (0.5, false),
        (12.0, false),
        (0.5, true),
        (8.9, true),
    ] {
        let r = RuledStrip {
            flip,
            ..strip(d, Rulings::Tangent, cut)
        };
        let s = made(&r).unwrap();
        let disc = std::f64::consts::PI * d * d * if flip { -1.0 } else { 1.0 };
        let (got, want) = (area_of(&s.done.body), d * length + disc);
        assert!((got - want).abs() < 4e-4, "{d} {flip}: {got} {want}");
    }
    let r = RuledStrip {
        flip: true,
        ..strip(9.0, Rulings::Tangent, cut)
    };
    let e = made(&r).unwrap_err();
    assert_eq!(e, StripError::Refused(StripRefusal::Folds { strip: 0 }));
    for (d, flip) in [(0.5, false), (12.0, false), (0.5, true), (9.0, true)] {
        let r = RuledStrip {
            flip,
            ..strip(d, Rulings::Normal, wall)
        };
        let s = made(&r).unwrap();
        let way = if flip { -1.0 } else { 1.0 };
        let want = round(|t| {
            // Simpson's rule across the strip
            let f = |x: f64| ((10.0 + way * d * x).powi(2) + 25.0 * t.sin().powi(2)).sqrt();
            (0..100)
                .map(|i| {
                    let x = f64::from(i) / 100.0;
                    (f(x) + 4.0 * f(x + 0.005) + f(x + 0.01)) / 600.0
                })
                .sum::<f64>()
                * d
        });
        let got = area_of(&s.done.body);
        assert!((got - want).abs() < 4e-4, "{d} {flip}: {got} {want}");
        // the far edge's points stand level with the edge, on the round of that radius
        let mut fars = 0;
        for e in s.done.body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            // the far edges alone: both ends out there
            if [e.start().point(), e.end().point()]
                .iter()
                .any(|q| (q.x.hypot(q.y) - 10.0 - way * d).abs() > 1e-6)
            {
                continue;
            }
            fars += 1;
            for i in 0..=500 {
                let q = at(curve, *interval, f64::from(i) / 500.0);
                let out = q.x.hypot(q.y);
                let level = 10.0 + 5.0 * q.x / out;
                let off = (out - 10.0 - way * d).hypot(q.z - level);
                assert!(off <= NEAR, "{d} {flip}: {off:e} at {q:?}");
            }
        }
        assert!(fars > 0, "{d} {flip}");
    }
    let r = RuledStrip {
        flip: true,
        ..strip(12.0, Rulings::Normal, wall)
    };
    assert_eq!(
        made(&r).unwrap_err(),
        StripError::Refused(StripRefusal::Folds { strip: 0 })
    );
}

/// An edge whose bend jumps from a radius of 17.8 to 4.96 at a joint (a knot held twice, once less
/// than its degree).
fn jumping() -> NurbsCurve<3> {
    plane_curve(
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        &[
            [0.0, 0.0],
            [6.0, 0.0],
            [14.0, 0.0],
            [24.0, 3.0],
            [32.0, 14.0],
            [33.0, 28.0],
        ],
    )
}

/// The horseshoe of #4796: a spline through nine points, bent alike on both sides of each of its
/// joints and held there as often as its degree. Its other half is this one mirrored.
fn horseshoe() -> NurbsCurve<3> {
    let half = [
        [-12.0, 27.8],
        [-8.02817010373699, 23.3888624224983],
        [-4.056340207473981, 18.977724844996597],
        [-5.0, 14.6],
        [-5.381310013572836, 12.831067665185312],
        [-6.565207373303888, 11.067590867459906],
        [-7.7, 9.2],
        [-10.289840628952204, 4.937756315098967],
        [-12.623919020135318, 0.13323399812400183],
        [-11.3, -4.1],
        [-9.97520957911205, -8.336020303959884],
        [-4.987604789556025, -12.0],
        [0.0, -12.0],
    ];
    let other = half.iter().rev().skip(1).map(|p| [-p[0], p[1]]);
    let points: Vec<_> = half.iter().copied().chain(other).collect();
    let mut knots = vec![0.0; 4];
    for t in [
        1.0,
        1.4040757236801762,
        2.3262633566814492,
        3.2490579716697208,
        4.171852586657993,
        5.0940402196592665,
        5.498115943339443,
    ] {
        knots.extend([t; 3]);
    }
    knots.extend([6.498115943339445; 4]);
    plane_curve(&knots, &points)
}

/// The least radius of `c` before and after each of its knots and at `parts` places of each span.
fn least_radius(c: &NurbsCurve<3>, parts: u32) -> f64 {
    let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|(t, _)| t).collect();
    let mut least = f64::INFINITY;
    for w in breaks.windows(2) {
        for q in 0..=parts {
            let t = (w[0] + (w[1] - w[0]) * f64::from(q) / f64::from(parts)).min(w[1]);
            let side = if q == parts {
                scx_nurbs::Approach::Below
            } else {
                scx_nurbs::Approach::Above
            };
            let [_, v, a] = c.derivs::<3>(t, side).unwrap().map(Vec3::from);
            let l = v.length();
            least = least.min(l * l * l / v.cross(a).length());
        }
    }
    least
}

/// The far edge of a strip off an edge with joints has no spans too short for its control points, so
/// the full check finds nothing (#4796): at a joint the edge runs smoothly through (the horseshoe),
/// at one its bend jumps at, and at one held once.
#[test]
fn a_far_edge_has_no_false_corner_at_a_joint() {
    // what is left of the least radius on the inside of the bend, worked out from the edge itself
    let left = |foot: &NurbsCurve<3>, d: f64, flip: bool| {
        let side = if flip { -1.0 } else { 1.0 };
        let n = 4000 * foot.knot_vector().breakpoints().count();
        let domain = foot.domain();
        let far = (0..=n).map(|i| {
            let t = domain.min() + (domain.max() - domain.min()) * i as f64 / n as f64;
            let at = |s| {
                let [_, v, a] = foot.derivs::<3>(t, s).unwrap();
                let speed = v[0].hypot(v[1]);
                let bend = (v[0] * a[1] - v[1] * a[0]) / (speed * speed * speed);
                (1.0 / bend + side * d).abs()
            };
            at(scx_nurbs::Approach::Above).min(at(scx_nurbs::Approach::Below))
        });
        far.fold(f64::INFINITY, f64::min)
    };
    for (name, foot, strips) in [
        (
            "horseshoe",
            horseshoe(),
            &[(6.0, false), (4.0, false), (4.0, true), (0.5, false)][..],
        ),
        (
            "jump",
            jumping(),
            &[(6.0, false), (4.0, false), (4.0, true), (0.5, true)],
        ),
        ("wave", wave(), &[(6.0, false), (6.0, true), (0.5, false)]),
    ] {
        let (b, face, top) = wall(&foot, 20.0);
        let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
        for &(d, flip) in strips {
            let what = format!("{name} {d} {flip}");
            let r = RuledStrip {
                flip,
                ..strip(d, Rulings::Normal, face)
            };
            let made = with_cx(|cx| ruled_strip(&b, &[edge], &r, cx)).unwrap();
            let body = made.done.body;
            let off = off_rulings(&body, &top, d, &off_the_wall(0.0, flip));
            assert!(off <= NEAR, "{what}: {off:e}");
            let Curve::Nurbs(far) = far_edge(&body, &top).0 else {
                panic!("{what}: a spline")
            };
            let breaks: Vec<f64> = far.knot_vector().breakpoints().map(|(t, _)| t).collect();
            let least = breaks.windows(2).map(|w| w[1] - w[0]).fold(1.0, f64::min);
            assert!(least > 1e-3, "{what}: a span {least:e} long");
            let (got, want) = (least_radius(&far, 4), left(&foot, d, flip));
            assert!((got - want).abs() <= 0.05 * want, "{what}: {got}, {want}");
            let full = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
            assert!(full.list.is_empty(), "{what}: {:?}", full.list);
            assert!(bends(&made.done.report.warnings).is_empty(), "{what}");
        }
    }
}

/// A bend that is really too tight is still told: the horseshoe's tightest is 6.22763, and a strip 6.2266
/// wide on the inside of it leaves a radius of 0.001.
#[test]
fn a_far_edge_that_bends_too_tightly_is_reported() {
    let foot = horseshoe();
    assert!((tightest(&foot, -1.0) - 6.22763).abs() < 1e-5);
    let (b, face, top) = wall(&foot, 20.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    let r = strip(6.2266, Rulings::Normal, face);
    let made = with_cx(|cx| ruled_strip(&b, &[edge], &r, cx)).unwrap();
    let full = with_cx(|cx| scx_check::check(&made.done.body, cx, scx_check::Scope::Full)).unwrap();
    let told = (full.list.iter()).any(|f| matches!(f, scx_check::Finding::CurveShape { .. }));
    assert!(told, "{:?}", full.list);
    // and by the strip itself, with the radius and the place
    let Curve::Nurbs(far) = far_edge(&made.done.body, &top).0 else {
        panic!("a spline")
    };
    let [(of, radius, at)] = bends(&made.done.report.warnings)[..] else {
        panic!("{:?}", made.done.report.warnings)
    };
    assert_eq!(of, edge);
    assert!(
        (radius - least_radius(&far, 16)).abs() <= 1e-9,
        "{radius:e}"
    );
    let near = (0..=40_000)
        .map(|i| jet(&far, f64::from(i) / 40_000.0).0.distance(at))
        .fold(f64::INFINITY, f64::min);
    assert!(near < 1e-2, "{at:?} is {near:e} off the far edge");
    // as the sheet extended by the same strip says
    let law = with_cx(|cx| law_extend(&b, &[edge], core::f64::consts::FRAC_PI_2, 6.2266, cx));
    let law = law.unwrap();
    let full = with_cx(|cx| scx_check::check(&law.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(!full.list.is_empty());
    assert_eq!(bends(&law.report.warnings).len(), 1, "{:?}", law.report);
}

/// The edge, the radius and the place of each far edge said to bend too tightly.
fn bends(warnings: &[Warning]) -> Vec<(EdgeId, f64, Point3)> {
    let bend = |w: &Warning| match (w.entity, w.kind) {
        (Entity::Edge(e), WarningKind::FarEdgeBendsTightly { radius, at }) => {
            let [x, y, z] = at.map(Mm::mm);
            Some((e, radius.mm(), Point3::new(x, y, z)))
        }
        _ => None,
    };
    warnings.iter().filter_map(bend).collect()
}

/// The horseshoe's wall with a net that leans another way from its middle on.
fn leaning_net() -> (Brep, FaceId, NurbsCurve<3>) {
    let foot = horseshoe();
    let n = foot.points().len();
    let mut points = Vec::new();
    for (i, p) in foot.points().iter().enumerate() {
        let lean = if i >= n / 2 {
            24.0 * (i as f64 / (n - 1) as f64 - 0.5)
        } else {
            0.0
        };
        for (r, down) in [(0.0, 0.0), (1.0, 7.0), (2.0, 15.0)] {
            points.push([p[0] + 0.3 * r * lean, p[1] + 0.1 * r * r * lean, -down]);
        }
    }
    let surface = NurbsSurface::new(
        foot.knot_vector().clone(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 3, points).unwrap(),
        None,
    )
    .unwrap();
    let made = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
    (made.body, made.faces, foot)
}

/// Within a thousandth of the width at which the rulings' ends come to a point, a far curve can lie
/// within the tolerance of them and turn with a radius of 6e-10 mm. Such a one is not handed out:
/// more knots follow the bend, or the strip is refused for it by name. Read at 1024 places of each
/// span: at five widths of the small wall a round has 1.01e-5 at 16 places and 8.9e-6 between them.
#[test]
fn no_far_edge_turns_more_tightly_than_the_resolution() {
    let small = |foot: NurbsCurve<3>| {
        let points: Vec<[f64; 2]> = foot
            .points()
            .iter()
            .map(|p| [0.05 * p[0], 0.05 * p[1]])
            .collect();
        wall(&plane_curve(foot.knots(), &points), 1.0)
    };
    // the horseshoe's joints held once, as often as its bend needs
    let whole = horseshoe();
    let mut simple = whole.clone();
    for (t, _) in whole.knot_vector().breakpoints() {
        if t > 0.0 && t < whole.domain().max() {
            simple = simple
                .remove_knot_against(&whole, t, 2, 1e-9)
                .unwrap()
                .curve;
        }
    }
    for (name, (b, face, top), d, built) in [
        ("small", small(horseshoe()), 0.311_281_636_241_289, true),
        (
            "small, simple joints",
            small(simple),
            0.311_281_636_241_289,
            true,
        ),
        ("leaning", leaning_net(), 8.057_837_836_417_606, true),
        (
            "leaning, nearer",
            leaning_net(),
            8.058_737_836_417_606,
            false,
        ),
    ]
    .into_iter()
    .chain((0..6).map(|i| {
        let d = 0.311_306_636_241_289 + 1e-6 * f64::from(i);
        ("between the places", small(horseshoe()), d, true)
    })) {
        let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
        let made = with_cx(|cx| ruled_strip(&b, &[edge], &strip(d, Rulings::Normal, face), cx));
        if !built {
            let e = made.unwrap_err();
            let StripError::Refused(StripRefusal::BendsTooTightly { radius, .. }) = e else {
                panic!("{name}: {e}")
            };
            assert!(radius < 1e-5, "{name}: {radius:e}");
            continue;
        }
        let made = made.unwrap();
        let Curve::Nurbs(far) = far_edge(&made.done.body, &top).0 else {
            panic!("{name}: a spline")
        };
        // the full check lists these bends
        assert_eq!(bends(&made.done.report.warnings).len(), 1, "{name}");
        let least = least_radius(&far, 1024);
        assert!(least >= 1e-5, "{name} {d}: a radius of {least:e}");
    }
}

/// An edge whose bend jumps at a joint, and the wavy one far from the origin: the far curve follows there too.
#[test]
fn a_jump_of_bend_and_a_place_far_out_change_nothing() {
    let away = plane_curve(
        wave().knots(),
        &wave()
            .points()
            .iter()
            .map(|p| [p[0] + 12_345.0, p[1] - 23_456.0])
            .collect::<Vec<_>>(),
    );
    for (name, foot) in [("jump", jumping()), ("away", away)] {
        let (b, face, top) = wall(&foot, 20.0);
        let measures = length_and_turn(&foot);
        let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
        for d in [0.5, 3.0] {
            for flip in [false, true] {
                let r = RuledStrip {
                    flip,
                    ..strip(d, leaned(25.0), face)
                };
                let s = with_cx(|cx| ruled_strip(&b, &[edge], &r, cx)).unwrap();
                let off = off_rulings(&s.done.body, &top, d, &off_the_wall(25.0, flip));
                assert!(off <= NEAR, "{name} {d} {flip}: {off:e}");
                let (got, want) = (area_of(&s.done.body), meant(d, 25.0, flip, measures));
                assert!((got - want).abs() < 4e-4, "{name} {d} {flip}: {got} {want}");
            }
        }
    }
}

/// The same off an arc that is a circle's (a disc's sector is its face): its far edge is an arc
/// about a centre moved with it.
#[test]
fn a_flat_strip_off_an_arc_moves_its_centre() {
    let made = |end: f64, along: Vec3, d: f64| {
        let (sin, cos) = end.to_radians().sin_cos();
        let (o, a, z) = (
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(10.0 * cos, 10.0 * sin),
        );
        let region = Region::new(
            vec![
                Segment::Line { start: o, end: a },
                Segment::Arc {
                    centre: o,
                    start: a,
                    end: z,
                    sense: Sense::Forward,
                },
                Segment::Line { start: z, end: o },
            ],
            Vec::new(),
            Document::default().resolution(),
        )
        .unwrap();
        let b = with_cx(|cx| scx_make::sheet(&[region], &Frame::WORLD, cx))
            .unwrap()
            .body;
        let (sin, cos) = (0.5 * end).to_radians().sin_cos();
        let (edge, ..) = edge_on(&b, Point3::new(10.0 * cos, 10.0 * sin, 0.0));
        let r = RuledStrip::new(d, Rulings::Direction(along));
        with_cx(|cx| ruled_strip(&b, &[edge], &r, cx))
    };
    let x = Vec3::new(1.0, 0.0, 0.0);
    for (end, along, d) in [(60.0_f64, x, 5.0), (60.0, x * -1.0, 5.0), (85.0, x, 0.1)] {
        let want = d * 10.0 * end.to_radians().sin();
        let got = area_of(&made(end, along, d).unwrap().done.body);
        assert!(
            (got - want).abs() < 1e-9,
            "{end} {along:?} {d}: {got} {want}"
        );
    }
    for (end, d) in [(95.0, 5.0), (120.0, 1.0), (120.0, 5.0), (120.0, 25.0)] {
        let e = made(end, x, d).unwrap_err();
        assert!(
            matches!(e, StripError::Refused(StripRefusal::CrossesItself { .. })),
            "{end} {d}: {e}"
        );
    }
}

/// An edge that starts and ends level, with a slope of 1/32 halfway.
fn step() -> NurbsCurve<3> {
    plane_curve(
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0625], [3.0, 0.0625]],
    )
}

/// However large the body: 0.001 off the top of a wall 100 000 high the edge moved along its first
/// ruling misses the ruling halfway by 3.124e-5, less than the pin's 1e-9 of the size, and is no
/// answer. A strip along one direction off the same wall is that edge moved, exactly.
#[test]
fn a_narrow_strip_off_a_tall_wall_is_as_wide_as_asked() {
    let foot = step();
    for tall in [20.0, 100_000.0] {
        let (b, face, top) = wall(&foot, tall);
        let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
        for d in [0.001, 0.01] {
            let made = |rulings| {
                with_cx(|cx| ruled_strip(&b, &[edge], &strip(d, rulings, face), cx)).unwrap()
            };
            let s = made(Rulings::Normal);
            assert_eq!(s.free, [true], "{tall} {d}");
            let off = off_rulings(&s.done.body, &top, d, &off_the_wall(0.0, false));
            assert!(off <= 1.1e-3 * d, "{tall} {d}: {off:e}");
            let s = made(Rulings::Direction(Vec3::new(0.0, -1.0, 0.0)));
            assert_eq!(s.free, [false], "{tall} {d}");
            let off = off_rulings(&s.done.body, &top, d, &|_, _| Vec3::new(0.0, -1.0, 0.0));
            assert!(off <= 1e-9, "{tall} {d}: {off:e}");
            assert!(!owes(&s, "RuledStripClear"), "{tall} {d}");
        }
    }
}

/// Handles whose far edge rises all the way and stays between the strip's sides, and whose strip
/// still folds: `x = 3u + v (9u - 27u^2 + 18u^3)`, `y = (3u^2 - 2u^3)/16 + v` is `(3/2, 331/432)`
/// at `(1/3, 3/4)` and at `(1/2, 635/864)`. With the two handles in their order it does not, and
/// covers 1 over the edge's 3 across.
#[test]
fn handles_that_fold_a_strip_inside_a_simple_outline_are_refused() {
    let (b, face, top) = wall(&step(), 10.0);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    let made = |xs: [f64; 2]| {
        let r = RuledStrip {
            flip: true,
            handles: vec![Some(vec![
                Point3::new(xs[0], 1.0, 10.0),
                Point3::new(xs[1], 1.0625, 10.0),
            ])],
            ..strip(1.0, Rulings::Normal, face)
        };
        with_cx(|cx| ruled_strip(&b, &[edge], &r, cx))
    };
    assert_eq!(
        made([4.0, -1.0]).unwrap_err(),
        StripError::Refused(StripRefusal::Folds { strip: 0 })
    );
    let s = made([1.0, 2.0]).unwrap();
    assert!((area_of(&s.done.body) - 3.0).abs() < 1e-6);
    assert!(!owes(&s, "RuledStripClear"));
    // leaning rulings that stay in order are no fold: they lean 3/2 u (1 - u) along an edge that
    // climbs 3/8 u (1 - u), and lose the integral of the product, 9/16 of 1/30
    let s = made([1.5, 2.5]).unwrap();
    assert!((area_of(&s.done.body) - 2.98125).abs() < 1e-6);
}

/// `(t^2, t^3 - t, t)` for `t` in `[-2, 2]` is over itself at `t = -1` and `1`, 2 apart: a strip
/// straight up from it passes through itself when it is higher than that, on one span or on many.
#[test]
fn a_strip_up_through_itself_is_refused_on_any_number_of_spans() {
    // the blossoms of t^2, t^3 - t and t
    let points = [[-2.0; 3], [-2.0, -2.0, 2.0], [-2.0, 2.0, 2.0], [2.0; 3]]
        .iter()
        .map(|[a, b, c]| {
            let t = (a + b + c) / 3.0;
            [(a * b + b * c + c * a) / 3.0, a * b * c - t, t]
        })
        .collect();
    let knots = [[-2.0; 4], [2.0; 4]].concat();
    let one = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    let mut many = one.clone();
    for k in 1..64 {
        many = many.insert_knot(-2.0 + f64::from(k) / 16.0, 1).unwrap();
    }
    for edge in [one, many] {
        let rows = edge
            .points()
            .iter()
            .flat_map(|p| [*p, [p[0] + 9.0, p[1], p[2]]])
            .collect();
        let surface = NurbsSurface::new(
            edge.knot_vector().clone(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(edge.points().len(), 2, rows).unwrap(),
            None,
        )
        .unwrap();
        let made = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
        let (id, ..) = edge_on(&made.body, jet(&edge, 0.5).0);
        let up = |d: f64| {
            let r = strip(d, Rulings::Direction(Vec3::Z), made.faces);
            with_cx(|cx| ruled_strip(&made.body, &[id], &r, cx))
        };
        let spans = edge.points().len() - 3;
        let e = up(3.0).unwrap_err();
        let StripError::Refused(StripRefusal::CrossesItself { strip: 0, at }) = e else {
            panic!("{spans}: {e}")
        };
        assert!((at.x - 1.0).hypot(at.y) < 1e-4, "{spans}: {at:?}");
        let s = up(1.9).unwrap();
        assert_eq!(s.free, [false], "{spans}");
        assert!(!owes(&s, "RuledStripClear"), "{spans}");
    }
}

/// A wall over the cubic (-2, 0), (-12, 20), (12, 20), (2, 0), its mouth 4 wide, and a strip off its
/// top edge that leans in, 30 degrees up from level. The ruling at either end of the edge comes toward
/// the plane between them by cos 30 * 2 / sqrt 5 of its length, so from sqrt 5 / cos 30 = 2.582 on
/// the strip runs through itself. All of it faces much the same way, up. To the outside it is clear.
#[test]
fn a_strip_whose_two_ends_run_into_each_other_is_refused() {
    let limit = 5.0_f64.sqrt() / 30.0_f64.to_radians().cos();
    for size in [1.0, 10.0] {
        let ends = [[-2.0, 0.0], [-12.0, 20.0], [12.0, 20.0], [2.0, 0.0]];
        let one = plane_curve(
            &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            &ends.map(|p| p.map(|x| x * size)),
        );
        let mut many = one.clone();
        for k in 1..64 {
            many = many.insert_knot(f64::from(k) / 64.0, 1).unwrap();
        }
        for foot in [one, many] {
            let (b, face, top) = wall(&foot, 25.0 * size);
            let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
            let made = |part: f64, flip: bool| {
                let r = RuledStrip {
                    flip,
                    ..strip(part * limit * size, leaned(30.0), face)
                };
                with_cx(|cx| ruled_strip(&b, &[edge], &r, cx))
            };
            let case = format!("size {size}, {} points", foot.points().len());
            for part in [0.4, 0.8, 0.995] {
                let s = made(part, false).unwrap();
                assert!(owes(&s, "RuledStripClear"), "{case}, {part}");
            }
            for part in [1.003, 1.05, 1.2, 1.5] {
                let e = made(part, false).unwrap_err();
                let StripError::Refused(StripRefusal::CrossesItself { strip: 0, at }) = e else {
                    panic!("{case}, {part}: {e}")
                };
                assert!(at.x.abs() < 1e-4 * size, "{case}, {part}: {at:?}");
            }
            for part in [0.4, 1.05, 1.5, 3.0] {
                assert!(made(part, true).is_ok(), "{case}, {part} outward");
            }
        }
    }
}

/// The same wall with its mouth closed by a flat one. A strip off both that leans in has to be cut back
/// at the two corners, which is not made for a curved strip at any width. From 2.582 on the refusal is
/// that the curved one runs through itself: it is asked at its full width, before a corner takes any of
/// it away, though cut back at 116.57 degrees it would be clear up to 3.737. Leaning out both are made.
#[test]
fn a_curved_strip_to_be_cut_back_at_a_corner_is_refused_at_any_width() {
    let foot = plane_curve(
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[[-2.0, 0.0], [-12.0, 20.0], [12.0, 20.0], [2.0, 0.0]],
    );
    let mouth = plane_curve(&[0.0, 0.0, 1.0, 1.0], &[[2.0, 0.0], [-2.0, 0.0]]);
    let [(round, _, top), (flat, _, line)] = [&foot, &mouth].map(|c| wall(c, 25.0));
    let both = with_cx(|cx| stitch(&[&round, &flat], Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert_eq!((both.faces().len(), both.edges().len()), (2, 6));
    let rim = [&top, &line].map(|c| edge_on(&both, jet(c, 0.5).0).0);
    for corners in [Corners::Mitre, Corners::Round] {
        let made = |width: f64, flip: bool| {
            let r = RuledStrip {
                flip,
                corners,
                ..RuledStrip::new(width, leaned(30.0))
            };
            with_cx(|cx| ruled_strip(&both, &rim, &r, cx))
        };
        for width in [0.5, 2.5] {
            let e = made(width, false).unwrap_err();
            assert!(
                matches!(
                    e,
                    StripError::Unsupported(StripUnsupported::CutBackCurved(_))
                ),
                "{corners:?} {width}: {e}"
            );
        }
        for width in [3.0, 3.5, 4.0] {
            let e = made(width, false).unwrap_err();
            assert!(
                matches!(e, StripError::Refused(StripRefusal::CrossesItself { .. })),
                "{corners:?} {width}: {e}"
            );
        }
        if corners == Corners::Round {
            for width in [0.5, 3.0, 4.0] {
                assert!(made(width, true).is_ok(), "{width} outward");
            }
        }
    }
}

/// A ramp of one turn and a quarter that climbs 1 a turn, with a strip 3 wide off its edge: seen from
/// above the strip lies over itself, 1 apart, and it meets itself nowhere.
#[test]
fn a_strip_that_climbs_over_itself_is_built() {
    let points: Vec<[f64; 3]> = (0..=30)
        .map(|k| {
            let (sin, cos) = (f64::from(k) * 15.0).to_radians().sin_cos();
            [10.0 * cos, 10.0 * sin, f64::from(k) / 24.0]
        })
        .collect();
    let knots = [
        vec![0.0; 3],
        (0..=28).map(f64::from).collect(),
        vec![28.0; 3],
    ]
    .concat();
    let foot = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    let (b, face, top) = wall(&foot, 0.5);
    let (edge, ..) = edge_on(&b, jet(&top, 0.5).0);
    for flip in [false, true] {
        let r = RuledStrip {
            flip,
            ..strip(3.0, leaned(0.0), face)
        };
        let s = with_cx(|cx| ruled_strip(&b, &[edge], &r, cx)).unwrap();
        assert_eq!(s.done.body.faces().len(), 1, "{flip}");
    }
}
