// Written for solidcorex. Apache-2.0.
//! A screw sweep of a cubic profile cut by a cylinder on its axis ([`super::screw_cylinder_under`],
//! row PF4280): the profile runs from `(5, 0, 0)` to `(6, 0, 0.5)` bowed off the chord, screwed
//! about `z` at pitch 2 through two turns, and the cylinder of radius 5.5 stands on `z`. The
//! profile crosses the radius once, so the wall meets the cylinder along one helix of radius
//! 5.5 through both turns. The certified form reads only straight spans; the sampled arm finds
//! the crossing by samples.

use core::f64::consts::TAU;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Procedural, Screw, Surface, Sweep, offset_screwed};

use super::screw::{Asked, quadratic_crossings};
use super::{Closed, Intersection, intersect, screw_cylinder_under};

const RADIUS: f64 = 5.5;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn within() -> Length {
    res().approx()
}

/// The bowed cubic flank screwed about `z` at pitch 2 through two turns, and its extent.
fn flank() -> (Procedural, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let cubic = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [5.0, 0.0, 0.0],
            [5.3, 0.0, 0.25],
            [5.7, 0.0, 0.3],
            [6.0, 0.0, 0.5],
        ],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(cubic.into()), range, m).unwrap();
    (
        Procedural::new(sweep).unwrap(),
        Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap(),
    )
}

/// The cylinder of radius 5.5 on `z`, from height -1 to 9.
fn cylinder() -> (Surface, Extent2d) {
    let f = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(RADIUS), Sense::Forward).unwrap();
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, TAU * RADIUS, 10.0).unwrap(),
    )
}

/// Under Sample the sampled arm answers one helix on the cylinder through both turns, its
/// mark the site's; under Prove the certified form has no answer for a cubic profile and no
/// mark is made (the caller traces the net).
#[test]
fn a_cubic_flank_meets_a_coaxial_cylinder_by_sampled_rows_under_sample_only() {
    let (wall, we) = flank();
    let (c, ce) = cylinder();
    let mut mark = None;
    let proved = screw_cylinder_under(Proofs::Prove, (&wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert!(proved.is_none(), "{proved:?}");
    assert!(mark.is_none());
    let sampled = screw_cylinder_under(Proofs::Sample, (&wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert_eq!(
        mark.map(|m| m.site().owed()),
        Some(Owed::ScrewCylinderSampled)
    );
    let Some(Intersection::Pieces { curves, .. }) = sampled else {
        panic!("{sampled:?}");
    };
    assert_eq!(curves.len(), 1);
    let c = &curves[0];
    let mut lowest = f64::INFINITY;
    let mut highest = f64::NEG_INFINITY;
    for i in 0..=64 {
        let p = c
            .curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0);
        let rho = scx_num::fmath::hypot(p.x, p.y);
        assert!((rho - RADIUS).abs() < 1e-6, "{rho}");
        lowest = lowest.min(p.z);
        highest = highest.max(p.z);
    }
    // Two turns at pitch 2: the helix rises 4.
    assert!((highest - lowest - 4.0).abs() < 1e-6, "{lowest} {highest}");
    // The curve is the net's own row: its given pcurve on the net maps onto it.
    let on_net = c.pcurves[0].as_ref().expect("the net's row is given");
    for i in 0..=64 {
        let t = c.span.min() + c.span.length() * f64::from(i) / 64.0;
        let [u, v] = on_net.curve.point(t, Approach::Above).unwrap();
        let q = Point3::from_array(wall.net().point([u, v], [Approach::Above; 2]).unwrap());
        assert!((q - c.curve.point(t)).length() < 1e-9, "{t}");
    }
}

/// The same flank as a plain net, as a face moved off a thread is stored, is cut by the cylinder in
/// closed form with nothing sampled, whichever comes first (row PF11534): one row of the net itself, at
/// the radius, through both turns. A cylinder the profile stands clear of meets it nowhere; one about
/// another axis, and a net that is no screw's sweep, go the general way as before.
#[test]
fn a_flank_stored_as_a_net_meets_a_coaxial_cylinder_along_its_own_row() {
    let (wall, we) = flank();
    // A move leaves its rounding on the net: every other row off by more than an exact arc may be.
    let n = wall.shared_net();
    let mut pts = n.points().clone();
    for i in (3..pts.nrows()).step_by(2) {
        for p in pts.row_mut(i).unwrap() {
            p[0] += 3e-10;
        }
    }
    let net = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        pts,
        n.weights().cloned(),
    );
    let net = Surface::Nurbs(net.unwrap().into());
    let acc = [Accuracy::ZERO; 2];
    let (c, ce) = cylinder();
    let mut top = f64::NAN;
    for wall_first in [true, false] {
        let found = if wall_first {
            intersect(&net, &we, &c, &ce, acc, res())
        } else {
            intersect(&c, &ce, &net, &we, acc, res())
        };
        let Closed::Solved(Intersection::Pieces { curves, points }) = found else {
            panic!("{found:?}");
        };
        assert!(points.is_empty());
        assert_eq!(curves.len(), 1);
        let got = &curves[0];
        let row = got.pcurves[usize::from(!wall_first)].as_ref().unwrap();
        let mut heights = [f64::INFINITY, f64::NEG_INFINITY];
        for i in 0..=64 {
            let t = got.span.min() + got.span.length() * f64::from(i) / 64.0;
            let p = got.curve.point(t);
            let rho = scx_num::fmath::hypot(p.x, p.y);
            assert!((rho - RADIUS).abs() < 1e-9, "{rho}");
            let [u, v] = row.curve.point(t, Approach::Above).unwrap();
            assert!(net.point(Point2::new(u, v)).distance(p) < 1e-9, "{t}");
            heights = [heights[0].min(p.z), heights[1].max(p.z)];
        }
        top = heights[1];
        // two turns at pitch 2
        assert!((heights[1] - heights[0] - 4.0).abs() < 1e-9, "{heights:?}");
    }
    // A cylinder that starts part of the way up cuts the row off there.
    let f = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
    let short =
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(RADIUS), Sense::Forward).unwrap());
    for found in [
        intersect(&net, &we, &short, &ce, acc, res()),
        intersect(&short, &ce, &net, &we, acc, res()),
    ] {
        let Closed::Solved(Intersection::Pieces { curves, .. }) = found else {
            panic!("{found:?}");
        };
        assert_eq!(curves.len(), 1);
        let c = &curves[0];
        let [a, b] = [c.span.min(), c.span.max()].map(|t| c.curve.point(t).z);
        assert!((a.min(b) - 1.0).abs() < 2e-5, "{a} {b}");
        assert!((a.max(b) - top).abs() < 1e-9, "{a} {b} {top}");
    }
    let about = |x: f64, r: f64| {
        let f = Frame::new(Point3::new(x, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        let ce = Extent2d::from_bounds(0.0, 0.0, TAU * r, 10.0).unwrap();
        intersect(&net, &we, &Surface::Cylinder(c), &ce, acc, res())
    };
    assert!(matches!(
        about(0.0, 6.01),
        Closed::Solved(Intersection::Empty)
    ));
    assert!(matches!(about(0.01, RADIUS), Closed::General));
    let Surface::Nurbs(n) = &net else { panic!() };
    let mut pts = n.points().clone();
    pts.row_mut(6).unwrap()[1][2] += 1e-3;
    let bent = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        pts,
        n.weights().cloned(),
    )
    .unwrap();
    let bent = intersect(&Surface::Nurbs(bent.into()), &we, &c, &ce, acc, res());
    assert!(matches!(bent, Closed::General));
}

/// A steep flank, 750 high over a radius 5 to 6 at pitch 2, as a plain net whose last row stands `off`
/// nearer the axis, and its extent. It reaches the radius 5.5 at the height 375 at its start and at
/// 379 at its end; `off` lifts it there by 750 times as much.
fn steep(off: f64) -> (Surface, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let cubic = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        (0..4)
            .map(|i| [5.0 + f64::from(i) / 3.0, 0.0, 250.0 * f64::from(i)])
            .collect(),
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(cubic.into()), range, m).unwrap();
    let wall = Procedural::new(sweep).unwrap();
    let n = wall.shared_net();
    let mut pts = n.points().clone();
    let last = pts.nrows() - 1;
    for p in pts.row_mut(last).unwrap() {
        p[0] -= off;
    }
    let net = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        pts,
        n.weights().cloned(),
    );
    (
        Surface::Nurbs(net.unwrap().into()),
        Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap(),
    )
}

/// What the rounding on a net can move a crossing by reaches the face's own limits (row PF11534): a
/// net off by 5e-8 mm at its end meets a cylinder that starts 3.75e-5 mm above the row of the sweep it
/// is read as, and that is not said to be a miss. Where no limit is near, a miss is told.
#[test]
fn a_crossing_the_nets_rounding_moves_past_a_limit_is_no_miss() {
    // The cylinder from the height `h` up, over the angles `around`.
    let both = |off: f64, h: f64, [a0, a1]: [f64; 2], u1: f64| {
        let (net, we) = steep(off);
        let we = Extent2d::from_bounds(we.min().x, we.min().y, u1, we.max().y).unwrap();
        let f = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(f, Length::from_mm(RADIUS), Sense::Forward).unwrap();
        let [x0, x1] = [a0, a1].map(|a| c.from_step(Point2::new(a, 0.0)).x);
        let ce = Extent2d::from_bounds(x0, 0.0, x1, 10.0).unwrap();
        let c = Surface::Cylinder(c);
        let acc = [Accuracy::ZERO; 2];
        [
            intersect(&net, &we, &c, &ce, acc, res()),
            intersect(&c, &ce, &net, &we, acc, res()),
        ]
    };
    let (round, all) = ([0.0, TAU], 2.0 * TAU);
    // The net's own points on the cylinder, inside both faces by more than the resolution.
    let (Surface::Nurbs(net), _) = steep(5e-8) else {
        panic!()
    };
    for (u, v) in [
        (2.0 * TAU, 0.500_000_049_999_999_1),
        (2.0 * TAU - 1e-5, 0.500_000_049_990_702_7),
    ] {
        let p = net.point([u, v], [Approach::Below; 2]).unwrap();
        assert!((scx_num::fmath::hypot(p[0], p[1]) - RADIUS).abs() < 1e-12);
        assert!(p[2] > 379.000_02 + 1e-5, "{}", p[2]);
    }
    for met in both(5e-8, 379.000_02, round, all) {
        assert!(matches!(met, Closed::General), "{met:?}");
    }
    // A piece the limit cuts off: how far it reaches is not told either.
    for met in both(5e-8, 378.0, round, all) {
        assert!(matches!(met, Closed::General), "{met:?}");
    }
    // Clear of the limit by more than the rounding can move it, or with none on the net.
    for met in both(5e-8, 379.01, round, all) {
        assert!(
            matches!(met, Closed::Solved(Intersection::Empty)),
            "{met:?}"
        );
    }
    for met in both(0.0, 379.000_02, round, all) {
        assert!(
            matches!(met, Closed::Solved(Intersection::Empty)),
            "{met:?}"
        );
    }
    // A profile this steep is not held to its height by its own rounding either.
    for met in both(0.0, 378.0, round, all) {
        assert!(matches!(met, Closed::General), "{met:?}");
    }
    // The same at the sides of a cylinder of part of a turn: the wall ends at the angle `end`.
    let p = net.point([1.0, 0.5], [Approach::Below; 2]).unwrap();
    let end = scx_num::fmath::atan2(p[1], p[0]);
    for met in both(5e-8, 374.0, [end + 1e-7, 3.0], 1.0) {
        assert!(matches!(met, Closed::General), "{met:?}");
    }
    for met in both(5e-8, 374.0, [end + 1e-3, 3.0], 1.0) {
        assert!(
            matches!(met, Closed::Solved(Intersection::Empty)),
            "{met:?}"
        );
    }
}

/// A straight flank's offset (the pin's linear fit, row PF4397) is a screw sweep of straight
/// spans, so the certified form answers it under Prove with no mark: the route the pin's
/// `thread_cylinder_section` certifies on its linear profile, which the sampled arm stands
/// in for only on a profile of other spans.
#[test]
fn a_straight_flanks_offset_meets_a_coaxial_cylinder_by_the_certified_form() {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[5.0, 0.0, 0.0], [6.0, 0.0, 0.5]],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(line.into()), range, m).unwrap();
    let flank = Surface::Procedural(std::sync::Arc::new(Procedural::new(sweep).unwrap()));
    let offset = offset_screwed(
        &flank,
        0.05,
        within().mm() * 0.5,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .expect("a screwed line offsets");
    let Surface::Procedural(wall) = &offset.surface else {
        panic!("{:?}", offset.surface);
    };
    let we = Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap();
    let (c, ce) = cylinder();
    // The flank itself as a net keeps the traced meeting (row PF11534).
    let Surface::Procedural(own) = &flank else {
        panic!("{flank:?}");
    };
    let net = Surface::Nurbs(own.shared_net().clone());
    let met = intersect(&net, &we, &c, &ce, [Accuracy::ZERO; 2], res());
    assert!(matches!(met, Closed::General), "{met:?}");
    let mut mark = None;
    let proved = screw_cylinder_under(Proofs::Prove, (wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert!(mark.is_none());
    let Some(Intersection::Pieces { curves, .. }) = proved else {
        panic!("{proved:?}");
    };
    assert_eq!(curves.len(), 1);
    let c = &curves[0];
    for i in 0..=64 {
        let p = c
            .curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0);
        let rho = scx_num::fmath::hypot(p.x, p.y);
        assert!((rho - RADIUS).abs() < 1e-6, "{rho}");
    }
}

/// The pin certifies its offset flank's rail against the exact offset section
/// (`cylinder_section::exact_section_rail_error`, and `wall_chart_error` for the trim, row
/// PF4459). scx takes the rail on the net, the face itself ([`super::screw::On::Net`]), and
/// keeps the net's distance from the exact offset as the face's fit: the rail stands from the
/// exact offset `S + d n` of the source at its own `uv` within the fit's bound and the net's,
/// which is what the pin's pair bounds, here over the whole flank and not at the rail alone.
#[test]
fn an_offset_flanks_rail_stands_within_the_fit_of_the_exact_offset() {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[5.0, 0.0, 0.0], [6.0, 0.0, 0.5]],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(line.into()), range, m).unwrap();
    let source = Procedural::new(sweep).unwrap();
    let d = 0.05;
    let offset = offset_screwed(
        &Surface::Procedural(std::sync::Arc::new(source.clone())),
        d,
        within().mm() * 0.5,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .expect("a screwed line offsets");
    let Surface::Procedural(wall) = &offset.surface else {
        panic!("{:?}", offset.surface);
    };
    let we = Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap();
    let (c, ce) = cylinder();
    let proved = screw_cylinder_under(Proofs::Prove, (wall, &we), (&c, &ce), within(), true)
        .settle_with(|_| ());
    let Some(Intersection::Pieces { curves, .. }) = proved else {
        panic!("{proved:?}");
    };
    let [rail] = curves.as_slice() else {
        panic!("one helix, got {}", curves.len());
    };
    let on_net = rail.pcurves[0].as_ref().expect("the net's row is given");
    let bound = offset.bound + wall.bound() + on_net.gap.mm();
    let mut worst: f64 = 0.0;
    for i in 0..=256 {
        let t = rail.span.min() + rail.span.length() * f64::from(i) / 256.0;
        let [u, v] = on_net.curve.point(t, Approach::Above).unwrap();
        let uv = Point2::new(u, v);
        let n = source.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
        let exact = source.point(uv) + n * d;
        worst = worst.max((rail.curve.point(t) - exact).length());
    }
    assert!(
        worst <= bound,
        "the rail stands {worst:e} from the exact offset, past {bound:e}"
    );
}

/// The profile through these `(x, z)` controls, Bezier spans of the given degree joined at evenly spaced knots.
fn profile(degree: usize, controls: &[[f64; 2]], weights: Option<Vec<f64>>) -> Curve {
    let spans = (controls.len() - 1) / degree;
    assert_eq!(controls.len(), spans * degree + 1);
    let mut knots = vec![0.0; degree + 1];
    for i in 1..spans {
        knots.extend(vec![share(i, spans); degree]);
    }
    knots.extend(vec![1.0; degree + 1]);
    let knots = KnotVector::new(degree, knots).unwrap();
    let points = controls.iter().map(|&[x, z]| [x, 0.0, z]).collect();
    Curve::Nurbs(NurbsCurve::new(knots, points, weights).unwrap().into())
}

fn share(i: usize, n: usize) -> f64 {
    f64::from(u32::try_from(i).unwrap()) / f64::from(u32::try_from(n).unwrap())
}

/// The controls at the given `x`, evenly spaced in height from 0 to 0.5.
fn evenly(x: &[f64]) -> Vec<[f64; 2]> {
    let last = x.len() - 1;
    let at = |(i, &x)| [x, 0.5 * share(i, last)];
    x.iter().enumerate().map(at).collect()
}

/// What the section of the wall swept by the profile between the parameters `window` answers: `None` for the
/// general way, else the height at which each helix starts, in order.
fn starts_of(proofs: Proofs, profile: &Curve, [lo, hi]: [f64; 2]) -> Option<Vec<f64>> {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let range = match profile {
        Curve::Circle(_) => Extent1d::new(0.0, TAU).unwrap(),
        _ => Extent1d::new(0.0, 1.0).unwrap(),
    };
    let wall = Procedural::new(Sweep::new(profile, range, m).unwrap()).unwrap();
    let we = Extent2d::from_bounds(0.0, lo, 2.0 * TAU, hi).unwrap();
    let (c, ce) = cylinder();
    match screw_cylinder_under(proofs, (&wall, &we), (&c, &ce), within(), true)
        .settle_with(|_| ())?
    {
        Intersection::Empty => Some(Vec::new()),
        Intersection::Pieces { curves, points } if points.is_empty() => {
            let mut from: Vec<f64> = Vec::new();
            for c in &curves {
                let [a, b] = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
                // two turns at pitch 2, on the cylinder to the tolerance
                assert!(((a.z - b.z).abs() - 4.0).abs() < 1e-9, "{a:?} {b:?}");
                assert!((scx_num::fmath::hypot(a.x, a.y) - RADIUS).abs() <= within().mm());
                from.push(a.z.min(b.z));
            }
            from.sort_by(f64::total_cmp);
            Some(from)
        }
        other => panic!("{other:?}"),
    }
}

/// [`starts_of`] for the whole of a profile that stands at these `x` at evenly spaced heights.
fn starts(proofs: Proofs, degree: usize, x: &[f64]) -> Option<Vec<f64>> {
    starts_of(proofs, &profile(degree, &evenly(x), None), [0.0, 1.0])
}

/// The height at which the profile crosses the radius between two parameters.
fn crossing(profile: &Curve, [mut a, mut b]: [f64; 2]) -> f64 {
    let past = |t: f64| profile.point(t).x > RADIUS;
    let from = past(a);
    assert_ne!(from, past(b));
    for _ in 0..60 {
        let mid = 0.5 * (a + b);
        if past(mid) == from {
            a = mid;
        } else {
            b = mid;
        }
    }
    profile.point(a).z
}

fn assert_starts(got: Option<Vec<f64>>, want: &[f64], what: &str) {
    let got = got.unwrap_or_else(|| panic!("{what}: the general way"));
    let same = got.len() == want.len() && got.iter().zip(want).all(|(a, b)| (a - b).abs() < 2e-5);
    assert!(same, "{what}: {got:?}, want {want:?}");
}

/// Each decision of the sampled arm on a cubic profile: every crossing is a helix, once, and a touch or
/// too many of them go the general way.
#[test]
fn a_cubic_profile_gives_a_helix_for_each_crossing() {
    let cubic = |x: &[f64]| starts(Proofs::Sample, 3, x);
    // 5 + 4.5 t (1 - t) = 5.5
    let off = 0.25 * (1.0f64 - 4.0 / 9.0).sqrt();
    assert_starts(
        cubic(&[5.0, 6.5, 6.5, 5.0]),
        &[0.25 - off, 0.25 + off],
        "over and back",
    );
    assert_starts(cubic(&[5.0, 5.2, 5.8, 6.0]), &[0.25], "on a sample");
    assert_starts(cubic(&[5.0, 5.1, 5.3, 5.5]), &[0.5], "at the end");
    assert_starts(cubic(&[5.5, 5.6, 5.8, 6.0]), &[0.0], "at the start");
    assert_starts(cubic(&[5.0, 5.2, 5.3, 5.1]), &[], "clear of it");
    let top = 5.0 + 2.0 / 3.0;
    assert_eq!(cubic(&[5.0, top, top, 5.0]), None, "a touch from inside");
    for (n, taken) in [(8_u32, true), (9, false)] {
        let mut x = vec![5.0];
        for i in 0..n {
            let (a, b) = if i % 2 == 0 { (5.0, 6.0) } else { (6.0, 5.0) };
            x.extend([a, b, b]);
        }
        // half way up each span
        let want: Vec<f64> = (0..n)
            .map(|i| 0.5 * (f64::from(i) + 0.5) / f64::from(n))
            .collect();
        let got = cubic(&x);
        if taken {
            assert_starts(got, &want, "eight");
        } else {
            assert_eq!(got, None);
        }
    }
}

/// A profile that ends just short of the radius reaches it there within the tolerance, whatever its kind and
/// whether it crosses elsewhere: the helix at that end belongs to the answer. Farther off than the tolerance it
/// does not, one that may be either goes the general way, and one just past the radius crosses once near the end.
#[test]
fn an_end_just_short_of_the_radius_is_a_helix_for_each_kind_of_profile() {
    let kinds: [(&str, usize, &[f64], f64); 3] = [
        // the profile but for its last control, and where it crosses first
        ("straight", 1, &[5.0, 6.5], 0.5 / 6.0),
        ("quadratic", 2, &[5.0, 7.5], 0.5 / 9.0),
        // r - 5.5 = (t - 1)(t^2 - 8 t + 1) / 2
        ("cubic", 3, &[5.0, 6.5, 6.5], 0.5 * (4.0 - 15.0f64.sqrt())),
    ];
    let mut told = 0;
    for (kind, degree, most, first) in kinds {
        for gap in [0.0, 1e-9, 1e-7, 1e-6, 4.9e-6, -1e-9, -1e-6, -4.9e-6] {
            let what = format!("{kind}, {gap:e} off");
            let mut x = most.to_vec();
            x.push(RADIUS + gap);
            assert_starts(starts(Proofs::Sample, degree, &x), &[first, 0.5], &what);
            x.reverse();
            assert_starts(
                starts(Proofs::Sample, degree, &x),
                &[0.0, 0.5 - first],
                &what,
            );
            // nothing but the end
            let alone: Vec<f64> = match degree {
                1 => vec![5.0, 5.5 - gap],
                // it turns back past its end, to the radius again
                2 => vec![5.0, 5.4, 5.5 - gap],
                _ => vec![5.0, 5.1, 5.3, 5.5 - gap],
            };
            assert_starts(starts(Proofs::Sample, degree, &alone), &[0.5], &what);
            told += 1;
        }
        let mut x = most.to_vec();
        x.push(RADIUS + 5.2e-6);
        assert_starts(starts(Proofs::Sample, degree, &x), &[first], kind);
        // nearer to the tolerance than the surfaces are known to, on either side of it: not told
        for by in [-5e-11, 5e-11] {
            *x.last_mut().unwrap() = RADIUS + within().mm() + by;
            // a straight profile has a rule of its own
            if degree > 1 {
                assert_eq!(starts(Proofs::Sample, degree, &x), None, "{kind}, {by:e}");
            }
        }
    }
    assert_eq!(told, 24);
    // the quadratic form is certified, and answers the same under proof, with weights too
    for gap in [1e-9, 4e-6] {
        let mut x = [5.0, 7.5, RADIUS + gap];
        assert_starts(starts(Proofs::Prove, 2, &x), &[0.5 / 9.0, 0.5], "proved");
        x.reverse();
        assert_starts(starts(Proofs::Prove, 2, &x), &[0.0, 4.0 / 9.0], "proved");
        let conic = profile(2, &evenly(&x), Some(vec![2.0, 0.5, 1.0]));
        let far = crossing(&conic, [0.5, 1.0]);
        let got = starts_of(Proofs::Prove, &conic, [0.0, 1.0]);
        assert_starts(got, &[0.0, far], "weighted");
    }
}

/// Past the distance to which the profile is told, an end is no helix, also where the wall's net may stand farther
/// off than that and come nearer; short of it, the end is one. Alone near the radius such an end isn't told.
/// A crease between two spans touches the radius by the same measure.
#[test]
fn an_end_past_the_tolerance_is_no_helix_however_far_the_net_stands_off() {
    let (told, net) = (5e-6, 4e-7);
    let crossings = |x: &[f64]| {
        let Curve::Nurbs(n) = profile(2, &evenly(x), None) else {
            panic!("a spline");
        };
        let at = Asked {
            o: Point3::ORIGIN,
            k: Vec3::Z,
            radius: RADIUS,
            range: Extent1d::new(0.0, 1.0).unwrap(),
            window: [0.0, 1.0],
            clear: told + net,
            surfaces: net,
            told,
            quadratic: Some(NurbsCurve::clone(&n)),
        };
        quadratic_crossings(&at).map(|roots| roots.len())
    };
    for off in [1e-9, 2e-7, 3.99e-7] {
        assert_eq!(
            crossings(&[5.0, 7.5, RADIUS + told + off]),
            Some(1),
            "{off:e}"
        );
        assert_eq!(
            crossings(&[RADIUS + told + off, 7.5, 5.0]),
            Some(1),
            "{off:e}"
        );
        assert_eq!(crossings(&[5.0, 5.2, RADIUS - told - off]), None, "{off:e}");
        assert_eq!(
            crossings(&[5.0, 7.5, RADIUS + told - off]),
            Some(2),
            "{off:e}"
        );
        assert_eq!(
            crossings(&[RADIUS + told - off, 7.5, 5.0]),
            Some(2),
            "{off:e}"
        );
        // a crease between two spans that cross elsewhere: a touch short of it only
        let crease = |at: f64| crossings(&[5.0, 7.0, RADIUS + at, 7.0, 5.0]);
        assert_eq!(crease(told + off), Some(2), "{off:e}");
        assert_eq!(crease(told - off), None, "{off:e}");
    }
}

/// A closed profile runs on through its seam: it crosses the radius as often wherever that lies, also just
/// beside a crossing.
#[test]
fn a_closed_profile_crosses_as_often_wherever_its_seam_is() {
    let high = 0.75f64.sqrt();
    let mut told = 0;
    for normal in [Vec3::Y, -Vec3::Y] {
        let mut seams: Vec<f64> = [0.0, 37.0, 100.0, 180.0, 300.0]
            .map(f64::to_radians)
            .to_vec();
        for gap in [0.0, 1e-12, 1e-9, 1e-7, 2e-6, 4e-6, 1e-4] {
            for gap in [gap, -gap] {
                // so far past the radius, at one crossing and at the other
                seams.extend([1.0, -1.0].map(|side| side * (TAU / 6.0 - gap / high)));
            }
        }
        for seam in seams {
            let (s, c) = scx_num::fmath::sin_cos(seam);
            let frame = Frame::new(Point3::new(5.0, 0.0, 1.0), normal, Vec3::new(c, 0.0, s));
            let circle = Circle::new(frame.unwrap(), Length::from_mm(1.0), Sense::Forward);
            let circle = Curve::Circle(circle.unwrap());
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = starts_of(proofs, &circle, [0.0, TAU]);
                assert_starts(got, &[1.0 - high, 1.0 + high], &format!("seam at {seam}"));
                told += 1;
            }
        }
    }
    assert_eq!(told, 2 * 2 * 33);
    for gap in [0.0, 1e-12, 1e-9, 1e-6, 4e-6, 1e-4] {
        for x in [RADIUS + gap, RADIUS - gap] {
            // smooth at the seam, and with a corner there that the profile passes the radius at
            let smooth = [
                [x, 0.0],
                [6.5, 0.0],
                [6.5, 0.5],
                [5.2, 0.5],
                [4.5, 0.5],
                [4.5, 0.0],
                [x, 0.0],
            ];
            let corner = [
                [x, 0.0],
                [6.5, 0.2],
                [6.0, 0.5],
                [4.0, 0.6],
                [4.8, 0.2],
                [5.2, 0.1],
                [x, 0.0],
            ];
            for (degree, controls, over) in [(3, smooth, [0.2, 0.5]), (2, corner, [0.35, 0.65])] {
                let closed = profile(degree, &controls, None);
                let far = crossing(&closed, over);
                let got = starts_of(Proofs::Sample, &closed, [0.0, 1.0]);
                let got = got.unwrap_or_else(|| panic!("degree {degree}, seam at {x}"));
                assert_eq!(got.len(), 2, "degree {degree}, seam at {x}: {got:?}");
                assert!(
                    got[0].abs() < 2e-4 && (got[1] - far).abs() < 1e-5,
                    "{got:?}"
                );
            }
        }
    }
    // a corner at the seam that comes to the radius and turns back touches it
    for gap in [0.0, 1e-6, -1e-6] {
        let x = RADIUS + gap;
        let quadratic = [[x, 0.0], [6.0, 0.0], [6.5, 0.3], [6.0, 0.5], [x, 0.0]];
        let cubic = [
            [x, 0.0],
            [6.0, 0.0],
            [6.5, 0.0],
            [6.5, 0.3],
            [6.5, 0.5],
            [6.0, 0.5],
            [x, 0.0],
        ];
        for (degree, controls) in [(2, &quadratic[..]), (3, &cubic[..])] {
            let got = starts_of(Proofs::Sample, &profile(degree, controls, None), [0.0, 1.0]);
            assert_eq!(got, None, "degree {degree}, {gap:e} off");
        }
    }
}

/// The wall may take a part of its profile: what counts is where that part ends, at a break of the profile or
/// inside a span, and not where the profile goes on to.
#[test]
fn a_wall_that_ends_inside_its_profile_is_read_at_its_own_end() {
    for degree in [2, 3] {
        for gap in [0.0, 1e-9, 1e-6, 4e-6, -1e-6] {
            // up over the radius, back to it at the break, and on past it
            let mut x = match degree {
                2 => vec![5.0, 7.5],
                _ => vec![5.0, 6.5, 6.5],
            };
            x.extend([RADIUS + gap, 4.5, 4.4]);
            x.extend((degree == 3).then_some(4.3));
            let whole = profile(degree, &evenly(&x), None);
            let first = crossing(&whole, [0.0, 0.25]);
            let what = format!("degree {degree}, {gap:e} off at the break");
            let end = whole.point(0.5).z;
            let got = starts_of(Proofs::Sample, &whole, [0.0, 0.5]);
            assert_starts(got, &[first, end], &what);
            let got = starts_of(Proofs::Sample, &whole, [0.0, 1.0]);
            assert_starts(got, &[first, end], &what);
            // from the break on, where the profile has just crossed or is about to
            let got = starts_of(Proofs::Sample, &whole, [0.5, 1.0]);
            assert_starts(got, &[end], &what);
        }
        // the end 4e-6 off the radius, and farther than that along the profile
        let steep = match degree {
            2 => profile(2, &[[5.0, 0.0], [7.5, 0.0], [RADIUS, 2.0]], None),
            _ => profile(
                3,
                &[[5.0, 0.0], [6.5, 0.0], [6.8, 0.0], [RADIUS, 2.0]],
                None,
            ),
        };
        let first = crossing(&steep, [0.0, 0.5]);
        let got = starts_of(Proofs::Sample, &steep, [0.0, 1.0 - 1e-6]);
        assert_starts(
            got,
            &[first, 2.0],
            &format!("degree {degree}, inside a span"),
        );
        // the profile's own end is within the tolerance, the wall's is not
        let x: &[f64] = match degree {
            2 => &[RADIUS + 4e-6, 7.5, 5.0],
            _ => &[RADIUS + 4e-6, 6.9, 6.9, 5.0],
        };
        let off = profile(degree, &evenly(x), None);
        let got = starts_of(Proofs::Sample, &off, [1e-6, 1.0]);
        let last = crossing(&off, [0.5, 1.0]);
        assert_starts(
            got,
            &[last],
            &format!("degree {degree}, the wall starts later"),
        );
        // and an end that comes no nearer than that crosses where it does
        assert_starts(
            starts_of(Proofs::Sample, &off, [0.25, 1.0]),
            &[last],
            "from inside",
        );
    }
    // a part of one span: a crossing beside it is not its own, and one just beside it is at its end
    let whole = profile(2, &evenly(&[5.0, 7.5, RADIUS]), None);
    let got = starts_of(Proofs::Prove, &whole, [0.3, 1.0]);
    assert_starts(got, &[0.5], "past the first crossing");
    let got = starts_of(Proofs::Prove, &whole, [0.3, 0.7]);
    assert_starts(got, &[], "between the two");
    // it crosses at 0.6, more than half way along
    let mut x = [RADIUS - 0.5, RADIUS, RADIUS + 2.0 / 9.0];
    for window in [[0.6 + 2e-6, 1.0], [0.0, 0.4 - 2e-6]] {
        let got = starts_of(Proofs::Prove, &profile(2, &evenly(&x), None), window);
        let end = if window[0] > 0.0 { 0.3 } else { 0.2 };
        assert_starts(got, &[end], "one end of a part");
        x.reverse();
    }
}

/// An end within the tolerance from which the profile dips toward the radius and turns back before it touches it,
/// whatever it crosses farther on, or runs along it.
#[test]
fn an_end_that_turns_back_before_the_radius_goes_the_general_way() {
    let at = |off: f64| RADIUS + off;
    // 4e-6 - 0.006 t + 3 t^2, least at t = 0.001
    let quadratic = [at(4e-6), at(4e-6 - 0.003), at(4e-6 + 2.994), 9.0, 5.0];
    let cubic = [
        at(4e-6),
        at(4e-6 - 0.002),
        at(4e-6 + 0.996),
        at(4e-6 + 2.994),
        9.0,
        6.0,
        5.0,
    ];
    for (degree, x) in [(2, &quadratic[..]), (3, &cubic[..])] {
        let mut x = x.to_vec();
        for from in ["start", "end"] {
            assert_eq!(
                starts(Proofs::Sample, degree, &x),
                None,
                "{degree} at its {from}"
            );
            x.reverse();
        }
    }
    // one that comes to it as good as level
    for (degree, x) in [
        (2, &[5.0, at(-2e-6), at(-1e-6)][..]),
        (3, &[5.0, 5.2, at(-2e-6), at(-1e-6)][..]),
    ] {
        assert_eq!(starts(Proofs::Sample, degree, x), None, "{degree}, level");
    }
}

/// An end that comes to the radius level and stops there only touches it, as a fillet's does that ends tangent to
/// the cylinder. A crossing far from a level end does not speak for it, however flat it is itself.
#[test]
fn an_end_that_comes_level_to_the_radius_goes_the_general_way() {
    let flat = [
        5.500_004,
        5.500_004,
        6.0,
        6.500_001,
        4.500_000_3,
        6.499_999_7,
        4.499_999,
    ];
    for (degree, x) in [
        (2, &[5.0, RADIUS, RADIUS][..]),
        (3, &[5.0, 5.2, RADIUS, RADIUS][..]),
        (3, &flat[..]),
    ] {
        let mut x = x.to_vec();
        for from in ["as given", "reversed"] {
            let got = starts(Proofs::Sample, degree, &x);
            assert_eq!(got, None, "{degree}, {from}");
            x.reverse();
        }
    }
    // the wall ends level at a break, behind which the profile goes on steeply
    let mut x = [5.0, 5.2, RADIUS, RADIUS, 5.0, 4.5, 4.0];
    for window in [[0.0, 0.5], [0.5, 1.0]] {
        let got = starts_of(Proofs::Sample, &profile(3, &evenly(&x), None), window);
        assert_eq!(got, None, "{window:?}");
        x.reverse();
    }
}

/// The wall's end near the radius does not hide a crease that touches it.
#[test]
fn a_crease_that_touches_the_radius_beside_a_near_end_goes_the_general_way() {
    let at = |off: f64| RADIUS + off;
    let creased = |degree: usize, crease: f64, end: f64| {
        let mut x = match degree {
            2 => vec![5.0, 7.5, at(crease), 7.5, at(end)],
            _ => vec![5.0, 7.0, 7.0, at(crease), 7.0, 7.0, at(end)],
        };
        for _ in 0..2 {
            let got = starts(Proofs::Sample, degree, &x);
            assert_eq!(got, None, "{degree}, crease {crease:e} off, end {end:e}");
            x.reverse();
        }
    };
    for crease in [0.0, 1e-6] {
        creased(2, crease, 4e-6);
        for end in [0.0, 4e-6, -4e-6, -0.5] {
            creased(3, crease, end);
        }
    }
}

/// An end that runs level within the tolerance of the radius and bends away through it, as a fillet's does,
/// crosses it close by.
#[test]
fn a_level_end_that_bends_through_the_radius_crosses_it() {
    let off = RADIUS + 4e-6;
    for (degree, x) in [(2, &[off, off, 4.0][..]), (3, &[off, off, 5.0, 4.5][..])] {
        let level = profile(degree, &evenly(x), None);
        let near = crossing(&level, [0.0, 0.5]);
        let got = starts_of(Proofs::Sample, &level, [0.0, 1.0]);
        assert_starts(got, &[near], &format!("degree {degree}"));
        let mut x = x.to_vec();
        x.reverse();
        let got = starts(Proofs::Sample, degree, &x);
        assert_starts(got, &[0.5 - near], &format!("degree {degree} at its end"));
    }
}

/// A quadratic profile that ends on the radius meets it there once, also far from the origin, where the
/// roundings can put the crossing short of the end and the end short of the radius. Where they leave it open
/// the pair goes the general way, which few do.
#[test]
fn an_end_on_the_radius_is_one_helix_far_from_the_origin() {
    // places spread evenly, the same at every run
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut any = |from: f64, to: f64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        from + (to - from) * f64::from(u32::try_from(seed >> 32).unwrap()) / f64::from(u32::MAX)
    };
    let mut open = 0;
    let mut told = 0;
    for i in 0..1500 {
        let [x, y, z] = [(); 3].map(|()| any(-1e3, 1e3));
        let o = Point3::new(x, y, z);
        let [x, y, z] = [(); 3].map(|()| any(-0.5, 0.5));
        let axis = Vec3::new(x, y, z);
        let f = Frame::new(o, axis, Vec3::new(y, z, -x)).unwrap();
        let radius = any(0.5, 20.0);
        let on = |[out, up]: [f64; 2]| {
            (o + f.x().as_vec() * (radius + out) + f.z().as_vec() * up).to_array()
        };
        // from inside up to the radius, and over it and back
        for (points, times) in [
            ([[-0.4, 0.0], [any(-0.15, 0.0), 0.2], [0.0, 0.4]], 1),
            ([[-0.4, 0.0], [0.6, 0.3], [0.0, 0.5]], 2),
        ] {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let profile = NurbsCurve::new(knots, points.map(on).to_vec(), None).unwrap();
            let turn = Extent1d::new(0.0, 1.0).unwrap();
            let m = Screw::new(o, axis, 2.0, turn, None, res()).unwrap();
            let range = Extent1d::new(0.0, 1.0).unwrap();
            let sweep = Sweep::new(&Curve::Nurbs(profile.into()), range, m).unwrap();
            let wall = Procedural::new(sweep).unwrap();
            let we = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let foot = Frame::new(o - f.z().as_vec() * 5.0, axis, f.x().as_vec()).unwrap();
            let c = Cylinder::new(foot, Length::from_mm(radius), Sense::Forward).unwrap();
            let ce = Extent2d::from_bounds(0.0, 0.0, TAU * radius, 10.0).unwrap();
            let c = Surface::Cylinder(c);
            let met = screw_cylinder_under(Proofs::Prove, (&wall, &we), (&c, &ce), within(), true)
                .settle_with(|_| ());
            match met {
                None => open += 1,
                Some(Intersection::Pieces { curves, .. }) => {
                    assert_eq!(curves.len(), times, "place {i}");
                    told += 1;
                }
                other => panic!("place {i}: {other:?}"),
            }
        }
    }
    assert!(open < 150, "{open} of {}", open + told);
}

/// A crease that comes within the tolerance of the radius touches it, also where the spans on both its sides cross
/// the radius elsewhere or the wall ends on it. One that passes the radius crosses it on both its sides.
#[test]
fn a_crease_near_the_radius_is_not_passed_over_between_crossings() {
    let at = |off: f64| RADIUS + off;
    for from in ["as given", "reversed"] {
        for (ends, crossings) in [([5.0, 5.0], 2), ([at(0.0), 5.0], 2), ([at(4e-6); 2], 2)] {
            // over the radius on both sides of the crease
            let profile = |crease: f64| {
                let mut x = vec![ends[0], 7.5, at(crease), 7.5, ends[1]];
                if from == "reversed" {
                    x.reverse();
                }
                starts(Proofs::Prove, 2, &x)
            };
            for crease in [0.0, 1e-9, 1e-7, 4e-6] {
                assert_eq!(profile(crease), None, "{from}, {ends:?}, {crease:e} off");
            }
            for (crease, more) in [(-1e-3, 2), (1e-3, 0)] {
                let got = profile(crease).unwrap_or_else(|| panic!("{from}, {ends:?}, {crease:e}"));
                assert_eq!(
                    got.len(),
                    crossings + more,
                    "{from}, {ends:?}, {crease:e} off"
                );
            }
        }
    }
}

/// A cubic profile that starts just past the tolerance, dips through the radius and comes back crosses it twice,
/// also where the dip is much shorter than the way between two samples.
#[test]
fn a_dip_beside_an_end_is_two_crossings() {
    for depth in [2e-2, 8e-3, 5e-3] {
        let mut x = [RADIUS + 1.2e-5, RADIUS + 1.2e-5 - depth, 6.0, 6.2];
        for from in ["start", "end"] {
            let got = starts(Proofs::Sample, 3, &x);
            let got = got.unwrap_or_else(|| panic!("{depth}, at its {from}"));
            assert_eq!(got.len(), 2, "{depth}, at its {from}: {got:?}");
            x.reverse();
        }
    }
}

/// The heights and distances past the radius of a profile's controls in millionths of a millimetre.
fn millionths(x: &[f64], z: &[f64]) -> Vec<[f64; 2]> {
    assert_eq!(x.len(), z.len());
    x.iter()
        .zip(z)
        .map(|(x, z)| [RADIUS + x * 1e-6, z * 1e-6])
        .collect()
}

/// The same quadratic spans as cubic ones.
fn as_cubic(controls: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out = vec![controls[0]];
    for span in controls.windows(3).step_by(2) {
        let to = |a: [f64; 2], b: [f64; 2]| [0, 1].map(|i: usize| a[i] + (b[i] - a[i]) * 2.0 / 3.0);
        out.extend([to(span[0], span[1]), to(span[2], span[1]), span[2]]);
    }
    out
}

/// A crease within the tolerance of the radius isn't answered by a crossing farther along, where the profile
/// goes out past the tolerance in between: not by its small slope, nor by its nearness.
#[test]
fn a_later_crossing_is_not_a_creases_own() {
    let x = |crease: [f64; 2]| {
        [
            -200.0, 200.0, crease[0], crease[1], 200.0, -200.0, -6.0, 0.0, 6.0,
        ]
    };
    let z = |last: [f64; 2]| {
        [
            -3000.0, -1000.0, 0.0, 200.0, 400.0, 600.0, 800.0, last[0], last[1],
        ]
    };
    let (near, far) = ([3300.0, 5800.0], [6800.0, 12800.0]);
    for (crease, last, want) in [
        // back 1e-6 outside the radius and out again
        ([1.0, 1.3], near, None),
        ([1.0, 1.3], far, None),
        // on the radius
        ([0.0, 0.3], near, None),
        // through it: two crossings by the crease
        ([-1.0, -0.7], near, Some(5)),
    ] {
        let mut controls = millionths(&x(crease), &z(last));
        for from in ["as given", "reversed"] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = starts_of(proofs, &profile(2, &controls, None), [0.0, 1.0]);
                let got = got.map(|g| g.len());
                assert_eq!(got, want, "{crease:?}, {last:?}, {from}, {proofs:?}");
            }
            controls.reverse();
        }
    }
}

/// The same for an end from which the profile first nears the radius, then goes out past the tolerance before it
/// crosses.
#[test]
fn a_later_crossing_is_not_an_ends_own() {
    let z = [0.0, 200.0, 400.0, 600.0, 800.0, 3300.0, 5800.0];
    for (start, want) in [([1.0, 0.7], None), ([20.0, 19.7], Some(1))] {
        let x = [start[0], start[1], 200.0, 8.0, 6.0, 0.0, -6.0];
        let mut controls = millionths(&x, &z);
        for from in ["start", "end"] {
            for (degree, proofs) in [(2, Proofs::Prove), (2, Proofs::Sample), (3, Proofs::Sample)] {
                let controls = if degree == 2 {
                    controls.clone()
                } else {
                    as_cubic(&controls)
                };
                let got = starts_of(proofs, &profile(degree, &controls, None), [0.0, 1.0]);
                let got = got.map(|g| g.len());
                assert_eq!(got, want, "{start:?} at its {from}, {degree}, {proofs:?}");
            }
            controls.reverse();
        }
    }
}

/// A closed profile with its seam on the radius may have the most crossings there are, though the seam's is met at
/// both its ends; with two more it goes the general way.
#[test]
fn a_closed_profile_takes_as_many_crossings_as_an_open_one() {
    for (teeth, want) in [(3, Some(8)), (4, None)] {
        let mut corners = vec![[RADIUS, 0.0], [6.0, 0.05]];
        for i in 0..teeth {
            let z = 0.1 + 0.1 * f64::from(i);
            corners.extend([[5.0, z], [6.0, z + 0.05]]);
        }
        let top = 0.1 + 0.1 * f64::from(teeth);
        corners.extend([[4.0, top], [4.0, -0.1], [RADIUS, 0.0]]);
        // each straight side a span of its own
        let mut controls = vec![corners[0]];
        for side in corners.windows(2) {
            let half = [0, 1].map(|i: usize| 0.5 * (side[0][i] + side[1][i]));
            controls.extend([half, side[1]]);
        }
        for from in ["as given", "reversed"] {
            for (degree, proofs) in [(2, Proofs::Prove), (3, Proofs::Sample)] {
                let controls = if degree == 2 {
                    controls.clone()
                } else {
                    as_cubic(&controls)
                };
                let got = starts_of(proofs, &profile(degree, &controls, None), [0.0, 1.0]);
                let got = got.map(|g| g.len());
                assert_eq!(got, want, "{teeth} teeth, {from}, {degree}, {proofs:?}");
            }
            controls.reverse();
        }
    }
}

/// A crossing the samples pass over leaves two in a row that run the same way: a closed profile whose seam on the
/// radius has another crossing right beside it isn't given an odd number of helices.
#[test]
fn a_crossing_passed_over_beside_the_seam_is_no_answer() {
    // From its seam on the radius it goes in by 9e-10 and is back within a four hundredth of the first span; three
    // more crossings follow.
    let x = [0.0, -0.505, 215.7, -21.85, -227.1, 201.7, 0.0];
    let z = [0.0, 37.8, 42.3, 357.0, 74.2, 69.8, 0.0];
    let mut controls = millionths(&x, &z);
    for from in ["as given", "reversed"] {
        let got = starts_of(Proofs::Sample, &profile(3, &controls, None), [0.0, 1.0]);
        assert_eq!(got, None, "{from}");
        controls.reverse();
    }
}

/// A profile within the tolerance of the radius all along shares a strip with the cylinder, though it crosses the
/// radius and its controls stand farther off.
#[test]
fn a_profile_within_the_tolerance_all_along_is_no_helix() {
    for (top, strip) in [(8e-6, true), (4e-5, false)] {
        // from 1e-6 inside over the radius, half the middle control's way, and back
        let controls: Vec<[f64; 2]> = [-1e-6, top, -1e-6]
            .iter()
            .zip([0.0, 2e-5, 4e-5])
            .map(|(x, z)| [RADIUS + x, z])
            .collect();
        for (degree, proofs) in [(2, Proofs::Prove), (2, Proofs::Sample), (3, Proofs::Sample)] {
            let controls = if degree == 2 {
                controls.clone()
            } else {
                as_cubic(&controls)
            };
            let got = starts_of(proofs, &profile(degree, &controls, None), [0.0, 1.0]);
            assert_eq!(
                got.is_none(),
                strip,
                "{top:e}, {degree}, {proofs:?}: {got:?}"
            );
        }
    }
}

/// Spans of these controls with their breaks at the parameters `breaks`.
fn paced(degree: usize, controls: &[[f64; 2]], breaks: &[f64]) -> Curve {
    let controls = if degree == 2 {
        controls.to_vec()
    } else {
        as_cubic(controls)
    };
    let mut knots = vec![0.0; degree + 1];
    for &k in breaks {
        knots.extend(vec![k; degree]);
    }
    knots.extend(vec![1.0; degree + 1]);
    let knots = KnotVector::new(degree, knots).unwrap();
    let points = controls.iter().map(|&[x, z]| [x, 0.0, z]).collect();
    Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
}

const KINDS: [(usize, Proofs); 3] = [(2, Proofs::Prove), (2, Proofs::Sample), (3, Proofs::Sample)];

/// Where the helices start of two quadratic spans that cross the radius once, in the second half of the first: at
/// the start too, where that is within the tolerance of the radius.
fn first_span_starts(controls: &[[f64; 2]]) -> Vec<f64> {
    let even = paced(2, controls, &[0.5]);
    let past = |t: f64| even.point(t).x > RADIUS;
    let outside = (1..512).rev().map(|i| share(i, 1024)).find(|&t| past(t));
    let mut want = vec![crossing(&even, [outside.unwrap(), 0.5])];
    if controls[0][0] - RADIUS < within().mm() {
        want.push(controls[0][1]);
    }
    want.sort_by(f64::total_cmp);
    want
}

/// Each helix starts where it should, to the tolerance.
fn assert_told(got: Option<Vec<f64>>, want: &[f64], what: &str) {
    let got = got.unwrap_or_else(|| panic!("{what}: the general way"));
    let near = |(a, b): (&f64, &f64)| (a - b).abs() <= within().mm();
    let same = got.len() == want.len() && got.iter().zip(want).all(near);
    assert!(same, "{what}: {got:?}, want {want:?}");
}

/// How fast a profile runs through its first span changes only the pace: a crossing next to an end in the
/// parameter alone is not that end's own, where the profile goes out past the tolerance between them.
#[test]
fn a_crossing_near_an_end_in_the_parameter_alone_is_not_the_ends_own() {
    let heights = [0.0, 1000.0, 2000.0, 3000.0, 4000.0];
    // back at the end's own height where it crosses
    let looped = [0.0, 1000.0, -1000.0, -2000.0, -3000.0];
    for (start, z) in [
        (1.0, heights),
        (20.0, heights),
        (1.0, looped),
        (20.0, looped),
    ] {
        let mut controls = millionths(&[start, 200.0, -200.0, -300.0, -400.0], &z);
        let want = first_span_starts(&controls);
        assert_eq!(want.len(), if start < 5.0 { 2 } else { 1 });
        for reversed in [false, true] {
            for k in [0.5, 1e-6, 1e-10, 2e-12, 1.3e-12, 1e-12, 5e-13, 1e-13] {
                let at = if reversed { 1.0 - k } else { k };
                for (degree, proofs) in KINDS {
                    let profile = paced(degree, &controls, &[at]);
                    let got = starts_of(proofs, &profile, [0.0, 1.0]);
                    let what = format!(
                        "from {start}, {z:?}, {k:e}, reversed {reversed}, {degree}, {proofs:?}"
                    );
                    assert_told(got, &want, &what);
                }
            }
            controls.reverse();
        }
    }
}

/// The same for two crossings inside a short span, and for one just outside the wall's own part of the profile.
#[test]
fn crossings_near_a_break_in_the_parameter_alone_are_not_one() {
    let x = [-500.0, -400.0, -300.0, 900.0, -300.0, -400.0, -500.0];
    let up = [-500.0, -400.0, -300.0, 0.0, 300.0, 400.0, 500.0];
    let z = [0.0, 1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0];
    for short in [0.25, 1e-6, 1e-11, 2e-12, 1e-12, 5e-13] {
        for (degree, proofs) in KINDS {
            let what = format!("{short:e}, {degree}, {proofs:?}");
            let breaks = [0.5, 0.5 + short];
            let both = paced(degree, &millionths(&x, &z), &breaks);
            let got = starts_of(proofs, &both, [0.0, 1.0]).map(|g| g.len());
            assert_eq!(got, Some(2), "{what}");
            let one = paced(degree, &millionths(&up, &z), &breaks);
            for (share, below, above) in [(0.25, 0, 1), (0.75, 1, 0)] {
                let part = 0.5 + share * short;
                let got = |w: [f64; 2]| starts_of(proofs, &one, w).map(|g| g.len());
                assert_eq!(got([0.0, part]), Some(below), "{what}, below {share}");
                assert_eq!(got([part, 1.0]), Some(above), "{what}, above {share}");
            }
        }
    }
}

/// A profile that crosses itself on the radius is through one point of it twice; the second crossing isn't left out.
#[test]
fn a_profile_that_crosses_itself_on_the_radius_goes_the_general_way() {
    let mut controls = vec![
        [5.0, -0.5],
        [5.25, -0.25],
        [RADIUS, 0.0],
        [6.0, 0.5],
        [5.5, 1.0],
        [4.5, 1.0],
        [4.5, 0.2],
        [5.0, 0.1],
        [RADIUS, 0.0],
        [5.75, -0.1],
        [6.0, -0.2],
    ];
    for from in ["as given", "reversed"] {
        for (degree, proofs) in KINDS {
            let profile = paced(degree, &controls, &[0.2, 0.4, 0.6, 0.8]);
            let got = starts_of(proofs, &profile, [0.0, 1.0]);
            assert_eq!(got, None, "{from}, {degree}, {proofs:?}");
        }
        controls.reverse();
    }
}

/// A crossing inside a span only a few roundings of the parameter long is between two neighbouring numbers that are
/// far apart on the profile. It isn't at the end one of them may be, nor at either: the general way, not a helix less
/// or one elsewhere.
#[test]
fn a_crossing_between_two_neighbouring_parameters_is_at_neither() {
    let unit = 0.5 * f64::EPSILON;
    let heights = [0.0, 1000.0, 2000.0, 3000.0, 4000.0];
    // out past the tolerance and back within a 25th of the first span; and at two thirds of it
    let early = [1.0, 800.0, -40_000.0, -40_100.0, -40_200.0];
    let late = [1.0, 200.0, -200.0, -300.0, -400.0];
    for (x, widths) in [(early, [16.0, 10.0]), (late, [32.0, 10.0])] {
        let mut controls = millionths(&x, &heights);
        let want = first_span_starts(&controls);
        assert_eq!(want.len(), 2);
        for reversed in [false, true] {
            for (degree, proofs) in KINDS {
                let starts = |k: f64| {
                    let at = if reversed { 1.0 - k } else { k };
                    starts_of(proofs, &paced(degree, &controls, &[at]), [0.0, 1.0])
                };
                let what = format!("{x:?}, reversed {reversed}, {degree}, {proofs:?}");
                assert_told(starts(0.5), &want, &what);
                for k in widths {
                    // by zero the numbers are as close as anywhere in a longer span
                    if reversed {
                        assert_eq!(starts(k * unit), None, "{what}, {k}");
                    } else {
                        assert_told(starts(k * unit), &want, &format!("{what}, {k}"));
                    }
                }
                for k in 1..400 {
                    let got = starts(f64::from(k) * unit);
                    if got.is_some() {
                        assert_told(got, &want, &format!("{what}, {k}"));
                    }
                }
            }
            controls.reverse();
        }
    }
}

/// The same at the end of the wall's own part of the profile, and for two crossings that round to one number.
#[test]
fn a_crossing_a_rounding_from_a_limit_is_on_its_own_side_or_not_told() {
    let unit = f64::EPSILON;
    let z = [0.0, 1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0];
    let up = [-500.0, -400.0, -300.0, 0.0, 300.0, 400.0, 500.0];
    let both = [-500.0, -400.0, -300.0, 900.0, -300.0, -400.0, -500.0];
    for width in 2..40 {
        let breaks = [0.5, 0.5 + f64::from(width) * unit];
        for (degree, proofs) in KINDS {
            let one = paced(degree, &millionths(&up, &z), &breaks);
            for i in 0..=width {
                let part = 0.5 + f64::from(i) * unit;
                for (window, inside) in [([0.0, part], 2 * i > width), ([part, 1.0], 2 * i < width)]
                {
                    let got = starts_of(proofs, &one, window);
                    let what = format!("{i} of {width}, {window:?}, {degree}, {proofs:?}");
                    if got.is_some() && 2 * i != width {
                        let want = if inside { &[3000e-6][..] } else { &[] };
                        assert_told(got, want, &what);
                    }
                }
            }
            let two = paced(degree, &millionths(&both, &z), &breaks);
            let got = starts_of(proofs, &two, [0.0, 1.0]);
            if let Some(got) = got {
                assert_eq!(got.len(), 2, "{width}, {degree}, {proofs:?}: {got:?}");
            }
        }
    }
}
