// Written for solidcorex. Apache-2.0.
//! Row SM5 against the SM0 truths: loop-free proofs, critical points and seeds
//! ([`Survey`]). A closed loop is never in a pair proved loop-free without a seed on it,
//! every seed lies on the truth curve, and every truth curve has a seed; the plans are the
//! same bits every run, the same seeds with the operands swapped, and bounded by the budget
//! and the stop.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_ssi::general::{
    CriticalKind, Loops, Plan, Seed, Site, Survey, intersect, intersect_sampled,
};
use scx_surface::{Cylinder, Plane, Sphere, Surface};
use scx_testkit::ssi_truth::{self as truth, Truth};

/// How far a seed may lie from the truth: well inside the coincidence of 1e-9 mm (the
/// root's enclosure and the point's rounding).
const ON: f64 = 1e-9;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(1e-9)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

fn ex(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// A tilted frame axis, so no pole or seam of a sphere's uv lies on a symmetry of the case.
const TILT: [f64; 3] = [0.3, -0.4, 0.866_025_403_784_438_6];

fn sphere(c: [f64; 3], r: f64) -> (Surface, Extent2d) {
    let s = Sphere::new(frame(c, TILT, [0.0, 0.908, 0.419]), mm(r), Sense::Forward).unwrap();
    (Surface::Sphere(s), ex(0.0, 0.0, 1.0, 1.0))
}

struct Case {
    name: &'static str,
    a: (Surface, Extent2d),
    b: (Surface, Extent2d),
    truth: Truth,
}

/// A plane at height `3 - delta` through a sphere of radius 3: a loop of radius
/// `sqrt(delta (6 - delta))`. The plane's origin puts the loop's centre a third of the way
/// across its square in both directions, away from every halving of the square, so a small
/// loop lies inside one plane piece however far the survey evens the plane (row PF1546).
fn tiny_loop(delta: f64) -> Case {
    let h = 3.0 - delta;
    let o = 5.0 / 3.0;
    let p = Plane::new(frame([o, o, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    Case {
        name: "tiny_loop",
        a: sphere([0.0; 3], 3.0),
        b: (Surface::Plane(p), ex(-5.0, -5.0, 5.0, 5.0)),
        truth: truth::tiny_loop(3.0, delta).unwrap(),
    }
}

/// Two spheres crossing in a circle.
fn spheres() -> Case {
    let (c1, c2) = ([0.0; 3], [1.2, 0.7, -0.5]);
    Case {
        name: "sphere_sphere",
        a: sphere(c1, 2.0),
        b: sphere(c2, 1.5),
        truth: truth::sphere_sphere(c1, 2.0, c2, 1.5).unwrap(),
    }
}

/// Two perpendicular cylinders, radii `r` (axis z) and `big` (axis x, offset `e` in y):
/// two loops, a figure eight, one loop or the Steinmetz pair (`truth::cylinders_perpendicular`).
fn cylinders(r: f64, big: f64, e: f64) -> Case {
    let a = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [0.955, 0.296, 0.0]),
        mm(r),
        Sense::Forward,
    )
    .unwrap();
    let b = Cylinder::new(
        frame([0.0, e, 0.0], [1.0, 0.0, 0.0], [0.0, 0.389, 0.921]),
        mm(big),
        Sense::Forward,
    )
    .unwrap();
    Case {
        name: "cylinders_perpendicular",
        // Extents off the symmetric heights: an edge of a piece tangent to the other surface
        // (the Steinmetz case's z = r circle) is a double root its seed solve refuses.
        a: (Surface::Cylinder(a), ex(0.0, -2.9, TAU * r, 3.3)),
        b: (Surface::Cylinder(b), ex(0.0, -3.1, TAU * big, 2.7)),
        truth: truth::cylinders_perpendicular(r, big, e).unwrap(),
    }
}

/// The case's surfaces as NURBS: where a side has an implicit form, `intersect` takes the
/// field path (row `SM6a`), so the survey's answer is seen on NURBS against NURBS.
fn as_nurbs(c: &Case) -> [(Surface, Extent2d); 2] {
    [&c.a, &c.b].map(|(s, e)| (Surface::Nurbs(Arc::new(s.to_nurbs(e).unwrap())), *e))
}

fn plans_of(c: &Case, budget: &mut Budget, stop: &Stop) -> Result<Vec<Plan>, SsiError> {
    let ((a, ae), (b, be)) = (&c.a, &c.b);
    let survey = Survey::new(a, ae, b, be, acc(), res(), budget, stop)?;
    survey.plans(budget, stop)
}

fn swapped(c: &Case) -> Case {
    Case {
        name: c.name,
        a: c.b.clone(),
        b: c.a.clone(),
        truth: c.truth.clone(),
    }
}

fn near(a: Point2, b: Point2) -> bool {
    (a.x - b.x).abs().max((a.y - b.y).abs()) <= 1e-9
}

fn arr(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// Every seed of the plans, edges and rays, in order.
fn seeds(plans: &[Plan]) -> Vec<Seed> {
    let mut out = Vec::new();
    for p in plans {
        out.extend(p.seeds.iter().copied());
        if let Loops::Critical { points, .. } = &p.loops {
            for c in points {
                out.extend(c.ray.iter().copied());
            }
        }
    }
    out
}

fn general_cases() -> Vec<Case> {
    vec![
        tiny_loop(0.5),
        tiny_loop(1e-3),
        spheres(),
        cylinders(1.0, 2.0, 0.3),
        cylinders(1.0, 2.0, 1.6),
    ]
}

#[test]
fn every_seed_is_on_the_truth_and_every_truth_curve_has_one() {
    for c in general_cases() {
        let mut budget = Budget::unlimited();
        let plans = plans_of(&c, &mut budget, &Stop::new()).unwrap_or_else(|e| {
            panic!("{}: {e}", c.name);
        });
        let all = seeds(&plans);
        let mut seeded = vec![false; c.truth.curves.len()];
        for s in &all {
            let p = arr(s.point);
            let r = c.truth.residual(p);
            let (i, _, d) = c.truth.nearest(p).unwrap();
            assert!(
                r <= ON && d <= ON,
                "{}: {s:?} residual {r}, distance {d}",
                c.name
            );
            seeded[i] = true;
        }
        assert!(seeded.iter().all(|&b| b), "{}: {seeded:?}", c.name);
        // No two seeds are one root.
        for (i, s) in all.iter().enumerate() {
            assert!(
                !all[..i].iter().any(|o| o.same_as(s, 1e-9)),
                "{}: {s:?}",
                c.name
            );
        }
    }
}

#[test]
fn a_loop_inside_one_pair_is_never_proved_loop_free() {
    // The 1e-3 loop (radius 0.077) lies inside one pair of pieces: it has no edge seed, so
    // the pair holding it is not loop-free and its ray carries the seed.
    let c = tiny_loop(1e-3);
    let plans = plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let held: Vec<&Plan> = plans.iter().filter(|p| !p.loops.loop_free()).collect();
    assert!(!held.is_empty());
    for p in &held {
        let Loops::Critical { points, .. } = &p.loops else {
            panic!("{p:?}");
        };
        assert!(points.iter().any(|c| c.may_surround() && !c.ray.is_empty()));
    }
    let rays = seeds(&plans)
        .into_iter()
        .filter(|s| s.site == Site::Ray)
        .count();
    let edges = plans.iter().map(|p| p.seeds.len()).sum::<usize>();
    assert!(rays + edges > 0);
    if edges == 0 {
        assert!(rays > 0);
    }
}

#[test]
fn the_plans_are_the_same_bits_every_run_and_under_any_budget_that_suffices() {
    for c in [tiny_loop(0.5), spheres()] {
        let mut used = Budget::unlimited();
        let first = plans_of(&c, &mut used, &Stop::new()).unwrap();
        assert_eq!(
            plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap(),
            first
        );
        let mut just = Budget::new(used.used());
        assert_eq!(plans_of(&c, &mut just, &Stop::new()).unwrap(), first);
        assert_eq!(just.used(), used.used());
    }
}

#[test]
fn swapping_the_operands_gives_the_same_seeds() {
    for c in [tiny_loop(0.5), spheres(), cylinders(1.0, 2.0, 0.3)] {
        let fwd = seeds(&plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap());
        let rev = seeds(&plans_of(&swapped(&c), &mut Budget::unlimited(), &Stop::new()).unwrap());
        // Rays depend on which surface is first; edge seeds do not.
        let edges = |v: &[Seed]| v.iter().filter(|s| s.site != Site::Ray).count();
        assert_eq!(edges(&fwd), edges(&rev), "{}", c.name);
        for s in fwd.iter().filter(|s| s.site != Site::Ray) {
            let hit = rev.iter().any(|o| {
                let d = o.point - s.point;
                d.dot(d).sqrt() <= ON && near(o.uv[0], s.uv[1]) && near(o.uv[1], s.uv[0])
            });
            assert!(hit, "{}: {s:?}", c.name);
        }
    }
}

#[test]
fn the_budget_and_the_stop_end_the_survey() {
    let c = spheres();
    let mut used = Budget::unlimited();
    plans_of(&c, &mut used, &Stop::new()).unwrap();
    let n = used.used();
    assert!(n > 2);
    for limit in [0, 1, n / 2, n - 1] {
        let r = plans_of(&c, &mut Budget::new(limit), &Stop::new());
        assert!(matches!(r, Err(SsiError::Budget(_))), "{limit}: {r:?}");
    }
    let stop = Stop::new();
    stop.set();
    let r = plans_of(&c, &mut Budget::new(n), &stop);
    assert_eq!(r, Err(SsiError::Stopped));
}

#[test]
fn contacts_are_classified_and_answered_by_kind() {
    // External spheres touching at one point: a touch, answered.
    let (c1, c2) = ([0.0; 3], [1.8, 2.4, 0.0]);
    let c = Case {
        name: "touch",
        a: sphere(c1, 1.0),
        b: sphere(c2, 2.0),
        truth: truth::sphere_sphere(c1, 1.0, c2, 2.0).unwrap(),
    };
    assert_eq!(c.truth.touches.len(), 1);
    let plans = plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let kinds: Vec<CriticalKind> = plans
        .iter()
        .flat_map(|p| match &p.loops {
            Loops::Critical { points, .. } => points.iter().map(|c| c.kind).collect(),
            _ => Vec::new(),
        })
        .collect();
    assert_eq!(kinds, [CriticalKind::Touch]);
    assert!(seeds(&plans).is_empty());
    let [(a, ae), (b, be)] = &as_nurbs(&c);
    let traced = intersect(
        a,
        ae,
        b,
        be,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(traced.touches.len(), 1);
    let at = arr(traced.touches[0].point);
    let d = truth::dist(at, c.truth.touches[0]);
    assert!(d <= 1e-6, "{d}");
    // The Steinmetz pair crosses at two nodes.
    let c = cylinders(1.5, 1.5, 0.0);
    let plans = plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let nodes: Vec<Point3> = plans
        .iter()
        .flat_map(|p| match &p.loops {
            Loops::Critical { points, .. } => points
                .iter()
                .filter(|c| c.kind == CriticalKind::Node)
                .map(|c| c.point)
                .collect(),
            _ => Vec::new(),
        })
        .collect();
    assert_eq!(nodes.len(), 2, "{plans:?}");
    for (n, t) in nodes.iter().zip(&c.truth.nodes) {
        let d = c
            .truth
            .nodes
            .iter()
            .map(|t| truth::dist(arr(*n), t.point))
            .fold(f64::MAX, f64::min);
        assert!(d <= 1e-6, "{n:?} {t:?}");
    }
    // Marched (row SM7): the arcs meet at the two nodes.
    let [(a, ae), (b, be)] = &as_nurbs(&c);
    let traced = intersect(
        a,
        ae,
        b,
        be,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let crossings = traced
        .nodes
        .iter()
        .filter(|n| n.kind == scx_ssi::general::NodeKind::Crossing)
        .count();
    assert_eq!(crossings, 2, "{traced:?}");
}

/// A NURBS patch of degrees `(du, 1)` with the control rows `rows` (each row two points, at
/// `v = 0` and `v = 1`), on Bezier knots.
fn bezier_strip(rows: &[[[f64; 3]; 2]]) -> (Surface, Extent2d) {
    let du = rows.len() - 1;
    let knots = |d: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        scx_nurbs::KnotVector::new(d, k).unwrap()
    };
    let points: Vec<[f64; 3]> = rows.iter().flatten().copied().collect();
    let net = scx_nurbs_surface::Net::new(du + 1, 2, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(du), knots(1), net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e)
}

#[test]
fn a_contact_of_order_two_along_a_line_is_a_valley_traced_tangent() {
    // The cylinder y^2 + z^2 = 1 on the plane z = -1: they touch along the line y = 0,
    // z = -1, where the cylinder curves away across the line and not along it (73 §22).
    let cyl = Cylinder::new(
        // The x axis along +y: the line of contact is at u = 3 pi / 2, off the seam.
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let plane = Plane::new(frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let nurbs = |s: Surface, e: Extent2d| (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e);
    let a = nurbs(Surface::Cylinder(cyl), ex(0.0, -0.7, TAU, 1.3));
    let b = nurbs(Surface::Plane(plane), ex(-2.0, -2.0, 2.0, 2.0));
    let survey = Survey::new(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc(),
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // The candidate pairs are too wide for a normal cone, so the valleys are found in their
    // halves, by the plans.
    let plans = survey
        .plans(&mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let valleys: Vec<_> = plans
        .iter()
        .flat_map(|p| match &p.loops {
            Loops::Critical { points, .. } => points.clone(),
            _ => Vec::new(),
        })
        .filter(|c| matches!(c.kind, CriticalKind::Valley { .. }))
        .collect();
    assert!(!valleys.is_empty(), "{plans:?}");
    for v in &valleys {
        assert_eq!(v.kind, CriticalKind::Valley { flat: false });
        // On the line of contact, within the coincidence's reach.
        assert!(
            v.point.y.abs() <= 1e-6 && (v.point.z + 1.0).abs() <= 1e-6,
            "{v:?}"
        );
    }
    // The plane patch's plane is the field side up front (row PF2114): the line of contact is
    // traced from rim to rim, tangent, the same bits mirrored in either order (before, the
    // march refused it as untraced at a valley).
    let [t, swapped] = [(&a, &b), (&b, &a)].map(|(x, y)| {
        intersect(
            &x.0,
            &x.1,
            &y.0,
            &y.1,
            acc(),
            res(),
            scx_num::units::coincident(res(), acc()[0], acc()[1]),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    });
    for got in [&t, &swapped] {
        assert!(got.touches.is_empty() && got.nodes.is_empty(), "{got:?}");
        let [br] = got.branches.as_slice() else {
            panic!("{got:?}");
        };
        assert_eq!(br.contact(), scx_ssi::analytic::Contact::Tangent);
        let pts = br.curve.points();
        let (p, q) = (pts[0], pts[pts.len() - 1]);
        let (lo, hi) = (p[0].min(q[0]), p[0].max(q[0]));
        assert!(
            (lo + 0.7).abs() <= 1e-9 && (hi - 1.3).abs() <= 1e-9,
            "{lo} {hi}"
        );
        let d = br.curve.domain();
        for i in 0..=16 {
            let at = d.min() + (d.max() - d.min()) * f64::from(i) / 16.0;
            let q = br.curve.point(at, scx_nurbs::Approach::Above).unwrap();
            // Within the coincidence's reach of the line (a contact of order 2 fixes the
            // curve across the line only to the square root of the tolerance).
            assert!(q[1].abs() <= 1e-3 && (q[2] + 1.0).abs() <= 1e-9, "{q:?}");
        }
    }
    let ends = |t: &scx_ssi::general::Traced| {
        let pts = t.branches[0].curve.points();
        [pts[0], pts[pts.len() - 1]].map(|p| p.map(f64::to_bits))
    };
    let [p, q] = ends(&t);
    assert_eq!([q, p], ends(&swapped));
}

#[test]
fn a_contact_of_order_four_along_a_line_is_traced_as_a_contact_curve() {
    // z = (x - 1/2)^4 on the plane z = 0: they touch along x = 1/2, z = 0, where the
    // relative form vanishes (the Bernstein coefficients of (x - 1/2)^4 are +-1/16). The pin
    // answers two touches, at the line's ends on the strip's sides (bug:flat-contact-misread).
    let h = 1.0 / 16.0;
    let quartic = bezier_strip(&[0.0, 1.0, 2.0, 3.0, 4.0].map(|i: f64| {
        let z = if i % 2.0 == 0.0 { h } else { -h };
        [[i / 4.0, 0.0, z], [i / 4.0, 1.0, z]]
    }));
    let plane = bezier_strip(&[
        [[-0.5, -0.5, 0.0], [-0.5, 1.5, 0.0]],
        [[1.5, -0.5, 0.0], [1.5, 1.5, 0.0]],
    ]);
    // The line is traced from side to side, by `intersect` and so by `intersect_sampled`:
    // through the plane net's proved form, up front (rows PF2068, PF2114; before, `intersect`
    // refused it as a degenerate form, `ssi_singular`), whose field path proves it a
    // contact curve of the fourth order (row SM12, the pin's `trace2d::contact_curve`, which
    // the pin's own retry reaches the same way). Before SM12 the tangent pass traced it (row
    // PF1072).
    let mut ends: Vec<[u64; 3]> = Vec::new();
    for (a, b) in [(&quartic, &plane), (&plane, &quartic)] {
        let (got, owed) = intersect_sampled(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            acc(),
            res(),
            mm(5e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(owed, None);
        let proved = intersect(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            acc(),
            res(),
            mm(5e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(proved.as_ref().ok(), Some(&got));
        assert!(got.touches.is_empty(), "{got:?}");
        let [br] = got.branches.as_slice() else {
            panic!("{got:?}");
        };
        assert_eq!(br.contact(), scx_ssi::analytic::Contact::Tangent);
        let d = br.curve.domain();
        let mut ys = Vec::new();
        for i in 0..=16 {
            let t = d.min() + (d.max() - d.min()) * f64::from(i) / 16.0;
            let q = br.curve.point(t, scx_nurbs::Approach::Above).unwrap();
            assert!((q[0] - 0.5).abs() <= 1e-2 && q[2].abs() <= 1e-9, "{q:?}");
            ys.push(q[1]);
        }
        let (lo, hi) = ys
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &y| {
                (l.min(y), h.max(y))
            });
        assert!(lo <= 1e-6 && hi >= 1.0 - 1e-6, "{ys:?}");
        ends.push([lo.to_bits(), hi.to_bits(), d.max().to_bits()]);
    }
    assert_eq!(ends[0], ends[1]);
}

#[test]
fn an_isolated_contact_of_order_four_is_a_touch() {
    // z = (x - 1/2)^4 + (y - 1/2)^4 on the plane z = 0: they touch at (1/2, 1/2, 0) alone,
    // where the relative form vanishes (a flat valley). The box of a touch's reach around it
    // is shallow and holds every critical point, so it is the touch (row PF1072). The pin
    // reads such a point as a touch when it meets one, but its search does not meet this one
    // and it answers nothing (bug:flat-contact-misread).
    let c = |i: usize| {
        if i.is_multiple_of(2) {
            1.0 / 16.0
        } else {
            -1.0 / 16.0
        }
    };
    let knots = || {
        scx_nurbs::KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0])
            .unwrap()
    };
    let points: Vec<[f64; 3]> = (0..5)
        .flat_map(|i| (0..5).map(move |j| [i as f64 / 4.0, j as f64 / 4.0, c(i) + c(j)]))
        .collect();
    let net = scx_nurbs_surface::Net::new(5, 5, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let bump = (Surface::Nurbs(Arc::new(n.clone())), n.domain());
    let plane = bezier_strip(&[
        [[-0.5, -0.5, 0.0], [-0.5, 1.5, 0.0]],
        [[1.5, -0.5, 0.0], [1.5, 1.5, 0.0]],
    ]);
    let run = |(a, ae): &(Surface, Extent2d), (b, be): &(Surface, Extent2d)| {
        intersect(
            a,
            ae,
            b,
            be,
            acc(),
            res(),
            scx_num::units::coincident(res(), acc()[0], acc()[1]),
            &mut Budget::new(200_000),
            &Stop::new(),
        )
        .unwrap()
    };
    let (t, swapped) = (run(&bump, &plane), run(&plane, &bump));
    assert!(t.branches.is_empty() && t.nodes.is_empty(), "{t:?}");
    assert_eq!(t.touches.len(), 1, "{t:?}");
    assert_eq!(swapped.touches.len(), 1, "{swapped:?}");
    let (p, q) = (t.touches[0].point, swapped.touches[0].point);
    assert_eq!(arr(p).map(f64::to_bits), arr(q).map(f64::to_bits));
    // Where the gap is within the coincidence, each of |x - 1/2| and |y - 1/2| is at most
    // its fourth root.
    assert!(
        (p.x - 0.5).abs() <= 1e-2 && (p.y - 0.5).abs() <= 1e-2 && p.z.abs() <= 1e-9,
        "{p:?}"
    );
    for (k, s) in [&bump, &plane].iter().enumerate() {
        let on = s.0.point(t.touches[0].uv[k]);
        assert!((on - p).length() <= 1e-9, "uv {k}: {on:?}");
    }
}

/// Two walls that leave the same straight side smoothly, `gap` apart across it, in a frame no
/// axis of which is a coordinate's: a flat one in `x <= -gap`, `z = 0`, and one whose section is the
/// parabola from the origin along `x` with the control points (0, 0), (2, 0), (2, 2), both over `y`
/// from 0 to 8. The second lies in `x >= 0`, so they are `gap` apart exactly, all along the side.
/// The second starts at the height `shift` beside the first, so no side or middle of one is
/// level with the other's.
fn beside(gap: f64, shift: f64) -> [(Surface, Extent2d); 2] {
    let x = Vec3::new(0.48, 0.6, 0.64);
    let y = Vec3::new(0.8, -0.6, 0.0) - x * x.dot(Vec3::new(0.8, -0.6, 0.0));
    let y = *y.normalized().unwrap();
    let z = x.cross(y);
    let at = |a: f64, b: f64, c: f64| {
        let p = x * a + y * b + z * c;
        [p.x, p.y, p.z]
    };
    let row = |a: f64, c: f64, y0: f64| [at(a, y0, c), at(a, y0 + 8.0, c)];
    [
        bezier_strip(&[
            row(-3.0, 0.0, 0.0),
            row(-1.0, 0.0, 0.0),
            row(-gap, 0.0, 0.0),
        ]),
        bezier_strip(&[
            row(0.0, 0.0, shift),
            row(2.0, 0.0, shift),
            row(2.0, 2.0, shift),
        ]),
    ]
}

/// The plans of the pair and the work they took, or the refusal.
fn planned(
    [(a, ae), (b, be)]: &[(Surface, Extent2d); 2],
    budget: u64,
) -> Result<(usize, u64), SsiError> {
    let (mut budget, stop) = (Budget::new(budget), Stop::new());
    let survey = Survey::new(a, ae, b, be, acc(), res(), &mut budget, &stop)?;
    let plans = survey.plans(&mut budget, &stop)?;
    Ok((plans.len(), budget.used()))
}

/// Walls that leave a straight side smoothly are proved apart at once where they are further
/// apart than the coincidence by a ten-thousandth of it (1e-13 mm, some fifty roundings of their
/// coordinates), and not where they are nearer by as much (row PF965). Main proved neither
/// below twice the coincidence.
#[test]
fn walls_beside_a_straight_side_are_apart_by_more_than_the_coincidence() {
    let tol = scx_num::units::coincident(res(), acc()[0], acc()[1]).mm();
    for shift in [0.0, 0.3, 5.0] {
        let far = beside(tol * (1.0 + 1e-4), shift);
        let [a, b] = far.clone();
        for pair in [far, [b, a]] {
            let (plans, used) = planned(&pair, 2_000).unwrap();
            assert_eq!(plans, 0, "{shift}");
            assert!(used < 100, "{shift}: {used}");
        }
        let near = beside(tol * (1.0 - 1e-4), shift);
        let [a, b] = near.clone();
        for pair in [near, [b, a]] {
            let got = planned(&pair, 2_000);
            assert!(!matches!(got, Ok((0, _))), "{shift}: {got:?}");
        }
    }
}

/// The crossing nodes of `intersect` on the case's surfaces as NURBS over `extents`.
fn crossing_nodes(mut c: Case, [ea, eb]: [Extent2d; 2]) -> Vec<Point3> {
    c.a.1 = ea;
    c.b.1 = eb;
    let [(a, ae), (b, be)] = as_nurbs(&c);
    let traced = intersect(
        &a,
        &ae,
        &b,
        &be,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!traced.branches.is_empty(), "{traced:?}");
    traced
        .nodes
        .iter()
        .filter(|n| n.kind == scx_ssi::general::NodeKind::Crossing)
        .map(|n| n.point)
        .collect()
}

/// Each of `want` within 1e-6 of one of `got`, and as many.
fn same_nodes(got: &[Point3], want: &[[f64; 3]]) {
    assert_eq!(got.len(), want.len(), "{got:?}");
    for w in want {
        let d = got
            .iter()
            .map(|g| truth::dist(arr(*g), *w))
            .fold(f64::MAX, f64::min);
        assert!(d <= 1e-6, "{w:?}: {got:?}");
    }
}

#[test]
fn a_figure_eight_on_nurbs_crosses_at_its_node_on_a_piece_edge() {
    // PF1256: an r 2 cylinder about z inside an r 5 one about x, tangent at (0, -2, 0), where
    // the figure eight's two lobes cross. The extents are symmetric about the node, so the
    // survey's halving puts a piece edge through it: a double root of the edge's seed solve,
    // which refused the NURBS pair. The pin traces the lobes through the node and reports
    // it (its WR-75 pass, `wr75_ssi_tangent_curves`; probed on the pin: two loops from the
    // node, one touching point there).
    let c = cylinders(2.0, 5.0, 3.0);
    let node = c.truth.nodes[0].point;
    let nodes = crossing_nodes(
        c,
        [ex(0.0, -6.0, TAU * 2.0, 6.0), ex(0.0, -3.0, TAU * 5.0, 3.0)],
    );
    same_nodes(&nodes, &[node]);
}

#[test]
fn the_steinmetz_pair_on_symmetric_extents_crosses_at_both_nodes() {
    // The pin's `wr75_steinmetz_crossing_points_are_reported`: two unit cylinders as NURBS,
    // heights symmetric about the nodes (0, +-1, 0), so piece edges run through both. At
    // the pin's heights, -2..2, the second halving puts an iso circle at x = -1 on the x
    // cylinder, tangent to the other at (-1, 0, +-1): a double root of that edge's seed
    // solve, which is no node, decided as an edge touch (PF1256 part 2). -2.2..2.2 has no
    // such edge.
    for h in [2.0, 2.2] {
        let c = cylinders(1.0, 1.0, 0.0);
        let want: Vec<[f64; 3]> = c.truth.nodes.iter().map(|n| n.point).collect();
        let nodes = crossing_nodes(c, [ex(0.0, -h, TAU, h), ex(0.0, -h, TAU, h)]);
        same_nodes(&nodes, &want);
    }
}

/// A rational NURBS patch of degree `d` on `[0, 1]^2`, over the unit square at `x = i / d`,
/// `y = j / d`, height `z(i, j)` and weight `w(i, j)`.
fn rational_patch(
    d: usize,
    z: impl Fn(usize, usize) -> f64,
    w: impl Fn(usize, usize) -> f64,
) -> (Surface, Extent2d) {
    let knots = || {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        scx_nurbs::KnotVector::new(d, k).unwrap()
    };
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..=d {
        for j in 0..=d {
            points.push([i as f64 / d as f64, j as f64 / d as f64, z(i, j)]);
            weights.push(w(i, j));
        }
    }
    let net = scx_nurbs_surface::Net::new(d + 1, d + 1, points).unwrap();
    let weights = scx_nurbs_surface::Net::new(d + 1, d + 1, weights).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(), knots(), net, Some(weights)).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// The rational patch `z = h(y)` over the unit square, heights `z(i, j)` and the weights of
/// [`rational_patch`], against the plane `z = 0`, both orders: `intersect_sampled` answers one
/// branch with the owed `want`. Where that is none, it is traced against the plane net's
/// proved form (row PF2068), which `intersect` takes up front with the same answer (row
/// PF2114); else `intersect` refuses (`Unresolved`). Every height
/// is non negative and the first row's (`y = 0`) is zero, so the patch's numerator is positive
/// for `y > 0` whatever the weights: the plane meets it exactly along the side `y = 0`,
/// `x` in `[0, 1]`, the truth. Returns each answer's curve's `x` range and its largest
/// distance from that line.
fn along_a_plane(
    d: usize,
    z: impl Fn(usize, usize) -> f64,
    want: Option<Owed>,
) -> Vec<(f64, f64, f64)> {
    let plane = bezier_strip(&[
        [[-0.5, -0.5, 0.0], [-0.5, 1.5, 0.0]],
        [[1.5, -0.5, 0.0], [1.5, 1.5, 0.0]],
    ]);
    let weight = |i: usize, j: usize| 1.0 + 0.3 * ((i * 7 + j * 3) % 5) as f64 / 4.0;
    let patch = rational_patch(d, z, weight);
    let mut out = Vec::new();
    for (a, b) in [(&patch, &plane), (&plane, &patch)] {
        let proved = intersect(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            acc(),
            res(),
            scx_num::units::coincident(res(), acc()[0], acc()[1]),
            &mut Budget::new(200_000),
            &Stop::new(),
        );
        let (got, owed) = intersect_sampled(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            acc(),
            res(),
            mm(5e-6),
            &mut Budget::new(2_000_000),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(owed, want);
        // Traced against the plane net's proved form, `intersect` takes it up front (row
        // PF2114) and gives the same answer; else it refuses.
        if want.is_none() {
            assert_eq!(proved.as_ref().ok(), Some(&got));
        } else {
            let refused = proved.unwrap_err();
            assert_eq!(refused.name(), "ssi_unresolved", "{refused:?}");
        }
        assert!(got.touches.is_empty(), "{got:?}");
        let [br] = got.branches.as_slice() else {
            panic!("{got:?}");
        };
        let dom = br.curve.domain();
        let (mut lo, mut hi, mut off) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
        for k in 0..=64 {
            let t = dom.min() + (dom.max() - dom.min()) * f64::from(k) / 64.0;
            let q = br.curve.point(t, scx_nurbs::Approach::Above).unwrap();
            off = off.max(q[1].abs()).max(q[2].abs());
            lo = lo.min(q[0]);
            hi = hi.max(q[0]);
        }
        out.push((lo, hi, off));
    }
    out
}

/// Row PF907: a plane against a rational patch of high degree one of whose sides lies along
/// it, which the field path refuses (`Unresolved`), asked through `intersect_sampled`: the
/// pin's boundary-curve step finds the side from the patch's own boundary
/// (`rim_curves::trace`, owing `BoundaryCurve`), and the fitted-form route answers where the
/// patch's form fits. Each answer is one branch along the side, the line `y = 0`, `z = 0`,
/// `x` from 0 to 1, whichever operand comes first.
#[test]
fn a_rational_patch_whose_side_lies_along_a_plane_is_refused_proved_and_traced_sampled() {
    type Height = fn(usize, usize) -> f64;
    let cases: [(&str, usize, Height, Option<Owed>); 2] = [
        // z = y^2 up to the weights: the boundary step's route
        (
            "quadratic rise, degree 4",
            4,
            |_, j| {
                if j >= 2 {
                    0.5 * (j as f64 - 1.0) / 3.0
                } else {
                    0.0
                }
            },
            Some(Owed::BoundaryCurve),
        ),
        // a quartic rise that varies along x
        (
            "quartic rise varying along x, degree 5",
            5,
            |i, j| if j >= 4 { 0.3 + 0.1 * i as f64 } else { 0.0 },
            // the plane net's proved form (row PF2068; before, a fitted one: `FittedForm`)
            None,
        ),
    ];
    for (name, d, z, want) in cases {
        for (k, (lo, hi, off)) in along_a_plane(d, z, want).into_iter().enumerate() {
            assert!(off <= 1e-7, "{name} {k}: {off} off the line");
            assert!(
                lo.abs() <= 1e-7 && (hi - 1.0).abs() <= 1e-7,
                "{name} {k}: x from {lo} to {hi}"
            );
        }
    }
}

/// The same, for a patch whose height rises linearly (degree 4, rational; it lies on the
/// plane `z = y / 2`): the form route (the plane net's proved plane, row PF2068) crosses the
/// plane along the patch's side, and the crossing is cut at the patch's ends, `x` from 0 to
/// 1, as the pin's (row PF1818).
/// Before, the crossing ran the plane's whole width, `x` from -0.5 to 1.5, off the patch
/// past its ends: a point past a NURBS field side's end read as on it, and the chord
/// between the two ends, both along the side, was not seen to cross the patch.
#[test]
fn a_linear_rise_along_a_plane_is_traced_only_along_the_patch_s_side() {
    for (k, (lo, hi, off)) in along_a_plane(4, |_, j| j as f64 / 8.0, None)
        .into_iter()
        .enumerate()
    {
        assert!(off <= 1e-7, "{k}: {off} off the line");
        assert!(
            lo.abs() <= 1e-7 && (hi - 1.0).abs() <= 1e-7,
            "{k}: x from {lo} to {hi}, the patch's side is x in [0, 1]"
        );
    }
}

/// Row PF3757: under `Proofs::Sample` the decision site `MarchCert`'s sampled arm seeds the
/// survey's pairs as the pin finds its start points: the edges on the extents' rims proved,
/// the inner edges (knot lines and halvings) left to the pin's local solve from each pair's
/// middles. On the general cases as NURBS (each with knot lines inside its extents) the
/// sampled answer has the proved one's branches, each on the truth, and owes
/// `Owed::InteriorStart`; under Prove and Defer nothing is sampled and the answer owes none.
#[test]
fn sampled_seeding_finds_every_curve_and_owes_the_interior_start() {
    use scx_num::cert::Proofs;
    use scx_ssi::general::intersect_crossing_under;
    for c in general_cases() {
        let [(a, ae), (b, be)] = &as_nurbs(&c);
        let within = scx_num::units::coincident(res(), acc()[0], acc()[1]);
        let run = |proofs: Proofs| {
            let d = intersect_crossing_under(
                a,
                ae,
                b,
                be,
                acc(),
                [Length::ZERO; 2],
                &[],
                res(),
                within,
                false,
                proofs,
                scx_ssi::general::SideReach::Half,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{} {proofs:?}: {e:?}", c.name));
            let sampled = d.is_sampled();
            let (traced, _) = d.settle_with(|_| {});
            (traced, sampled)
        };
        let (proved, marked) = run(Proofs::Prove);
        assert!(
            !marked && proved.owed.is_none(),
            "{}: {:?}",
            c.name,
            proved.owed
        );
        let (deferred, marked) = run(Proofs::Defer);
        assert!(!marked && deferred.owed.is_none(), "{}", c.name);
        assert_eq!(deferred.branches.len(), proved.branches.len(), "{}", c.name);
        let (got, marked) = run(Proofs::Sample);
        assert!(marked, "{}", c.name);
        // The plane of `tiny_loop` is a field side (row PF2114): its answer is the field
        // path's, which no survey seeds.
        let surveyed = c.name != "tiny_loop";
        let want = surveyed.then_some(Owed::InteriorStart);
        assert_eq!(got.owed, want, "{}", c.name);
        assert_eq!(got.branches.len(), proved.branches.len(), "{}", c.name);
        assert_eq!(got.touches.len(), proved.touches.len(), "{}", c.name);
        for br in &got.branches {
            let (lo, hi) = br.curve.knot_vector().ends();
            for k in 0..=16 {
                let t = lo + (hi - lo) * f64::from(k) / 16.0;
                let p = br.curve.point(t, scx_nurbs::Approach::Above).unwrap();
                let (_, _, d) = c.truth.nearest(p).unwrap();
                assert!(d <= 1e-6, "{}: {p:?} {d} off the truth", c.name);
            }
        }
    }
}
