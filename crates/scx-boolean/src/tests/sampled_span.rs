// Written for solidcorex. Apache-2.0.
//! The pin's sampled span test and the refit of a loose traced branch (BO40), on two planes
//! whose intersection is a line: every answer is worked by hand.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, powi, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface};

use scx_num::cert::Owed;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_ssi::SsiError;
use scx_ssi::analytic::Contact;
use scx_ssi::general::{Taken, held_as_traced, refit, refit_keeping, sampled_deviation};

/// The bar the tests judge by: the boolean's half zone.
const TOL: f64 = 5e-6;

/// The boolean's zone.
const ZONE: f64 = 1e-5;

/// `z = 0` (uv the world's x and y) and `y = 0` (u along x, v along -z): they meet on the x
/// axis, where both pcurves are `(10 t, 0)`.
fn planes() -> [Surface; 2] {
    let side = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    [
        Surface::from(Plane::new(Frame::WORLD)),
        Surface::from(Plane::new(side)),
    ]
}

/// The polyline through `points` on `0..=1`, its knots evenly spaced.
fn polyline<const D: usize>(points: Vec<[f64; D]>) -> NurbsCurve<D> {
    let n = points.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|i| i as f64 / n as f64));
    knots.push(1.0);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

/// The x axis from 0 to 10 in `spans` chords, lifted `lift` off both planes at its middle
/// knot (zero for the intersection itself), with its exact pcurves.
fn branch(spans: usize, lift: f64) -> (NurbsCurve<3>, [Curve2; 2]) {
    let at = |i: usize| 10.0 * i as f64 / spans as f64;
    let curve = polyline(
        (0..=spans)
            .map(|i| {
                let l = if i == spans / 2 { lift } else { 0.0 };
                [at(i), -l, l]
            })
            .collect(),
    );
    let pc = || {
        Curve2::Nurbs(Arc::new(polyline(
            (0..=spans).map(|i| [at(i), 0.0]).collect(),
        )))
    };
    (curve, [pc(), pc()])
}

#[test]
fn the_span_test_takes_the_intersection_and_refuses_a_curve_off_it() {
    let [a, b] = planes();
    let (on, pcurves) = branch(8, 0.0);
    let taken = sampled_deviation(&on, &pcurves, [&a, &b], TOL).unwrap();
    assert_eq!(taken.owed, Owed::TracedSpan);
    let dev = taken.dev;
    assert!(dev < 1e-12, "{dev}");
    // Lifted 1e-4 off both planes at the middle knot: the samples beside it are off by more
    // than the bar.
    let (off, pcurves) = branch(8, 1e-4);
    assert_eq!(sampled_deviation(&off, &pcurves, [&a, &b], TOL), None);
    // Within the bar: taken, its deviation the samples' largest (under the lift).
    let (near, pcurves) = branch(8, 1e-6);
    let dev = sampled_deviation(&near, &pcurves, [&a, &b], TOL)
        .unwrap()
        .dev;
    assert!(dev > 0.0 && dev < 2e-6, "{dev}");
}

#[test]
fn a_branch_of_many_chords_is_refitted_to_few_spans_on_the_same_ends() {
    let [a, b] = planes();
    let (on, pcurves) = branch(4096, 0.0);
    let (curve, fitted, Taken { dev, owed, .. }) = refit(
        &on,
        &pcurves,
        Contact::Transversal,
        [&a, &b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < TOL, "{dev}");
    assert_eq!(owed, Owed::TracedSpan);
    assert!(curve.knots().len() < 64, "{} knots", curve.knots().len());
    assert_eq!(curve.domain(), on.domain());
    for (f, p) in fitted.iter().zip(&pcurves) {
        assert_eq!(f.domain(), p.domain());
    }
}

/// One behaviour per operation (row PF6291): the refit's answer does not depend on the
/// limit. Every limit that pays for it gives the unlimited refit, curve and work alike; a
/// limit that cannot is the call's exhaustion, never a branch left unrefitted (the refit
/// once took a quarter of what was left, so a limit of twice its work answered `None`).
#[test]
fn a_refit_is_the_same_at_every_limit_that_pays_for_it() {
    // The circle where `z = 0` meets a cylinder of radius 1 (the closed branch below): a
    // refit of many spans, each one budget unit.
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let (guide, pcurves) = closed_branch(&cylinder, 1.0);
    let wall = Surface::from(cylinder);
    let plane = Surface::from(Plane::new(Frame::WORLD));
    let run = |budget: &mut Budget| {
        refit(
            &guide,
            &pcurves,
            Contact::Transversal,
            [&plane, &wall],
            TOL,
            budget,
            &Stop::new(),
        )
    };
    let mut free = Budget::unlimited();
    let (curve, fitted, taken) = run(&mut free).unwrap().unwrap();
    let work = free.used();
    assert!(work > 8, "{work}");
    for limit in [work, work + 1, 2 * work, 4 * work - 1, 100 * work] {
        let mut budget = Budget::new(limit);
        let (c, f, t) = run(&mut budget)
            .unwrap_or_else(|e| panic!("{limit}: {e:?}"))
            .unwrap_or_else(|| panic!("{limit}: not refitted"));
        assert_eq!(
            (c, f, t.dev, t.owed),
            (curve.clone(), fitted.clone(), taken.dev, taken.owed)
        );
        assert_eq!(budget.used(), work, "{limit}");
    }
    for limit in [0, 1, work / 2, work - 1] {
        let got = run(&mut Budget::new(limit));
        assert!(
            matches!(got, Err(SsiError::Budget(_))),
            "{limit}: {:?}",
            got.map(|r| r.is_some())
        );
    }
}

#[test]
fn a_refit_solves_its_spans_onto_the_intersection() {
    let [a, b] = planes();
    // A spike 1e-5 off both planes at the middle knot, twice the bar: the branch only guides
    // the refit, whose span ends are solved onto the x axis, so the spike is gone and the
    // refit is on the intersection.
    let (spike, pcurves) = branch(4096, 1e-5);
    assert_eq!(sampled_deviation(&spike, &pcurves, [&a, &b], TOL), None);
    let (curve, _, Taken { dev, .. }) = refit(
        &spike,
        &pcurves,
        Contact::Transversal,
        [&a, &b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < 1e-12, "{dev}");
    assert_eq!(curve.domain(), spike.domain());
}

/// `z = 0` twice, with the same uv: the surfaces touch everywhere, their normals parallel,
/// so the x axis is a tangent contact line of the pair (row `PT13f`).
fn touching() -> [Surface; 2] {
    [
        Surface::from(Plane::new(Frame::WORLD)),
        Surface::from(Plane::new(Frame::WORLD)),
    ]
}

#[test]
fn a_tangent_contact_line_is_taken_by_the_pins_measure_and_owes_its_proof() {
    let [a, b] = touching();
    // On both: no first-order solve places a sample (the normals are parallel), so each is
    // judged by the pin's measure, the surface points' distances from each other and the
    // curve: zero here.
    let (on, pcurves) = branch(8, 0.0);
    let taken = sampled_deviation(&on, &pcurves, [&a, &b], TOL).unwrap();
    assert_eq!(taken.owed, Owed::TangentContact);
    assert!(taken.dev < 1e-12, "{}", taken.dev);
    // Lifted 1e-4 off the plane at the middle knot (`z = 1e-4` there): the samples beside it
    // are off by more than the bar, as for a crossing pair.
    let (off, pcurves) = branch(8, 1e-4);
    assert_eq!(sampled_deviation(&off, &pcurves, [&a, &b], TOL), None);
    // Refitted: the span ends solve onto the plane, their tangents the branch's own in the
    // plane; taken, owing the tangent proof.
    let (spike, pcurves) = branch(4096, 1e-5);
    let (curve, _, Taken { dev, owed, .. }) = refit(
        &spike,
        &pcurves,
        Contact::Transversal,
        [&a, &b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(owed, Owed::TangentContact);
    assert!(dev <= TOL, "{dev}");
    assert_eq!(curve.domain(), spike.domain());
}

/// A closed branch (PF2717): the circle where `z = 0` meets the cylinder `wall` about the z
/// axis (of radius `r`), in 4096 chords from `(r, 0, 0)` round to a point `1e-9` rad short of
/// it, so its two ends stand a rounding apart, the later one behind the first along the
/// branch, as a traced loop from a seam node round to it ends. The pcurves are the plane's
/// `(x, y)` and the cylinder's `uv` at each angle and height 0.
fn closed_branch(wall: &Cylinder, r: f64) -> (NurbsCurve<3>, [Curve2; 2]) {
    const SPANS: usize = 4096;
    let short = 1e-9;
    let angle = |i: usize| (core::f64::consts::TAU - short) * i as f64 / SPANS as f64;
    let curve = polyline(
        (0..=SPANS)
            .map(|i| [r * cos(angle(i)), r * sin(angle(i)), 0.0])
            .collect(),
    );
    let on_plane = polyline(
        (0..=SPANS)
            .map(|i| [r * cos(angle(i)), r * sin(angle(i))])
            .collect(),
    );
    let on_wall = polyline(
        (0..=SPANS)
            .map(|i| {
                let uv = wall.from_step(Point2::new(angle(i), 0.0));
                [uv.x, uv.y]
            })
            .collect(),
    );
    (
        curve,
        [on_plane, on_wall].map(|p| Curve2::Nurbs(Arc::new(p))),
    )
}

/// PF2717: the refit of a closed branch keeps its ends' derivatives along the branch. Its two
/// ends are within the bar of each other, but the span between them is the whole loop, not a
/// short one: the chord between them (here pointing back along the branch) is rounding, no
/// direction. Oriented by it, both end derivatives turned against the branch, the refit
/// hooked back at each end, and the imprint walked the loop round the needle's wall the
/// wrong way (the pcurve writer refused it: it wound twice).
#[test]
fn a_closed_branch_is_refitted_with_its_ends_running_along_it() {
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let (guide, pcurves) = closed_branch(&cylinder, 1.0);
    let wall = Surface::from(cylinder);
    let plane = Surface::from(Plane::new(Frame::WORLD));
    let (curve, _, Taken { dev, .. }) = refit(
        &guide,
        &pcurves,
        Contact::Transversal,
        [&plane, &wall],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < TOL, "{dev}");
    let d = curve.domain();
    let along = |t: f64, side: Approach| {
        let [p, d1] = curve.derivs::<2>(t, side).unwrap();
        // The branch runs counter-clockwise about z: its direction at `p` is `(-y, x)`.
        d1[0] * -p[1] + d1[1] * p[0]
    };
    assert!(along(d.min(), Approach::Above) > 0.0);
    assert!(along(d.max(), Approach::Below) > 0.0);
}

/// PF3111: every span of a refit keeps the pin's tangent turn (`test_span_accuracy`'s first
/// test, 20 degrees), not only a span where the surfaces touch. On a crossing of radius 0.01
/// the samples alone pass 16 spans of 22.5 degrees (a Hermite cubic over such an arc is far
/// within the bar); the pin's turn halves each of them, 32 spans round the loop.
#[test]
fn every_span_of_a_refit_turns_no_more_than_the_pins_bound() {
    const R: f64 = 0.01;
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap();
    let (guide, pcurves) = closed_branch(&cylinder, R);
    let wall = Surface::from(cylinder);
    let plane = Surface::from(Plane::new(Frame::WORLD));
    let (curve, _, Taken { dev, .. }) = refit(
        &guide,
        &pcurves,
        Contact::Transversal,
        [&plane, &wall],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < TOL, "{dev}");
    // Each span's Bezier points: its tangent leaves along p1 - p0 and arrives along p3 - p2.
    let p = curve.points();
    let spans = (p.len() - 1) / 3;
    let v = |a: [f64; 3], b: [f64; 3]| Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    let bound = cos(20.0 * core::f64::consts::PI / 180.0);
    for i in 0..spans {
        let (a, b) = (v(p[3 * i], p[3 * i + 1]), v(p[3 * i + 2], p[3 * i + 3]));
        let turn = a.dot(b) / (a.length() * b.length());
        assert!(
            turn >= bound,
            "span {i} of {spans} turns past 20 degrees ({turn})"
        );
    }
    assert_eq!(spans, 32);
}

/// Row PF3655: the chord the field trace wrote before the fix, where the plane `x = 2.5 +
/// 1e-9 (y - 4)` grazes the knot line `u = 0.25` of a bicubic hump all along it (three
/// vertices on the knot line, 0.18 off the hump between them, with a certificate that said
/// so). A loose branch never stands as traced: the refit's span ends are solved onto both
/// surfaces, so what it keeps lies on the hump and the plane within the bar (Sampled), and
/// anything else is refused (`Uncertified`); no body is built on the chord.
#[test]
fn a_chord_off_a_grazed_knot_line_is_refitted_onto_both_surfaces_or_refused() {
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    // The hump `z = 2 - 0.04 (x - 5)^2 - 0.02 (y - 5)^2`, `x = 10 u`, `y = 10 v`, in
    // Bernstein form, with the knot 0.25 in `u`.
    let sq = [0.25, 0.25 - 1.0 / 3.0, 0.25 - 2.0 / 3.0 + 1.0 / 3.0, 0.25];
    let clamped = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for (i, a) in sq.iter().enumerate() {
        for (j, b) in sq.iter().enumerate() {
            let (x, y) = (10.0 * i as f64 / 3.0, 10.0 * j as f64 / 3.0);
            points.push([x, y, 2.0 - 4.0 * a - 2.0 * b]);
        }
    }
    let hump = NurbsSurface::new(clamped(), clamped(), Net::new(4, 4, points).unwrap(), None)
        .unwrap()
        .insert_knot(ParamAxis::U, 0.25, 1)
        .unwrap();
    let dome = |x: f64, y: f64| 2.0 - 0.04 * (x - 5.0) * (x - 5.0) - 0.02 * (y - 5.0) * (y - 5.0);
    let frame = Frame::new(
        Point3::new(2.5, 4.0, 0.0),
        Vec3::new(1.0, -1e-9, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let on_plane = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - frame.origin();
        [d.dot(*frame.x()), d.dot(*frame.y())]
    };
    let surfaces = [
        Surface::from(Plane::new(frame)),
        Surface::Nurbs(Arc::new(hump)),
    ];
    // The chord's vertices: the rims at y = 0 and 10 and the crossing of the knot line at
    // y = 4, each on both surfaces to 6e-9.
    let ys = [0.0, 4.0, 10.0];
    let verts: Vec<[f64; 3]> = ys.iter().map(|&y| [2.5, y, dome(2.5, y)]).collect();
    let chord = polyline(verts.clone());
    let pcurves = [
        Curve2::Nurbs(Arc::new(polyline(
            verts.iter().map(|&p| on_plane(p)).collect(),
        ))),
        Curve2::Nurbs(Arc::new(polyline(
            ys.iter().map(|&y| [0.25, y / 10.0]).collect(),
        ))),
    ];
    let [a, b] = &surfaces;
    assert_eq!(sampled_deviation(&chord, &pcurves, [a, b], TOL), None);
    let got = refit(
        &chord,
        &pcurves,
        Contact::Transversal,
        [a, b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    if let Some((curve, _, Taken { dev, .. })) = got {
        assert!(dev <= TOL, "{dev}");
        let d = curve.domain();
        for i in 0..=1000 {
            let at = d.min() + (d.max() - d.min()) * f64::from(i) / 1000.0;
            let side = if i == 1000 {
                Approach::Below
            } else {
                Approach::Above
            };
            let [x, y, z] = curve.point(at, side).unwrap();
            let off_plane = (x - 2.5) - 1e-9 * (y - 4.0);
            assert!(
                off_plane.abs() <= TOL && (z - dome(x, y)).abs() <= TOL,
                "({x}, {y}, {z})"
            );
        }
    }
}

/// PF6984 (the bevel of a torus slit chamfered just past the size its rail clears the bisector
/// at, cut by that bisector): a branch that grazes a side of a bounded surface. The circle of
/// radius 1 on a flat patch whose side `u = 1 + clear` lies just outside it, touched nearest at
/// the angle 1, inside a span. A span's cubic stays in the patch and its inner control points do
/// not. Held to the domain only after the refit was measured, the pcurve's image stood up to
/// 4.6e-4 from the curve on a stated deviation under the bar. Held before each span is tested,
/// the image lies within the zone at every one of 64 points a span, and the control points
/// inside the domain. The stated deviation counts the sag between the samples too (row PF7070),
/// and no point read here passes it, where the largest sample alone was passed.
#[test]
fn a_refit_held_to_the_domain_keeps_its_image_in_the_zone() {
    let (sn, c) = (sin(1.0), cos(1.0));
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let (guide, [_, on_wall]) = closed_branch(&cylinder, 1.0);
    let wall = Surface::from(cylinder);
    for clear in [0.0, 1e-6, 1e-4] {
        let top = 1.0 + clear;
        // uv is the plane's point in the axes turned by the angle 1
        let at = |u: f64, v: f64| [u * c - v * sn, u * sn + v * c, 0.0];
        let kv = |lo: f64, hi: f64| KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
        let net = vec![at(-2.0, -2.0), at(-2.0, 2.0), at(top, -2.0), at(top, 2.0)];
        let patch = Surface::from(
            NurbsSurface::new(
                kv(-2.0, top),
                kv(-2.0, 2.0),
                Net::new(2, 2, net).unwrap(),
                None,
            )
            .unwrap(),
        );
        let on_patch = polyline(
            guide
                .points()
                .iter()
                .map(|p| [p[0] * c + p[1] * sn, p[1] * c - p[0] * sn])
                .collect(),
        );
        let (curve, [held, _], Taken { dev, .. }) = refit_keeping(
            &guide,
            &[Curve2::Nurbs(Arc::new(on_patch)), on_wall.clone()],
            Contact::Transversal,
            &[],
            [&patch, &wall],
            TOL,
            None,
            Some(TOL),
            [false; 2],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        assert!(dev <= 1.25 * TOL, "clear {clear}: {dev}");
        let Curve2::Nurbs(n) = &held else {
            panic!("clear {clear}: {held:?}");
        };
        assert!(n.points().iter().all(|q| q[0] <= top), "clear {clear}");
        let breaks: Vec<f64> = curve.knot_vector().breakpoints().map(|(k, _)| k).collect();
        for w in breaks.windows(2) {
            for i in 0..=64 {
                let t = w[0] + (w[1] - w[0]) * f64::from(i) / 64.0;
                let [x, y, z] = curve.point(t, Approach::Above).unwrap();
                let off = patch.point(held.point(t)).distance(Point3::new(x, y, z));
                assert!(off <= ZONE, "clear {clear}, t {t}: {off}");
                assert!(off <= dev, "clear {clear}, t {t}: {off} over {dev}");
            }
        }
    }
}

/// The patch over the unit square with rows of points `rows` along `v`, each a Bezier in `u`.
fn unit_patch(rows: &[Vec<[f64; 3]>; 2]) -> Surface {
    let n = rows[0].len();
    let bezier = |n: usize| {
        let knots = [vec![0.0; n], vec![1.0; n]].concat();
        KnotVector::new(n - 1, knots).unwrap()
    };
    let points = (0..n)
        .flat_map(|i| [rows[0][i], rows[1][i]])
        .collect::<Vec<_>>();
    let net = Net::new(n, 2, points).unwrap();
    Surface::from(NurbsSurface::new(bezier(n), bezier(2), net, None).unwrap())
}

/// The flat unit square at height `z`.
fn square(z: f64) -> Surface {
    unit_patch(&[
        vec![[0.0, 0.0, z], [1.0, 0.0, z]],
        vec![[0.0, 1.0, z], [1.0, 1.0, z]],
    ])
}

/// One Bezier cubic over `[0, 1]`.
fn cubic<const D: usize>(points: [[f64; D]; 4]) -> NurbsCurve<D> {
    let knots = [[0.0; 4], [1.0; 4]].concat();
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// `y = g(x) = 0.001 (x - 1/2)^2` as a cubic's controls: the curve touches the side `y = 0` of
/// the unit square at its middle, and its two inner controls lie `1e-3 / 12` past it. Clamped to
/// the side they move the middle by `6.25e-5` mm, over six zones.
const GRAZE: [f64; 4] = [1e-3 / 4.0, -1e-3 / 12.0, -1e-3 / 12.0, 1e-3 / 4.0];

/// What a stated debt stands over the distance it bounds, as a certificate's does: a reading of
/// that distance may round a last place up, and what reads past the statement is refused.
const ABOVE: f64 = 1e-12;

/// `[x, y]` at the four controls of a cubic with `x` its parameter.
fn over(y: [f64; 4]) -> [[f64; 2]; 4] {
    let [a, b, c, d] = y;
    [[0.0, a], [1.0 / 3.0, b], [2.0 / 3.0, c], [1.0, d]]
}

/// Row PF8770: the crossing itself runs past a side, as a bevel's rail fitted to it may: an upright
/// wall crosses the flat square's plane `short` outside the square, all along its side `y = 0`. Held
/// to the side, every image there reads `short` however short the span, so under a hold of the bar
/// nothing passes past it. A hold of the zone takes it and records it; past the zone it refuses.
/// Not held, it is the crossing.
#[test]
fn a_crossing_past_a_side_is_held_within_the_zone() {
    let flat = square(0.0);
    let ask = |short: f64, held: Option<f64>| {
        let y = -short;
        let upright = unit_patch(&[
            vec![[0.0, y, -1.0], [1.0, y, -1.0]],
            vec![[0.0, y, 1.0], [1.0, y, 1.0]],
        ]);
        let guide = cubic(over([y; 4]).map(|[x, y]| [x, y, 0.0]));
        let pcurves = [over([y; 4]), over([0.5; 4])].map(|p| Curve2::Nurbs(Arc::new(cubic(p))));
        refit_keeping(
            &guide,
            &pcurves,
            Contact::Transversal,
            &[],
            [&flat, &upright],
            TOL,
            None,
            held,
            [false; 2],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    // just inside the bar the hold is as before, whatever it may leave; just past it nothing passes
    for most in [TOL, ZONE] {
        let (_, _, taken) = ask(4.9e-6, Some(most)).unwrap();
        assert!(!taken.past && taken.dev <= TOL, "{taken:?}");
    }
    assert!(ask(5.1e-6, Some(TOL)).is_none());
    // and so at the zone, where the hold may leave an image that far
    assert!(ask(1.01e-5, Some(ZONE)).is_none());
    for short in [5.1e-6, 9.9e-6] {
        let (curve, held, taken) = ask(short, Some(ZONE)).unwrap();
        assert!(taken.past, "{short}: {taken:?}");
        assert!((taken.dev - short).abs() <= ABOVE, "{short}: {taken:?}");
        // the curve is the crossing, and its image the side
        let Curve2::Nurbs(n) = &held[0] else {
            panic!("{held:?}");
        };
        assert!(curve.points().iter().all(|q| (q[1] + short).abs() <= ABOVE));
        assert!(n.points().iter().all(|q| q[1] == 0.0));
    }
    let (_, _, taken) = ask(1.01e-5, None).unwrap();
    assert!(!taken.past && taken.dev <= ABOVE, "{taken:?}");
}

/// PF6984, PF7069 (t2's strip): a span proved against the walls as traced (`1e-12`) grazes a
/// side of the flat square, its controls past the side. The bound is of the pcurve as traced, so
/// the span may not be kept with its controls clamped: it was, `6.25e-5` off, recorded so. It is
/// re-traced, and both held images stand within the zone of the curve and of each other.
#[test]
fn a_strip_span_the_domain_moves_is_retraced() {
    let flat = square(0.0);
    let space = over(GRAZE).map(|[x, y]| [x, y, 0.0]);
    // (u, g(u) + v, 1e-4 v)
    let leaning = unit_patch(&[
        space.to_vec(),
        space.map(|[x, y, _]| [x, y + 1.0, 1e-4]).to_vec(),
    ]);
    let guide = cubic(space);
    let pcurves = [over(GRAZE), over([0.0; 4])].map(|p| Curve2::Nurbs(Arc::new(cubic(p))));
    let ends = [space[0], space[3]].map(|[x, y, z]| Point3::new(x, y, z));
    let ask = |held: bool| {
        refit_keeping(
            &guide,
            &pcurves,
            Contact::Transversal,
            &[(ends, 1e-12)],
            [&flat, &leaning],
            TOL,
            None,
            held.then_some(TOL),
            [false; 2],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap()
    };
    // not held, the span is kept as traced on its proved bound
    let (kept, traced, taken) = ask(false);
    assert_eq!(kept.points(), guide.points());
    assert_eq!(traced, pcurves);
    assert!(taken.dev <= 1e-12, "{taken:?}");

    let (curve, held, taken) = ask(true);
    assert!(taken.dev <= 1.25 * TOL, "{taken:?}");
    for p in &held {
        let Curve2::Nurbs(n) = p else { panic!("{p:?}") };
        assert!(n.points().iter().flatten().all(|x| (0.0..=1.0).contains(x)));
    }
    let breaks: Vec<f64> = curve.knot_vector().breakpoints().map(|(k, _)| k).collect();
    for w in breaks.windows(2) {
        for i in 0..=64 {
            let t = w[0] + (w[1] - w[0]) * f64::from(i) / 64.0;
            let [x, y, z] = curve.point(t, Approach::Above).unwrap();
            let p = Point3::new(x, y, z);
            let [a, b] = [
                flat.point(held[0].point(t)),
                leaning.point(held[1].point(t)),
            ];
            let off = a.distance(p).max(b.distance(p)).max(a.distance(b));
            assert!(off <= ZONE, "t {t}: {off}");
        }
    }
}

/// PF6984, PF7069: a branch kept as traced at a touch, its pcurves held to the domain. Two flat
/// squares `apart` one above the other, the curve on the lower one.
/// - Controls past the side by rounding move nothing that counts: kept, reading what stood
///   there before, also where that is past the zone and the certificate states it.
/// - The grazing controls move both images `6.25e-5`: refused, whatever the certificate
///   states of the other side.
/// - Two images each within the zone and off to opposite sides are read against each other too.
#[test]
fn a_touch_kept_as_traced_refuses_an_image_the_domain_moves() {
    let hold = |y: [f64; 4], curve: [f64; 4], on: [f64; 2], apart: f64| {
        let (low, high) = (square(0.0), square(apart));
        let guide = cubic(over(curve).map(|[x, y]| [x, y, 0.0]));
        let p = Curve2::Nurbs(Arc::new(cubic(over(y))));
        held_as_traced(&guide, &[p.clone(), p], on, [&low, &high], ZONE)
    };
    // inside: nothing moves
    let (_, read) = hold([0.5; 4], [0.5; 4], [0.0; 2], 0.0).unwrap();
    assert!(read == 0.0, "{read}");
    // past the side by rounding, the upper image 2e-5 off as stated
    let y = [0.0, -1e-17, -1e-17, 0.0];
    let (held, read) = hold(y, [0.0; 4], [0.0, 2e-5 + ABOVE], 2e-5).unwrap();
    assert!((read - 2e-5).abs() < 1e-15, "{read}");
    let Curve2::Nurbs(n) = &held[0] else {
        panic!("{held:?}")
    };
    assert!(n.points().iter().all(|p| p[1] == 0.0));
    // the same not stated: an image past the zone nothing answers for
    assert!(hold(y, [0.0; 4], [0.0; 2], 2e-5).is_none());
    // moved six zones off, also where the other side's bound is as large as that
    assert!(hold(GRAZE, GRAZE, [0.0; 2], 0.0).is_none());
    assert!(hold(GRAZE, GRAZE, [0.0, 1e-3], 0.0).is_none());
    // a ninth of it is 6.94e-6 off: within the zone, and read at its middle, a sample
    let ninth = GRAZE.map(|y| y / 9.0);
    let (_, read) = hold(ninth, ninth, [0.0; 2], 0.0).unwrap();
    assert!((6.25e-5 / 9.0..ZONE).contains(&read), "{read}");
}

/// PF6984 (t2): the same far from the origin. The pair and the curve stand at the height `2^35`
/// (or `2^32`), where a coordinate rounds at `7.6e-6`, and the clamp moves the images along `y`
/// alone: the height is one number throughout, and nothing is allowed for its rounding.
#[test]
fn a_touch_far_from_the_origin_is_judged_as_one_beside_it() {
    let hold = |y: [f64; 4], on: [f64; 2], up: f64, apart: f64| {
        let (low, high) = (square(up), square(up + apart));
        let guide = cubic(over(y).map(|[x, y]| [x, y, up]));
        let p = Curve2::Nurbs(Arc::new(cubic(over(y))));
        held_as_traced(&guide, &[p.clone(), p], on, [&low, &high], ZONE).map(|(_, read)| read)
    };
    let (far, less) = (powi(2.0, 35), powi(2.0, 32));
    // 6.25e-5 off, and a fifth of it, 1.25e-5: past the zone
    assert_eq!(hold(GRAZE, [0.0; 2], far, 0.0), None);
    assert_eq!(hold(GRAZE.map(|y| y / 5.0), [0.0; 2], less, 0.0), None);
    // a ninth of it: within, and read as beside the origin, to the bit
    let ninth = GRAZE.map(|y| y / 9.0);
    let read = hold(ninth, [0.0; 2], far, 0.0).unwrap();
    assert!((6.25e-5 / 9.0..ZONE).contains(&read), "{read}");
    assert_eq!(Some(read), hold(ninth, [0.0; 2], 0.0, 0.0));
    // the upper square 2.3e-5 above (three last places of the height): kept where stated, the
    // controls past the side by rounding, refused where not or where the clamp adds to it
    let apart = 3.0 / powi(2.0, 17);
    let y = [0.0, -1e-17, -1e-17, 0.0];
    let read = hold(y, [0.0, apart + ABOVE], far, apart).unwrap();
    assert!((read - apart).abs() < 1e-15, "{read}");
    assert_eq!(hold(y, [0.0; 2], far, apart), None);
    assert_eq!(hold(ninth, [0.0, apart + ABOVE], far, apart), None);
}

/// PF6984 (t2): the squares and the curve far off with weights 3, whose stored numerators round
/// `3 B` up: a square so stored stands `1 / 196608 = 5.09e-6` over `B = 2^36 + 2^-16`. That and
/// the `8.93e-6` the clamp moves are each within the zone and `1.028e-5` together at the middle,
/// a sample. The frame at the branch keeps the numerators, so the height counts there too:
/// refused with the squares weighted and with the curve weighted, taken with both or neither
/// (the height is then one number), and taken where the clamp moves less.
#[test]
fn a_touch_is_judged_by_the_numerators_its_net_is_stored_by() {
    let up = powi(2.0, 36) + powi(2.0, -16);
    let weighed = |s: &Surface| {
        let Surface::Nurbs(n) = s else {
            panic!("{s:?}")
        };
        let w = Net::new(2, 2, vec![3.0; 4]).unwrap();
        let knots = |axis| n.knot_vector(axis).clone();
        let (u, v) = (knots(ParamAxis::U), knots(ParamAxis::V));
        Surface::from(NurbsSurface::new(u, v, n.points().clone(), Some(w)).unwrap())
    };
    let hold = |part: f64, net: bool, curve: bool| {
        let y = GRAZE.map(|y| y / part);
        let flat = square(up);
        let flat = if net { weighed(&flat) } else { flat };
        let guide = cubic(over(y).map(|[x, y]| [x, y, up]));
        let guide = if curve {
            let (knots, points) = (guide.knot_vector().clone(), guide.points().to_vec());
            NurbsCurve::new(knots, points, Some(vec![3.0; 4])).unwrap()
        } else {
            guide
        };
        let p = Curve2::Nurbs(Arc::new(cubic(over(y))));
        held_as_traced(&guide, &[p.clone(), p], [0.0; 2], [&flat, &flat], ZONE).map(|(_, r)| r)
    };
    assert_eq!(hold(7.0, true, false), None);
    assert_eq!(hold(7.0, false, true), None);
    let plain = hold(7.0, false, false).unwrap();
    assert!((6.25e-5 / 7.0..ZONE).contains(&plain), "{plain}");
    let both = hold(7.0, true, true).unwrap();
    assert!((both - plain).abs() < 1e-12, "{both} {plain}");
    // 3.13e-6 moved, 5.97e-6 with the height
    let apart: f64 = 1.0 / 196_608.0;
    let least = (apart * apart + (6.25e-5 / 20.0) * (6.25e-5 / 20.0)).sqrt();
    for (net, curve) in [(true, false), (false, true)] {
        let read = hold(20.0, net, curve).unwrap();
        assert!((least - 1e-12..ZONE).contains(&read), "{read} {least}");
    }
}

/// PF6984 (t2): a debt past the zone stays only where it is within what was stated of it. The
/// upper square 2e-5 above and 1.5e-5 stated: the clamp adds nothing, and it is refused. So is a
/// distance that is not finite, whatever is stated.
#[test]
fn a_touch_keeps_no_debt_past_what_is_stated() {
    let hold = |heights: [f64; 2], on: f64| {
        let [low, high] = heights.map(square);
        let guide = cubic(over([0.0; 4]).map(|[x, y]| [x, y, 0.0]));
        let p = Curve2::Nurbs(Arc::new(cubic(over([0.0, -1e-17, -1e-17, 0.0]))));
        held_as_traced(&guide, &[p.clone(), p], [on; 2], [&low, &high], ZONE).map(|(_, r)| r)
    };
    assert_eq!(hold([0.0, 2e-5], 1.5e-5 / 2.0), None);
    assert_eq!(hold([0.0, 2e-5], 1.5e-5), None);
    assert!(hold([0.0, 2e-5], 2e-5 + ABOVE).is_some());
    assert_eq!(hold([-f64::MAX, f64::MAX], f64::INFINITY), None);
}

/// PF6984 (t2): a move into the branch's frame that rounds. The squares run from `x = near` to
/// `2001 - near` and the branch lies at 1000 to 1001; `0.1 - 1000` rounds by up to `2.3e-13`, and
/// nothing rounds for `near = 0`. The upper one is bowed, `2e-5` over the branch's middle and
/// `1e-5` at its ends, so its readings state a sag past the `2e-5` stated, waived only where the
/// clamp surely moved that image no farther.
/// - The clamp moves the lower image alone: the upper is where it was. Kept.
/// - It moves the upper one too, by rounding: equal readings, kept where they are exact and
///   refused where they may hide a growth.
#[test]
fn a_debt_read_with_rounding_stays_only_where_its_image_did_not_move() {
    let hold = |near: f64, upper: f64| {
        let long = 2001.0 - 2.0 * near;
        let bow = 4e-5 * long * long / 4.0;
        let row = |y: f64, z: [f64; 3]| {
            let xs = [near, 1000.5, 2001.0 - near];
            (0..3).map(|i| [xs[i], y, z[i]]).collect::<Vec<_>>()
        };
        let sheet = |z: [f64; 3]| unit_patch(&[row(0.0, z), row(1.0, z)]);
        let low = sheet([0.0; 3]);
        let high = sheet([2e-5 - bow, 2e-5 + bow, 2e-5 - bow]);
        let xs = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(|x| 1000.0 + x);
        let image = |y: f64| {
            let y = [0.0, y, y, 0.0];
            let at = core::array::from_fn(|i| [(xs[i] - near) / long, y[i]]);
            Curve2::Nurbs(Arc::new(cubic(at)))
        };
        let on = [1e-6, 2e-5 + ABOVE];
        let guide = cubic(xs.map(|x| [x, 0.0, 0.0]));
        held_as_traced(
            &guide,
            &[image(-1e-30), image(upper)],
            on,
            [&low, &high],
            ZONE,
        )
        .map(|(_, read)| read)
    };
    for near in [0.0, 0.1] {
        let read = hold(near, 0.0).unwrap();
        assert!((2.02e-5..2.04e-5).contains(&read), "{near}: {read}");
    }
    assert!(hold(0.0, -1e-30).is_some());
    assert_eq!(hold(0.1, -1e-30), None);
}

/// Row PF7070: what a sampled branch is recorded within counts what its five samples pass over,
/// though they alone admit it. The x axis lifted `h(t)` off the floor along the wall, one span
/// whose image on the floor stays on the axis.
#[test]
fn a_sampled_record_counts_the_sag_and_the_ends() {
    let lifted = |h: &[f64]| {
        let n = h.len() - 1;
        let kv = || KnotVector::new(n, [vec![0.0; n + 1], vec![1.0; n + 1]].concat()).unwrap();
        let x = |i: usize| 10.0 * i as f64 / n as f64;
        let curve = (0..=n).map(|i| [x(i), 0.0, h[i]]).collect();
        let uv = |lift: f64| {
            let points = (0..=n).map(|i| [x(i), -lift * h[i]]).collect();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(kv(), points, None).unwrap()))
        };
        let curve = NurbsCurve::new(kv(), curve, None).unwrap();
        let [floor, wall] = planes();
        sampled_deviation(&curve, &[uv(0.0), uv(1.0)], [&floor, &wall], TOL)
    };
    // peak (1 - ((t - 7/12) / 0.6)^2): it peaks between the samples at 3/6 and 4/6, which read
    // (5/36)^2 = 0.019 of it less. A parabola's sag is read exactly, so its peak is covered
    let peak = 1.01 * TOL;
    let (a, k) = (7.0 / 12.0, peak / 0.36);
    let at = |t: f64| peak - k * (t - a) * (t - a);
    // the middle control of a quadratic: h(0) + h'(0) / 2
    let taken = lifted(&[at(0.0), at(0.0) + k * a, at(1.0)]).unwrap();
    let inner = (1..=5).map(|i| at(f64::from(i) / 6.0)).fold(0.0, f64::max);
    assert!(inner < TOL && peak > TOL, "{inner} {peak}");
    assert!((peak..=1.25 * TOL).contains(&taken.dev), "{taken:?}");
    // rising to its end, which the last sample reads 5/6 of
    let top = 1.1 * TOL;
    let taken = lifted(&[0.0, top]).unwrap();
    assert!((taken.dev - top).abs() < 1e-15, "{taken:?}");
    // top t^5: the last sample reads 0.4 of its end, which stands past the zone
    let top = 2.4 * TOL;
    assert!(lifted(&[0.0, 0.0, 0.0, 0.0, 0.0, top]).is_none());
}
