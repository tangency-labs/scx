// Written for solidcorex. Apache-2.0.
//! The pin's sampled span test and the refit of a loose traced branch (BO40), on two planes
//! whose intersection is a line: every answer is worked by hand.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface};

use scx_num::cert::Owed;
use scx_ssi::analytic::Contact;
use scx_ssi::general::{Taken, refit, sampled_deviation};

/// The bar the tests judge by: the boolean's half zone.
const TOL: f64 = 5e-6;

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
    let (curve, fitted, Taken { dev, owed }) = refit(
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

#[test]
fn a_refit_out_of_budget_leaves_the_branch_refused() {
    let [a, b] = planes();
    // Three units leave the refit a share of none (a quarter of the call's remainder): it
    // cannot test its first span, and the branch stays refused.
    let (spike, pcurves) = branch(4096, 1e-5);
    let mut budget = Budget::new(3);
    let got = refit(
        &spike,
        &pcurves,
        Contact::Transversal,
        [&a, &b],
        TOL,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(got.is_none());
    assert!(budget.used() <= 3);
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
    let (curve, _, Taken { dev, owed }) = refit(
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

/// A closed branch (PF2717): the unit circle where `z = 0` meets the cylinder of radius 1
/// about the z axis, in 4096 chords from `(1, 0, 0)` round to a point `1e-9` rad short of it,
/// so its two ends stand a rounding apart, the later one behind the first along the
/// branch, as a traced loop from a seam node round to it ends. The pcurves are the plane's
/// `(x, y)` and the cylinder's `uv` at each angle and height 0.
fn closed_branch(wall: &Cylinder) -> (NurbsCurve<3>, [Curve2; 2]) {
    const SPANS: usize = 4096;
    let short = 1e-9;
    let angle = |i: usize| (core::f64::consts::TAU - short) * i as f64 / SPANS as f64;
    let curve = polyline(
        (0..=SPANS)
            .map(|i| [cos(angle(i)), sin(angle(i)), 0.0])
            .collect(),
    );
    let on_plane = polyline(
        (0..=SPANS)
            .map(|i| [cos(angle(i)), sin(angle(i))])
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
    let (guide, pcurves) = closed_branch(&cylinder);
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
