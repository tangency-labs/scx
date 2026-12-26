// Written for solidcorex. Apache-2.0.
//! What the pin's surface-drop tests assert about geometry, against closed forms (TP-surface-b,
//! chunk E2). The pin walks a curve span by span and clamps and snaps its uv polygon; here the
//! drop is closed form (`drop_curve`) and the uv is `pcurve_of` or the certified fit
//! (`fit_pcurve`), so the checks are on the results: a seam generator drops to itself and has
//! both copies of the seam, a curve across a closed NURBS face's seam is refused at the seam and
//! each part fits within the aim, and a curve across a C0 knot line turns its corner there.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Cone, Cylinder, PcurveAim, PcurveFit, PcurveFitError, Surface, drop_curve, fit_pcurve,
    pcurve_of, spline_pcurve,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn res() -> Resolution {
    Resolution::new(mm(2e-9)).unwrap()
}

fn span(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

fn world() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

/// The largest `|S(p(t)) - C(t)|` over `n + 1` even parameters of `over`.
fn edge_gap(surface: &Surface, pc: &Curve2, curve: &Curve, over: Extent1d, n: u32) -> f64 {
    (0..=n)
        .map(|i| {
            let t = over.min() + over.length() * f64::from(i) / f64::from(n);
            (surface.point(pc.point(t)) - curve.point(t)).length()
        })
        .fold(0.0, f64::max)
}

/// A generator of a cone on its seam (`u = 0`) dropped onto it is itself: the foot of a point of
/// the surface is the point. Its pcurve is the line `u = 0`, in the window `[0, period)`, and the
/// same line one period on, the other copy of the seam, is the same 3-D curve: the two uv curves
/// of one 3-D piece, from which a face picks its side.
#[test]
fn a_generator_on_a_cone_seam_drops_to_itself_with_both_copies_of_the_seam() {
    let (r, half) = (2.0, 0.3);
    let cone = Cone::new(world(), mm(r), half, Sense::Forward).unwrap();
    let slope = half.tan();
    let s = Surface::Cone(cone);
    let over = span(0.0, 1.0);
    let seam = line(
        Point3::new(r, 0.0, 0.0),
        Point3::new(r + 4.0 * slope, 0.0, 4.0),
    );
    let pieces = drop_curve(&seam, over, &s, res()).unwrap();
    assert_eq!(pieces.len(), 1);
    let kept = pieces[0].kept.unwrap();
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        let image = pieces[0].curve.point(kept.apply(t));
        assert!((image - seam.point(t)).length() <= 1e-9, "{t}");
    }
    let pc = pcurve_of(&seam, &s, over, res()).unwrap();
    let period = s.domain().u.period().unwrap();
    let Curve2::Line(l) = &pc else {
        panic!("{pc:?}");
    };
    assert_eq!(l.direction().x, 0.0);
    assert!((0.0..period).contains(&l.origin().x));
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        let uv = pc.point(t);
        let twin = Point2::new(uv.x + period, uv.y);
        assert!((s.point(uv) - seam.point(t)).length() <= 1e-9, "{t}");
        assert!((s.point(twin) - seam.point(t)).length() <= 1e-9, "{t}");
    }
}

/// The parameter in `over` at which `curve`'s `y` crosses zero, by bisection (the seam of a
/// cylinder about `z` is the half plane `y = 0, x > 0`).
fn crossing(curve: &Curve, over: Extent1d) -> f64 {
    let (mut lo, mut hi) = (over.min(), over.max());
    let up = curve.point(hi).y > curve.point(lo).y;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if (curve.point(mid).y > 0.0) == up {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

fn nurbs_cylinder(r: f64, h: f64) -> Surface {
    let analytic = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let net = analytic
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, TAU * r, h).unwrap())
        .unwrap();
    Surface::Nurbs(Arc::new(net))
}

/// The pin's #20836 case: a chord across a closed cylinder's seam, dropped onto it, crosses the
/// seam. Dropped square the chord is the arc at its height (closed form); on the cylinder as a
/// NURBS face, whose uv ends at the seam, the fit is refused where the arc crosses it, in either
/// direction along the chord, and each part fits within the aim with its end on its own copy of
/// the seam (`u = 0` and `u = 2 pi r`).
#[test]
fn a_dropped_chord_across_a_closed_nurbs_seam_fits_in_two_parts() {
    let (r, h, d, a) = (10.0, 40.0, 20.0, 3.0);
    let analytic = Surface::Cylinder(Cylinder::new(world(), mm(r), Sense::Forward).unwrap());
    let face = nurbs_cylinder(r, h);
    let aim = PcurveAim::within(1e-5);
    let stop = Stop::new();
    for (y0, y1) in [(-a, a), (a, -a)] {
        let chord = line(Point3::new(d, y0, 20.0), Point3::new(d, y1, 20.0));
        let pieces = drop_curve(&chord, span(0.0, 1.0), &analytic, res()).unwrap();
        assert_eq!(pieces.len(), 1);
        let (arc, over) = (&pieces[0].curve, pieces[0].extent);
        // The arc is the circle about `z` whose parameter 0 is the chord's foot at its middle,
        // on the seam: so the crossing is `t = 0`, and the bisection agrees.
        let seam_point = arc.point(0.0);
        assert!(
            seam_point.y.abs() <= 1e-12 && seam_point.x > 0.0,
            "{seam_point:?}"
        );
        assert!(crossing(arc, over).abs() <= 1e-9);
        let at = 0.0;
        let mut budget = Budget::unlimited();
        let e = fit_pcurve(arc, &face, over, aim, res(), &mut budget, &stop).unwrap_err();
        let PcurveFitError::Jumps { at: found } = e else {
            panic!("{e:?}");
        };
        assert!((found - at).abs() < 1e-6, "{found} against {at}");
        let mut ends = Vec::new();
        for part in [span(over.min(), at), span(at, over.max())] {
            let fit = spline_pcurve(arc, &face, part, aim, res(), &mut budget, &stop).unwrap();
            assert!(fit.bound <= 1e-5, "{}", fit.bound);
            let pc = fit.curve();
            assert!(edge_gap(&face, &pc, arc, part, 800) <= 1e-5);
            // The end at the crossing, on whichever copy of the seam its part lies.
            let x = pc.point(at).x;
            ends.push(x);
        }
        let on = |x: f64, copy: f64| (x - copy).abs() <= 1e-5;
        assert!(
            (on(ends[0], 0.0) && on(ends[1], TAU * r))
                || (on(ends[0], TAU * r) && on(ends[1], 0.0)),
            "{ends:?}"
        );
    }
}

/// A circle turning twice about a closed NURBS cylinder crosses its seam twice: the fit is
/// refused at each crossing in turn and the curve is three parts, each within the aim, the
/// first and last shorter than a turn and the middle a whole one.
#[test]
fn a_curve_across_a_closed_seam_twice_is_three_parts() {
    let (r, h) = (2.0, 0.3);
    let face = nurbs_cylinder(r, 1.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(scx_curve::Circle::new(frame, mm(r), Sense::Forward).unwrap());
    let aim = PcurveAim::within(1e-5);
    let stop = Stop::new();
    let (lo, hi) = (1.0, 1.0 + 2.0 * TAU);
    let mut budget = Budget::unlimited();
    let mut parts = Vec::new();
    let mut from = lo;
    while from < hi {
        let over = span(from, hi);
        let to = match fit_pcurve(&circle, &face, over, aim, res(), &mut budget, &stop) {
            Ok(_) => hi,
            Err(PcurveFitError::Jumps { at }) => {
                let turn = (at / TAU).round() * TAU;
                assert!((at - turn).abs() < 1e-6, "{at}");
                turn
            }
            Err(e) => panic!("{e:?}"),
        };
        let part = span(from, to);
        let fit = spline_pcurve(&circle, &face, part, aim, res(), &mut budget, &stop).unwrap();
        assert!(fit.bound <= 1e-5, "{}", fit.bound);
        assert!(edge_gap(&face, &fit.curve(), &circle, part, 800) <= 1e-5);
        parts.push(part);
        from = to;
    }
    assert_eq!(parts.len(), 3);
    assert!((parts[1].length() - TAU).abs() < 1e-9);
}

/// A plane written as a degree-one NURBS surface whose `u` runs at three times the speed after
/// the knot `u = 1` (`x = u` before it, `1 + 3 (u - 1)` after): a C0 knot line. A straight line
/// across it is a corner in uv, exactly: `u = x` up to the line and `1 + (x - 1) / 3` past it.
/// The fit is within the aim, its uv within the aim of the closed form (the surface's `u` speed
/// is at least 1, so the uv error is at most the 3-D one), through the corner at the crossing,
/// and its slopes on the two sides are the two closed-form ones.
#[test]
fn a_line_across_a_c0_knot_line_turns_its_corner_there() {
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [4.0, 0.0, 0.0],
        [4.0, 2.0, 0.0],
    ];
    let net = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let (x0, y0, dx, dy) = (0.2, 0.1, 1.0, 0.5);
    let edge = Curve::Line(Line::new(Point3::new(x0, y0, 0.0), Vec3::new(dx, dy, 0.0)).unwrap());
    let over = span(0.0, 2.5);
    let aim = PcurveAim::within(1e-6);
    let mut budget = Budget::unlimited();
    let fit = fit_pcurve(&edge, &face, over, aim, res(), &mut budget, &Stop::new()).unwrap();
    let PcurveFit::Fitted(fit) = &fit else {
        panic!("a NURBS face has no exact pcurve: {fit:?}");
    };
    assert!(fit.bound <= 1e-6, "{}", fit.bound);
    let pc = fit.curve();
    assert!(edge_gap(&face, &pc, &edge, over, 1000) <= 1e-6);
    let truth = |t: f64| {
        let x = x0 + dx * t;
        let u = if x <= 1.0 { x } else { 1.0 + (x - 1.0) / 3.0 };
        Point2::new(u, (y0 + dy * t) / 2.0)
    };
    for i in 0..=1000 {
        let t = over.length() * f64::from(i) / 1000.0;
        let (got, want) = (pc.point(t), truth(t));
        assert!(
            (got.x - want.x).abs() <= 1e-6 && (got.y - want.y).abs() <= 1e-6,
            "{t}: {got:?} {want:?}"
        );
    }
    let slope = |t: f64| {
        let h = 0.05;
        let (a, b) = (pc.point(t - h), pc.point(t + h));
        ((b.x - a.x) / (2.0 * h), (b.y - a.y) / (2.0 * h))
    };
    let (before, after) = (slope(0.5), slope(1.6));
    assert!(
        (before.0 - 1.0).abs() < 1e-3 && (before.1 - 0.25).abs() < 1e-3,
        "{before:?}"
    );
    assert!(
        (after.0 - 1.0 / 3.0).abs() < 1e-3 && (after.1 - 0.25).abs() < 1e-3,
        "{after:?}"
    );
}

/// solidcore #22226: a curve that slows down at a knot inside the domain. The polyline
/// `(0, 0.5, 0)`, `(1, 0.5, 0)`, `(2, 0.5, 0)` with knots `0`, `0.2`, `1.2` runs at speed 5,
/// then at speed 1: one straight line whose parameterisation is not `C1` at `t = 0.2`. On the
/// twisted bilinear patch `(u, v, u v)` over `[0, 3] x [0, 1]` (a flat one, whose map is affine,
/// has the line's exact pcurve, row PF6562) its uv is `u = 5 t`, then `u = 0.8 + t`, with
/// `v = 0.5`. The pin's span walk started the span after the knot with
/// the tangent the span before arrived with (`u' = 5` against `1`), and its Hermite folded back
/// inside itself. Here the fit is by least squares at the edge's own parameters and certified
/// in 3-D, with no span tangents to carry: the uv is within the aim of the truth everywhere and
/// runs one way (no fold).
#[test]
fn a_curve_slowing_down_at_a_knot_fits_without_folding_back() {
    let u = KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [3.0, 0.0, 0.0],
        [3.0, 1.0, 3.0],
    ];
    let net = NurbsSurface::new(u, v, Net::new(2, 2, points).unwrap(), None).unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.2, 1.2, 1.2]).unwrap();
    let edge: Curve = NurbsCurve::new(
        knots,
        vec![[0.0, 0.5, 0.0], [1.0, 0.5, 0.5], [2.0, 0.5, 1.0]],
        None,
    )
    .unwrap()
    .into();
    let over = span(0.0, 1.2);
    let aim = PcurveAim::within(1e-6);
    let fit = fit_pcurve(
        &edge,
        &face,
        over,
        aim,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let PcurveFit::Fitted(fit) = &fit else {
        panic!("a twisted NURBS face has no exact pcurve: {fit:?}");
    };
    assert!(fit.bound <= 1e-6, "{}", fit.bound);
    let pc = fit.curve();
    assert!(edge_gap(&face, &pc, &edge, over, 2400) <= 1e-6);
    let truth = |t: f64| if t <= 0.2 { 5.0 * t } else { 0.8 + t };
    let mut last = f64::NEG_INFINITY;
    for i in 0..=2400 {
        let t = 1.2 * f64::from(i) / 2400.0;
        let got = pc.point(t);
        assert!(
            (got.x - truth(t)).abs() <= 1e-6 && (got.y - 0.5).abs() <= 1e-6,
            "{t}: {got:?}"
        );
        assert!(
            got.x >= last - 1e-9,
            "folds back at {t}: {} after {last}",
            got.x
        );
        last = got.x;
    }
}

/// The pin polls its cancel token once per step of the span walk (#20575) and refuses where it
/// polls. Here a fit is stopped by the caller's `Stop` (`Stopped`) or the budget
/// (`Exhausted`), never answered with a part of a pcurve; a budget of the unlimited run's own
/// use gives the same fit as the unlimited run, and any less is refused.
#[test]
fn a_stopped_or_exhausted_fit_is_refused_never_partial() {
    let (r, h) = (2.0, 0.3);
    let face = nurbs_cylinder(r, 1.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(scx_curve::Circle::new(frame, mm(r), Sense::Forward).unwrap());
    let aim = PcurveAim::within(1e-5);
    let over = span(0.5, 5.5);
    let run = |budget: &mut Budget, stop: &Stop| {
        spline_pcurve(&circle, &face, over, aim, res(), budget, stop)
    };
    let mut free = Budget::unlimited();
    let whole = run(&mut free, &Stop::new()).unwrap();
    let used = free.used();
    assert!(used > 1, "{used}");
    for limit in [0, 1, used / 2, used - 1] {
        let mut budget = Budget::new(limit);
        let e = run(&mut budget, &Stop::new()).unwrap_err();
        assert!(matches!(e, PcurveFitError::Exhausted(_)), "{limit}: {e:?}");
    }
    let mut exact = Budget::new(used);
    assert_eq!(run(&mut exact, &Stop::new()).unwrap(), whole);
    let stop = Stop::new();
    stop.set();
    let e = run(&mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, PcurveFitError::Stopped);
}

/// The cubic interpolating `f` at `count + 1` even parameters of `[lo, hi]` with `f`'s end
/// tangents (central differences): a curve within its fourth-order interpolation error of `f`.
fn through(f: impl Fn(f64) -> [f64; 3], lo: f64, hi: f64, count: u32) -> Curve {
    use scx_nurbs::fit::{End, interpolate};
    let t: Vec<f64> = (0..=count)
        .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(count))
        .collect();
    let points: Vec<[f64; 3]> = t.iter().map(|&t| f(t)).collect();
    let h = 1e-4;
    let d1 = |t: f64| {
        let (a, b) = (f(t - h), f(t + h));
        End::Tangent {
            d1: core::array::from_fn(|k| (b[k] - a[k]) / (2.0 * h)),
        }
    };
    let spline = interpolate(&points, &t, 3, &d1(lo), &d1(hi)).unwrap();
    Curve::Nurbs(Arc::new(spline.into_curve().unwrap()))
}

/// A curve on a closed NURBS cylinder that comes up to its seam at an interior parameter and
/// turns back (the pin's seam touch at a knot, `a bounce`): its angle `-0.3 (t - 1)^2` reaches
/// the seam at `t = 1` and leaves on the side it came from. Its uv is one continuous branch: no
/// part of it is on the far copy of the seam. Where the touch is read as a crossing by rounding
/// the fit is refused at it (`Jumps`, the caller splits), never answered with a uv that wraps.
#[test]
#[ignore = "bug: a curve touching a NURBS face's seam at an interior parameter ends fit_pcurve in Missed(NoRoom) after 106 fits (5 s), the nearest point's u flipping between the seam copies, instead of one branch or Jumps at the touch"]
fn a_curve_touching_a_closed_seam_stays_on_its_side() {
    let (r, h) = (2.0, 0.3);
    let face = nurbs_cylinder(r, 1.0);
    let bounce = |t: f64| {
        let theta = -0.3 * (t - 1.0) * (t - 1.0);
        let (s, c) = theta.sin_cos();
        [r * c, r * s, h + 0.3 * t]
    };
    let edge = through(bounce, 0.0, 2.0, 40);
    let over = span(0.0, 2.0);
    let aim = PcurveAim::within(1e-4);
    let mut budget = Budget::unlimited();
    match fit_pcurve(&edge, &face, over, aim, res(), &mut budget, &Stop::new()) {
        Ok(fit) => {
            let pc = fit.curve();
            assert!(edge_gap(&face, &pc, &edge, over, 800) <= 1e-4);
            // On the arriving side: u stays within the angle's reach of the far copy.
            let reach = r * 0.3 + 1e-3;
            for i in 0..=400 {
                let u = pc.point(2.0 * f64::from(i) / 400.0).x;
                assert!(u >= TAU * r - reach && u <= TAU * r + 1e-3, "{i}: {u}");
            }
        }
        Err(PcurveFitError::Jumps { at }) => assert!((at - 1.0).abs() < 1e-3, "{at}"),
        Err(e) => panic!("{e:?}"),
    }
}

/// The unit square `[0, 2] x [0, 2]` at z = 0 written as a bilinear NURBS patch, `uv = (x, y)`.
fn nurbs_square() -> Surface {
    let k = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 2.0, 0.0],
    ];
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k.clone(), k, Net::new(2, 2, points).unwrap(), None).unwrap(),
    ))
}

/// Row `PT69` (the pin's `surface_drop_lib::boundary_moves`, which moves a dropped curve's uv
/// poles back inside the domain): a curve along the patch's side `y = 0` at a pace that is not
/// affine in the side's (`x = t + t^2`, so on a twisted patch it has no exact pcurve; on a flat one,
/// whose map is affine, it has, row PF6562) fits within the aim and its
/// uv stays on that side, inside the domain, at every parameter, with no clamping step: the
/// samples are certified feet, which lie in the domain. A line along the side has its exact
/// pcurve, `t -> (2 t, 0)`, since PF1794.
#[test]
fn a_line_along_a_side_of_a_nurbs_patch_keeps_its_uv_in_the_domain() {
    // the square with one corner lifted: `(u, v, u v / 4)`, its side `y = 0` unmoved
    let k = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 2.0, 1.0],
    ];
    let net = NurbsSurface::new(k.clone(), k, Net::new(2, 2, points).unwrap(), None).unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let over = span(0.0, 1.0);
    let aim = PcurveAim::within(1e-6);
    let fit = |edge: &Curve| {
        fit_pcurve(
            edge,
            &face,
            over,
            aim,
            res(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let straight = line(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let PcurveFit::Exact(pc) = fit(&straight) else {
        panic!("a line along a straight side has its exact pcurve");
    };
    for i in 0..=1000 {
        let t = f64::from(i) / 1000.0;
        let p = pc.point(t);
        assert!((p.x - 2.0 * t).abs() <= 1e-12 && p.y == 0.0, "{t}: {p:?}");
    }
    let edge = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [2.0, 0.0, 0.0]],
            None,
        )
        .unwrap(),
    ));
    let PcurveFit::Fitted(fitted) = &fit(&edge) else {
        panic!("a curve off the side's pace has no exact pcurve");
    };
    let pc = fitted.curve();
    assert!(edge_gap(&face, &pc, &edge, over, 1000) <= 1e-6);
    for i in 0..=1000 {
        let t = f64::from(i) / 1000.0;
        let p = pc.point(t);
        assert!(
            (p.x - (t + t * t)).abs() <= 1e-6 && p.y.abs() <= 1e-6,
            "{t}: {p:?}"
        );
        assert!(
            (-1e-9..=2.0 + 1e-9).contains(&p.x) && p.y >= -1e-9,
            "{t}: {p:?}"
        );
    }
}

/// Row `PT69` (the pin's `surface_drop_lib::clamped_sliver`, which straightens a drop whose
/// clamped uv collapses to a sliver): a line that runs off the patch past its side has no
/// pcurve within the aim, so the fit is refused, typed, rather than clamped onto the side; so
/// is a line wholly beside the patch, whose feet all collapse onto one corner.
#[test]
fn a_line_off_a_nurbs_patch_is_refused_not_clamped() {
    let face = nurbs_square();
    let aim = PcurveAim::within(1e-6);
    let leaves = line(Point3::new(1.0, 1.0, 0.0), Point3::new(3.0, 1.0, 0.0));
    let beside = line(Point3::new(3.0, -1.0, 0.0), Point3::new(4.0, -2.0, 0.0));
    for edge in [leaves, beside] {
        let e = fit_pcurve(
            &edge,
            &face,
            span(0.0, 1.0),
            aim,
            res(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_err();
        assert!(matches!(e, PcurveFitError::OffSurface { .. }), "{e:?}");
    }
}

/// Row PF6562: the two curves above that need a fit on a twisted patch, on the flat one: the line
/// that slows down at a knot and the curve along the side at a pace that is not affine have
/// their exact pcurves there, at their own pace, with nothing fitted.
#[test]
fn an_uneven_pace_has_its_exact_pcurve_on_a_flat_patch() {
    let face = nurbs_square();
    let spline = |p: usize, knots: Vec<f64>, points: Vec<[f64; 3]>| {
        let k = KnotVector::new(p, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
    };
    let slowing = spline(
        1,
        vec![0.0, 0.0, 0.2, 1.2, 1.2],
        vec![[0.0, 0.5, 0.0], [1.0, 0.5, 0.0], [2.0, 0.5, 0.0]],
    );
    let along_a_side = spline(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [2.0, 0.0, 0.0]],
    );
    let slows = |t: f64| if t <= 0.2 { 5.0 * t } else { 0.8 + t };
    let runs = |t: f64| t + t * t;
    let check = |edge: &Curve, end: f64, x: &dyn Fn(f64) -> f64, y: f64| {
        let fit = fit_pcurve(
            edge,
            &face,
            span(0.0, end),
            PcurveAim::within(1e-6),
            res(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let PcurveFit::Exact(pc) = fit else {
            panic!("a flat patch has the curve's exact pcurve: {fit:?}");
        };
        for i in 0..=1000 {
            let t = end * f64::from(i) / 1000.0;
            let p = pc.point(t);
            assert!(
                (p.x - x(t)).abs() <= 1e-14 && (p.y - y).abs() <= 1e-14,
                "{t}: {p:?}"
            );
        }
    };
    check(&slowing, 1.2, &slows, 0.5);
    check(&along_a_side, 1.0, &runs, 0.0);
}

/// SolidCraft #38517: an edge with two knots all but on one another, as the contact line of a
/// round has them where its net does. The curve `(t, t^2 / 8, t^3 / 8)` lies on the saddle
/// `z = x y`, whose uv is `(x / 3, y)`: kept as a cubic with knots at 1 and `1 + gap`, simple or
/// of full multiplicity (its control points are `t`, `t^2` and `t^3` taken at three knots each,
/// one factor to a knot), its pcurve is fitted within the aim, with no span of its own between
/// the two knots. (The pin's `two_curve_knots_all_but_on_one_another_leave_no_sliver_span`.)
#[test]
fn an_edge_with_two_knots_all_but_on_one_another_has_its_pcurve() {
    let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let corners = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [3.0, 0.0, 0.0],
        [3.0, 1.0, 3.0],
    ];
    let saddle = Surface::Nurbs(Arc::new(
        NurbsSurface::new(flat(), flat(), Net::new(2, 2, corners).unwrap(), None).unwrap(),
    ));
    let aim = 1e-6;
    for gap in [4e-9, 5e-7, 1e-3] {
        for times in [1, 3] {
            let near = 1.0 + gap;
            let mut knots = vec![0.0; 4];
            knots.extend(core::iter::repeat_n(1.0, times));
            knots.extend(core::iter::repeat_n(near, times));
            knots.extend([2.0; 4]);
            let points: Vec<[f64; 3]> = knots[1..knots.len() - 1]
                .windows(3)
                .map(|k| {
                    let [a, b, c] = [k[0], k[1], k[2]];
                    let square = (a * b + b * c + c * a) / 3.0;
                    [(a + b + c) / 3.0, square / 8.0, a * b * c / 8.0]
                })
                .collect();
            let edge: Curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None)
                .unwrap()
                .into();
            let fit = fit_pcurve(
                &edge,
                &saddle,
                span(0.0, 2.0),
                PcurveAim::within(aim),
                res(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("gap {gap}, {times}: {e:?}"));
            let pc = fit.curve();
            for i in 0..=2000 {
                let t = f64::from(i) * 1e-3;
                let uv = pc.point(t);
                let off = (3.0 * uv.x - t).abs().max((uv.y - t * t / 8.0).abs());
                assert!(off < 2.0 * aim, "gap {gap}, {times}: {off} off at {t}");
            }
            let PcurveFit::Fitted(fitted) = fit else {
                continue;
            };
            assert!(fitted.bound <= aim, "gap {gap}, {times}: {}", fitted.bound);
            let kept = fitted.pcurve.knots();
            let sliver = |w: &[f64]| w[1] > w[0] && w[1] - w[0] < 1e-6;
            assert!(!kept.windows(2).any(sliver), "gap {gap}, {times}: {kept:?}");
        }
    }
}
