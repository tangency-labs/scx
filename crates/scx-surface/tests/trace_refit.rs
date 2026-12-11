// Written for solidcorex. Apache-2.0.
//! A traced family's runs of short spans collapsed (`scx_surface::trace_refit`, the pin's
//! `intersect::trace_refit_tests`, #28389): the pin's trace as its intersector writes it (a
//! cubic Hermite piece per station, stations `1e-7` apart next to the ends) on the bilinear
//! saddle, its 3D curve and its uv curve, checked against the source at every parameter.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::trace_refit::{
    Member, TraceMember, TraceRefit, TraceRefitError, collapse_short_runs, collapse_trace,
    refit_trace, smooth_trace,
};

/// `S(u, v) = (2 u, 3 v, u v / 2)` over the unit square: the bilinear patch on its corners.
fn saddle() -> Surface {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 3.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 3.0, 0.5],
    ];
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k.clone(), k, Net::new(2, 2, pts).unwrap(), None).unwrap(),
    ))
}

fn image(q: [f64; 2]) -> [f64; 3] {
    [2.0 * q[0], 3.0 * q[1], 0.5 * q[0] * q[1]]
}

/// The uv path `(0.2 + 0.6 t, 0.5 + 0.2 sin 3t)` and its derivative.
fn path(t: f64) -> ([f64; 2], [f64; 2]) {
    (
        [0.2 + 0.6 * t, 0.5 + 0.2 * (3.0 * t).sin()],
        [0.6, 0.6 * (3.0 * t).cos()],
    )
}

/// The pin's trace: stations with tiny first steps and a tiny run next to the end, each span a
/// cubic Hermite piece (inner knots three times), the 3D curve the path's image and the uv
/// curve the path, on one knot vector.
fn trace() -> (NurbsCurve<3>, NurbsCurve<2>) {
    let mut ts = vec![0.0, 1e-7, 3e-6, 5e-5, 1e-3];
    ts.extend((1..40).map(|i| f64::from(i) / 40.0));
    ts.extend([1.0 - 4e-5, 1.0 - 1e-6, 1.0]);
    hermite(&ts, |_| 0.0)
}

/// The cubic Hermite pieces through the path at the stations `ts`, each station's outgoing
/// uv tangent turned by `turn(t)` radians in the uv plane (a C0 joint where it is not 0), the
/// 3D curve the image of the stations with the image's tangents, on one knot vector.
fn hermite(ts: &[f64], turn: impl Fn(f64) -> f64) -> (NurbsCurve<3>, NurbsCurve<2>) {
    let mut knots = vec![0.0; 4];
    let (mut p3, mut p2) = (Vec::new(), Vec::new());
    for (i, w) in ts.windows(2).enumerate() {
        let (a, b) = (w[0], w[1]);
        let h = b - a;
        let ((qa, da), (qb, db)) = (path(a), path(b));
        let (c, s) = (turn(a).cos(), turn(a).sin());
        let da = [c * da[0] - s * da[1], s * da[0] + c * da[1]];
        let (xa, xb) = (image(qa), image(qb));
        let dx =
            |q: [f64; 2], d: [f64; 2]| [2.0 * d[0], 3.0 * d[1], 0.5 * (d[0] * q[1] + q[0] * d[1])];
        let (ta, tb) = (dx(qa, da), dx(qb, db));
        if i == 0 {
            p3.push(xa);
            p2.push(qa);
        }
        p3.push([0, 1, 2].map(|j| xa[j] + ta[j] * (h / 3.0)));
        p3.push([0, 1, 2].map(|j| xb[j] - tb[j] * (h / 3.0)));
        p3.push(xb);
        p2.push([qa[0] + da[0] * h / 3.0, qa[1] + da[1] * h / 3.0]);
        p2.push([qb[0] - db[0] * h / 3.0, qb[1] - db[1] * h / 3.0]);
        p2.push(qb);
        knots.extend(if b < 1.0 { vec![b; 3] } else { vec![b; 4] });
    }
    let kv = KnotVector::new(3, knots).unwrap();
    (
        NurbsCurve::new(kv.clone(), p3, None).unwrap(),
        NurbsCurve::new(kv, p2, None).unwrap(),
    )
}

/// The family with the knots `ins` inserted once each (exact).
fn refined(ins: &[f64]) -> (NurbsCurve<3>, NurbsCurve<2>) {
    let (mut c3, mut c2) = trace();
    for &x in ins {
        c3 = c3.insert_knot(x, 1).unwrap();
        c2 = c2.insert_knot(x, 1).unwrap();
    }
    (c3, c2)
}

fn at<const D: usize>(c: &NurbsCurve<D>, t: f64) -> [f64; D] {
    c.point(t, Approach::Above)
        .or_else(|_| c.point(t, Approach::Below))
        .unwrap()
}

fn dist<const D: usize>(a: [f64; D], b: [f64; D]) -> f64 {
    a.iter()
        .zip(&b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

fn breaks(knots: &[f64]) -> Vec<f64> {
    let mut b = knots.to_vec();
    b.dedup();
    b
}

fn space(m: &Member) -> &NurbsCurve<3> {
    match m {
        Member::Space(c) => c,
        Member::OnSurface(_) => panic!("a 3D member"),
    }
}

fn uv(m: &Member) -> &NurbsCurve<2> {
    match m {
        Member::OnSurface(c) => c,
        Member::Space(_) => panic!("a uv member"),
    }
}

/// Each member of `out` within its bound of its source at `samples` (the uv one by its image).
fn within(out: &TraceRefit, s3: &NurbsCurve<3>, s2: &NurbsCurve<2>, samples: &[f64]) {
    let (f3, f2) = (space(&out.curves[0]), uv(&out.curves[1]));
    for &t in samples {
        let gap = dist(at(f3, t), at(s3, t));
        assert!(
            gap <= out.bounds[0],
            "3D at {t}: {gap:e} > {:e}",
            out.bounds[0]
        );
        let gap = dist(image(at(f2, t)), image(at(s2, t)));
        assert!(
            gap <= out.bounds[1],
            "uv image at {t}: {gap:e} > {:e}",
            out.bounds[1]
        );
    }
}

fn even(lo: f64, hi: f64) -> Vec<f64> {
    (0..=4000)
        .map(|i| lo + (hi - lo) * f64::from(i) / 4000.0)
        .collect()
}

/// Pin `a_run_of_spans_under_the_floor_is_collapsed_into_one_joint_within_its_bound`: a run
/// of `2e-8` after `0.5` is collapsed with the trace's other short runs; every span is at
/// least the floor, the ends exact, fewer control points, each member within its bound of its
/// source at every parameter. A budget under the runs' image sizes keeps the family as it is.
#[test]
fn a_run_of_spans_under_the_floor_is_collapsed_into_one_joint_within_its_bound() {
    let s = saddle();
    let (c3, c2) = refined(&[0.5 + 2e-8; 3]);
    let floor = 1e-3;
    let before = c3.points().len();
    let refit = TraceRefit::unchanged(
        vec![Member::Space(c3.clone()), Member::OnSurface(c2.clone())],
        before + 1,
    );
    let members = [TraceMember::Space(&c3), TraceMember::OnSurface(&c2, &s)];
    let budget = 1e-2;
    let out = collapse_short_runs(&members, refit.clone(), budget, floor);
    let (f3, f2) = (space(&out.curves[0]), uv(&out.curves[1]));
    assert!(out.after < before, "{before} -> {}", out.after);
    assert_eq!(f3.knots(), f2.knots());
    let b = breaks(f3.knots());
    assert!(b.windows(2).all(|w| w[1] - w[0] >= floor), "{b:?}");
    assert_eq!((b.first(), b.last()), (Some(&0.0), Some(&1.0)));
    assert_eq!(f3.points().first(), c3.points().first());
    assert_eq!(f3.points().last(), c3.points().last());
    assert_eq!(f2.points().first(), c2.points().first());
    assert_eq!(f2.points().last(), c2.points().last());
    assert!(out.bounds.iter().all(|b| *b <= budget), "{:?}", out.bounds);
    let mut samples = even(0.0, 1.0);
    samples.extend([
        1e-7,
        3e-6,
        5e-5,
        1e-3,
        0.5,
        0.5 + 1e-8,
        0.5 + 2e-8,
        1.0 - 4e-5,
        1.0 - 1e-6,
    ]);
    within(&out, &c3, &c2, &samples);
    // a budget under the runs' image sizes: nothing collapsed
    let kept = collapse_short_runs(&members, refit, 1e-9, floor);
    assert_eq!(space(&kept.curves[0]).knots(), c3.knots());
    assert_eq!(kept.after, before);
}

/// Pin `runs_under_the_floor_in_one_piece_are_collapsed_over_parameters_that_do_not_meet`: two
/// runs inside one trace piece (simple knots between the stations `0.5` and `0.525`) are each
/// collapsed over the run and the span after it, so their moves do not meet: the bound with
/// both collapsed is the larger of the two alone, not their sum.
#[test]
fn runs_under_the_floor_in_one_piece_are_collapsed_over_parameters_that_do_not_meet() {
    let s = saddle();
    let (floor, budget) = (1e-3, 1e-2);
    let collapsed = |ins: &[f64]| {
        let (c3, c2) = refined(ins);
        let before = c3.points().len();
        // (a dense source: the joints inserted at the runs and past them add points)
        let refit = TraceRefit::unchanged(
            vec![Member::Space(c3.clone()), Member::OnSurface(c2.clone())],
            before + 100,
        );
        let members = [TraceMember::Space(&c3), TraceMember::OnSurface(&c2, &s)];
        (collapse_short_runs(&members, refit, budget, floor), c3, c2)
    };
    let (one, _, _) = collapsed(&[0.505, 0.505 + 2e-8, 0.52]);
    let (two, _, _) = collapsed(&[0.515, 0.515 + 2e-8, 0.52]);
    let (both, c3, c2) = collapsed(&[0.505, 0.505 + 2e-8, 0.515, 0.515 + 2e-8, 0.52]);
    let b = breaks(space(&both.curves[0]).knots());
    assert!(b.windows(2).all(|w| w[1] - w[0] >= floor), "{b:?}");
    for m in 0..2 {
        let (a, b, ab) = (one.bounds[m], two.bounds[m], both.bounds[m]);
        assert!(a > 0.0 && b > 0.0, "{a:e} {b:e}");
        assert!(
            ab <= a.max(b) * (1.0 + 1e-9),
            "member {m}: {ab:e} past {a:e}, {b:e}"
        );
    }
    let mut samples = even(0.49, 0.53);
    samples.extend([
        0.505,
        0.505 + 1e-8,
        0.505 + 2e-8,
        0.515,
        0.515 + 1e-8,
        0.515 + 2e-8,
    ]);
    within(&both, &c3, &c2, &samples);
}

/// Pin `a_trace_is_collapsed_as_it_is_within_its_bound`: the trace collapsed with no fit: its
/// runs under the floor are gone, every other span is the source's own (its stations past the
/// runs and its ends kept), each member within its bound of its source at every parameter. A
/// trace with no span under the floor is left (`None`).
#[test]
fn a_trace_is_collapsed_as_it_is_within_its_bound() {
    let s = saddle();
    let (c3, c2) = trace();
    let members = [TraceMember::Space(&c3), TraceMember::OnSurface(&c2, &s)];
    let (floor, budget) = (1e-3, 1e-2);
    let out = collapse_trace(&members, budget, floor).unwrap().unwrap();
    let (f3, f2) = (space(&out.curves[0]), uv(&out.curves[1]));
    assert!(out.after < c3.points().len());
    let b = breaks(f3.knots());
    assert!(b.windows(2).all(|w| w[1] - w[0] >= floor), "{b:?}");
    // the stations away from the runs are the source's own knots
    for i in 2..39 {
        let x = f64::from(i) / 40.0;
        assert!(b.contains(&x), "{x}");
    }
    assert_eq!(f3.points().first(), c3.points().first());
    assert_eq!(f3.points().last(), c3.points().last());
    assert_eq!(f2.points().first(), c2.points().first());
    assert_eq!(f2.points().last(), c2.points().last());
    assert!(out.bounds.iter().all(|b| *b <= budget), "{:?}", out.bounds);
    let mut samples = even(0.0, 1.0);
    samples.extend([1e-7, 3e-6, 5e-5, 1e-3, 1.0 - 4e-5, 1.0 - 1e-6]);
    within(&out, &c3, &c2, &samples);
    // nothing under a floor below the shortest span
    assert!(collapse_trace(&members, budget, 1e-8).unwrap().is_none());
}

/// The input refusals (the pin's `InvalidInput`s), and families the collapse does not take.
#[test]
fn a_family_the_collapse_does_not_take_is_refused_or_left() {
    let s = saddle();
    let (c3, c2) = trace();
    let members = [TraceMember::Space(&c3), TraceMember::OnSurface(&c2, &s)];
    assert_eq!(
        collapse_trace(&[], 1e-2, 1e-3),
        Err(TraceRefitError::NoMembers)
    );
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            collapse_trace(&members, bad, 1e-3),
            Err(TraceRefitError::Budget)
        );
        assert_eq!(
            collapse_trace(&members, 1e-2, bad),
            Err(TraceRefitError::Floor)
        );
    }
    // members on different knots
    let (other, _) = refined(&[0.31]);
    let apart = [TraceMember::Space(&other), TraceMember::OnSurface(&c2, &s)];
    assert_eq!(collapse_trace(&apart, 1e-2, 1e-3), Ok(None));
}

/// The image speed bound a uv member's bound turns through: a plane's (unit axes) is
/// `sqrt 2` rounded up over any box; the saddle's holds its true partials
/// `|S_u| = |(2, 0, v / 2)|`, `|S_v| = |(0, 3, u / 2)|` at the box's far corner, and an
/// analytic surface's (a cylinder, through its exact net) bounds every chord over the box:
/// `|S(p) - S(q)| <= L |p - q|`, what the bound is used for.
#[test]
fn the_image_speed_bounds_the_surface_partials_over_the_box() {
    use scx_num::frame::Frame;
    use scx_surface::trace_refit::image_speed;
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let l = image_speed(&plane, [[-5.0, 5.0], [0.0, 1.0]]).unwrap();
    assert!(l >= 2f64.sqrt() && l <= 2f64.sqrt() * (1.0 + 1e-14), "{l}");
    let s = saddle();
    let (u, v) = (0.75, 0.9);
    let truth = (4.0 + v * v / 4.0 + 9.0 + u * u / 4.0_f64).sqrt();
    let l = image_speed(&s, [[0.5, u], [0.25, v]]).unwrap();
    assert!(l >= truth, "{l} < {truth}");
    let cyl = Surface::Cylinder(
        scx_surface::Cylinder::new(
            Frame::WORLD,
            scx_num::units::Length::from_mm(1.0),
            scx_num::frame::Sense::Forward,
        )
        .unwrap(),
    );
    let (bu, bv) = ([0.2, 2.9], [-1.0, 0.5]);
    let l = image_speed(&cyl, [bu, bv]).unwrap();
    let at = |i: usize, j: usize| {
        scx_num::vector2d::Point2::new(
            bu[0] + (bu[1] - bu[0]) * i as f64 / 8.0,
            bv[0] + (bv[1] - bv[0]) * j as f64 / 8.0,
        )
    };
    for (i, j, k, m) in [
        (0, 0, 8, 8),
        (0, 8, 8, 0),
        (3, 4, 4, 4),
        (0, 0, 1, 0),
        (8, 3, 7, 3),
    ] {
        let (p, q) = (at(i, j), at(k, m));
        let chord = cyl.point(p).distance(cyl.point(q));
        assert!(chord <= l * p.distance(q), "{chord} > {l} |p - q|");
    }
    assert!(l.is_finite(), "{l}");
}

/// Pin `a_trace_with_tiny_steps_is_refitted_compact_within_its_budget_and_keeps_its_ends`: the
/// trace refitted on one knot vector with fewer than a third of its control points, no span
/// under the floor, its ends the source's to the bit, each member within its bound (the uv one
/// by its image) at every parameter and every station.
#[test]
fn a_trace_with_tiny_steps_is_refitted_compact_within_its_budget_and_keeps_its_ends() {
    let s = saddle();
    let (c3, c2) = trace();
    let (budget, floor) = (1e-4, 1e-3);
    let members = [TraceMember::Space(&c3), TraceMember::OnSurface(&c2, &s)];
    let fit = refit_trace(&members, budget, floor)
        .unwrap()
        .expect("a compact refit");
    assert!(
        fit.after < fit.before / 3,
        "{} -> {}",
        fit.before,
        fit.after
    );
    assert!(fit.bounds.iter().all(|b| *b <= budget), "{:?}", fit.bounds);
    let (f3, f2) = (space(&fit.curves[0]), uv(&fit.curves[1]));
    assert_eq!(f3.knots(), f2.knots());
    let b = breaks(f3.knots());
    assert!(b.windows(2).all(|w| w[1] - w[0] >= floor), "{b:?}");
    assert_eq!(f3.points().first(), c3.points().first());
    assert_eq!(f3.points().last(), c3.points().last());
    assert_eq!(f2.points().first(), c2.points().first());
    assert_eq!(f2.points().last(), c2.points().last());
    let mut samples = even(0.0, 1.0);
    samples.extend(breaks(c3.knots()));
    within(&fit, &c3, &c2, &samples);
}

/// Pin `a_member_off_any_proved_surface_or_off_the_family_is_left_as_it_is`: members on
/// different knots, or a budget under rounding, leave the family as it is; hostile numbers
/// are refused.
#[test]
fn a_member_off_the_family_or_past_rounding_is_left_as_it_is() {
    let s = saddle();
    let (c3, c2) = trace();
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap()
    .elevate(2)
    .unwrap();
    let apart = [TraceMember::Space(&c3), TraceMember::Space(&line)];
    assert_eq!(refit_trace(&apart, 1e-4, 0.0), Ok(None));
    let tiny = [TraceMember::OnSurface(&c2, &s)];
    assert_eq!(refit_trace(&tiny, 1e-300, 0.0), Ok(None));
    let one = [TraceMember::Space(&c3)];
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(refit_trace(&one, bad, 0.0), Err(TraceRefitError::Budget));
        assert_eq!(
            refit_trace(&one, 1e-4, -bad.abs() - 1.0),
            Err(TraceRefitError::Floor)
        );
    }
    assert_eq!(refit_trace(&[], 1e-4, 0.0), Err(TraceRefitError::NoMembers));
}

/// The largest turn, in degrees, of `c`'s tangent across any of its inner knots.
fn largest_turn<const D: usize>(c: &NurbsCurve<D>) -> f64 {
    let mut most = 0.0_f64;
    let b = breaks(c.knots());
    for &k in &b[1..b.len() - 1] {
        let [_, l] = c.derivs::<2>(k, Approach::Below).unwrap();
        let [_, r] = c.derivs::<2>(k, Approach::Above).unwrap();
        let dot: f64 = l.iter().zip(&r).map(|(x, y)| x * y).sum();
        let n = |v: &[f64; D]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        most = most.max((dot / (n(&l) * n(&r))).clamp(-1.0, 1.0).acos().to_degrees());
    }
    most
}

/// Row PF2478 (12-09 ruling): a trace that halves its steps into its end, each step's start
/// turned 3 degrees (C0 joints, as a march into a tangent node writes them), has the end run
/// and its neighbourhood refitted as one smooth piece: no joint turns past rounding (a ten-thousandth of a degree; the check's kink is one degree), no span
/// under the floor is left, the start is kept to the bit and the end point too, each member
/// is within its certified bound of its source at every parameter, and a budget under the move
/// keeps the family as it is.
#[test]
fn a_kinked_end_run_and_its_neighbourhood_are_refitted_smooth_within_the_bound() {
    let s = saddle();
    let mut ts: Vec<f64> = (0..40).map(|i| f64::from(i) / 40.0).collect();
    ts.extend((0..12).map(|i| 1.0 - 4e-5 + 3e-6 * f64::from(i)));
    ts.push(1.0);
    let turned = |t: f64| if t > 0.99 { 3f64.to_radians() } else { 0.0 };
    let (c3, c2) = hermite(&ts, turned);
    assert!(largest_turn(&c3) > 2.0, "{}", largest_turn(&c3));
    let floor = 1e-5;
    let members = [TraceMember::Space(&c3), TraceMember::OnSurface(&c2, &s)];
    let budget = 1e-3;
    let out = smooth_trace(&members, budget, floor, &[]).unwrap().unwrap();
    let (f3, f2) = (space(&out.curves[0]), uv(&out.curves[1]));
    assert_eq!(f3.knots(), f2.knots());
    assert!(largest_turn(f3) < 1e-4, "{}", largest_turn(f3));
    assert!(largest_turn(f2) < 1e-4, "{}", largest_turn(f2));
    let b = breaks(f3.knots());
    assert!(b.windows(2).all(|w| w[1] - w[0] >= floor), "{b:?}");
    assert_eq!(f3.points().first(), c3.points().first());
    assert_eq!(f3.points().last(), c3.points().last());
    assert_eq!(f2.points().last(), c2.points().last());
    assert!(out.after < out.before);
    assert!(
        out.bounds.iter().all(|&x| x > 0.0 && x <= budget),
        "{:?}",
        out.bounds
    );
    let mut samples = even(0.0, 1.0);
    samples.extend(even(1.0 - 1e-4, 1.0));
    within(&out, &c3, &c2, &samples);
    // a budget under the move: left as it is
    assert_eq!(
        smooth_trace(&members, out.bounds[0] / 2.0, floor, &[]).unwrap(),
        None
    );
}

/// Row PF2478: a kinked run inside a trace is refitted between the derivatives of the pieces
/// kept either side, so the curve is C1 across both ends of its window and the pieces outside
/// it are the source's. A collapse of the same run keeps one joint, turning.
#[test]
fn a_kinked_inner_run_is_refitted_between_the_kept_pieces_derivatives() {
    let s = saddle();
    let mut ts: Vec<f64> = (0..=40).map(|i| f64::from(i) / 40.0).collect();
    ts.extend((1..10).map(|i| 0.5 + 2e-6 * f64::from(i)));
    ts.sort_by(f64::total_cmp);
    let turned = |t: f64| {
        if t > 0.5 && t < 0.5001 {
            3f64.to_radians()
        } else {
            0.0
        }
    };
    let (c3, c2) = hermite(&ts, turned);
    assert!(largest_turn(&c3) > 2.0);
    let floor = 1e-5;
    let members = [TraceMember::Space(&c3), TraceMember::OnSurface(&c2, &s)];
    let out = smooth_trace(&members, 1e-3, floor, &[]).unwrap().unwrap();
    let (f3, f2) = (space(&out.curves[0]), uv(&out.curves[1]));
    assert!(largest_turn(f3) < 1e-4, "{}", largest_turn(f3));
    assert!(largest_turn(f2) < 1e-4, "{}", largest_turn(f2));
    for t in [0.1, 0.3, 0.45, 0.55, 0.7, 0.9] {
        assert_eq!(at(f3, t), at(&c3, t), "{t}");
        assert_eq!(at(f2, t), at(&c2, t), "{t}");
    }
    within(&out, &c3, &c2, &even(0.49, 0.51));
    let c = collapse_trace(&members, 1e-3, floor).unwrap().unwrap();
    assert!(largest_turn(space(&c.curves[0])) > 1.0);
}
