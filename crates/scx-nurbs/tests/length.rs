// Written for solidcorex. Apache-2.0.
//! A NURBS curve's length bracket (research 88, area curve slice 3): the pin's
//! `length_bound` spline bracket. Truths are closed forms; nothing is read from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use scx_num::extent1d::Extent1d;
use scx_nurbs::length::{LengthBracket, LengthError, MAX_PIECES, Short};
use scx_nurbs::{KnotVector, NurbsCurve};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// `x = u^3` along a line, two spans: its length from `a` to `b` is `b^3 - a^3`.
fn cubic_ray() -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0; 3], [0.0; 3], [0.0; 3], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap()
    .insert_knot(0.5, 1)
    .unwrap()
}

/// The quarter of a circle of radius `r` about `(cx, cy)` as a rational quadratic.
fn quarter(r: f64, cx: f64, cy: f64) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[cx + r, cy, 0.0], [cx + r, cy + r, 0.0], [cx, cy + r, 0.0]],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap()
}

/// The full unit circle from four rational quarters.
fn circle() -> NurbsCurve<3> {
    let w = FRAC_1_SQRT_2;
    NurbsCurve::new(
        KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap(),
        vec![
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [-1.0, -1.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ],
        Some(vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0]),
    )
    .unwrap()
}

fn angle(u: f64) -> f64 {
    2.0 * ((2.0 * u - 1.0) * (PI / 8.0).tan()).atan() + FRAC_PI_4
}

/// The bracket holds the exact length and is as narrow as asked, on a polynomial and on
/// rational curves, near the origin and far from it.
#[test]
fn a_bracket_holds_the_length_as_narrow_as_asked() {
    let c = cubic_ray();
    for (a, b) in [(0.0, 1.0), (0.1, 0.4), (0.3, 0.7), (0.55, 0.9)] {
        let br = c.length_bracket(ext(a, b), 1e-10).unwrap();
        let exact = b * b * b - a * a * a;
        assert!(br.lower <= exact && exact <= br.upper, "[{a}, {b}]: {br:?}");
        assert!(br.width() <= 1e-10 && br.short.is_none(), "{br:?}");
    }
    for (r, cx) in [(1.0, 0.0), (3.0, 0.0), (1.0, 1e4)] {
        let q = quarter(r, cx, -cx);
        for (a, b) in [(0.0, 1.0), (0.0, 0.3), (0.2, 0.9)] {
            let br = q.length_bracket(ext(a, b), 1e-8 * r).unwrap();
            let exact = r * (angle(b) - angle(a));
            assert!(
                br.lower <= exact && exact <= br.upper,
                "r {r} [{a}, {b}]: {br:?}"
            );
            assert!(br.width() <= 1e-8 * r && br.short.is_none(), "{br:?}");
        }
    }
    let full = circle().length_bracket(ext(0.0, 4.0), 4e-8).unwrap();
    assert!(full.lower <= 2.0 * PI && 2.0 * PI <= full.upper && full.width() <= 4e-8);
    let half = circle().length_bracket(ext(0.5, 2.5), 4e-8).unwrap();
    assert!(half.lower <= PI && PI <= half.upper, "{half:?}");
    let q = quarter(1.0, 0.0, 0.0)
        .length_bracket(ext(0.0, 1.0), 0.0)
        .unwrap();
    assert!(q.lower <= FRAC_PI_2 && FRAC_PI_2 <= q.upper);
}

/// A width the rounding cannot reach returns the best bracket, certified, with why.
#[test]
fn a_bracket_past_the_rounding_says_why() {
    let q = quarter(1.0, 0.0, 0.0);
    let br = q.length_bracket(ext(0.0, 1.0), 0.0).unwrap();
    assert!(br.short.is_some() && br.width() > 0.0);
    assert!(br.width() < 1e-8, "{br:?}");
    assert!(br.pieces <= MAX_PIECES);
    assert_eq!(br.short, Some(Short::Floor));
}

/// The test of a length against a limit stops as soon as it is settled.
#[test]
fn a_length_is_settled_against_a_limit() {
    let q = quarter(1.0, 0.0, 0.0);
    let d = q.domain();
    assert_eq!(
        q.length_at_most(d, FRAC_PI_2 + 1e-8, MAX_PIECES),
        Ok(Some(true))
    );
    assert_eq!(
        q.length_at_most(d, FRAC_PI_2 - 1e-8, MAX_PIECES),
        Ok(Some(false))
    );
    assert_eq!(q.length_at_most(d, 2.1, 1), Ok(Some(true)));
    assert_eq!(q.length_at_most(d, FRAC_PI_2, MAX_PIECES), Ok(None));
}

#[test]
fn a_bracket_outside_the_domain_or_of_no_width_is_refused() {
    let c = cubic_ray();
    assert!(matches!(
        c.length_bracket(ext(0.5, 1.5), 1e-6),
        Err(LengthError::Range { .. })
    ));
    assert!(matches!(
        c.length_bracket(ext(0.0, 1.0), f64::NAN),
        Err(LengthError::Width { .. })
    ));
    assert!(matches!(
        c.length_bracket(ext(0.0, 1.0), -1.0),
        Err(LengthError::Width { .. })
    ));
    let zero = c.length_bracket(ext(0.5, 0.5), 1e-6).unwrap();
    assert_eq!((zero.lower, zero.upper), (0.0, 0.0));
}

// The pin's `solidcore/tests/curve_length_bound.rs` (#3184, #14434), ported: its refusals
// with their floor or cap are brackets returned as they stand with [`Short`] naming why.

/// A circular arc about `centre` in its xy plane from `start` degrees through `sweep`, as
/// rational quadratic pieces of at most a quarter turn (the pin's `create_arc`).
fn arc(centre: [f64; 3], r: f64, start: f64, sweep: f64) -> NurbsCurve<3> {
    let n = (sweep / 90.0).ceil() as usize;
    let h = (sweep / n as f64 / 2.0).to_radians();
    let at = |deg: f64, s: f64| {
        let (sn, cs) = deg.to_radians().sin_cos();
        [centre[0] + s * cs, centre[1] + s * sn, centre[2]]
    };
    let mut pts = vec![at(start, r)];
    let mut w = vec![1.0];
    let mut knots = vec![0.0; 3];
    for i in 0..n {
        let a0 = start + sweep * i as f64 / n as f64;
        let a1 = start + sweep * (i + 1) as f64 / n as f64;
        pts.push(at(0.5 * (a0 + a1), r / h.cos()));
        pts.push(at(a1, r));
        w.extend([h.cos(), 1.0]);
        if i + 1 < n {
            knots.extend([(i + 1) as f64; 2]);
        }
    }
    knots.extend([n as f64; 3]);
    NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, Some(w)).unwrap()
}

fn spline(points: &[[f64; 3]], p: usize, knots: &[f64]) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(p, knots.to_vec()).unwrap(),
        points.to_vec(),
        None,
    )
    .unwrap()
}

fn holds(label: &str, c: &NurbsCurve<3>, exact: f64, width: f64) {
    let b = c.length_bracket(c.domain(), width).unwrap();
    assert!(
        b.lower <= exact && exact <= b.upper,
        "{label}: {exact} not in {b:?}"
    );
    assert!(b.width() <= width && b.short.is_none(), "{label}: {b:?}");
}

/// `int_0^1 sqrt(a t^2 + b t + c) dt`, `a > 0`, in closed form.
fn quadratic_root_integral(a: f64, b: f64, c: f64) -> f64 {
    let f = |t: f64| {
        let s = (a * t * t + b * t + c).sqrt();
        let u = 2.0 * a * t + b;
        let disc = 4.0 * a * c - b * b;
        u * s / (4.0 * a) + disc / (8.0 * a.powf(1.5)) * (2.0 * a.sqrt() * s + u).ln()
    };
    f(1.0) - f(0.0)
}

#[test]
fn a_circular_arc_is_its_radius_times_its_angle() {
    for (centre, sweep) in [([0.0; 3], 90.0), ([0.0; 3], 270.0), ([1e5; 3], 120.0)] {
        let r = 7.5;
        let exact = r * f64::to_radians(sweep);
        holds(
            &format!("arc {sweep}"),
            &arc(centre, r, 10.0, sweep),
            exact,
            1e-6 * exact,
        );
    }
}

#[test]
fn a_collinear_cubic_is_its_chord_whatever_its_speed() {
    let c = spline(
        &[[0.0; 3], [1.0, 0.0, 0.0], [7.0, 0.0, 0.0], [10.0, 0.0, 0.0]],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    holds("collinear cubic", &c, 10.0, 1e-9);
}

fn parabola_parts() -> ([f64; 3], [f64; 3], [f64; 3], f64, f64, f64) {
    let (p0, p1, p2) = ([0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 0.0, 0.0]);
    let d0 = [2.0 * (p1[0] - p0[0]), 2.0 * (p1[1] - p0[1])];
    let dd = [
        2.0 * (p2[0] - 2.0 * p1[0] + p0[0]),
        2.0 * (p2[1] - 2.0 * p1[1] + p0[1]),
    ];
    let a = dd[0] * dd[0] + dd[1] * dd[1];
    let b = 2.0 * (d0[0] * dd[0] + d0[1] * dd[1]);
    let c = d0[0] * d0[0] + d0[1] * d0[1];
    (p0, p1, p2, a, b, c)
}

#[test]
fn a_parabola_and_its_degree_elevated_cubic_have_the_closed_form_length() {
    let (p0, p1, p2, a, b, c) = parabola_parts();
    let exact = quadratic_root_integral(a, b, c);
    let quad = spline(&[p0, p1, p2], 2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    holds("parabola", &quad, exact, 1e-8 * exact);
    let third = |x: [f64; 3], y: [f64; 3]| {
        [
            (x[0] + 2.0 * y[0]) / 3.0,
            (x[1] + 2.0 * y[1]) / 3.0,
            (x[2] + 2.0 * y[2]) / 3.0,
        ]
    };
    let cubic = spline(
        &[p0, third(p0, p1), third(p2, p1), p2],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    holds("elevated cubic", &cubic, exact, 1e-8 * exact);
    let half = 0.5 * quadratic_root_integral(a * 0.25, b * 0.5, c);
    let first = cubic.length_bracket(ext(0.0, 0.5), 1e-8).unwrap();
    assert!(first.lower <= half && half <= first.upper && first.short.is_none());
    // asked 1e-9 wide (the pin's #33821 form): the cubic's pieces are enclosed by Simpson's
    // rule as the parabola's are, so it needs as few, each carrying its rounding, and the
    // bracket reaches 1e-9 (the tangent cone alone needed so many pieces that their rounding,
    // a few 1e-9, floored it)
    let narrow = cubic.length_bracket(ext(0.0, 0.5), 1e-9).unwrap();
    assert!(
        narrow.width() <= 1e-9 && narrow.short.is_none(),
        "{narrow:?}"
    );
    for bracket in [first, narrow] {
        assert!(
            bracket.lower <= half && half <= bracket.upper,
            "{half} {bracket:?}"
        );
    }
}

/// The pin's `a_quarter_circle_raised_to_a_rational_cubic_is_its_radius_times_its_angle`
/// (#33821): a quarter circle of radius `r` as the rational quadratic `H0 = (r, 0, 0; 1)`,
/// `H1 = (r s, r s, 0; s)`, `H2 = (0, r, 0; 1)` (`s = cos 45°`, homogeneous), raised to a
/// rational cubic by elevating its homogeneous points (`Q1 = (H0 + 2 H1) / 3`,
/// `Q2 = (2 H1 + H2) / 3`): the same curve, so its length is still `π r / 2`, now enclosed
/// through the cubic's speed.
#[test]
fn a_quarter_circle_raised_to_a_rational_cubic_is_its_radius_times_its_angle() {
    let r = 7.5;
    let s = FRAC_1_SQRT_2;
    for centre in [[0.0, 0.0, 0.0], [100.0, -50.0, 20.0]] {
        let at =
            |x: f64, y: f64, w: f64| [w * (centre[0] + x), w * (centre[1] + y), w * centre[2], w];
        let (h0, h1, h2) = (at(r, 0.0, 1.0), at(r, r, s), at(0.0, r, 1.0));
        let third = |a: [f64; 4], b: [f64; 4]| [0, 1, 2, 3].map(|i| (a[i] + 2.0 * b[i]) / 3.0);
        let homogeneous = [h0, third(h0, h1), third(h2, h1), h2];
        let points: Vec<[f64; 3]> = homogeneous
            .iter()
            .map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]])
            .collect();
        let weights: Vec<f64> = homogeneous.iter().map(|q| q[3]).collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        let exact = 0.5 * PI * r;
        holds(
            &format!("rational cubic arc at {centre:?}"),
            &c,
            exact,
            1e-8,
        );
    }
}

/// The floor: asked for a bracket 0 wide, a curve is halved until its widest piece is mostly
/// its own rounding; asked for that width, it is returned that wide, holding the length.
#[test]
fn a_bracket_asked_below_its_floor_is_returned_at_it() {
    let (p0, p1, p2, ..) = parabola_parts();
    let parabola = spline(&[p0, p1, p2], 2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    for (label, c, exact) in [
        (
            "arc",
            arc([0.0; 3], 2.0, 0.0, 60.0),
            2.0 * 60.0_f64.to_radians(),
        ),
        ("parabola", parabola, 3.754_636_412_317_107),
    ] {
        let at = c.length_bracket(c.domain(), 0.0).unwrap();
        assert_eq!(at.short, Some(Short::Floor), "{label}: {at:?}");
        let floor = at.width();
        assert!(
            floor > 0.0 && floor < 1e-7 * exact && at.pieces > 1,
            "{label}: {at:?}"
        );
        let b = c.length_bracket(c.domain(), floor).unwrap();
        assert!(b.lower <= exact && exact <= b.upper, "{label}: {b:?}");
        assert!(b.width() <= floor, "{label}: {b:?}");
    }
}

/// A cubic zigzag of 200 control points 0.01 apart, alternating 1 up and down.
fn zigzag() -> NurbsCurve<3> {
    let n: i32 = 200;
    let points: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            [
                0.01 * f64::from(i),
                if i % 2 == 0 { 1.0 } else { -1.0 },
                0.0,
            ]
        })
        .collect();
    let mut knots = vec![0.0; 4];
    knots.extend((1..n - 3).map(f64::from));
    knots.extend(vec![f64::from(n - 3); 4]);
    spline(&points, 3, &knots)
}

/// The cap: the zigzag turns sharply about 200 times over a length near 400; a bracket 1e-8
/// wide needs more pieces than the cap and is returned as it stands at the cap.
#[test]
fn a_bracket_past_the_piece_cap_says_so() {
    let z = zigzag();
    let b = z.length_bracket(z.domain(), 1e-8).unwrap();
    assert_eq!(b.short, Some(Short::Cap), "{b:?}");
    assert!(b.width() > 1e-8 && b.width().is_finite(), "{b:?}");
    assert_eq!(b.pieces, MAX_PIECES);
}

/// The cone frustum's top arc (the pin's #14434 case): a rational quadratic quarter circle
/// of radius `10 - 6 tan 30` at z = 6 over `[1, 1.25]`, its homogeneous points as dumped. Its
/// length is `pi r / 2`, certified within 1e-9 (the pin's
/// `the_cone_frustum_arc_certifies_its_closed_form_length`, #30676 and #33821): Simpson's rule
/// narrows each piece as its fourth power, so the floor asked at width 0 is at most 1e-9, far
/// under the tangent cone's floor law (about 1.4e-8 here), which no longer sets it.
#[test]
fn the_cone_frustum_arc_certifies_its_closed_form_length() {
    let s = FRAC_1_SQRT_2;
    let h = [
        [-1.2006250554860857e-15, -6.535898384862246, 6.0, 1.0],
        [4.621578069082297, -4.6215780690822985, 4.242640687119286, s],
        [6.535898384862246, 0.0, 6.0, 1.0],
        [4.621578069082298, 4.621578069082298, 4.242640687119286, s],
        [4.0020835182869525e-16, 6.535898384862246, 6.0, 1.0],
    ];
    // the pin's points are homogeneous: Euclidean `x / w`
    let pts = h
        .iter()
        .map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]])
        .collect();
    let w = h.iter().map(|q| q[3]).collect();
    let knots = vec![0.75, 0.75, 0.75, 1.0, 1.0, 1.25, 1.25, 1.25];
    let arc = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, Some(w)).unwrap();
    let ivl = ext(1.0, 1.25);
    let rt = 10.0 - 6.0 * (PI / 6.0).tan();
    let exact = 0.5 * PI * rt;
    let b = arc.length_bracket(ivl, 1e-9).unwrap();
    assert!(b.lower <= exact && exact <= b.upper, "{exact} not in {b:?}");
    assert!(b.width() <= 1e-9 && b.short.is_none(), "{b:?}");
    let at = arc.length_bracket(ivl, 0.0).unwrap();
    assert_eq!(at.short, Some(Short::Floor));
    assert!(
        at.width() > 0.0 && at.width() <= 1e-9,
        "floor {:e}",
        at.width()
    );
    assert!(
        at.lower <= exact && exact <= at.upper,
        "{exact} not in {at:?}"
    );
    assert!(at.pieces <= MAX_PIECES);
}

/// A limit is settled from the bracket where narrowing to it is not: the zigzag near 400
/// long is past 1e-8 from its lower end at once; a parabola's closed-form length either side.
/// A degenerate curve (one point four times) has length within its rounding: the pin left
/// it unsettled (no piece had an upper end); here the speed bound gives it one, so it is
/// proved at most a limit above its rounding (truth over the pin).
#[test]
fn a_length_limit_is_settled_from_the_bracket_where_narrowing_to_it_is_not() {
    let z = zigzag();
    assert_eq!(
        z.length_at_most(z.domain(), 1e-8, MAX_PIECES),
        Ok(Some(false))
    );
    let (p0, p1, p2, ..) = parabola_parts();
    let parabola = spline(&[p0, p1, p2], 2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let exact = 3.754_636_412_317_107;
    let d = parabola.domain();
    assert_eq!(
        parabola.length_at_most(d, 0.5 * exact, MAX_PIECES),
        Ok(Some(false))
    );
    assert_eq!(
        parabola.length_at_most(d, 2.0 * exact, MAX_PIECES),
        Ok(Some(true))
    );
    let point = spline(
        &[[1.0, 2.0, 3.0]; 4],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    assert_eq!(
        point.length_at_most(point.domain(), 1e-6, 64),
        Ok(Some(true))
    );
}

/// A single rational quadratic with chord (4,0). The end tangents (1,1)
/// and (3,-1) make the largest angle pi/4, so the cone gives 4 sqrt(2).
/// Reversal puts the widest direction last instead of first.
#[test]
fn the_widest_tangent_sets_the_cone_in_either_direction() {
    let mut pts = [[0., 0., 0.], [1., 1., 0.], [4., 0., 0.]];
    for _ in 0..2 {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            pts.to_vec(),
            Some(vec![1., 0.5, 1.]),
        )
        .unwrap();
        let br = c.length_bracket(ext(0., 1.), 10.).unwrap();
        assert_eq!(br.pieces, 1);
        assert!((br.upper - 4. * 2.0_f64.sqrt()).abs() < 1e-11, "{br:?}");
        pts.reverse();
    }
}

/// PF7428. One factor of all weights is no part of a curve: a quarter circle of radius 2 is as long, and
/// bracketed in as many pieces, whatever it is.
#[test]
fn a_factor_of_all_weights_changes_no_length() {
    let at = |factor: f64| {
        let q = quarter(2.0, 0.0, 0.0);
        let weights = q.weights().unwrap().iter().map(|w| w * factor).collect();
        let c = NurbsCurve::new(q.knot_vector().clone(), q.points().to_vec(), Some(weights));
        let c = c.unwrap();
        c.length_bracket(c.domain(), 1e-9).unwrap()
    };
    let plain = at(1.0);
    // Wrong from 1e-80 and 1e80 on before, and right at 1e-70 and 1e70.
    for factor in [1e-250, 1e-155, 1e-80, 1e-70, 1e70, 1e80, 1e155, 1e250] {
        let b = at(factor);
        assert!(b.lower <= PI && PI <= b.upper, "{factor:e}: {b:?}");
        assert!(b.upper - b.lower <= 1e-9, "{factor:e}: {b:?}");
        assert_eq!(b.pieces, plain.pieces, "{factor:e}: {b:?}, {plain:?}");
    }
}

/// Review 1232G. The length of one segment of a chain whose weights run from `2^-400` to `2^800`, the
/// first two of one weight: its own, 1.25, whatever the far tail weighs. A segment with weights `2^240` apart
/// has no bracket that leaves its length out.
#[test]
fn a_far_heavy_tail_changes_no_length_of_a_light_segment() {
    let chain = |exponents: &[i32]| {
        let n = exponents.len();
        let mut knots: Vec<f64> = (0..n).map(|i| i as f64).collect();
        knots.insert(0, 0.0);
        knots.push((n - 1) as f64);
        let points = (0..n).map(|i| [0.75 * i as f64, i as f64, 0.0]);
        let weights = exponents.iter().map(|k| 2.0_f64.powi(*k)).collect();
        NurbsCurve::new(
            KnotVector::new(1, knots).unwrap(),
            points.collect(),
            Some(weights),
        )
        .unwrap()
    };
    let first = Extent1d::new(0.0, 1.0).unwrap();
    let holds = |c: &NurbsCurve<3>| {
        c.length_bracket(first, 1e-9).map(|b| {
            (
                b.lower <= 1.25 && 1.25 <= b.upper,
                b.upper - b.lower <= 1e-9,
            )
        })
    };
    for exponents in [
        &[-400, -400, -250, -100, 50, 200, 350, 500, 650, 800][..],
        &[1023, 1023],
        &[-900, -900],
    ] {
        assert_eq!(holds(&chain(exponents)), Ok((true, true)), "{exponents:?}");
    }
    let apart = holds(&chain(&[60, -180]));
    assert!(!matches!(apart, Ok((false, _))), "{apart:?}");
}

/// PF8637: a part one rounding long that ends on a knot is measured, wherever the middle of its
/// two ends rounds to: onto the knot, whose own span starts past the part, as well as onto the
/// lower end.
#[test]
fn a_part_one_rounding_long_before_a_knot_is_measured() {
    for knot in [0.7_f64, 0.7_f64.next_up(), 0.7_f64.next_up().next_up()] {
        // a straight cubic of constant speed 3, in two spans that meet at the knot
        let at = |t: f64| [3.0 * t, 0.0, 0.0];
        let points = [0.0, knot / 3.0, 2.0 * knot / 3.0, knot]
            .into_iter()
            .chain([1.0, 2.0, 3.0].map(|k| knot + (1.0 - knot) * k / 3.0))
            .map(at)
            .collect::<Vec<_>>();
        let knots = [0.0, 0.0, 0.0, 0.0, knot, knot, knot, 1.0, 1.0, 1.0, 1.0];
        let c = spline(&points, 3, &knots);
        for (a, b) in [(knot.next_down(), knot), (knot, knot.next_up())] {
            let got = c
                .length_bracket(ext(a, b), 1e-9)
                .unwrap_or_else(|e| panic!("[{a}, {b}]: {e:?}"));
            assert!(
                got.lower <= 3.0 * (b - a) && got.upper >= 3.0 * (b - a),
                "{got:?}"
            );
            assert!(got.upper <= 1e-9, "{got:?}");
        }
    }
}

/// A length asked up to a limit is the bracket's where it is within it and none where it is not; each
/// piece is paid for before it is made, and what refuses to pay ends the search with its own error.
#[test]
fn a_length_up_to_a_limit_pays_for_each_piece_before_it_is_made() {
    #[derive(Debug, PartialEq)]
    enum Why {
        Spent,
        Length(LengthError),
    }
    impl From<LengthError> for Why {
        fn from(e: LengthError) -> Self {
            Self::Length(e)
        }
    }
    let ask = |c: &NurbsCurve<3>, limit: f64, width: f64, allowed: u64| {
        let mut used = 0;
        let got: Result<Option<LengthBracket>, Why> =
            c.length_up_to(c.domain(), limit, width, &mut |pieces| {
                if used + pieces > allowed {
                    return Err(Why::Spent);
                }
                used += pieces;
                Ok(())
            });
        (got, used)
    };
    let arc = quarter(1.0, 0.0, 0.0);
    let whole = arc.length_bracket(arc.domain(), 1e-9).unwrap();
    let (got, used) = ask(&arc, 2.0, 1e-9, u64::MAX);
    assert_eq!(got, Ok(Some(whole)));
    assert_eq!(used, whole.pieces as u64);
    assert!(used > 2);
    assert_eq!(ask(&arc, 2.0, 1e-9, used).0, Ok(Some(whole)));
    for allowed in [0, 1, used / 2, used - 1] {
        assert_eq!(ask(&arc, 2.0, 1e-9, allowed), (Err(Why::Spent), allowed));
    }
    // proved longer: told by the first pieces, however narrow the bracket asked
    assert_eq!(ask(&arc, 1.0, 0.0, 1), (Ok(None), 1));
    let bad = ask(&arc, f64::NAN, 1e-9, u64::MAX).0;
    assert!(matches!(bad, Err(Why::Length(LengthError::Width { .. }))));
    // the spans are paid for all at once, before the first is made
    let n = 1000_u32;
    let at = |k: u32| f64::from(k) / f64::from(n);
    let knots: Vec<_> = std::iter::once(0.0)
        .chain((0..=n).map(at))
        .chain([1.0])
        .collect();
    let points: Vec<_> = (0..=n).map(|k| [at(k), 0.0, 0.0]).collect();
    let net = spline(&points, 1, &knots);
    assert_eq!(ask(&net, 2.0, 1e-9, 999), (Err(Why::Spent), 0));
    let (got, used) = ask(&net, 2.0, 1e-9, 1000);
    assert!(
        got.unwrap()
            .is_some_and(|b| b.lower <= 1.0 && b.upper >= 1.0)
    );
    assert_eq!(used, 1000);
}

/// A stop set at any moment of the walk is answered by a stop: the walk asks in both passes over the
/// spans, at least once in 64 of them, and once more before its answer, also where the first pieces
/// are all there are. The flag is set at a chosen call, and seen by the next.
#[test]
fn a_stop_set_during_a_long_walk_ends_it() {
    #[derive(Debug, PartialEq)]
    enum Why {
        Stopped,
        Length(LengthError),
    }
    impl From<LengthError> for Why {
        fn from(e: LengthError) -> Self {
            Self::Length(e)
        }
    }
    let net = |n: u32| {
        let at = |k: u32| f64::from(k) / f64::from(n);
        let knots: Vec<_> = std::iter::once(0.0)
            .chain((0..=n).map(at))
            .chain([1.0])
            .collect();
        let points: Vec<_> = (0..=n).map(|k| [1e-5 * at(k), 0.0, 0.0]).collect();
        spline(&points, 1, &knots)
    };
    // the answer, the calls made and what each asked for, the flag set in call `set`
    let ask = |c: &NurbsCurve<3>, set: usize| {
        let (mut calls, mut flag) = (Vec::new(), false);
        let got: Result<Option<LengthBracket>, Why> =
            c.length_up_to(c.domain(), 2e-5, 2e-8, &mut |pieces| {
                if flag {
                    return Err(Why::Stopped);
                }
                flag = calls.len() == set;
                calls.push(pieces);
                Ok(())
            });
        (got, calls)
    };
    let c = net(1000);
    let (got, calls) = ask(&c, usize::MAX);
    assert!(got.unwrap().is_some());
    // the reservation, a poll at every 64th span in each pass, and one before the answer
    assert_eq!(calls.len(), 1 + 2 * 1000_usize.div_ceil(64) + 1);
    assert_eq!((calls[0], calls[1..].iter().sum::<u64>()), (1000, 0));
    for set in 0..calls.len() - 1 {
        let (got, made) = ask(&c, set);
        assert_eq!((got, made.len()), (Err(Why::Stopped), set + 1), "{set}");
    }
    // as many spans as there are pieces at most: no halving asks
    let c = net(u32::try_from(MAX_PIECES).unwrap());
    let (got, calls) = ask(&c, usize::MAX);
    assert!(got.unwrap().is_some());
    assert_eq!(calls.len(), 1 + 2 * MAX_PIECES.div_ceil(64) + 1);
    let last = calls.len() - 2;
    assert_eq!(ask(&c, last).0, Err(Why::Stopped));
}

/// The question of a length at most a limit has one answer, paid for or not. Each piece is paid for
/// before it is made, those the knots cut among them, and a grant one short or a stop set at any
/// call ends it with the payer's own error.
#[test]
fn a_length_at_most_a_limit_is_paid_for_by_the_piece() {
    #[derive(Debug, PartialEq)]
    enum Why {
        Spent,
        Stopped,
        Length(LengthError),
    }
    impl From<LengthError> for Why {
        fn from(e: LengthError) -> Self {
            Self::Length(e)
        }
    }
    // the answer, and what each call asked for, the flag set in call `set`
    let ask = |c: &NurbsCurve<3>, limit: f64, most: usize, allowed: u64, set: usize| {
        let (mut calls, mut used, mut flag) = (Vec::new(), 0, false);
        let got: Result<Option<bool>, Why> =
            c.length_at_most_paid(c.domain(), limit, most, &mut |pieces| {
                if flag {
                    return Err(Why::Stopped);
                }
                if used + pieces > allowed {
                    return Err(Why::Spent);
                }
                used += pieces;
                flag = calls.len() == set;
                calls.push(pieces);
                Ok(())
            });
        (got, calls)
    };
    let free = usize::MAX;
    let straight = |n: u32| {
        let at = |k: u32| f64::from(k) / f64::from(n);
        let knots: Vec<_> = std::iter::once(0.0)
            .chain((0..=n).map(at))
            .chain([1.0])
            .collect();
        let points: Vec<_> = (0..=n).map(|k| [at(k), 0.0, 0.0]).collect();
        spline(&points, 1, &knots)
    };
    let arc = quarter(1.0, 0.0, 0.0);
    let mut halved = 0;
    for (c, limit, most) in [
        (&arc, 2.1, 1),
        (&arc, 1.0, 64),
        (&arc, FRAC_PI_2 + 1e-4, 64),
        (&arc, FRAC_PI_2 - 1e-4, 64),
        (&arc, FRAC_PI_2, 64),
        (&straight(1000), 2.0, 64),
        (&straight(1000), 0.5, 64),
        (&straight(4000), 0.5, 64),
    ] {
        let what = format!("{limit}, {most}, {}", c.knots().len());
        let (got, calls) = ask(c, limit, most, u64::MAX, free);
        assert_eq!(
            got,
            Ok(c.length_at_most(c.domain(), limit, most).unwrap()),
            "{what}"
        );
        let used: u64 = calls.iter().sum();
        // the spans together, before the first is made
        let spans = c.knots().len() as u64 - 2 * c.degree() as u64 - 1;
        assert_eq!(calls[0], spans, "{what}");
        assert!(used <= spans.max(most as u64), "{what}: {used}");
        halved += usize::from(used > spans);
        assert_eq!(ask(c, limit, most, used, free).0, got, "{what}");
        assert_eq!(
            ask(c, limit, most, used - 1, free).0,
            Err(Why::Spent),
            "{what}"
        );
        assert_eq!(
            ask(c, limit, most, spans - 1, free),
            (Err(Why::Spent), vec![]),
            "{what}"
        );
        for set in 0..calls.len() - 1 {
            let (got, made) = ask(c, limit, most, u64::MAX, set);
            assert_eq!(
                (got, made.len()),
                (Err(Why::Stopped), set + 1),
                "{what}, {set}"
            );
        }
        assert!(calls.len() > 2 * c.knots().len() / 64, "{what}");
    }
    assert!(halved > 0);
    let bad = ask(&arc, f64::NAN, 64, u64::MAX, free);
    assert!(matches!(bad.0, Err(Why::Length(LengthError::Width { .. }))) && bad.1.is_empty());
}

/// A range outside the domain is refused as the bracket refuses it, one of no length too.
#[test]
fn a_length_up_to_a_limit_checks_its_range_as_the_bracket_does() {
    let c = quarter(1.0, 0.0, 0.0);
    for range in [ext(2.0, 2.0), ext(0.5, 1.5), ext(-1.0, -1.0), ext(0.5, 0.5)] {
        let mut free = |_: u64| Ok::<_, LengthError>(());
        assert_eq!(
            c.length_up_to(range, 10.0, 1e-6, &mut free),
            c.length_bracket(range, 1e-6).map(Some),
            "{range:?}"
        );
    }
    assert!(matches!(
        c.length_up_to(ext(2.0, 2.0), 10.0, 1e-6, &mut |_| Ok::<_, LengthError>(())),
        Err(LengthError::Range { .. })
    ));
}
