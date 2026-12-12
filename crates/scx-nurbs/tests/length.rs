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
use scx_nurbs::length::{LengthError, MAX_PIECES, Short};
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
    // asked 1e-9 wide: below the floor its rounding allows, so returned as it stands at its
    // floor, a few 1e-9
    let below = cubic.length_bracket(ext(0.0, 0.5), 1e-9).unwrap();
    assert_eq!(below.short, Some(Short::Floor), "{below:?}");
    assert!(below.width() > 1e-9 && below.width() < 1e-8, "{below:?}");
    assert!(below.lower <= half && half <= below.upper);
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
/// of radius `10 - 6 tan 30` at z = 6 over `[1, 1.25]`, its homogeneous points as dumped.
/// A bracket a thousandth of its corner's tolerance wide is certified, and its floor is at
/// most the pin's floor law's prediction, within the law's own spread above.
#[test]
fn the_cone_frustum_arc_floor_follows_the_floor_law() {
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
    let b = arc.length_bracket(ivl, 4e-8).unwrap();
    assert!(b.lower <= exact && exact <= b.upper, "{exact} not in {b:?}");
    assert!(b.width() <= 4e-8 && b.short.is_none(), "{b:?}");
    let at = arc.length_bracket(ivl, 0.0).unwrap();
    assert_eq!(at.short, Some(Short::Floor));
    let predicted = 9.672_260_325_999_105e-8 * (21.0_f64 / 375.0).powf(2.0 / 3.0);
    // PF2990: the piece's own least weight and each input rounding counted once put the floor
    // a fifth under the law's (0.79 of it); the law's spread is kept above
    let ratio = at.width() / predicted;
    assert!(
        (0.7..=1.19).contains(&ratio),
        "floor {:e}, predicted {predicted:e}",
        at.width()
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
