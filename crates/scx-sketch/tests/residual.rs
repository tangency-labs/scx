// Written for solidcorex. Apache-2.0.
//! The residual library's truths (research 79 §6, SK1): derivatives against closed forms
//! at random points and at a 1e6 offset (#10608), zero residuals on constructed solutions,
//! one body agreeing across `f64`, `Grad` and `Ivl`, typed degeneracy, and the pin's two
//! attachment and plane tests as truths.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_base::Rng;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_sketch::operand::{
    arc_circle_points, circle_points, lift, lift_vec, plane_normal, plane_point, same_plane,
};
use scx_sketch::residual::{
    CurveOperands, OnCurve, Weight, circumcenter, circumradius, plane_angle, plane_angle_residual,
    plane_distance, plane_reversed, point_on_circle, point_on_curve, point_on_line, unit,
};
use scx_sketch::{Degenerate, Grad, ResidualError, Scalar};

type G = Grad<12>;

fn err<T>(d: Degenerate) -> Result<T, ResidualError> {
    Err(ResidualError::Degenerate(d))
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A point on the grid `k 2^-20`, `|k| < 2^30`: adding 1e6 to a coordinate is exact.
fn grid(rng: &mut Rng) -> Point3 {
    let k =
        |rng: &mut Rng| ((rng.next_u64() >> 34) as i64 - (1 << 29)) as f64 / f64::from(1_u32 << 20);
    p3(k(rng), k(rng), k(rng))
}

fn shift(p: Point3, o: f64) -> Point3 {
    p3(p.x + o, p.y + o, p.z + o)
}

/// Four points seeded as variables `0..12`.
fn seed4(q: [Point3; 4]) -> [Point3<G>; 4] {
    let mut k = 0;
    q.map(|p| {
        let s = G::seed_point(p, k).unwrap();
        k += 3;
        s
    })
}

fn grad3<const N: usize>(g: &Grad<N>, first: usize) -> Vec3 {
    Vec3::new(g.d[first], g.d[first + 1], g.d[first + 2])
}

fn close(a: Vec3, e: Vec3, tol: f64) -> bool {
    let d = a - e;
    d.x.abs() <= tol && d.y.abs() <= tol && d.z.abs() <= tol
}

fn random_unit(rng: &mut Rng) -> Vec3 {
    loop {
        let v = Vec3::new(
            rng.next_signed_unit(),
            rng.next_signed_unit(),
            rng.next_signed_unit(),
        );
        let l = f64::hypot3(v.x, v.y, v.z);
        if l > 0.2 {
            return v / l;
        }
    }
}

// ---- Derivatives against closed forms ------------------------------------------------

/// The closed-form partials of `(p - a) × d / |d|`, `d = b - a`, one component at a time:
/// `∂/∂p_j = e_j × d / L`, `∂/∂b_j = q × e_j / L - (q × d) d_j / L^3`, `∂/∂a = -∂/∂p - ∂/∂b`.
fn line_partials(p: Point3, a: Point3, b: Point3) -> [[Vec3; 3]; 3] {
    let (q, d) = (p - a, b - a);
    let l = f64::hypot3(d.x, d.y, d.z);
    let qd = q.cross(d);
    let e = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let dj = d.to_array();
    let dp = e.map(|ej| ej.cross(d) / l);
    let mut db = [Vec3::default(); 3];
    for j in 0..3 {
        db[j] = q.cross(e[j]) / l - qd * (dj[j] / (l * l * l));
    }
    let da = [0, 1, 2].map(|j| -dp[j] - db[j]);
    // Indexed [point][coordinate j] -> the residual's vector of partials.
    [dp, da, db]
}

fn check_line_at(p: Point3, a: Point3, b: Point3) {
    let [gp, ga, gb, _] = seed4([p, a, b, p]);
    let r = point_on_line(gp, ga, gb).unwrap();
    let want = line_partials(p, a, b);
    let d = b - a;
    let scale =
        (f64::hypot3((p - a).x, (p - a).y, (p - a).z) / f64::hypot3(d.x, d.y, d.z)).max(1.0);
    for (point, first) in [(0, 0), (1, 3), (2, 6)] {
        for j in 0..3 {
            let got = Vec3::new(r[0].d[first + j], r[1].d[first + j], r[2].d[first + j]);
            assert!(
                close(got, want[point][j], 64.0 * f64::EPSILON * scale),
                "{point} {j}: {got:?} {:?}",
                want[point][j]
            );
        }
    }
}

#[test]
fn line_derivatives_match_the_closed_form_at_random_points_and_offsets() {
    let mut rng = Rng::new(0x51);
    for _ in 0..500 {
        let (p, a, b) = (grid(&mut rng), grid(&mut rng), grid(&mut rng));
        check_line_at(p, a, b);
        // The #10608 case: everything 1e6 away. The differences are exact on the grid, so the
        // derivatives are the same to rounding (here, bit for bit).
        let [gp, ga, gb, _] = seed4([p, a, b, p]);
        let [hp, ha, hb, _] = seed4([shift(p, 1e6), shift(a, 1e6), shift(b, 1e6), p]);
        let (r0, r1) = (
            point_on_line(gp, ga, gb).unwrap(),
            point_on_line(hp, ha, hb).unwrap(),
        );
        assert_eq!(r0.map(|g| g.d), r1.map(|g| g.d));
        check_line_at(shift(p, 1e6), shift(a, 1e6), shift(b, 1e6));
    }
}

#[test]
fn plane_distance_and_angle_derivatives_match_their_closed_forms() {
    let mut rng = Rng::new(0x52);
    for _ in 0..500 {
        for off in [0.0, 1e6] {
            let (s, e, o) = (
                shift(grid(&mut rng), off),
                shift(grid(&mut rng), off),
                shift(grid(&mut rng), off),
            );
            let n = random_unit(&mut rng);
            let [gs, ge, go, _] = seed4([s, e, o, s]);
            let gn: Vec3<G> = lift_vec(n);
            // Distance: ∂/∂p = n, ∂/∂origin = -n.
            let dist = plane_distance(gs, go, gn).unwrap();
            assert_eq!((grad3(&dist, 0), grad3(&dist, 6)), (n, -n));
            // Angle: ∂θ/∂end = (n - (u·n) u) / (L |u × n|), ∂L/∂end = u.
            let (theta, len) = plane_angle(gs, ge, gn).unwrap();
            let run = e - s;
            let l = f64::hypot3(run.x, run.y, run.z);
            let u = run / l;
            let c = u.cross(n);
            let cos = f64::hypot3(c.x, c.y, c.z);
            let want = (n - u * u.dot(n)) / (l * cos);
            let tol = 64.0 * f64::EPSILON / (l * cos);
            assert!(
                close(grad3(&theta, 3), want, tol),
                "{:?} {want:?}",
                grad3(&theta, 3)
            );
            assert!(close(grad3(&theta, 0), -want, tol));
            assert!(
                close(grad3(&len, 3), u, 16.0 * f64::EPSILON)
                    && close(grad3(&len, 0), -u, 16.0 * f64::EPSILON)
            );
        }
    }
}

/// `f`'s partials over the twelve coordinates of `q` satisfy the identities every residual
/// of the circle holds: translation invariance (each axis' partials sum to zero), rotation
/// invariance (`sum (w × x_k)·∇_k f = 0`) and homogeneity of degree one
/// (`sum x_k·∇_k f = f`).
fn check_invariances(f: &G, q: [Point3; 4], tol: f64) {
    let grads = [0, 3, 6, 9].map(|k| grad3(f, k));
    let sum = grads.iter().fold(Vec3::default(), |s, &g| s + g);
    assert!(close(sum, Vec3::default(), tol), "translation: {sum:?}");
    for w in [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ] {
        let r: f64 = q
            .iter()
            .zip(&grads)
            .map(|(x, g)| w.cross(x.to_vec()).dot(*g))
            .sum();
        assert!(r.abs() <= tol * 100.0, "rotation about {w:?}: {r}");
    }
    let h: f64 = q.iter().zip(&grads).map(|(x, g)| x.to_vec().dot(*g)).sum();
    assert!(
        (h - f.v).abs() <= tol * 100.0,
        "homogeneity: {h} against {}",
        f.v
    );
}

#[test]
fn circle_derivatives_match_the_closed_form_in_the_point_and_the_invariances_in_the_rest() {
    let mut rng = Rng::new(0x53);
    for _ in 0..500 {
        let q = [
            grid(&mut rng),
            grid(&mut rng),
            grid(&mut rng),
            grid(&mut rng),
        ];
        let [gp, ga, gb, gc] = seed4(q);
        let [h, radial] = point_on_circle(gp, ga, gb, gc).unwrap();
        // In the point: ∂h/∂p = n, ∂radial/∂p = w / |w|, w the in-plane offset.
        let [p, a, b, c] = q;
        let o = circumcenter(a, b, c).unwrap();
        let n = unit((b - a).cross(c - a)).unwrap();
        let d = p - o;
        let w = d - n * d.dot(n);
        let w = w / f64::hypot3(w.x, w.y, w.z);
        let r = circumradius(a, b, c).unwrap();
        // The circle's conditioning: its radius against its points' spread.
        let scale = (r / 512.0).max(1.0);
        assert!(
            close(grad3(&h, 0), n, 1e-12 * scale),
            "{:?} {n:?}",
            grad3(&h, 0)
        );
        assert!(
            close(grad3(&radial, 0), w, 1e-12 * scale),
            "{:?} {w:?}",
            grad3(&radial, 0)
        );
        check_invariances(&h, q, 1e-9 * scale);
        check_invariances(&radial, q, 1e-9 * scale);
        let gr = circumradius(ga, gb, gc).unwrap();
        check_invariances(&gr, q, 1e-9 * scale);
        // At the 1e6 offset the derivatives agree with the origin's to the rounding of the
        // centre (1e6 eps, about 2e-10).
        let [hp, ha, hb, hc] = seed4(q.map(|x| shift(x, 1e6)));
        let [h1, r1] = point_on_circle(hp, ha, hb, hc).unwrap();
        for k in 0..12 {
            assert!(
                (h1.d[k] - h.d[k]).abs() <= 1e-6 * scale,
                "{k}: {} {}",
                h1.d[k],
                h.d[k]
            );
            assert!(
                (r1.d[k] - radial.d[k]).abs() <= 1e-6 * scale,
                "{k}: {} {}",
                r1.d[k],
                radial.d[k]
            );
        }
    }
}

// ---- Constructed solutions -----------------------------------------------------------

#[test]
fn residuals_vanish_on_constructed_solutions() {
    let mut rng = Rng::new(0x54);
    for _ in 0..500 {
        let (a, d) = (grid(&mut rng), Vec3::new(3.0, -2.0, 5.0) * 0.25);
        let b = a + d;
        // p = a + 4 d, exactly: the cross product is exactly zero.
        let p = a + d * 4.0;
        assert_eq!(point_on_line(p, a, b).unwrap(), [0.0; 3]);
        // A circle of radius r about o in a random plane; p on it.
        let o = grid(&mut rng);
        let z = random_unit(&mut rng);
        let frame = Frame::new(o, z, random_unit(&mut rng)).unwrap();
        let r = rng.next_f64() * 50.0 + 0.5;
        let [ca, cb, cc] = circle_points(&frame, Point2::new(0.0, 0.0), r, rng.next_f64() * TAU);
        let (s, c) = fmath::sin_cos(rng.next_f64() * TAU);
        let p = plane_point(&frame, Point2::new(r * c, r * s));
        let [h, radial] = point_on_circle(p, ca, cb, cc).unwrap();
        let tol = 1e-13 * (r + 1e3);
        assert!(h.abs() <= tol && radial.abs() <= tol, "{h} {radial}");
        let centre = circumcenter(ca, cb, cc).unwrap();
        assert!((centre - o).to_array().iter().all(|e| e.abs() <= tol));
        assert!((circumradius(ca, cb, cc).unwrap() - r).abs() <= tol);
        // On the plane: distance zero to rounding.
        assert!(plane_distance(p, o, *plane_normal(&frame)).unwrap().abs() <= tol);
        // A line at a known angle to the plane.
        let theta = rng.next_f64() * 1.5;
        let (st, ct) = fmath::sin_cos(theta);
        let len = rng.next_f64() * 20.0 + 1.0;
        let along = *frame.x() * (len * ct) + *frame.z() * (len * st);
        let (angle, l) = plane_angle(o, o + along, *frame.z()).unwrap();
        assert!(
            (angle - theta).abs() <= 1e-12 && (l - len).abs() <= 1e-12 * len,
            "{angle} {theta}"
        );
        let w = Weight::new(len).unwrap();
        let res = plane_angle_residual(o, o + along, *frame.z(), false, theta, w).unwrap();
        assert!(
            res[0].abs() <= 1e-11 * len && res[1] == 0.0 && res[2] == 0.0,
            "{res:?}"
        );
    }
    // At a right angle the direction form: zero exactly on an axis, and reversed below it.
    let w = Weight::new(2.0).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let (s, e) = (p3(1.0, 2.0, 3.0), p3(1.0, 2.0, 7.0));
    assert_eq!(
        plane_angle_residual(s, e, up, false, FRAC_PI_2, w).unwrap(),
        [0.0; 3]
    );
    assert_eq!(
        plane_angle_residual(e, s, up, true, FRAC_PI_2, w).unwrap(),
        [0.0; 3]
    );
    assert_eq!(
        plane_angle_residual(e, s, up, false, FRAC_PI_2, w).unwrap(),
        [0.0, 0.0, -4.0]
    );
    assert_eq!(90.0_f64.to_radians(), FRAC_PI_2);
}

// ---- One body, three rings -----------------------------------------------------------

/// Every residual of the library at `q` (a point and three curve points) and the unit
/// normal `n`, flattened.
fn all<T: Scalar>(q: [Point3<T>; 4], n: Vec3<T>) -> Vec<Result<Vec<T>, ResidualError>> {
    let [p, a, b, c] = q;
    let w = Weight::new(1.5).unwrap();
    vec![
        unit(b - a).map(|v| v.to_array().to_vec()),
        circumcenter(a, b, c).map(|o| o.to_array().to_vec()),
        circumradius(a, b, c).map(|r| vec![r]),
        point_on_line(p, a, b).map(|r| r.to_vec()),
        point_on_circle(p, a, b, c).map(|r| r.to_vec()),
        plane_distance(p, a, n).map(|r| vec![r]),
        plane_angle(a, b, n).map(|(x, y)| vec![x, y]),
        plane_angle_residual(a, b, n, false, 0.3, w).map(|r| r.to_vec()),
        plane_angle_residual(a, b, n, true, FRAC_PI_2, w).map(|r| r.to_vec()),
        point_on_curve(p, &CurveOperands::Circle { a, b, c }).map(|r| match r {
            OnCurve::Circle(r) => r.to_vec(),
            OnCurve::Line(r) => r.to_vec(),
        }),
    ]
}

fn ivl_points(q: [Point3; 4], half: f64) -> [Point3<Ivl>; 4] {
    q.map(|p| {
        p.map(|x| {
            if half == 0.0 {
                Ivl::from(x)
            } else {
                Ivl::new(x - half, x + half)
            }
        })
    })
}

#[test]
fn one_body_gives_the_f64_value_as_grad_value_and_inside_the_interval() {
    let mut rng = Rng::new(0x55);
    for round in 0..400 {
        let off = if round % 2 == 0 { 0.0 } else { 1e6 };
        let q = [0; 4].map(|_| shift(grid(&mut rng), off));
        let n = random_unit(&mut rng);
        let f = all(q, n);
        let g = all(seed4(q), lift_vec::<G>(n));
        let i = all(ivl_points(q, 0.0), lift_vec::<Ivl>(n));
        for ((f, g), i) in f.iter().zip(&g).zip(&i) {
            match (f, g, i) {
                (Ok(f), Ok(g), Ok(i)) => {
                    for ((x, y), z) in f.iter().zip(g).zip(i) {
                        assert_eq!(x.to_bits(), y.v.to_bits());
                        assert!(z.lo <= *x && *x <= z.hi, "{x} outside {z:?}");
                    }
                }
                (Err(f), Err(g), Err(i)) => assert!(f == g && f == i),
                other => panic!("the rings disagree: {other:?}"),
            }
        }
        // A box about the points holds the f64 residual at points inside it.
        let half = 1e-7;
        let boxed = all(ivl_points(q, half), lift_vec::<Ivl>(n));
        for _ in 0..4 {
            let inner = q.map(|p| p.map(|x| x + half * rng.next_signed_unit()));
            for (fv, bv) in all(inner, n).iter().zip(&boxed) {
                if let (Ok(fv), Ok(bv)) = (fv, bv) {
                    for (x, z) in fv.iter().zip(bv) {
                        assert!(z.lo <= *x && *x <= z.hi, "{x} outside {z:?}");
                    }
                }
            }
        }
    }
}

// ---- Degeneracy, typed --------------------------------------------------------------

#[test]
fn coincident_and_collinear_operands_are_degenerate_never_nan() {
    let (a, p) = (p3(1.0, 2.0, 3.0), p3(4.0, 5.0, 6.0));
    let line = Err(ResidualError::Degenerate(Degenerate::CoincidentLinePoints));
    assert_eq!(point_on_line(p, a, a), line);
    assert_eq!(
        point_on_line(lift::<G>(p), lift(a), lift(a)).map(|r| r.map(|g| g.v)),
        line
    );
    assert_eq!(
        point_on_line(lift::<Ivl>(p), lift(a), lift(a)).map(|r| r.map(|g| g.lo)),
        line
    );
    // Collinear points, exactly, including ones no float formula sees as collinear: three
    // points of one line at large, non-round coordinates.
    let d = Vec3::new(0.1, 0.7, -0.3);
    let base = p3(123456.789, -9876.54321, 0.5);
    let cases = [
        (a, p3(2.0, 4.0, 6.0), p3(3.0, 6.0, 9.0)),
        (a, a, p),
        (a, a, a),
        (base, base + d * 2.0, base + d * 8.0),
    ];
    for (x, y, z) in cases {
        let exact = scx_num::predicates::orient2d(
            Point2::new(x.x, x.y),
            Point2::new(y.x, y.y),
            Point2::new(z.x, z.y),
        ) == core::cmp::Ordering::Equal
            && scx_num::predicates::orient2d(
                Point2::new(x.y, x.z),
                Point2::new(y.y, y.z),
                Point2::new(z.y, z.z),
            ) == core::cmp::Ordering::Equal
            && scx_num::predicates::orient2d(
                Point2::new(x.z, x.x),
                Point2::new(y.z, y.x),
                Point2::new(z.z, z.x),
            ) == core::cmp::Ordering::Equal;
        if !exact {
            // `base + d k` rounds off the line: then it is a circle, and never NaN.
            for r in point_on_circle(p, x, y, z).into_iter().flatten() {
                assert!(!r.is_nan());
            }
            continue;
        }
        assert_eq!(
            circumcenter(x, y, z),
            err(Degenerate::CollinearCirclePoints)
        );
        assert_eq!(
            circumradius(x, y, z),
            err(Degenerate::CollinearCirclePoints)
        );
        assert_eq!(
            point_on_circle(p, x, y, z),
            err(Degenerate::CollinearCirclePoints)
        );
        let gd = point_on_circle(lift::<G>(p), lift(x), lift(y), lift(z));
        assert_eq!(
            gd.map(|r| r.map(|g| g.v)),
            err(Degenerate::CollinearCirclePoints)
        );
        let curve = CurveOperands::Circle { a: x, b: y, c: z };
        assert_eq!(
            point_on_curve(p, &curve),
            err(Degenerate::CollinearCirclePoints)
        );
    }
    // One ulp off the line is a circle: never degenerate, never NaN (finite or refused as
    // unrepresentable).
    let off = p3(3.0, 6.0, f64::from_bits(9.0_f64.to_bits() + 1));
    match circumradius(a, p3(2.0, 4.0, 6.0), off) {
        Ok(r) => assert!(r.is_finite() && r > 1e10),
        Err(e) => assert_eq!(e, ResidualError::Unrepresentable),
    }
    // A box holding collinear points is a sound enclosure, not an error.
    let boxed = |p: Point3| p.map(|x| Ivl::new(x - 1e-3, x + 1e-3));
    let r = circumradius(boxed(a), boxed(p3(2.0, 4.0, 6.0)), boxed(p3(3.0, 6.0, 9.0))).unwrap();
    assert!(r.hi == f64::INFINITY);
    // Zero vectors and runs.
    assert_eq!(unit(Vec3::new(0.0, -0.0, 0.0)), err(Degenerate::ZeroVector));
    assert_eq!(
        plane_angle(a, a, Vec3::new(0.0, 0.0, 1.0)),
        err(Degenerate::ZeroVector)
    );
    assert_eq!(Weight::new(0.0), err(Degenerate::ZeroVector));
    assert_eq!(Weight::new(f64::NAN), Err(ResidualError::Unrepresentable));
    assert_eq!(
        Weight::mean(Weight::new(4.0).unwrap(), Weight::new(9.0).unwrap()).get(),
        6.0
    );
    // Tiny but non-zero vectors are unit vectors: no 1e-12 floor.
    let u = unit(Vec3::new(3e-300, 4e-300, 0.0)).unwrap();
    assert!((u.x - 0.6).abs() < 1e-15 && (u.y - 0.8).abs() < 1e-15);
    assert_eq!(
        point_on_line(
            p3(0.0, 1e-300, 0.0),
            p3(0.0, 0.0, 0.0),
            p3(1e-300, 0.0, 0.0)
        )
        .unwrap(),
        [0.0, 0.0, -1e-300]
    );
    // Out-of-range angles.
    let w = Weight::new(1.0).unwrap();
    for v in [-0.1, 1.6, f64::NAN] {
        assert_eq!(
            plane_angle_residual(a, p, Vec3::new(0.0, 0.0, 1.0), false, v, w),
            Err(ResidualError::AngleOutOfRange)
        );
    }
}

#[test]
fn derivative_degeneracies_are_typed_in_grad_and_absent_in_f64() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let (s, e) = (p3(1.0, 2.0, 3.0), p3(1.0, 2.0, -4.0));
    // A run along the normal: f64 has the angle -pi/2; Grad has no derivative there.
    let (angle, _) = plane_angle(s, e, up).unwrap();
    assert_eq!(angle, -FRAC_PI_2);
    let [gs, ge, ..] = seed4([s, e, s, s]);
    assert_eq!(
        plane_angle(gs, ge, lift_vec(up)).map(|(a, _)| a.v),
        err(Degenerate::RunAlongNormal)
    );
    let w = Weight::new(7.0).unwrap();
    assert_eq!(
        plane_angle_residual(gs, ge, lift_vec(up), false, 1.0, w).map(|r| r[0].v),
        err(Degenerate::RunAlongNormal)
    );
    // At pi/2 the direction form is smooth there.
    let r = plane_angle_residual(gs, ge, lift_vec(up), true, FRAC_PI_2, w).unwrap();
    assert!(r.iter().all(|g| g.representable()));
    // A point on the circle's axis.
    let ring = [p3(5.0, 0.0, 0.0), p3(0.0, 5.0, 0.0), p3(-5.0, 0.0, 0.0)];
    let p = p3(0.0, 0.0, 2.0);
    assert_eq!(
        point_on_circle(p, ring[0], ring[1], ring[2]).unwrap(),
        [2.0, -5.0]
    );
    let [gp, ga, gb, gc] = seed4([p, ring[0], ring[1], ring[2]]);
    assert_eq!(
        point_on_circle(gp, ga, gb, gc).map(|r| r[0].v),
        Err(ResidualError::Degenerate(Degenerate::PointOnCircleAxis))
    );
}

#[test]
fn reversal_is_exact_on_points_and_decided_or_open_on_ranges() {
    let n = Vec3::new(0.0, 0.6, 0.8);
    let s = p3(0.0, 0.0, 0.0);
    assert_eq!(plane_reversed(s, p3(1.0, 1.0, 1.0), n), Some(false));
    assert_eq!(plane_reversed(s, p3(1.0, -1.0, -1.0), n), Some(true));
    // Square to the normal exactly (0.8 (0.6) - 0.6 (0.8) is zero in the doubles' values):
    // not reversed. And 4 (0.6) - 3 (0.8) is -2^-52 in those values: reversed, where the
    // pin's 1e-9 band said square; as is a run of 1e-12 against the normal.
    assert_eq!(plane_reversed(s, p3(1.0, 0.8, -0.6), n), Some(false));
    assert_eq!(plane_reversed(s, p3(1.0, 4.0, -3.0), n), Some(true));
    assert_eq!(plane_reversed(s, p3(0.0, -1e-12, 0.0), n), Some(true));
    let b = |p: Point3, h: f64| p.map(|x| Ivl::new(x - h, x + h));
    let ni = lift_vec::<Ivl>(n);
    assert_eq!(
        plane_reversed(b(s, 0.1), b(p3(0.0, 5.0, 5.0), 0.1), ni),
        Some(false)
    );
    assert_eq!(
        plane_reversed(b(s, 0.1), b(p3(0.0, -5.0, -5.0), 0.1), ni),
        Some(true)
    );
    assert_eq!(
        plane_reversed(b(s, 0.1), b(p3(1.0, 0.0, 0.0), 0.1), ni),
        None
    );
}

// ---- The pin's tests, as truths -------------------------------------------------------

/// Pin `eval/tests.rs` `attachment_residuals_keep_derivatives_of_the_point_and_the_moving_curve`:
/// radius five in XY, a point at (8, 0, 3) three above the plane and three beyond the circle;
/// moving the circle alone reverses the point's gradient.
#[test]
fn attachment_residuals_keep_derivatives_of_the_point_and_the_moving_curve() {
    type D = Grad<5>;
    let p = Point3::new(D::var::<0>(8.0), D::var::<1>(0.0), D::var::<2>(3.0));
    let circle = |x: f64, y: f64| {
        Point3::new(
            D::constant(x) + D::var::<3>(0.0),
            D::constant(y),
            D::var::<4>(0.0),
        )
    };
    let [height, radial] =
        point_on_circle(p, circle(5.0, 0.0), circle(0.0, 5.0), circle(-5.0, 0.0)).unwrap();
    assert_eq!((height.v, radial.v), (3.0, 3.0));
    assert_eq!(height.d, [0.0, 0.0, 1.0, 0.0, -1.0]);
    assert_eq!(radial.d, [1.0, 0.0, 0.0, -1.0, 0.0]);
    let line = point_on_line(p, lift(p3(0.0, 0.0, 0.0)), lift(p3(10.0, 0.0, 0.0))).unwrap();
    assert_eq!(line.map(|v| v.v), [0.0, 3.0, 0.0]);
    assert_eq!((line[1].d[2], line[2].d[1]), (1.0, -1.0));
}

/// Pin `eval/tests.rs` `plane_measurements_and_circle_operands_have_closed_form_values`.
#[test]
fn plane_measurements_and_circle_operands_have_closed_form_values() {
    type D = Grad<1>;
    let origin = lift::<D>(p3(0.0, 0.0, 5.0));
    let normal = lift_vec::<D>(Vec3::new(0.0, 0.0, 1.0));
    let point = Point3::new(D::constant(4.0), D::constant(0.0), D::var::<0>(2.0));
    let d = plane_distance(point, origin, normal).unwrap();
    assert_eq!((d.v, d.d[0]), (-3.0, 1.0));
    let end = Point3::new(D::constant(4.0), D::constant(0.0), D::var::<0>(3.0));
    let (angle, length) = plane_angle(lift(p3(0.0, 0.0, 0.0)), end, normal).unwrap();
    assert_eq!(angle.v, fmath::atan2(3.0, 4.0));
    assert!((angle.d[0] - 4.0 / 25.0).abs() <= 2.0 * f64::EPSILON * 0.16);
    assert_eq!(length.v, 5.0);
    let frame = Frame::new(
        p3(1.0, 2.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    assert_eq!(
        plane_point(&frame, Point2::new(2.0, 4.0)),
        p3(3.0, 6.0, 3.0)
    );
    assert_eq!(*plane_normal(&frame), Vec3::new(0.0, 0.0, 1.0));
    let pts = arc_circle_points(&frame, Point2::new(0.0, 0.0), Point2::new(5.0, 0.0));
    assert_eq!(pts[0], p3(6.0, 2.0, 3.0));
    for q in pts {
        assert!(((q.x - 1.0) * (q.x - 1.0) + (q.y - 2.0) * (q.y - 2.0) - 25.0).abs() < 1e-12);
        assert_eq!(q.z, 3.0);
    }
    let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
    let reach = Length::from_mm(1000.0);
    // The pin's other frame: y flipped, so the normal faces the other way; still one plane.
    let other = Frame::new(
        p3(100.0, 200.0, 3.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    assert!(same_plane(&frame, &other, res, reach));
    let other = Frame::new(
        p3(100.0, 200.0, 4.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    assert!(!same_plane(&frame, &other, res, reach));
    // A tilt of 1e-10 rad parts the planes by 1e-7 across a metre (one plane at 1e-6) and by
    // 1e-5 across a hundred metres (two): the reach decides, not a fixed cross-product bound.
    let tilted = Frame::new(
        p3(1.0, 2.0, 3.0),
        Vec3::new(1e-10, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    assert!(same_plane(&frame, &tilted, res, Length::from_mm(1000.0)));
    assert!(!same_plane(&frame, &tilted, res, Length::from_mm(1e5)));
}
