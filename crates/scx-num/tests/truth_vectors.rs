// Written for solidcorex. Apache-2.0.
//! Truth tests for vectors, frames, transforms, projections and the small certified and
//! sizing helpers around them (research 83, TV2).
//!
//! Every expected value here comes from mathematics, never from the pin's output:
//! identities (Lagrange, Rodrigues, the triple product), closed forms (a circle through
//! integer points on a known circle, a rotation by a known angle), exact integer arithmetic
//! (`i128`) on integer inputs, invariants (a frame is orthonormal and right-handed, a
//! projection is idempotent and lands on its plane, a rigid map keeps distances, a map
//! followed by its inverse is the identity, a mirror twice is the identity), and the
//! definitions the documentation states (the unit roundoff, `gamma_n`, a byte limit). Inputs
//! come from a fixed-seed SplitMix64, so every run draws the same cases.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::needless_range_loop,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::assertions_on_constants,
    // The oracles use the platform's `sin`, `cos`, `hypot`, `atan2` and `powi`. Every
    // comparison with them carries a tolerance far above their last-bit differences between
    // platforms (this test file is not run on wasm), so none is a pin of bits.
    clippy::disallowed_methods
)]

use scx_num::certified::{self, Verdict};
use scx_num::domain::{Clamp, ParamDomain};
use scx_num::frame::Frame;
use scx_num::limits;
use scx_num::math::{self, Affine, ArcRefusal};
use scx_num::matrix::Matrix;
use scx_num::small_matrix::mult_4x4;
use scx_num::transform::Transform;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Alignment, Axis, Point3, Vec3};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// SplitMix64 (Steele, Lea and Flood 2014).
struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// An integer in `[-k, k]`.
    fn int(&mut self, k: i64) -> i64 {
        (self.next_u64() % (2 * k as u64 + 1)) as i64 - k
    }
    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
        lo + (hi - lo) * u
    }
    fn ivec(&mut self, k: i64) -> [i64; 3] {
        [self.int(k), self.int(k), self.int(k)]
    }
    /// An integer vector that is not zero.
    fn nonzero(&mut self, k: i64) -> [i64; 3] {
        loop {
            let a = self.ivec(k);
            if a != [0; 3] {
                return a;
            }
        }
    }
}

const CASES: usize = 400;

fn v(a: [i64; 3]) -> Vec3 {
    Vec3::new(a[0] as f64, a[1] as f64, a[2] as f64)
}
fn pt(a: [i64; 3]) -> Point3 {
    v(a).to_point()
}
fn wide(a: [i64; 3]) -> [i128; 3] {
    a.map(i128::from)
}
fn dot_i(a: [i128; 3], b: [i128; 3]) -> i128 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross_i(a: [i128; 3], b: [i128; 3]) -> [i128; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}
fn vnear(a: Vec3, b: Vec3, tol: f64) -> bool {
    near(a.x, b.x, tol) && near(a.y, b.y, tol) && near(a.z, b.z, tol)
}
fn pnear(a: Point3, b: Point3, tol: f64) -> bool {
    vnear(a.to_vec(), b.to_vec(), tol)
}
/// The vector at `angle` in the xy plane, `len` long.
fn polar(len: f64, angle: f64) -> Vec3 {
    Vec3::new(len * angle.cos(), len * angle.sin(), 0.0)
}
/// An angle folded into `(-pi, pi]`.
fn fold(a: f64) -> f64 {
    let mut a = a % TAU;
    if a > PI {
        a -= TAU;
    }
    if a <= -PI {
        a += TAU;
    }
    a
}
fn rotation(axis: [i64; 3], angle: f64, about: [i64; 3]) -> Affine {
    Affine::rotation(pt(about), v(axis), angle).unwrap()
}

// ------------------------------------------------------------------------------------------
// Vectors

/// `normal_in_plane` is `(a x v) x a`, which by the Lagrange identity is `|a|^2 v - (a.v) a`:
/// square to `a`, square to `a x v`, in the plane of `a` and `v`. Integer inputs, exact.
#[test]
fn normal_in_plane_is_the_lagrange_vector() {
    let mut r = Rng(11);
    for _ in 0..CASES {
        let (a, b) = (r.ivec(100), r.ivec(100));
        let (aw, bw) = (wide(a), wide(b));
        let n = v(a).normal_in_plane(v(b));
        let aa = dot_i(aw, aw);
        let ab = dot_i(aw, bw);
        let expect = [0, 1, 2].map(|i| (aa * bw[i] - ab * aw[i]) as f64);
        assert_eq!(n.to_array(), expect, "a={a:?} v={b:?}");
        // Square to a and to the plane's own normal; its dot with v is |a x v|^2 >= 0.
        let nw = [0, 1, 2].map(|i| aa * bw[i] - ab * aw[i]);
        assert_eq!(dot_i(nw, aw), 0);
        assert_eq!(dot_i(nw, cross_i(aw, bw)), 0);
        let c = cross_i(aw, bw);
        assert_eq!(dot_i(nw, bw), dot_i(c, c));
    }
    // A degenerate plane (a along v) has no normal: the zero vector.
    assert_eq!(
        Vec3::new(1.0, 2.0, 3.0).normal_in_plane(Vec3::new(2.0, 4.0, 6.0)),
        Vec3::ZERO
    );
    assert_eq!(Vec3::ZERO.normal_in_plane(Vec3::X), Vec3::ZERO);
}

/// Cross product identities on integers: orthogonal to both factors, antisymmetric, the
/// Lagrange identity `|a x b|^2 = |a|^2 |b|^2 - (a.b)^2`, the triple product's cyclic
/// symmetry, and `derivative_of_cross_product` as the product rule.
#[test]
fn cross_product_identities() {
    let mut r = Rng(12);
    for _ in 0..CASES {
        let (a, b, c) = (r.ivec(60), r.ivec(60), r.ivec(60));
        let (a2, b2, c2) = (wide(a), wide(b), wide(c));
        let x = v(a).cross(v(b));
        let xi = cross_i(a2, b2);
        assert_eq!(x.to_array(), xi.map(|e| e as f64));
        assert_eq!(dot_i(xi, a2), 0);
        assert_eq!(dot_i(xi, b2), 0);
        assert_eq!(v(b).cross(v(a)), -x);
        assert_eq!(
            dot_i(xi, xi),
            dot_i(a2, a2) * dot_i(b2, b2) - dot_i(a2, b2) * dot_i(a2, b2)
        );
        let t = v(a).triple_product(v(b), v(c));
        assert_eq!(t, dot_i(a2, cross_i(b2, c2)) as f64);
        assert_eq!(t, v(b).triple_product(v(c), v(a)));
        assert_eq!(t, -v(a).triple_product(v(c), v(b)));
        // d/dt (a x b) = a' x b + a x b'.
        let (da, db) = (r.ivec(60), r.ivec(60));
        let want = cross_i(wide(da), b2);
        let want2 = cross_i(a2, wide(db));
        let got = v(a).derivative_of_cross_product(v(b), v(da), v(db));
        assert_eq!(
            got.to_array(),
            [0, 1, 2].map(|i| (want[i] + want2[i]) as f64)
        );
    }
}

/// A set of unit normals, each exact or within a rounding of unit.
fn unit_normals() -> Vec<Vec3> {
    let mut out = vec![Vec3::X, Vec3::Y, Vec3::Z, -Vec3::Z];
    for a in [[3, 4, 0], [0, -3, 4], [1, 2, 2], [2, -6, 3], [1, 1, 1]] {
        out.push(v(a).normalized().unwrap().as_vec());
    }
    out
}

/// A vector projected onto a plane is square to the normal, is what is left after taking the
/// part along the normal off (Pythagoras), and projecting again changes nothing. A point
/// projected lands on the plane, moves along the normal by exactly its signed distance, and
/// a point already on the plane stays. An axis normal is exact.
#[test]
fn projection_onto_a_plane_is_idempotent_and_square() {
    let mut r = Rng(13);
    for n in unit_normals() {
        for _ in 0..50 {
            let a = v(r.ivec(50));
            let q = pt(r.ivec(50));
            let p = pt(r.ivec(50));
            // Vectors.
            let pr = a.project_to_plane(n);
            assert!(pr.dot(n).abs() <= 1e-12, "{n:?} {a:?}");
            assert!(vnear(pr.project_to_plane(n), pr, 1e-12));
            assert!(near(
                a.length_squared(),
                pr.length_squared() + a.dot(n).powi(2),
                1e-9
            ));
            assert!(a.cross(n).length() >= 0.0 && (a - pr).cross(n).length() <= 1e-11);
            // Points.
            let pp = p.project_point_to_plane(q, n);
            assert!((pp - q).dot(n).abs() <= 1e-11);
            let signed = (p - q).dot(n);
            assert!(pnear(pp, p - n * signed, 1e-11));
            assert!(near(p.distance(pp), signed.abs(), 1e-11));
            assert!(pnear(pp.project_point_to_plane(q, n), pp, 1e-11));
            assert!(pnear(q.project_point_to_plane(q, n), q, 1e-12));
        }
    }
    // An axis normal drops the coordinate exactly.
    assert_eq!(
        Vec3::new(3.0, -4.0, 5.0)
            .project_to_plane(Vec3::Z)
            .to_array(),
        [3.0, -4.0, 0.0]
    );
    assert_eq!(
        pt([3, -4, 5])
            .project_point_to_plane(pt([9, 9, 2]), Vec3::Z)
            .to_array(),
        [3.0, -4.0, 2.0]
    );
}

/// The perspective projection of a point from an eye onto a plane: it lies on the plane, on
/// the line from the eye through the point, and for the plane `z = 2` seen from `(1, 2, 10)`
/// the point `(3, 5, 4)` goes to `(11/3, 6, 2)`. The vector form is the difference of the
/// projections of its two ends.
#[test]
fn perspective_projection_lies_on_the_plane_along_the_ray() {
    let eye = Point3::new(1.0, 2.0, 10.0);
    let q = Point3::new(0.0, 0.0, 2.0);
    let got = Point3::new(3.0, 5.0, 4.0).perspective_project_point_to_plane(q, Vec3::Z, eye);
    assert!(pnear(got, Point3::new(11.0 / 3.0, 6.0, 2.0), 1e-14));
    let mut r = Rng(14);
    for n in unit_normals() {
        for _ in 0..40 {
            let plane = pt(r.ivec(20));
            let eye = pt(r.ivec(20));
            let base = pt(r.ivec(20));
            let w = v(r.ivec(20));
            let (a, b) = (base, base + w);
            // Both ends and the eye must see the plane: not parallel to it.
            if (a - eye).dot(n).abs() < 0.5 || (b - eye).dot(n).abs() < 0.5 {
                continue;
            }
            let pa = a.perspective_project_point_to_plane(plane, n, eye);
            assert!((pa - plane).dot(n).abs() <= 1e-9);
            assert!((pa - eye).cross(a - eye).length() <= 1e-8);
            let pb = b.perspective_project_point_to_plane(plane, n, eye);
            let pw = w.perspective_project_to_plane(base, plane, n, eye);
            assert!(vnear(pw, pb - pa, 1e-8), "{pw:?} {:?}", pb - pa);
        }
    }
}

/// Rotation about an axis (Rodrigues): the length and the part along the axis are kept, the
/// turn adds, a full turn and a zero turn are the identity, a quarter turn about Z takes X
/// to Y, and a vector along the axis does not move. The axis need not be unit.
#[test]
fn rotation_about_an_axis_is_rodrigues() {
    assert!(vnear(
        Vec3::X.rotate_vec_about_axis(Vec3::new(0.0, 0.0, 7.0), FRAC_PI_2),
        Vec3::Y,
        1e-15
    ));
    assert!(vnear(
        Vec3::Y.rotate_vec_about_axis(Vec3::Z, FRAC_PI_2),
        -Vec3::X,
        1e-15
    ));
    let mut r = Rng(15);
    for _ in 0..CASES {
        let (axis, a) = (v(r.nonzero(9)), v(r.ivec(30)));
        let (t, u) = (r.uniform(-7.0, 7.0), r.uniform(-7.0, 7.0));
        let k = axis.normalized().unwrap().as_vec();
        let ra = a.rotate_vec_about_axis(axis, t);
        let tol = 1e-12;
        assert!(near(ra.length(), a.length(), tol));
        assert!(near(ra.dot(k), a.dot(k), tol));
        // The turn about the axis adds: R(u) R(t) = R(t + u), R(-t) undoes R(t).
        assert!(vnear(
            ra.rotate_vec_about_axis(axis, u),
            a.rotate_vec_about_axis(axis, t + u),
            tol
        ));
        assert!(vnear(ra.rotate_vec_about_axis(axis, -t), a, tol));
        assert!(vnear(a.rotate_vec_about_axis(axis, TAU), a, tol));
        // The angle between the two perpendicular parts is the turn (right-handed).
        let (pa, pr) = (a.project_to_plane(k), ra.project_to_plane(k));
        if pa.length() > 1e-3 {
            let cos = pa.dot(pr);
            let sin = k.dot(pa.cross(pr));
            assert!(near(cos, pa.length_squared() * t.cos(), 1e-9));
            assert!(near(sin, pa.length_squared() * t.sin(), 1e-9));
        }
        // Along the axis: fixed.
        assert!(vnear(
            (k * 3.0).rotate_vec_about_axis(axis, t),
            k * 3.0,
            tol
        ));
    }
}

/// `solve_two_linear_equations` solves `x t + y u = z` for two rows: built from a chosen
/// `(t, u)` and integer coefficients, it returns that pair and the residuals vanish; two
/// parallel rows have no solution.
#[test]
fn two_linear_equations_have_the_chosen_solution() {
    let mut r = Rng(16);
    let mut solved = 0;
    for _ in 0..CASES {
        let (t, u) = (r.int(40) as f64, r.int(40) as f64);
        let (a, b, c, d) = (
            r.int(9) as f64,
            r.int(9) as f64,
            r.int(9) as f64,
            r.int(9) as f64,
        );
        let (r1, r2) = (
            Vec3::new(a, b, a * t + b * u),
            Vec3::new(c, d, c * t + d * u),
        );
        let det = a * d - b * c;
        let got = r1.solve_two_linear_equations(r2);
        if det == 0.0 {
            assert!(got.is_err(), "{r1:?} {r2:?}");
            continue;
        }
        let s = got.unwrap();
        assert!(
            near(s.x, t, 1e-9) && near(s.y, u, 1e-9),
            "{r1:?} {r2:?} -> {s:?}"
        );
        assert!(near(a * s.x + b * s.y, r1.z, 1e-8) && near(c * s.x + d * s.y, r2.z, 1e-8));
        solved += 1;
    }
    assert!(solved > CASES / 2);
    assert!(
        Vec3::new(1.0, 2.0, 3.0)
            .solve_two_linear_equations(Vec3::new(2.0, 4.0, 7.0))
            .is_err()
    );
}

/// Parallel, perpendicular and alignment from constructed angles: `b` is `a` turned by `d`
/// in a plane (then both carried by one rigid turn), so the angle is `d` and the tests read
/// against the tolerance by construction. Zero vectors are parallel and perpendicular to
/// nothing. `with_sense_of` gives the direction of `self` on the side of `like`.
#[test]
fn parallel_perpendicular_and_alignment_follow_the_constructed_angle() {
    let tol = 1e-3;
    let mut r = Rng(17);
    for _ in 0..CASES {
        let rot = rotation(r.nonzero(5), r.uniform(-3.0, 3.0), r.ivec(5));
        let (la, lb) = (r.uniform(0.5, 50.0), r.uniform(0.5, 50.0));
        let a = rot.apply_vec(polar(la, 0.0));
        let near_same = |d: f64| rot.apply_vec(polar(lb, d));
        // Same sense, off by half the tolerance and by twice it.
        assert_eq!(a.alignment(near_same(0.5 * tol), tol), Alignment::Same);
        assert_eq!(a.alignment(near_same(-0.5 * tol), tol), Alignment::Same);
        assert_eq!(a.alignment(near_same(2.0 * tol), tol), Alignment::Neither);
        assert!(a.is_parallel_to(near_same(0.5 * tol), tol));
        assert!(!a.is_parallel_to(near_same(2.0 * tol), tol));
        // Opposite sense.
        assert_eq!(
            a.alignment(near_same(PI + 0.5 * tol), tol),
            Alignment::Opposite
        );
        assert_eq!(
            a.alignment(near_same(PI - 2.0 * tol), tol),
            Alignment::Neither
        );
        assert!(a.is_parallel_to(near_same(PI - 0.5 * tol), tol));
        // Perpendicular.
        let perp = |d: f64| rot.apply_vec(polar(lb, FRAC_PI_2 + d));
        assert!(a.is_perpendicular_to(perp(0.0), tol));
        assert!(a.is_perpendicular_to(perp(0.5 * tol), tol));
        assert!(a.is_perpendicular_to(perp(-0.5 * tol), tol));
        assert!(!a.is_perpendicular_to(perp(2.0 * tol), tol));
        assert!(!a.is_perpendicular_to(near_same(0.0), tol));
        // The sense: `a` taken to the side of `like`.
        let like = near_same(0.25);
        assert!(a.with_sense_of(like).unwrap().dot(like) > 0.0);
        assert!((-a).with_sense_of(like).unwrap() == a);
        assert!(a.with_sense_of(Vec3::ZERO).is_none());
    }
    assert_eq!(Vec3::ZERO.alignment(Vec3::X, 1.0), Alignment::Neither);
    assert!(!Vec3::ZERO.is_parallel_to(Vec3::ZERO, 1.0));
    assert!(!Vec3::ZERO.is_perpendicular_to(Vec3::X, 4.0));
    assert!(!Vec3::X.is_perpendicular_to(Vec3::ZERO, 4.0));
}

/// The angles between constructed directions: `angle_between` is the turn between them in
/// `[0, pi]` at every size (the near-zero and near-pi cases too), scale-free and symmetric;
/// `ccw_angle_between` about Z and `signed_unit_angle` give the turn folded into `(-pi, pi]`
/// and change sign when the ends swap; `square_turn` is the turn that makes the rotated normal
/// square to the line; and the 2D versions give the turn in `[0, 2 pi)`.
#[test]
fn angles_between_constructed_directions() {
    let mut grid = vec![
        1e-9,
        1e-6,
        1e-3,
        0.1,
        0.5,
        1.0,
        FRAC_PI_2,
        2.0,
        3.0,
        PI - 1e-3,
        PI - 1e-6,
        PI - 1e-9,
    ];
    grid.extend((1..12).map(|k| k as f64 * 0.27));
    for &t in &grid {
        let (a, b) = (polar(2.5, 0.0), polar(0.125, t));
        let tol = 4e-16 * PI + 1e-12 * t.min(PI - t);
        assert!(near(a.angle_between(b).unwrap(), t, tol), "{t}");
        assert!(near(b.angle_between(a).unwrap(), t, tol));
        assert!(near(
            Vec2::new(2.5, 0.0)
                .angle_between(Vec2::new(0.125 * t.cos(), 0.125 * t.sin()))
                .unwrap(),
            t,
            tol
        ));
    }
    assert_eq!(Vec3::X.angle_between(Vec3::Y).unwrap(), FRAC_PI_2);
    assert_eq!(Vec3::X.angle_between(Vec3::X * 3.0).unwrap(), 0.0);
    assert!(Vec3::ZERO.angle_between(Vec3::X).is_err());
    assert!(
        Vec2::new(0.0, 0.0)
            .angle_between(Vec2::new(1.0, 0.0))
            .is_err()
    );

    // Turns about Z: the angle of `end` from `start`, folded.
    let mut r = Rng(18);
    for _ in 0..CASES {
        let (s, e) = (r.uniform(-PI, PI), r.uniform(-PI, PI));
        let (a, b) = (polar(r.uniform(0.5, 4.0), s), polar(r.uniform(0.5, 4.0), e));
        let want = fold(e - s);
        // A half turn is either sign: skip the neighbourhood of pi.
        if (want.abs() - PI).abs() < 1e-6 {
            continue;
        }
        let got = Vec3::Z.ccw_angle_between(a, b).unwrap();
        assert!(near(got, want, 1e-12), "{s} {e} {got} {want}");
        let back = Vec3::Z.ccw_angle_between(b, a).unwrap();
        assert!(near(back, -want, 1e-12));
        let (ua, ub) = (
            a.normalized().unwrap().as_vec(),
            b.normalized().unwrap().as_vec(),
        );
        assert!(near(
            Vec3::Z.signed_unit_angle(ua, ub).unwrap(),
            want,
            1e-12
        ));
        // Vec2: counter-clockwise from `start` to `end` in [0, 2 pi).
        let (a2, b2) = (Vec2::new(a.x, a.y), Vec2::new(b.x, b.y));
        let ccw = a2.ccw_angle_between(b2).unwrap();
        let want2 = if want < 0.0 { want + TAU } else { want };
        assert!(
            near(ccw, want2, 1e-11) || near(ccw, want2 - TAU, 1e-11),
            "{ccw} {want2}"
        );
    }
    // The half turn is +pi for a flat triple product.
    assert!(near(
        Vec3::Z.signed_unit_angle(Vec3::X, -Vec3::X).unwrap(),
        PI,
        0.0
    ));
    // A direction not square to the normal is refused.
    assert!(Vec3::Z.signed_unit_angle(Vec3::X, Vec3::Z).is_err());
    assert!(Vec3::Z.ccw_angle_between(Vec3::Z, Vec3::X).unwrap() == 0.0);

    // square_turn about Z: the turn that makes the rotated `normal` square to `line`, in
    // (-pi/2, pi/2].
    for k in 0..40 {
        let phi = -PI + 0.157 * k as f64;
        let normal = Vec3::X;
        let line = polar(1.7, phi);
        let turn = Vec3::Z.square_turn(normal, line).unwrap();
        assert!(
            turn > -FRAC_PI_2 - 1e-12 && turn <= FRAC_PI_2 + 1e-12,
            "{turn}"
        );
        let turned = normal.rotate_vec_about_axis(Vec3::Z, turn);
        assert!(turned.dot(line).abs() <= 1e-12, "{phi} {turn}");
    }
    assert!(Vec3::Z.square_turn(Vec3::Z, Vec3::X).is_err());
    assert!(Vec3::Z.square_turn(Vec3::X, Vec3::Z).is_err());
}

/// A direction is in the sector swept counter-clockwise from `bound1` (through `binormal1`) to
/// `bound2` exactly when its angle from `bound1`, taken in `[0, 2 pi)`, is at most the sector's.
#[test]
fn inside_sector_is_the_angle_interval() {
    let sectors = [0.4, FRAC_PI_2, 2.0, PI - 0.2, 4.0, 5.5, 6.2];
    for &beta in &sectors {
        let bound2 = polar(3.0, beta);
        for k in 0..72 {
            let theta = 0.0873 * k as f64 + 0.011;
            if (theta - beta).abs() < 1e-3 || (TAU - theta).abs() < 1e-3 {
                continue;
            }
            let inside = theta <= beta;
            let w = polar(1.3, theta);
            assert_eq!(
                w.is_inside_sector(Vec3::X, Vec3::Y, bound2),
                inside,
                "beta={beta} theta={theta}"
            );
        }
        // Both bounds are in the sector.
        assert!(Vec3::X.is_inside_sector(Vec3::X, Vec3::Y, bound2));
        assert!(bound2.is_inside_sector(Vec3::X, Vec3::Y, bound2));
    }
}

/// `closer_than(max, other)` is `distance <= max`, checked against exact integer squares at
/// and around the boundary (Pythagorean cases sit exactly on it).
#[test]
fn closer_than_is_the_exact_distance_comparison() {
    let mut r = Rng(19);
    for _ in 0..CASES * 3 {
        let (a, b) = (r.ivec(20), r.ivec(20));
        let d2 = {
            let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
            dot_i(wide(d), wide(d))
        };
        let max = r.int(40).abs();
        assert_eq!(
            pt(a).closer_than(max as f64, pt(b)),
            d2 <= i128::from(max * max),
            "{a:?} {b:?} {max}"
        );
        assert!(pt(a).closer_than(pt(a).distance(pt(b)).next_up(), pt(b)));
        assert_eq!(pt(a).distance_squared(pt(b)), d2 as f64);
    }
    let (o, p) = (Point3::ORIGIN, Point3::new(3.0, 4.0, 0.0));
    assert!(o.closer_than(5.0, p));
    assert!(!o.closer_than(5.0_f64.next_down(), p));
    assert_eq!(o.distance(p), 5.0);
    assert_eq!(Point2::new(0.0, 0.0).distance(Point2::new(3.0, 4.0)), 5.0);
    assert!(Point2::new(0.0, 0.0).closer_than(5.0, Point2::new(3.0, 4.0)));
    assert!(!Point2::new(0.0, 0.0).closer_than(4.999, Point2::new(3.0, 4.0)));
}

/// Component-wise product, array and component access, and the 2D-to-3D conversions are exact
/// and invert each other.
#[test]
fn construction_access_and_conversions_round_trip() {
    let mut r = Rng(20);
    for _ in 0..CASES {
        let (a, b) = (r.ivec(1000), r.ivec(1000));
        assert_eq!(
            v(a).multiply(v(b)).to_array(),
            [0, 1, 2].map(|i| (a[i] * b[i]) as f64)
        );
        assert_eq!(Vec3::from_array(v(a).to_array()), v(a));
        assert_eq!(Vec3::from([a[0] as f64, a[1] as f64, a[2] as f64]), v(a));
        // Setting one component changes it and no other.
        for (ax, i) in [(Axis::X, 0), (Axis::Y, 1), (Axis::Z, 2)] {
            let mut w = v(a);
            w[ax] = 77.5;
            assert_eq!(w[ax], 77.5);
            for j in 0..3 {
                assert_eq!(w.to_array()[j], if i == j { 77.5 } else { a[j] as f64 });
            }
        }
        let p = Vec2::new(a[0] as f64, a[1] as f64);
        let q = Vec3::from(p);
        assert_eq!(q.to_array(), [a[0] as f64, a[1] as f64, 0.0]);
        assert_eq!(Vec2::from_xy(q), p);
        assert_eq!(Vec2::from_array(p.to_array()), p);
    }
}

/// 2D tolerant equality is its definition: the L1 distance below `1e-12 (1 + max|self|)`, and
/// `approx_ne` is its complement.
#[test]
fn vec2_tolerant_equality_is_its_definition() {
    let mut r = Rng(21);
    for _ in 0..CASES {
        let a = Vec2::new(r.uniform(-1e3, 1e3), r.uniform(-1e3, 1e3));
        let limit = 1e-12 * (1.0 + a.x.abs().max(a.y.abs()));
        for (f, eq) in [(0.5, true), (0.9, true), (1.5, false), (4.0, false)] {
            let o = Vec2::new(a.x + 0.6 * f * limit, a.y - 0.4 * f * limit);
            assert_eq!(a.approx_eq(o), eq, "{f}");
            assert_eq!(a.approx_ne(o), !eq, "{f}");
        }
        assert!(a.approx_eq(a) && !a.approx_ne(a));
    }
    let nan = Vec2::new(f64::NAN, 0.0);
    assert!(!nan.approx_eq(Vec2::ZERO) && !Vec2::ZERO.approx_ne(nan));
}

/// The derivative of the unit vector `v/|v|`, from a curve with a known unit part: with
/// `v = s u`, `u = (cos t, sin t, 0)`, `s = 2 + t^2`, the derivatives of `u/|u|` are those of `u`,
/// whatever `s` does: `u' = (-sin, cos, 0)`, `u'' = -u`, `u''' = -u'`.
#[test]
fn unitized_derivatives_are_those_of_the_unit_curve() {
    for t in [-2.0_f64, -0.3, 0.0, 0.7, 1.3, 3.0] {
        let (c, s) = (t.cos(), t.sin());
        let u = Vec3::new(c, s, 0.0);
        let u1 = Vec3::new(-s, c, 0.0);
        let u2 = -u;
        let u3 = -u1;
        let (m0, m1, m2, m3) = (2.0 + t * t, 2.0 * t, 2.0, 0.0);
        let v0 = u * m0;
        let v1 = u * m1 + u1 * m0;
        let v2 = u * m2 + u1 * (2.0 * m1) + u2 * m0;
        let v3 = u * m3 + u1 * (3.0 * m2) + u2 * (3.0 * m1) + u3 * m0;
        assert!(vnear(v0.unitized_derivative(v1), u1, 1e-12));
        let [a, b] = v0.unitized_derivative2(v1, v2).unwrap();
        assert!(vnear(a, u1, 1e-12) && vnear(b, u2, 1e-11), "{t}");
        let [a, b, c3] = v0.unitized_derivative3(v1, v2, v3).unwrap();
        assert!(
            vnear(a, u1, 1e-12) && vnear(b, u2, 1e-11) && vnear(c3, u3, 1e-10),
            "{t}"
        );
    }
    // A vector of no length has no unit: the first derivative is passed through, the others refuse.
    let d = Vec3::new(1.0, 2.0, 3.0);
    assert_eq!(Vec3::ZERO.unitized_derivative(d), d);
    assert!(Vec3::ZERO.unitized_derivative2(d, d).is_err());
}

// ------------------------------------------------------------------------------------------
// Frames

/// A frame from an origin, an axis and a reference direction: unit, mutually square, right
/// handed (`x x y = z`, `y = z x x`), `z` along the given axis, `x` the part of the reference
/// square to `z` on its side, and the map to world coordinates sends `(a, b, c)` to
/// `origin + a x + b y + c z` and is a rigid motion with an inverse. A reference along the
/// axis gives no frame.
#[test]
fn a_frame_is_orthonormal_right_handed_and_places_its_coordinates() {
    let mut r = Rng(22);
    let mut made = 0;
    for _ in 0..CASES {
        let (o, z, h) = (pt(r.ivec(30)), v(r.nonzero(30)), v(r.nonzero(30)));
        let parallel = z.cross(h) == Vec3::ZERO;
        let Some(f) = Frame::new(o, z, h) else {
            assert!(parallel, "{z:?} {h:?}");
            continue;
        };
        assert!(!parallel);
        made += 1;
        let (x, y, zz) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let tol = 2e-15;
        for a in [x, y, zz] {
            assert!(near(a.length(), 1.0, tol));
        }
        assert!(x.dot(y).abs() <= tol && y.dot(zz).abs() <= tol && zz.dot(x).abs() <= tol);
        assert!(vnear(x.cross(y), zz, tol) && vnear(zz.cross(x), y, tol));
        assert_eq!(f.origin(), o);
        // z along the axis, x along the reference's part square to it.
        let zu = z.normalized().unwrap().as_vec();
        assert!(vnear(zz, zu, tol));
        let part = h - zu * h.dot(zu);
        assert!(
            vnear(x, part.normalized().unwrap().as_vec(), 1e-13),
            "{z:?} {h:?}"
        );
        // The map: coordinates to world, rigid, with an inverse.
        let m = f.to_affine();
        assert!(m.is_rigid(1e-12));
        let (a, b, c) = (
            r.uniform(-9.0, 9.0),
            r.uniform(-9.0, 9.0),
            r.uniform(-9.0, 9.0),
        );
        let world = m.apply(Point3::new(a, b, c));
        assert!(pnear(world, o + x * a + y * b + zz * c, 1e-12));
        assert!(near((world - o).dot(x), a, 1e-12) && near((world - o).dot(zz), c, 1e-12));
        let back = m.inverse().unwrap().apply(world);
        assert!(pnear(back, Point3::new(a, b, c), 1e-12));
        // A half turn about x keeps x and negates y and z, exactly.
        let g = f.half_turn_about_x();
        assert_eq!(
            (g.x().as_vec(), g.y().as_vec(), g.z().as_vec()),
            (x, -y, -zz)
        );
    }
    assert!(made > CASES / 2);
    // World axes in, world axes out, exactly.
    let w = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    assert_eq!(
        (w.x().as_vec(), w.y().as_vec(), w.z().as_vec()),
        (Vec3::X, Vec3::Y, Vec3::Z)
    );
    assert!(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Z * 4.0).is_none());
    assert!(Frame::new(Point3::ORIGIN, Vec3::ZERO, Vec3::X).is_none());
    assert!(Frame::new(Point3::new(f64::NAN, 0.0, 0.0), Vec3::Z, Vec3::X).is_none());
}

// ------------------------------------------------------------------------------------------
// Affine maps

fn random_affine(r: &mut Rng, k: i64) -> Affine {
    Affine::from_axes(v(r.ivec(k)), v(r.ivec(k)), v(r.ivec(k)), pt(r.ivec(k)))
}

/// Composition on integer maps is exact and is the 4x4 matrix product in the row-vector
/// convention (`inner` first: `[p 1] M_inner M_outer`), associative, with the identity neutral;
/// the matrix form round trips and a projective column is refused.
#[test]
fn composition_is_the_matrix_product_applied_inner_first() {
    let mut r = Rng(23);
    for _ in 0..CASES {
        let (a, b, c) = (
            random_affine(&mut r, 9),
            random_affine(&mut r, 9),
            random_affine(&mut r, 9),
        );
        let p = pt(r.ivec(9));
        assert_eq!((a * b).apply(p), a.apply(b.apply(p)));
        assert_eq!(
            (a * b).apply_vec(p.to_vec()),
            a.apply_vec(b.apply_vec(p.to_vec()))
        );
        assert_eq!((a * b) * c, a * (b * c));
        assert_eq!(a * Affine::IDENTITY, a);
        assert_eq!(Affine::IDENTITY * a, a);
        let (ma, mb): ([[f64; 4]; 4], [[f64; 4]; 4]) = (a.into(), b.into());
        assert_eq!(<[[f64; 4]; 4]>::from(a * b), mult_4x4(&mb, &ma));
        assert_eq!(Affine::try_from(ma).unwrap(), a);
        let mut bad = ma;
        bad[0][3] = 1.0;
        assert!(Affine::try_from(bad).is_err());
        bad = ma;
        bad[3][3] = 2.0;
        assert!(Affine::try_from(bad).is_err());
    }
    // Translation, columns and rows as named.
    let t = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
    assert_eq!(t.apply(pt([5, 5, 5])), pt([6, 7, 8]));
    assert_eq!(t.apply_vec(Vec3::X), Vec3::X);
    let m = Affine::from_axes(Vec3::Y, Vec3::Z, Vec3::X, pt([1, 1, 1]));
    assert_eq!(
        (m.x_axis(), m.y_axis(), m.z_axis(), m.translation_part()),
        (Vec3::Y, Vec3::Z, Vec3::X, Vec3::new(1.0, 1.0, 1.0))
    );
    assert_eq!(m.apply(pt([1, 2, 3])), pt([4, 2, 3]));
}

/// A rotation is a rigid map with determinant 1 that keeps distances, angles, its own axis
/// and the part of a point along it; it takes X to `(cos t, sin t, 0)` about Z; its inverse is
/// its transpose. A mirror is rigid with determinant -1, fixes its plane, is the point's
/// reflection `p - 2 ((p - o).n) n`, and twice is the identity. A uniform scale scales
/// distances by its factor and keeps its centre. Rotation about a pivot is the turn about the
/// origin plus `pivot_displacement`.
#[test]
fn rotations_mirrors_and_scales_are_what_they_are() {
    // Closed form: a quarter and an eighth turn.
    let q = rotation([0, 0, 1], FRAC_PI_2, [0, 0, 0]);
    assert!(pnear(q.apply(pt([1, 0, 0])), pt([0, 1, 0]), 1e-15));
    let e = rotation([0, 0, 5], 0.7, [0, 0, 0]);
    assert!(pnear(
        e.apply(pt([1, 0, 0])),
        Point3::new(0.7_f64.cos(), 0.7_f64.sin(), 0.0),
        1e-15
    ));
    let mut r = Rng(24);
    for _ in 0..CASES {
        let (axis, about) = (r.nonzero(6), r.ivec(6));
        let m = rotation(axis, r.uniform(-7.0, 7.0), about);
        let (p, q) = (pt(r.ivec(20)), pt(r.ivec(20)));
        assert!(m.is_rigid(1e-12));
        assert!(near(m.apply(p).distance(m.apply(q)), p.distance(q), 1e-11));
        assert!(near(
            m.x_axis().triple_product(m.y_axis(), m.z_axis()),
            1.0,
            1e-12
        ));
        let (u, w) = (p - q, v(r.ivec(20)));
        assert!(near(m.apply_vec(u).dot(m.apply_vec(w)), u.dot(w), 1e-10));
        // The axis line is fixed; the transpose is the inverse.
        let on_axis = pt(about) + v(axis) * 2.5;
        assert!(pnear(m.apply(on_axis), on_axis, 1e-12));
        let inv = m.inverse().unwrap();
        assert!(pnear(inv.apply(m.apply(p)), p, 1e-11));
        let (ma, mi) = (axes_matrix(&m), axes_matrix(&inv));
        for i in 0..3 {
            for j in 0..3 {
                assert!(near(mi[i][j], ma[j][i], 1e-13));
            }
        }
        // Pivot: turn about `about` = turn about the origin, then the displacement.
        let origin_turn = rotation(axis, 0.9, [0, 0, 0]);
        let pivot_turn = rotation(axis, 0.9, about);
        let moved = origin_turn.apply(p) + origin_turn.pivot_displacement(v(about));
        assert!(pnear(pivot_turn.apply(p), moved, 1e-11));
    }

    // Mirrors.
    for _ in 0..CASES {
        let (n, o) = (v(r.nonzero(5)), pt(r.ivec(8)));
        let m = Affine::reflection(o, n).unwrap();
        let nu = n.normalized().unwrap().as_vec();
        let p = pt(r.ivec(30));
        assert!(m.is_rigid(1e-12));
        assert!(near(
            m.x_axis().triple_product(m.y_axis(), m.z_axis()),
            -1.0,
            1e-12
        ));
        assert!(pnear(m.apply(p), p - nu * (2.0 * (p - o).dot(nu)), 1e-11));
        let on_plane = p - nu * (p - o).dot(nu);
        assert!(pnear(m.apply(on_plane), on_plane, 1e-11));
        assert!(pnear(m.apply(m.apply(p)), p, 1e-10));
    }
    // About an axis plane the entries are exact, so twice is the identity to the bit.
    for n in [Vec3::X, Vec3::Y, Vec3::Z, -Vec3::Z * 3.0] {
        let m = Affine::reflection(pt([1, 2, 3]), n).unwrap();
        assert_eq!(m * m, Affine::IDENTITY, "{n:?}");
    }
    assert!(Affine::reflection(Point3::ORIGIN, Vec3::ZERO).is_err());

    // Uniform scale about a centre.
    for _ in 0..CASES {
        let (c, f) = (pt(r.ivec(9)), r.uniform(-5.0, 5.0));
        let s = Affine::uniform_scaling(c, f).unwrap();
        let (p, q) = (pt(r.ivec(20)), pt(r.ivec(20)));
        assert!(pnear(s.apply(c), c, 1e-12));
        assert!(near(
            s.apply(p).distance(s.apply(q)),
            f.abs() * p.distance(q),
            1e-10
        ));
        assert!(pnear(s.apply(p), c + (p - c) * f, 1e-11));
        for l in s.axis_lengths() {
            assert!(near(l, f.abs(), 1e-14));
        }
        if (f.abs() - 1.0).abs() > 1e-3 {
            assert!(!s.is_rigid(1e-9));
        }
    }
    assert!(Affine::uniform_scaling(Point3::ORIGIN, 0.0).is_err());
    assert!(Affine::rotation(Point3::ORIGIN, Vec3::ZERO, 1.0).is_err());
    assert!(Affine::rotation(Point3::ORIGIN, Vec3::Z, f64::NAN).is_err());
}

/// The map into the frame of the plane through an origin along `x` and `y` is rigid, sends the
/// origin to 0 and `x`'s direction to X, and the Z of a point afterwards is its signed level
/// above the plane along `unit(x x y)`. Axes along one line have no plane.
#[test]
fn into_plane_frame_gives_levels_above_the_plane() {
    let mut r = Rng(25);
    for _ in 0..CASES {
        let (o, x, y) = (pt(r.ivec(20)), v(r.nonzero(9)), v(r.nonzero(9)));
        let n = x.cross(y);
        let Ok(m) = Affine::into_plane_frame(o, x, y) else {
            assert_eq!(n, Vec3::ZERO);
            continue;
        };
        let nu = n.normalized().unwrap().as_vec();
        let xu = x.normalized().unwrap().as_vec();
        assert!(m.is_rigid(1e-12));
        assert!(pnear(m.apply(o), Point3::ORIGIN, 1e-12));
        assert!(vnear(m.apply_vec(xu), Vec3::X, 1e-12));
        assert!(vnear(m.apply_vec(nu), Vec3::Z, 1e-12));
        let p = pt(r.ivec(30));
        assert!(near(m.apply(p).z, (p - o).dot(nu), 1e-11));
        // y lies on the positive side: the mapped y has a non-negative Y.
        assert!(m.apply_vec(y).y >= -1e-12);
    }
    assert!(Affine::into_plane_frame(Point3::ORIGIN, Vec3::X, Vec3::X * 2.0).is_err());
}

/// `is_regular` against the exact determinant of integer maps (an `i128` oracle): a map with a
/// non-zero determinant is proved regular at ratio 0, one with a zero determinant never is;
/// for diagonal maps the conditioning is `min/max` exactly, so a ratio below a third of it is
/// proved, a ratio above it is never proved (and is refuted), whatever the signed permutation
/// carrying the diagonal. `inverse` exists exactly then and undoes the map.
#[test]
fn regularity_follows_the_determinant_and_the_conditioning() {
    let mut r = Rng(26);
    let mut regular = 0;
    for _ in 0..CASES * 2 {
        let (a, b, c) = (r.ivec(10), r.ivec(10), r.ivec(10));
        let det = dot_i(wide(a), cross_i(wide(b), wide(c)));
        let m = Affine::from_axes(v(a), v(b), v(c), pt(r.ivec(5)));
        let verdict = m.is_regular(0.0);
        if det == 0 {
            assert_ne!(verdict, Verdict::Yes, "{a:?} {b:?} {c:?}");
            assert!(m.inverse().is_none());
        } else {
            assert_eq!(verdict, Verdict::Yes, "{a:?} {b:?} {c:?}");
            let inv = m.inverse().unwrap();
            let p = pt(r.ivec(20));
            assert!(pnear(inv.apply(m.apply(p)), p, 1e-9));
            regular += 1;
        }
    }
    assert!(regular > CASES);
    // Diagonal maps carried by a signed permutation of the axes (exact).
    let perms = [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
    ];
    for _ in 0..CASES {
        let d = [
            r.uniform(0.5, 8.0),
            r.uniform(0.5, 8.0),
            r.uniform(0.5, 8.0),
        ];
        let cond =
            d.iter().cloned().fold(f64::MAX, f64::min) / d.iter().cloned().fold(0.0, f64::max);
        let perm = perms[(r.next_u64() % 6) as usize];
        let mut col = |i: usize| {
            let mut e = [0.0; 3];
            e[perm[i]] = d[i] * if r.next_u64() & 1 == 0 { 1.0 } else { -1.0 };
            Vec3::from_array(e)
        };
        let m = Affine::from_axes(col(0), col(1), col(2), Point3::ORIGIN);
        assert_eq!(m.is_regular(cond / 3.5), Verdict::Yes, "{d:?}");
        assert_ne!(m.is_regular(cond * 1.001), Verdict::Yes, "{d:?}");
        if cond < 0.95 {
            assert_eq!(m.is_regular((cond * 1.05).min(0.999)), Verdict::No, "{d:?}");
        }
    }
    // Rigid motions have conditioning 1; the map that flattens a direction has it as small as
    // its scale; a map with an entry that is not finite, or all zero, is not regular.
    let rot = rotation([1, 2, 3], 0.8, [0, 0, 0]);
    assert_eq!(rot.is_regular(0.25), Verdict::Yes);
    let flat = Affine::from_axes(Vec3::X * 1e-300, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    assert_eq!(flat.is_regular(1e-3), Verdict::No);
    assert_eq!(flat.is_regular(0.0), Verdict::Yes);
    let stretch = Affine::from_axes(Vec3::X * 2.0, Vec3::Y * 3.0, Vec3::Z * 4.0, Point3::ORIGIN);
    assert_eq!(stretch.is_regular(0.25), Verdict::Yes);
    assert_eq!(stretch.is_regular(0.6), Verdict::No);
    let zero = Affine::from_axes(Vec3::ZERO, Vec3::ZERO, Vec3::ZERO, Point3::ORIGIN);
    assert_eq!(zero.is_regular(0.0), Verdict::No);
    let nan = Affine::from_axes(
        Vec3::new(f64::NAN, 0.0, 0.0),
        Vec3::Y,
        Vec3::Z,
        Point3::ORIGIN,
    );
    assert_eq!(nan.is_regular(0.0), Verdict::No);
}

/// `is_rigid` is its definition: every axis image unit and every pair square, within the
/// tolerance (finite and positive). Orthonormal integer maps (signed permutations) pass
/// exactly; stretching or shearing one axis by more than the tolerance fails.
#[test]
fn rigidity_is_unit_and_square_axes() {
    let perms = [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
    ];
    for perm in perms {
        let axes = perm.map(|i| {
            let mut e = [0.0; 3];
            e[i] = 1.0;
            Vec3::from_array(e)
        });
        let m = Affine::from_axes(axes[0], axes[1], axes[2], pt([4, 5, 6]));
        assert!(m.is_rigid(1e-15));
        for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(!m.is_rigid(tol), "{tol}");
        }
        let stretched = Affine::from_axes(axes[0] * 1.001, axes[1], axes[2], Point3::ORIGIN);
        assert!(!stretched.is_rigid(1e-4) && stretched.is_rigid(1e-2));
        let sheared = Affine::from_axes(axes[0], axes[1] + axes[0] * 0.01, axes[2], Point3::ORIGIN);
        assert!(!sheared.is_rigid(1e-3) && sheared.is_rigid(0.1));
    }
    let bad = Affine::from_axes(
        Vec3::new(f64::INFINITY, 0.0, 0.0),
        Vec3::Y,
        Vec3::Z,
        Point3::ORIGIN,
    );
    assert!(!bad.is_rigid(1.0));
}

/// The 2D motion a rigid map induces on a plane: for a turn by `t` about Z with a shift in the
/// plane it is the matrix `[[cos, -sin], [sin, cos]]` and the shift's in-plane part (the shift
/// along the normal is dropped); the identity, a map that tips the normal, and a mirror have none.
#[test]
fn plane_motion_of_a_turn_is_its_rotation_matrix() {
    let (o, x, y) = (Point3::ORIGIN, Vec3::X, Vec3::Y);
    for t in [0.3, 1.0, -2.0, 3.0] {
        let m = rotation([0, 0, 1], t, [0, 0, 0]) * Affine::translation(Vec3::new(2.0, -3.0, 7.0));
        // Shift first, then turn: the shift is the turned (2, -3).
        let (a, b) = m.plane_motion(o, x, y, 1e-9, 1e-12).unwrap();
        let (c, s) = (t.cos(), t.sin());
        for (got, want) in a.iter().flatten().zip([c, -s, s, c]) {
            assert!(near(*got, want, 1e-14), "{t}");
        }
        assert!(near(b.x, c * 2.0 - s * -3.0, 1e-13) && near(b.y, s * 2.0 + c * -3.0, 1e-13));
    }
    assert!(
        Affine::IDENTITY
            .plane_motion(o, x, y, 1e-9, 1e-12)
            .is_none()
    );
    let tip = rotation([1, 0, 0], 0.5, [0, 0, 0]);
    assert!(tip.plane_motion(o, x, y, 1e-9, 1e-12).is_none());
    let mirror = Affine::reflection(o, Vec3::X).unwrap();
    assert!(mirror.plane_motion(o, x, y, 1e-9, 1e-12).is_none());
    // A pure shift in the plane is the identity matrix and that shift.
    let shift = Affine::translation(Vec3::new(1.0, 2.0, 0.0));
    let (a, b) = shift.plane_motion(o, x, y, 1e-9, 1e-12).unwrap();
    assert_eq!((a, b), ([[1.0, 0.0], [0.0, 1.0]], Vec2::new(1.0, 2.0)));
    assert!(shift.plane_motion(o, x, y, 0.0, 1e-12).is_none());
}

/// How a placed body reads an outer direction, from its own frame: the direction `axis` is in
/// the body's frame is `R^-1 axis` for a rotation `R`. For a turn about Z by `t`, the outer X
/// is the body's `(cos t, -sin t, 0)`: along an own axis exactly at quarter turns. The extent
/// of the body's box along an outer direction equals the spread of the placed box's eight
/// corners along it (brute force), and a plane square to the axis sits at the placed origin's
/// distance along it.
#[test]
fn placed_bodies_read_outer_directions_in_their_own_frame() {
    for k in 0..16 {
        let t = k as f64 * FRAC_PI_2 / 2.0;
        let m = rotation([0, 0, 1], t, [0, 0, 0]);
        // `t` is `k` eighths of a turn, a multiple of a quarter turn when `k` is even.
        let along = k % 2 == 0;
        assert_eq!(
            math::axis_along_own_axes(&m, Vec3::X).unwrap(),
            along,
            "{t}"
        );
    }
    assert!(!math::axis_along_own_axes(&rotation([0, 0, 1], 1e-3, [0, 0, 0]), Vec3::X).unwrap());
    assert!(math::axis_along_own_axes(&Affine::IDENTITY, Vec3::new(0.0, -9.0, 0.0)).unwrap());
    assert!(math::axis_along_own_axes(&Affine::IDENTITY, Vec3::ZERO).is_err());
    let flat = Affine::from_axes(Vec3::X, Vec3::X, Vec3::Z, Point3::ORIGIN);
    assert!(math::axis_along_own_axes(&flat, Vec3::X).is_err());

    let mut r = Rng(27);
    for _ in 0..CASES {
        let m = rotation(r.nonzero(5), r.uniform(-4.0, 4.0), r.ivec(5))
            * Affine::translation(v(r.ivec(9)));
        let (lo, size) = (
            pt(r.ivec(9)),
            v([r.int(9).abs(), r.int(9).abs(), r.int(9).abs()]),
        );
        let hi = lo + size;
        let axis = v(r.nonzero(7));
        let au = axis.normalized().unwrap().as_vec();
        let mut mn = f64::MAX;
        let mut mx = f64::MIN;
        for i in 0..8 {
            let c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
            let s = m.apply(c).distance_along(Point3::ORIGIN, au);
            mn = mn.min(s);
            mx = mx.max(s);
        }
        // The box's own width along `axis` is the corner spread when the body is placed by a
        // rigid map and the direction is read in the body's frame.
        let got = math::box_extent_along(lo, hi, &m, axis).unwrap();
        assert!(near(got, mx - mn, 1e-10), "{got} {}", mx - mn);
    }
    assert!(
        math::box_extent_along(
            Point3::ORIGIN,
            Point3::new(1.0, 2.0, 3.0),
            &Affine::IDENTITY,
            Vec3::Y
        )
        .unwrap()
            == 2.0
    );
    assert!(
        math::box_extent_along(
            Point3::ORIGIN,
            Point3::new(f64::NAN, 0.0, 0.0),
            &Affine::IDENTITY,
            Vec3::Y
        )
        .is_err()
    );

    // A plane through `o` square to a direction: its offset along the (unit) direction.
    let mut r = Rng(28);
    for _ in 0..CASES {
        let m = rotation(r.nonzero(5), r.uniform(-4.0, 4.0), r.ivec(5))
            * Affine::translation(v(r.ivec(9)));
        let (o, n) = (pt(r.ivec(9)), v(r.nonzero(5)));
        let placed_n = m.apply_vec(n).normalized().unwrap().as_vec();
        let scale = r.uniform(0.1, 9.0);
        let sign = if r.next_u64() & 1 == 0 { 1.0 } else { -1.0 };
        let axis = placed_n * (scale * sign);
        let got = math::plane_offset_square_to(&m, o, n, axis)
            .unwrap()
            .unwrap();
        assert!(near(
            got,
            m.apply(o).distance_along(Point3::ORIGIN, placed_n * sign),
            1e-10
        ));
        // Another direction, not parallel, finds no such plane.
        let skew = placed_n.cross(v(r.nonzero(5)));
        if skew.length() > 0.5 && (skew.normalized().unwrap().cross(placed_n)).length() > 1e-3 {
            assert!(
                math::plane_offset_square_to(&m, o, n, skew)
                    .unwrap()
                    .is_none()
            );
        }
    }
    assert!(
        math::plane_offset_square_to(&Affine::IDENTITY, Point3::ORIGIN, Vec3::Z, Vec3::ZERO)
            .is_err()
    );
    assert_eq!(
        math::plane_offset_square_to(
            &Affine::translation(Vec3::new(0.0, 0.0, 5.0)),
            pt([1, 1, 2]),
            Vec3::Z,
            Vec3::Z * 3.0
        )
        .unwrap(),
        Some(7.0)
    );
}

/// `orthonormal_frame` keeps `x`'s direction and makes `y` square to it on `y`'s side; a `y`
/// along `x` gets some perpendicular instead.
#[test]
fn orthonormal_frame_is_the_nearest_orthonormal_pair() {
    let mut r = Rng(29);
    for _ in 0..CASES {
        let (x, y) = (v(r.nonzero(30)), v(r.nonzero(30)));
        let [a, b] = math::orthonormal_frame(x, y).unwrap();
        assert!(near(a.length(), 1.0, 1e-14) && near(b.length(), 1.0, 1e-14));
        assert!(a.dot(b).abs() <= 1e-14);
        assert!(vnear(a, x.normalized().unwrap().as_vec(), 1e-14));
        if x.cross(y) != Vec3::ZERO {
            assert!(b.dot(y) > 0.0);
        } else {
            assert!(near(b.dot(a), 0.0, 1e-14));
        }
    }
    assert!(math::orthonormal_frame(Vec3::ZERO, Vec3::X).is_err());
    // A coordinate that is not finite is refused, in the first vector and in the second.
    for bad in [f64::NAN, f64::INFINITY] {
        let bad = Vec3::new(bad, 0.0, 0.0);
        assert!(math::orthonormal_frame(bad, Vec3::Y).is_err());
        assert!(math::orthonormal_frame(Vec3::X, bad).is_err());
    }
}

// ------------------------------------------------------------------------------------------
// The 2D arc helpers

fn arc(r: Result<math::ArcPoint2, ArcRefusal>) -> [f64; 2] {
    r.unwrap().point
}

/// Directions between 2D points: unit, along `to - from`, the left normal a quarter turn
/// counter-clockwise of it (`cross(dir, normal) = 1`, `dir . normal = 0`); coincident points have
/// none, at any size, and a pair that is a hair apart still has a direction.
#[test]
fn directions_between_points_are_unit_and_turned_a_quarter() {
    let mut r = Rng(30);
    for _ in 0..CASES {
        let scale = [1e-200, 1e-8, 1.0, 1e8, 1e150][(r.next_u64() % 5) as usize];
        let a = [r.int(50) as f64 * scale, r.int(50) as f64 * scale];
        let b = [r.int(50) as f64 * scale, r.int(50) as f64 * scale];
        if a == b {
            assert_eq!(math::unit_between_2d(a, b), Err(ArcRefusal::Coincident));
            assert_eq!(
                math::left_normal_between_2d(a, b),
                Err(ArcRefusal::Coincident)
            );
            continue;
        }
        let u = math::unit_between_2d(a, b).unwrap();
        let n = math::left_normal_between_2d(a, b).unwrap();
        assert!(near(u[0].hypot(u[1]), 1.0, 4e-16));
        let d = [b[0] - a[0], b[1] - a[1]];
        // Along `d`: no cross product, and the dot product is its length.
        let len = d[0].hypot(d[1]);
        assert!(near(u[0] * d[1] - u[1] * d[0], 0.0, 1e-14 * len));
        assert!(near(u[0] * d[0] + u[1] * d[1], len, 1e-14 * len));
        assert!(u[0] * d[0] + u[1] * d[1] > 0.0);
        assert!(near(n[0], -u[1], 1e-16) && near(n[1], u[0], 1e-16));
        assert!(near(u[0] * n[1] - u[1] * n[0], 1.0, 4e-16));
    }
    assert_eq!(
        math::unit_between_2d([0.0, 0.0], [3.0, 4.0]).unwrap(),
        [0.6, 0.8]
    );
    assert_eq!(
        math::left_normal_between_2d([0.0, 0.0], [1.0, 0.0]).unwrap(),
        [0.0, 1.0]
    );
    assert_eq!(
        math::unit_between_2d([f64::NAN, 0.0], [1.0, 1.0]),
        Err(ArcRefusal::NotFinite)
    );
    // Two doubles a unit apart at 1: still a direction.
    assert_eq!(
        math::unit_between_2d([1.0, 0.0], [1.0_f64.next_up(), 0.0]).unwrap(),
        [1.0, 0.0]
    );
}

/// The circle through three points on a circle of integer centre and radius: the points
/// `(8,-2)`, `(3,3)`, `(0,2)`, `(-2,-2)`, `(3,-7)` are on the circle of centre `(3,-2)` and
/// radius 5, so any three give exactly that centre and radius, and the sweep of the arc from the
/// first to the second through the third is the angle subtended (twice the inscribed angle):
/// the two arcs between two points add to a full turn. Scaling the points by a power of two
/// scales the circle. Collinear and coincident points are refused.
#[test]
fn three_points_on_a_circle_give_that_circle() {
    let on = [
        [8.0, -2.0],
        [3.0, 3.0],
        [0.0, 2.0],
        [-2.0, -2.0],
        [3.0, -7.0],
    ];
    let angle = |p: [f64; 2]| (p[1] + 2.0).atan2(p[0] - 3.0);
    for i in 0..5 {
        for j in 0..5 {
            for k in 0..5 {
                if i == j || j == k || i == k {
                    continue;
                }
                let arc3 = math::three_point_circle_2d(on[i], on[j], on[k]).unwrap();
                assert_eq!(arc3.circle.centre, [3.0, -2.0]);
                assert!(near(arc3.circle.radius, 5.0, 1e-14));
                assert!(arc3.circle.radius_bound >= (arc3.circle.radius - 5.0).abs());
                // The sweep from i to j passing through k: the angle swept in the sense that
                // meets k, whichever way round that is.
                let (ai, aj, ak) = (angle(on[i]), angle(on[j]), angle(on[k]));
                let ccw = (aj - ai).rem_euclid(TAU);
                let k_on_ccw = (ak - ai).rem_euclid(TAU) < ccw;
                let want = if k_on_ccw { ccw } else { TAU - ccw };
                assert!(
                    near(arc3.sweep, want, 1e-13),
                    "{i}{j}{k}: {} vs {want}",
                    arc3.sweep
                );
                assert!(arc3.sweep > 0.0 && arc3.sweep < TAU);
                // The other arc through the opposite third point is the complement.
                let other = math::three_point_circle_2d(on[i], on[j], on[k])
                    .unwrap()
                    .sweep;
                assert_eq!(other, arc3.sweep);
            }
        }
    }
    // Complement: the two arcs from s to e, one through each of two other points on opposite
    // sides of the chord.
    let (s, e) = (on[0], on[3]);
    let up = math::three_point_circle_2d(s, e, on[1]).unwrap().sweep;
    let down = math::three_point_circle_2d(s, e, on[4]).unwrap().sweep;
    assert!(near(up + down, TAU, 1e-13), "{up} {down}");
    // Scale by a power of two about nothing: centre and radius scale exactly.
    let big = on.map(|p| [p[0] * 1024.0, p[1] * 1024.0]);
    let c = math::three_point_circle_2d(big[0], big[1], big[2]).unwrap();
    assert_eq!(c.circle.centre, [3072.0, -2048.0]);
    assert!(near(c.circle.radius, 5120.0, 1e-10));
    assert_eq!(
        math::three_point_circle_2d([0.0, 0.0], [1.0, 1.0], [2.0, 2.0]).unwrap_err(),
        ArcRefusal::Collinear
    );
    assert_eq!(
        math::three_point_circle_2d([0.0, 0.0], [0.0, 0.0], [2.0, 2.0]).unwrap_err(),
        ArcRefusal::Coincident
    );
    assert_eq!(
        math::circumcentre_2d(on[0], on[1], on[2]).unwrap().point,
        [3.0, -2.0]
    );
    // A half-turn arc (a diameter and a point on the circle) sweeps pi.
    let half = math::three_point_circle_2d([8.0, -2.0], [-2.0, -2.0], [3.0, 3.0]).unwrap();
    assert!(near(half.sweep, PI, 1e-14));
}

/// The centre of the arc through two ends nearest a point: it is on the perpendicular
/// bisector of the chord (equally far from both ends) and `centre - p` is along the chord, so
/// it is the foot of `p` on the bisector. `(0,0)`-`(4,0)` with `p = (7,5)` gives `(2,5)`.
#[test]
fn the_bisector_centre_is_the_foot_of_the_point_on_the_bisector() {
    assert_eq!(
        arc(math::bisector_centre_2d([0.0, 0.0], [4.0, 0.0], [7.0, 5.0])),
        [2.0, 5.0]
    );
    let mut r = Rng(31);
    for _ in 0..CASES {
        let s = [r.int(40) as f64, r.int(40) as f64];
        let e = [r.int(40) as f64, r.int(40) as f64];
        let p = [r.int(40) as f64, r.int(40) as f64];
        if s == e {
            assert_eq!(
                math::bisector_centre_2d(s, e, p),
                Err(ArcRefusal::Coincident)
            );
            continue;
        }
        let c = math::bisector_centre_2d(s, e, p).unwrap();
        let d = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);
        assert!(near(
            d(c.point, s),
            d(c.point, e),
            1e-12 * (1.0 + d(c.point, s))
        ));
        let chord = [e[0] - s[0], e[1] - s[1]];
        let off = [c.point[0] - p[0], c.point[1] - p[1]];
        // `c - p` is along the chord: its cross product with the chord vanishes.
        assert!((off[0] * chord[1] - off[1] * chord[0]).abs() <= 1e-9 * (1.0 + d(s, e)));
        assert!(c.bound >= 0.0);
    }
}

/// The third point of an arc from `s` to `e` for a sweep or a radius, against the circle it
/// must lie on: with a sweep, the circle through the three points sweeps that angle (the arc
/// from `s` to `e` through the third point); on the cursor's side of the chord; a radius makes
/// the circle of that radius, the nearest of its four arcs middles to the cursor. For
/// `s = (1,0)`, `e = (-1,0)`, a cursor above and a half turn, the middle is `(0, 1)`.
#[test]
fn the_third_point_of_an_arc_lies_on_the_requested_circle() {
    // `tan(pi / 4)` is one rounding off 1: the middle is within an ulp of `(0, +-1)`.
    for (cursor, want) in [([0.0, 3.0], [0.0, 1.0]), ([0.0, -3.0], [0.0, -1.0])] {
        let m = arc(math::arc_third_point_2d(
            [1.0, 0.0],
            [-1.0, 0.0],
            cursor,
            None,
            Some(PI),
        ));
        assert!(
            near(m[0], want[0], 1e-15) && near(m[1], want[1], 4e-16),
            "{m:?}"
        );
    }
    let (s, e) = ([1.0, 2.0], [7.0, -3.0]);
    let side = |h: [f64; 2]| (e[0] - s[0]) * (h[1] - s[1]) - (e[1] - s[1]) * (h[0] - s[0]);
    for &h in &[[0.0, 9.0], [10.0, -9.0], [3.0, 1.0]] {
        for &phi in &[0.3, 1.0, FRAC_PI_2, 2.5, PI, 4.0, 6.0] {
            let m = arc(math::arc_third_point_2d(s, e, h, None, Some(phi)));
            let c = math::three_point_circle_2d(s, e, m).unwrap();
            assert!(near(c.sweep, phi, 1e-12), "{phi}: {}", c.sweep);
            // The middle is on the cursor's side of the chord and halfway round.
            assert!(side(m) * side(h) > 0.0, "{h:?} {phi}");
            let (ds, de) = (
                (m[0] - s[0]).hypot(m[1] - s[1]),
                (m[0] - e[0]).hypot(m[1] - e[1]),
            );
            assert!(near(ds, de, 1e-12));
            // Radius from the sweep: |chord| / (2 sin(phi / 2)).
            let chord = (e[0] - s[0]).hypot(e[1] - s[1]);
            assert!(near(
                c.circle.radius,
                chord / (2.0 * (phi / 2.0).sin()),
                1e-11
            ));
        }
        // By radius: the circle through the three points has that radius, the middle is on
        // the cursor's side for the arc nearest the cursor.
        let chord = (e[0] - s[0]).hypot(e[1] - s[1]);
        for &rad in &[chord * 0.6, chord, 10.0, 100.0] {
            let m = arc(math::arc_third_point_2d(s, e, h, Some(rad), None));
            let c = math::three_point_circle_2d(s, e, m).unwrap();
            assert!(near(c.circle.radius, rad, 1e-10 * rad), "{rad}");
        }
    }
    assert_eq!(
        math::arc_third_point_2d([0.0, 0.0], [1.0, 0.0], [0.0, 1.0], None, None).unwrap_err(),
        ArcRefusal::NoSize
    );
    assert_eq!(
        math::arc_third_point_2d([0.0, 0.0], [1.0, 0.0], [0.0, 1.0], Some(0.4), None).unwrap_err(),
        ArcRefusal::RadiusTooSmall
    );
    assert_eq!(
        math::arc_third_point_2d([0.0, 0.0], [1.0, 0.0], [0.0, 1.0], None, Some(TAU + 0.1))
            .unwrap_err(),
        ArcRefusal::SweepNotProper
    );
    assert_eq!(
        math::arc_third_point_2d([0.0, 0.0], [0.0, 0.0], [0.0, 1.0], None, Some(1.0)).unwrap_err(),
        ArcRefusal::Coincident
    );
}

// ------------------------------------------------------------------------------------------
// The row-vector `Transform` (`SmTransform`)

/// A transform built from an origin and axes maps parameter `(u, v, w)` to
/// `origin + u X + v Y + w Z` (`Z = X x Y` by default); `evaluate_simple` returns that point and
/// the axes as the first derivatives and zero elsewhere; `init` is the identity.
#[test]
fn a_transform_places_its_parameters_on_its_axes() {
    let mut r = Rng(32);
    for _ in 0..CASES {
        let (o, x, y) = (pt(r.ivec(9)), v(r.ivec(9)), v(r.ivec(9)));
        let t = Transform::new(o, x, y, None);
        let z = x.cross(y);
        assert_eq!(
            (t.to_origin(), t.to_x_axis(), t.to_y_axis(), t.to_z_axis()),
            (o, x, y, z)
        );
        assert_eq!(t.to_disp(), o.to_vec());
        let p = pt(r.ivec(9));
        let d = t.evaluate_simple(p, 2).unwrap();
        let n1 = 3;
        let at = |u: usize, vv: usize, w: usize| d[(u * n1 + vv) * n1 + w];
        assert_eq!(at(0, 0, 0), o.to_vec() + x * p.x + y * p.y + z * p.z);
        assert_eq!((at(1, 0, 0), at(0, 1, 0), at(0, 0, 1)), (x, y, z));
        for (i, e) in d.iter().enumerate() {
            let (u, vv, w) = (i / 9, (i / 3) % 3, i % 3);
            if (u, vv, w) != (0, 0, 0)
                && (u, vv, w) != (1, 0, 0)
                && (u, vv, w) != (0, 1, 0)
                && (u, vv, w) != (0, 0, 1)
            {
                assert_eq!(*e, Vec3::ZERO);
            }
        }
        assert_eq!(t.transform_vector(p.to_vec()), x * p.x + y * p.y + z * p.z);
        // An explicit third axis is kept (shear or scale).
        let z2 = v(r.ivec(9));
        assert_eq!(Transform::new(o, x, y, Some(z2)).to_z_axis(), z2);
    }
    assert_eq!(Transform::default(), Transform::IDENTITY);
    assert!(
        Transform::IDENTITY
            .evaluate_simple(Point3::ORIGIN, 6)
            .is_err()
    );
    assert!(
        Transform::IDENTITY
            .evaluate_simple(Point3::ORIGIN, 5)
            .is_ok()
    );
    assert!(
        !Transform::IDENTITY.is_bounded_simple()
            && Transform::IDENTITY.is_curve_in_param_domain_simple()
    );
    // Setters change one part.
    let t = Transform::IDENTITY
        .with_to_origin(pt([4, 5, 6]))
        .with_to_x_axis(Vec3::new(0.0, 2.0, 0.0));
    assert_eq!(t.to_disp(), Vec3::new(4.0, 5.0, 6.0));
    assert_eq!(
        (t.to_x_axis(), t.to_y_axis(), t.to_z_axis()),
        (Vec3::new(0.0, 2.0, 0.0), Vec3::Y, Vec3::Z)
    );
}

/// Scaling per coordinate: every direction's image is scaled per output coordinate (the
/// linear part `A` becomes `diag(s) A`, exact on integers), and with no centre the displacement
/// is left alone. With a centre `c` the transform maps `c` itself to the displacement and
/// `p` to `d + diag(s) A (p - c)`.
///
/// Note (open question, not asserted): the documentation reads "scales the projection space
/// about the centre", which would also scale the displacement. The code does not, as the pin
/// does not, and nothing here asserts the displacement either way beyond the two statements above.
#[test]
fn scaled_scales_the_linear_part_per_coordinate() {
    let mut r = Rng(33);
    for _ in 0..CASES {
        let base = Transform::new(pt(r.ivec(9)), v(r.ivec(9)), v(r.ivec(9)), None);
        let (s, c, w) = (v(r.ivec(5)), pt(r.ivec(9)), v(r.ivec(9)));
        let t0 = base.scaled(s, None);
        assert_eq!(t0.transform_vector(w), base.transform_vector(w).multiply(s));
        assert_eq!(t0.to_disp(), base.to_disp());
        let t = base.scaled(s, Some(c));
        assert_eq!(t.transform_vector(w), base.transform_vector(w).multiply(s));
        let at_c = t.evaluate_simple(c, 0).unwrap()[0];
        assert_eq!(at_c, base.to_disp());
    }
}

/// A mirror appended to a transform reflects every image in the plane: `r' = r - 2 ((r - p) . n) n`;
/// twice is the identity (axis normal, exact); a normal of no direction is refused.
#[test]
fn mirrored_reflects_every_image_in_the_plane() {
    let mut r = Rng(34);
    for _ in 0..CASES {
        let base = Transform::new(pt(r.ivec(9)), v(r.ivec(9)), v(r.ivec(9)), None);
        let (o, n, p) = (pt(r.ivec(9)), v(r.nonzero(5)), pt(r.ivec(9)));
        let nu = n.normalized().unwrap().as_vec();
        let image = base.evaluate_simple(p, 0).unwrap()[0].to_point();
        let t = base.mirrored(o, n).unwrap();
        let got = t.evaluate_simple(p, 0).unwrap()[0].to_point();
        assert!(pnear(got, image - nu * (2.0 * (image - o).dot(nu)), 1e-11));
        // Mirroring the mirrored again restores (rounding aside).
        let t = t.mirrored(o, n).unwrap();
        assert!(pnear(
            t.evaluate_simple(p, 0).unwrap()[0].to_point(),
            image,
            1e-10
        ));
    }
    for n in [Vec3::X, Vec3::Y, -Vec3::Z] {
        let t = Transform::IDENTITY
            .mirrored(pt([2, 3, 4]), n)
            .and_then(|t| t.mirrored(pt([2, 3, 4]), n))
            .unwrap();
        assert_eq!(t, Transform::IDENTITY);
    }
    assert!(
        Transform::IDENTITY
            .mirrored(Point3::ORIGIN, Vec3::ZERO)
            .is_err()
    );
}

/// The inverse of a transform: `inv_transform_point` undoes the placement, the guess of the
/// Newton solvers is that single pre-image, `inverted` followed by the original is the
/// identity matrix, and a flat axes block has none.
#[test]
fn transform_inverses_undo_the_placement() {
    let mut r = Rng(35);
    let mut n = 0;
    for _ in 0..CASES {
        let (o, x, y) = (pt(r.ivec(9)), v(r.ivec(9)), v(r.ivec(9)));
        let t = Transform::new(o, x, y, Some(v(r.ivec(9))));
        let det = t.to_x_axis().triple_product(t.to_y_axis(), t.to_z_axis());
        let p = pt(r.ivec(9));
        let q = t.evaluate_simple(p, 0).unwrap()[0].to_point();
        if det.abs() < 1.0 {
            assert!(t.inv_transform_point(q).is_err());
            assert!(t.inv_evaluate_guess_point_simple(q).is_err());
            assert!(t.inverted().is_err());
            continue;
        }
        n += 1;
        let back = t.inv_transform_point(q).unwrap();
        assert!(pnear(back, p, 1e-9), "{back:?} {p:?}");
        assert_eq!(t.inv_evaluate_guess_point_simple(q).unwrap().len(), 1);
        assert!(pnear(
            t.inv_evaluate_guess_point_simple(q).unwrap()[0],
            p,
            1e-9
        ));
        let w = v(r.ivec(9));
        assert!(vnear(
            t.inv_transform_vector(t.transform_vector(w)).unwrap(),
            w,
            1e-9
        ));
        let both = t.then(&t.inverted().unwrap());
        for (i, row) in both.matrix().iter().enumerate() {
            for (j, e) in row.iter().enumerate() {
                assert!(near(*e, if i == j { 1.0 } else { 0.0 }, 1e-9), "{both:?}");
            }
        }
    }
    assert!(n > CASES / 2);
}

/// `then` is the matrix product `self * other` (`self` applied first in the row
/// convention): the image of a point under the concatenation is `other`'s image of `self`'s.
#[test]
fn then_applies_self_then_other() {
    let mut r = Rng(36);
    for _ in 0..CASES {
        let a = Transform::new(pt(r.ivec(9)), v(r.ivec(9)), v(r.ivec(9)), None);
        let b = Transform::new(pt(r.ivec(9)), v(r.ivec(9)), v(r.ivec(9)), None);
        let p = pt(r.ivec(9));
        let ab = a.then(&b);
        let via = b
            .evaluate_simple(a.evaluate_simple(p, 0).unwrap()[0].to_point(), 0)
            .unwrap()[0];
        assert_eq!(ab.evaluate_simple(p, 0).unwrap()[0], via);
        assert_eq!(ab.matrix(), &mult_4x4(a.matrix(), b.matrix()));
    }
}

// ------------------------------------------------------------------------------------------
// Certified bounds, limits, matrices and domains

/// The unit roundoff is `2^-53`; `gamma_n = n u / (1 - n u)` (so `gamma_n (1 - n u) = n u`),
/// is increasing, at least `n u`, and super-additive (`gamma_n + gamma_m + gamma_n gamma_m <=
/// gamma_(n+m)`, Higham's lemma 3.3, with equality in exact arithmetic); `gamma_0 = 0`.
#[test]
fn the_unit_roundoff_and_gamma_follow_their_definitions() {
    assert_eq!(certified::UNIT, 2.0_f64.powi(-53));
    assert_eq!(certified::UNIT, f64::EPSILON / 2.0);
    assert_eq!(certified::gamma(0), 0.0);
    let u = certified::UNIT;
    for n in [1usize, 2, 3, 5, 8, 15, 100, 1000, 1 << 20] {
        let g = certified::gamma(n);
        assert!(near(
            g * (1.0 - n as f64 * u),
            n as f64 * u,
            2.0 * f64::EPSILON * n as f64 * u
        ));
        assert!(g >= n as f64 * u);
        assert!(certified::gamma(n + 1) > g);
        for m in [1usize, 4, 7, 90] {
            let (gm, gnm) = (certified::gamma(m), certified::gamma(n + m));
            assert!(
                g + gm + g * gm <= gnm * (1.0 + 4.0 * f64::EPSILON),
                "{n} {m}"
            );
        }
    }
    // `above` is a strict comparison that is false for NaN.
    assert!(certified::above(1.0, 0.5) && !certified::above(1.0, 1.0));
    assert!(!certified::above(f64::NAN, 0.0) && !certified::above(0.0, f64::NAN));
}

/// The certified distance holds the exact one: for integer points (the squared distance an
/// exact integer, its root correctly rounded) the computed value is within the stated bound of
/// it, at every scale by a power of two; where the squares underflow the bound is the underflow
/// root and still holds (points `k 1e-170` apart have computed distance 0). The underflow root's
/// square is below the smallest normal number. `difference` is one rounding.
#[test]
fn the_certified_distance_holds_the_exact_distance() {
    let mut r = Rng(37);
    for _ in 0..CASES {
        let (a, b) = (r.ivec(1 << 18), r.ivec(1 << 18));
        let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let n = dot_i(wide(d), wide(d));
        for scale in [1.0, 2.0_f64.powi(-300), 2.0_f64.powi(250)] {
            let (pa, pb) = ((v(a) * scale).to_point(), (v(b) * scale).to_point());
            let got = certified::distance(pa, pb);
            // sqrt of an integer below 2^53 is correctly rounded: half an ulp off the truth.
            if n < (1 << 53) {
                let truth = (n as f64).sqrt() * scale;
                assert!(
                    (got.value - truth).abs() <= got.bound + truth * f64::EPSILON,
                    "{got:?} {truth}"
                );
                assert!(got.bound >= certified::gamma(5) * got.value);
            }
        }
    }
    let (p, q) = (Point3::new(0.0, 0.0, 0.0), Point3::new(3e-170, 4e-170, 0.0));
    let tiny = certified::distance(p, q);
    assert_eq!(tiny.value, 0.0);
    assert!(tiny.bound >= 5e-170);
    assert_eq!(certified::UNDERFLOW_ROOT, 1e-161);
    assert!(certified::UNDERFLOW_ROOT * certified::UNDERFLOW_ROOT < f64::MIN_POSITIVE);
    assert!(certified::UNDERFLOW_ROOT * certified::UNDERFLOW_ROOT > 0.0);
    // `difference`: |a - b| with one rounding, its verdicts against tolerances.
    let d = certified::difference(1.0, 3.0);
    assert_eq!(d.value, 2.0);
    assert_eq!(d.at_most(2.5), Verdict::Yes);
    assert_eq!(d.above(2.5), Verdict::No);
    assert_eq!(d.above(1.5), Verdict::Yes);
    assert_eq!(d.at_most(2.0), Verdict::Undecided);
    assert_eq!(Verdict::Yes.and(Verdict::No), Verdict::No);
    assert_eq!(Verdict::Yes.and(Verdict::Undecided), Verdict::Undecided);
}

/// The certified unit vector: `None` for a vector with no direction (zero, below `1e-12`, not
/// finite), otherwise a unit vector whose every component is within `unit_error` of
/// `v / |v|` (the root of an exact integer square, correctly rounded) and parallel to `v`.
#[test]
fn the_certified_unit_is_within_its_stated_error() {
    let mut r = Rng(38);
    let err = certified::unit_error();
    assert!(err > 0.0 && err <= 8.0 * certified::UNIT);
    for _ in 0..CASES {
        let a = r.nonzero(1 << 20);
        let n = dot_i(wide(a), wide(a));
        let u = certified::unit(v(a)).unwrap();
        let len = (n as f64).sqrt();
        for i in 0..3 {
            assert!(
                (u.to_array()[i] - a[i] as f64 / len).abs() <= err + f64::EPSILON,
                "{a:?}"
            );
        }
        assert!(u.cross(v(a)).length() <= 1e-15 * len);
        assert!(near(u.length(), 1.0, 4.0 * err));
    }
    assert!(certified::unit(Vec3::ZERO).is_none());
    assert!(certified::unit(Vec3::new(1e-13, 0.0, 0.0)).is_none());
    assert!(certified::unit(Vec3::new(f64::NAN, 1.0, 0.0)).is_none());
    assert!(certified::unit(Vec3::new(f64::INFINITY, 1.0, 0.0)).is_none());
    assert_eq!(certified::unit(Vec3::new(0.0, 0.0, -2.0)), Some(-Vec3::Z));
}

/// The size limits are their stated numbers and the byte arithmetic exactly: `n` values of a
/// type fit when `n * size` is at most a gibibyte, with no wrap at the top of `usize`; a
/// bounded fill gives exactly `n` copies and a refusal beyond; the coordinate bound is
/// strict, and `f64::MAX` and non-finite values are not beyond it.
#[test]
fn size_limits_are_exact() {
    assert_eq!(limits::MAX_ALLOC_BYTES, 1usize << 30);
    assert_eq!(limits::MAX_COORDINATE_MAGNITUDE, 1.0e150);
    for (size, fits) in [
        (1usize, limits::fits::<u8> as fn(usize) -> bool),
        (8, limits::fits::<f64>),
        (32, limits::fits::<[f64; 4]>),
    ] {
        let max = limits::MAX_ALLOC_BYTES / size;
        assert!(fits(0) && fits(1) && fits(max));
        assert!(!fits(max + 1), "size {size}");
        assert!(!fits(usize::MAX) && !fits((usize::MAX / size).saturating_add(1)));
    }
    assert!(
        limits::fits::<()>(limits::MAX_ALLOC_BYTES)
            && !limits::fits::<()>(limits::MAX_ALLOC_BYTES + 1)
    );
    for n in [0usize, 1, 7, 1000] {
        let v = limits::try_filled(n, 2.5).unwrap();
        assert_eq!((v.len(), v.iter().all(|x| *x == 2.5)), (n, true));
    }
    assert!(limits::try_filled(limits::MAX_ALLOC_BYTES / 8 + 1, 0.0).is_none());
    assert!(limits::try_filled(usize::MAX, 0u8).is_none());
    let mut buf = vec![1.0; 3];
    assert!(limits::try_reserve_total(&mut buf, 100));
    assert!(buf.capacity() >= 100 && buf == [1.0; 3]);
    assert!(!limits::try_reserve_total(&mut buf, usize::MAX));
    assert!(!limits::exceeds_coordinate_bound(1.0e150));
    assert!(limits::exceeds_coordinate_bound(1.0e150 * (1.0 + 1e-15)));
    assert!(limits::exceeds_coordinate_bound(-1.0e151));
    assert!(!limits::exceeds_coordinate_bound(f64::MAX));
    assert!(
        !limits::exceeds_coordinate_bound(f64::INFINITY)
            && !limits::exceeds_coordinate_bound(f64::NAN)
    );
}

/// A matrix of `r x c` is zero-filled with those dimensions, `row(i)` is exactly the `i`th
/// run of `c` entries of the row-major store, `row_mut` changes that row and no other, an
/// index past the end has no row, a size past the matrix limit is refused by `try_new`, and
/// `from_row_major` keeps its data in order.
#[test]
fn matrices_are_row_major_blocks() {
    let mut r = Rng(39);
    for _ in 0..CASES {
        let (rows, cols) = ((r.next_u64() % 7) as usize, (r.next_u64() % 7) as usize);
        let m = Matrix::new(rows, cols);
        assert_eq!(
            (m.num_rows(), m.num_columns(), m.as_slice().len()),
            (rows, cols, rows * cols)
        );
        assert!(m.as_slice().iter().all(|x| *x == 0.0));
        let data: Vec<f64> = (0..rows * cols).map(|_| r.int(99) as f64).collect();
        let mut m = Matrix::from_row_major(rows, cols, data.clone()).unwrap();
        for i in 0..rows {
            assert_eq!(m.row(i).unwrap(), &data[i * cols..(i + 1) * cols]);
            for j in 0..cols {
                assert_eq!(m.at(i, j).unwrap(), data[i * cols + j]);
            }
        }
        assert!(m.row(rows).is_none() && m.at(rows, 0).is_err() && m.at(0, cols).is_err());
        if rows > 0 {
            let k = (r.next_u64() as usize) % rows;
            for e in m.row_mut(k).unwrap() {
                *e += 1000.0;
            }
            for i in 0..rows {
                for j in 0..cols {
                    let want = data[i * cols + j] + if i == k { 1000.0 } else { 0.0 };
                    assert_eq!(m.at(i, j).unwrap(), want);
                }
            }
        }
        assert!(m.row_mut(rows).is_none());
        // Transposed twice is the matrix itself; once swaps the indices.
        let copy = m.clone();
        if rows > 0 && cols > 0 {
            m.transpose().unwrap();
            assert_eq!((m.num_rows(), m.num_columns()), (cols, rows));
            for i in 0..rows {
                for j in 0..cols {
                    assert_eq!(m.at(j, i).unwrap(), copy.at(i, j).unwrap());
                }
            }
            m.transpose().unwrap();
            assert_eq!(m.as_slice(), copy.as_slice());
        }
    }
    assert!(Matrix::try_new(usize::MAX, 2).is_err());
    assert!(Matrix::try_new(1 << 20, 1 << 20).is_err());
    assert_eq!(Matrix::try_new(3, 4).unwrap().as_slice().len(), 12);
    assert!(Matrix::from_row_major(2, 2, vec![1.0; 3]).is_err());
    let mut m = Matrix::new(3, 3);
    m.make_identity().unwrap();
    assert_eq!(m.as_slice(), [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]);
    assert!(m.is_symmetric());
}

/// An open parameter range is sampled over a window of half-width 33 about the origin (the
/// `Sample` rule), a half-line from its end by twice that when the window about the origin
/// does not already reach it, a bounded range as it is; the linear rule uses the reach.
#[test]
fn working_ranges_of_open_domains() {
    assert_eq!(Clamp::Sample.half_width(), 33.0);
    let w = ParamDomain::Unbounded.working(Clamp::Sample);
    assert_eq!((w.min(), w.max()), (-33.0, 33.0));
    let w = ParamDomain::at_least(100.0).unwrap().working(Clamp::Sample);
    assert_eq!((w.min(), w.max()), (100.0, 166.0));
    // A start inside the window about the origin: the window of width 66 from the start.
    let w = ParamDomain::at_least(-10.0).unwrap().working(Clamp::Sample);
    assert_eq!((w.min(), w.max()), (-10.0, 56.0));
    // A start below the window: the window about the origin is inside the domain.
    let w = ParamDomain::at_least(-100.0)
        .unwrap()
        .working(Clamp::Sample);
    assert_eq!((w.min(), w.max()), (-33.0, 33.0));
    let w = ParamDomain::at_most(10.0).unwrap().working(Clamp::Sample);
    assert_eq!((w.min(), w.max()), (-56.0, 10.0));
    let w = ParamDomain::at_most(-100.0).unwrap().working(Clamp::Sample);
    assert_eq!((w.min(), w.max()), (-166.0, -100.0));
    let e = scx_num::extent1d::Extent1d::new(-2.0, 5.0).unwrap();
    let w = ParamDomain::Bounded(e).working(Clamp::Sample);
    assert_eq!((w.min(), w.max()), (-2.0, 5.0));
    let reach = scx_num::domain::Reach::new(1000.0).unwrap();
    let w = ParamDomain::Unbounded.working(Clamp::Linear(reach));
    assert_eq!((w.min(), w.max()), (-1000.0, 1000.0));
    // The squared rule is the largest root not past the reach.
    let h = Clamp::Squared(reach).half_width();
    assert!(h * h <= 1000.0 && h.next_up() * h.next_up() > 1000.0);
    assert!(
        scx_num::domain::Reach::new(0.0).is_none()
            && scx_num::domain::Reach::new(f64::NAN).is_none()
    );
}

/// Row `i`, column `j`: the `i`th component of the image of axis `j`.
fn axes_matrix(m: &Affine) -> [[f64; 3]; 3] {
    let cols = [m.x_axis(), m.y_axis(), m.z_axis()].map(Vec3::to_array);
    [0, 1, 2].map(|i| [0, 1, 2].map(|j| cols[j][i]))
}
