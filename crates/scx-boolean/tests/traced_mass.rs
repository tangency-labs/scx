// Written for solidcorex. Apache-2.0.
//! The certified volume of bodies bounded by traced sections. A cylinder along `z`, off the
//! axis, cuts a sphere, a torus and a frustum about the same axis; their walls meet in curves
//! the general intersector marches into polylines of many `C^0` knots, and each loop crosses
//! the other surface's seam (the sphere's meridian, the torus's meridian through its vertex
//! and the cone's ruling all lie on `+x`, inside the cylinder's disk).
//!
//! The common part is the points over the cylinder's disk `D` (centre `(d, 0)`, radius `r`)
//! under the other solid's height `h(rho)` at `rho = |(x, y)|`, so its volume is
//! `integral_D h(rho) dA`. In polar form about the disk's centre, `rho^2 = d^2 + q^2 +
//! 2 d q cos phi`, the integrand is smooth and periodic in `phi` (the disk keeps clear of the
//! axis and of where `h` meets zero), so the trapezoid rule in `phi` and Gauss-Legendre in
//! `q` both converge geometrically: the quadrature is the truth to far below the marched
//! section's accuracy, to which the volumes are judged (as in `crossed_cylinders`).
//!
//! Each body must pass the contract with its shells' signs certified (the volume enclosure
//! settles beside the traced edges and across the seams), and its enclosure, refined to a
//! width of `1e-6` of the volume plus what the trims state ([`stated`]), must hold the body's
//! own volume estimate.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, Settle, enclose_volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The cylinder of radius `r` along `z` about `(d, 0)`, from `z0` for `height`, its seam
/// ruling on the side `seam`.
fn post(d: f64, r: f64, (z0, height): (f64, f64), seam: [f64; 3], doc: Document) -> Brep {
    made::cylinder(&frame([d, 0.0, z0], Z, seam), mm(r), mm(height), &doc)
        .unwrap()
        .body
}

/// `integral_D h(rho) dA` over the disk of radius `r` about `(d, 0)`.
fn over_disk(d: f64, r: f64, h: impl Fn(f64) -> f64) -> f64 {
    // Gauss-Legendre on [-1, 1] by Newton on `P_n`.
    let n = 48;
    let nodes: Vec<(f64, f64)> = (0..n)
        .map(|i| {
            let mut x = fmath::cos(PI * (f64::from(i) + 0.75) / (f64::from(n) + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = f64::from(k);
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = f64::from(n) * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect();
    let m = 512;
    let mut sum = 0.0;
    for k in 0..m {
        let phi = 2.0 * PI * f64::from(k) / f64::from(m);
        let c = fmath::cos(phi);
        for &(x, w) in &nodes {
            let q = 0.5 * r * (x + 1.0);
            let rho = (d * d + q * q + 2.0 * d * q * c).sqrt();
            sum += w * 0.5 * r * q * h(rho);
        }
    }
    sum * 2.0 * PI / f64::from(m)
}

/// The intersection of `a` and `b`, passed by the contract (which certifies every shell's
/// volume sign).
fn common(a: &Brep, b: &Brep, doc: Document) -> Brep {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Intersect, &mut cx)
        .unwrap_or_else(|e| panic!("intersect: {e:?}"))
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract: {e:?}"));
    body
}

/// The volume the body's trims leave open (`QK3c`), read from its records: a use recorded
/// within `b` of its edge's curve, which is recorded within `e` of the true intersection, may
/// stand that far off the face's true boundary, which moves the face's flux by at most that
/// width times the use's length times the body's size. Zero for a body of exact trims.
fn stated(body: &Brep) -> f64 {
    let size = body.bounding_box().map_or(0.0, |b| b.max_length());
    let accuracy = RelAccuracy::new(1e-6).unwrap();
    let mut open = 0.0;
    for f in body.faces() {
        for l in f.loops() {
            for u in l.uses() {
                let Some(b) = u.bound() else { continue };
                let e = u.edge();
                let w = b.acc.reveal_length().mm()
                    + e.accuracy().map_or(0.0, |r| r.acc.reveal_length().mm());
                let len =
                    scx_mass::edge_length(e, accuracy, &mut Budget::unlimited(), &Stop::new())
                        .unwrap();
                open += w * (len.value + len.error) * size;
            }
        }
    }
    open
}

/// The body's volume against `want` (to the marched section's accuracy), and its certified
/// enclosure, refined to `1e-6` of it plus what the trims state, holding its own estimate.
fn judge(body: &Brep, want: f64, what: &str) {
    let got = scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (got - want).abs() <= 1e-5 * want,
        "{what}: {got} against {want}"
    );
    let width = 1e-6 * want + stated(body);
    let e = enclose_volume(body, width, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(e.settle, Settle::Reached, "{what}: {e:?}");
    assert!(e.lo <= got && got <= e.hi, "{what}: {got} outside {e:?}");
}

#[test]
fn a_post_through_a_sphere() {
    let (big, d, r) = (2.0, 1.0, 0.6);
    let doc = Document::default();
    let ball = made::sphere(&frame([0.0; 3], Z, X), mm(big), &doc)
        .unwrap()
        .body;
    let body = common(&ball, &post(d, r, (-3.0, 6.0), X, doc), doc);
    let want = over_disk(d, r, |rho| 2.0 * (big * big - rho * rho).sqrt());
    judge(&body, want, "sphere");
}

#[test]
fn a_post_through_a_torus() {
    let (major, minor, d, r) = (3.0, 1.0, 3.0, 0.5);
    let doc = Document::default();
    let ring = made::torus(&frame([0.0; 3], Z, X), mm(major), mm(minor), &doc)
        .unwrap()
        .body;
    let body = common(&ring, &post(d, r, (-2.0, 4.0), X, doc), doc);
    let want = over_disk(d, r, |rho| {
        2.0 * (minor * minor - (rho - major) * (rho - major)).sqrt()
    });
    judge(&body, want, "torus");
}

#[test]
fn a_post_through_a_cone() {
    let (base, top, height, d, r) = (3.0, 0.5, 3.0, 1.5, 0.7);
    let doc = Document::default();
    let cone = made::cone(
        &frame([0.0; 3], Z, X),
        [mm(base), mm(top)],
        mm(height),
        &doc,
    )
    .unwrap()
    .body;
    let body = common(&cone, &post(d, r, (-1.0, 5.0), X, doc), doc);
    let want = over_disk(d, r, |rho| height * (base - rho) / (base - top));
    judge(&body, want, "cone");
}
