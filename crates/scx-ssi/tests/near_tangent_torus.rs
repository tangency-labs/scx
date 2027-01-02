// Written for solidcorex. Apache-2.0.
//! A plane through a ring torus's centre, tilted to almost touch it (#1968): a torus of
//! radii `R` and `0.28 R - g` cut by the plane whose normal leans `asin 0.28` from its axis.
//! At `g = 0` the plane touches the tube at two points and cuts it in two circles crossing
//! there; at `g = 2e-5` the two curves pass each other near those points, crossing the tube at
//! an angle of a few 1e-4. The Full body check asks these pairs, over about these extents and
//! accuracies, on the torus cut by a cylinder along that normal.
//!
//! The march's proof through the traced points kept a few spans there at a bound past the one
//! asked, was refused for them, and the cubic through every traced point was written instead:
//! 207,646 pieces a curve at `R` 800 and 291,226 at 2,000, both past the bound asked as well.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::{CurveBound, OnSurface, Traced, intersect};
use scx_surface::{Plane, Surface, Torus};

/// What the check asks of the trace, in mm.
const WITHIN: f64 = 6.25e-7;

/// The plane's direction in the `xz` plane; its other one is along `y`.
const ACROSS: [f64; 3] = [0.96, 0.0, -0.28];

/// A torus of major radius `major` whose tube is `gap` short of touching the plane.
#[derive(Clone, Copy)]
struct Shape {
    major: f64,
    gap: f64,
}

impl Shape {
    fn minor(self) -> f64 {
        0.28 * self.major - self.gap
    }
}

/// The torus against the half of the plane on one side of its `ACROSS` line (`upper`, the
/// positive one), from beside the places the curves pass each other at, asked to `within` mm.
fn traced(shape: Shape, within: f64, upper: bool) -> Traced {
    let mm = Length::from_mm;
    let major = shape.major;
    let torus = Torus::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        mm(major),
        mm(shape.minor()),
        Sense::Forward,
    )
    .unwrap();
    // Half the curves' distance apart there, as the body's faces end: 0.324 mm at `R` 800 and
    // `g` 2e-5, and as the root of both.
    let edge = 0.32438 * (major / 800.0).sqrt() * (shape.gap / 2e-5).sqrt();
    let turn = 1.157 * edge / (core::f64::consts::TAU * major);
    let [x, y, z] = ACROSS;
    let plane = Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(-0.28, 0.0, -0.96),
            Vec3::new(x, y, z),
        )
        .unwrap(),
    );
    let over_torus = Extent2d::from_bounds(turn, 0.0, 1.0 - turn, 1.0).unwrap();
    let far = 1.28 * major;
    let (lo, hi) = if upper { (edge, far) } else { (-far, -edge) };
    let over_plane = Extent2d::from_bounds(-major, lo, major, hi).unwrap();
    intersect(
        &Surface::Torus(torus),
        &over_torus,
        &Surface::Plane(plane),
        &over_plane,
        [Accuracy::new(mm(4.1e-6)).unwrap(); 2],
        Resolution::new(mm(1e-5)).unwrap(),
        mm(within),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The torus's signed distance at `p`, and its gradient.
fn torus_at(p: Vec3, shape: Shape) -> (f64, Vec3) {
    let rho = hypot(p.x, p.y);
    let out = Vec3::new(p.x / rho, p.y / rho, 0.0);
    let d = out * (rho - shape.major) + Vec3::Z * p.z;
    (d.length() - shape.minor(), d / d.length())
}

/// How far `p` lies from the plane, and from there to the section along the plane, by
/// Newton's method on the torus's distance: read from the two surfaces' own equations.
fn off(p: [f64; 3], shape: Shape) -> f64 {
    let [x, y, z] = p;
    let normal = Vec3::new(0.28, 0.0, 0.96);
    let p = Vec3::new(x, y, z);
    let foot = p - normal * p.dot(normal);
    let mut q = foot;
    for _ in 0..4 {
        let (d, grad) = torus_at(q, shape);
        let along = grad - normal * grad.dot(normal);
        q -= along * (d / along.dot(along));
    }
    hypot((p - foot).length(), (q - foot).length())
}

/// The one branch: its pieces and the distance it claims, held to the section itself.
fn read(t: &Traced, shape: Shape, within: f64) -> (usize, f64) {
    let [b] = &t.branches[..] else {
        panic!("{} branches", t.branches.len());
    };
    // No fallback was written, so none is owed.
    assert!(t.owed.is_none(), "{:?}", t.owed);
    let CurveBound::ToIntersection(claim) = b.certificate.curve else {
        panic!("a crossing: {:?}", b.certificate.curve);
    };
    for on in &b.certificate.on_surface {
        assert!(
            matches!(on, OnSurface::Within(l) if l.mm() <= within),
            "{on:?}"
        );
    }
    let mut knots = b.curve.knots().to_vec();
    knots.dedup();
    let worst = knots
        .windows(2)
        .flat_map(|w| {
            [0.0, 0.25, 0.5, 0.75].map(|x| {
                let t = w.first().unwrap() * (1.0 - x) + w.last().unwrap() * x;
                off(b.curve.point(t, Approach::Above).unwrap(), shape)
            })
        })
        .fold(0.0, f64::max);
    assert!(
        worst <= claim.mm(),
        "{worst:e} off the section, claimed {claim:?}"
    );
    (knots.len() - 1, claim.mm())
}

/// The few loose spans split on past the usual depth reach the bound asked, on both halves,
/// with about as many pieces as the body's own edge there (1,133).
#[test]
fn a_nearly_touching_torus_is_traced_to_the_bound_asked_in_few_pieces() {
    let shape = Shape {
        major: 800.0,
        gap: 2e-5,
    };
    for upper in [false, true] {
        let t = traced(shape, WITHIN, upper);
        let (pieces, claim) = read(&t, shape, WITHIN);
        assert!(claim <= WITHIN, "{upper}: {claim:e}");
        assert!(pieces < 2_000, "{upper}: {pieces} pieces");
    }
}

/// Where the rounding over the crossing angle keeps every proof past the bound asked, the
/// march's branch is the one written, and its certificate says the distance it reached: past
/// the one asked, and never under the curve's true distance ([`read`]).
#[test]
fn a_trace_the_rounding_keeps_past_the_bound_asked_says_what_it_reached() {
    let shape = Shape {
        major: 2_000.0,
        gap: 2e-5,
    };
    for upper in [false, true] {
        let t = traced(shape, WITHIN, upper);
        let (pieces, claim) = read(&t, shape, WITHIN);
        // The dense cubic claimed 2.1e-5 in 291,226.
        assert!(claim > WITHIN && claim < 2e-6, "{upper}: {claim:e}");
        assert!(pieces < 20_000, "{upper}: {pieces} pieces");
    }
}

/// A branch past both the bound asked and the run's rounding floor is still the one written
/// where the dense cubic claims more (1.6e-5 here, in hundreds of thousands of pieces), with the distance it
/// reached: whoever reads the certificate sees that it missed.
#[test]
fn the_closer_of_two_traces_that_miss_the_bound_asked_is_kept_with_its_distance() {
    let (shape, within) = (
        Shape {
            major: 2_000.0,
            gap: 5e-5,
        },
        1.5e-7,
    );
    let t = traced(shape, within, false);
    let (pieces, claim) = read(&t, shape, within);
    assert!(claim > within && claim < 1.5e-6, "{claim:e}");
    assert!(pieces < 80_000, "{pieces} pieces");
}
