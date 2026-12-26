// Written for solidcorex. Apache-2.0.
//! The pin's #27998 (`chamfer_ends_at_a_pole_of_a_narrow_sphere_slice`, #7859): a chamfer on an
//! arc that ends at a pole of a sphere, its face a 30-degree slice. The track's inner wall: the
//! disc of radius 5 over the x axis from the pole to 136.398 degrees, a lip out to radius 7 from
//! there to the axis, turned 30 degrees about the x axis. At the pole the section square to the
//! edge holds the meridian a quarter turn round from the edge's, 60 degrees outside the face.
//!
//! What the chamfer of distance `d` takes off is the pin test's closed form
//! ([`chamfer_at_pole_volume`]): every section square to the edge holds the sphere's centre and
//! the plane's normal, so it is one section turned about that normal, integrated by Simpson's
//! rule in polar coordinates. Its foot on the sphere is `d` round it from the edge (Brett's
//! ruling D59, row `PF5783`); the pin's test and its built bodies take the chord `d` (pin cases
//! `pt-68829d71fe5d5c98` and `pt-e2e8f591029a1450`, volumes 52.706519 and 48.736751), docs/12
//! `chamfer-section-chord-setback`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// How far the kernel's own claims let the volume of `out` lie from that of its exact faces:
/// each face the blend made (one `body` lacks) off by its claimed distance over its area. The
/// chamfer's face is a net fitted to the exact cone its sections sweep (every section holds
/// the sphere's centre and the plane's normal); the faces it meets are the body's own exact
/// sphere, planes and cone, so the volume they bound is the cone's to the net's distance.
fn claimed_off(out: &Brep, body: &Brep) -> f64 {
    let zone = out.resolution().zone().mm();
    out.faces()
        .filter(|f| body.face(f.id()).is_none())
        .map(|f| {
            let claim = f.accuracy().map_or(zone, |a| a.length().mm().max(zone));
            let (mut s, mut b, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
            claim
                * face_area(f, RelAccuracy::new(1e-11).unwrap(), &mut s, &mut b, &stop)
                    .unwrap()
                    .value
        })
        .sum()
}

/// The polar angle where the disc's arc ends and the lip starts.
const END: f64 = 136.398;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pin's profile in the world xy plane, turned 30 degrees about the x axis. The profile is
/// drawn in a frame whose x axis is the world y and whose y axis (the turn's axis) is the world
/// x, so a profile point `(X, Y)` is the frame point `(Y, X)`; the swap mirrors it, so the
/// world's counter-clockwise arcs are clockwise here.
fn slice() -> Brep {
    let end = END.to_radians();
    let (s, c) = fmath::sin_cos(end);
    let at = |x: f64, y: f64| Point2::new(y, x);
    let o = at(0.0, 0.0);
    let sides = vec![
        Segment::arc(o, at(5.0, 0.0), at(5.0 * c, 5.0 * s), Sense::Reversed),
        Segment::line(at(5.0 * c, 5.0 * s), at(7.0 * c, 7.0 * s)),
        Segment::arc(o, at(7.0 * c, 7.0 * s), at(-7.0, 0.0), Sense::Reversed),
        Segment::line(at(-7.0, 0.0), at(5.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let on = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let turn = Turn::Partial {
        from: 0.0,
        to: 30f64.to_radians(),
    };
    scx_make::revolve(&region, &on, turn, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge where the sphere meets the slice's turned cap: its middle on the sphere of radius 5
/// and on the plane through the x axis at 30 degrees (the lip's circle, also on the sphere,
/// has its middle at 15 degrees).
fn turned_edge(b: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                let tan30 = fmath::tan(30f64.to_radians());
                ((q - Point3::new(0.0, 0.0, 0.0)).length() - 5.0).abs() < 1e-9
                    && q.z.abs() > 0.1
                    && (q.z.abs() - q.y.abs() * tan30).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(
        found.len(),
        1,
        "one arc on the sphere off the profile's plane"
    );
    found[0]
}

/// The pin test's closed form (its `chamfer_at_pole_volume`): the volume a chamfer of
/// distance `d` takes off the edge where a sphere of radius `r` about the origin meets the
/// plane through the x axis at 30 degrees, on the body that profile turns 30 degrees towards
/// the plane at 0 degrees. A point `(r_s, z_s)` of the section turned by `phi` lies within the
/// 30 degrees where `sin phi >= sqrt(3) z_s / r_s`, and at a polar angle from the x axis no
/// more than `end` where `cos phi >= cos(end) |(r_s, z_s)| / r_s`: an interval of `phi` in
/// closed form, integrated against `r_s` over the section by Simpson's rule (200 panels each
/// way; 200 and 800 agree to 1e-7).
fn chamfer_at_pole_volume(r: f64, d: f64, end: f64) -> f64 {
    let sqrt3 = 3.0_f64.sqrt();
    let turn = |rs: f64, zs: f64| -> f64 {
        if rs <= 0.0 {
            return 0.0;
        }
        let low = fmath::asin((sqrt3 * zs / rs).min(1.0));
        let c = fmath::cos(end) * fmath::hypot(rs, zs) / rs;
        let high = (PI - low).min(fmath::acos(c.clamp(-1.0, 1.0)));
        (high - low).max(0.0)
    };
    let simpson = |n: usize, f: &dyn Fn(f64) -> f64, a: f64, b: f64| -> f64 {
        let h = (b - a) / n as f64;
        let sum: f64 = (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * f(a + i as f64 * h)
            })
            .sum();
        sum * h / 3.0
    };
    // the sphere's foot `d` round it from the edge (ruling D59, row `PF5783`; the pin's test
    // takes the chord, `2 asin(d / 2r)`)
    let a = d / r;
    let (ax, ay) = (r - d, 0.0);
    let (bx, by) = (r * fmath::cos(a), r * fmath::sin(a));
    let (nx, ny) = (ay - by, bx - ax);
    let c0 = ax * nx + ay * ny;
    let n = 200;
    simpson(
        n,
        &|psi: f64| {
            let (sp, cp) = fmath::sin_cos(psi);
            let chord = c0 / (cp * nx + sp * ny);
            simpson(
                n,
                &|rho: f64| {
                    let (rs, zs) = (rho * cp, rho * sp);
                    rs * turn(rs, zs) * rho
                },
                chord,
                r,
            )
        },
        0.0,
        a,
    )
}

/// #27998: the chamfer of 0.5 and of 1 on the arc ending at the pole builds, checks clean and
/// takes off the closed form to 1e-5 (the pin's bound), or to the kernel's claim for its fitted
/// net where that is wider ([`claimed_off`]).
#[test]
fn chamfer_ends_at_a_pole_of_a_narrow_sphere_slice() {
    let end = END.to_radians();
    let c = fmath::cos(end);
    // Pappus: the turn times the first moment of the profile about the x axis
    let whole = 30f64.to_radians() * (125.0 * (1.0 - c) + 343.0 * (1.0 + c)) / 3.0;
    let mut failed = Vec::new();
    for d in [0.5, 1.0] {
        let body = slice();
        let v0 = vol(&body);
        assert!(
            (v0 - whole).abs() < 1e-9 * whole,
            "d {d}: {v0} against {whole}"
        );
        let ask = BlendAsk {
            edges: vec![turned_edge(&body)],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let got = match with_cx(|cx| blend(&body, &[ask], cx)) {
            Ok(done) => done.done.body,
            Err(e) => {
                failed.push(format!("d {d}: {e:?}"));
                continue;
            }
        };
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
        let claim = claimed_off(&got, &body);
        let taken = v0 - vol(&got);
        let expected = chamfer_at_pole_volume(5.0, d, end);
        // the pin's bound, or the fitted net's own claim where that is wider
        let off = claim.max(1e-5);
        if class != Class::Solid || (taken - expected).abs() > off {
            failed.push(format!(
                "d {d}: {class:?}, took {taken}, expected {expected}, off {off:e}"
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
