// Written for solidcorex. Apache-2.0.
//! PF2678 (SolidCraft's `moving_component_with_planar_sweep_path_recomputes_twisted_cut_pattern`):
//! a hub cylinder of radius 15 and height 40 cut by a circle of radius 3 centred 2 off a
//! straight path along `+z`, twisted a half turn over the path's 40, then by its circular
//! pattern of four about the hub's axis. The circle reaches across the twist axis, so the
//! sweep is not the screw route's exact one: its wall is the procedural twisted sweep. Each
//! slice `z` of the tool is the disc of radius 3 at `(15 - 2 cos t, -2 sin t)`, `t = pi z / 40`
//! (the profile turned about the path), so the cut's volume is the integral of the lens of
//! that disc with the hub's, in closed form slice by slice.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::face_line_hits;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, UvSide};
use scx_check::{Class, Scope, Undecided};
use scx_curve::{Curve, Line};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Surface, TurnedHit, Turns, intersect_curve, read_as};

const HUB: f64 = 15.0;
const HEIGHT: f64 = 40.0;
const R: f64 = 3.0;
/// The profile's centre off the path.
const OFF: f64 = 2.0;

fn doc() -> Document {
    Document::default()
}

/// The hub: radius 15 from `z = 0` to `40` about `z`.
fn hub(doc: Document) -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    cylinder(
        &f,
        Length::from_mm(HUB),
        Length::from_mm(HEIGHT),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The groove's tool: the circle centred `(13, 0, 0)` swept up the line `x = 15` with a half
/// turn of twist.
fn tool(doc: Document) -> Brep {
    let from = Point3::new(HUB, 0.0, 0.0);
    let plane = Frame::new(from, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let profile = Region::new(
        vec![Segment::circle(Point2::new(-OFF, 0.0), R, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let path = Path::new(
        &[Piece::Line {
            from,
            to: Point3::new(HUB, 0.0, HEIGHT),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: PI,
        ..Shape::PLAIN
    });
    sweep(
        &profile,
        &plane,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The area of the lens of the circles of radii `a` and `b` whose centres are `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        let r = a.min(b);
        return PI * r * r;
    }
    let ca = ((d * d + a * a - b * b) / (2.0 * d * a)).clamp(-1.0, 1.0);
    let cb = ((d * d + b * b - a * a) / (2.0 * d * b)).clamp(-1.0, 1.0);
    let k = (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b);
    a * a * fmath::acos(ca) + b * b * fmath::acos(cb) - 0.5 * k.max(0.0).sqrt()
}

/// The tool's volume inside the hub: Simpson's rule on the slice lens (smooth: the disc's
/// centre stays 13 to 17 from the axis, clear of 12 and 18 where the lens has a kink).
fn cut_volume() -> f64 {
    let n = 4000;
    let h = HEIGHT / f64::from(n);
    let slice = |z: f64| {
        let t = PI * z / HEIGHT;
        let (sin, cos) = fmath::sin_cos(t);
        let d = fmath::hypot(HUB - OFF * cos, OFF * sin);
        lens(HUB, R, d)
    };
    let mut s = slice(0.0) + slice(HEIGHT);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        s += w * slice(f64::from(i) * h);
    }
    s * h / 3.0
}

/// The volume and its stated error, measured to `1e-6` of itself.
fn volume(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-6).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.error.volume)
}

fn turned(b: &Brep, angle: f64, doc: Document) -> Brep {
    let a = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), angle).unwrap();
    let mut d = b.edit();
    d.transform(&a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// The single cut, then the pattern's three turned copies: each built, and of the closed-form
/// volume within the measure's stated error plus `1e-9` of it (the walls are nets within
/// 5e-6 of their definition, which the closed form does not see; measured 1.1e-10 of the
/// volume off per cut). The wall is one face round the tube, its seam at the profile's start;
/// the hub's wall cuts it into pieces on both sides of the seam, which the subtraction joins
/// again across the seam with the section pcurves imprint certified, moved by the period the
/// procedural surface records (before PF2678: "a new loop needs a fitted pcurve"). The first
/// cut passes the full check as one solid; its undecided pairs are only those of the twisted
/// wall the checker does not intersect yet (PF2671), as the tool's own are. The full check
/// of the patterned bodies is left out for time (10 to 40 s each on the test profile, SD
/// row filed with PF2678).
#[test]
fn a_hub_cut_by_a_twisted_circle_off_its_path_and_its_pattern_is_the_closed_form() {
    let doc = doc();
    let tool = tool(doc);
    let one = cut_volume();
    let mut body = hub(doc);
    for k in 0..4 {
        let t = if k == 0 {
            tool.clone()
        } else {
            turned(&tool, FRAC_PI_2 * f64::from(k), doc)
        };
        body = boolean(&body, &t, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("cut {k}: {e}"))
            .body;
        if k == 0 {
            let check = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(check.list.is_empty(), "{check:?}");
            assert_eq!(check.class, Class::Solid);
            assert!(
                check.undecided.iter().all(|u| matches!(
                    u,
                    Undecided::SsiRefused { cause, .. } if cause.name() == "ssi_procedural"
                )),
                "{check:?}"
            );
        }
        let want = PI * HUB * HUB * HEIGHT - f64::from(k + 1) * one;
        let (got, err) = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want + err,
            "cut {k}: {got} vs {want} (stated error {err:e})"
        );
    }
}

/// PF9299: a line meets the twisted wall of the first cut on both sides of the wall's seam. The
/// place `(pi / 20, -0.7)` is on the face, a turn before what the wall's net and its generator
/// give; both lines through it, along x and along y, were answered with no meeting at all. And
/// the window a ten-billionth past the seam is read like one that ends on it.
#[test]
fn a_line_meets_a_twisted_wall_on_both_sides_of_its_seam() {
    let doc = doc();
    let body = boolean(
        &hub(doc),
        &tool(doc),
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let q = Point2::new(PI / 20.0, -0.7);
    let on: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .filter(|f| f.contains_uv(q) == Some(UvSide::Inside))
        .collect();
    let [face] = on.as_slice() else {
        panic!("{} faces at the place", on.len());
    };
    let from = face.surface().point(q);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let along = [
        (Vec3::new(1.0, 0.0, 0.0), 0.843_988_018),
        (Vec3::new(0.0, 1.0, 0.0), 5.940_343_780),
    ];
    for (d, other) in along {
        let near = |ts: &[f64]| {
            assert_eq!(ts.len(), 2, "{d:?}: {ts:?}");
            assert!(ts[0].abs() < 1e-4, "{d:?}: {ts:?}");
            assert!((ts[1] - other).abs() < 1e-4, "{d:?}: {ts:?}");
        };
        // Those of the line that lie on the face, `q` among them.
        let hits = face_line_hits(&body, face.id(), from, d, &mut budget, &stop).unwrap();
        assert!(hits.iter().any(|h| h.t.abs() < 1e-4), "{d:?}: {hits:?}");
        for past in [0.0, 1e-10] {
            let window = Extent2d::from_bounds(0.0, -0.88, PI, past).unwrap();
            let turns = Turns::of(face.surface(), &window).unwrap();
            let zone = body.resolution().zone().mm();
            let (net, _) = read_as(
                face.surface(),
                turns.window(),
                zone,
                Proofs::Prove,
                &mut budget,
                &stop,
            )
            .unwrap();
            let line = Curve::Line(Line::new(from, d).unwrap());
            let reach = Extent1d::new(-10.0, 10.0).unwrap();
            let found = intersect_curve(
                &line,
                &reach,
                &net,
                turns.window(),
                body.resolution(),
                &mut budget,
                &stop,
            )
            .unwrap();
            let mut ts: Vec<f64> = turns
                .hits(found, body.resolution(), |_| 0)
                .unwrap()
                .into_iter()
                .filter_map(|h| match h {
                    TurnedHit::Point { t, uv, .. } => {
                        assert!((-0.88..=past).contains(&uv.y), "{uv:?}");
                        Some(t)
                    }
                    TurnedHit::Overlap { .. } => None,
                })
                .collect();
            ts.sort_by(f64::total_cmp);
            near(&ts);
        }
    }
}
