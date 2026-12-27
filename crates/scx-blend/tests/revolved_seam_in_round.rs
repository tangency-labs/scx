// Written for solidcorex. Apache-2.0.
//! The seam of a surface of revolution parts no round that runs over it (row `PF9758`; Brett,
//! 12-22: a support's seam does not split a blend).
//!
//! A thin spindle on x enters a thick one on z (each the arc through its tips and its ring, turned
//! about its axis; tips 20 from the middle, rings 5 and 3): two closed valleys, at x > 0 and at
//! x < 0. The thin spindle's seam crosses each valley once. The thick one's crosses the valley at
//! x > 0 twice, above the thin spindle and below it, while it stands within 35.1 degrees of x, and
//! neither valley past that. The body has five faces however the seams stand: the thick spindle,
//! the thin one's two tips, and one round in each valley.
//!
//! The volume a round adds is an integral with no kernel in it: over the ball's centres `c` (one
//! ball radius off both spindles, followed round the valley), the part of the plane square to
//! their curve between the ball and the spindles, each `dA` counted `1 - k . (p - c)` times, `k`
//! the curve's curvature vector (512 by 32, 1024 by 48 and 2048 by 64 points agree to 1e-14).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// What the round of radius 1 adds in one valley.
const FILL: f64 = 1.466_711_181_455_87;

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The spindle about `axis`, `ring` in radius at its middle, its tips 20 from there, its seam
/// `turn` degrees round from `from`.
fn spindle(axis: Vec3, from: Vec3, turn: f64, ring: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let out = from * c + axis.cross(from) * s;
    let (lo, hi) = (Point2::new(0.0, -20.0), Point2::new(0.0, 20.0));
    let major = (400.0 - ring * ring) / (2.0 * ring);
    let arc = Segment::arc(Point2::new(-major, 0.0), lo, hi, Sense::Forward);
    let region = Region::new(vec![arc, Segment::line(hi, lo)], vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, out.cross(axis), out).unwrap();
    revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The two spindles joined, their seams at `thick` and `thin` degrees, moved by `by`.
fn crossed(thick: f64, thin: f64, by: Option<&Affine>, proofs: Proofs) -> Brep {
    let a = spindle(Vec3::Z, Vec3::X, thick, 5.0);
    let b = spindle(Vec3::X, Vec3::Y, thin, 3.0);
    let body = with_cx(proofs, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    match by {
        None => body,
        Some(by) => {
            let doc = Document::default();
            let mut d = body.edit();
            d.transform(by, &doc).unwrap();
            d.finish(&doc).unwrap().0
        }
    }
}

/// The valleys' edges: those between two faces.
fn valleys(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        .filter(|e| {
            let f: Vec<_> = e.fins().map(|f| f.face).collect();
            matches!(f[..], [a, b] if a != b)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    volume(b, acc, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn cut(b: &Brep, r: f64, section: Section, proofs: Proofs) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: valleys(b),
        size: Size::Radius(Length::from_mm(r)),
        section,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The valleys of the body with its seams at `thick` and `thin` rounded 1: five faces and the
/// integral's volume, and nothing the full check finds.
fn whole_rounds(thick: f64, thin: f64, by: Option<&Affine>, proofs: Proofs) {
    let at = format!("{proofs:?}, seams at {thick} and {thin}");
    let b = crossed(thick, thin, by, proofs);
    assert_eq!(b.faces().len(), 3, "{at}: the body");
    let got = cut(&b, 1.0, Section::Circle, proofs).unwrap_or_else(|e| panic!("{at}: {e}"));
    assert_eq!(got.faces().len(), 5, "{at}: one round a valley");
    let (made, want) = (vol(&got), vol(&b) + 2.0 * FILL);
    // the round's net stands off it by at most the approximation tolerance, 1e-5, over the two
    // rounds' area of about 60: 6e-4 at the most. Made, the sampled one misses by 2e-6 and the
    // certified one by 1e-9
    let allowed = if proofs == Proofs::Prove { 1e-7 } else { 2e-5 };
    assert!((made - want).abs() < allowed, "{at}: {made}, not {want}");
    let report = with_cx(proofs, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{at}: {:?}", report.list);
}

/// The thick spindle's seam crosses one valley twice, at its middle and to each side.
#[test]
fn a_seam_that_crosses_a_valley_twice_parts_no_round() {
    for thick in [0.0, 10.0, -25.0] {
        whole_rounds(thick, 40.0, None, Proofs::Sample);
    }
    whole_rounds(10.0, 40.0, None, Proofs::Prove);
}

/// The same body turned, mirrored and far from the origin.
#[test]
fn moved_or_mirrored_a_seam_parts_no_round() {
    let axis = Vec3::new(1.0, 2.0, 3.0);
    for by in [
        Affine::rotation(Point3::ORIGIN, axis, 0.7).unwrap(),
        Affine::reflection(Point3::ORIGIN, axis).unwrap(),
        Affine::translation(Vec3::new(4000.0, -3000.0, 2000.0)),
    ] {
        whole_rounds(10.0, 40.0, Some(&by), Proofs::Sample);
    }
}
