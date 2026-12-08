// Written for solidcorex. Apache-2.0.
//! PF1930 (pin #2349, `issue_2349_closed_angle`): the closed Turn. A teardrop prism's top rim
//! is one closed edge (the pin's one cubic (0, 0) (20, -10) (20, 10) (0, 0), here its two
//! halves joined into one wall) that meets itself at an angle at the tip. The pin rounds it:
//! the round meets itself on a mitre, as two rounds turning at a side edge do, 5 faces, its
//! side vertex where the rail on the wall crosses the wall's seam, at (0, 0, 10 - r) (the wall
//! is upright, so the rail is at the ball centre's height).
//!
//! scx builds it as the pin does (row PF1930): the edge is split at its middle first (the pin's
//! `need_split`), so the corner is an ordinary Turn of two edges, and the rails on the wall
//! leave across the wall's sharp seam with itself.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The teardrop prism, 10 tall, and its top rim.
fn teardrop() -> (Brep, EdgeId) {
    let doc = Document::default();
    let q = |x: f64, y: f64| Point2::new(x, y);
    // the pin's one cubic, split at its middle by de Casteljau
    let spans = vec![
        Segment::Cubic {
            start: q(0.0, 0.0),
            c1: q(10.0, -5.0),
            c2: q(15.0, -2.5),
            end: q(15.0, 0.0),
        },
        Segment::Cubic {
            start: q(15.0, 0.0),
            c1: q(15.0, 2.5),
            c2: q(10.0, 5.0),
            end: q(0.0, 0.0),
        },
    ];
    let region = Region::new(spans, vec![], doc.resolution()).unwrap();
    let body = extrude_joined(
        &region,
        &[vec![false, true]],
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.min()).z - 10.0).abs() < 1e-8
                    && (curve.point(interval.max()).z - 10.0).abs() < 1e-8
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (body, rim)
}

#[test]
fn the_teardrop_is_one_wall_and_one_closed_rim() {
    let (body, rim) = teardrop();
    assert_eq!(body.faces().count(), 3);
    let e = body.edge(rim).unwrap();
    assert_eq!(e.start().id(), e.end().id());
}

/// The pin's volumes of the rounded teardrop (pin 303f928276, `fillet_edges` with every
/// upstream fix, `brep_volume` at 1e-9): its 600 less the round's.
const PIN: [(f64, f64); 3] = [
    (0.5, 598.240391189480),
    (1.0, 593.157879373446),
    (1.5, 585.052260544318),
];

#[test]
fn a_teardrop_rim_round_meets_itself_on_a_mitre() {
    let (body, rim) = teardrop();
    for (r, pin) in PIN {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = vec![BlendAsk {
            edges: vec![rim],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let done = blend(&body, &asks, &mut cx).unwrap().done;
        // the two nets' mitre is sampled as the pin builds it (`Owed::MitreNet`), and nothing
        // else is owed: no retry
        assert!(
            !done.report.warnings.is_empty()
                && done.report.warnings.iter().all(|w| matches!(
                    w.kind,
                    WarningKind::Sampled {
                        owed: Owed::MitreNet
                    }
                )),
            "r {r}: {:?}",
            done.report.warnings
        );
        let out = done.body;
        let class = scx_check::check(&out, &mut cx, Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "r {r}");
        let v = volume(
            &out,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        // the pin's counts, and its volume to the two sampled mitre nets' agreement (5e-9 to
        // 1e-8 relative here)
        assert_eq!(
            (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ),
            (5, 8, 5),
            "r {r}"
        );
        assert!(
            (v - pin).abs() <= 1e-7 * pin,
            "r {r}: {v} against the pin's {pin}"
        );
        let side = Point3::new(0.0, 0.0, 10.0 - r);
        assert!(
            out.vertices().any(|v| (v.point() - side).length() <= 1e-9),
            "r {r}: no side vertex at the rail's crossing of the seam"
        );
    }
}

/// The teardrop's profile, the pin's one cubic with poles (0,0), (20,-10), (20,10), (0,0).
fn gamma(t: f64) -> (f64, f64) {
    let s = 1.0 - t;
    let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let p = [(0.0, 0.0), (20.0, -10.0), (20.0, 10.0), (0.0, 0.0)];
    b.iter()
        .zip(p)
        .fold((0.0, 0.0), |(x, y), (w, (px, py))| (x + w * px, y + w * py))
}

/// The in-plane distance from (x, y) to the profile over its parameters in [lo, hi]: the
/// nearest of 20000 samples, refined by golden section to rounding.
fn distance_to_profile(x: f64, y: f64, lo: f64, hi: f64) -> f64 {
    let d = |t: f64| {
        let (gx, gy) = gamma(t);
        fmath::hypot(gx - x, gy - y)
    };
    let n = 20000;
    let h = (hi - lo) / f64::from(n);
    let t0 = (0..=n)
        .map(|i| lo + h * f64::from(i))
        .min_by(|&a, &b| d(a).total_cmp(&d(b)))
        .unwrap();
    let (mut a, mut b) = ((t0 - h).max(lo), (t0 + h).min(hi));
    for _ in 0..200 {
        let m1 = a + (b - a) * 0.381_966_011_250_105;
        let m2 = a + (b - a) * 0.618_033_988_749_895;
        if d(m1) < d(m2) {
            b = m2;
        } else {
            a = m1;
        }
    }
    d(0.5 * (a + b))
}

/// How far `p` is from each end of the true round of radius r: the part over the profile's
/// first half (t in [0, 1/2]) and over its second. In each plane square to the profile the
/// round is the ball's circle, centred r inside the wall at z = 10 - r, so a point at in-plane
/// distance d from that half of the profile is |hypot(r - d, z - 10 + r) - r| from it.
fn off_the_ends(p: Point3, r: f64) -> (f64, f64) {
    let off = |d: f64| (fmath::hypot(r - d, p.z - 10.0 + r) - r).abs();
    (
        off(distance_to_profile(p.x, p.y, 0.0, 0.5)),
        off(distance_to_profile(p.x, p.y, 0.5, 1.0)),
    )
}

/// The pin's `closed_mitre_is_on_both_ends_of_the_round`: the mitre is where the round meets
/// itself, so every point of it is on both ends of the true round (`off_the_ends`), to the
/// mitre edge's own accuracy; the teardrop is symmetric about y = 0, so the mitre is on that
/// plane too.
#[test]
fn the_closed_mitre_is_on_both_ends_of_the_round() {
    let (body, rim) = teardrop();
    for r in [0.5, 1.0, 1.5] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = vec![BlendAsk {
            edges: vec![rim],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let out = blend(&body, &asks, &mut cx).unwrap().done.body;
        let side = Point3::new(0.0, 0.0, 10.0 - r);
        let v = out
            .vertices()
            .find(|v| (v.point() - side).length() <= 1e-9)
            .unwrap();
        let mitre = v
            .edges()
            .find(|e| {
                let w = if e.start().id() == v.id() {
                    e.end()
                } else {
                    e.start()
                };
                w.point().z > 10.0 - 1e-6
            })
            .expect("the mitre runs from the side vertex to the top face");
        let zone = out.resolution().zone().mm();
        let tol = mitre
            .accuracy()
            .map_or(zone, |a| a.acc.reveal_length().mm().max(zone));
        let EdgeShape::Curve { curve, interval } = mitre.shape() else {
            panic!("r {r}: the mitre is collapsed");
        };
        for i in 0..=32 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 32.0);
            let (first, second) = off_the_ends(p, r);
            assert!(
                first <= tol && second <= tol && p.y.abs() <= tol,
                "r {r}: mitre point {p:?} is {first:e} off the first end, {second:e} off the second (accuracy {tol:e})"
            );
        }
    }
}
