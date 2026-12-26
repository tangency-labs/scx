// Written for solidcorex. Apache-2.0.
//! A thin crescent between a half ellipse and a polygon just inside it (research 80, EC2,
//! from @N3MI's edge-case research): the certified sign of its area
//! ([`LoopRecord::is_outer`]) is the closed form's both ways round, where the shoelace of
//! 16 samples per use, the rule the boolean, blend and heal loops used before EC2, has the
//! other sign.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_brep::{EdgeId, EdgeUse, LoopRecord, UseGeom};
use scx_curve::{Curve2, Ellipse2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{cos, powi, sin};
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_surface::{Plane, Surface};

const B: f64 = 1.2;
const SIDES: usize = 64;
const SAMPLES: usize = 16;
/// The crescent's true area.
const AREA: f64 = 0.006;

fn edge(curve: Curve2, lo: f64, hi: f64) -> EdgeUse {
    EdgeUse::new(
        EdgeId::from_raw(0),
        Sense::Forward,
        UseGeom::Pcurve {
            curve,
            interval: Extent1d::new(lo, hi).unwrap(),
        },
    )
}

fn line(a: Point2, b: Point2) -> EdgeUse {
    edge(
        Curve2::Line(Line2::new(a, Vec2::new(b.x - a.x, b.y - a.y)).unwrap()),
        0.0,
        1.0,
    )
}

/// The polygon's corners: the half ellipse's points at `SIDES + 1` even angles from `2 pi`
/// back to `pi`, `v` scaled by `k`.
fn corners(k: f64) -> Vec<Point2> {
    (0..=SIDES)
        .map(|i| {
            let t = 2.0 * PI - PI * i as f64 / SIDES as f64;
            Point2::new(cos(t), k * B * sin(t))
        })
        .collect()
}

fn shoelace(p: &[Point2]) -> f64 {
    let n = p.len();
    (0..n)
        .map(|i| p[i].x * p[(i + 1) % n].y - p[(i + 1) % n].x * p[i].y)
        .sum::<f64>()
        / 2.0
}

/// The half ellipse `(cos t, B sin t)`, `t` from `pi` to `2 pi` (area `pi B / 2` with the
/// `u` axis), back along the polygon whose area makes the crescent's `AREA`.
fn crescent() -> (LoopRecord, Vec<Point2>) {
    let poly = shoelace(&corners(1.0));
    let k = (PI * B / 2.0 - AREA) / -poly;
    let ellipse = Ellipse2::new(
        Frame2::WORLD,
        Length::from_mm(1.0),
        Length::from_mm(B),
        Sense::Forward,
    )
    .unwrap();
    let mut uses = vec![edge(Curve2::Ellipse(ellipse), PI, 2.0 * PI)];
    let c = corners(k);
    uses.extend(c.windows(2).map(|w| line(w[0], w[1])));
    // The shoelace of the old rule: 16 samples of the ellipse, the polygon's corners.
    let mut ring: Vec<Point2> = (0..SAMPLES)
        .map(|i| {
            let t = PI + PI * i as f64 / SAMPLES as f64;
            Point2::new(cos(t), B * sin(t))
        })
        .collect();
    ring.extend(&c[..SIDES]);
    (LoopRecord::new(uses), ring)
}

fn reversed(l: &LoopRecord) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .rev()
            .map(|u| EdgeUse::new(u.edge, u.sense.reversed(), u.geom.clone()))
            .collect(),
    )
}

#[test]
fn a_thin_crescent_is_signed_by_its_closed_form_not_its_samples() {
    let (lp, ring) = crescent();
    let sampled = shoelace(&ring);
    assert!(
        sampled < -AREA / 2.0,
        "the samples' sign is wrong: {sampled}"
    );
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    assert_eq!(lp.is_outer(&plane), Some(true));
    assert_eq!(reversed(&lp).is_outer(&plane), Some(false));
}

/// A slit, the half ellipse run and straight back, holds no area: alone it is neither an outer loop
/// nor a hole, and inside the crescent's own loop it leaves the crescent's sign (row PF7888: the
/// helix a coil touches its rod along).
#[test]
fn a_slit_alone_has_no_side_and_leaves_a_loops_own() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let (lp, _) = crescent();
    let out = EdgeUse::new(EdgeId::from_raw(1), Sense::Forward, lp.uses[0].geom.clone());
    let back = EdgeUse::new(out.edge, Sense::Reversed, out.geom.clone());
    let slit = LoopRecord::new(vec![out.clone(), back.clone()]);
    assert_eq!(slit.is_outer(&plane), None);
    let mut with = lp.uses;
    with.splice(0..0, [back, out]);
    let with = LoopRecord::new(with);
    assert_eq!(with.is_outer(&plane), Some(true));
    assert_eq!(reversed(&with).is_outer(&plane), Some(false));
}

/// A straight slit whose foot `C` stands off the loop's own corners by gaps within the resolution:
/// the steps to it and from it are corners of the loop, whose area with them is `-3 e^2 / 8` and
/// without the foot would be `e^2 / 8`. It is a hole wherever the list of its uses starts, the slit
/// parted over the list's end too, and an outer loop run the other way.
#[test]
fn a_slits_foot_stays_a_corner_of_its_loop() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let e = powi(2.0, -18);
    let at = |x: f64, y: f64| Point2::new(x * e, y * e);
    let (a, c, b, p) = (at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(0.5, 0.25));
    let tip = Point2::new(0.0, 1.0);
    let area = shoelace(&[a, c, b, p]);
    assert!((area + 0.375 * e * e).abs() < 1e-12 * e * e);
    let out = line(c, tip);
    let back = EdgeUse::new(out.edge, out.sense.reversed(), out.geom.clone());
    let mut uses = vec![out, back, line(b, p), line(p, a)];
    for start in 0..uses.len() {
        let lp = LoopRecord::new(uses.clone());
        assert_eq!(lp.is_outer(&plane), Some(false), "from {start}");
        assert_eq!(reversed(&lp).is_outer(&plane), Some(true), "from {start}");
        uses.rotate_left(1);
    }
}
