// Written for solidcorex. Apache-2.0.
//! Issue 793: a 60 x 40 x 25 block, its upright edges and then the edges round its top rounded at 5,
//! hollowed from below. From a wall of 5 on the rounds have nothing left inside: the hollow is a box
//! with sharp edges. The volumes are known by hand.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::powi;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;

const SIZE: [f64; 3] = [60.0, 40.0, 25.0];
const R: f64 = 5.0;

/// How the operations prove what they build: in full, and by samples as an application asks.
const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let to = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn rounded(proofs: Proofs, b: &Brep, r: f64, pick: impl Fn(Point3, Point3) -> bool) -> Brep {
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| pick(e.start().point(), e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// The rounded block, `k` times as large.
fn crown(proofs: Proofs, k: f64) -> Brep {
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6 * k;
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(proofs, |cx| block(&at, SIZE.map(|x| mm(x * k)), cx))
        .unwrap()
        .body;
    let one = rounded(proofs, &b, R * k, |p, q| near(p.x, q.x) && near(p.y, q.y));
    let top = SIZE[2] * k;
    rounded(proofs, &one, R * k, |p, q| near(p.z, top) && near(q.z, top))
}

/// The rounded block's volume at scale 1: up to the top's rounds a rounded rectangle, above that its
/// flat middle, a quarter round along each side and a quarter of a ball's half at each corner.
fn outside() -> f64 {
    let [x, y, z] = SIZE;
    let (a, b) = (x - 2.0 * R, y - 2.0 * R);
    let below = (x * y - (4.0 - PI) * R * R) * (z - R);
    let above = a * b * R + 2.0 * (a + b) * PI * R * R / 4.0 + 2.0 * PI * powi(R, 3) / 3.0;
    below + above
}

/// Walls about as thick as the rounds, as thick, and thicker, at three sizes of the part.
#[test]
fn a_wall_as_thick_as_the_rounds_leaves_a_sharp_box_inside() {
    for proofs in MODES {
        for k in [0.01, 1.0, 1000.0] {
            let b = crown(proofs, k);
            let want = outside() * powi(k, 3);
            assert!((vol(&b) - want).abs() < 1e-9 * want, "{k}: {}", vol(&b));
            let below = b
                .faces()
                .find(|f| {
                    let up = f.outward_flat().map(|(at, n)| (at.z.abs(), n.z));
                    up.is_some_and(|(z, n)| z < 1e-6 * k && n < -0.5)
                })
                .unwrap()
                .id();
            for t in [5.0, 5.1, 6.0, 12.0] {
                let what = format!("{proofs:?}, {k} times, wall {t}");
                let done = with_cx(proofs, |cx| {
                    shell(&b, &[below], mm(-t * k), Join::Extend, cx)
                });
                let hollow = done.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
                let [x, y, z] = SIZE;
                let inside = (x - 2.0 * t) * (y - 2.0 * t) * (z - t);
                let left = (outside() - inside) * powi(k, 3);
                let got = vol(&hollow);
                assert!((got - left).abs() < 1e-9 * left, "{what}: {got} for {left}");
                // the outside's faces with the ring below, and the box's four sides and its top
                assert_eq!(hollow.faces().len(), b.faces().len() + 5, "{what}");
                let r = with_cx(Proofs::Prove, |cx| {
                    scx_check::check(&hollow, cx, Scope::Full).unwrap()
                });
                assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
            }
        }
    }
}
