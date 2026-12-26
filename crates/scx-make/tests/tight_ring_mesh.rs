// Written for solidcorex. Apache-2.0.
//! A ring torus whose hole is narrower than its tube bends tighter round its axis, at the inner
//! equator, than round the tube. Its mesh is as fine as each place needs, not everywhere as fine
//! as the inner equator.
//!
//! **Truth.** Every triangle's distance from the torus in closed form, on a grid over the triangle,
//! its sides included; the mesh closed; no triangle against the surface.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, Face};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{Mesh, TessSpec, display_plan, tessellate};
use scx_testkit::bodies::made::torus;
use scx_testkit::mesh as oracle;

const TUBE: f64 = 1.3;
const CHORD: f64 = 0.05;
/// The hole's radius: a little under the tube's, then ever narrower, the last two each about a
/// tenth of the one before.
const HOLES: [f64; 4] = [1.2, 0.21, 0.023, 0.0021];

fn tilted() -> Frame {
    Frame::new(
        Point3::new(12.0, -7.0, 3.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn ring(hole: f64) -> Brep {
    let mm = Length::from_mm;
    torus(&tilted(), mm(TUBE + hole), mm(TUBE), &Document::default())
        .unwrap()
        .body
}

/// A pin on a disc with a round at its foot, turned by `turn`: the round runs from the disc to
/// `short` of the torus's inner equator, `hole` from the axis, where the pin stands on it.
fn foot(hole: f64, short: f64, turn: Turn) -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let c = p(hole + TUBE, TUBE);
    let top = p(c.x - TUBE * cos(short), c.y - TUBE * sin(short));
    let (wide, high) = (hole + 2.0 * TUBE, 2.0 * TUBE);
    let outline = vec![
        Segment::line(p(0.0, -1.0), p(wide, -1.0)),
        Segment::line(p(wide, -1.0), p(wide, 0.0)),
        Segment::line(p(wide, 0.0), p(c.x, 0.0)),
        Segment::arc(c, p(c.x, 0.0), top, Sense::Reversed),
        Segment::line(top, p(top.x, high)),
        Segment::line(p(top.x, high), p(0.0, high)),
        Segment::line(p(0.0, high), p(0.0, -1.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    revolve(&region, &tilted(), turn, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn spec(body: &Brep, angle: Option<f64>) -> TessSpec {
    let spec = TessSpec::new(Length::from_mm(CHORD), body.resolution()).unwrap();
    match angle {
        Some(a) => spec.with_angle(a).unwrap(),
        None => spec,
    }
}

/// The proved mesh, or the display's.
fn mesh_of(body: &Brep, angle: Option<f64>, display: bool) -> Mesh {
    let (spec, mut budget, stop) = (spec(body, angle), Budget::unlimited(), Stop::new());
    if display {
        let (plan, _) = display_plan(body, &spec, Proofs::Defer, &mut budget, &stop).unwrap();
        assert!(plan.is_whole(), "{:?}", plan.unmeshed);
        plan.mesh().clone()
    } else {
        tessellate(body, &spec, &mut budget, &stop).unwrap()
    }
}

/// The distance of `q` from the torus, in closed form.
fn off(face: Face<'_>, q: Point3) -> Option<f64> {
    let Surface::Torus(t) = face.surface() else {
        return None;
    };
    let (f, d) = (t.frame(), q - t.frame().origin());
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|a| d.dot(a.as_vec()));
    let w = sqrt(x * x + y * y) - t.major().mm();
    Some((sqrt(w * w + z * z) - t.minor().mm()).abs())
}

/// Checks the mesh of `body` and counts the triangles of its torus.
fn triangles(what: &str, body: &Brep, angle: Option<f64>, display: bool) -> usize {
    let what = format!("{what}, angle {angle:?}, display {display}");
    let m = mesh_of(body, angle, display);
    let closed = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let bad = oracle::violations(&closed, oracle::Limits::default());
    assert!(bad.is_empty(), "{what}: {:?}", &bad[..bad.len().min(4)]);
    let (mut count, mut most) = (0, 0.0_f64);
    for ((t, of), normals) in m.triangles.iter().zip(&m.face_of).zip(&m.normals) {
        let face = body.face(scx_tess::face_id(*of)).unwrap();
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        if off(face, a).is_none() {
            continue;
        }
        count += 1;
        for i in 0..=8 {
            for j in 0..=(8 - i) {
                let (s, t) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                most = most.max(off(face, a + (b - a) * s + (c - a) * t).unwrap());
            }
        }
        let n = (b - a).cross(c - a);
        for k in 0..3 {
            assert!(n.dot(normals[k]) > 0.0, "{what}: against its normals");
            let (p, q) = (normals[k], normals[(k + 1) % 3]);
            // The display asks its angle of the lattice, not of each triangle.
            if let Some(angle) = angle.filter(|_| !display) {
                let turn = atan2(p.cross(q).length(), p.dot(q));
                assert!(turn <= angle * (1.0 + 1e-9), "{what}: turns {turn}");
            }
        }
    }
    assert!(most <= CHORD * (1.0 + 1e-9), "{what}: {most} off");
    count
}

/// The meshes that take twice the triangles or more on the torus at one of [`HOLES`] than at the
/// one before it.
fn past(what: &str, with_hole: &dyn Fn(f64) -> Brep) -> Vec<String> {
    let mut bad = Vec::new();
    for angle in [None, Some(0.35)] {
        for display in [false, true] {
            let count =
                |h: f64| triangles(&format!("{what}, hole {h}"), &with_hole(h), angle, display);
            let counts = HOLES.map(count);
            if counts.windows(2).any(|w| w[1] >= 2 * w[0]) {
                bad.push(format!(
                    "{what}, angle {angle:?}, display {display}: {counts:?}"
                ));
            }
        }
    }
    bad
}

#[test]
fn a_ring_takes_about_the_same_triangles_as_its_hole_closes() {
    let bad = past("ring", &ring);
    assert!(bad.is_empty(), "{bad:?}");
}

/// The round's rail on the pin is a parallel at the inner equator, or a little short of it.
#[test]
fn a_round_at_a_pins_foot_takes_about_the_same_triangles_as_the_pin_thins() {
    let quarter = Turn::Partial {
        from: 0.2,
        to: 0.2 + FRAC_PI_2,
    };
    let mut bad = Vec::new();
    for (turn, name) in [(quarter, "quarter"), (Turn::Full, "whole")] {
        for short in [0.0, 0.12] {
            let what = format!("{name} foot, {short} short");
            bad.extend(past(&what, &|h| foot(h, short, turn)));
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}

/// The bits of a mesh's points and triangles, folded into one number (FNV-1a).
fn digest(m: &Mesh) -> u64 {
    let points = m.positions.iter().flat_map(|p| [p.x, p.y, p.z]);
    points
        .map(f64::to_bits)
        .chain(m.triangles.iter().flatten().map(|&i| u64::from(i)))
        .fold(0xcbf2_9ce4_8422_2325, |h: u64, x| {
            (h ^ x).wrapping_mul(0x0100_0000_01b3)
        })
}

/// A hole as wide as the tube bends no tighter round the axis: the tube's radius bounds it every
/// way, and the proved mesh is the one it gave before the two bends were bounded apart.
#[test]
fn a_ring_with_a_hole_as_wide_as_its_tube_keeps_its_proved_mesh() {
    let angles = [None, Some(0.35)];
    for (hole, kept) in [
        (TUBE, [0x7bad_c544_3200_f25a, 0xca14_f4b5_5fc3_d00a]),
        (1.5 * TUBE, [0x99f8_0f91_165c_ffa3, 0x0c84_ca09_3a3c_983f]),
        (PI, [0x0e81_a904_e41b_d560, 0xe07f_f593_3284_b9b3]),
    ] {
        let body = ring(hole);
        for (angle, kept) in angles.into_iter().zip(kept) {
            let what = format!("wide ring {hole}");
            assert!(triangles(&what, &body, angle, true) > 0);
            assert!(triangles(&what, &body, angle, false) > 0);
            let got = digest(&mesh_of(&body, angle, false));
            assert_eq!(got, kept, "{what}, angle {angle:?}: {got:016x}");
        }
    }
}
