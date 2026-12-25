// Written for solidcorex. Apache-2.0.
//! Polyhedra whose faces' corners stand off flat by up to the zone (PF8374): every corner stays
//! within the zone of its face's plane, and no use states a smaller gap than its edge has.
//!
//! A hexagonal prism of radius 8 and height 11 with its corners pushed about, so that caps of six
//! corners and walls of four are off flat at once, their corners at uneven heights. The pushes
//! are under two zones, so the volume is the prism's to within its area by two zones.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

const RADIUS: f64 = 8.0;
const TALL: f64 = 11.0;
/// What each corner is pushed by along the prism's axes, before scaling: the six below, the six
/// above.
const PUSH: [[f64; 3]; 12] = [
    [0.3, -0.2, 0.9],
    [-0.1, 0.4, -0.7],
    [0.2, 0.1, 0.1],
    [-0.4, -0.3, 0.8],
    [0.1, 0.2, -0.2],
    [0.0, -0.1, -0.9],
    [-0.3, 0.3, -0.5],
    [0.4, 0.0, 0.6],
    [-0.2, -0.4, 0.7],
    [0.1, 0.1, -0.8],
    [0.3, -0.3, 0.3],
    [-0.1, 0.2, -0.4],
];

fn rings() -> Vec<Vec<usize>> {
    let mut rings = vec![(0..6).rev().collect(), (6..12).collect()];
    rings.extend((0..6).map(|i| vec![i, (i + 1) % 6, 6 + (i + 1) % 6, 6 + i]));
    rings
}

fn corners(frame: &Frame, by: f64) -> Vec<Point3> {
    PUSH.iter()
        .enumerate()
        .map(|(i, d)| {
            let (s, c) = scx_num::fmath::sin_cos(core::f64::consts::FRAC_PI_3 * (i % 6) as f64);
            let z = if i < 6 { 0.0 } else { TALL };
            frame.to_world(Point3::new(
                RADIUS * c + by * d[0],
                RADIUS * s + by * d[1],
                z + by * d[2],
            ))
        })
        .collect()
}

/// The farthest a corner of a ring is from the plane through the ring's centre along its area
/// vector.
fn off_flat(at: &[Point3]) -> f64 {
    rings()
        .iter()
        .map(|ring| {
            let first = at[ring[0]];
            let zero = Vec3::new(0.0, 0.0, 0.0);
            let mid = ring.iter().fold(zero, |s, &i| s + (at[i] - first)) / ring.len() as f64;
            let area = ring
                .iter()
                .zip(ring.iter().cycle().skip(1))
                .fold(zero, |s, (&i, &j)| {
                    s + (at[i] - first - mid).cross(at[j] - first - mid)
                });
            let normal = Vec3::from(area.normalized().unwrap());
            ring.iter()
                .map(|&i| (at[i] - first - mid).dot(normal).abs())
                .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max)
}

/// What is wrong with `body`: a corner over `zone` off a face's plane, a gap stated smaller than
/// it is (or none stated for one past `slack`, the coordinates' rounding), the full check, the
/// volume.
fn faults(body: &Brep, zone: f64, slack: f64) -> Vec<String> {
    let mut out = Vec::new();
    for face in body.faces() {
        let Surface::Plane(plane) = face.surface() else {
            out.push("a face that is no plane".to_owned());
            continue;
        };
        let (origin, normal) = (plane.frame().origin(), Vec3::from(plane.frame().z()));
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            // The edge is straight, so it is farthest off the plane at an end.
            let gap = [u.start().point(), u.end().point()]
                .iter()
                .map(|&p| (p - origin).dot(normal).abs())
                .fold(0.0, f64::max);
            let stated = u.bound().map_or(0.0, |r| r.acc.length().mm());
            if gap > zone + slack {
                out.push(format!("a corner {gap} off its plane"));
            }
            if gap > stated + slack {
                out.push(format!("a gap of {gap} stated as {stated}"));
            }
        }
    }
    let found = scx_check::check(
        body,
        &mut PlainCx::new().cx(&Document::default()),
        scx_check::Scope::Full,
    )
    .unwrap();
    if !found.is_clean() {
        out.push(format!("{:?} {:?}", found.list, found.undecided));
    }
    let volume = scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let hexagon = 1.5 * 3f64.sqrt() * RADIUS * RADIUS;
    let area = 2.0 * hexagon + 6.0 * RADIUS * TALL;
    if (volume - hexagon * TALL).abs() > 2.0 * zone * area {
        out.push(format!("volume {volume} vs {}", hexagon * TALL));
    }
    out
}

#[test]
fn corners_off_flat_stay_within_the_zone_and_their_gaps_are_stated() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let mut bad = Vec::new();
    for far in [0.0, 1e4] {
        let frame = Frame::new(
            Point3::new(far, -far, far),
            Vec3::new(0.3, 0.5, 0.8),
            Vec3::new(1.0, 0.1, -0.2),
        )
        .unwrap();
        for share in [0.0, 0.2, 0.45, 0.6, 0.97] {
            // The offsets grow with the push, but for rounding and second order.
            let by = share * zone * 1e-2 / off_flat(&corners(&frame, 1e-2));
            let at = corners(&frame, by);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (settings, mut scratch, stop) = (
                    Settings::new().with_proofs(proofs),
                    Scratch::new(),
                    Stop::new(),
                );
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let what = format!("{share} of the zone, {far} off, {proofs:?}");
                match scx_make::polyhedron(&at, &rings(), &mut cx) {
                    Err(e) => bad.push(format!("{what}: {e:?}")),
                    Ok(made) => {
                        let f = faults(&made.body, zone, 1e-15 * far.max(TALL) * 16.0);
                        if !f.is_empty() {
                            bad.push(format!("{what}: {f:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
