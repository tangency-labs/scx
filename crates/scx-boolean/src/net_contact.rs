// Written for solidcorex. Apache-2.0.
//! Where nets read as a ring torus and a rod touch, asked of the nets themselves (PF5039).
//!
//! The surfaces read stand within a rounding of the nets, and so does the gap between them. Its least
//! place need not: beside a rod along a ring's flat circle the gap grows with the fourth power of the way
//! along the rod, so a lean of `3e-17` moves the contact by `5.5e-5`. No bound of the nets' distance from
//! what they are read as says anything of that. So the slope of the gap is asked, off the nets' normals at
//! the feet of two points of the ring, one to either side along the way the walls stand nearest each other.
//! Where it does not fall towards the place from one side and rise from it on the other, each by more than
//! what it may be off by, the place is not the nets' and the union does not share it.
//!
//! # What is not proved
//!
//! Where it does, the place is taken, and the union owes [`Owed::RingRodNet`](scx_num::cert::Owed::RingRodNet)
//! in every mode. Two things are taken as sampled:
//!
//! - A foot stands a little aside of its point, and the normal may have turned by then. That turn is counted by
//!   the bends of the ring and the rod *read*. The nets lie within a rounding of those, which bounds their
//!   places and not their bends.
//! - A slope that falls and then rises shows a least place in between, among the places beside it. That the
//!   nets are nowhere nearer each other elsewhere is not asked.

use scx_brep::Face;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::BooleanError;
use crate::geom::{Side, surface_foot};

/// What the slope of the gap between two nets says of the touch of the surfaces they are read as.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Placed {
    /// No ring torus and rod: nothing is asked.
    NotAsked,
    /// It falls towards the place and rises after it: taken as the nets' own, and owed (module docs).
    Sampled,
    /// It does not, or not by more than it may be off by.
    Refused,
}

/// Whether the gap between `faces` is least within `within` of `at` along the ring's circle, where
/// `read` are the ring torus and the rod they are read as and `at` the touch those have, as far as its slope
/// at two places tells (module docs).
///
/// # Errors
///
/// [`surface_foot`]'s.
// perf: four feet for each touch of a ring and a rod of which one is a net, in a union alone.
pub(crate) fn placed(
    faces: [Face<'_>; 2],
    read: [&Surface; 2],
    at: Point3,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Placed, BooleanError> {
    let (ring, rod, sides) = match read {
        [Surface::Torus(t), Surface::Cylinder(c)] => (t, c, [Side::A, Side::B]),
        [Surface::Cylinder(c), Surface::Torus(t)] => (t, c, [Side::B, Side::A]),
        _ => return Ok(Placed::NotAsked),
    };
    let [ring_face, rod_face] = if sides[0] == Side::A {
        faces
    } else {
        let [x, y] = faces;
        [y, x]
    };
    let (frame, big, small) = (ring.frame(), ring.major().mm(), ring.minor().mm());
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let to = at - frame.origin();
    let angle = fmath::atan2(to.dot(y), to.dot(x));
    let (o, d) = (rod.frame().origin(), rod.frame().z().as_vec());
    // The ring's place at an angle nearest the rod's axis, and the way there.
    let near = |angle: f64| {
        let (sn, cs) = fmath::sin_cos(angle);
        let q = frame.origin() + (x * cs + y * sn) * big;
        let w = o - q;
        let n = (w - d * w.dot(d)).normalized()?.as_vec();
        Some((q + n * small, n))
    };
    let turn = within / big;
    let (Some(before), Some(after)) = (near(angle - turn), near(angle + turn)) else {
        return Ok(Placed::Refused);
    };
    let Some(along) = (after.0 - before.0).normalized() else {
        return Ok(Placed::Refused);
    };
    let bend = small.recip() + rod.radius().mm().recip();
    // The gap's slope along the circle, and how far off it may be if the nets bend as the walls read do.
    let mut slope = |(p, n): (Point3, Vec3)| {
        let (mut rise, mut off) = (0.0, gamma(64));
        for (face, side, sign) in [(ring_face, sides[0], 1.0), (rod_face, sides[1], -1.0)] {
            let (uv, foot, _) = surface_foot(face, side, p, budget, stop)?;
            let Some(m) = face.surface().normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            let m = m.as_vec();
            let (up, miss) = (m.dot(n), p - foot);
            if up.abs() < 0.5 {
                return Ok(None);
            }
            rise += sign * m.dot(along.as_vec()) / up;
            off += 4.0 * bend * (miss - m * miss.dot(m)).length();
        }
        Ok::<_, BooleanError>(Some((rise, off)))
    };
    let (Some((falls, a)), Some((rises, b))) = (slope(before)?, slope(after)?) else {
        return Ok(Placed::Refused);
    };
    Ok(if falls < -a && rises > b {
        Placed::Sampled
    } else {
        Placed::Refused
    })
}
