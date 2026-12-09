// Written for solidcorex. Apache-2.0.
//! The nearest points of two faces held to a section plane (the pin's
//! `solidcore_ops::section_nearest::faces_nearest_in_section` over the kernel's
//! `math::nearest_in_plane`, #27176): an application bridging two faces across a gap at one
//! place along a path (SolidCraft's tack welds) reads where, in the section there, the faces
//! come nearest.
//!
//! | pin | scx |
//! |---|---|
//! | `math::nearest_in_plane(origin, along, tol, nearest, normal)` with a caller's error type | [`nearest_in_plane`], the surfaces' reads giving [`BodyqError`] |
//! | `NearestInPlane::Invalid` for inputs it cannot take | refused before any read: [`NotFinite`](BodyqRefusal::NotFinite), [`NoDirection`](BodyqRefusal::NoDirection), [`Tolerance`](BodyqRefusal::Tolerance) |
//! | `SectionNearest { Found, NoAnswer, OffSection, Unsettled }` | [`SectionNearest`], the same four |
//! | ops `Body::closest_to_point`, `Body::face_normal_at_point` | [`closest_to_point`], [`face_normal_at`] |
//!
//! **Not a proof.** [`SectionNearest::Found`] is [`Basis::Sampled`] owing
//! [`Owed::SectionSettled`]. The points are settled by an f64 iteration: where each turn shrinks their
//! move by a rate that does not grow as they close in (the sections of planes, of spheres and
//! of cylinders cut square to their axes) the bound on what they still have to go holds; where
//! a section's curvature changes along it, the two rates the iteration reads are a check, not
//! a proof (the pin's own words). Points not closing in fast enough are
//! [`SectionNearest::Unsettled`], never the last distance.

use scx_brep::{Brep, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{BodyqError, BodyqRefusal};
use crate::measure::face_normal_at;
use crate::reads::closest_to_point;

/// The most turns [`nearest_in_plane`] takes to slide a surface's point back onto the plane:
/// one settles a flat face; the rest are for curved ones (the pin's
/// `NEAREST_IN_PLANE_TURNS`).
const SLIDE_TURNS: usize = 8;

/// The most turns [`nearest_in_plane`] takes each surface's point nearest the other's before
/// it calls their distance unsettled: two settle two flat faces whose sections are parallel;
/// the rest are for points that close in slowly and steadily (a pipe over a plate closes in by
/// `R / (R + gap)` a turn, a 5 degree vee by `cos^2 5`: about 2000 turns to 1e-6). The pin's
/// `NEAREST_IN_PLANE_GAP_TURNS`.
const GAP_TURNS: u32 = 4096;

/// What [`nearest_in_plane`] and [`faces_nearest_in_section`] find.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SectionNearest {
    /// Each surface's point, within `tol` of the plane, and their distance. The points have
    /// stopped moving, or move so much less each turn that what they still have to go, at the
    /// slower of the last two turns' rates, is no more than `tol`.
    Found {
        /// Surface 0's point, then surface 1's.
        points: [Point3; 2],
        /// Their distance (mm).
        gap: f64,
        /// How they were settled: always [`Basis::Sampled`] owing [`Owed::SectionSettled`]
        /// (the iteration's rates are a check, not a proof of the nearest pair).
        basis: Basis,
    },
    /// A surface with no nearest point, or no normal where one is needed.
    NoAnswer,
    /// A surface whose point does not come within `tol` of the plane: it lies parallel to the
    /// plane off it, or is trimmed short of it.
    OffSection,
    /// The points not settled, and not closing in fast enough to settle within the turns
    /// left: the nearest distance is not established (the sections may meet farther off).
    Unsettled,
}

/// Two surfaces as [`nearest_in_plane`] reads them, surface `k` being 0 or 1.
pub trait SurfacePair {
    /// Surface `k`'s point nearest `p`, or `None` where it has none.
    ///
    /// # Errors
    ///
    /// Whatever reading the surface refuses; [`nearest_in_plane`] passes it on.
    fn nearest(&mut self, k: usize, p: Point3) -> Result<Option<Point3>, BodyqError>;
    /// Surface `k`'s unit normal at its point `p`, or `None` where it has none.
    ///
    /// # Errors
    ///
    /// Whatever reading the surface refuses; [`nearest_in_plane`] passes it on.
    fn normal(&mut self, k: usize, p: Point3) -> Result<Option<Vec3>, BodyqError>;
}

/// `along` made a unit direction, after `origin`, `along` and `tol` are read as
/// [`nearest_in_plane`] takes them.
fn plane_inputs(origin: Point3, along: Vec3, tol: f64) -> Result<Vec3, BodyqError> {
    let refused = |r| Err(BodyqError::Refused(r));
    let finite = [origin.x, origin.y, origin.z, along.x, along.y, along.z]
        .iter()
        .all(|v| v.is_finite());
    if !finite {
        return refused(BodyqRefusal::NotFinite);
    }
    if !(tol.is_finite() && tol > 0.0) {
        return refused(BodyqRefusal::Tolerance);
    }
    // a direction too short for its squared length is divided by its largest component first
    // (divided, not multiplied by its reciprocal, which overflows for a subnormal component)
    let big = along.x.abs().max(along.y.abs()).max(along.z.abs());
    let unit = along.normalized().or_else(|| {
        (big > 0.0)
            .then(|| Vec3::new(along.x / big, along.y / big, along.z / big).normalized())
            .flatten()
    });
    unit.map_or_else(|| refused(BodyqRefusal::NoDirection), |u| Ok(u.as_vec()))
}

/// The nearest points of two surfaces held to the plane through `origin` square to `along`
/// (any length but zero, made a unit direction first), and their distance, to `tol` (the
/// pin's `math::nearest_in_plane`). The surfaces are read through their nearest points and
/// unit normals ([`SurfacePair`]); either answers `None` where it has none.
///
/// A surface's point nearest `p` in the plane is its nearest point slid along the surface (to
/// first order: `along` laid in the surface's tangent plane) back onto the plane until it lies
/// within `tol` of it; one that does not come within `tol` ([`SectionNearest::OffSection`]) is
/// never projected onto the plane, which could take it off its surface. From `origin`, each
/// surface's point is taken so, then by turns surface 1's point nearest surface 0's and 0's
/// nearest 1's, until the points stop moving (within rounding of their coordinates) or move
/// less each turn by a rate at which what they still have to go, `moved * rate / (1 - rate)`
/// at the slower of the last two turns' rates, is no more than `tol`. Points that stop
/// closing in, or close in too slowly to settle within twice the turns left, are
/// [`SectionNearest::Unsettled`] at once; so are points not settled when the turns run out.
///
/// # Errors
///
/// [`NotFinite`](BodyqRefusal::NotFinite) for an `origin` or `along` that is not finite,
/// [`NoDirection`](BodyqRefusal::NoDirection) for a zero `along` and
/// [`Tolerance`](BodyqRefusal::Tolerance) for a `tol` that is not finite and above zero, all
/// before any read; then the first error a read of `surfaces` gives.
pub fn nearest_in_plane(
    origin: Point3,
    along: Vec3,
    tol: f64,
    surfaces: &mut impl SurfacePair,
) -> Result<SectionNearest, BodyqError> {
    let along = plane_inputs(origin, along, tol)?;
    // a surface's point in the plane, or why there is none
    let mut in_plane =
        |k: usize, p: Point3| -> Result<Result<Point3, SectionNearest>, BodyqError> {
            let Some(mut foot) = surfaces.nearest(k, p)? else {
                return Ok(Err(SectionNearest::NoAnswer));
            };
            for turn in 0..=SLIDE_TURNS {
                let off = foot.distance_along(origin, along);
                if off.abs() <= tol {
                    return Ok(Ok(foot));
                }
                if turn == SLIDE_TURNS {
                    break;
                }
                let Some(n) = surfaces.normal(k, foot)? else {
                    return Ok(Err(SectionNearest::NoAnswer));
                };
                let laid = along - n * along.dot(n);
                let rate = along.dot(laid);
                if rate <= tol {
                    // the surface lies parallel to the plane here: sliding along it does not
                    // reach it
                    return Ok(Err(SectionNearest::OffSection));
                }
                let Some(next) = surfaces.nearest(k, foot - laid * (off / rate))? else {
                    return Ok(Err(SectionNearest::NoAnswer));
                };
                foot = next;
            }
            Ok(Err(SectionNearest::OffSection))
        };
    let mut a = match in_plane(0, origin)? {
        Ok(a) => a,
        Err(why) => return Ok(why),
    };
    let mut b = match in_plane(1, origin)? {
        Ok(b) => b,
        Err(why) => return Ok(why),
    };
    // how far the points moved the turn before, and the turn before that; none yet
    let mut moves_before: [Option<f64>; 2] = [None, None];
    for turn in 0..GAP_TURNS {
        let b_next = match in_plane(1, a)? {
            Ok(b) => b,
            Err(why) => return Ok(why),
        };
        let a_next = match in_plane(0, b_next)? {
            Ok(a) => a,
            Err(why) => return Ok(why),
        };
        let moved = a.distance(a_next).max(b.distance(b_next));
        (a, b) = (a_next, b_next);
        let found = SectionNearest::Found {
            points: [a, b],
            gap: a.distance(b),
            basis: Basis::Sampled {
                owed: Owed::SectionSettled,
            },
        };
        // a move within rounding of the points' coordinates is none: on parts turned off the
        // axes the points shake by that much at their nearest
        let size = [a.x, a.y, a.z, b.x, b.y, b.z]
            .iter()
            .fold(1.0_f64, |m, v| m.max(v.abs()));
        if moved <= 64.0 * f64::EPSILON * size {
            return Ok(found);
        }
        if let [Some(before), earlier] = moves_before {
            let rate = moved / before;
            // settled by the slower of the last two rates, never by one alone: a jump onto a
            // corner of a section followed by a slow drift along it reads as a fast rate once
            let slower = earlier.map(|earlier| rate.max(before / earlier));
            if slower.is_some_and(|r| r < 1.0 && moved * r <= tol * (1.0 - r)) {
                return Ok(found);
            }
            // points that stop closing in, or close in too slowly to settle in twice the
            // turns left, are unsettled now: at a shallow angle far off, the rate is all but 1
            let left = f64::from(GAP_TURNS - turn);
            let needed = || fmath::ln(tol * (1.0 - rate) / (moved * rate)) / fmath::ln(rate);
            if rate >= 1.0 || needed() > 2.0 * left {
                return Ok(SectionNearest::Unsettled);
            }
        }
        // the first turn's move starts from each surface's point nearest `origin`, anywhere:
        // no rate is read from it
        if turn > 0 {
            moves_before = [Some(moved), moves_before[0]];
        }
    }
    Ok(SectionNearest::Unsettled)
}

/// The nearest points of `faces` (each a face of a body) held to the plane through `origin`
/// square to `along`, and their distance, as [`nearest_in_plane`] takes them at `tol`, each
/// face read through its nearest point ([`closest_to_point`]) and its normal out of its
/// material ([`face_normal_at`]) (the pin's ops `section_nearest::faces_nearest_in_section`).
///
/// # Errors
///
/// Those of [`nearest_in_plane`]'s inputs, then a face its body does not have
/// ([`NoEntity`](BodyqRefusal::NoEntity)), all before any face is read; those of
/// [`closest_to_point`] and [`face_normal_at`] (a face solid on both sides; the foot's).
pub fn faces_nearest_in_section(
    faces: [(&Brep, FaceId); 2],
    origin: Point3,
    along: Vec3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SectionNearest, BodyqError> {
    // the inputs first, as the pin reads them before any face
    plane_inputs(origin, along, tol)?;
    for (body, face) in faces {
        if body.face(face).is_none() {
            return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(face),
            }));
        }
    }
    nearest_in_plane(
        origin,
        along,
        tol,
        &mut TwoFaces {
            faces,
            budget,
            stop,
        },
    )
}

/// Two faces read as [`SurfacePair`].
struct TwoFaces<'a, 'b> {
    faces: [(&'a Brep, FaceId); 2],
    budget: &'b mut Budget,
    stop: &'b Stop,
}

impl<'a> TwoFaces<'a, '_> {
    fn face(&self, k: usize) -> (&'a Brep, FaceId) {
        let [a, b] = self.faces;
        if k == 0 { a } else { b }
    }
}

impl SurfacePair for TwoFaces<'_, '_> {
    fn nearest(&mut self, k: usize, p: Point3) -> Result<Option<Point3>, BodyqError> {
        let (body, face) = self.face(k);
        let c = closest_to_point(body, &[face], &[], p, self.budget, self.stop)?;
        Ok(c.map(|c| c.point))
    }

    fn normal(&mut self, k: usize, p: Point3) -> Result<Option<Vec3>, BodyqError> {
        let (body, face) = self.face(k);
        match face_normal_at(body, face, p, self.budget, self.stop) {
            // a point that is not finite: no normal there
            Err(BodyqError::Refused(BodyqRefusal::NotFinite)) => Ok(None),
            other => other,
        }
    }
}
