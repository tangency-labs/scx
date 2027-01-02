// Written for solidcorex. Apache-2.0.
//! The polyhedron: a solid given by its corners and by the corner rings of its planar faces.
//!
//! - **Built with the topology known.** The corners are the vertices in the order given;
//!   every face is a ring of them, counter-clockwise seen from outside, and every edge is
//!   made once and used by the two faces that share it, in opposite senses (the same pairing
//!   [`block`](crate::block) writes from its table). There is no stitching and no orientation
//!   pass: a ring set that does not pair is refused by name instead.
//! - **Judged before it is written.** The rings must pair into a closed, consistently
//!   oriented, connected surface; each face must be flat within the document's resolution
//!   and have an area; and the solid must enclose a positive volume (the divergence theorem
//!   over the rings), so an inside-out ring set is [`PolyhedronFault::Inward`] and never a
//!   body.
//! - **Not judged.** Whether the surface meets itself (two faces crossing) is the caller's;
//!   `Draft::finish` still checks what it can. A face is one ring: no hole in a face (a face
//!   with a hole is two rings joined by a bridge, or the body is not a polyhedron of simple
//!   faces).

use core::fmt;
use scx_brep::op::Cx;
use std::collections::BTreeMap;

use scx_base::union_find;
use scx_brep::FaceId;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal};

/// The faces of a [`polyhedron`], in the order their rings were given.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolyhedronFaces {
    /// The faces, each with its normal outward.
    pub faces: Vec<FaceId>,
}

/// Why the corners and rings of a polyhedron are refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PolyhedronFault {
    /// Fewer than four corners: no solid has fewer.
    Corners {
        /// How many were given.
        count: usize,
    },
    /// Fewer than four faces: no solid has fewer.
    Faces {
        /// How many were given.
        count: usize,
    },
    /// A corner has a coordinate that is not finite.
    NotFinite {
        /// The corner.
        corner: usize,
    },
    /// A face names a corner that does not exist.
    Index {
        /// The face.
        face: usize,
        /// The index it names.
        corner: usize,
    },
    /// A face has fewer than three corners, or names one twice.
    Ring {
        /// The face.
        face: usize,
    },
    /// Two corners are within the resolution of each other.
    Coincident {
        /// The lower corner.
        a: usize,
        /// The higher corner.
        b: usize,
    },
    /// A corner no face uses.
    Unused {
        /// The corner.
        corner: usize,
    },
    /// Two faces run the same edge the same way, or three meet at it: the rings disagree on
    /// which side is outside, or the surface is not a manifold there.
    EdgeTwice {
        /// The edge's start corner.
        from: usize,
        /// Its end corner.
        to: usize,
    },
    /// An edge of one face that no other face runs the other way: the surface is open.
    Open {
        /// The edge's start corner.
        from: usize,
        /// Its end corner.
        to: usize,
    },
    /// A face whose ring encloses no area (its corners are in a line).
    Degenerate {
        /// The face.
        face: usize,
    },
    /// A face whose corners are `off` mm (more than the resolution) from their common plane.
    NotPlanar {
        /// The face.
        face: usize,
        /// The farthest corner's distance from the plane (mm).
        off: f64,
    },
    /// The faces make more than one connected surface.
    Disconnected,
    /// The rings enclose no positive volume: they run clockwise seen from outside (the
    /// solid is inside out), or enclose nothing.
    Inward {
        /// The volume the rings enclose, signed (mm cubed).
        volume: f64,
    },
}

impl fmt::Display for PolyhedronFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Corners { count } => write!(f, "{count} corners: a solid has at least four"),
            Self::Faces { count } => write!(f, "{count} faces: a solid has at least four"),
            Self::NotFinite { corner } => write!(f, "corner {corner} is not finite"),
            Self::Index { face, corner } => {
                write!(f, "face {face} names corner {corner}, which does not exist")
            }
            Self::Ring { face } => write!(
                f,
                "face {face} has fewer than three corners or names one twice"
            ),
            Self::Coincident { a, b } => {
                write!(f, "corners {a} and {b} are within the resolution")
            }
            Self::Unused { corner } => write!(f, "corner {corner} is on no face"),
            Self::EdgeTwice { from, to } => write!(
                f,
                "two faces run the edge from corner {from} to corner {to} the same way"
            ),
            Self::Open { from, to } => write!(
                f,
                "the edge from corner {from} to corner {to} has no face on its other side"
            ),
            Self::Degenerate { face } => write!(f, "face {face} encloses no area"),
            Self::NotPlanar { face, off } => {
                write!(f, "face {face} is {off} mm from flat")
            }
            Self::Disconnected => write!(f, "the faces make more than one surface"),
            Self::Inward { volume } => write!(
                f,
                "the rings enclose a volume of {volume} mm^3: they must run counter-clockwise seen from outside"
            ),
        }
    }
}

impl core::error::Error for PolyhedronFault {}

const fn refuse(fault: PolyhedronFault) -> MakeError {
    MakeError::Refused(Refusal::Polyhedron(fault))
}

/// The polyhedron with `corners` as its vertices and `rings` as its faces: each ring the
/// indices of its corners in order, counter-clockwise seen from outside, so that its normal
/// by the right-hand rule is outward.
///
/// Built with its topology known: one vertex per corner, one edge per pair of corners a
/// face runs, each shared by exactly two faces, and one plane face per ring, on the plane its
/// corners are held to: pcurves exact, or where an edge stands off it by more than half the
/// resolution its projection's with the gap recorded; the solid and outside regions decided.
///
/// # Errors
///
/// [`Refusal::Polyhedron`] naming the [`PolyhedronFault`] for corners or rings that are not
/// a closed, consistently oriented, connected, outward polyhedron of flat faces;
/// [`MakeError::Defect`] if the body the constructor builds is refused by `finish`;
/// [`MakeError::Full`] if a table runs out of ids.
pub fn polyhedron<R: AsRef<[usize]>>(
    corners: &[Point3],
    rings: &[R],
    cx: &mut Cx<'_>,
) -> Result<Made<PolyhedronFaces>, MakeError> {
    polyhedron_edged(corners, rings, &[], cx)
}

/// [`polyhedron`] whose edges listed in `edges` (each from corner to corner, every one an
/// edge the rings run) are made first, in that order and running that way: a primitive's
/// edges numbered and directed as the pin numbers its own (PF4812). The rest are made as
/// [`polyhedron`] makes them.
pub(crate) fn polyhedron_edged<R: AsRef<[usize]>>(
    corners: &[Point3],
    rings: &[R],
    edges: &[[usize; 2]],
    cx: &mut Cx<'_>,
) -> Result<Made<PolyhedronFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let zone = doc.resolution().zone().mm();
    if corners.len() < 4 {
        return Err(refuse(PolyhedronFault::Corners {
            count: corners.len(),
        }));
    }
    if rings.len() < 4 {
        return Err(refuse(PolyhedronFault::Faces { count: rings.len() }));
    }
    if let Some(corner) = corners
        .iter()
        .position(|p| !p.to_array().iter().all(|c| c.is_finite()))
    {
        return Err(refuse(PolyhedronFault::NotFinite { corner }));
    }
    for (b, q) in corners.iter().enumerate() {
        if let Some(a) = corners.iter().take(b).position(|p| p.distance(*q) <= zone) {
            return Err(refuse(PolyhedronFault::Coincident { a, b }));
        }
    }
    // The rings: indices in range, no corner twice, every directed edge once.
    let mut used = vec![false; corners.len()];
    let mut run: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (face, ring) in rings.iter().enumerate() {
        cx.stop.check()?;
        let ring = ring.as_ref();
        if ring.len() < 3 {
            return Err(refuse(PolyhedronFault::Ring { face }));
        }
        for (k, &corner) in ring.iter().enumerate() {
            match used.get_mut(corner) {
                Some(slot) => *slot = true,
                None => return Err(refuse(PolyhedronFault::Index { face, corner })),
            }
            if ring.iter().take(k).any(|&c| c == corner) {
                return Err(refuse(PolyhedronFault::Ring { face }));
            }
        }
        for (&from, &to) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            if run.insert((from, to), face).is_some() {
                return Err(refuse(PolyhedronFault::EdgeTwice { from, to }));
            }
        }
    }
    if let Some(corner) = used.iter().position(|&u| !u) {
        return Err(refuse(PolyhedronFault::Unused { corner }));
    }
    let mut parts: Vec<usize> = (0..rings.len()).collect();
    for (&(from, to), &face) in &run {
        let Some(&other) = run.get(&(to, from)) else {
            return Err(refuse(PolyhedronFault::Open { from, to }));
        };
        let (a, b) = (
            union_find::root(&mut parts, face),
            union_find::root(&mut parts, other),
        );
        if let Some(slot) = parts.get_mut(a) {
            *slot = b;
        }
    }
    let first = union_find::root(&mut parts, 0);
    for face in 1..rings.len() {
        if union_find::root(&mut parts, face) != first {
            return Err(refuse(PolyhedronFault::Disconnected));
        }
    }
    // Every ring flat with an area, and the volume the rings enclose, taken from the mean
    // corner so that a body far from the origin keeps its digits.
    let at = |i: usize| corners.get(i).copied().unwrap_or(Point3::ORIGIN);
    let mean = {
        let n = corners.len() as f64;
        let sum = corners.iter().fold([0.0; 3], |s, p| {
            let a = p.to_array();
            [s[0] + a[0], s[1] + a[1], s[2] + a[2]]
        });
        Point3::new(sum[0] / n, sum[1] / n, sum[2] / n)
    };
    let mut frames = Vec::with_capacity(rings.len());
    let mut six_volume = 0.0;
    for (face, ring) in rings.iter().enumerate() {
        let ring = ring.as_ref();
        let Some(held) = RingPlane::of(ring.iter().map(|&i| at(i)), mean) else {
            return Err(refuse(PolyhedronFault::Degenerate { face }));
        };
        if held.area2 <= zone * zone {
            return Err(refuse(PolyhedronFault::Degenerate { face }));
        }
        let (&i0, &i1) = (
            ring.first().ok_or(MakeError::Defect(Defect::Interval))?,
            ring.get(1).ok_or(MakeError::Defect(Defect::Interval))?,
        );
        if held.off > zone {
            return Err(refuse(PolyhedronFault::NotPlanar {
                face,
                off: held.off,
            }));
        }
        // Six times the volume of the cone from the mean corner over the face.
        six_volume += held.area2 * held.centre.dot(held.normal);
        frames.push(
            Frame::new(held.origin, held.normal, at(i1) - at(i0))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?,
        );
    }
    let volume = six_volume / 6.0;
    if volume.is_nan() || volume <= zone * zone * zone {
        return Err(refuse(PolyhedronFault::Inward { volume }));
    }
    let mut asm = Assembly::new(doc)?;
    let mut vertices = Vec::with_capacity(corners.len());
    for &p in corners {
        vertices.push(asm.vertex(p)?);
    }
    let vertex = |i: usize| {
        vertices
            .get(i)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    };
    for &[a, b] in edges {
        asm.line_along(vertex(a)?, vertex(b)?)?;
    }
    let mut budget = cx.budget();
    let written = rings.iter().zip(frames).try_fold(
        Vec::with_capacity(rings.len()),
        |mut faces, (ring, frame)| {
            let ids: Vec<_> = ring
                .as_ref()
                .iter()
                .map(|&i| vertex(i))
                .collect::<Result<_, _>>()?;
            let mut uses = Vec::with_capacity(ids.len());
            for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                uses.push(asm.line(a, b)?);
            }
            // An edge up to the zone off the plane (more than half of it has no exact pcurve)
            // takes its projection's, its gap recorded on the use.
            faces.push(asm.face_fitted(
                Surface::Plane(Plane::new(frame)),
                &[uses],
                &[],
                Proofs::Prove,
                &mut budget,
                cx.stop,
            )?);
            Ok::<_, MakeError>(faces)
        },
    );
    cx.scratch.note_charged(budget.used());
    let faces = written?;
    Ok(Made {
        body: asm.finish()?,
        faces: PolyhedronFaces { faces },
    })
}

/// The plane the corners of a flat face are held to: through the ring's centre, along its area
/// vector.
pub(crate) struct RingPlane {
    /// The centre of the corners, from `RingPlane::of`'s `mean`.
    pub(crate) centre: Vec3,
    /// Twice the ring's area.
    pub(crate) area2: f64,
    pub(crate) normal: Vec3,
    /// The first corner's foot on the plane, so that corners all at its height leave it there.
    pub(crate) origin: Point3,
    /// How far off the plane the farthest corner is.
    pub(crate) off: f64,
}

impl RingPlane {
    /// The plane of `ring`, worked out from `mean`, a point near it, so that a ring far from the
    /// origin keeps its digits. `None` for a ring with no corner or no area.
    pub(crate) fn of(ring: impl Iterator<Item = Point3> + Clone, mean: Point3) -> Option<Self> {
        let first = ring.clone().next()?;
        let k = ring.clone().count() as f64;
        let centre = ring
            .clone()
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| s + (p - mean))
            / k;
        // The area vector's double, about the ring's own centroid.
        let mut twice = Vec3::new(0.0, 0.0, 0.0);
        let next = ring.clone().skip(1).chain([first]);
        for (p, q) in ring.clone().zip(next) {
            twice += (p - mean - centre).cross(q - mean - centre);
        }
        let normal = Vec3::from(twice.normalized()?);
        let height = ring.clone().map(|p| (p - first).dot(normal)).sum::<f64>() / k;
        let origin = first + normal * height;
        let off = ring
            .map(|p| (p - origin).dot(normal).abs())
            .fold(0.0, f64::max);
        Some(Self {
            centre,
            area2: twice.length(),
            normal,
            origin,
            off,
        })
    }
}
