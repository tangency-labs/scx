// Written for solidcorex. Apache-2.0.
// A port of solidcore `solidcore/crates/solidcore-blend/src/blend/weld_bead.rs` (`pair_angle`,
// `inside_corners`, `joints_between`, `overlap_in_part`) and `solidcore-ops/src/bead.rs`
// (their forwarders) at pin 303f928276.
//! Where a bead can lie, read from parts without building one: the inside corners at an
//! edge ([`inside_corners`]), the angle between a corner's two faces ([`pair_angle`]), and
//! the joints where a face of one part meets a face of another ([`joints_between`]). Each
//! only reads its parts.
//!
//! Each corner is read at the middle of the edge, as the pin's `bead_pair` reads it, and as
//! [`bead`](crate::bead()) reads the corner it builds in: the direction from the edge into
//! each face square to the edge, each face's outer side (a sheet's face takes the side
//! toward the other face), the corner inside when each face rises on the other's outer side
//! past the angle zero, and no other face of the edge standing in it.

use core::fmt;

use scx_algo::geom::chain::stretch_count;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::invert::Inversion;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::bead::{Material, in_corner, sheet_side};
use crate::error::BeadError;
use crate::foot::{dropped, faces_angle, faces_meet, normal_at, use_into};
use crate::stretch::stretches_on;

/// Why a joint query has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum JointError {
    /// The edge is not in the body.
    NoEdge {
        /// The edge asked.
        edge: EdgeId,
    },
    /// The edge has no curve, or no middle with a direction.
    NoCurve {
        /// The edge asked.
        edge: EdgeId,
    },
    /// A face uses the edge twice (a seam).
    Seam {
        /// The edge asked.
        edge: EdgeId,
    },
    /// A face of the pair asked is not a face of the edge on the void's side, or the two
    /// are the same face.
    NotOnEdge {
        /// The face.
        face: FaceId,
    },
    /// No pair was named and the edge does not have exactly two faces on the void's side.
    NoPair {
        /// The edge asked.
        edge: EdgeId,
    },
    /// The pair bounds no inside corner: an outside or tangent edge.
    NotInsideCorner {
        /// The edge asked.
        edge: EdgeId,
    },
    /// Another face of the edge stands in the pair's corner.
    FaceInCorner {
        /// The edge asked.
        edge: EdgeId,
        /// The face in the corner.
        face: FaceId,
    },
    /// A face's direction or normal could not be read at the middle of the edge (the point
    /// does not drop onto the face, or its normal or tangent is zero).
    Unread {
        /// The face.
        face: FaceId,
    },
    /// A part is under another resolution than the context's document.
    OtherDocument,
    /// The face is not in its part.
    NoFace {
        /// The face asked.
        face: FaceId,
    },
    /// The two faces asked are one face of one part.
    SameFace {
        /// The face.
        face: FaceId,
    },
    /// Two joints of the faces share a stretch without being one joint (an end of one lies
    /// on the other away from its ends): refused rather than welded twice over it.
    OverlapInPart,
    /// The two faces do not meet along the joint given in an inside corner.
    NotJoint,
    /// The nearest point of a joint's curve to another joint's end could not be found.
    Search,
    /// A joint's curve has no length over the joint (no form of it there to measure).
    NoLength,
    /// A reach that is not finite and above 0 ([`crate::is_tee`]).
    BadReach,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
}

impl JointError {
    /// The cause's name, stable for logs and tests.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoEdge { .. } => "no_edge",
            Self::NoCurve { .. } => "no_curve",
            Self::Seam { .. } => "seam",
            Self::NotOnEdge { .. } => "not_on_edge",
            Self::NoPair { .. } => "no_pair",
            Self::NotInsideCorner { .. } => "not_inside_corner",
            Self::FaceInCorner { .. } => "face_in_corner",
            Self::Unread { .. } => "unread",
            Self::OtherDocument => "other_document",
            Self::NoFace { .. } => "no_face",
            Self::SameFace { .. } => "same_face",
            Self::OverlapInPart => "overlap_in_part",
            Self::Search => "search",
            Self::NoLength => "no_length",
            Self::BadReach => "bad_reach",
            Self::NotJoint => "not_joint",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for JointError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "weld joint query: {}", self.name())
    }
}

impl std::error::Error for JointError {}

/// The reads this module makes return only these of a bead's errors.
pub(crate) fn from_read(e: &BeadError, face: FaceId) -> JointError {
    match *e {
        BeadError::Exhausted(x) => JointError::Exhausted(x),
        BeadError::Stopped => JointError::Stopped,
        _ => JointError::Unread { face },
    }
}

/// The middle of an edge: its point and unit tangent.
struct Middle {
    point: Point3,
    tangent: Vec3,
}

fn middle(body: &Brep, edge: EdgeId) -> Result<(scx_brep::Edge<'_>, Middle), JointError> {
    let e = body.edge(edge).ok_or(JointError::NoEdge { edge })?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(JointError::NoCurve { edge });
    };
    let t = 0.5 * (interval.min() + interval.max());
    let j = curve.jet::<1>(t, Approach::Above);
    let [d] = j.d;
    let tangent = d.normalized().ok_or(JointError::NoCurve { edge })?.as_vec();
    if !j.point.is_finite() {
        return Err(JointError::NoCurve { edge });
    }
    Ok((
        e,
        Middle {
            point: j.point,
            tangent,
        },
    ))
}

/// The faces of `edge` on the void's side (a face inside a solid is no side of a bead), in
/// the order of their fins; a seam is refused.
fn void_faces<'b>(edge: scx_brep::Edge<'b>) -> Result<Vec<scx_brep::Use<'b>>, JointError> {
    let mut uses: Vec<scx_brep::Use<'b>> = Vec::with_capacity(2);
    for u in edge.uses() {
        let face = u.face();
        if uses.iter().any(|v| v.face().id() == face.id()) {
            return Err(JointError::Seam { edge: edge.id() });
        }
        if Material::of(face) != Material::Both {
            uses.push(u);
        }
    }
    Ok(uses)
}

/// An inside corner at an edge's middle.
struct Corner {
    /// The unit directions from the edge into each face, square to it.
    into: [Vec3; 2],
    /// The faces' unit outward normals.
    out: [Vec3; 2],
}

/// The directions into the two faces of `pair` from the edge at its middle, and the faces'
/// outward normals there, when they bound an inside corner with no other face of the edge in it
/// (the pin's `bead_pair`).
fn corner(
    edge: scx_brep::Edge<'_>,
    at: &Middle,
    pair: [scx_brep::Use<'_>; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Corner, JointError> {
    let id = edge.id();
    let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut normal = [Vec3::new(0.0, 0.0, 0.0); 2];
    for ((u, i), n) in pair.iter().zip(&mut into).zip(&mut normal) {
        cx.stop.check().map_err(|_| JointError::Stopped)?;
        let face = u.face();
        let unread = JointError::Unread { face: face.id() };
        *i = use_into(*u, at.point, at.tangent, budget, cx)
            .map_err(|e| from_read(&e, face.id()))?
            .ok_or(unread)?;
        let surface = face.surface();
        *n = dropped(surface, at.point, None, budget, cx)
            .map_err(|e| from_read(&e, face.id()))?
            .and_then(|uv| normal_at(surface, uv))
            .ok_or(unread)?;
    }
    let [into1, into2] = into;
    let mut out = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (k, (u, o)) in pair.iter().zip(&mut out).enumerate() {
        let (n, other) = if k == 0 {
            (normal[0], into2)
        } else {
            (normal[1], into1)
        };
        *o = match Material::of(u.face()) {
            Material::Back => n,
            Material::Front => -n,
            Material::Neither => {
                sheet_side(n, other).ok_or(JointError::NotInsideCorner { edge: id })?
            }
            Material::Both => {
                return Err(JointError::NotOnEdge {
                    face: u.face().id(),
                });
            }
        };
    }
    let [out1, out2] = out;
    // each face rises on the other one's outer side past the angle zero
    if out1.dot(into2) <= EFF_ZERO_RAD || out2.dot(into1) <= EFF_ZERO_RAD {
        return Err(JointError::NotInsideCorner { edge: id });
    }
    let [f1, f2] = pair.map(|u| u.face().id());
    for u in edge.uses() {
        let face = u.face();
        if face.id() == f1 || face.id() == f2 || Material::of(face) == Material::Both {
            continue;
        }
        let other = use_into(u, at.point, at.tangent, budget, cx)
            .map_err(|e| from_read(&e, face.id()))?
            .ok_or_else(|| JointError::Unread { face: face.id() })?;
        if in_corner(into1, into2, other) {
            return Err(JointError::FaceInCorner {
                edge: id,
                face: face.id(),
            });
        }
    }
    Ok(Corner { into, out })
}

/// The two faces of `e` a bead lies between: `pair` when given, else the edge's two on the
/// void's side ([`pair_angle`] says the refusals).
fn pair_of(
    e: scx_brep::Edge<'_>,
    pair: Option<[FaceId; 2]>,
) -> Result<[scx_brep::Use<'_>; 2], JointError> {
    let edge = e.id();
    let uses = void_faces(e)?;
    Ok(match (pair, uses.as_slice()) {
        (Some([f, g]), _) if f == g => return Err(JointError::NotOnEdge { face: g }),
        (Some(faces), _) => {
            let mut got = Vec::with_capacity(2);
            for f in faces {
                got.push(
                    uses.iter()
                        .copied()
                        .find(|u| u.face().id() == f)
                        .ok_or(JointError::NotOnEdge { face: f })?,
                );
            }
            <[scx_brep::Use<'_>; 2]>::try_from(got).map_err(|_| JointError::NoPair { edge })?
        }
        (None, &[u, v]) => [u, v],
        (None, _) => return Err(JointError::NoPair { edge }),
    })
}

/// An edge's curve and the two faces a bead on it lies between, each with its surface and its
/// outward normal at the edge's middle.
pub(crate) struct EdgeRead<'b> {
    pub(crate) curve: &'b Curve,
    pub(crate) interval: Extent1d,
    pub(crate) sides: [(FaceId, Surface); 2],
    pub(crate) outward: [Vec3; 2],
}

/// Reads `edge` of `body` for the angle along it, its corner checked at its middle as
/// [`pair_angle`] checks it.
pub(crate) fn edge_outward<'b>(
    body: &'b Brep,
    edge: EdgeId,
    pair: Option<[FaceId; 2]>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<EdgeRead<'b>, JointError> {
    let (e, at) = middle(body, edge)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(JointError::NoCurve { edge });
    };
    let pair = pair_of(e, pair)?;
    let Corner { out, .. } = corner(e, &at, pair, budget, cx)?;
    Ok(EdgeRead {
        curve,
        interval: *interval,
        sides: pair.map(|u| (u.face().id(), u.face().surface().clone())),
        outward: out,
    })
}

/// The errors of a read of two parts' faces at their joint: they do not meet along it, but for
/// the budget's and the caller's stop.
pub(crate) fn from_faces(e: &BeadError) -> JointError {
    match *e {
        BeadError::Exhausted(x) => JointError::Exhausted(x),
        BeadError::Stopped => JointError::Stopped,
        _ => JointError::NotJoint,
    }
}

/// The angle (radians, in `(0, π)`) between the two faces a bead on `edge` of `body` lies
/// between (`pair` when given, else the edge's two faces on the void's side), at the middle
/// of the edge: the angle between the directions from the edge into each face, square to
/// the edge (the pin's `pair_angle`). An application sizing a bead by its throat reads it
/// here.
///
/// # Errors
///
/// [`JointError::NoEdge`], [`JointError::NoCurve`], [`JointError::Seam`];
/// [`JointError::NotOnEdge`] for a face of `pair` not on the edge (or both the same);
/// [`JointError::NoPair`] with no pair named on an edge without exactly two faces;
/// [`JointError::NotInsideCorner`], [`JointError::FaceInCorner`], [`JointError::Unread`];
/// the budget's and the caller's stop.
pub fn pair_angle(
    body: &Brep,
    edge: EdgeId,
    pair: Option<[FaceId; 2]>,
    cx: &Cx<'_>,
) -> Result<f64, JointError> {
    let mut budget = cx.budget();
    let (e, at) = middle(body, edge)?;
    let pair = pair_of(e, pair)?;
    let Corner { into: [a, b], .. } = corner(e, &at, pair, &mut budget, cx)?;
    // from the sine and the cosine, so no rounding past 1 needs a clamp
    Ok(fmath::atan2(a.cross(b).length(), a.dot(b)))
}

/// The inside corners at `edge` of `body` a bead can lie in: every two different faces of
/// the edge (on the void's side) that bound an inside corner with no other face of the edge
/// standing in it, each pair in the order of the faces in the body's face list, the corners
/// in the order of their first face, then their second (the pin's `inside_corners`). An
/// edge between two faces gives one corner (none on an outside or tangent edge); a T of
/// sheets gives two, one each side of its stem.
///
/// Every face's direction and normal is read first: a face that cannot be read is this
/// call's error. After that a pair that bounds no corner is skipped.
///
/// # Errors
///
/// [`JointError::NoEdge`], [`JointError::NoCurve`], [`JointError::Seam`],
/// [`JointError::Unread`]; the budget's and the caller's stop.
pub fn inside_corners(
    body: &Brep,
    edge: EdgeId,
    cx: &Cx<'_>,
) -> Result<Vec<[FaceId; 2]>, JointError> {
    let mut budget = cx.budget();
    let (e, at) = middle(body, edge)?;
    let mut uses = void_faces(e)?;
    for u in &uses {
        let face = u.face();
        let unread = JointError::Unread { face: face.id() };
        use_into(*u, at.point, at.tangent, &mut budget, cx)
            .map_err(|x| from_read(&x, face.id()))?
            .ok_or(unread)?;
        dropped(face.surface(), at.point, None, &mut budget, cx)
            .map_err(|x| from_read(&x, face.id()))?
            .and_then(|uv| normal_at(face.surface(), uv))
            .ok_or(unread)?;
    }
    uses.sort_by_key(|u| body.faces().position(|f| f.id() == u.face().id()));
    let mut corners = Vec::new();
    for (i, &u) in uses.iter().enumerate() {
        for &v in uses.iter().skip(i + 1) {
            match corner(e, &at, [u, v], &mut budget, cx) {
                Ok(_) => corners.push([u.face().id(), v.face().id()]),
                Err(
                    JointError::NotInsideCorner { .. }
                    | JointError::FaceInCorner { .. }
                    | JointError::NotOnEdge { .. },
                ) => {}
                Err(x) => return Err(x),
            }
        }
    }
    Ok(corners)
}

/// A joint where two faces meet: a curve and the piece of it they meet along, as
/// [`BeadJoint::Faces`](crate::BeadJoint::Faces) takes it.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceJoint {
    /// The curve, an edge's.
    pub curve: Curve,
    /// The edge's interval on it.
    pub interval: Extent1d,
}

/// A joint [`joints_found_between`] found: the joint, and where the other face's part ends
/// before the edge it lies along does, how much shorter it is than that edge (the pin's
/// `FoundJoint`).
#[derive(Debug, Clone, PartialEq)]
pub struct FoundJoint {
    /// The joint: an edge's curve, over the edge's interval or the stretch of it on the
    /// other face.
    pub joint: FaceJoint,
    /// `None` for a joint along a whole edge.
    pub cut_short: Option<CutShort>,
}

/// A joint cut short where a part ends ([`FoundJoint::cut_short`], the pin's `CutShort`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutShort {
    /// The joint's length: the stretch of the edge on both faces.
    pub length: f64,
    /// The length of the whole edge the joint lies along.
    pub edge_length: f64,
    /// Whether the joint's start and its end are where the other face's part ends (an end
    /// that is the edge's own end is not).
    pub ends: [bool; 2],
    /// Whether the joint's start and its end face another stretch of the same edge on the
    /// other face that is a joint too: a gap in the joint (a hole, slot or notch in that
    /// part), not the part's end (the pin's `CutShort::gaps`, #28970).
    pub gaps: [bool; 2],
    /// The proof owed where the stretch was found at sampled stations
    /// ([`Owed::JointStretchSampled`]); `None` where it was found in closed form (a line
    /// edge in a planar face's plane).
    pub owed: Option<Owed>,
}

/// The joints between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` (the pin's
/// `joints_between`, #15130): each edge of either face that lies on the other face in an
/// inside corner ([`bead_between`](crate::BeadJoint::Faces)'s test of the two faces along
/// it), as the edge's curve over the edge's interval, and each stretch of an edge that lies
/// on the other face only over part of its length ([`joints_found_between`]). A rod
/// standing on a plate meets it along its foot's circle; a web on a base along its foot's
/// line.
///
/// # Errors
///
/// Those of [`joints_found_between`].
pub fn joints_between(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    cx: &Cx<'_>,
) -> Result<Vec<FaceJoint>, JointError> {
    Ok(joints_found_between(parts, faces, cx)?
        .into_iter()
        .map(|found| found.joint)
        .collect())
}

/// [`joints_between`], each joint with whether it was cut short (the pin's
/// `joints_found_between`, #27265). An edge of one face that lies on the other face only
/// over part of its length (a web longer than the plate it stands on: its foot runs past the
/// plate's end) gives a joint over each stretch it lies on the other face
/// ([`crate::stretch`]: closed form for a line in a plane, else sampled as the pin), each a
/// joint only where the two faces meet along it in an inside corner, and says so
/// ([`FoundJoint::cut_short`]). Such stretches are sought only for an edge that is not a
/// joint over its whole length, and not on a closed edge. The joints along whole edges of
/// both faces come first, the first face's, then the second's that are not one of them again
/// (the same ends and middle within the larger of the two parts' resolution zones); a cut
/// stretch that lies along one of them (to twice its margin) is that joint, found once: a web
/// standing on a plate's whole edge and running past both its ends gives the plate's edge,
/// not cut short.
///
/// # Errors
///
/// [`JointError::OtherDocument`] for a part under another resolution than `cx`'s document,
/// [`JointError::NoFace`], [`JointError::SameFace`]; [`JointError::OverlapInPart`] for two
/// joints that share a stretch without being one; the budget's and the caller's stop. An
/// edge with no curve, and one that the two faces do not meet along in an inside corner,
/// is no joint and is skipped.
pub fn joints_found_between(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    cx: &Cx<'_>,
) -> Result<Vec<FoundJoint>, JointError> {
    let mut budget = cx.budget();
    check_parts(parts, faces, cx)?;
    let [a, b] = parts;
    let [f, g] = faces;
    let tol = a.resolution().zone().mm().max(b.resolution().zone().mm());
    // whether the two faces meet along `curve` over `interval`: a refusal is the statement
    // that they do not
    let meet = |curve: &Curve, interval: Extent1d, budget: &mut Budget, id: FaceId| match faces_meet(
        parts, faces, curve, interval, budget, cx,
    ) {
        Ok(()) => Ok(true),
        Err(BeadError::Refused(_) | BeadError::Unsupported(_)) => Ok(false),
        Err(e) => Err(from_read(&e, id)),
    };
    let mut wholes = Vec::new();
    let mut cuts = Vec::new();
    for (on, id, (other, other_face)) in [(a, f, (b, g)), (b, g, (a, f))] {
        let face = on.face(id).ok_or(JointError::NoFace { face: id })?;
        for u in face.uses() {
            cx.stop.check().map_err(|_| JointError::Stopped)?;
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            let interval = *interval;
            let joint = FaceJoint {
                curve: curve.clone(),
                interval,
            };
            if meet(curve, interval, &mut budget, id)? {
                wholes.push((joint, None, 0.0));
                continue;
            }
            if curve
                .point(interval.min())
                .distance(curve.point(interval.max()))
                <= tol
            {
                continue;
            }
            let found = stretches_on(other, other_face, curve, interval, &mut budget, cx)
                .map_err(|e| from_read(&e, other_face))?;
            // a stretch's end may lie up to a margin inside the joint it repeats, and that
            // joint's own end up to a margin inside its edge
            let slack = tol + 2.0 * found.margin;
            let pieces = found.runs.into_iter().filter(|s| s.interval != interval);
            for (stretch, gaps) in
                kept_with_gaps(pieces, |s| meet(curve, s.interval, &mut budget, id))?
            {
                let cut = CutShort {
                    length: length_of(curve, stretch.interval, tol, id)?,
                    edge_length: length_of(curve, interval, tol, id)?,
                    ends: stretch.ends,
                    gaps,
                    owed: found.owed,
                };
                let piece = FaceJoint {
                    curve: curve.clone(),
                    interval: stretch.interval,
                };
                cuts.push((piece, Some(cut), slack));
            }
        }
    }
    let mut found: Vec<(FoundJoint, [Point3; 3])> = Vec::new();
    for (joint, cut_short, slack) in wholes.into_iter().chain(cuts) {
        let (curve, interval) = (&joint.curve, joint.interval);
        let ends = [
            curve.point(interval.min()),
            curve.point(0.5 * (interval.min() + interval.max())),
            curve.point(interval.max()),
        ];
        let [p, m, q] = ends;
        let again = found.iter().any(|(_, [p2, m2, q2])| {
            m.distance(*m2) <= tol
                && ((p.distance(*p2) <= tol && q.distance(*q2) <= tol)
                    || (p.distance(*q2) <= tol && q.distance(*p2) <= tol))
        });
        if again {
            continue;
        }
        if cut_short.is_some() {
            let mut along = false;
            for (seen, _) in &found {
                let mut on_seen = true;
                for point in ends {
                    on_seen &= off_joint(point, &seen.joint, &mut budget, cx)? <= slack;
                }
                along |= on_seen;
            }
            if along {
                continue;
            }
        }
        for (other, at) in &found {
            if overlap_in_part((&joint, ends), (&other.joint, *at), tol, &mut budget, cx)? {
                return Err(JointError::OverlapInPart);
            }
        }
        found.push((FoundJoint { joint, cut_short }, ends));
    }
    Ok(found.into_iter().map(|(j, _)| j).collect())
}

/// The stretches of one edge that `keep` takes, in order, each with whether its start and
/// its end face another stretch taken: a gap in the joint ([`CutShort::gaps`]; the pin's
/// `kept_with_gaps`, #28970). A stretch left out is no joint, so an end facing only that is
/// where the bead stops, not a gap.
fn kept_with_gaps<T, E>(
    stretches: impl IntoIterator<Item = T>,
    mut keep: impl FnMut(&T) -> Result<bool, E>,
) -> Result<Vec<(T, [bool; 2])>, E> {
    let mut kept = Vec::new();
    for s in stretches {
        if keep(&s)? {
            kept.push(s);
        }
    }
    let last = kept.len().saturating_sub(1);
    Ok(kept
        .into_iter()
        .enumerate()
        .map(|(at, s)| (s, [at > 0, at < last]))
        .collect())
}

/// The length of `curve` over `interval`, the middle of a certified bracket no wider than
/// `width` (the pin's `Curve::length`).
fn length_of(curve: &Curve, interval: Extent1d, width: f64, id: FaceId) -> Result<f64, JointError> {
    let b = curve
        .length_bracket(interval, width)
        .map_err(|_| JointError::Unread { face: id })?;
    Ok(0.5 * (b.lower + b.upper))
}

/// How far `point` lies from `joint` over its interval (the pin's closest point on the
/// joint's curve): the nearest inside it, else the nearer end.
fn off_joint(
    point: Point3,
    joint: &FaceJoint,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<f64, JointError> {
    match joint
        .curve
        .invert_within(point, Some(&joint.interval), budget, cx.stop)
    {
        Ok(Inversion::Inside(foot)) => Ok(foot.distance),
        Ok(Inversion::Outside(_)) => {
            let [s, e] = [joint.interval.min(), joint.interval.max()].map(|t| joint.curve.point(t));
            Ok(point.distance(s).min(point.distance(e)))
        }
        Err(scx_curve::CurveError::Exhausted(x)) => Err(JointError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => Err(JointError::Stopped),
        Err(_) => Err(JointError::Unread {
            face: FaceId::from_raw(0),
        }),
    }
}

/// Whether two joints, each with its start, middle and end, share a stretch without being
/// the same joint: an end of either lies on the other (within `tol`) away from both of the
/// other's ends (the pin's `overlap_in_part`). Joints that only touch at an end, or lie
/// apart, do not. Symmetric in the two joints.
fn overlap_in_part(
    (c, [p, _, q]): (&FaceJoint, [Point3; 3]),
    (d, [p2, _, q2]): (&FaceJoint, [Point3; 3]),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, JointError> {
    for (end, on, [s, e]) in [
        (p, d, [p2, q2]),
        (q, d, [p2, q2]),
        (p2, c, [p, q]),
        (q2, c, [p, q]),
    ] {
        if end.distance(s) <= tol || end.distance(e) <= tol {
            continue;
        }
        let near = match on
            .curve
            .invert_within(end, Some(&on.interval), budget, cx.stop)
        {
            // nearest inside the joint: on it when within `tol`
            Ok(Inversion::Inside(foot)) => foot.distance <= tol,
            // the nearest is past an end, which lies further than `tol` from `end`
            Ok(Inversion::Outside(_)) => false,
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(JointError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(JointError::Stopped),
            Err(_) => {
                return Err(JointError::Unread {
                    face: FaceId::from_raw(0),
                });
            }
        };
        if near {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The angle (radians, in `(0, π)`) between `faces[0]` of `parts[0]` and `faces[1]` of
/// `parts[1]` at the middle of `joint`, where they meet in an inside corner (the pin's
/// `between_angle`): the angle a throat's legs are read at.
///
/// # Errors
///
/// [`JointError::OtherDocument`], [`JointError::NoFace`], [`JointError::SameFace`];
/// [`JointError::NotJoint`] where the faces do not meet along `joint` in an inside corner;
/// the budget's and the caller's stop.
pub fn between_angle(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    joint: &FaceJoint,
    cx: &Cx<'_>,
) -> Result<f64, JointError> {
    let mut budget = cx.budget();
    check_parts(parts, faces, cx)?;
    faces_angle(parts, faces, &joint.curve, joint.interval, &mut budget, cx)
        .map_err(|e| from_faces(&e))
}

/// The angle between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` at the middle of
/// the first joint [`joints_between`] finds, or `None` where they meet along no edge of
/// either (the pin's `meet_angle`).
///
/// # Errors
///
/// Those of [`joints_between`] and [`between_angle`].
pub fn meet_angle(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    cx: &Cx<'_>,
) -> Result<Option<f64>, JointError> {
    match joints_between(parts, faces, cx)?.first() {
        Some(j) => between_angle(parts, faces, j, cx).map(Some),
        None => Ok(None),
    }
}

/// What [`meet_read`] reads where two faces meet (the pin's `MeetRead`).
#[derive(Debug, Clone, PartialEq)]
pub struct MeetRead {
    /// The angle (radians, in `(0, π)`) between the faces at the middle of the first joint
    /// found ([`between_angle`]).
    pub angle: f64,
    /// The joints found that are cut short where a part ends, in the joints' order.
    pub cut_short: Vec<CutShort>,
    /// The first joint's start and end: its curve at the low and the high end of its
    /// interval, the order its spans count from.
    pub ends: [Point3; 2],
    /// The first joint's length along its curve between [`MeetRead::ends`]: where a part
    /// ends first, only the stretch the faces meet along.
    pub length: f64,
    /// How many joints the faces meet along: more than one where an edge meets the other
    /// face along several stretches (an opening in a plate under a web), or along several
    /// edges.
    pub joints: usize,
    /// Every joint found, in the joints' order: its ends and its length, as
    /// [`MeetRead::ends`] and [`MeetRead::length`] give the first's (the pin's
    /// `MeetRead::each`, #28970).
    pub each: Vec<JointRead>,
}

/// One joint of a [`MeetRead`] as [`meet_read`] reads it (the pin's `JointRead`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointRead {
    /// Its start and end, in the order its spans count from.
    pub ends: [Point3; 2],
    /// Its length along its own curve, between its ends.
    pub length: f64,
}

/// How closely [`meet_read`] reads the first joint's length: the width of its certified
/// bracket asked (the pin's `JOINT_LENGTH_ACCURACY`, 1e-12, in `solidcore_ops::bead`).
const JOINT_LENGTH_ACCURACY: f64 = 1e-12;

/// The joints between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]`
/// ([`joints_found_between`]) read for a weld (the pin's `meet_read`, #27265 and #27563):
/// the angle at the middle of the first joint, the joints cut short where a part ends (or at
/// a gap), every joint's ends and length (#28970), the first's again on their own, and how
/// many joints there are; `None` where the faces meet along no edge of either. Each length
/// is the middle of a certified bracket asked no wider than the pin's 1e-12; a line's and a
/// circle's are closed forms.
///
/// # Errors
///
/// Those of [`joints_found_between`] and [`between_angle`]; [`JointError::NoLength`] where
/// a joint's curve has no length over it.
pub fn meet_read(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    cx: &Cx<'_>,
) -> Result<Option<MeetRead>, JointError> {
    let found = joints_found_between(parts, faces, cx)?;
    let Some(first) = found.first() else {
        return Ok(None);
    };
    // perf: every joint's length is read, not only the first's (the pin's #28970 reads them
    // all for the gap notice); one closed form for each line or circle joint
    let each = found
        .iter()
        .map(|j| joint_ends(&j.joint).map(|(ends, length)| JointRead { ends, length }))
        .collect::<Result<Vec<_>, _>>()?;
    let angle = between_angle(parts, faces, &first.joint, cx)?;
    let Some(&JointRead { ends, length }) = each.first() else {
        return Ok(None);
    };
    Ok(Some(MeetRead {
        angle,
        cut_short: found.iter().filter_map(|j| j.cut_short).collect(),
        ends,
        length,
        joints: found.len(),
        each,
    }))
}

/// How many stretches the joints `each` make and their length in all (the pin's
/// `bead::stretches`, #28970; [`stretch_count`]): joints whose ends meet
/// within `reach` (mm) are one stretch (a ring of arcs, or an edge split by a vertex, is
/// one); a joint in more than one stretch stops at a gap and restarts past it.
#[must_use]
pub fn stretches(each: &[JointRead], reach: f64) -> JointStretches {
    let ends: Vec<[Point3; 2]> = each.iter().map(|j| j.ends).collect();
    JointStretches {
        count: stretch_count(&ends, reach),
        length: each.iter().map(|j| j.length).sum(),
    }
}

/// What [`stretches`] reads of a meet's joints.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointStretches {
    /// How many stretches the joints make: more than one where a joint stops at a gap.
    pub count: usize,
    /// The joints' length in all.
    pub length: f64,
}

/// The start and the end of `joint` over its interval, and its length between them along
/// its curve (the pin's `joint_ends`).
fn joint_ends(joint: &FaceJoint) -> Result<([Point3; 2], f64), JointError> {
    let FaceJoint { curve, interval } = joint;
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    let b = curve
        .length_bracket(*interval, JOINT_LENGTH_ACCURACY)
        .map_err(|_| JointError::NoLength)?;
    Ok((ends, 0.5 * (b.lower + b.upper)))
}

/// The checks [`joints_between`] and [`between_angle`] make first.
pub(crate) fn check_parts(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    cx: &Cx<'_>,
) -> Result<(), JointError> {
    let res = cx.doc.resolution();
    if parts.iter().any(|b| b.resolution() != res) {
        return Err(JointError::OtherDocument);
    }
    let [a, b] = parts;
    let [f, g] = faces;
    if core::ptr::eq(a, b) && f == g {
        return Err(JointError::SameFace { face: f });
    }
    for (on, id) in [(a, f), (b, g)] {
        if on.face(id).is_none() {
            return Err(JointError::NoFace { face: id });
        }
    }
    Ok(())
}

impl scx_brep::Located for JointError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoEdge { edge }
            | Self::NoCurve { edge }
            | Self::Seam { edge }
            | Self::NoPair { edge }
            | Self::NotInsideCorner { edge } => edge.loci(),
            Self::NotOnEdge { face }
            | Self::Unread { face }
            | Self::NoFace { face }
            | Self::SameFace { face } => face.loci(),
            Self::FaceInCorner { edge, face } => [edge.loci(), face.loci()].concat(),
            Self::OtherDocument
            | Self::OverlapInPart
            | Self::NotJoint
            | Self::Search
            | Self::NoLength
            | Self::BadReach
            | Self::Exhausted(..)
            | Self::Stopped => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{FaceJoint, kept_with_gaps, overlap_in_part};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;

    /// Two joints on one line share a stretch where an end of either is inside the other. One
    /// starting or ending with the other has a single such end, which has to be enough,
    /// whichever joint it is of and whichever way each runs. The same joint, one after the
    /// other, one a gap away and one beside it share none.
    #[test]
    fn one_end_inside_the_other_joint_is_an_overlap() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let run = |a: f64, b: f64, z: f64| {
            let at = |y: f64| Point3::new(45.0, y, z);
            let line = Line::through(at(a), at(b)).ok()?;
            let joint = FaceJoint {
                curve: Curve::Line(line),
                interval: Extent1d::new(0.0, 1.0)?,
            };
            Some((joint, [at(a), at(0.5 * (a + b)), at(b)]))
        };
        for (c, d, z, want) in [
            ([30.0, 100.0], [0.0, 100.0], 0.0, true),
            ([0.0, 70.0], [0.0, 100.0], 0.0, true),
            ([30.0, 70.0], [0.0, 100.0], 0.0, true),
            ([0.0, 60.0], [40.0, 100.0], 0.0, true),
            ([0.0, 100.0], [0.0, 100.0], 0.0, false),
            ([0.0, 50.0], [50.0, 100.0], 0.0, false),
            ([0.0, 40.0], [60.0, 100.0], 0.0, false),
            ([30.0, 100.0], [0.0, 100.0], 0.01, false),
        ] {
            for turn in 0..8 {
                let way = |[a, b]: [f64; 2], back: bool| if back { [b, a] } else { [a, b] };
                let ([a, b], [e, f]) = (way(c, turn & 1 != 0), way(d, turn & 2 != 0));
                let (Some((c, at)), Some((d, on))) = (run(a, b, 0.0), run(e, f, z)) else {
                    panic!("no line");
                };
                let mut budget = Budget::unlimited();
                let got = if turn & 4 == 0 {
                    overlap_in_part((&c, at), (&d, on), 1e-6, &mut budget, &cx)
                } else {
                    overlap_in_part((&d, on), (&c, at), 1e-6, &mut budget, &cx)
                };
                assert_eq!(got, Ok(want), "{a} {b} | {e} {f} | {z}");
            }
        }
    }

    /// Pin #28970 (`a_gap_is_only_between_stretches_kept`): a gap is told only between
    /// stretches that are kept: an end facing a stretch that is no joint is where the bead
    /// stops.
    #[test]
    fn a_gap_is_only_between_stretches_kept() {
        let flags = |keep: [bool; 3]| -> Vec<(usize, [bool; 2])> {
            kept_with_gaps(0..3_usize, |&i| Ok::<_, ()>(keep.get(i) == Some(&true)))
                .unwrap_or_default()
        };
        assert_eq!(
            flags([true, true, true]),
            vec![(0, [false, true]), (1, [true, true]), (2, [true, false])]
        );
        // the last stretch is no joint: the middle one stops at its end, with no gap there
        assert_eq!(
            flags([true, true, false]),
            vec![(0, [false, true]), (1, [true, false])]
        );
        assert_eq!(flags([false, true, false]), vec![(1, [false, false])]);
    }
}
