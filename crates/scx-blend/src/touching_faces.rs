// Written for solidcorex. Apache-2.0.
//! The round between two plane faces that touch at one vertex of a blend's chain, cut
//! before the chain is rounded (row `PF2082`, the pin's `blend::touching_faces` and ops
//! `touching_faces_first`, #26813).
//!
//! A cone cut by an upright flat that just touches its top rim: the flat `A` and the top
//! `B` share no edge, only the vertex `V` where the flat's outline on the cone touches the
//! rim. Four edges meet at `V`: the two halves of the flat's outline (between `A` and the
//! cone) and the two pieces of the rim (between `B` and the cone), all leaving `V` along
//! one line, the line `A` and `B` cross in. Rounded together, the ball rolling along the
//! outline touches `B` before it reaches `V`, and the ball rolling along the rim touches `A`
//! before it reaches `V`: both stop where their spines cross, at the ball that touches all
//! three faces, one such ball either side of `V`. Between the two balls the round is the
//! ball rolling on `A` and `B` alone, a cylinder about the line at the radius from both
//! planes, although `A` and `B` have no edge for it to follow.
//!
//! Rounding a convex body's edges with one ball is its opening by that ball: the union of
//! the balls inside it. For bodies `P` and `Q`, `(P ∩ Q)∘ = (P∘ ∩ Q)∘`, since a ball inside
//! `P ∩ Q` is inside `P∘`, and a ball inside `P∘ ∩ Q` is inside `P ∩ Q`. With `P` the wedge
//! between `A` and `B`, `P∘` is the wedge with its edge rounded: cutting the body by that
//! cylinder first and rounding the chain after builds the same body as rounding everything
//! at once. After the cut the chain runs on through the cylinder's two end edges, where the
//! ball of the chain's round is the ball that touches all three faces.
//!
//! **What is planned** ([`plan`]). A vertex of exactly four edge ends (a closed edge through
//! it, as scx's Boolean leaves the rim, gives two), all asked at one radius and convex; two
//! of them bound a plane face `A` and run on into each other there, the other two bound
//! another plane face `B` likewise, and all four leave the vertex along the line of `A` and
//! `B` (within [`TANGENT`]). The planes meet at an angle between [`MIN_WEDGE`] and its
//! supplement. Anything else is not planned and is blended as before. Nor is a vertex where two
//! rim circles of one ball touch: their rounds meet in a sharp line ([`crate::crease::rings`]),
//! docs/12 `pin-round-at-the-arcs-touch-refused`.
//!
//! **The section.** In the plane square to the line at a point `C` of it: `C`, the tangent
//! points `C + w u_A` and `C + w u_B` (`u_A` in `A` square to the line into the face, `w = r
//! tan(phi / 2)`, `phi` the angle between the outward normals) and the arc between them about
//! `C - r (n_A + n_B) / (1 + cos phi)`. The sliver between the planes and the arc is what the
//! cut removes; it lies inside the wedge, so it touches nothing beyond the two planes.
//!
//! **The length.** The cylinder leaves the body where its rails meet the four edges. Each
//! rail must cross its face's two edges before their far ends (else the vertex is not
//! planned); the cut then spans the four edges' extent along the line, and a radius more
//! either way.
//!
//! **The build** ([`first`]). The sliver (the section extruded along the line) is taken off
//! the body by a Boolean difference; of the sliver's faces the cut must leave the cylinder's
//! alone, as one face between its two rails with two end edges, else the corner is refused
//! ([`TouchingError`]): material of the body that enters the sliver elsewhere (through an end
//! of it, on a body that is not convex there) would be cut away with it. The chain is then
//! rounded on the cut body: what is left of each asked edge, and the cylinder's two end edges
//! at the same radius, which take the rule of the asked edges' highest group. The faces are
//! found by the Boolean's lineage, not by marks.
//! Where the chain's ball stands still on a cylinder so cut, the corner is refused as well
//! (row `PF8174`).

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Origin, VertexId};
use scx_curve::{Curve, Line};
use scx_make::{MakeError, Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, Section, Side, Support};
use scx_surface::{Plane, Surface, pcurve_of};
use std::sync::Arc;

use crate::balance::{nested, nested_blend, route_tried, swept};
use crate::corner::{BlendOptions, EdgeTurn};
use crate::flat::{Halt, proved_plane};
use crate::insert::{blend_past_touching, reported_again};
use crate::keep_features::operand_origins;
use crate::plan::{Bend, Character, character};
use crate::{BlendAsk, Blended, InsertError, MadeFace, PlanError, Size, TraceError};

/// The least angle (radians) between the two planes' outward normals, and between them and
/// their opposites, for a vertex to be planned: the pin's `MIN_WEDGE`, 5 degrees. Nearer
/// than that the cylinder's section is a sliver or its tangent points run off far along the
/// faces.
pub(crate) const MIN_WEDGE: f64 = 0.087_266_462_599_716_47;

/// The angle within which an edge leaves the vertex along the planes' line: the pin's
/// `TURN_OVER_ANGLE` (SolidCraft's tangent chain's, 2 degrees), which its ops pass the plan.
pub(crate) const TANGENT: f64 = 0.034_906_585_039_886_59;

/// Why the round between two touching plane faces was not cut ahead of the chain's rounds.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TouchingError {
    /// The sliver was not made.
    Make(MakeError),
    /// The Boolean difference did not finish.
    Boolean(BooleanError),
    /// The cut left something other than the cylinder as one face between its two rails
    /// with two end edges: the sliver takes material of the body beyond the wedge between
    /// the two faces, or the cylinder's ends are not two edges of their own.
    OtherMaterial,
    /// The cylinder's definition as the round between the two planes was not made.
    Definition,
    /// What the cut left of an asked edge is not found: the cut took it whole.
    EdgeGone {
        /// The asked edge.
        edge: EdgeId,
    },
    /// The chain's round, as wide as the cylinder, stands still on it: it does not run on
    /// from the cylinder's end edge.
    StandsStill,
}

impl TouchingError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::OtherMaterial | Self::EdgeGone { .. } | Self::StandsStill => {
                ErrorKind::Unsupported
            }
            Self::Definition => ErrorKind::Defect,
        }
    }
}

impl core::fmt::Display for TouchingError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Make(e) => write!(f, "the sliver is not made: {e}"),
            Self::Boolean(e) => write!(f, "the cut does not finish: {e}"),
            Self::OtherMaterial => write!(
                f,
                "the cut would take material beyond the wedge between the two faces"
            ),
            Self::Definition => write!(f, "the cylinder is not defined as a round"),
            Self::EdgeGone { .. } => write!(f, "the cut takes an asked edge whole"),
            Self::StandsStill => write!(f, "the round stands still on the one between the faces"),
        }
    }
}

/// The round between two plane faces that touch at a vertex of the chain: the section of the
/// sliver the cut removes, and how far it is swept (the pin's `TouchingRound`).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Touching {
    /// The vertex the faces touch at.
    pub(crate) vertex: VertexId,
    /// The vertex's point: the middle of the sweep, on the line the planes cross in.
    pub(crate) at: Point3,
    /// The two faces' planes, each with its unit outward normal.
    pub(crate) planes: [(Plane, Vec3); 2],
    /// The picked edges at the vertex, the first two on the first face (a closed edge
    /// through the vertex twice, once for each end).
    pub(crate) edges: [EdgeId; 4],
    /// The round's radius.
    pub(crate) radius: f64,
    /// The section's corner, on the line the planes cross in, at the start of the sweep.
    pub(crate) corner: Point3,
    /// The section's tangent points on the two faces, at the start of the sweep.
    pub(crate) tangent_points: [Point3; 2],
    /// The arc's centre, at the start of the sweep.
    pub(crate) centre: Point3,
    /// The unit direction of the line, the arc counter-clockwise about it from the first
    /// tangent point to the second; the sweep runs along it.
    pub(crate) axis: Vec3,
    /// The sweep's length.
    pub(crate) length: f64,
}

/// The plane `face` is on, as its unit outward normal (away from the solid): a plane, or a
/// NURBS surface proved one within the document's approximation (the pin's `outward_plane`
/// on `plane_of`, `is_planar`). `None` for another surface.
pub(crate) fn outward(
    body: &Brep,
    face: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Plane, Vec3)>, PlanError> {
    let plane = match proved_plane(body, face, acc, budget, stop) {
        Ok(p) => p,
        Err(Halt::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(Halt::Stopped) => return Err(PlanError::Stopped),
    };
    let (Some(plane), Some(f)) = (plane, body.face(face)) else {
        return Ok(None);
    };
    let n = Vec3::from(plane.frame().z());
    let out = if f.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    };
    Ok(Some((plane, out)))
}

/// One end of an edge at a vertex: a closed edge through the vertex has two.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct End {
    pub(crate) edge: EdgeId,
    /// Its start (else its end).
    pub(crate) start: bool,
}

/// The ends of the edges at `v` (a closed edge's two ends both there), in the order the
/// vertex lists its edges.
pub(crate) fn ends_at(body: &Brep, v: VertexId) -> Vec<End> {
    let mut out = Vec::new();
    let Some(vertex) = body.vertex(v) else {
        return out;
    };
    for e in vertex.edges() {
        if e.start().id() == v {
            out.push(End {
                edge: e.id(),
                start: true,
            });
        }
        if e.end().id() == v {
            out.push(End {
                edge: e.id(),
                start: false,
            });
        }
    }
    out
}

/// The unit tangent of `end`'s edge leaving the vertex there.
pub(crate) fn leaving(body: &Brep, end: End) -> Option<Vec3> {
    let edge = body.edge(end.edge)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if end.start {
        curve
            .tangent_dir(interval.min(), Approach::Above)
            .map(Vec3::from)
    } else {
        curve
            .tangent_dir(interval.max(), Approach::Below)
            .map(|d| -Vec3::from(d))
    }
}

/// The point of `end`'s edge farthest along it from the vertex: its other end, or, for a
/// closed edge (whose other end is the vertex again), the point at the middle of its
/// interval.
fn far_point(body: &Brep, end: End) -> Option<Point3> {
    let edge = body.edge(end.edge)?;
    if edge.start().id() != edge.end().id() {
        return Some(if end.start {
            edge.end().point()
        } else {
            edge.start().point()
        });
    }
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    Some(curve.point(interval.evaluate(0.5)))
}

/// Two plane faces' planes and outward normals, and the vertex's four edge ends on them.
type FourEnds = ([(Plane, Vec3); 2], [End; 4]);

/// The vertex's four edge ends as the plan reads them: the two on each of two plane faces
/// that only those two bound there, with the faces' planes and outward normals (the pin's
/// `four_edges`). The pin's vertex has four open edges; scx's Boolean can leave a rim one
/// closed edge through the vertex, whose two ends count as two edges. `None` for any other
/// vertex.
fn four_ends(
    body: &Brep,
    v: VertexId,
    picked: &[EdgeId],
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FourEnds>, PlanError> {
    let ends = ends_at(body, v);
    let [_, _, _, _] = ends[..] else {
        return Ok(None);
    };
    // each end's edge's two faces
    let mut sides: Vec<(End, [FaceId; 2])> = Vec::new();
    for &end in &ends {
        let Some(edge) = body.edge(end.edge) else {
            return Ok(None);
        };
        if !picked.contains(&end.edge) {
            return Ok(None);
        }
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [f, g] = fins[..] else {
            return Ok(None);
        };
        if f == g {
            return Ok(None);
        }
        sides.push((end, [f, g]));
    }
    // a plane face two of the four ends bound, and no third
    let on = |face: FaceId| -> Vec<End> {
        sides
            .iter()
            .filter(|(_, faces)| faces.contains(&face))
            .map(|&(e, _)| e)
            .collect()
    };
    let mut pairs: Vec<((Plane, Vec3), [End; 2])> = Vec::new();
    let mut read: Vec<FaceId> = Vec::new();
    for (_, faces) in &sides {
        for &face in faces {
            if read.contains(&face) {
                continue;
            }
            read.push(face);
            if let [a, z] = on(face)[..]
                && let Some(n) = outward(body, face, acc, budget, stop)?
            {
                pairs.push((n, [a, z]));
            }
        }
    }
    // the two faces whose pairs take the four ends between them
    for (i, &(na, [a0, a1])) in pairs.iter().enumerate() {
        for &(nb, [b0, b1]) in pairs.iter().skip(i + 1) {
            if [b0, b1].contains(&a0) || [b0, b1].contains(&a1) {
                continue;
            }
            return Ok(Some(([na, nb], [a0, a1, b0, b1])));
        }
    }
    Ok(None)
}

/// The angle between unit vectors, radians.
pub(crate) fn angle(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// The round between the two faces at `v`, or `None` where the vertex is not one the module
/// plans (module docs, "What is planned"; the pin's `round_at`).
fn round_at(
    body: &Brep,
    v: VertexId,
    picked: &[EdgeId],
    radius: f64,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touching>, PlanError> {
    let Some(([(pa, na), (pb, nb)], ends)) = four_ends(body, v, picked, acc, budget, stop)? else {
        return Ok(None);
    };
    let phi = angle(na, nb);
    if !(phi.is_finite() && phi > MIN_WEDGE && phi < core::f64::consts::PI - MIN_WEDGE) {
        return Ok(None);
    }
    let Some(axis) = na.cross(nb).normalized().map(Vec3::from) else {
        return Ok(None);
    };
    // every edge leaves the vertex along the line, each face's two in opposite senses
    let mut leaves = [Vec3::new(0.0, 0.0, 0.0); 4];
    for (slot, &end) in leaves.iter_mut().zip(&ends) {
        let Some(d) = leaving(body, end) else {
            return Ok(None);
        };
        let off = angle(d, axis);
        if !(off < TANGENT || off > core::f64::consts::PI - TANGENT) {
            return Ok(None);
        }
        *slot = d;
    }
    let [a0, a1, b0, b1] = leaves;
    if a0.dot(a1) >= 0.0 || b0.dot(b1) >= 0.0 {
        return Ok(None);
    }
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let (cos, sin) = (fmath::cos(phi), fmath::sin(phi));
    // in each plane square to the line, into its face: away from the other plane's outside
    let ua = (nb - na * cos) * (-1.0 / sin);
    let ub = (na - nb * cos) * (-1.0 / sin);
    let width = radius * fmath::tan(phi / 2.0);
    let centre_off = (na + nb) * (-radius / (1.0 + cos));
    let tol = body.resolution().zone().mm();
    // each rail crosses its face's two edges before their far ends: there the far end is
    // further into the face than the rail
    for (&end, u) in ends.iter().zip([ua, ua, ub, ub]) {
        let Some(far) = far_point(body, end) else {
            return Ok(None);
        };
        let depth = (far - at).dot(u);
        if !(depth.is_finite() && depth > width + tol) {
            return Ok(None);
        }
    }
    // the four edges' extent along the line, and a radius more either way
    let mut reach = 0.0_f64;
    for end in &ends {
        let Some(extent) = body.edge(end.edge).and_then(scx_brep::Edge::bounding_box) else {
            return Ok(None);
        };
        let (lo, hi) = (extent.min(), extent.max());
        for x in [lo.x, hi.x] {
            for y in [lo.y, hi.y] {
                for z in [lo.z, hi.z] {
                    let along = (Point3::new(x, y, z) - at).dot(axis).abs();
                    if !along.is_finite() {
                        return Ok(None);
                    }
                    reach = reach.max(along);
                }
            }
        }
    }
    let half = reach + radius;
    let corner = at - axis * half;
    Ok(Some(Touching {
        vertex: v,
        at,
        planes: [(pa, na), (pb, nb)],
        edges: ends.map(|e| e.edge),
        radius,
        corner,
        tangent_points: [corner + ua * width, corner + ub * width],
        centre: corner + centre_off,
        axis,
        length: 2.0 * half,
    }))
}

/// The rounds between plane faces that touch at a vertex of the edges `asks` round: one per
/// such vertex (module docs), in the order the asked edges reach them (the pin's `plan`).
/// Empty where there is none, where an ask is not a circular round of one radius, or where
/// fewer than three edges are asked (four, or three with a closed one). The work is a count
/// of each asked edge's vertices' edge ends; only a vertex of four asked edge ends at one
/// radius reads its faces' planes, its edges' directions and its edges' convexity. `promotes`
/// ([`Cx::promotes`]) is whether a net at a vertex may be read as a ball or plane, for whether two
/// of a ball's rims touch there.
///
/// # Errors
///
/// A convexity read refused ([`character`]), a spent budget or a stop.
pub(crate) fn plan(
    body: &Brep,
    asks: &[BlendAsk],
    acc: Accuracy,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Touching>, PlanError> {
    let mut rounds = Vec::new();
    let mut picked: Vec<(EdgeId, f64)> = Vec::new();
    for a in asks {
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            return Ok(rounds);
        };
        picked.extend(a.edges.iter().map(|&e| (e, r.mm())));
    }
    if picked.len() < 3 {
        return Ok(rounds);
    }
    let edges: Vec<EdgeId> = picked.iter().map(|&(e, _)| e).collect();
    let size_of = |e: EdgeId| picked.iter().find(|&&(p, _)| p == e).map(|&(_, s)| s);
    let mut seen: Vec<VertexId> = Vec::new();
    for &(e, _) in &picked {
        stop.check().map_err(|_| PlanError::Stopped)?;
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for v in [edge.start().id(), edge.end().id()] {
            if seen.contains(&v) {
                continue;
            }
            seen.push(v);
            let ends = ends_at(body, v);
            // one size, finite and positive, on every edge at the vertex
            let mut radius = None;
            let mut one = ends.len() == 4;
            for end in &ends {
                match (size_of(end.edge), radius) {
                    (Some(s), None) if s.is_finite() && s > 0.0 => radius = Some(s),
                    (Some(s), Some(r)) if s == r => {}
                    _ => one = false,
                }
            }
            let (Some(radius), true) = (radius, one) else {
                continue;
            };
            // two rim circles of a ball: their rounds meet in a sharp line, continuous from the
            // smaller balls (decision D97, row PF6404), where the pin rolls the ball on
            let tol = body.resolution().approx().mm();
            let mut nets = crate::crease::Nets::new(promotes);
            nets.read_beside(body, ends.iter().map(|x| x.edge), tol, budget, stop)?;
            // a net the round below would take for a plane is one here too, promoted or not:
            // else the ball is rolled between two rims' planes and takes too much (issue 2585)
            for f in ends
                .iter()
                .filter_map(|x| body.edge(x.edge))
                .flat_map(|e| e.fins().map(|f| f.face))
            {
                let net = matches!(nets.surface(body, f), Some(Surface::Nurbs(_)));
                if net && let Some((plane, _)) = outward(body, f, acc, budget, stop)? {
                    nets.give(f, Surface::Plane(plane));
                }
            }
            if crate::crease::rims_touch(body, &nets, v, tol).is_some() {
                continue;
            }
            let Some(round) = round_at(body, v, &edges, radius, acc, budget, stop)? else {
                continue;
            };
            let mut convex = true;
            for &x in &round.edges {
                if character(body, x, radius, budget, stop)? != Character::Sharp(Bend::Convex) {
                    convex = false;
                    break;
                }
            }
            if convex {
                rounds.push(round);
            }
        }
    }
    Ok(rounds)
}

/// What `changes` left of edge `e` on `at`: `e` itself where it is still there, and each
/// new edge whose origins name it (a piece, or the edge redrawn shorter).
fn edge_pieces(changes: &Changes, at: &Brep, e: EdgeId) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = at.edge(e).map(scx_brep::Edge::id).into_iter().collect();
    out.extend(
        changes
            .edges
            .created
            .iter()
            .filter(|(x, os)| os.as_slice().contains(&Origin::Edge(e)) && at.edge(*x).is_some())
            .map(|(x, _)| *x),
    );
    out
}

/// What `changes` left of face `f` on `at`, as [`edge_pieces`] reads an edge's.
fn face_pieces(changes: &Changes, at: &Brep, f: FaceId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = at.face(f).map(scx_brep::Face::id).into_iter().collect();
    out.extend(
        changes
            .faces
            .created
            .iter()
            .filter(|(x, os)| os.as_slice().contains(&Origin::Face(f)) && at.face(*x).is_some())
            .map(|(x, _)| *x),
    );
    out
}

/// The refusal of `round`'s corner, for `cause`.
fn refuse(round: &Touching, cause: TouchingError) -> InsertError {
    InsertError::Touching {
        vertex: round.vertex,
        at: round.at,
        cause,
    }
}

/// The distance from `p` to the line through `at` along the unit `axis`.
fn off_line(p: Point3, at: Point3, axis: Vec3) -> f64 {
    let d = p - at;
    (d - axis * d.dot(axis)).length()
}

/// Whether `e` of `body` is a straight edge with both ends on the line through `at` along
/// `axis`, within `tol`.
fn on_rail(body: &Brep, e: EdgeId, at: Point3, axis: Vec3, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    crate::flat::line_of(curve, *interval, tol).is_some()
        && off_line(edge.start().point(), at, axis) <= tol
        && off_line(edge.end().point(), at, axis) <= tol
}

/// The two end edges of `face` on `body`, the cylinder `round`'s cut left (the pin's
/// `round_face`): one straight rail along each tangent line and two other edges. `None` for
/// any other face.
fn ends_of(body: &Brep, face: FaceId, round: &Touching) -> Option<[EdgeId; 2]> {
    let tol = body.resolution().zone().mm().max(round.radius * 1e-9) * 10.0;
    let [ta, tb] = round.tangent_points;
    let (mut rail_a, mut rail_b, mut ends) = (0_usize, 0_usize, Vec::new());
    let edges: Vec<EdgeId> = body
        .face(face)?
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| u.edge().id())
        .collect();
    for e in edges {
        if on_rail(body, e, ta, round.axis, tol) {
            rail_a += 1;
        } else if on_rail(body, e, tb, round.axis, tol) {
            rail_b += 1;
        } else {
            ends.push(e);
        }
    }
    match (ends.as_slice(), rail_a, rail_b) {
        (&[first, second], 1, 1) if first != second => Some([first, second]),
        _ => None,
    }
}

/// The cylinder's definition: the round of `round`'s radius between its two planes, the ball
/// inside the body, along the line the planes cross in, its rails the tangent lines.
fn definition(round: &Touching, cx: &Cx<'_>) -> Option<Blend> {
    let over = Extent1d::new(0.0, round.length)?;
    let res = cx.doc.resolution();
    let mut supports = Vec::with_capacity(2);
    for (&(plane, out), &t) in round.planes.iter().zip(&round.tangent_points) {
        let surface = Surface::Plane(plane);
        let rail = Curve::Line(Line::new(t, round.axis).ok()?);
        let side = if Vec3::from(plane.frame().z()).dot(out) < 0.0 {
            Side::Front
        } else {
            Side::Back
        };
        let pc = pcurve_of(&rail, &surface, over, res).ok()?;
        supports.push(Support::new(Arc::new(surface), side, pc));
    }
    let supports: [Support; 2] = supports.try_into().ok()?;
    let spine = Curve::Line(Line::new(round.corner, round.axis).ok()?);
    Blend::new(
        supports,
        spine,
        scx_surface::blend::Size::Constant(Length::from_mm(round.radius)),
        Section::Circle,
    )
    .ok()
}

/// The sliver `round`'s cut removes: its section (the corner, the arc between the tangent
/// points) extruded along the line by the sweep's length, with the face of its arc.
fn sliver(round: &Touching, cx: &mut Cx<'_>) -> Result<(Brep, FaceId), TouchingError> {
    let [ta, tb] = round.tangent_points;
    let frame =
        Frame::new(round.corner, round.axis, ta - round.corner).ok_or(TouchingError::Definition)?;
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let flat = |p: Point3| {
        let d = p - round.corner;
        Point2::new(d.dot(x), d.dot(y))
    };
    let (c, a, b, o) = (
        Point2::new(0.0, 0.0),
        flat(ta),
        flat(tb),
        flat(round.centre),
    );
    let segs = vec![
        Segment::line(c, a),
        Segment::arc(o, a, b, Sense::Forward),
        Segment::line(b, c),
    ];
    let region = Region::new(segs, Vec::new(), cx.doc.resolution())
        .map_err(|e| TouchingError::Make(e.into()))?;
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(round.length));
    let made = extrude(&region, &frame, span, cx).map_err(TouchingError::Make)?;
    let arc = made
        .faces
        .walls
        .first()
        .and_then(|w| w.get(1))
        .copied()
        .ok_or(TouchingError::Definition)?;
    Ok((made.body, arc))
}

/// `asks` with the turns before blended first where the chain passes a vertex at which two
/// plane faces only touch (module docs): the cylinder between them cut, then the chain
/// rounded on what is left, the cylinder's two end edges joining it at the same radius.
/// The changes are the cuts' and the blend's composed; the cylinder's face is among
/// [`Blended::made`], naming the first asked edge at its vertex and that edge's ask, and the
/// chain of the round on one of its end edges. A face made along the cut's end edges names
/// that end edge, which the input body does not have; a face made along what the cut left
/// of an asked edge names the asked edge.
///
/// `None`, nothing built, where no vertex is planned, an ask is not a circular round, a
/// setback is asked, or a turn may be swept (the pin's conditions: a round, no setbacks, no
/// swept turn).
///
/// # Errors
///
/// [`InsertError::Touching`] at a planned vertex whose cylinder is not cut cleanly
/// ([`TouchingError`]); the plan's, a spent budget or a stop; and the refusal of the chain's
/// rounds on the cut body, which is the answer: it names what does not fit.
pub(crate) fn first(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    route_tried(cx, |budget, cx| first_on(body, asks, opts, budget, cx))
}

/// [`first`] on `budget`, its report's work still to be stated.
///
/// # Errors
///
/// Those of [`first`].
fn first_on(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if !opts.setbacks.is_empty() || opts.any_swept() {
        return Ok(None);
    }
    let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
        return Ok(None);
    };
    let rounds =
        plan(body, asks, acc, cx.promotes(), budget, cx.stop).map_err(InsertError::Plan)?;
    if rounds.is_empty() {
        return Ok(None);
    }
    // each cylinder's definition, as the round its face is
    let mut defined = Vec::with_capacity(rounds.len());
    for round in &rounds {
        defined
            .push(definition(round, cx).ok_or_else(|| refuse(round, TouchingError::Definition))?);
    }
    // the cuts, one after another; the cylinders' faces followed through each
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    let mut cylinders: Vec<FaceId> = Vec::new();
    for round in &rounds {
        let (tool, arc) = swept(budget, cx, |cx| {
            sliver(round, cx).map_err(|e| refuse(round, e))
        })?;
        let cut = nested(budget, cx, |cx| {
            boolean(&at, &tool, BooleanOp::Subtract, cx)
        })
        .map_err(|e| refuse(round, TouchingError::Boolean(e)))?;
        // the sliver's faces stand for nothing of the body but the cylinder's, made at the
        // vertex
        let v = round.vertex;
        let mapped = operand_origins(cut.changes, |e| match e {
            Entity::Face(f) if f == arc => vec![Origin::Vertex(v)],
            _ => vec![Origin::Free],
        });
        // of the sliver's faces the cut leaves the cylinder's, as one face, and no other;
        // the cylinders cut before stay one face each
        let mut kept: Vec<FaceId> = Vec::new();
        for &c in &cylinders {
            match face_pieces(&mapped, &cut.body, c)[..] {
                [one] => kept.push(one),
                _ => return Err(refuse(round, TouchingError::OtherMaterial)),
            }
        }
        let made: Vec<FaceId> = mapped
            .faces
            .created
            .iter()
            .filter(|(_, os)| os.as_slice().contains(&Origin::Vertex(v)))
            .map(|(f, _)| *f)
            .collect();
        let [cylinder] = made[..] else {
            return Err(refuse(round, TouchingError::OtherMaterial));
        };
        if mapped
            .faces
            .created
            .iter()
            .any(|(f, os)| *f != cylinder && os.as_slice().iter().all(|o| *o == Origin::Free))
        {
            return Err(refuse(round, TouchingError::OtherMaterial));
        }
        kept.push(cylinder);
        cylinders = kept;
        changes = Some(match changes {
            None => mapped,
            Some(before) => before.then(mapped, &cut.body, |o| o),
        });
        at = cut.body;
    }
    let changes = changes.unwrap_or_default();
    // the chain on the cut body: what is left of each asked edge, and each cylinder's ends
    let mut asked: Vec<BlendAsk> = Vec::with_capacity(asks.len());
    let mut of: Vec<(EdgeId, EdgeId)> = Vec::new();
    for a in asks {
        let mut edges = Vec::new();
        for &e in &a.edges {
            let pieces = edge_pieces(&changes, &at, e);
            if pieces.is_empty() {
                let round = rounds.first().unwrap_or_else(|| unreachable!());
                return Err(refuse(round, TouchingError::EdgeGone { edge: e }));
            }
            of.extend(pieces.iter().map(|&p| (p, e)));
            edges.extend(pieces);
        }
        asked.push(BlendAsk {
            edges,
            size: a.size.clone(),
            section: a.section,
        });
    }
    let mut rules = Vec::new();
    for t in &opts.edge_turns {
        rules.extend(
            of.iter()
                .filter(|&&(_, e)| e == t.edge)
                .map(|&(p, _)| EdgeTurn { edge: p, ..*t }),
        );
    }
    // the end edges take the rule of the asked edges' highest group (the pin's `end_turn`)
    let end_turn = opts.edge_turns.iter().max_by_key(|t| t.group).copied();
    let mut ends_at: Vec<(usize, [EdgeId; 2], FaceId)> = Vec::new();
    for (round, &cylinder) in rounds.iter().zip(&cylinders) {
        let ends = ends_of(&at, cylinder, round)
            .ok_or_else(|| refuse(round, TouchingError::OtherMaterial))?;
        if ends
            .iter()
            .any(|x| asked.iter().any(|a| a.edges.contains(x)))
        {
            return Err(refuse(round, TouchingError::OtherMaterial));
        }
        // the ask of the first asked edge at the vertex, which holds the radius
        let ask = asks
            .iter()
            .position(|a| a.edges.contains(&round.edges[0]))
            .unwrap_or(0);
        if let Some(a) = asked.get_mut(ask) {
            a.edges.extend(ends);
        }
        if let Some(t) = end_turn {
            rules.extend(ends.map(|edge| EdgeTurn {
                edge,
                vertex: None,
                ..t
            }));
        }
        ends_at.push((ask, ends, cylinder));
    }
    let inner = BlendOptions {
        edge_turns: rules,
        edge_extensions: opts.extensions_on(body, &at, of.iter().copied().filter(|(p, e)| p != e)),
        ..opts.clone()
    };
    // the rounds cut here and the chain's are one blend's (row `PF9234`)
    let earlier = crate::plan::Earlier::of(opts, &cylinders, &[]);
    let Blended {
        done,
        mut made,
        corners,
        ends: _,
    } = nested_blend(budget, cx, |cx| {
        blend_past_touching(&at, &asked, &inner, earlier, cx)
    })
    .map_err(|e| {
        // the chain's ball stands still on a cylinder cut here: the two faces touch there
        // still, as where the cut itself is refused, and the body with that cylinder is not
        // the caller's (row `PF8174`)
        let still = match &e {
            InsertError::Plan(PlanError::Trace {
                cause: TraceError::StandsStill { face, .. },
                ..
            }) => rounds
                .iter()
                .zip(&cylinders)
                .find(|&(_, c)| c == face)
                .map(|(round, _)| round),
            _ => None,
        };
        if let Some(round) = still {
            return refuse(round, TouchingError::StandsStill);
        }
        let picks = of.iter().copied().collect();
        e.end_as_asked(body, (&at, &changes), &picks, 0)
    })?;
    // a face made along what the cut left of an asked edge names the asked edge
    for m in &mut made {
        if let Some(&(_, e)) = of.iter().find(|&&(p, _)| p == m.edge) {
            m.edge = e;
        }
    }
    // each cylinder's face, as the blend left it
    for ((round, (ask, ends, cylinder)), blend) in rounds.iter().zip(&ends_at).zip(defined) {
        let chain = made.iter().find(|m| ends.contains(&m.edge)).map_or_else(
            || made.iter().map(|m| m.chain + 1).max().unwrap_or(0),
            |m| m.chain,
        );
        for face in face_pieces(&done.changes, &done.body, *cylinder) {
            made.push(MadeFace {
                wedge: None,
                face,
                edge: round.edges[0],
                chain,
                ask: *ask,
                blend: crate::MadeBlend::Rolled(blend.clone()),
            });
        }
    }
    let corners = crate::made_corner::traced(corners, &changes);
    let changes = changes.then(done.changes, &done.body, |o| o);
    let report = reported_again(&done.body, &done.report, 0);
    Ok(Some(Blended::new(
        Done::new(done.body, changes, report),
        made,
        corners,
    )))
}

impl scx_brep::Located for TouchingError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Make(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::EdgeGone { edge } => edge.loci(),
            Self::OtherMaterial | Self::Definition | Self::StandsStill => Vec::new(),
        }
    }
}
