// Written for solidcorex. Apache-2.0.
//! Stage 3: merged points (the 11-27 merged-points row; 72 §12.4 row 4).
//!
//! Contacts within coincidence of each other are one place. The components are fixed
//! before anything merges: two contacts join when they name the same vertex or their
//! midpoints lie within the larger of their two reaches; the components are the transitive
//! closure. Each component is one [`Point`]:
//!
//! 1. On each side, an edge member within coincidence of one of the edge's end vertices is
//!    that vertex; members are kept once each; an edge is dropped when one of its ends is
//!    a member, and a face when one of its edges or vertices is.
//! 2. Two vertices of one side left in one point: within coincidence of each other they are
//!    [`BooleanRefusal::VerticesWithinCoincidence`]. Only joined through a chain of contacts,
//!    they are two places (PT62, the pin's `find_proto_vertex_holding`): the component is
//!    split, each contact going to the vertex its member is (or ends an edge within
//!    coincidence of), else to its nearest compatible vertex. A vertex is compatible when the
//!    contact's other member is not on a face whose surface the vertex is proved farther from
//!    than their coincidence (the pin's `proto_vertex_incidence_conflicts`, #20780). With
//!    none compatible the contact is [`BooleanRefusal::ChainContactUnplaced`]: where the pin
//!    would take a vertex the test ruled out, scx has no proof for any. An entity of the
//!    other side the split would cut twice within its coincidence (one vertex in two parts,
//!    or two points of one edge or face within the larger reach) is
//!    [`BooleanRefusal::ChainCutTwice`]: a sliver no body holds. The pin's default instead
//!    combines the chain into one proto vertex at the members' mean; scx keeps distinct
//!    vertices distinct (docs/88 boolean-finish slice 2).
//! 3. The point is `a`'s vertex if it has one, else `b`'s, else the mean of the members'
//!    points; its gap is the largest distance from a member's own point to it. One crossing
//!    alone of an edge with a face read through its fitted net is placed on the edge
//!    ([`Contact::placed_by`]): the pin's `find_position_from_pcs` places every definition on
//!    its lower-dimensional member, scx only where the other member is an approximation.
//!    A fitted edge that touches a face where the surfaces say is placed on the face
//!    ([`crate::fitted_touch`]): there the edge is the approximation.
//! 4. A point whose contacts' places (vertex, else midpoint; tangent hits left out) spread
//!    farther apart than twice the largest reach among them is [`BooleanRefusal::SpreadPastCoincidence`]: chained contacts are
//!    not one place past that (clause (f) of Brett's 12-10 sub-resolution ruling, PF2789).
//!    Contacts that all are one crossing of the same two edges ([`crate::one_crossing`], PF8437)
//!    are one place still: the edges' closest approach, its gap the farthest a contact's member
//!    stands from there.
//!
//! The vertex clearance of one operand is checked only where the other operand meets it:
//! two close vertices nothing meets cannot change the result.

use core::convert::Infallible;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Stage, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::cert::EdgeEnd;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_ssi::analytic::Intersection;
use scx_surface::{Closed, Plane, Surface};

use crate::contact::{Contact, Member, On, Span, Touched, pair_accuracy};
use scx_num::budget::{Budget, Stop};

use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::{Operands, Side, recorded, surface_foot};
use crate::given::Given;
use crate::one_crossing::one_crossing;
use crate::rim_touch::seam_of;

/// One merged point: where the operands meet, as one place.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Point {
    /// The point.
    pub(crate) at: Point3,
    /// The operand vertex that is the point, if any: `a`'s before `b`'s.
    pub(crate) anchor: Option<(Side, VertexId)>,
    /// The largest distance from a member's own point to `at`, in mm: the accuracy a vertex
    /// made here records (as `Measured`, when above the points' rounding).
    pub(crate) gap: f64,
    /// The entities of `a`, then of `b`, that pass through the point, each in key order:
    /// at most one vertex per side, then edges, then faces.
    pub(crate) on: [Vec<On>; 2],
    /// Whether an edge touches a surface here without crossing it.
    pub(crate) tangent: bool,
    /// Whether a member vertex is held on a face past its own coincidence in a plane band
    /// (`Contact::banded`), or stands for a lens a lone touch holds (`faceface`'s
    /// `lone_lens`, PF3383): the vertex made here records `gap` (PF3261, PF3262).
    pub(crate) banded: bool,
    /// The farthest a crossing merged here stands from `at`, in mm, where that is past the
    /// anchor vertex's coincidence, else zero (PF4150): step 1 drops a crossing on an edge
    /// whose end is a member, so `gap` does not hold it. Only the vertex made here records
    /// it; the curves through the point read `gap` as before.
    pub(crate) crossed: f64,
    /// The edges that cross a face of the other side here, off all of that side's edges
    /// ([`crossed_inside`]).
    pub(crate) inside: Vec<Inside>,
}

/// An edge crossing a face of the other side.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Inside {
    /// The face's side.
    pub(crate) side: Side,
    /// The face crossed.
    pub(crate) face: FaceId,
    /// The edge of the other side.
    pub(crate) edge: EdgeId,
}

/// Which edges cross a face at a merged point that is on faces alone on that face's side (`on`: the
/// point's entities), read from its own contacts. The point says less: it is through every face about a
/// vertex on it, and one touch among its contacts makes it a touch. An edge that crosses a face
/// takes both the walls it bounds across it, and no other (PF11658).
fn crossed_inside<'c>(
    on: [&[Member]; 2],
    contacts: &(impl Iterator<Item = &'c Contact> + Clone),
) -> Vec<Inside> {
    let mut out: Vec<Inside> = Vec::new();
    for (side, on) in Side::BOTH.into_iter().zip(on) {
        if !on.iter().all(|m| matches!(m.on, On::Face { .. })) {
            continue;
        }
        out.extend(contacts.clone().filter(|c| !c.tangent).filter_map(|c| {
            match (member(c, side).on, member(c, side.other()).on) {
                (On::Face { face, .. }, On::Edge { edge, .. }) => Some(Inside { side, face, edge }),
                _ => None,
            }
        }));
    }
    out.sort_unstable_by_key(|x| (x.side, x.face, x.edge));
    out.dedup();
    out
}

impl Point {
    /// The operands' faces, edges and corners it was found on.
    pub(crate) fn entities(&self) -> impl Iterator<Item = (Side, Entity)> + '_ {
        (Side::BOTH.into_iter().zip(&self.on)).flat_map(|(side, on)| {
            on.iter().map(move |on| {
                let what = match *on {
                    On::Vertex(v) => Entity::Vertex(v),
                    On::Edge { edge, .. } => Entity::Edge(edge),
                    On::Face { face, .. } => Entity::Face(face),
                };
                (side, what)
            })
        })
    }
}

/// Whether `c` and `d` are two places however near: one is on a seam, or at its end, that is
/// apart from a wall of the other side (PF6253, [`crate::own_crossing::OwnCrossings`]), and the other
/// on what bounds that wall. Two seams inside the lens of two crossing walls stand nearer
/// each other than the resolution where the lens is no thicker; made one, they pinch it.
fn seams_apart(ops: Operands<'_>, touched: &Touched, c: &Contact, d: &Contact) -> bool {
    let apart = touched.apart();
    // Two seams that cross each other's walls at one place are at one place there.
    let one_place = |e: EdgeId, c: &Contact, d: &Contact, side: Side| {
        let (own, theirs) = (member(c, side), member(d, side.other()));
        let On::Edge { edge: x, .. } = theirs.on else {
            return false;
        };
        apart.cross_at_one(ops, side, [e, x], own.point, c.reach.min(d.reach))
    };
    let one = |c: &Contact, d: &Contact, side: Side| {
        let body = ops.of(side.other());
        let bounds = |e: EdgeId| {
            let ed = body.edge(e);
            ed.iter()
                .flat_map(|x| x.fins())
                .map(|fin| fin.face)
                .collect::<Vec<_>>()
        };
        let walls = || match member(d, side.other()).on {
            On::Vertex(v) => body
                .vertex(v)
                .iter()
                .flat_map(|v| v.edges())
                .flat_map(|e| bounds(e.id()))
                .collect(),
            On::Edge { edge, .. } => bounds(edge),
            On::Face { .. } => Vec::new(),
        };
        match member(c, side).on {
            On::Vertex(v) => apart.vertex(side, v, walls()),
            On::Edge { edge, .. } => {
                apart.edge(side, edge, walls()) && !one_place(edge, c, d, side)
            }
            On::Face { .. } => false,
        }
    };
    !apart.is_empty() && Side::BOTH.into_iter().any(|s| one(c, d, s) || one(d, c, s))
}

/// The components of `contacts`, each a list of contact indices in order, the components
/// in order of their lowest index.
fn components(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<usize>>, BooleanError> {
    let mut sets: Vec<usize> = (0..contacts.len()).collect();
    // Shared vertices, each member read as step 1 reads it ([`as_vertex`]): a contact on an
    // edge within coincidence of its end is on that vertex, and a vertex holds every point
    // within its own reach, however far the contacts' midpoints stand apart (the pin's
    // proto vertex holding its vertex's ball, `find_or_create_proto_vertex_crossing`;
    // PF2244: a seam vertex 1e-5 off a bar's edge, its drop on the edge and the seam's
    // crossing of the face beside it, midpoints 1.12e-5 apart).
    let mut first: BTreeMap<(Side, VertexId), usize> = BTreeMap::new();
    for (i, c) in contacts.iter().enumerate() {
        for side in Side::BOTH {
            if let Some(v) = as_vertex(ops, side, c) {
                match first.get(&(side, v)) {
                    Some(&j) => union_find::join(&mut sets, i, j),
                    None => {
                        first.insert((side, v), i);
                    }
                }
            }
        }
    }
    // Midpoints within reach: a sweep along x, the window the largest reach.
    let mids: Vec<Point3> = contacts.iter().map(Contact::mid).collect();
    let window = contacts.iter().map(|c| c.reach).fold(0.0, f64::max);
    let mut by_x: Vec<usize> = (0..contacts.len()).collect();
    by_x.sort_by(|&i, &j| {
        let (p, q) = (mids.get(i), mids.get(j));
        p.map(|p| p.x)
            .partial_cmp(&q.map(|q| q.x))
            .unwrap_or(core::cmp::Ordering::Equal)
            .then(i.cmp(&j))
    });
    for (k, &i) in by_x.iter().enumerate() {
        let (Some(pi), Some(ci)) = (mids.get(i), contacts.get(i)) else {
            continue;
        };
        for &j in by_x.iter().skip(k + 1) {
            let (Some(pj), Some(cj)) = (mids.get(j), contacts.get(j)) else {
                continue;
            };
            if pj.x - pi.x > window {
                break;
            }
            if pi.distance(*pj) <= ci.reach.max(cj.reach) && !seams_apart(ops, touched, ci, cj) {
                union_find::join(&mut sets, i, j);
            }
        }
    }
    // PF3679: two crossings of one edge within the larger reach of each other are one place
    // (Brett's 12-12 sub-resolution ruling): the edge's piece between them is shorter than
    // the resolution, and no body holds it. Their midpoints can stand past the reach where a
    // contact's other member lies off the edge (the edge passing another edge `w` off it,
    // `w` under the zone, and crossing a face beside that edge: the midpoints stand
    // `w sqrt(5) / 2` apart), so the members on the edge are read too. Tangent contacts are
    // placed only along their stretch ([`one_touch`]) and left out.
    // perf: one map entry per contact's edge member; a pairwise scan within each edge's
    // crossings (an edge has a few).
    let mut on_edge: BTreeMap<(Side, EdgeId), Vec<usize>> = BTreeMap::new();
    for (i, c) in contacts.iter().enumerate() {
        if c.tangent {
            continue;
        }
        for side in Side::BOTH {
            if let On::Edge { edge, .. } = member(c, side).on {
                on_edge.entry((side, edge)).or_default().push(i);
            }
        }
    }
    for ((side, _), at) in &on_edge {
        for (k, &i) in at.iter().enumerate() {
            for &j in at.iter().skip(k + 1) {
                let (Some(ci), Some(cj)) = (contacts.get(i), contacts.get(j)) else {
                    continue;
                };
                let d = member(ci, *side).point.distance(member(cj, *side).point);
                if d <= ci.reach.max(cj.reach) {
                    union_find::join(&mut sets, i, j);
                }
            }
        }
    }
    // A tangent contact of two edges and a contact of one of them with an end vertex of the
    // other, joined along the stretch between them that the two edges share.
    for (i, c) in contacts.iter().enumerate() {
        if !c.tangent {
            continue;
        }
        for (j, d) in contacts.iter().enumerate() {
            if i != j
                && union_find::root(&mut sets, i) != union_find::root(&mut sets, j)
                && one_touch(ops, contacts, c, d, budget, stop)?
            {
                union_find::join(&mut sets, i, j);
            }
        }
    }
    Ok(union_find::groups(
        &mut sets,
        (0..contacts.len()).map(|i| (i, i)),
    ))
}

/// Whether the tangent contact `c` of two edges and the contact `d` are one touch: `d` holds
/// `c`'s edge of one side and an end vertex of `c`'s edge of the other side, the hit's
/// tangency is at the vertex (the angle between the edges proved smaller there:
/// [`tangent_at_end`]), the other edge stays on one side of the first
/// over the piece from `c`'s foot to the vertex (no other contact of the two lies inside it),
/// and that piece is proved within `c`'s reach of the first edge ([`piece_near`]). A tangent
/// hit is placed only to within the stretch along which the two edges are within coincidence
/// of each other (a double root), so where that stretch reaches the vertex, the hit is the
/// touch the vertex already makes; two points there would cut a sliver no body holds. Two
/// edges crossing at the vertex are one touch only where they are proved to part from it all
/// the way past the hit ([`parting_from_the_corner`]), and not else, even where the piece
/// stays in reach: there `c` is a tangency of its own along the piece (PF983's 4.003 ledge round, whose arc runs
/// parallel to the wall round's arc 1.5e-6 off at the hit, 1e-3 from the corner where the two
/// are 7.5e-4 radians apart). The tangent form of the pin's one proto vertex per crossing
/// (`is_same_edge_face_crossing`, #17595), which proves a piece in the band the same way.
/// Where the piece is in reach but neither angle is proved nonzero (the two may be tangent at
/// both points), the hit is the vertex's touch where the other edge parts from the first past
/// the hit ([`parts_past`]) with no other contact of the two before it: the stretch within
/// reach then runs from the vertex through the hit and ends in the edge, one touch (PF1793: a
/// G2 round's profile ending on the rim arc of the body it was carried on, the two within
/// 1e-14 over the 2e-5 to the hit, their angles enclosed to 7e-13 at both, within the reach
/// for 0.07 along and parted by 0.24).
/// Where it does not part (two edges running along each other to an end), whether the hit is
/// the vertex's touch is not decided: [`BooleanRefusal::TouchUndecided`].
fn one_touch(
    ops: Operands<'_>,
    contacts: &[Contact],
    c: &Contact,
    d: &Contact,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for side in Side::BOTH {
        let other = side.other();
        let (On::Edge { edge: e, t: te }, On::Edge { edge: g, t: tg }) =
            (member(c, side).on, member(c, other).on)
        else {
            return Ok(false);
        };
        let (On::Edge { edge: e2, .. }, On::Vertex(v)) = (member(d, side).on, member(d, other).on)
        else {
            continue;
        };
        if e2 != e {
            continue;
        }
        let (Some(ee), Some(ge)) = (ops.of(side).edge(e), ops.of(other).edge(g)) else {
            continue;
        };
        let (
            EdgeShape::Curve {
                curve: ec,
                interval: ei,
            },
            EdgeShape::Curve {
                curve: gc,
                interval: gi,
            },
        ) = (ee.shape(), ge.shape())
        else {
            continue;
        };
        let [v0, v1] = ge.ends();
        let tv = if v == v0 {
            gi.min()
        } else if v == v1 {
            gi.max()
        } else {
            continue;
        };
        // g stays on one side of e over the piece: no other contact of the two edges lies
        // inside it (the hits are every meeting of the two, so a crossing between would be one)
        let (lo, hi) = (tg.min(tv), tg.max(tv));
        if contacts.iter().any(|k| {
            !core::ptr::eq(k, c)
                && !core::ptr::eq(k, d)
                && matches!(member(k, side).on, On::Edge { edge, .. } if edge == e)
                && matches!(member(k, other).on, On::Edge { edge, t } if edge == g && lo < t && t < hi)
        }) {
            continue;
        }
        // the tangency the hit stands for is at v ([`tangent_at_end`])
        let foot = ec
            .invert_within(gc.point(tv), Some(ei), budget, stop)
            .map_err(|x| curve_error(x, e, side))?
            .foot()
            .at;
        let at_end = tangent_at_end(ec, ei, (foot, te), gc, (tv, tg), tv == gi.max(), c.reach);
        if at_end == AtEnd::Apart
            && !parting_from_the_corner((ec, ei), (foot, te), (gc, gi), (tv, tg), d.reach)
        {
            continue;
        }
        // the distance to the edge, not to its curve run on: a foot outside the edge's
        // interval gives way to the nearer end (a point of the edge, so still a bound)
        let near = |p: Point3, budget: &mut Budget| -> Result<f64, BooleanError> {
            let inv = ec
                .invert_within(p, Some(ei), budget, stop)
                .map_err(|x| curve_error(x, e, side))?;
            Ok(if inv.is_inside() {
                inv.foot().distance
            } else {
                let [s, t] = [ei.min(), ei.max()].map(|t| ec.point(t).distance(p));
                s.min(t)
            })
        };
        if piece_near(gc, (tg, tv), c.reach, &near, budget).map_err(|x| match x {
            PieceError::Boolean(b) => b,
            PieceError::Curve(x) => curve_error(x, g, other),
        })? {
            // Neither angle proved nonzero: the hit is the vertex's touch where the stretch
            // the two share, from the vertex through the hit, ends in `g` (it parts from `e`
            // past the hit) with no other contact of the two before it parts.
            if at_end == AtEnd::Undecided {
                let parts = parts_past(gc, gi, (tg, tv), budget, &|p, budget| {
                    let inv = ec
                        .invert_within(p, Some(ei), budget, stop)
                        .map_err(|x| curve_error(x, e, side))?;
                    let foot = inv.foot();
                    Ok(inv.is_inside()
                        && ei.min() < foot.at
                        && foot.at < ei.max()
                        && foot.distance > c.reach)
                })?;
                let alone = parts.is_some_and(|out| {
                    let (lo, hi) = (tg.min(out), tg.max(out));
                    !contacts.iter().any(|k| {
                        !core::ptr::eq(k, c)
                            && !core::ptr::eq(k, d)
                            && matches!(member(k, side).on, On::Edge { edge, .. } if edge == e)
                            && matches!(member(k, other).on, On::Edge { edge, t } if edge == g && lo <= t && t <= hi)
                    })
                });
                if !alone {
                    return Err(BooleanError::Refused(BooleanRefusal::TouchUndecided {
                        operand: other.operand(),
                        vertex: v,
                        edge: e,
                    }));
                }
            }
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the point of `side`'s edge `e` and `other`'s edge `g` at `g`'s parameter `tg` is
/// the touch an end vertex `v` of `g` already makes on `e`: a contact holds `v` and `e` (or an
/// end of `e` at it), and the piece of `g` from `tg` to `v` is proved within `reach` of `e`
/// ([`piece_near`]). The two edges then share the stretch from the vertex through the point
/// within their coincidence, so a point there is no crossing of theirs, only a place along
/// that stretch: two points would cut a sliver no body holds, as [`one_touch`] reads for a
/// tangent hit. A line meeting an arc that leaves it tangent at their common vertex (row
/// PF2074: a body's end edge and the section arc of a round tangent to the wall that edge lies
/// on) is within the coincidence of the arc for a stretch from the vertex, so a span of the
/// line on the round's face ends on the arc somewhere along it. The reach is the contact's
/// own (recorded accuracies); nothing is widened.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn touch_of_vertex(
    ops: Operands<'_>,
    contacts: &[&Contact],
    side: Side,
    e: EdgeId,
    (g, tg): (EdgeId, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let other = side.other();
    let (Some(ee), Some(ge)) = (ops.of(side).edge(e), ops.of(other).edge(g)) else {
        return Ok(false);
    };
    let EdgeShape::Curve {
        curve: gc,
        interval: gi,
    } = ge.shape()
    else {
        return Ok(false);
    };
    let e_ends = ee.ends();
    for (v, tv) in ge.ends().into_iter().zip([gi.min(), gi.max()]) {
        let held = contacts.iter().any(|k| {
            matches!(member(k, other).on, On::Vertex(w) if w == v)
                && match member(k, side).on {
                    On::Edge { edge, .. } => edge == e,
                    On::Vertex(u) => e_ends.contains(&u),
                    On::Face { .. } => false,
                }
        });
        if !held {
            continue;
        }
        if piece_near_edge(ops, side, e, (g, gc), (tg, tv), reach, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the piece of `g`'s curve `gc` (an edge of the other side) between `ends` is proved
/// within `reach` of `side`'s edge `e` ([`piece_near`]): of the edge, not its curve run on, so
/// a foot outside its interval gives way to the nearer end.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn piece_near_edge(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    piece: (EdgeId, &Curve),
    ends: (f64, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(ee) = ops.of(side).edge(e) else {
        return Ok(false);
    };
    let EdgeShape::Curve { interval: ei, .. } = ee.shape() else {
        return Ok(false);
    };
    piece_near_run(ops, side, (e, ei), piece, ends, reach, budget, stop)
}

/// [`piece_near_edge`] against the run `ei` of the edge `e` alone, whatever the rest of the
/// edge passes.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn piece_near_run(
    ops: Operands<'_>,
    side: Side,
    (e, ei): (EdgeId, &Extent1d),
    (g, gc): (EdgeId, &Curve),
    ends: (f64, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(ee) = ops.of(side).edge(e) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve: ec, .. } = ee.shape() else {
        return Ok(false);
    };
    let near = |p: Point3, budget: &mut Budget| -> Result<f64, BooleanError> {
        let inv = ec
            .invert_within(p, Some(ei), budget, stop)
            .map_err(|x| curve_error(x, e, side))?;
        Ok(if inv.is_inside() {
            inv.foot().distance
        } else {
            let [s, t] = [ei.min(), ei.max()].map(|t| ec.point(t).distance(p));
            s.min(t)
        })
    };
    piece_near(gc, ends, reach, &near, budget).map_err(|x| x.into_boolean(g, side.other()))
}

/// A crossing of an edge with a face that is the touch an end vertex of the edge already
/// makes on that face ([`face_touch_of_vertex`]): the contact left out, and what it read.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct VertexTouch {
    /// The side of the edge and its vertex.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The vertex the crossing is read as.
    pub(crate) vertex: VertexId,
    /// Which end of the edge it is read at: a closed edge has one vertex at both.
    pub(crate) end: EdgeEnd,
    /// The crossing's parameter on the edge.
    pub(crate) t: f64,
    /// The other side's faces the reading was proved against, in id order: the face crossed,
    /// or every face of the edge crossed (PF6816). One crossing and one sliver however many
    /// they are; the section of any of them with a face of [`VertexTouch::edge`] may end at
    /// the vertex.
    pub(crate) faces: Vec<FaceId>,
    /// The crossing's point, as found.
    pub(crate) at: Point3,
    /// Whether the piece of the edge from the crossing to the vertex may stand off the face
    /// past what the operands cannot tell apart (PF3444): `false` where it is proved within
    /// the edge's, the vertex's and the face's own recorded accuracies there and the
    /// rounding of copies, an exact touch that removes nothing (the coordinator's 12-12
    /// "inside the coincidence" ruling); `true` where a sliver thinner than the resolution
    /// but past those accuracies may be cut, which is recorded and warned.
    pub(crate) removes: bool,
    /// The flat wall the two operands share, where the crossing was read by one
    /// ([`beside_one_wall`]).
    pub(crate) corner: Option<SharedWall>,
}

/// The sliver the crossings read as one end's touch cut off an edge ([`end_cuts`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct EndCut {
    /// The side of the edge.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The vertex at that end.
    pub(crate) vertex: VertexId,
    /// The crossings' points, the farthest from the end along the edge first: the sliver runs
    /// from it to the end, and the others lie on it.
    pub(crate) at: Vec<Point3>,
    /// Which end of the edge it is at.
    pub(crate) end: EdgeEnd,
    /// The farthest crossing's parameter on the edge.
    pub(crate) t: f64,
    /// Every face of the other side a crossing was proved against ([`VertexTouch::faces`]), in
    /// id order.
    pub(crate) faces: Vec<FaceId>,
}

/// Row `PF6816`: the removals `touches` make ([`VertexTouch::removes`]), one per edge and end.
/// Crossings read as the same end's touch (one place read against a rim and against each of
/// its faces, or two places along the edge) cut pieces that lie one in the other along the
/// edge from that end, in the order of their parameters; their distances from the vertex need
/// not grow along a curved edge. The two ends of a closed edge are one vertex and two
/// removals: their pieces share no more than it.
pub(crate) fn end_cuts(touches: &[VertexTouch]) -> Vec<EndCut> {
    let mut by_end: BTreeMap<(Side, EdgeId, EdgeEnd), Vec<&VertexTouch>> = BTreeMap::new();
    for t in touches.iter().filter(|t| t.removes) {
        by_end.entry((t.side, t.edge, t.end)).or_default().push(t);
    }
    by_end
        .into_iter()
        .filter_map(|((side, edge, end), mut cut)| {
            cut.sort_by(|p, q| match end {
                EdgeEnd::Start => q.t.total_cmp(&p.t),
                EdgeEnd::End => p.t.total_cmp(&q.t),
            });
            let (vertex, t) = cut.first().map(|c| (c.vertex, c.t))?;
            let faces: BTreeSet<FaceId> = cut.iter().flat_map(|c| c.faces.clone()).collect();
            let mut at: Vec<Point3> = cut.into_iter().map(|t| t.at).collect();
            at.dedup();
            Some(EndCut {
                side,
                edge,
                vertex,
                at,
                end,
                t,
                faces: faces.into_iter().collect(),
            })
        })
        .collect()
}

/// PF3679: an edge's piece between two of its crossings that stage 3 made one point (within
/// the larger reach of each other, [`components`]): shorter than the resolution, so no body
/// holds it, and gone with the faces' strip beside it (Brett's 12-12 sub-resolution
/// ruling). Only crossings farther apart than the operands can tell apart (the edge's own
/// recorded accuracy, the largest of the other side's members', the rounding of copies and
/// the solvers' numeric zero of the edge's size; the coordinator's 12-12 "inside the
/// coincidence" and 12-13 "decided in 3D" rulings) remove a piece; within that the two are
/// one exact place, and no `Shortened` is made.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Shortened {
    /// The side of the edge.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The merged point.
    pub(crate) at: Point3,
    /// The other side's faces the crossings lie on (a face crossed, or the faces of an edge
    /// passed): the pair of one of these and one of the edge's faces bounds the piece.
    pub(crate) crossed: Vec<FaceId>,
    /// The largest reach of the crossings' contacts: the piece lies within it of
    /// [`Shortened::at`], where another record must stand to hold it (PF3794).
    pub(crate) reach: f64,
}

/// Stage 3's merged points (see [`merge`]) and the edge pieces they shortened away.
#[derive(Debug, Clone, PartialEq, Default)]
pub(crate) struct Merged {
    /// The merged points, in order.
    pub(crate) points: Vec<Point>,
    /// Each edge two of whose crossings one point holds, once per point and edge.
    pub(crate) shortened: Vec<Shortened>,
}

/// PF3279, route (A) of the coordinator's 12-12 ruling: the vertex of `side` that the crossing
/// `c` of `side`'s edge with the other side's face is the touch of, if any. `c` holds an edge
/// `g` of `side` at `tg` (inside it, not read as an end by [`own_end`]) and a face `f` of the
/// other side; it is that vertex's touch when an end `v` of `g` is a corner where the two
/// operands' rims meet (another contact holds `v` on an edge or vertex of `f`'s boundary), and
/// the piece of `g` from `tg` to `v` is proved within `c`'s reach of `f`'s surface the whole
/// way ([`piece_near`], an enclosure, not samples). The edge then lies in the face from the
/// corner through the point within their coincidence, and the section of the two faces ends at
/// that corner, so the point is no crossing of theirs, only a place along that stretch, as
/// [`touch_of_vertex`] reads for two edges: a second point there would cut a sliver no body
/// holds (12-12 sub-resolution ruling). A vertex held on `f`'s inside only, a seam of `f` among it, is no
/// corner of the section: the section crosses the rim at the crossing itself, wherever the vertex lies (a
/// screw a few zones off its hole: the hole's rim crosses the shank's wall `1.5e-5` from the
/// rim's seam vertex, which lies within the wall's coincidence, and the crescent ends at the
/// crossing). That reading, not the edge's angle to the face, separates the two (the
/// coordinator's 12-12 route A criterion (2)). The rod moved `-1e-10` across the
/// thread's rim with the thread seamed at the touch: the seam helix stands `1e-10 - 2.82
/// theta^2` from the moved rod wall, so it crosses the wall `3.5e-5` from the corner, the
/// crescent between the seam and the section narrower than the zone. The reach is the
/// contact's own (recorded accuracies); nothing is widened. `held_vertices` holds each
/// vertex some contact has as a member. The piece must also lie certainly within the
/// crossing's own uncertainty along the edge ([`within_crossing_uncertainty`], rod-review-4
/// item 1): a crossing the section resolves apart from the vertex is a real one, however
/// long a piece is proved within reach (the rod moved `-3e-6`, its seam crossing `6.09e-3`
/// from the corner, which main builds through), and a piece whose length bracket is not
/// found is never read.
///
/// A touch `c` (`c.tangent`: `g` reaches `f`'s surface and turns back) is a place of its own,
/// but where it is read on a face and the caller stated `g` one with an edge of the other side
/// ([`Fact::SameEdge`](crate::Fact::SameEdge), row `PF6388`, [`Given::is_end_of`]).
///
/// Row `PF7301`: where the edge crossed ends at that corner too, the two edges are read against
/// each other alone ([`one_corner`]).
///
/// Row `PF6816`: a crossing within coincidence of an edge of the face is read on that edge, so
/// the contact names two edges and either of the rim's faces may be the one crossed. It is the
/// vertex's touch where the reading above holds against each face the edge bounds, and against
/// the edge itself ([`within_edge_crossing`], [`piece_near_edge`]). Two rails of one chamfer pair, fitted
/// apart by `6.8e-7`, leave their common corner at `1.4e-2` radians: one crosses the other's
/// bevel `4.3e-5` along instead of at the corner, both read on the rail there, and a third
/// edge both bodies hold was cut at that place in one of them only.
///
/// perf: per crossing of an edge inside it with a face or an edge, a set lookup per end; where an end
/// is held, a scan of the contacts, a length bound, a surface foot and two derivative and
/// normal enclosures, then the piece's proof (a surface foot per end, more per halving).
#[allow(clippy::too_many_arguments)]
pub(crate) fn face_touch_of_vertex(
    ops: Operands<'_>,
    touched: &Touched,
    given: &Given,
    contacts: &[Contact],
    spans: &[Span],
    held_vertices: &BTreeSet<(Side, VertexId)>,
    c: &Contact,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<VertexTouch>, BooleanError> {
    if c.tangent
        && let Some(touch) = touch_from_end(ops, touched, contacts, c, budget, stop)?
    {
        return Ok(Some(touch));
    }
    // PF12791: where a ball and a wall cross in a circle, their seams do: no end's touch.
    if c.by_section || (c.tangent && !given.states_edges()) {
        return Ok(None);
    }
    for side in Side::BOTH {
        let other = side.other();
        let On::Edge { edge: g, t: tg } = member(c, side).on else {
            continue;
        };
        // the faces the crossing may be of, and the edge between them it was read on
        let (faces, rim) = match member(c, other).on {
            On::Face { face, .. } => (vec![face], None),
            On::Edge { edge, t } => {
                let of = ops.of(other).edge(edge);
                let mut faces: Vec<FaceId> = of
                    .into_iter()
                    .flat_map(|e| e.fins().map(|f| f.face))
                    .collect();
                faces.sort_unstable();
                faces.dedup();
                (faces, Some((edge, t)))
            }
            On::Vertex(_) => continue,
        };
        if faces.is_empty() || (c.tangent && rim.is_some()) || own_end(ops, side, c).is_some() {
            continue;
        }
        let Some(ge) = ops.of(side).edge(g) else {
            continue;
        };
        let EdgeShape::Curve {
            curve: gc,
            interval: gi,
        } = ge.shape()
        else {
            continue;
        };
        let ends = [(EdgeEnd::Start, gi.min()), (EdgeEnd::End, gi.max())];
        'ends: for (v, (end, tv)) in ge.ends().into_iter().zip(ends) {
            if !held_vertices.contains(&(side, v)) {
                continue;
            }
            if c.tangent
                && !faces
                    .iter()
                    .all(|&f| given.is_end_of(ops, contacts, (side, g, v), f))
            {
                continue;
            }
            let at = PieceTo { side, g, tg, v, tv };
            let corner = beside_one_wall(ops, touched, contacts, spans, c, at, &faces);
            let one_wall = corner.is_some();
            if !one_wall
                && let Some((e, te)) = rim
                && !within_edge_crossing(ops, (gc, tg, tv), (other, e, te), c.reach)
            {
                continue;
            }
            // read as one touch of every face, whose sliver is recorded where any of them
            // may lose one
            if let Some((e, te)) = rim
                && let Some(removes) =
                    one_corner(ops, contacts, at, (e, te), c.reach, budget, stop)?
            {
                return Ok(Some(VertexTouch {
                    side,
                    edge: g,
                    vertex: v,
                    end,
                    t: tg,
                    faces,
                    at: member(c, side).point,
                    removes,
                    corner,
                }));
            }
            let mut removes = false;
            for &f in &faces {
                let Some(cut) =
                    piece_touches_face(ops, touched, contacts, c, at, one_wall, f, budget, stop)?
                else {
                    continue 'ends;
                };
                removes |= cut;
            }
            if let Some((e, _)) = rim
                && !piece_near_edge(ops, other, e, (g, gc), (tg, tv), c.reach, budget, stop)?
            {
                continue;
            }
            return Ok(Some(VertexTouch {
                side,
                edge: g,
                vertex: v,
                end,
                t: tg,
                faces,
                at: member(c, side).point,
                removes,
                corner,
            }));
        }
    }
    Ok(None)
}

/// The end of an edge that the touch `c` of the edge with a flat face of the other side is, if any: the end's
/// vertex has a contact with that face or its boundary, and the edge is proved within a rounding of the
/// face's plane all the way from the vertex to the touch. Every place of that stretch touches the plane as
/// well as the one found, so the touch says nothing the vertex's contact doesn't.
///
/// The rounding is that of the operands' numbers ([`rounding_of_copies`](scx_num::tol::rounding_of_copies))
/// and of the edge's own evaluation ([`crate::round_start::level_within`]). No recorded accuracy counts, so
/// nothing is removed. A touch the edge has to leave the plane to reach is a place of its own, as before.
///
/// Issue 4648: the edge between a curvature-continuous round and the round over its end leaves the flat top
/// both start at by a high power of the way. Moved and turned, it is within a rounding of the plane of a
/// pad's underside there for some 1e-4 mm, and the last digits of the plane say where in that stretch the
/// nearest place is found. Kept as a place of its own, it cut the edge there, and the piece before it lay in
/// the underside as a slit.
// perf: for a touch on a face, whether that is flat, a net's uses paid and the stop polled as they are read;
// where it is, the heights of the edge between the touch
// and each of its ends, and for an end proved, one pass over the contacts. All charged.
pub(crate) fn touch_from_end(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    c: &Contact,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<VertexTouch>, BooleanError> {
    let within = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let approx = ops.a.resolution().approx().mm();
    for side in Side::BOTH {
        let other = side.other();
        let (On::Edge { edge: g, t: tg }, On::Face { face: f, .. }) =
            (member(c, side).on, member(c, other).on)
        else {
            continue;
        };
        let (Some(ge), Some(face), Some(parts)) = (
            ops.of(side).edge(g),
            ops.of(other).face(f),
            touched.parts(other, f),
        ) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = ge.shape() else {
            continue;
        };
        if own_end(ops, side, c).is_some() {
            continue;
        }
        // the points of a net, before they are read; its uses are paid as they are
        let points = match face.surface() {
            Surface::Nurbs(net) => net.points().points().len() as u64,
            _ => 0,
        };
        stop.check()?;
        budget.charge(1 + points / 64)?;
        let Some(plane) = flat_by(ops, face, &mut |n| {
            stop.check()?;
            Ok::<_, BooleanError>(budget.charge(n.div_ceil(64))?)
        })?
        else {
            continue;
        };
        let ends = [
            (EdgeEnd::Start, interval.min()),
            (EdgeEnd::End, interval.max()),
        ];
        for (v, (end, tv)) in ge.ends().into_iter().zip(ends) {
            let near =
                crate::round_start::level_within(curve, [tv, tg], &plane, within, budget, stop)?;
            // as near as [`piece_touches_face`] asks of a vertex
            if near.is_none_or(|d| d * 4.0 * (1.0 + 4.0 * f64::EPSILON) > approx) {
                continue;
            }
            budget.charge(contacts.len().div_ceil(64) as u64)?;
            stop.check()?;
            let held = contacts.iter().any(|k| {
                member(k, side).on == On::Vertex(v)
                    && match member(k, other).on {
                        On::Face { face, .. } => face == f,
                        On::Edge { edge, .. } => parts.edges.contains(&edge),
                        On::Vertex(u) => parts.vertices.contains(&u),
                    }
            });
            if held {
                return Ok(Some(VertexTouch {
                    side,
                    edge: g,
                    vertex: v,
                    end,
                    t: tg,
                    faces: vec![f],
                    at: member(c, side).point,
                    removes: false,
                    corner: None,
                }));
            }
        }
    }
    Ok(None)
}

/// [`within_crossing_uncertainty`] for the crossing of two edges: whether the piece of the
/// curve `gc` from its crossing at `tg` with the edge `e` (at `te` on it) to its end at `tv`
/// is certainly no longer than the crossing of two curves placed within the approximation
/// tolerance can be off, that over the sine of their angle. Read before any foot, so two
/// edges that cross at an open angle ask no more of the crossing.
fn within_edge_crossing(
    ops: Operands<'_>,
    (gc, tg, tv): (&Curve, f64, f64),
    (side, e, te): (Side, EdgeId, f64),
    reach: f64,
) -> bool {
    let Some(ee) = ops.of(side).edge(e) else {
        return false;
    };
    let EdgeShape::Curve { curve: ec, .. } = ee.shape() else {
        return false;
    };
    let approx = ops.a.resolution().approx().mm();
    let at = |c: &Curve, t: f64, from| c.jet_over::<Ivl, 1>(Ivl::new(t, t), from).d[0];
    let sides = [scx_nurbs::Approach::Below, scx_nurbs::Approach::Above];
    let within = |length: f64| {
        sides.into_iter().all(|a| {
            sides.into_iter().all(|b| {
                let (dg, de) = (at(gc, tg, a), at(ec, te, b));
                let x = dg.cross(de);
                let sine = (x.dot(x) / (dg.dot(dg) * de.dot(de))).sqrt().mag();
                // the product rounded up: the claim holds for the exact product
                sine.is_finite() && length * sine * (1.0 + 4.0 * f64::EPSILON) <= approx
            })
        })
    };
    within(chord(gc, tg, tv))
        && Extent1d::new(tg.min(tv), tg.max(tv))
            .and_then(|r| gc.length_bracket(r, reach).ok())
            .is_some_and(|b| within(b.upper))
}

/// A certified lower bound on the length of `gc` from `s` to `t`: the distance of its two points.
///
/// perf: two points of the curve. A crossing far from its edge's end is told so by it, without the
/// length of what lies between, which on a thread's helix is integrated turn by turn.
fn chord(gc: &Curve, s: f64, t: f64) -> f64 {
    let at = |t: f64| {
        gc.jet_over::<Ivl, 1>(Ivl::new(t, t), scx_nurbs::Approach::Below)
            .point
    };
    let across = at(s) - at(t);
    across.dot(across).sqrt().mig()
}

/// The reading of [`face_touch_of_vertex`] where the crossing's two edges `g` and `e` both end
/// at one corner, a vertex of each that another contact holds as one place: the pieces of `g`
/// and of `e` from the crossing to it lie within `reach` of each other, read both ways, so the
/// two edges share the stretch from the corner within their coincidence, whatever faces they
/// bound. Each piece is read against the other piece alone: an edge that comes back past the
/// corner says nothing of the stretch. Whether the pieces may stand apart past what the
/// operands cannot tell apart ([`VertexTouch::removes`]), read both ways too, so it is the same
/// for either order of the operands; `None` where they do not share the stretch, and the
/// readings against each face decide. The caller has bounded the piece of `g` by the crossing's
/// own uncertainty ([`within_edge_crossing`]), or proved the crossing the corner by a flat wall the
/// operands share, which that uncertainty then need not reach ([`beside_one_wall`]).
///
/// Row `PF7301`: the two rails of a closing groove's chamfer leave the groove's root from one
/// corner, 20 degrees apart, each fitted by itself: their ends stand `4e-6` apart, and the two
/// never meet, so they pass nearest `1.2e-5` up from the corner, within the coincidence. Read
/// as a point of its own, it cut the one rail there, a piece of `1.5e-5` with no edge beside it.
fn one_corner(
    ops: Operands<'_>,
    contacts: &[Contact],
    PieceTo { side, g, tg, v, tv }: PieceTo,
    (e, te): (EdgeId, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    let other = side.other();
    let (Some(ge), Some(ee)) = (ops.of(side).edge(g), ops.of(other).edge(e)) else {
        return Ok(None);
    };
    let (
        EdgeShape::Curve { curve: gc, .. },
        EdgeShape::Curve {
            curve: ec,
            interval: ei,
        },
    ) = (ge.shape(), ee.shape())
    else {
        return Ok(None);
    };
    let held = |u: VertexId| {
        contacts
            .iter()
            .any(|k| member(k, side).on == On::Vertex(v) && member(k, other).on == On::Vertex(u))
    };
    // a closed edge has the corner at both ends: the nearer along it
    let Some((u, tu)) = ee
        .ends()
        .into_iter()
        .zip([ei.min(), ei.max()])
        .filter(|&(u, _)| held(u))
        .min_by(|x, y| (x.1 - te).abs().total_cmp(&(y.1 - te).abs()))
    else {
        return Ok(None);
    };
    let run = |t: f64, end: f64| Extent1d::new(t.min(end), t.max(end));
    let (Some(rg), Some(re)) = (run(tg, tv), run(te, tu)) else {
        return Ok(None);
    };
    // whether the two pieces lie within `r` of each other, both ways
    let mut shared = |r: f64| -> Result<bool, BooleanError> {
        Ok(
            piece_near_run(ops, other, (e, &re), (g, gc), (tg, tv), r, budget, stop)?
                && piece_near_run(ops, side, (g, &rg), (e, ec), (te, tu), r, budget, stop)?,
        )
    };
    if !shared(reach)? {
        return Ok(None);
    }
    let mm = |a: Option<scx_num::Accuracy>| a.map_or(0.0, |a| a.length().mm());
    let at = |side: Side, edge: scx_brep::Edge<'_>, v: VertexId| {
        mm(recorded(edge.accuracy())).max(mm(recorded(
            ops.of(side).vertex(v).and_then(scx_brep::Vertex::accuracy),
        )))
    };
    let own =
        at(side, ge, v) + at(other, ee, u) + scx_num::tol::rounding_of_copies(ops.size()).mm();
    let exact = own >= reach || shared(own)?;
    Ok(Some(!exact))
}

/// The piece of `side`'s edge `g` from its crossing at `tg` to its end `v` at `tv`.
#[derive(Clone, Copy)]
struct PieceTo {
    side: Side,
    g: EdgeId,
    tg: f64,
    v: VertexId,
    tv: f64,
}

/// A wall two operands share, by which a crossing was read as a corner ([`beside_one_wall`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SharedWall {
    /// The side whose own copy of the wall meets, at the corner itself, the wall that leaves it
    /// there. The other side's copy meets that wall at the crossing.
    pub(crate) corner: Side,
    /// The two copies: `a`'s face, then `b`'s.
    pub(crate) walls: [FaceId; 2],
    /// The straight edges of `corner`'s copy with a flat wall that leaves it, at the corner.
    pub(crate) edges: Vec<EdgeId>,
}

/// The plane the face `f` lies in: its own, or the one through its net's corners where the whole
/// face is proved to lie in it to the rounding of copies ([`net_in_plane`]). `None` for any other
/// surface.
pub(crate) fn flat<S: Stage>(ops: Operands<'_>, f: scx_brep::Face<'_, S>) -> Option<Plane> {
    let Ok(plane) = flat_by(ops, f, &mut |_| Ok::<_, Infallible>(()));
    plane
}

/// [`flat`], told by `charge` what it reads next of a net's uses: 1 for each side of each use, and the numbers
/// of its pcurve, some hundreds at once ([`scx_brep::UseGeom::stays_by`]). The net's own points are the
/// caller's to pay before. The error `charge` gives ends the read.
pub(crate) fn flat_by<S: Stage, E>(
    ops: Operands<'_>,
    f: scx_brep::Face<'_, S>,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<Plane>, E> {
    let net = match f.surface() {
        Surface::Plane(p) => return Ok(Some(*p)),
        Surface::Nurbs(net) => net,
        _ => return Ok(None),
    };
    let Some(plane) = plane_of_corners(net) else {
        return Ok(None);
    };
    let near = scx_num::tol::rounding_of_copies(ops.size());
    Ok(net_in_plane_by(f, net, &plane, near, charge)?.then_some(plane))
}

/// The plane through the corners of `net`'s control points, if they have one.
fn plane_of_corners(net: &NurbsSurface<3>) -> Option<Plane> {
    let points = net.points();
    let (rows, cols) = (points.rows().len(), points.rows().next()?.len());
    let at = |i: usize, j: usize| {
        let [x, y, z] = *points.get(i, j)?;
        Some(Point3::new(x, y, z))
    };
    let (a, c) = (at(0, 0)?, at(rows - 1, cols - 1)?);
    let across = at(0, cols - 1)? - at(rows - 1, 0)?;
    Some(Plane::new(Frame::new(a, (c - a).cross(across), c - a)?))
}

/// Whether the face `f` on `net` is proved to lie within `near` of the plane `on`: the net's
/// control points do as they are stored ([`Plane::holds`]), and every use of the face is proved on the
/// net's own parameters ([`scx_brep::UseGeom::stays`]). Past an open end a net goes on as its last
/// span's polynomial, which leaves the hull of the points, and the face's uv box is cut to those
/// ends, so it does not tell.
fn net_in_plane<S: Stage>(
    f: scx_brep::Face<'_, S>,
    net: &NurbsSurface<3>,
    on: &Plane,
    near: Length,
) -> bool {
    let Ok(held) = net_in_plane_by(f, net, on, near, &mut |_| Ok::<_, Infallible>(()));
    held
}

/// [`net_in_plane`], with each use's read told to `charge` as [`flat_by`] says.
fn net_in_plane_by<S: Stage, E>(
    f: scx_brep::Face<'_, S>,
    net: &NurbsSurface<3>,
    on: &Plane,
    near: Length,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    if !on.holds(net, near) {
        return Ok(false);
    }
    let domain = net.domain();
    let ends = [
        (ParamAxis::U, domain.x_interval()),
        (ParamAxis::V, domain.y_interval()),
    ];
    for x in f.uses() {
        for (axis, e) in ends {
            for (end, above) in [(e.min(), true), (e.max(), false)] {
                charge(1)?;
                if !x.geom().stays_by(axis, end, above, charge)? {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// Whether the flat face `f` is proved to lie within `reach` of the plane `on`: a plane face over
/// its whole uv box, where the distance is `(o - p) . n + u (x . n) + v (y . n)`, enclosed from the
/// stored frames, so rounding far from the origin declines and never admits; a net by
/// [`net_in_plane`]. Two walls so near all along are two copies of one plane there.
pub(crate) fn in_plane<S: Stage>(f: scx_brep::Face<'_, S>, on: &Plane, reach: f64) -> bool {
    // Room for the rounding of the normal's length.
    const SLACK: f64 = 1.0 + 8.0 * f64::EPSILON;
    match f.surface() {
        Surface::Plane(p) => f.uv_box().is_some_and(|b| {
            let lift = |v: Vec3| v.map(Ivl::from);
            let (own, onto) = (p.frame(), on.frame());
            let n = lift(*onto.z());
            let from = lift(own.origin().to_vec()) - lift(onto.origin().to_vec());
            let (u, v) = (b.x_interval(), b.y_interval());
            let off = from.dot(n)
                + Ivl::new(u.min(), u.max()) * lift(*own.x()).dot(n)
                + Ivl::new(v.min(), v.max()) * lift(*own.y()).dot(n);
            // a distance not enclosed is NaN or infinite, and fails
            off.mag() * SLACK <= reach
        }),
        Surface::Nurbs(net) => net_in_plane(f, net, on, Length::from_mm(reach)),
        _ => false,
    }
}

/// Whether `e` is straight all along, to the rounding of copies. A NURBS edge's points speak of it
/// on its own knots alone.
fn straight(ops: Operands<'_>, e: scx_brep::Edge<'_>) -> bool {
    let tol = scx_num::tol::rounding_of_copies(ops.size()).mm();
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let on_knots = match curve {
                Curve::Nurbs(n) => {
                    let d = n.domain();
                    d.min() <= interval.min() && interval.max() <= d.max()
                }
                _ => true,
            };
            on_knots && curve.line_within(*interval, tol).is_some()
        }
        EdgeShape::Collapsed => false,
    }
}

/// Whether the crossing `c` of the straight edge `g` with `faces` of the other side can only be
/// `g`'s end `v`, by a flat wall the two operands share there (row `PF8764`, the pin's
/// `crossing_at_shared_corner`, #36782, read on walls instead of on pairs of coincident line
/// edges; that reading, for straight edges on walls of any kind, is [`crate::corner_crossing`]).
/// `v` is held on a vertex or an edge of the other side that bounds every one of `faces`, and
/// either
///
/// - a face `w` of `g` is one with a face `h` of the other side that the held entity bounds and
///   that is none of `faces`, `g` lying on it: `h` meets each of `faces` at the corner; or
/// - another face `h` of `g`'s side at `v` is one with one of `faces`, an edge of it from `v`
///   lying on all of them: `g`, which leaves the plane of `h` there, meets it at `v` alone.
///
/// Two faces are one here where each is a plane, or a face on a net proved to lie in one ([`flat`]),
/// and the first is proved within the coincidence of the second's plane all over ([`in_plane`]). The walls that
/// leave the shared one are flat too, and the edges they leave it along straight: so the true
/// section of the leaving wall with the other copy is that edge, moved by the gap `d` over the sine of
/// the angle, all along, and never a section of its own. The crossing was computed off the corner
/// only because the two copies stand `d` within the coincidence apart: it lies `d / sin(angle)`
/// along `g`, past any bound on the solve's own error for a shallow angle (`5.1e-5` for `8e-6` at 9
/// degrees). Kept, it cuts the wall's edge of one operand and not its twin in the other.
///
/// Curved walls are none of this: they may touch at both ends of an edge and part between them, and
/// the section then leaves the edge by as much (a wall that bows `0.04` off the other: `0.25`).
/// There, and without such a wall, the bounds on the crossing's own error decide, as before. The
/// caller still proves the piece within the coincidence of `faces` all along.
///
/// The pin keeps the crossing where the two bodies' caps are flush, as its merge refuses some of
/// those without it; here the caps make no difference.
// perf: per crossing with an end held, a scan of the contacts; where the held entity bounds the
// faces, a scan of the spans per edge at the corner.
fn beside_one_wall(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    spans: &[Span],
    c: &Contact,
    PieceTo { side, g, v, .. }: PieceTo,
    faces: &[FaceId],
) -> Option<SharedWall> {
    let other = side.other();
    let (mine, theirs) = (ops.of(side), ops.of(other));
    if c.tangent || !straight(ops, mine.edge(g)?) {
        return None;
    }
    let bounds = |f: FaceId, on: On| {
        touched.parts(other, f).is_some_and(|p| match on {
            On::Face { .. } => false,
            On::Edge { edge, .. } => p.edges.contains(&edge),
            On::Vertex(u) => p.vertices.contains(&u),
        })
    };
    let corners: Vec<On> = contacts
        .iter()
        .filter(|k| member(k, side).on == On::Vertex(v))
        .map(|k| member(k, other).on)
        .filter(|&on| faces.iter().all(|&f| bounds(f, on)))
        .collect();
    if corners.is_empty() {
        return None;
    }
    let vx = mine.vertex(v)?;
    let piece = member(c, side).point.distance(vx.point());
    // Whether the straight edge `x` from `v` lies on `f` from there as far as the crossing. A span
    // is cut to the face's box, so it may start past `v` by what the corner's gap runs along the
    // face.
    let lies = |x: scx_brep::Edge<'_>, f: FaceId| {
        let EdgeShape::Curve { curve, .. } = x.shape() else {
            return false;
        };
        spans
            .iter()
            .filter(|s| s.side == side && s.edge == x.id() && s.face == f)
            .any(|s| {
                let [p, q] = [s.t.min(), s.t.max()].map(|t| curve.point(t).distance(vx.point()));
                p.min(q) <= c.reach && p.max(q) >= piece
            })
    };
    let of = |x: scx_brep::Edge<'_>, f: FaceId| x.fins().any(|fin| fin.face == f);
    // Whether `f` of `g`'s side and `h` of the other are two copies of one plane.
    let one = |f: FaceId, h: FaceId| {
        let (Some(f), Some(h)) = (mine.face(f), theirs.face(h)) else {
            return false;
        };
        flat(ops, f).is_some() && flat(ops, h).is_some_and(|on| in_plane(f, &on, c.reach))
    };
    let shared = |corner: Side, f: FaceId, h: FaceId, edges: Vec<EdgeId>| SharedWall {
        corner,
        walls: if side == Side::A { [f, h] } else { [h, f] },
        edges,
    };
    let ge = mine.edge(g)?;
    let at_v: BTreeSet<FaceId> = vx.edges().flat_map(|x| x.fins().map(|f| f.face)).collect();
    let is_flat = |b: &Brep, f: FaceId| b.face(f).is_some_and(|f| flat(ops, f).is_some());
    for &on in &corners {
        for &h in faces_at(theirs, on).iter().filter(|h| !faces.contains(h)) {
            // the edges `h` meets `faces` along at the corner, one with each of them at least
            let edges: Vec<EdgeId> = edges_at(theirs, on)
                .filter(|&x| of(x, h) && faces.iter().any(|&f| of(x, f)))
                .filter(|&x| straight(ops, x))
                .map(scx_brep::Edge::id)
                .collect();
            let meets = |f: FaceId| {
                let along = |&x: &EdgeId| theirs.edge(x).is_some_and(|x| of(x, f));
                is_flat(theirs, f) && edges.iter().any(along)
            };
            if !lies(ge, h) || !faces.iter().all(|&f| meets(f)) {
                continue;
            }
            if let Some(&w) = at_v.iter().find(|&&w| of(ge, w) && one(w, h)) {
                return Some(shared(other, w, h, edges));
            }
        }
    }
    for &h in at_v.iter().filter(|&&h| !of(ge, h)) {
        let on_all = vx
            .edges()
            .any(|x| of(x, h) && straight(ops, x) && faces.iter().all(|&f| lies(x, f)));
        if !on_all {
            continue;
        }
        let edges: Vec<EdgeId> = vx
            .edges()
            .filter(|&x| of(x, h) && straight(ops, x))
            .filter(|&x| x.fins().any(|f| of(ge, f.face) && is_flat(mine, f.face)))
            .map(scx_brep::Edge::id)
            .collect();
        if !edges.is_empty()
            && let Some(&f) = faces.iter().find(|&&f| one(h, f))
        {
            return Some(shared(side, h, f, edges));
        }
    }
    None
}

/// The edges of `b` at the place `on` of it: the edge, or those that end at the vertex.
pub(crate) fn edges_at(b: &Brep, on: On) -> impl Iterator<Item = scx_brep::Edge<'_>> {
    let (edge, vertex) = match on {
        On::Edge { edge, .. } => (b.edge(edge), None),
        On::Vertex(u) => (None, b.vertex(u)),
        On::Face { .. } => (None, None),
    };
    edge.into_iter()
        .chain(vertex.into_iter().flat_map(scx_brep::Vertex::edges))
}

/// The faces of `b` that meet at the place `on` of it ([`edges_at`]).
fn faces_at(b: &Brep, on: On) -> BTreeSet<FaceId> {
    edges_at(b, on)
        .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect()
}

/// [`face_touch_of_vertex`]'s reading of one end `v` of the crossing's edge against one face
/// `f` of the other side: whether the piece may stand off the face past what the operands
/// cannot tell apart ([`VertexTouch::removes`]); `None` where it is no touch of the face.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn piece_touches_face(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    c: &Contact,
    PieceTo { side, g, tg, v, tv }: PieceTo,
    one_wall: bool,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    let other = side.other();
    let (Some(ge), Some(face), Some(parts)) = (
        ops.of(side).edge(g),
        ops.of(other).face(f),
        touched.parts(other, f),
    ) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve: gc, .. } = ge.shape() else {
        return Ok(None);
    };
    let approx = ops.a.resolution().approx().mm();
    let held = contacts.iter().any(|k| {
        !core::ptr::eq(k, c)
            && matches!(member(k, side).on, On::Vertex(w) if w == v)
            && match member(k, other).on {
                // on the face's inside only: no corner of the section
                On::Face { .. } => false,
                // nor on its seam: the section runs on through that (#3604)
                On::Edge { edge, .. } => {
                    parts.edges.contains(&edge)
                        && (ops.of(other).edge(edge)).and_then(seam_of) != Some(f)
                }
                On::Vertex(u) => parts.vertices.contains(&u),
            }
    });
    if !held {
        return Ok(None);
    }
    // rod-review-4 item 1 (the coordinator's "PF3279 item 1" ruling, option (a)): the
    // piece's proved length within the section's along-edge uncertainty at the
    // crossing, before any piece proof
    let (uv, _, _) = surface_foot(face, other, member(c, side).point, budget, stop)?;
    let within =
        |length: f64| one_wall || within_crossing_uncertainty(gc, tg, face, uv, length, approx);
    // a length is never below its chord: past it by the chord, past it by the length
    if !within(chord(gc, tg, tv)) {
        return Ok(None);
    }
    let Some(length) = Extent1d::new(tg.min(tv), tg.max(tv))
        .and_then(|r| gc.length_bracket(r, c.reach).ok())
        .map(|b| b.upper)
    else {
        return Ok(None);
    };
    if !within(length) {
        return Ok(None);
    }
    // The vertex's own gap to the surface, measured: the distance to a found
    // surface point bounds it from above, so a small one is certain. Where the edge
    // leaves the face tangent at the vertex the gap there is half the crossing's
    // linear reach, so the crossing's uncertainty alone reads a vertex standing
    // `approx / 2` off as the crossing (the rod moved back `2.5e-6`, which builds
    // through the march). Reading only a gap within a quarter of `approx` keeps
    // the vertex well inside that uncertainty.
    let Some(at_v) = ops.of(side).vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let gap_v = surface_foot(face, other, at_v, budget, stop)?.2;
    if !one_wall && (gap_v.is_nan() || gap_v * 4.0 * (1.0 + 4.0 * f64::EPSILON) > approx) {
        return Ok(None);
    }
    let near = |p: Point3, budget: &mut Budget| -> Result<f64, BooleanError> {
        Ok(surface_foot(face, other, p, budget, stop)?.2)
    };
    let piece_error = |x| match x {
        PieceError::Boolean(b) => b,
        PieceError::Curve(x) => curve_error(x, g, side),
    };
    if piece_near(gc, (tg, tv), c.reach, &near, budget).map_err(piece_error)? {
        let at = member(c, side).point;
        let own = own_accuracies(ops, side, ge, Some(v), face, at, length);
        let exact =
            own >= c.reach || piece_near(gc, (tg, tv), own, &near, budget).map_err(piece_error)?;
        return Ok(Some(!exact));
    }
    Ok(None)
}

/// What the operands cannot tell apart about the piece of edge `ge` of `side` from its
/// crossing `at` to its end `v` (or any piece of `ge` within `length` of `at`, `v` `None`:
/// a dip's stretch, PF3435 [`crate::faceface`]), of length at most `length`, against `face`
/// of the other side, in mm (PF3444, the coordinator's 12-12 "inside the coincidence"
/// ruling): the edge's and the vertex's own recorded accuracies (the larger) plus the face's own near the piece
/// ([`crate::geom::accuracy_near`] over the box within `length` of `at`, which holds the
/// piece), plus the rounding of copies at the operation's size. Not the coincidence reach,
/// which is at least the resolution: a piece within this stands on the face as far as the
/// inputs say, so the crossing removes nothing. The screwed disc touching a groove at wall
/// 0.5: the cut's exact edge from the corner `(4.5, 7.79)` crosses the disc's sweep
/// `1.66e-5` below the corner, the corner `1.33e-7` off it, the sweep's face recorded to
/// `4.39e-6`, and the piece is proved within that: the fitted walls' own disagreement, no
/// sliver.
pub(crate) fn own_accuracies(
    ops: Operands<'_>,
    side: Side,
    ge: scx_brep::Edge<'_>,
    v: Option<VertexId>,
    face: scx_brep::Face<'_>,
    at: Point3,
    length: f64,
) -> f64 {
    let mm = |a: Option<scx_num::Accuracy>| a.map_or(0.0, |a| a.length().mm());
    let edge = mm(recorded(ge.accuracy())).max(mm(recorded(
        v.and_then(|v| ops.of(side).vertex(v))
            .and_then(scx_brep::Vertex::accuracy),
    )));
    let near = Extent3d::from_corners(at, at)
        .and_then(|b| b.expanded(length))
        .map_or_else(|| face.accuracy(), |b| crate::geom::accuracy_near(face, &b));
    edge + mm(near) + scx_num::tol::rounding_of_copies(ops.size()).mm()
}

/// Whether a piece of the curve `gc` of length at most `length` from its crossing at `tg`
/// with `face` (the crossing's foot at `uv`) lies certainly within the crossing's own
/// uncertainty along the curve (rod-review-4 item 1, the coordinator's "PF3279 item 1"
/// ruling): a section of the face with another, placed within `approx` of the true one (the
/// approximation tolerance, how far a fitted entity may stand from what it approximates),
/// meets the curve anywhere within `approx / sin(beta)` of the crossing along it, `beta` the
/// curve's angle to the face there. `sin(beta)` is bounded from above by an enclosure (the
/// curve's derivative at `tg` and the surface's normal at the foot, both enclosed), so the
/// piece is claimed within only where it certainly is; an enclosure not taken claims nothing.
/// A crossing standing farther from the vertex than that is one the section resolves (the
/// rod moved `-3e-6` across the thread's rim: the seam crosses `6.09e-3` from the corner at
/// `sin(beta) ~ 9.9e-4`, against `5.05e-3`), and main's march route stands.
fn within_crossing_uncertainty(
    gc: &Curve,
    tg: f64,
    face: scx_brep::Face<'_>,
    uv: Point2,
    length: f64,
    approx: f64,
) -> bool {
    let Some(n) = scx_num::extent2d::Extent2d::from_corners(uv, uv)
        .and_then(|b| face.surface().normal_over(b))
    else {
        return false;
    };
    [scx_nurbs::Approach::Below, scx_nurbs::Approach::Above]
        .into_iter()
        .all(|approach| {
            let dg = gc.jet_over::<Ivl, 1>(Ivl::new(tg, tg), approach).d[0];
            let x = dg.dot(n);
            let sine = (x * x / (dg.dot(dg) * n.dot(n))).sqrt().mag();
            // the product rounded up: the claim holds for the exact product
            sine.is_finite() && length * sine * (1.0 + 4.0 * f64::EPSILON) <= approx
        })
}

/// Which of `touches` (a contact's index in `contacts`, and the vertex its crossing was read
/// as) stage 3 already merges into its vertex: the contact falls in one component
/// ([`components`]) with a contact on that vertex, so the point is the vertex's with or
/// without the reading, nothing is cut and nothing is removed (rod-review-4 item 3: the
/// screwed disc touching a groove, whose body is main's with or without the reading).
///
/// perf: one components pass over the contacts, only where some crossing was read.
pub(crate) fn absorbed_by_vertex(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    touches: &[(usize, VertexTouch)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<bool>, BooleanError> {
    let groups = components(ops, touched, contacts, budget, stop)?;
    let mut of = vec![usize::MAX; contacts.len()];
    for (g, members) in groups.iter().enumerate() {
        for &i in members {
            if let Some(slot) = of.get_mut(i) {
                *slot = g;
            }
        }
    }
    Ok(touches
        .iter()
        .map(|(i, t)| {
            let i = *i;
            let gi = of.get(i).copied();
            contacts.iter().enumerate().any(|(j, k)| {
                j != i && of.get(j).copied() == gi && as_vertex(ops, t.side, k) == Some(t.vertex)
            })
        })
        .collect())
}

/// An enclosure of the squared sine of the angle between `g`'s direction at `tg` (from
/// `approach` at a knot) and `e`'s over every parameter of `e` within `reach` of `te` along it
/// (by `e`'s speed at `te`: the stretch a foot on `e` is placed within many times over).
/// `None` where `e` has no speed there or the stretch is empty.
fn sine2(
    ec: &Curve,
    ei: &Extent1d,
    te: f64,
    gc: &Curve,
    tg: f64,
    approach: scx_nurbs::Approach,
    reach: f64,
) -> Option<Ivl> {
    let dg = gc.jet_over::<Ivl, 1>(Ivl::new(tg, tg), approach).d[0];
    let speed = ec.jet::<1>(te, scx_nurbs::Approach::Above).d[0].length();
    if speed.is_nan() || speed <= 0.0 {
        return None;
    }
    let w = reach / speed;
    let (a, b) = ((te - w).max(ei.min()), (te + w).min(ei.max()));
    if a.is_nan() || b.is_nan() || a >= b {
        return None;
    }
    let de = ec.enclose_jet_over(a, b).d[0];
    let x = dg.cross(de);
    Some(x.dot(x) / (dg.dot(dg) * de.dot(de)))
}

/// Where the tangency a hit stands for lies, against an end of the edge it is on
/// ([`tangent_at_end`]).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum AtEnd {
    /// At the end: the angle between the edges is proved smaller there than at the hit.
    At,
    /// Not at the end: the angle is not proved smaller there (it may be proved larger, or
    /// the two not compared), or an enclosure could not be taken.
    Apart,
    /// Neither angle is proved nonzero: both points may be tangent, and which one the hit
    /// stands for is decided by whether the edges part past the hit ([`one_touch`]).
    Undecided,
}

/// Whether the tangency the hit at `tg` on `g` stands for is at `g`'s end `tv` (`at_max`: its
/// upper end), `ev` and `eh` the parameters on `e` of the vertex's foot and of the hit: the
/// angle between the two edges proved smaller at the vertex than at the hit ([`AtEnd::At`]).
/// Along the short piece between them the angle turns one way (no contact of the two lies
/// inside it, checked by the caller), so its zero, the tangency, lies on the side where it is
/// smaller; where it is not proved smaller at the vertex (PF983: the edges cross there,
/// 7.5e-4 radians against 4e-16 at the hit), the hit is a tangency of its own. Where neither
/// angle is proved nonzero, [`AtEnd::Undecided`]. Enclosures compared, no angle constant.
fn tangent_at_end(
    ec: &Curve,
    ei: &Extent1d,
    (ev, eh): (f64, f64),
    gc: &Curve,
    (tv, tg): (f64, f64),
    at_max: bool,
    reach: f64,
) -> AtEnd {
    let end = if at_max {
        scx_nurbs::Approach::Below
    } else {
        scx_nurbs::Approach::Above
    };
    let (Some(sv), Some(sh)) = (
        sine2(ec, ei, ev, gc, tv, end, reach),
        sine2(ec, ei, eh, gc, tg, scx_nurbs::Approach::Above, reach),
    ) else {
        return AtEnd::Apart;
    };
    if sv.hi < sh.lo {
        AtEnd::At
    } else if sv.lo <= 0.0 && sh.lo <= 0.0 {
        AtEnd::Undecided
    } else {
        AtEnd::Apart
    }
}

/// Whether the edges `e` and `g` are proved to part from a vertex they cross at all the way to a
/// hit and as far again past it, `(ev, eh)` and `(tv, tg)` the two places' parameters on each and
/// `reach` the coincidence the vertex was found in: `g`'s distance to `e` grows along the whole
/// stretch but for a start no longer than `reach`, so the edges come together at the vertex and
/// the hit is no tangency of theirs. It is the touch of one of them with a face the other bounds,
/// placed at the least distance of a stretch within reach of that face, and stands on the other
/// edge only because the two have not parted far yet (PF7439: a pipe's end circle and the seam of
/// the pipe going on, 0.38 radians apart at the side point of their mitre, the circle's touch of
/// the bend 2.6e-5 along it). A tangency of the two placed a little off lies inside the stretch
/// asked (PF983's arcs, 7.5e-4 radians apart at the corner and parallel at the hit). Not proved
/// is `false`.
///
/// **The proof**, both edges run from the vertex towards the hit. The vertex's foot on `e` is off
/// it by the gap `B` its coincidence allows. A point of `g` a step `s` along stands
/// `D = B + s G1 - w E1` from the point of `e` a step `w` along, `G1` and `E1` in the boxes `G`
/// and `E` of every direction over the stretches (mean values). Where that is its foot,
/// `e' . D = 0` gives `w`, and the distance grows where `g' . D > 0`:
///
/// `(e' . E1) (g' . B) - (g' . E1) (e' . B) + s ((g' . G1) (e' . E1) - (g' . E1) (e' . G1)) > 0`,
///
/// asked of every choice from the boxes. The first two terms may be below zero however small
/// the gap: two lines a gap apart at the vertex may meet at the hit, and the factor of `s` is the
/// same for them as for two that meet at the vertex. They give the step from which the distance
/// grows, and it must lie within `reach` of the vertex. (Never parallel alone would not do
/// either: two skew edges can near each other again.)
///
/// The nearest place of `e` is looked for over a stretch about the vertex that must hold
/// the hit's. At each end of it either `e` is proved to near `g` going in, for every `s`, so the
/// nearest place is not that end, or the distance to that end (`e` may stop there) is held to
/// grow as well. So the least distance grows whichever place has it.
/// perf: two enclosures and four points, only where the angle is not proved smaller at the vertex.
fn parting_from_the_corner(
    (ec, ei): (&Curve, &Extent1d),
    (ev, eh): (f64, f64),
    (gc, gi): (&Curve, &Extent1d),
    (tv, tg): (f64, f64),
    reach: f64,
) -> bool {
    use scx_nurbs::Approach::{Above, Below};
    let at = |c: &Curve, t: f64, side| c.jet_over::<Ivl, 1>(Ivl::from(t), side);
    let toward = |v: f64, h: f64| if h < v { -1.0 } else { 1.0 };
    let (on_e, on_g) = (toward(ev, eh), toward(tv, tg));
    // `g` from the vertex as far again past the hit, or to its end
    let past = (2.0 * tg - tv).clamp(gi.min(), gi.max());
    let far = (Ivl::from(past) - Ivl::from(tv)).mag();
    let (vertex, foot) = (
        at(gc, tv, if on_g > 0.0 { Above } else { Below }),
        at(ec, ev, if on_e > 0.0 { Above } else { Below }),
    );
    let [gap_e, dir_g] = [vertex.point - foot.point, vertex.d[0]];
    let size = |v: Vec3<Ivl>| v.dot(v).hi.sqrt();
    // half as far again on `e` as its speed at the vertex takes the whole of `g`'s stretch: a
    // choice, which the ends' tests below hold to
    let wide = 1.5 * (far * size(dir_g) + size(gap_e)) / size(foot.d[0]);
    let (lo, hi) = ((ev - wide).max(ei.min()), (ev + wide).min(ei.max()));
    if !(far > 0.0 && lo < hi && lo <= eh && eh <= hi) {
        return false;
    }
    let de = ec.enclose_jet_over(lo, hi).d[0] * Ivl::from(on_e);
    let dg = gc.enclose_jet_over(tv.min(past), tv.max(past)).d[0] * Ivl::from(on_g);
    let (ee, gg, across) = (de.dot(de), dg.dot(dg), dg.dot(de));
    let rate = gg * ee - across * across;
    if !(ee.lo > 0.0 && gg.lo > 0.0 && rate.lo > 0.0) {
        return false;
    }
    // the step past which `start + s rate` is above zero
    let grows = |start: Ivl, rate: Ivl| {
        if start.lo >= 0.0 {
            0.0
        } else {
            (Ivl::from(-start.lo) / Ivl::from(rate.lo)).hi
        }
    };
    let mut from = grows(ee * dg.dot(gap_e) - across * de.dot(gap_e), rate);
    for (end, side, inward) in [(lo, Above, 1.0), (hi, Below, -1.0)] {
        let here = at(ec, end, side);
        let gap = vertex.point - here.point;
        let step_in = here.d[0] * Ivl::from(inward);
        let nears = step_in.dot(gap) + Ivl::new(0.0, far) * step_in.dot(dg);
        if nears.lo > 0.0 {
            continue;
        }
        from = from.max(grows(dg.dot(gap), gg));
    }
    // a NaN fails both
    from < (tg - tv).abs() && (Ivl::from(from) * gg.sqrt()).hi <= reach
}

/// Most doublings of the step [`parts_past`] takes along an edge: from the hit's distance to
/// the vertex up past 2^64 of it, any edge's whole interval.
const PARTING_STEPS: u32 = 64;

/// The first parameter of `g` (its interval `gi`) past the hit at `tg`, going away from the
/// vertex at `tv`, at which `g` has proved parted from the other edge (`parted`: its point is
/// farther than the reach from that edge's curve, the foot strictly inside the edge, the
/// distance a certified least); `None` where `g` ends first. Steps double from the hit's
/// distance to the vertex (the hit and the vertex lie in one stretch within reach, proved by
/// the caller, which then ends before the parting: a touch, not a run of one edge along the
/// other). The adaptive search decides once; nothing is retried. An edge that only leaves the
/// other past that edge's end has not parted (two edges running along each other to an end:
/// `a_tangent_hit_along_an_edge_running_along_it_is_refused_undecided`).
fn parts_past(
    gc: &Curve,
    gi: &Extent1d,
    (tg, tv): (f64, f64),
    budget: &mut Budget,
    parted: &dyn Fn(Point3, &mut Budget) -> Result<bool, BooleanError>,
) -> Result<Option<f64>, BooleanError> {
    let (dir, end) = if tg >= tv {
        (1.0, gi.max())
    } else {
        (-1.0, gi.min())
    };
    let room = (end - tg).abs();
    if room.is_nan() || room <= 0.0 {
        return Ok(None);
    }
    let mut step = (tg - tv).abs().max(room * f64::EPSILON);
    for _ in 0..PARTING_STEPS {
        budget.charge(1).map_err(BooleanError::of_budget)?;
        let last = step >= room;
        let s = if last { end } else { tg + dir * step };
        if parted(gc.point(s), budget)? {
            return Ok(Some(s));
        }
        if last {
            return Ok(None);
        }
        step *= 2.0;
    }
    Ok(None)
}

/// A curve error of a search on `edge` of `side`.
fn curve_error(e: CurveError, edge: EdgeId, side: Side) -> BooleanError {
    match e {
        CurveError::Exhausted(x) => BooleanError::of_budget(x),
        CurveError::Stopped => BooleanError::Cancelled,
        _ => crate::geom::nurbs_at(edge, side, crate::error::NurbsSite::CurveSearch),
    }
}

/// An error of [`piece_near`].
pub(crate) enum PieceError {
    Boolean(BooleanError),
    Curve(CurveError),
}

impl PieceError {
    /// The Boolean's error, a curve's failure read on `edge` of `side`.
    pub(crate) fn into_boolean(self, edge: EdgeId, side: Side) -> BooleanError {
        match self {
            Self::Boolean(b) => b,
            Self::Curve(x) => curve_error(x, edge, side),
        }
    }
}

/// Most times [`piece_near`] halves a part of a piece: parts down to 1/1024 of it (the pin's
/// `MAX_CROSSING_HALVINGS`).
const PIECE_HALVINGS: u32 = 10;

/// Whether every point of `curve` between the parameters `ends` (either order) is proved
/// within `reach` of what `near` measures the distance to (an upper bound: the distance to a
/// point found). A point of a part is no farther than either end's distance plus the arc to
/// that end, so the whole part is within half the sum of the two ends' distances and its
/// length, proved by [`Curve::length_at_most`]. A part not proved is halved, at most
/// [`PIECE_HALVINGS`] deep; an end past `reach` ends the proof. The pin's
/// `edge_piece_in_face_band` (#17595), to a curve instead of a face.
pub(crate) fn piece_near(
    curve: &Curve,
    ends: (f64, f64),
    reach: f64,
    near: &dyn Fn(Point3, &mut Budget) -> Result<f64, BooleanError>,
    budget: &mut Budget,
) -> Result<bool, PieceError> {
    let (lo, hi) = (ends.0.min(ends.1), ends.0.max(ends.1));
    let d = |t: f64, budget: &mut Budget| near(curve.point(t), budget).map_err(PieceError::Boolean);
    let (dlo, dhi) = (d(lo, budget)?, d(hi, budget)?);
    let mut todo = vec![(lo, hi, dlo, dhi, 0_u32)];
    while let Some((a, b, da, db, depth)) = todo.pop() {
        if !(da <= reach && db <= reach) {
            return Ok(false);
        }
        let limit = 2.0 * reach - da - db;
        let range = Extent1d::new(a, b);
        let proved = match range {
            Some(r) if b > a => {
                curve
                    .length_at_most(r, limit, 64)
                    .map_err(PieceError::Curve)?
                    == Some(true)
            }
            _ => true,
        };
        if proved {
            continue;
        }
        if depth >= PIECE_HALVINGS {
            return Ok(false);
        }
        budget
            .charge(1)
            .map_err(|x| PieceError::Boolean(BooleanError::of_budget(x)))?;
        let m = 0.5 * (a + b);
        let dm = d(m, budget)?;
        todo.push((a, m, da, dm, depth + 1));
        todo.push((m, b, dm, db, depth + 1));
    }
    Ok(true)
}

/// One side's members of the contacts of a component, normalised (step 1 of the module's
/// method), in key order.
fn normalise<'c>(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    contacts: impl Iterator<Item = &'c Contact>,
) -> Vec<Member> {
    let body = ops.of(side);
    // An edge member read as an end ([`as_vertex`]) is that end.
    let mut ms: Vec<Member> = contacts
        .map(|c| {
            let m = member(c, side);
            match as_vertex(ops, side, c).and_then(|v| body.vertex(v)) {
                Some(v) if matches!(m.on, On::Edge { .. }) => Member {
                    on: On::Vertex(v.id()),
                    point: v.point(),
                },
                _ => m,
            }
        })
        .collect();
    // Once each, the first found kept: a stable sort keeps contact order within a key.
    ms.sort_by_key(|m| m.on.key());
    ms.dedup_by_key(|m| m.on.key());
    let vertices: Vec<VertexId> = ms
        .iter()
        .filter_map(|m| match m.on {
            On::Vertex(v) => Some(v),
            _ => None,
        })
        .collect();
    let edges: Vec<_> = ms
        .iter()
        .filter_map(|m| match m.on {
            On::Edge { edge, .. } => Some(edge),
            _ => None,
        })
        .collect();
    ms.retain(|m| match m.on {
        On::Vertex(_) => true,
        On::Edge { edge, .. } => body
            .edge(edge)
            .is_none_or(|e| !e.ends().iter().any(|v| vertices.contains(v))),
        On::Face { face, .. } => touched.parts(side, face).is_none_or(|p| {
            !p.vertices.iter().any(|v| vertices.contains(v))
                && !p.edges.iter().any(|e| edges.contains(e))
        }),
    });
    ms
}

/// The vertices of `side` among `ms`: `Ok` with them when there is at most one or they are
/// pairwise farther apart than coincidence (a chain, split by [`split`]), the refusal when two
/// lie within coincidence of each other.
fn vertices_of(
    ops: Operands<'_>,
    side: Side,
    ms: &[Member],
) -> Result<Vec<VertexId>, BooleanError> {
    let body = ops.of(side);
    let vs: Vec<VertexId> = ms
        .iter()
        .filter_map(|m| match m.on {
            On::Vertex(v) => Some(v),
            _ => None,
        })
        .collect();
    for (i, &v) in vs.iter().enumerate() {
        for &w in vs.iter().skip(i + 1) {
            let (Some(p), Some(q)) = (body.vertex(v), body.vertex(w)) else {
                continue;
            };
            let c = ops.coincidence(recorded(p.accuracy()), recorded(q.accuracy()));
            if p.point().distance(q.point()) <= c {
                return Err(BooleanError::Refused(
                    BooleanRefusal::VerticesWithinCoincidence {
                        operand: side.operand(),
                        vertices: [v, w],
                    },
                ));
            }
        }
    }
    Ok(vs)
}

/// `c`'s member on `side`.
const fn member(c: &Contact, side: Side) -> Member {
    let [a, b] = c.members;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// The end of `side`'s edge `edge` within coincidence of `at` (step 1's reading of an edge
/// member), the first in the edge's order.
fn end_near(
    ops: Operands<'_>,
    side: Side,
    edge: EdgeId,
    at: Point3,
) -> Option<scx_brep::Vertex<'_>> {
    let body = ops.of(side);
    let ed = body.edge(edge)?;
    ed.ends()
        .into_iter()
        .filter_map(|v| body.vertex(v))
        .find(|v| {
            at.distance(v.point())
                <= ops.coincidence(recorded(v.accuracy()), recorded(ed.accuracy()))
        })
}

/// The vertex of `side` contact `c`'s member there is (step 1's reading): its own, or an end
/// of its edge within coincidence of it ([`end_near`]). PF1179: every site reads the one
/// coincidence reach, so two blocks' faces a hair past the resolution apart
/// (`boxes_a_hair_apart` fc7e, 1.0000000000126e-5) are coincident at the pair stage, and their
/// corners are read as the pairs decide (`coincident_corners`); `PF1574`'s test of the other
/// member against the end (past the reach plus the rounding of copies), which kept the fourth
/// corner apart where the pair stage read the faces apart, kept corners 1.0000125e-5 apart off
/// their ends where the pairs read the faces coincident (c9bc/dbdf case 2), and is gone.
pub(crate) fn as_vertex(ops: Operands<'_>, side: Side, c: &Contact) -> Option<VertexId> {
    let (end, far) = own_end(ops, side, c)?;
    if far > 0.0
        && !c.closing
        && let Some((w, far_w)) = own_end(ops, side.other(), c)
        && far_w <= far
        && w.point().distance(end.point())
            > ops.coincidence(recorded(w.accuracy()), recorded(end.accuracy()))
    {
        // The other member is at its vertex no farther off than this one is from its end,
        // and the two vertices are two places ([`apart`]): this member is on its edge, beside
        // the other vertex, not at its own end (PF2239).
        return None;
    }
    Some(end.id())
}

/// The vertex of `side` contact `c`'s member there stands at, read alone: its own (no distance
/// off), or an end of its edge within coincidence of it ([`end_near`]) with its distance.
pub(crate) fn own_end<'b>(
    ops: Operands<'b>,
    side: Side,
    c: &Contact,
) -> Option<(scx_brep::Vertex<'b>, f64)> {
    let m = member(c, side);
    match m.on {
        On::Vertex(v) => Some((ops.of(side).vertex(v)?, 0.0)),
        On::Edge { edge, .. } if !c.is_off_end(side) => {
            let end = end_near(ops, side, edge, m.point)?;
            Some((end, m.point.distance(end.point())))
        }
        On::Edge { .. } | On::Face { .. } => None,
    }
}

/// Whether vertex `v` of `side` is compatible with contact `c` (the module's step 2): `false`
/// only when `c`'s other member is on a face whose surface `v` is proved farther from than
/// their coincidence.
fn compatible(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    c: &Contact,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let other = side.other();
    let On::Face { face, .. } = member(c, other).on else {
        return Ok(true);
    };
    let (Some(vx), Some(f)) = (ops.of(side).vertex(v), ops.of(other).face(face)) else {
        return Ok(true);
    };
    let (_, _, distance) = surface_foot(f, other, vx.point(), budget, stop)?;
    Ok(distance <= ops.coincidence(recorded(vx.accuracy()), None))
}

/// The parts of the component `group` whose `side` holds the chain `vs` (the module's step
/// 2): one per vertex, in vertex order, each with its contacts in order, and the vertices'
/// points. [`BooleanRefusal::ChainContactUnplaced`] for a contact no vertex is compatible
/// with.
fn split(
    ops: Operands<'_>,
    contacts: &[Contact],
    group: &[usize],
    side: Side,
    vs: &[VertexId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Vec<usize>>, Vec<Point3>), BooleanError> {
    let body = ops.of(side);
    let mut parts: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for &i in group {
        let Some(c) = contacts.get(i) else {
            continue;
        };
        let m = member(c, side);
        let own = as_vertex(ops, side, c).filter(|v| vs.contains(v));
        let to = if let Some(v) = own {
            Some(v)
        } else {
            // By distance, then id: the first compatible.
            let mut by: Vec<(f64, VertexId)> = vs
                .iter()
                .filter_map(|&v| Some((body.vertex(v)?.point().distance(m.point), v)))
                .collect();
            by.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
            let mut pick = None;
            for &(_, v) in &by {
                if compatible(ops, side, v, c, budget, stop)? {
                    pick = Some(v);
                    break;
                }
            }
            match (pick, member(c, side.other()).on) {
                (Some(v), _) => Some(v),
                // Only a face rules a vertex out, so with none left the member is on one.
                (None, On::Face { face, .. }) => {
                    return Err(BooleanError::Refused(
                        BooleanRefusal::ChainContactUnplaced {
                            operand: side.other().operand(),
                            at: Entity::Face(face),
                        },
                    ));
                }
                (None, _) => None,
            }
        };
        if let Some(v) = to {
            parts.entry(v).or_default().push(i);
        }
    }
    let anchors = parts
        .keys()
        .filter_map(|&v| Some(body.vertex(v)?.point()))
        .collect();
    Ok((parts.into_values().collect(), anchors))
}

/// [`BooleanRefusal::ChainCutTwice`] when two of `parts`, anchored at `anchors` (the chain's
/// vertices on the other side, one per part), hold one entity of `side` within its
/// coincidence: one vertex (a member's own, or an edge's end it is read as), or one edge or
/// face where the two anchors lie within the larger reach of the contacts holding it.
fn cut_twice(
    ops: Operands<'_>,
    contacts: &[Contact],
    side: Side,
    parts: &[Vec<usize>],
    anchors: &[Point3],
) -> Result<(), BooleanError> {
    let read = |i: usize| -> Option<(On, Option<VertexId>, f64)> {
        let c = contacts.get(i)?;
        let m = member(c, side);
        Some((m.on, as_vertex(ops, side, c), c.reach))
    };
    for (k, (p, pa)) in parts.iter().zip(anchors).enumerate() {
        for (q, qa) in parts.iter().zip(anchors).skip(k + 1) {
            for (x_on, xv, xr) in p.iter().filter_map(|&i| read(i)) {
                for (y_on, yv, yr) in q.iter().filter_map(|&j| read(j)) {
                    let at = match (xv, yv) {
                        (Some(v), Some(w)) if v == w => Some(Entity::Vertex(v)),
                        _ if x_on.key() == y_on.key() && pa.distance(*qa) <= xr.max(yr) => {
                            Some(match x_on {
                                On::Vertex(v) => Entity::Vertex(v),
                                On::Edge { edge, .. } => Entity::Edge(edge),
                                On::Face { face, .. } => Entity::Face(face),
                            })
                        }
                        _ => None,
                    };
                    if let Some(at) = at {
                        return Err(BooleanError::Refused(BooleanRefusal::ChainCutTwice {
                            operand: side.operand(),
                            at,
                        }));
                    }
                }
            }
        }
    }
    Ok(())
}

/// The components of `contacts` with every chain split (the module's step 2), in order of
/// their lowest contact.
fn split_chains(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<usize>>, BooleanError> {
    let mut todo = components(ops, touched, contacts, budget, stop)?;
    todo.reverse();
    let mut out = Vec::new();
    'next: while let Some(g) = todo.pop() {
        for side in Side::BOTH {
            let ms = normalise(
                ops,
                touched,
                side,
                g.iter().filter_map(|&i| contacts.get(i)),
            );
            let vs = vertices_of(ops, side, &ms)?;
            if vs.len() > 1 {
                let (parts, anchors) = split(ops, contacts, &g, side, &vs, budget, stop)?;
                // Each vertex of the chain holds its own members, so the split makes parts
                // smaller than the component and the loop ends.
                if parts.len() < 2 {
                    break;
                }
                cut_twice(ops, contacts, side.other(), &parts, &anchors)?;
                todo.extend(parts.into_iter().rev());
                continue 'next;
            }
        }
        if let Some(parts) = apart(ops, touched, contacts, &g) {
            let anchors: Vec<Point3> = parts.iter().map(|(_, at)| *at).collect();
            let parts: Vec<Vec<usize>> = parts.into_iter().map(|(p, _)| p).collect();
            for side in Side::BOTH {
                cut_twice(ops, contacts, side, &parts, &anchors)?;
            }
            todo.extend(parts.into_iter().rev());
            continue;
        }
        out.push(g);
    }
    out.sort_by_key(|g| g.first().copied());
    Ok(out)
}

/// The two parts of the component `group` where it holds one vertex of each side, `va` of `a`
/// and `vb` of `b`, farther apart than their coincidence, and no contact holds the two as one
/// place (a vertex-vertex contact: one found within reach, or [`coincident_corners`]'):
/// two vertices farther apart than the larger reach are two places, as the pin's proto
/// vertices are (`find_proto_vertex_within`), however the component's contacts chain between
/// them (PF2239: a sphere's rim vertex and a bore's seam vertex 1.01e-5 apart, the rim vertex
/// on the bore's cap and the seam vertex on the sphere's meridian, their midpoints within
/// reach). Each part comes with its vertex's point: the contacts read as `va` (step 1's
/// [`as_vertex`]) in the first, those read as `vb` in the second, any other with the vertex
/// nearer its midpoint. `None` where the component is one place.
// perf: per merged component, one normalise per side and two vertex reads per contact.
fn apart(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    group: &[usize],
) -> Option<[(Vec<usize>, Point3); 2]> {
    let of = || group.iter().filter_map(|&i| contacts.get(i));
    let [va, vb] = Side::BOTH.map(|side| {
        let ms = normalise(ops, touched, side, of());
        let mut vs = ms.iter().filter_map(|m| match m.on {
            On::Vertex(v) => Some(v),
            _ => None,
        });
        match (vs.next(), vs.next()) {
            (Some(v), None) => Some(v),
            _ => None,
        }
    });
    let (xa, xb) = (ops.a.vertex(va?)?, ops.b.vertex(vb?)?);
    let (pa, pb) = (xa.point(), xb.point());
    if pa.distance(pb) <= ops.coincidence(recorded(xa.accuracy()), recorded(xb.accuracy())) {
        return None;
    }
    let read = |c: &Contact| [as_vertex(ops, Side::A, c), as_vertex(ops, Side::B, c)];
    if of().any(|c| read(c) == [va, vb]) {
        return None;
    }
    let mut parts = [(Vec::new(), pa), (Vec::new(), pb)];
    for &i in group {
        let c = contacts.get(i)?;
        let at = match read(c) {
            [a, _] if a == va => 0,
            [_, b] if b == vb => 1,
            _ => usize::from(c.mid().distance(pb) < c.mid().distance(pa)),
        };
        parts.get_mut(at)?.0.push(i);
    }
    if parts.iter().any(|(p, _)| p.is_empty()) {
        return None;
    }
    Some(parts)
}

/// The order of two points: by their members' keys, `a`'s then `b`'s, then position.
fn order(p: &Point, q: &Point) -> core::cmp::Ordering {
    let keys = |x: &Point| -> [Vec<(u8, u32)>; 2] {
        let [a, b] = &x.on;
        [
            a.iter().map(On::key).collect(),
            b.iter().map(On::key).collect(),
        ]
    };
    keys(p)
        .cmp(&keys(q))
        .then(p.at.x.total_cmp(&q.at.x))
        .then(p.at.y.total_cmp(&q.at.y))
        .then(p.at.z.total_cmp(&q.at.z))
}

/// A merged point, its members, the places of its crossings, and its own place where that is at neither
/// of its two corners ([`Contact::closing`]).
type Placed = (Point, [Vec<Member>; 2], Vec<Point3>, Option<Point3>);

/// Stage 3: the merged points of `contacts`, in order (see [`order`]).
///
/// # Errors
///
/// [`BooleanRefusal::VerticesWithinCoincidence`] and [`BooleanRefusal::ChainCutTwice`], and
/// those of the compatibility test's foot ([`compatible`]).
pub(crate) fn merge(
    ops: Operands<'_>,
    touched: &Touched,
    contacts: &[Contact],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Merged, BooleanError> {
    let mut drafts = Vec::new();
    let mut shortened = Vec::new();
    for group in split_chains(ops, touched, contacts, budget, stop)? {
        let of = || group.iter().filter_map(|&i| contacts.get(i));
        // PF8437: past the cap, one crossing of two edges is still one place.
        let one = match spread(ops, &group, contacts) {
            Ok(()) => None,
            Err(wide) => Some(one_crossing(ops, &group, contacts).ok_or(wide)?),
        };
        shortened.extend(shortened_in(ops, of()));
        let tangent = of().any(|c| c.tangent);
        let banded = of().any(|c| c.banded);
        let on = match &one {
            Some(x) => x.members.map(|m| vec![m]),
            None => Side::BOTH.map(|side| normalise(ops, touched, side, of())),
        };
        let inside = crossed_inside([&on[0], &on[1]], &of());
        // PF4150: every crossing's own place, the members step 1 drops with it.
        let placed: Vec<Point3> = of()
            .filter(|c| !c.tangent)
            .flat_map(|c| c.members.map(|m| m.point))
            .collect();
        // PF6294: one crossing alone, placed by its edge ([`Contact::placed_by`]).
        let witness = match group.as_slice() {
            [i] => contacts
                .get(*i)
                .and_then(|c| Some(member(c, c.placed_by?).point)),
            _ => one.as_ref().map(|x| x.at),
        };
        let off = one.as_ref().map_or(0.0, |x| x.off);
        // PF7022: two corners by one crossing of the curve a lens closes on, farther apart than their
        // coincidence, are one place on it.
        let between = of().find_map(|c| {
            let [va, vb] = Side::BOTH.map(|side| as_vertex(ops, side, c));
            let (va, vb) = (ops.a.vertex(va?)?, ops.b.vertex(vb?)?);
            let reach = ops.coincidence(recorded(va.accuracy()), recorded(vb.accuracy()));
            let on = c.members.iter().find(|m| matches!(m.on, On::Edge { .. }))?;
            (c.closing && va.point().distance(vb.point()) > reach).then_some(on.point)
        });
        drafts.push((on, tangent, banded, inside, placed, witness, off, between));
    }
    // The order of the points does not depend on the order contacts were found in.
    let mut points: Vec<Placed> = drafts
        .into_iter()
        .map(
            |(on, tangent, banded, inside, placed, witness, off, between)| {
                let all: Vec<Point3> = on.iter().flatten().map(|m| m.point).collect();
                let point = Point {
                    at: witness.unwrap_or_else(|| mean(&all)),
                    anchor: None,
                    gap: off,
                    on: [
                        on[0].iter().map(|m| m.on).collect(),
                        on[1].iter().map(|m| m.on).collect(),
                    ],
                    tangent,
                    banded,
                    crossed: 0.0,
                    inside,
                };
                (point, on, placed, between)
            },
        )
        .collect();
    points.sort_by(|(p, ..), (q, ..)| order(p, q));
    let mut out: Vec<(Point, Vec<Point3>)> = Vec::with_capacity(points.len());
    for (mut point, [ma, mb], placed, between) in points {
        let va = vertices_of(ops, Side::A, &ma)?.first().copied();
        let vb = vertices_of(ops, Side::B, &mb)?.first().copied();
        let anchor = va
            .map(|v| (Side::A, v))
            .or_else(|| vb.map(|v| (Side::B, v)));
        if let Some((side, v)) = anchor
            && let Some(vx) = ops.of(side).vertex(v)
        {
            point.at = between.unwrap_or_else(|| vx.point());
        }
        point.anchor = anchor;
        point.gap = ma
            .iter()
            .chain(&mb)
            .map(|m| m.point.distance(point.at))
            .fold(point.gap, f64::max);
        out.push((point, placed));
    }
    // PF4150: a crossing step 1 dropped with its edge (an end of the edge is a member) can
    // stand past the point's coincidence: a corner dipping `9.6e-6` under a face, its edge
    // crossing the face `1.2e-5` along at a grazing angle, both read as the corner. The
    // vertex then stands for that crossing too, and records how far it is (`crossed`). Not
    // `gap`: the curves traced through the point keep their reach. A crossing another point
    // holds (within that point's gap or the zone's coincidence) is not dropped: the next
    // edge found it at its own place and a vertex is made there (PF4260: a hole's seam
    // vertex the groove face passes through, the face crossing the hole's rim again
    // `4.6e-5` past the seam, read at the seam by the edge ending there and at its place by
    // the edge going on). The anchor records nothing for it, else its record swallows the
    // vertex made at the crossing.
    let zone = ops.coincidence(None, None);
    let crossed: Vec<f64> = out
        .iter()
        .enumerate()
        .map(|(i, (point, placed))| {
            let Some((side, v)) = point.anchor else {
                return 0.0;
            };
            let held = ops.coincidence(
                ops.of(side).vertex(v).and_then(|v| recorded(v.accuracy())),
                None,
            );
            let elsewhere = |p: Point3| {
                out.iter()
                    .enumerate()
                    .any(|(j, (q, _))| j != i && p.distance(q.at) <= zone.max(q.gap))
            };
            // Only a crossing past the coincidence asks the other points.
            placed
                .iter()
                .map(|&p| (p, p.distance(point.at)))
                .filter(|&(p, d)| d > held && !elsewhere(p))
                .map(|(_, d)| d)
                .fold(0.0, f64::max)
        })
        .collect();
    let out: Vec<Point> = out
        .into_iter()
        .zip(crossed)
        .map(|((mut point, _), crossed)| {
            point.crossed = crossed;
            point
        })
        .collect();
    Ok(Merged {
        points: out,
        shortened,
    })
}

/// The crossings of one edge: each one's place, the other member's recorded accuracy, what it
/// lies on and its contact's reach.
type Crossings = Vec<(Point3, f64, On, f64, f64)>;

/// The solve error of `edge` of `side`'s closed-form crossing with each of `crossed` (the
/// other side's faces its crossings lie on), in mm, the largest over the members'
/// parameters in `at`, then of its crossing with each closed-form edge a member lies on
/// (PF3793 fix round): the solved point's rounding off the surface (the
/// coordinates' at `far`, the frames' `origins`, and the surface equation's at its terms,
/// [`crate::guard::coords_rounding`]) over the sine of the edge's angle to it
/// ([`scx_surface::closed_crossing`]), how far along the edge that rounding moves the root. A
/// face the edge runs along has none to add: no crossing with it was solved. That is where
/// the edge leaves its surface by no more than the contacts' `reach` over the edge's size
/// (`sine` times the size, to first order), the stretch the solver reads as lying on the
/// surface at the reach, not as a crossing (`scx_surface::intersect_curve`'s overlap): a
/// box's edge lying in a face's plane, its sine the rounding's, would otherwise read as a
/// crossing placed nowhere along it and hide every strip it bounds.
fn closed_form_errors(
    ops: Operands<'_>,
    (side, edge): (Side, EdgeId),
    at: &Crossings,
    crossed: &[FaceId],
    (far, origins): (f64, f64),
) -> Vec<f64> {
    let Some(ed) = ops.of(side).edge(edge) else {
        return Vec::new();
    };
    let EdgeShape::Curve { curve, interval } = &ed.geometry().shape else {
        return Vec::new();
    };
    let size = ed.bounding_box().map_or(0.0, |b| {
        let d = b.size();
        d.x.max(d.y).max(d.z)
    });
    let reach = at.iter().map(|&(_, _, _, r, _)| r).fold(0.0, f64::max);
    let theirs = ops.of(side.other());
    // A member on an edge of the other side may be that edge's crossing with this one rather
    // than a face's (an edge lying in the other side's face meets the face's rim): two
    // closed-form curves' crossing, placed to the coordinates' rounding over the sine of
    // their angle along each. An edge running along this one (to the reach over its size)
    // crosses it nowhere.
    let unit = |c: &Curve, t: f64| {
        let d = c.jet::<1>(t, scx_nurbs::Approach::Above).d[0];
        let n = d.length();
        (n > 0.0).then(|| d / n)
    };
    let edges = at.iter().filter_map(|&(_, _, on, _, t)| {
        let On::Edge { edge: g, t: tg } = on else {
            return None;
        };
        let EdgeShape::Curve { curve: gc, .. } = &theirs.edge(g)?.geometry().shape else {
            return None;
        };
        let o = crate::guard::inf_norm(crate::guard::closed_form_curve_origin(gc)?);
        let sine = unit(curve, t)?.cross(unit(gc, tg)?).length();
        (sine * size > reach).then(|| crate::guard::coords_rounding(far, origins.max(o)) / sine)
    });
    let edges: Vec<f64> = edges.collect();
    crossed
        .iter()
        .map(|&f| {
            theirs.face(f).map_or(0.0, |f| {
                at.iter()
                    .filter_map(|&(.., t)| {
                        scx_surface::closed_crossing(curve, interval, f.surface(), t)
                    })
                    .filter(|x| x.sine * size > reach)
                    .map(|x| crate::guard::coords_rounding(far + x.terms, origins) / x.sine)
                    .fold(0.0, f64::max)
            })
        })
        .chain(edges)
        .collect()
}

/// The smallest sine of the angle between `edge` of `side` and the other side's edge each
/// member of `at` lies on, at the members' parameters (PF4072): how far along the edge a
/// crossing of the two moves within their tubes, per unit of the tubes' width. 1 where a
/// member lies on a face or a vertex (no such stretch is read), where the members lie on
/// different edges (not one pair of curves), where a tangent is not
/// defined, and where the two curves run along each other to the contacts' reach over the
/// edge's size (they cross nowhere; as [`closed_form_errors`] reads them).
fn crossing_sine(ops: Operands<'_>, (side, edge): (Side, EdgeId), at: &Crossings) -> f64 {
    let curve_of = |s: Side, e: EdgeId| -> Option<&Curve> {
        match &ops.of(s).edge(e)?.geometry().shape {
            EdgeShape::Curve { curve, .. } => Some(curve),
            EdgeShape::Collapsed => None,
        }
    };
    let Some(curve) = curve_of(side, edge) else {
        return 1.0;
    };
    let size = ops
        .of(side)
        .edge(edge)
        .and_then(scx_brep::Edge::bounding_box)
        .map_or(0.0, |b| {
            let d = b.size();
            d.x.max(d.y).max(d.z)
        });
    let reach = at.iter().map(|&(_, _, _, r, _)| r).fold(0.0, f64::max);
    let unit = |c: &Curve, t: f64| {
        let d = c.jet::<1>(t, scx_nurbs::Approach::Above).d[0];
        let n = d.length();
        (n > 0.0).then(|| d / n)
    };
    let mut least = 1.0_f64;
    let mut pair = None;
    for &(_, _, on, _, t) in at {
        let On::Edge { edge: g, t: tg } = on else {
            return 1.0;
        };
        // One pair of curves: every member on the same edge of the other side.
        if *pair.get_or_insert(g) != g {
            return 1.0;
        }
        let Some(sine) = curve_of(side.other(), g)
            .and_then(|gc| Some(unit(curve, t)?.cross(unit(gc, tg)?).length()))
        else {
            return 1.0;
        };
        if sine * size <= reach {
            return 1.0;
        }
        least = least.min(sine);
    }
    least
}

/// The edges two crossings of which (no tangent contact) one component `group` holds, each
/// with the place they merge to (the members' mean), where the piece between them is removed:
/// the two members farthest apart on the edge stand past the edge's own recorded accuracy,
/// the largest recorded accuracy of the other side's members, the rounding of copies and the
/// solvers' numeric zero (a closed form's solve error, `EPS_REL` of the edge's size only for
/// an iterative crossing, PF3793).
// perf: per merged point, one pass over its contacts; only a point holding two members of
// one edge reads accuracies and the edge's box, and only one whose spread passes the
// coordinates' rounding re-reads its closed-form crossings' angles.
fn shortened_in<'c>(ops: Operands<'_>, group: impl Iterator<Item = &'c Contact>) -> Vec<Shortened> {
    let mm = |a: Option<scx_num::Accuracy>| a.map_or(0.0, |a| a.length().mm());
    let own = |side: Side, on: On| -> f64 {
        let of = ops.of(side);
        match on {
            On::Vertex(v) => mm(of.vertex(v).and_then(|v| recorded(v.accuracy()))),
            On::Edge { edge, .. } => mm(of.edge(edge).and_then(|e| recorded(e.accuracy()))),
            On::Face { face, .. } => mm(of.face(face).and_then(scx_brep::Face::accuracy)),
        }
    };
    let group: Vec<&Contact> = group.collect();
    // PF8382: the vertices two cone walls' corners were joined at past any contact's reach
    // ([`coincident_corners`]), each with its point. An edge that crosses at its own such end
    // crosses there as that corner: the piece from it to another crossing here is of the gap
    // between the walls, whose film records it where one is removed.
    let on_a_cone = |side: Side, v: VertexId| {
        let body = ops.of(side);
        body.vertex(v).is_some_and(|v| {
            (v.edges().flat_map(scx_brep::Edge::fins)).any(|fin| {
                (body.face(fin.face)).is_some_and(|f| matches!(f.surface(), Surface::Cone(_)))
            })
        })
    };
    let corners: Vec<(Side, VertexId, Point3)> = (group.iter())
        .filter(|c| !c.banded && c.members[0].point.distance(c.members[1].point) > c.reach)
        .flat_map(|c| Side::BOTH.map(|side| (side, member(c, side))))
        .filter_map(|(side, m)| match m.on {
            On::Vertex(v) if on_a_cone(side, v) => Some((side, v, m.point)),
            _ => None,
        })
        .collect();
    let zero = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let at_corner = |side: Side, edge: EdgeId, p: Point3| {
        (corners.iter()).any(|&(s, v, q)| {
            s == side
                && q.distance(p) <= zero
                && ops
                    .of(side)
                    .edge(edge)
                    .is_some_and(|e| e.ends().contains(&v))
        })
    };
    let mut by_edge: BTreeMap<(Side, EdgeId), Crossings> = BTreeMap::new();
    for c in group.into_iter().filter(|c| !c.tangent) {
        for side in Side::BOTH {
            if let On::Edge { edge, .. } = member(c, side).on
                && !at_corner(side, edge, member(c, side).point)
            {
                let theirs = member(c, side.other());
                by_edge.entry((side, edge)).or_default().push((
                    member(c, side).point,
                    own(side.other(), theirs.on),
                    theirs.on,
                    c.reach,
                    match member(c, side).on {
                        On::Edge { t, .. } => t,
                        _ => f64::NAN,
                    },
                ));
            }
        }
    }
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let mut out = Vec::new();
    for ((side, edge), at) in by_edge {
        if at.len() < 2 {
            continue;
        }
        let spread = at
            .iter()
            .flat_map(|(p, ..)| at.iter().map(move |(q, ..)| p.distance(*q)))
            .fold(0.0, f64::max);
        let theirs = at.iter().map(|&(_, a, ..)| a).fold(0.0, f64::max);
        let mine = own(side, On::Edge { edge, t: 0.0 });
        let mut crossed: Vec<FaceId> = Vec::new();
        for &(_, _, on, ..) in &at {
            match on {
                On::Face { face, .. } => crossed.push(face),
                On::Edge { edge, .. } => crossed.extend(
                    ops.of(side.other())
                        .edge(edge)
                        .map_or_default(|e| e.fins().map(|f| f.face).collect::<Vec<_>>()),
                ),
                On::Vertex(_) => {}
            }
        }
        crossed.sort_unstable();
        crossed.dedup();
        let points: Vec<Point3> = at.iter().map(|&(p, ..)| p).collect();
        let place = mean(&points);
        // The solvers' numeric zero (PF3793). A crossing of a line or conic edge with
        // planes, quadrics and tori is a closed form: it carries the rounding of its
        // coordinates and of the frames' origins, as a closed-form foot does
        // ([`crate::guard::feet_rounding`], PF2924), moved along the edge by its solve over
        // the sine of the crossing's angle ([`closed_form_errors`]). Where the edge's curve
        // or a crossed face is NURBS or procedural the crossing is an iterative solve's, and two
        // contacts' solvers find one crossing `EPS_REL` (the pin's `SM_EFF_ZERO`) of the
        // edge's own size apart, read in 3D as an iterative foot's is.
        let curve = ops
            .of(side)
            .edge(edge)
            .and_then(|e| match &e.geometry().shape {
                EdgeShape::Curve { curve, .. } => crate::guard::closed_form_curve_origin(curve),
                EdgeShape::Collapsed => None,
            });
        let faces = crossed.iter().map(|&f| {
            ops.of(side.other())
                .face(f)
                .and_then(|f| crate::guard::closed_form_origin(f.surface()))
        });
        let (mut origins, mut iterative) = (0.0_f64, false);
        for o in core::iter::once(curve).chain(faces) {
            match o {
                Some(o) => origins = origins.max(crate::guard::inf_norm(o)),
                None => iterative = true,
            }
        }
        let far = points
            .iter()
            .copied()
            .map(crate::guard::inf_norm)
            .fold(0.0_f64, f64::max);
        let coords = crate::guard::coords_rounding(far, origins);
        let zero = if iterative {
            let size = ops
                .of(side)
                .edge(edge)
                .and_then(scx_brep::Edge::bounding_box)
                .map_or(1.0, |b| {
                    let d = b.size();
                    d.x.max(d.y).max(d.z).max(1.0)
                });
            coords + scx_num::consts::EPS_REL * size
        } else if spread <= mine + theirs + rounding + 2.0 * coords {
            // Within the coordinates' rounding alone: no solve to read.
            2.0 * coords
        } else {
            // Each member was solved against one of the crossed faces (or edges) and stands
            // off its exact crossing by at most that solve's error, a vertex held on the edge
            // by the coordinates' rounding: two stand apart by at most the two largest.
            // Projecting that spread back onto the normal of the most grazing face
            // cancels the 1/sine amplification to first order. A piece merged on
            // this allowance can stand about four coordinate roundings off that face.
            let mut e = closed_form_errors(ops, (side, edge), &at, &crossed, (far, origins));
            e.extend([coords, coords]);
            e.sort_by(|a, b| b.total_cmp(a));
            e.iter().take(2).sum::<f64>()
        };
        // PF4072: the accuracies are the widths of the two curves' tubes across them; where
        // every member crosses an edge of the other side, two crossings of one pair of
        // curves stand within the tubes' crossing, which runs along the edge their sum over
        // the sine of the curves' angle ([`crossing_sine`]): a crest helix crossing a hole's
        // rim on the cylinder they both lie on (a modelled thread into a bore, the rim
        // fitted to `4.7e-7`, the two crossings `5.5e-7` apart) is one place.
        // Within those accuracies, the rounding and the solvers' zero the crossings are one
        // exact place: nothing is removed. Silence is decided in 3D, never by parameter (the
        // coordinator's 12-13 PF3679 ruling): on a fast-parameter edge crossings whose
        // parameters agree to the numeric zero can stand microns apart, and that piece is
        // gone with a warning.
        // perf: the angles are read only where the tubes' width alone would remove a piece.
        let one_place = |tubes: f64| spread <= tubes + rounding + zero;
        if one_place(mine + theirs)
            || one_place((mine + theirs) / crossing_sine(ops, (side, edge), &at))
        {
            continue;
        }
        out.push(Shortened {
            side,
            edge,
            at: place,
            crossed,
            reach: at.iter().map(|&(_, _, _, r, _)| r).fold(0.0, f64::max),
        });
    }
    out
}

/// Clause (f) of Brett's 12-10 sub-resolution ruling (PF2789): the places of the contacts of
/// `group` (indices into `contacts`), each as found from the inputs, lie within twice the
/// largest reach among them of each other, else [`BooleanRefusal::SpreadPastCoincidence`]
/// naming the first two contacts farthest apart (each by its vertex, else its `a` member).
/// Each contact holds its two members within its reach, and a component joins contacts
/// within reach of each other, so a chain of them can spread without bound; past twice the
/// reach no point is within the resolution of every place (docs/09 §2, merged points). The
/// factor 2 is the ruling's "small multiple".
///
/// A contact's place is the vertex a member reads as ([`as_vertex`], `a`'s first): a vertex
/// holds the members within its own reach however far their own points stand (an edge lying
/// along a face meets it over a span, the face's foot anywhere along it: the flush block's
/// edge on the NURBS bulge, `nurbs::blocks_flush_with_a_flat_nurbs_top_are_built`). Else the
/// midpoint of its members. A tangent contact has no place of its own along the touch: its hit
/// is placed only to within the stretch the two edges stay within reach along, and is joined
/// only where that stretch is proved (`one_touch`; PF1793's hit 2.06e-5 along a G2 profile
/// within 1e-14 of the rim), so it is left out of the spread.
///
/// perf: one pass over the places' box per merged point (an `as_vertex` read per contact);
/// the pairwise scan runs only where the box's diagonal passes the cap.
fn spread(ops: Operands<'_>, group: &[usize], contacts: &[Contact]) -> Result<(), BooleanError> {
    let of = || group.iter().filter_map(|&i| contacts.get(i));
    let reach = of().map(|c| c.reach).fold(0.0, f64::max);
    let cap = 2.0 * reach;
    // Each contact's place and the entity that names it.
    let places: Vec<(Point3, (Side, Entity))> = of()
        .filter(|c| !c.tangent)
        .map(|c| {
            let vertex = Side::BOTH.into_iter().find_map(|side| {
                let v = as_vertex(ops, side, c)?;
                Some((ops.of(side).vertex(v)?.point(), (side, Entity::Vertex(v))))
            });
            vertex.unwrap_or_else(|| {
                let on = match member(c, Side::A).on {
                    On::Vertex(v) => Entity::Vertex(v),
                    On::Edge { edge, .. } => Entity::Edge(edge),
                    On::Face { face, .. } => Entity::Face(face),
                };
                (c.mid(), (Side::A, on))
            })
        })
        .collect();
    let wide = Extent3d::hull(places.iter().map(|&(p, _)| p)).map(|b| b.size().length());
    if places.len() < 2 || wide.is_some_and(|d| d <= cap) {
        return Ok(());
    }
    let mut far: Option<(f64, usize, usize)> = None;
    for (i, p) in places.iter().enumerate() {
        for (j, q) in places.iter().enumerate().skip(i + 1) {
            let d = p.0.distance(q.0);
            if d > cap && far.is_none_or(|(e, _, _)| d > e) {
                far = Some((d, i, j));
            }
        }
    }
    let Some(((_, p), (_, q))) = far.and_then(|(_, i, j)| Some((*places.get(i)?, *places.get(j)?)))
    else {
        return Ok(());
    };
    let named = |(side, at): (Side, Entity)| (side.operand(), at);
    Err(BooleanError::Refused(
        BooleanRefusal::SpreadPastCoincidence {
            at: [named(p), named(q)],
        },
    ))
}

/// The mean of `ps`, summed in the given order; the origin for none.
fn mean(ps: &[Point3]) -> Point3 {
    let Some(&first) = ps.first() else {
        return Point3::new(0.0, 0.0, 0.0);
    };
    let d = ps
        .iter()
        .skip(1)
        .fold(Vec3::new(0.0, 0.0, 0.0), |d, &p| d + (p - first));
    #[expect(clippy::cast_precision_loss, reason = "a point's members are few")]
    let n = ps.len() as f64;
    first + d * (1.0 / n)
}

/// The corners stage 4 will decide one (`PF1019`, the 12-06 stage-order ruling): a vertex
/// `va` of `a` and `vb` of `b`, each where exactly three planar faces meet with independent
/// normals, where each face at `vb` has a face at `va` that the pair stage takes as
/// coincident with it (the closed form's [`Intersection::Coincident`], the same call and
/// inputs stage 4 makes), and the two are farther apart than any contact's reach. Three
/// coincident plane pairs meet in one place, so the corners are one place, and the merge must
/// hold them as one point: each comes back as a vertex-vertex [`Contact`] for [`merge`],
/// which then runs once. Their distance is bounded by the normals' conditioning: within
/// `sqrt(3) |adj N|_F / |det N|` times the largest reach of the three pairs (each plane moved
/// by at most its reach), checked so that no pair of far vertices is joined.
///
/// perf: one closed-form plane-plane call per pair of planar faces whose boxes meet, and its
/// accuracies ([`pair_accuracy`]: a box test per wide rim edge, a foot per wide vertex near
/// the other face; stage 4 makes both again), and a scan of the two faces' vertices for each
/// coincident pair.
///
/// With them come the corners a leaning wall's rim holds past the reach ([`rests_on_rim`],
/// PF8382).
///
/// # Errors
///
/// [`BooleanError::Cancelled`] when `stop` is set; [`pair_accuracy`]'s and the closed form's
/// (an unbounded reach).
pub(crate) fn coincident_corners(
    ops: Operands<'_>,
    pairs: &[(FaceId, FaceId)],
    touched: &Touched,
    contacts: &[Contact],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    // The coincident plane pairs, each with its reach.
    let mut same: BTreeMap<(FaceId, FaceId), f64> = BTreeMap::new();
    for &(fa, fb) in pairs {
        stop.check()?;
        let (Some(face_a), Some(face_b), Some(pa), Some(pb)) = (
            ops.a.face(fa),
            ops.b.face(fb),
            touched.parts(Side::A, fa),
            touched.parts(Side::B, fb),
        ) else {
            continue;
        };
        let (sa, sb) = (face_a.surface(), face_b.surface());
        let kinds = (sa, sb);
        if !matches!(
            kinds,
            (Surface::Plane(_), Surface::Plane(_)) | (Surface::Cone(_), Surface::Cone(_))
        ) || touched.clear().faces(fa, fb)
        {
            continue;
        }
        let (Some(ua), Some(ub)) = (face_a.uv_box(), face_b.uv_box()) else {
            continue;
        };
        // Stage 4's accuracies and closed form for the pair (PF2329 S3: a rim record
        // counts where the faces meet, `pair_accuracy`).
        let [acc_a, acc_b] = pair_accuracy(ops, [(face_a, pa), (face_b, pb)], budget, stop)?;
        if let Closed::Solved(Intersection::Coincident(_)) = ops.closed_form(
            [sa, sb],
            [&ua, &ub],
            acc_a,
            acc_b,
            touched.rims(ops, Side::A, face_a, face_b),
        )? {
            same.insert((fa, fb), ops.coincidence(acc_a, acc_b));
        }
    }
    if same.is_empty() {
        return Ok(Vec::new());
    }
    let window = contacts.iter().map(|c| c.reach).fold(0.0, f64::max);
    let mut tried: BTreeSet<(VertexId, VertexId)> = BTreeSet::new();
    let mut corners: [BTreeMap<VertexId, Option<Corner>>; 2] = [BTreeMap::new(), BTreeMap::new()];
    let mut out = Vec::new();
    for &(fa, fb) in same.keys() {
        let (Some(pa), Some(pb)) = (touched.parts(Side::A, fa), touched.parts(Side::B, fb)) else {
            continue;
        };
        for &va in &pa.vertices {
            for &vb in &pb.vertices {
                if !tried.insert((va, vb)) {
                    continue;
                }
                let [ca, cb] = &mut corners;
                let a = *ca.entry(va).or_insert_with(|| Corner::of(ops.a, va));
                let b = *cb.entry(vb).or_insert_with(|| Corner::of(ops.b, vb));
                if let (Some(a), Some(b)) = (a, b)
                    && let Some(c) = joined(&same, window, [(va, a), (vb, b)])
                {
                    out.push(c);
                }
            }
        }
    }
    // perf: one height per vertex of a coincident plane pair, and for those off the other's
    // plane a few products per straight edge of its rim.
    for (&(fa, fb), &reach) in &same {
        for (side, f, g) in [(Side::A, fa, fb), (Side::B, fb, fa)] {
            let (Some(mine), Some(theirs)) =
                (touched.parts(side, f), touched.parts(side.other(), g))
            else {
                continue;
            };
            let Some(wall) = ops.of(side.other()).face(g).map(scx_brep::Face::surface) else {
                continue;
            };
            for &v in &mine.vertices {
                // A corner on the wall's own surface is past the reach of a rim only by a strip
                // past it: flush walls, nearly every pair, end here.
                let h = (ops.of(side).vertex(v))
                    .and_then(|v| height_over(wall, v.point()))
                    .unwrap_or(0.0);
                if h * h <= reach * reach * 1e-12 {
                    continue;
                }
                budget.charge(1)?;
                out.extend(
                    (theirs.edges.iter())
                        .filter_map(|&e| rests_on_rim(ops, side, (v, f), (e, g), reach)),
                );
            }
            if !matches!(wall, Surface::Cone(_)) {
                continue;
            }
            for &s in &mine.edges {
                for &e in &theirs.edges {
                    let Some(c) = ruling_over_rim(ops, side, (s, f), e, reach) else {
                        continue;
                    };
                    budget.charge(1)?;
                    let met = |c: &Contact| {
                        met_by(ops, side, s, member(c, side).on)
                            && met_by(ops, side.other(), e, member(c, side.other()).on)
                    };
                    if !contacts.iter().chain(&out).any(met) {
                        out.push(c);
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Whether the cone walls `f` of `side` and `g` of the other have their material on one side, as
/// a tool's wall and the wall it cuts back to do; two walls either side of a gap have not.
fn cones_face_alike(ops: Operands<'_>, side: Side, f: FaceId, g: FaceId) -> bool {
    let from_axis = |s: Side, x: FaceId| {
        let body = ops.of(s);
        let Surface::Cone(_) = body.face(x)?.surface() else {
            return None;
        };
        let away = crate::quadric::outward(body.face(x)?.surface())?;
        Some(away == crate::classify::material_back(body, x).ok()?)
    };
    let (a, b) = (from_axis(side, f), from_axis(side.other(), g));
    a.is_some() && a == b
}

/// Whether `on` is the edge `e` of `side` or a vertex at an end of it.
fn met_by(ops: Operands<'_>, side: Side, e: EdgeId, on: On) -> bool {
    match on {
        On::Edge { edge, .. } => edge == e,
        On::Vertex(v) => ops
            .of(side)
            .edge(e)
            .is_some_and(|ed| ed.ends().contains(&v)),
        On::Face { .. } => false,
    }
}

/// PF8382: the seam `s` of the cone wall `f` of `side` where it passes the round rim `e` of the
/// coaxial cone wall it lies along, within `reach` of it. The contact stage reads the seam only
/// where it crosses the level face the rim ends at, and that is outside the face by the gap over
/// the cosine of the half angle: past the reach though the seam is not. A flat wall has no such
/// line: its straight edges end faces, which the other's rim crosses.
fn ruling_over_rim(
    ops: Operands<'_>,
    side: Side,
    (s, f): (EdgeId, FaceId),
    e: EdgeId,
    reach: f64,
) -> Option<Contact> {
    let (seam, rim) = (ops.of(side).edge(s)?, ops.of(side.other()).edge(e)?);
    let (
        EdgeShape::Curve {
            curve: ruling @ Curve::Line(line),
            interval: along,
        },
        EdgeShape::Curve {
            curve: ring @ Curve::Circle(_),
            interval: round,
        },
    ) = (seam.shape(), rim.shape())
    else {
        return None;
    };
    if !seam.fins().all(|fin| fin.face == f) {
        return None;
    }
    // The seam lies in one half-plane of the axis, so each point of it has one foot on the rim.
    let (p, t, _) = rim_foot(ring, round, line.point(along.mid()), reach)?;
    let (q, u, _) = rim_foot(ruling, along, p, reach)?;
    (q.distance(p) <= reach).then(|| {
        let mine = Member {
            on: On::Edge { edge: s, t: u },
            point: q,
        };
        let theirs = Member {
            on: On::Edge { edge: e, t },
            point: p,
        };
        Contact::of(side, mine, theirs, reach, false)
    })
}

/// PF8382: the corner `v` of the wall `f` of `side`, on the rim `e` of the other side's wall `g`
/// that `f` lies along within `reach`, where the two are farther apart than the reach: two plane
/// walls and a straight rim, or two cone walls and a round one. Walls that lean over the faces
/// beside them stand a gap `h` apart square to them and their rims farther, along the face beside
/// (`h` over the sine of the angle between the two). Closing the gap brings the rims together
/// only where the strip of wall between them, `w` wide, is itself within the reach: read apart,
/// that strip would be a face no body holds. A wider one is a shoulder of the wall and stays. So
/// the two are one place where
/// - `e` parts `g` from a plane face that a plane face of `v` lies in along the whole of `e`,
///   so both rims end at one face beside the walls;
/// - `h` and `w` are both within the reach: `v` is then within `sqrt(2)` of it from `e`.
///
/// Two cones whose material is on one side ([`cones_face_alike`]) have the flat faces at their
/// rims over each other, so the strip is no face beside them but a part of the film: `w` does not
/// count, as it does not for flat walls, whose corners [`joined`] makes one there. Only where `v`
/// is within twice the reach, which the merge holds as one place, of the place on `e` it joins:
/// past an end of `e` that is the end, farther off than `v`'s foot on the whole circle.
///
/// `h` and `w` are read at `v`'s foot on `e`, square to `e`: on a round rim in the half-plane of the
/// cone's axis through `v`, where the wall is straight.
fn rests_on_rim(
    ops: Operands<'_>,
    side: Side,
    (v, f): (VertexId, FaceId),
    (e, g): (EdgeId, FaceId),
    reach: f64,
) -> Option<Contact> {
    let (own, other) = (ops.of(side), ops.of(side.other()));
    let plane = |body: &Brep, f: FaceId| match body.face(f)?.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), Vec3::from(p.frame().z()))),
        _ => None,
    };
    let (vx, ed) = (own.vertex(v)?, other.edge(e)?);
    let p = vx.point();
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    // Read square to the rim: how far past its end the corner stands is no strip of wall.
    let (foot, t, off) = rim_foot(curve, interval, p, reach)?;
    let wall = match (other.face(g)?.surface(), curve) {
        (Surface::Plane(w), Curve::Line(_)) => Vec3::from(w.frame().z()),
        (Surface::Cone(w), Curve::Circle(_)) => {
            // Its radius climbs by `slope` along `z`.
            let z = w.frame().z().as_vec() * w.sense().sign();
            let from = foot - w.frame().origin();
            let out = *(from - z * from.dot(z)).normalized()?;
            *(out - z * w.slope()).normalized()?
        }
        _ => return None,
    };
    let h = off.dot(wall);
    let w = (off - wall * h).length();
    if off.length() <= reach || h.abs() > reach {
        return None;
    }
    // At the rim's own end (two cones whose seams are in line) the two are corners of one place.
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let round = matches!(curve, Curve::Circle(_));
    let at_end = (ed.ends().into_iter().filter(|_| round))
        .filter_map(|u| Some((u, other.vertex(u)?.point())))
        .find(|(_, at)| at.distance(foot) <= rounding);
    let apart = p.distance(at_end.map_or(foot, |(_, at)| at));
    if w > reach && !(apart <= 2.0 * reach && cones_face_alike(ops, side, f, g)) {
        return None;
    }
    // The face beside `g` across `e`, and one of `v`'s in its plane.
    let beside = ed.fins().map(|fin| fin.face).find(|&x| x != g)?;
    let (o, n) = plane(other, beside)?;
    let level = |x: FaceId| {
        plane(own, x).is_some_and(|at| rim_off(curve, interval, at).is_some_and(|d| d <= reach))
    };
    if (p - o).dot(n).abs() > reach {
        return None;
    }
    if !(vx.edges().flat_map(scx_brep::Edge::fins)).any(|fin| fin.face != f && level(fin.face)) {
        return None;
    }
    Some(Contact::of(
        side,
        Member {
            on: On::Vertex(v),
            point: p,
        },
        Member {
            on: at_end.map_or(On::Edge { edge: e, t }, |(u, _)| On::Vertex(u)),
            point: foot,
        },
        reach,
        false,
    ))
}

/// How far `p` stands off a plane or a cone wall, square to it and signed; `None` for any other
/// surface, and on a cone's axis.
fn height_over(wall: &Surface, p: Point3) -> Option<f64> {
    match wall {
        Surface::Plane(w) => Some((p - w.frame().origin()).dot(*w.frame().z())),
        Surface::Cone(w) => {
            let from = p - w.frame().origin();
            let z = w.frame().z().as_vec() * w.sense().sign();
            let up = from.dot(z);
            let across = (from - z * up).length();
            (across > 0.0).then(|| {
                let slope = w.slope();
                (across - w.radius().mm() - slope * up) / scx_num::fmath::hypot(slope, 1.0)
            })
        }
        _ => None,
    }
}

/// The foot of `p` on a straight or a round rim, at the rim's end itself where it is past it by
/// no more than `reach`, with its parameter and `p` from the whole line or circle; `None` past an end by more, or for any other curve.
fn rim_foot(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    reach: f64,
) -> Option<(Point3, f64, Vec3)> {
    match curve {
        Curve::Line(line) => {
            let (lo, hi) = (line.point(interval.min()), line.point(interval.max()));
            let along = hi - lo;
            let length = along.length();
            let s = (p - lo).dot(along) / length;
            if !(s >= -reach && s <= length + reach) {
                return None;
            }
            let off = p - (lo + along * (s / length));
            let s = s.clamp(0.0, length);
            let t = interval.min() + (interval.max() - interval.min()) * (s / length);
            Some((lo + along * (s / length), t, off))
        }
        Curve::Circle(ring) => {
            let r = ring.radius().mm();
            // `invert` counts on from the interval's start: a foot just before it is a turn too far.
            let at = ring.invert(p, Some(interval)).into_foot().at;
            let turn = core::f64::consts::TAU;
            let at = if at - interval.max() > interval.min() + turn - at {
                at - turn
            } else {
                at
            };
            let t = at.clamp(interval.min(), interval.max());
            // Past an end the foot is the end, `p` off it along the rim by its turn.
            ((at - t).abs() * r <= reach).then(|| (ring.point(t), t, p - ring.point(at)))
        }
        _ => None,
    }
}

/// The most a straight rim stands off the plane through `q` square to `m`, at an end, as the
/// height over a plane is affine along it; or a round one's whole circle, its centre's height and
/// its radius times the sine between the planes. `None` for any other curve.
fn rim_off(curve: &Curve, interval: &Extent1d, (q, m): (Point3, Vec3)) -> Option<f64> {
    let off = |p: Point3| (p - q).dot(m).abs();
    match curve {
        Curve::Line(line) => {
            Some(off(line.point(interval.min())).max(off(line.point(interval.max()))))
        }
        Curve::Circle(ring) => {
            let f = ring.frame();
            Some(off(f.origin()) + ring.radius().mm() * f.z().cross(m).length())
        }
        _ => None,
    }
}

/// A vertex where exactly three planar faces meet: its point, and each face with its
/// plane's normal.
#[derive(Debug, Clone, Copy)]
struct Corner {
    at: Point3,
    faces: [(FaceId, Vec3); 3],
}

impl Corner {
    /// `v` of `body` as a corner, or `None` where it is not one.
    fn of(body: &Brep, v: VertexId) -> Option<Self> {
        let vx = body.vertex(v)?;
        let mut ids: Vec<FaceId> = vx
            .edges()
            .flat_map(scx_brep::Edge::fins)
            .map(|f| f.face)
            .collect();
        ids.sort_unstable();
        ids.dedup();
        let [f0, f1, f2] = ids[..] else {
            return None;
        };
        let normal = |f: FaceId| match body.face(f)?.surface() {
            Surface::Plane(p) => Some(Vec3::from(p.frame().z())),
            _ => None,
        };
        Some(Self {
            at: vx.point(),
            faces: [(f0, normal(f0)?), (f1, normal(f1)?), (f2, normal(f2)?)],
        })
    }
}

/// The contact of corners `a` and `b` where [`coincident_corners`] decides them one, past
/// `window` apart.
fn joined(
    same: &BTreeMap<(FaceId, FaceId), f64>,
    window: f64,
    [(va, a), (vb, b)]: [(VertexId, Corner); 2],
) -> Option<Contact> {
    let (pa, pb) = (a.at, b.at);
    let gap = pa.distance(pb);
    if gap.is_nan() || gap <= window {
        return None;
    }
    let (at_a, at_b) = (a.faces, b.faces);
    // Each face at `vb` with its own coincident face at `va`.
    let mut reach = 0.0_f64;
    let mut left: Vec<FaceId> = at_a.iter().map(|&(fa, _)| fa).collect();
    for &(fb, _) in &at_b {
        let k = left.iter().position(|&fa| same.contains_key(&(fa, fb)))?;
        let fa = left.swap_remove(k);
        reach = reach.max(*same.get(&(fa, fb))?);
    }
    let [n0, n1, n2] = at_b.map(|(_, n)| n);
    let det = n0.dot(n1.cross(n2));
    let adj = (n1.cross(n2).length_squared()
        + n2.cross(n0).length_squared()
        + n0.cross(n1).length_squared())
    .sqrt();
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    let bound = 3.0_f64.sqrt() * adj / det.abs() * reach;
    if gap > bound {
        return None;
    }
    Some(Contact {
        members: [
            Member {
                on: On::Vertex(va),
                point: pa,
            },
            Member {
                on: On::Vertex(vb),
                point: pb,
            },
        ],
        reach,
        tangent: false,
        sampled: [None, None],
        banded: false,
        off_end: [false; 2],
        placed_by: None,
        closing: false,
        by_section: false,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod corner_tests {
    use std::sync::Arc;

    use scx_brep::{Brep, Document, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::coincident_corners;
    use crate::contact::Touched;
    use crate::geom::Operands;

    /// PF2329 S3 (`coincident_corners` reads stage 4's `pair_accuracy`): a 0.2 block A at
    /// the origin and a unit block B at (5e-4, 5e-4, 5e-4), each of B's edges away from its
    /// corner there recorded 1e-3. The corner planes stand 5e-4 apart. Near the corners no
    /// record holds B's faces, so the planes are not coincident and the corners are not one
    /// (the whole rim's 1e-3 made them one); with B's corner edges recorded too, they are.
    #[test]
    fn corners_read_the_records_where_the_faces_meet() {
        let doc = Document::default();
        let d = 5e-4;
        let frame = |o: f64| Frame::new(Point3::new(o, o, o), Vec3::Z, Vec3::X).unwrap();
        let a = block(&frame(0.0), [Length::from_mm(0.2); 3], &doc).unwrap();
        let made = block(&frame(d), [Length::from_mm(1.0); 3], &doc).unwrap();
        let corner = Point3::new(d, d, d);
        let record = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        let recorded = |at_corner: bool| -> Brep {
            let ids: Vec<_> = made
                .body
                .edges()
                .filter(|e| {
                    at_corner
                        || [e.start(), e.end()]
                            .iter()
                            .all(|v| v.point().distance(corner) > 1e-9)
                })
                .map(scx_brep::Edge::id)
                .collect();
            let mut dr = made.body.edit();
            for e in ids {
                dr.edge_mut(e).unwrap().accuracy.clone_from(&record);
            }
            dr.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let joined = |b: &Brep| {
            let ops = Operands { a: &a.body, b };
            let pairs: Vec<(FaceId, FaceId)> = a
                .body
                .faces()
                .flat_map(|f| b.faces().map(move |g| (f.id(), g.id())))
                .collect();
            let touched = Touched::of(ops, &pairs);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            coincident_corners(ops, &pairs, &touched, &[], &mut budget, &stop)
                .unwrap()
                .len()
        };
        assert_eq!(joined(&recorded(false)), 0);
        assert_eq!(joined(&recorded(true)), 1);
    }

    /// PF8382 (review 1268M): a corner joins the other wall's rim only where the whole rim lies in
    /// a face of the corner. A block beside `x = 0`, its rim at the foot of that wall 10 long, and
    /// one 0.9 of the reach left of it whose foot starts 0.9 of the reach up and, `tilted`, climbs
    /// as much again along the rim: its foot's plane is 1.8 of the reach off the rim's far end, no
    /// one face beside both walls. Level, the corner is on the rim.
    #[test]
    fn a_corner_joins_a_rim_only_where_all_of_it_lies_in_a_face_of_the_corner() {
        use super::rests_on_rim;
        use crate::contact::{Member, On};
        use crate::geom::Side;
        use scx_num::vector2d::Point2;
        use scx_surface::Surface;
        use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

        let doc = Document::default();
        let mm = Length::from_mm;
        let reach = doc.resolution().zone().mm();
        let d = 0.9 * reach;
        let rim = block(&Frame::WORLD, [mm(20.0), mm(10.0), mm(5.0)], &doc)
            .unwrap()
            .body;
        for (tilted, joins) in [(false, true), (true, false)] {
            // along x from -20 to -d, its outline in y and z
            let far = if tilted { 2.0 * d } else { d };
            let p =
                [[0.0, d], [10.0, far], [10.0, 5.0], [0.0, 5.0]].map(|[y, z]| Point2::new(y, z));
            let segs = (0..4)
                .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
                .collect();
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            let on = Frame::new(Point3::new(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
            let left = extrude(&region, &on, Span::new(mm(0.0), mm(20.0 - d)), &doc)
                .unwrap()
                .body;
            let corner = (left.vertices())
                .find(|v| v.point().distance(Point3::new(-d, 0.0, d)) < 1e-12)
                .unwrap()
                .id();
            let foot = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 10.0, 0.0)];
            let edge = (rim.edges())
                .find(|e| {
                    foot.iter().all(|&q| {
                        [e.start(), e.end()]
                            .iter()
                            .any(|v| v.point().distance(q) < 1e-12)
                    })
                })
                .unwrap()
                .id();
            let wall = |b: &Brep, x: f64| -> FaceId {
                b.faces()
                    .find(|f| match f.surface() {
                        Surface::Plane(p) => {
                            p.frame().z().x.abs() > 0.5 && (p.frame().origin().x - x).abs() < 1e-9
                        }
                        _ => false,
                    })
                    .unwrap()
                    .id()
            };
            let at = ((corner, wall(&left, -d)), (edge, wall(&rim, 0.0)));
            for (ops, side) in [
                (Operands { a: &left, b: &rim }, Side::A),
                (Operands { a: &rim, b: &left }, Side::B),
            ] {
                let got = rests_on_rim(ops, side, at.0, at.1, reach);
                assert_eq!(got.is_some(), joins, "tilted {tilted} {side:?}: {got:?}");
                let on_rim = got.is_none_or(|c| {
                    c.members
                        .iter()
                        .any(|m: &Member| matches!(m.on, On::Edge { edge: e, .. } if e == edge))
                });
                assert!(on_rim);
            }
        }
    }

    /// PF8382 (review 1281D): past the end of a trimmed round rim a corner joins the end, so what
    /// counts is its distance from there, not from its foot on the whole circle. Two coaxial cones
    /// of slope 2, both solid inward and level at `z = 0`, of radii 10 and 10 plus 1.9 of the reach
    /// there, each a sector: the gap square to the walls is 0.85 of the reach, the strip 1.7. The
    /// outer one's corner stands `past` the inner rim's end along it, at 0.9 of the reach 2.10 from
    /// the end, at 0.5 1.96. Past either end: before the arc's start its foot is a turn away.
    // The operands' geometry, not code under test.
    #[allow(clippy::disallowed_methods)]
    #[test]
    fn a_corner_past_a_round_rims_end_joins_it_only_within_twice_the_reach_of_the_end() {
        use super::rests_on_rim;
        use crate::contact::On;
        use crate::geom::Side;
        use crate::{BooleanOp, boolean};
        use scx_brep::EdgeShape;
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_curve::Curve;
        use scx_num::vector2d::Point2;
        use scx_surface::Surface;
        use scx_testkit::bodies::made::{Region, Segment, Span, cone, extrude};

        let doc = Document::default();
        let mm = Length::from_mm;
        let reach = doc.resolution().zone().mm();
        let at = |r: f64, a: f64| Point2::new(r * a.cos(), r * a.sin());
        // The cone wall of radius `r` at z = 0 between two angles, down to 2 above, its seam away.
        let sector = |r: f64, [from, to]: [f64; 2]| -> Brep {
            let away = -0.5 * (from + to);
            let seam = Vec3::new(-away.cos(), away.sin(), 0.0);
            let on = Frame::new(Point3::ORIGIN, Vec3::Z, seam).unwrap();
            let round = cone(&on, [mm(r), mm(r - 4.0)], mm(2.0), &doc).unwrap().body;
            let p = [Point2::new(0.0, 0.0), at(40.0, from), at(40.0, to)];
            let segs = (0..3)
                .map(|i| Segment::line(p[i], p[(i + 1) % 3]))
                .collect();
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            let low = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
            let wedge = extrude(&region, &low, Span::new(mm(0.0), mm(4.0)), &doc)
                .unwrap()
                .body;
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            boolean(&round, &wedge, BooleanOp::Intersect, &mut cx)
                .unwrap()
                .body
        };
        let wall = |b: &Brep| -> FaceId {
            (b.faces().find(|f| matches!(f.surface(), Surface::Cone(_))))
                .unwrap()
                .id()
        };
        let inner = sector(10.0, [-1.0, 0.0]);
        let rim = (inner.edges())
            .find(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => (c.radius().mm() - 10.0).abs() < 1e-9,
                _ => false,
            })
            .unwrap()
            .id();
        let r = 10.0 + 1.9 * reach;
        for (past, joins) in [(0.9, false), (0.5, true)] {
            let turn = past * reach / 10.0;
            for (sides, corner, end) in [
                ([turn, 1.0], turn, 0.0),
                ([-2.0, -1.0 - turn], -1.0 - turn, -1.0),
            ] {
                let outer = sector(r, sides);
                let point = |r: f64, a: f64| Point3::new(r * a.cos(), r * a.sin(), 0.0);
                let near = |b: &Brep, q: Point3| {
                    (b.vertices().find(|v| v.point().distance(q) < 1e-9))
                        .unwrap()
                        .id()
                };
                let (v, u) = (
                    near(&outer, point(r, corner)),
                    near(&inner, point(10.0, end)),
                );
                let of = ((v, wall(&outer)), (rim, wall(&inner)));
                for (ops, side) in [
                    (
                        Operands {
                            a: &outer,
                            b: &inner,
                        },
                        Side::A,
                    ),
                    (
                        Operands {
                            a: &inner,
                            b: &outer,
                        },
                        Side::B,
                    ),
                ] {
                    let got = rests_on_rim(ops, side, of.0, of.1, reach);
                    assert_eq!(got.is_some(), joins, "past {past} {end} {side:?}: {got:?}");
                    let at_end = got.is_none_or(|c| {
                        c.members
                            .iter()
                            .any(|m| matches!(m.on, On::Vertex(x) if x == u))
                    });
                    assert!(at_end, "past {past} {end} {side:?}");
                }
            }
        }
    }
}

/// Row `PF6816`: which crossings of an edge with a rim edge are the touch the edge's own end
/// makes on the rim, against one that is a place of its own.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
mod rim_touch_tests {
    use std::collections::BTreeSet;
    use std::sync::Arc;

    use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, EdgeEnd, Recorded};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made::{Span, extrude, wire};

    use super::{
        PieceTo, absorbed_by_vertex, chord, face_touch_of_vertex, piece_near_edge,
        piece_touches_face, within_edge_crossing,
    };
    use crate::contact::{Contact, Member, On, Touched};
    use crate::geom::{Operands, Side};

    /// Where `g` crosses the rim again, in mm along x from its start on the rim.
    const L: f64 = 5e-4;

    /// Two legs of 5 over a base of 6: from end to end the chord is the base, never above it, from
    /// either end, and below the length of 10; along one leg it is the leg; of a point, nought.
    #[test]
    fn a_chord_is_the_distance_and_never_above_the_length() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [3.0, 4.0, 0.0], [6.0, 0.0, 0.0]];
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let below = |x: f64, d: f64| x <= d && x > d - 1e-12;
        assert!(below(chord(&c, 0.0, 2.0), 6.0) && below(chord(&c, 2.0, 0.0), 6.0));
        assert!(below(chord(&c, 0.0, 1.0), 5.0));
        assert!(chord(&c, 1.5, 1.5).abs() < f64::MIN_POSITIVE);
        let whole = Extent1d::new(0.0, 2.0).unwrap();
        let length = c.length_bracket(whole, 1e-9).unwrap();
        assert!((length.lower - 10.0).abs() < 1e-8 && (length.upper - 10.0).abs() < 1e-8);
    }

    /// The contacts' reach: past the piece's offset from the rim ([`curve`]) of 1.3125e-6.
    const REACH: f64 = 2e-6;

    /// `y <= -|z|` over `-1 <= x <= 1`: its rim on the x axis, both ends far from the origin,
    /// between faces of normals `(0, 1, 1) / sqrt 2` and `(0, 1, -1) / sqrt 2`.
    fn wedge(doc: Document) -> (Brep, [FaceId; 2]) {
        let p = Point2::new;
        let corners = [p(0.0, 0.0), p(-1.0, 1.0), p(-1.0, -1.0)];
        let sides = (0..3).map(|i| Segment::line(corners[i], corners[(i + 1) % 3]));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::new(-1.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0));
        let made = extrude(&region, &frame, span, &doc).unwrap();
        (made.body, [made.faces.walls[0][0], made.faces.walls[0][2]])
    }

    /// `(x, k x (x - L) / L, 0)` for `0 <= x <= 4 L`, its parameter x: on the rim at 0 and at
    /// `L`, there at the angle `atan k`, and at most `k L / 4` off it between.
    fn curve(k: f64) -> (Curve, Extent1d) {
        let end = 4.0 * L;
        let points = vec![
            [0.0; 3],
            [0.5 * end, -0.5 * k * end, 0.0],
            [end, k * end * (end - L) / L, 0.0],
        ];
        let knots = KnotVector::new(2, [[0.0; 3], [end; 3]].concat()).unwrap();
        let net = NurbsCurve::new(knots, points, None).unwrap();
        (
            Curve::Nurbs(Arc::new(net)),
            Extent1d::new(0.0, end).unwrap(),
        )
    }

    /// What the reading makes of the crossing at `L`.
    #[derive(Debug, PartialEq)]
    struct Read {
        /// Whether the edges' own angle there leaves the piece within the crossing's
        /// uncertainty.
        angle: bool,
        /// Whether every other condition holds: the piece against each face, and in reach of
        /// the rim.
        rest: bool,
        /// Whether the crossing is read as the touch of `g`'s start.
        touch: bool,
    }

    fn read(k: f64, wire_first: bool) -> Read {
        let doc = Document::default();
        let (rim_body, faces) = wedge(doc);
        let (gc, gi) = curve(k);
        let wire_body = wire(&gc, gi, &doc).unwrap();
        let (ops, side) = if wire_first {
            let (a, b) = (&wire_body, &rim_body);
            (Operands { a, b }, Side::A)
        } else {
            let (a, b) = (&rim_body, &wire_body);
            (Operands { a, b }, Side::B)
        };
        assert!((ops.a.resolution().approx().mm() - 5e-6).abs() < 1e-18);
        let other = side.other();
        let g = wire_body.edges().next().unwrap();
        let v = g.start().id();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let rim = rim_body
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().y.abs() < 1e-12 && v.point().z.abs() < 1e-12)
            })
            .unwrap();
        let EdgeShape::Curve {
            curve: ec,
            interval: ei,
        } = rim.shape()
        else {
            panic!("a rim with no curve");
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let at = Point3::new(L, 0.0, 0.0);
        let mut on_rim = |p: Point3| Member {
            on: On::Edge {
                edge: rim.id(),
                t: ec
                    .invert_within(p, Some(ei), &mut budget, &stop)
                    .unwrap()
                    .foot()
                    .at,
            },
            point: p,
        };
        let contact = |mine: Member, theirs: Member| Contact {
            members: if wire_first {
                [mine, theirs]
            } else {
                [theirs, mine]
            },
            reach: REACH,
            tangent: false,
            sampled: [None, None],
            banded: false,
            off_end: [false; 2],
            placed_by: None,
            closing: false,
            by_section: false,
        };
        let start = Member {
            on: On::Vertex(v),
            point: origin,
        };
        let crossing = Member {
            on: On::Edge { edge: g.id(), t: L },
            point: at,
        };
        let contacts = [
            contact(start, on_rim(origin)),
            contact(crossing, on_rim(at)),
        ];
        let On::Edge { t: te, .. } = contacts[1].members[usize::from(wire_first)].on else {
            panic!("the crossing's rim member");
        };
        let touched = Touched::of_side(ops, other, &faces);
        let held = BTreeSet::from([(side, v)]);
        let c = &contacts[1];
        let piece = PieceTo {
            side,
            g: g.id(),
            tg: L,
            v,
            tv: 0.0,
        };
        let on_faces = faces.iter().all(|&f| {
            piece_touches_face(
                ops,
                &touched,
                &contacts,
                c,
                piece,
                false,
                f,
                &mut budget,
                &stop,
            )
            .unwrap()
            .is_some()
        });
        let near = piece_near_edge(
            ops,
            other,
            rim.id(),
            (g.id(), &gc),
            (L, 0.0),
            REACH,
            &mut budget,
            &stop,
        )
        .unwrap();
        let touch = face_touch_of_vertex(
            ops,
            &touched,
            &crate::given::Given::NONE,
            &contacts,
            &[],
            &held,
            c,
            &mut budget,
            &stop,
        )
        .unwrap();
        if let Some(t) = &touch {
            let mut both = faces.to_vec();
            both.sort_unstable();
            assert_eq!((t.side, t.edge, t.vertex), (side, g.id(), v));
            assert_eq!((t.end, t.t), (EdgeEnd::Start, L));
            assert_eq!(t.faces, both, "the touch of both the rim's faces");
            // the merge does not make the two places one by itself
            let own = absorbed_by_vertex(
                ops,
                &touched,
                &contacts,
                &[(1, t.clone())],
                &mut budget,
                &stop,
            );
            assert_eq!(own.unwrap(), [false]);
        }
        Read {
            angle: within_edge_crossing(ops, (&gc, L, 0.0), (other, rim.id(), te), REACH),
            rest: on_faces && near,
            touch: touch.is_some(),
        }
    }

    /// A solid on `edge`, `z` from 0 to 1 or, `below`, from -1 to 0, `edge` at `z` 0 between a
    /// flat face and a wall and recorded to `acc`; the ring closes on the left of `edge`.
    /// The edge and its faces.
    fn on_edge(
        edge: &Segment,
        below: bool,
        acc: f64,
        doc: Document,
    ) -> (Brep, EdgeId, Vec<FaceId>) {
        let (s, t) = (edge.start(), edge.end());
        let mut ring = vec![*edge];
        if matches!(edge, Segment::Line { .. }) {
            let d = t - s;
            let apex = Point2::new(s.x + 0.5 * (d.x - d.y), s.y + 0.5 * (d.x + d.y));
            ring.extend([Segment::line(t, apex), Segment::line(apex, s)]);
        } else {
            ring.push(Segment::line(t, s));
        }
        let region = Region::new(ring, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let from = if below { -1.0 } else { 0.0 };
        let span = Span::new(Length::from_mm(from), Length::from_mm(from + 1.0));
        let body = extrude(&region, &frame, span, &doc).unwrap().body;
        let ends = [s, t].map(|p| Point3::new(p.x, p.y, 0.0));
        let mid = edge.point_at(0.5);
        let mid = Point3::new(mid.x, mid.y, 0.0);
        let is_it = |e: &scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let at = curve.point(0.5 * (interval.min() + interval.max()));
            at.distance(mid) < 1e-9
                && ends.iter().all(|&p| {
                    [e.start(), e.end()]
                        .iter()
                        .any(|v| v.point().distance(p) < 1e-9)
                })
        };
        let id = body.edges().find(is_it).unwrap().id();
        let mut d = body.edit();
        d.edge_mut(id).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
            basis: Basis::Measured,
        }));
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let faces: Vec<FaceId> = body.edge(id).unwrap().fins().map(|f| f.face).collect();
        assert_eq!(faces.len(), 2);
        (body, id, faces)
    }

    /// The reading ([`face_touch_of_vertex`]) of the crossing at `at` of `edges`, one of each
    /// operand in that order, each recorded to half of `own`, whose starts are `held` as one
    /// place or not: [`super::VertexTouch::removes`](super::VertexTouch), `None` where it is a
    /// place of its own.
    fn beside_corner(
        edges: [&Segment; 2],
        at: Point2,
        held: bool,
        reach: f64,
        own: f64,
    ) -> Option<bool> {
        let doc = Document::default();
        let (a, ea, fa) = on_edge(edges[0], false, 0.5 * own, doc);
        let (b, eb, fb) = on_edge(edges[1], true, 0.5 * own, doc);
        let ops = Operands { a: &a, b: &b };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let at = Point3::new(at.x, at.y, 0.0);
        let sides = [(Side::A, ea, edges[0]), (Side::B, eb, edges[1])];
        let crossing = sides.map(|(side, edge, _)| {
            let EdgeShape::Curve { curve, interval } = ops.of(side).edge(edge).unwrap().shape()
            else {
                panic!("an edge with no curve");
            };
            let found = curve.invert_within(at, Some(interval), &mut budget, &stop);
            let found = found.unwrap();
            let foot = found.foot();
            assert!(foot.distance < 1e-12, "the crossing is on both edges");
            Member {
                on: On::Edge { edge, t: foot.at },
                point: at,
            }
        });
        let corner = sides.map(|(side, edge, given)| {
            let start = Point3::new(given.start().x, given.start().y, 0.0);
            let e = ops.of(side).edge(edge).unwrap();
            let v = [e.start(), e.end()]
                .into_iter()
                .find(|v| v.point().distance(start) < 1e-9)
                .unwrap();
            Member {
                on: On::Vertex(v.id()),
                point: v.point(),
            }
        });
        let ends = corner.map(|m| match m.on {
            On::Vertex(v) => v,
            _ => panic!("a corner"),
        });
        let contact = |members: [Member; 2]| Contact {
            members,
            reach,
            tangent: false,
            sampled: [None, None],
            banded: false,
            off_end: [false; 2],
            placed_by: None,
            closing: false,
            by_section: false,
        };
        let mut contacts = vec![contact(crossing)];
        if held {
            contacts.push(contact(corner));
        }
        let pairs: Vec<(FaceId, FaceId)> = fa.into_iter().zip(fb).collect();
        let touch = face_touch_of_vertex(
            ops,
            &Touched::of(ops, &pairs),
            &crate::given::Given::NONE,
            &contacts,
            &[],
            &BTreeSet::from([(Side::A, ends[0]), (Side::B, ends[1])]),
            &contacts[0],
            &mut budget,
            &stop,
        )
        .unwrap()?;
        assert_eq!(
            (touch.side, touch.edge, touch.vertex),
            (Side::A, ea, ends[0])
        );
        assert_eq!(touch.at, at);
        Some(touch.removes)
    }

    /// The line of length 1 whose start is `back` before `at`, `angle` radians up from x.
    fn line_through(at: Point2, back: f64, angle: f64) -> Segment {
        let (x, y) = (fmath::cos(angle), fmath::sin(angle));
        let p = |s: f64| Point2::new(at.x + s * x, at.y + s * y);
        Segment::line(p(-back), p(1.0 - back))
    }

    /// Row `PF7301`: two edges leave one corner 20 degrees apart, the second's end `off` beside
    /// the first's, so they cross `off / (2 sin 10)` up from it: `1.01e-5` for `3.5e-6`. That is
    /// the corner's own touch, read either way round, and not within what the operands state, so
    /// it is recorded. It is a place of its own where the corners are not held as one, and where
    /// the crossing is past what two fitted curves can be off (`off` `5.5e-6`).
    #[test]
    fn two_edges_from_one_corner_do_not_meet_again_beside_it() {
        let ten = 10.0_f64.to_radians();
        let asked = |off: f64, held: bool, swapped: bool| {
            let at = Point2::new(0.0, 0.0);
            let back = 0.5 * off / fmath::sin(ten);
            let (g, e) = (line_through(at, back, ten), line_through(at, back, -ten));
            let edges = if swapped { [&e, &g] } else { [&g, &e] };
            beside_corner(edges, at, held, 1e-5, 0.0)
        };
        for swapped in [false, true] {
            assert_eq!(asked(3.5e-6, true, swapped), Some(true), "{swapped}");
            assert_eq!(asked(3.5e-6, false, swapped), None, "{swapped}");
            assert_eq!(asked(5.5e-6, true, swapped), None, "{swapped}");
        }
    }

    /// Two edges cross 20 degrees apart, `1.2e-5` and `1.4e-5` up from starts held as one. The
    /// shorter piece lies within `4.11e-6` of the longer, the longer's start `4.93e-6` off the
    /// shorter. With the operands stating `4.5e-6` between them the pieces are not one within
    /// it, so the removal is recorded, whichever operand each edge is of; stating `5e-6`, they
    /// are, and nothing is removed.
    #[test]
    fn a_removal_beside_a_corner_is_the_same_for_either_operand_order() {
        let at = Point2::new(0.0, 0.0);
        let g = line_through(at, 1.2e-5, 0.0);
        let e = line_through(at, 1.4e-5, 20.0_f64.to_radians());
        for edges in [[&g, &e], [&e, &g]] {
            assert_eq!(beside_corner(edges, at, true, 1e-5, 4.5e-6), Some(true));
            assert_eq!(beside_corner(edges, at, true, 1e-5, 5e-6), Some(false));
        }
    }

    /// The same with an edge that comes back: an arc of radius 1 that runs `3e-4` from its start
    /// to the crossing and on round to `4e-5` short of its start, and a line at 0.01 radians
    /// whose start is `3.3e-4` before the crossing. The line's start is `3.02e-5` off the arc's
    /// piece, and `1.05e-5` off the arc's far end, which is no part of the stretch the two
    /// share. So the removal is recorded where the operands state `2.5e-5`, and where the
    /// contact reaches `2.8e-5` the two do not share the stretch: the faces decide, and the
    /// starts stand `3.3e-6` off each other's walls, more than a quarter of the tolerance.
    #[test]
    fn an_edge_that_comes_back_past_its_corner_says_nothing_of_the_stretch() {
        let round = |a: f64| Point2::new(fmath::sin(a), 1.0 - fmath::cos(a));
        let turn = core::f64::consts::TAU - 4e-5;
        let arc = Segment::arc(
            Point2::new(0.0, 1.0),
            round(0.0),
            round(turn),
            Sense::Forward,
        );
        let at = round(3e-4);
        let line = line_through(at, 3.3e-4, 0.01);
        for edges in [[&arc, &line], [&line, &arc]] {
            assert_eq!(beside_corner(edges, at, true, 4e-5, 2.5e-5), Some(true));
            assert_eq!(beside_corner(edges, at, true, 4e-5, 3.1e-5), Some(false));
            assert_eq!(beside_corner(edges, at, true, 2.8e-5, 1e-5), None);
        }
    }

    /// Two crossings of one edge with a rim, `5e-4` apart and `1.3e-6` off the rim between.
    /// At `k` 0.0105 the piece times the sine of the edges' angle is `5.25e-6`, past the
    /// approximation tolerance of `5e-6`: the second crossing is a place of its own, and is
    /// kept. Only that angle says so. Each face sees `1 / sqrt 2` of the sine, `3.7e-6`, so
    /// both faces and the rim's reach read the crossing as the vertex's touch. At `k` 0.0095
    /// the product is `4.75e-6`, within what a crossing at that angle can be off, and it is
    /// the touch.
    #[test]
    fn a_second_crossing_past_the_rims_own_angle_bound_is_kept() {
        for wire_first in [true, false] {
            let kept = Read {
                angle: false,
                rest: true,
                touch: false,
            };
            assert_eq!(read(0.0105, wire_first), kept, "wire first {wire_first}");
            let touch = Read {
                angle: true,
                rest: true,
                touch: true,
            };
            assert_eq!(read(0.0095, wire_first), touch, "wire first {wire_first}");
        }
    }

    /// PF11658: a merged point keeps which edge crosses which face. A crossing by one edge and a touch by
    /// another through one corner say so of the one alone, whichever was found first and whichever side
    /// they are of; an edge of the crossed side at the point leaves none.
    #[test]
    fn a_point_keeps_which_edge_crosses_the_face_it_is_inside_of() {
        use super::{Inside, crossed_inside};

        let (face, rim) = (FaceId::from_raw(7), EdgeId::from_raw(9));
        let [through, along] = [EdgeId::from_raw(3), EdgeId::from_raw(4)];
        let member = |on: On| Member {
            on,
            point: Point3::ORIGIN,
        };
        let net = member(On::Face {
            face,
            uv: Point2::new(0.5, 0.5),
        });
        let of = |edge: EdgeId| member(On::Edge { edge, t: 0.5 });
        let corner = member(On::Vertex(scx_brep::VertexId::from_raw(1)));
        for side in Side::BOTH {
            let meets = |mine: Member, tangent: bool| Contact::of(side, net, mine, 1e-5, tangent);
            let crossing = Inside {
                side,
                face,
                edge: through,
            };
            let rows = [
                (vec![meets(of(through), false)], vec![crossing]),
                (vec![meets(of(along), true)], vec![]),
                (vec![meets(corner, false)], vec![]),
                (
                    vec![meets(of(through), false), meets(of(along), true)],
                    vec![crossing],
                ),
                (
                    vec![
                        meets(corner, false),
                        meets(of(along), true),
                        meets(of(through), false),
                    ],
                    vec![crossing],
                ),
            ];
            for (contacts, want) in rows {
                for turned in [false, true] {
                    let mut contacts = contacts.clone();
                    if turned {
                        contacts.reverse();
                    }
                    for (theirs, want) in [(vec![net], want.clone()), (vec![of(rim), net], vec![])]
                    {
                        let mine = [corner];
                        let on = match side {
                            Side::A => [&theirs[..], &mine[..]],
                            Side::B => [&mine[..], &theirs[..]],
                        };
                        assert_eq!(crossed_inside(on, &contacts.iter()), want, "{contacts:?}");
                    }
                }
            }
        }
    }

    /// The merge of two edges in the plane `z` 0, one of each operand, with one contact at each
    /// of `at`: both members at the edges' feet of that place, the reach `1e-5`.
    fn merged_at(
        edges: [&Segment; 2],
        at: &[Point2],
    ) -> Result<Vec<super::Point>, crate::error::BooleanError> {
        let doc = Document::default();
        let (a, ea, fa) = on_edge(edges[0], false, 0.0, doc);
        let (b, eb, fb) = on_edge(edges[1], true, 0.0, doc);
        let ops = Operands { a: &a, b: &b };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let contacts: Vec<Contact> = at
            .iter()
            .map(|p| {
                let members = [(&a, ea), (&b, eb)].map(|(body, edge)| {
                    let EdgeShape::Curve { curve, interval } = body.edge(edge).unwrap().shape()
                    else {
                        panic!("an edge with no curve");
                    };
                    let p = Point3::new(p.x, p.y, 0.0);
                    let inv = curve.invert_within(p, Some(interval), &mut budget, &stop);
                    let t = inv.unwrap().foot().at;
                    Member {
                        on: On::Edge { edge, t },
                        point: curve.point(t),
                    }
                });
                assert!(members[0].point.distance(members[1].point) <= 1e-5);
                Contact {
                    members,
                    reach: 1e-5,
                    tangent: false,
                    sampled: [None, None],
                    banded: false,
                    off_end: [false; 2],
                    placed_by: None,
                    closing: false,
                    by_section: false,
                }
            })
            .collect();
        let pairs: Vec<(FaceId, FaceId)> = fa.into_iter().zip(fb).collect();
        let touched = Touched::of(ops, &pairs);
        super::merge(ops, &touched, &contacts, &mut budget, &stop).map(|m| m.points)
    }

    /// Contacts every `9e-6` along `x` from `-n` to `n` steps about `(0.5, 0.2)`: a chain, each
    /// within the reach of the next.
    fn chain(n: i32) -> Vec<Point2> {
        (-n..=n)
            .map(|i| Point2::new(0.5 + 9e-6 * f64::from(i), 0.2))
            .collect()
    }

    /// A line through `(0.5, 0.2)` at `angle` to `x`, from `back` before it to 0.4 after.
    fn through(angle: f64, back: f64) -> Segment {
        let (s, c) = fmath::sin_cos(angle);
        let at = |d: f64| Point2::new(0.5 + d * c, 0.2 + d * s);
        Segment::line(at(-back), at(0.4))
    }

    fn is_spread(r: &Result<Vec<super::Point>, crate::error::BooleanError>) -> bool {
        use crate::error::{BooleanError, BooleanRefusal};
        matches!(
            r,
            Err(BooleanError::Refused(
                BooleanRefusal::SpreadPastCoincidence { .. }
            ))
        )
    }

    /// PF8437's slits: two edges crossing at 0.24 radians, met by a chain of contacts `2.7e-5` to
    /// each side, `6.5e-6` apart at its ends. One crossing, one point, and it states how far
    /// the contacts stand from it. At 0.002 radians a chain of `4.5e-5` to each side is one
    /// crossing too, and states `4.5e-5`: the contacts' own spread, not the capture distance.
    #[test]
    fn a_chain_of_contacts_along_one_crossing_is_one_point() {
        for (angle, n) in [(0.24, 3), (0.002, 5)] {
            let (e, g) = (through(0.5 * angle, 0.4), through(-0.5 * angle, 0.4));
            for edges in [[&e, &g], [&g, &e]] {
                let points = merged_at(edges, &chain(n)).unwrap();
                assert_eq!(points.len(), 1, "{points:?}");
                let p = &points[0];
                let at = Point3::new(0.5, 0.2, 0.0);
                assert!(p.at.distance(at) < 1e-11, "{angle}: {p:?}");
                // The foot of a place on either line is `cos` of the half angle along it.
                let want = 9e-6 * f64::from(n) * fmath::cos(0.5 * angle);
                assert!((p.gap - want).abs() < 1e-10, "{angle}: {p:?}");
                assert_eq!(p.on.each_ref().map(Vec::len), [1, 1]);
            }
        }
    }

    /// The vertex may hold no other: its ball is `2.7e-5` and the reach of `1e-5`. An edge that
    /// starts `3.6e-5` before the crossing keeps the refusal; one that starts `3.8e-5` before
    /// it does not.
    #[test]
    fn a_wide_crossing_holds_no_vertex_beside_it() {
        let g = through(-0.12, 0.4);
        // From `9e-6` before the crossing: no contact stands within the reach of the start.
        let met: Vec<Point2> = chain(3).into_iter().filter(|p| p.x > 0.5 - 1e-5).collect();
        for (back, held) in [(3.6e-5, true), (3.8e-5, false)] {
            let e = through(0.12, back);
            for edges in [[&e, &g], [&g, &e]] {
                let points = merged_at(edges, &met);
                assert_eq!(is_spread(&points), held, "{back}: {points:?}");
                assert!(held || points.unwrap().len() == 1, "{back}");
            }
        }
    }

    /// A line `4.5e-6` under the top of an arc of radius 1 crosses it twice, `6e-3` apart, and the
    /// two stay within the reach all the way: a chain over the top is no one crossing. Nor is
    /// one beside a crossing (from `9e-6` to `4.5e-5` past it): the edges don't cross in it.
    #[test]
    fn a_chain_that_is_not_one_crossing_is_refused_as_before() {
        let round = |a: f64| Point2::new(0.5 + fmath::sin(a), fmath::cos(a) - 0.8);
        let arc = Segment::arc(
            Point2::new(0.5, -0.8),
            round(-0.2),
            round(0.2),
            Sense::Reversed,
        );
        let y = 0.2 - 4.5e-6;
        let line = Segment::line(Point2::new(0.3, y), Point2::new(0.7, y));
        assert!(is_spread(&merged_at([&arc, &line], &chain(3))));
        assert!(is_spread(&merged_at([&line, &arc], &chain(3))));
        let (e, g) = (through(0.05, 0.4), through(-0.05, 0.4));
        let past: Vec<Point2> = chain(5).into_iter().filter(|p| p.x > 0.5 + 1e-6).collect();
        assert!(is_spread(&merged_at([&e, &g], &past)));
    }
}
