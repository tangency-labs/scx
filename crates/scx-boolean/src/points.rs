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
//!    points; its gap is the largest distance from a member's own point to it.
//! 4. A point whose contacts' places (vertex, else midpoint; tangent hits left out) spread
//!    farther apart than twice the largest reach among them is [`BooleanRefusal::SpreadPastCoincidence`]: chained contacts are
//!    not one place past that (clause (f) of Brett's 12-10 sub-resolution ruling, PF2789).
//!
//! The vertex clearance of one operand is checked only where the other operand meets it:
//! two close vertices nothing meets cannot change the result.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Intersection;
use scx_surface::{Closed, Surface};

use crate::contact::{Contact, Member, On, Touched, pair_accuracy};
use scx_num::budget::{Budget, Stop};

use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::{Operands, Side, recorded, surface_foot};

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
}

/// A union-find over contact indices; the root of a set is its lowest index.
struct Sets(Vec<usize>);

impl Sets {
    fn find(&mut self, mut i: usize) -> usize {
        while let Some(&p) = self.0.get(i) {
            if p == i {
                break;
            }
            let gp = self.0.get(p).copied().unwrap_or(p);
            if let Some(slot) = self.0.get_mut(i) {
                *slot = gp;
            }
            i = p;
        }
        i
    }

    fn join(&mut self, i: usize, j: usize) {
        let (ri, rj) = (self.find(i), self.find(j));
        let (lo, hi) = (ri.min(rj), ri.max(rj));
        if let Some(slot) = self.0.get_mut(hi) {
            *slot = lo;
        }
    }
}

/// The components of `contacts`, each a list of contact indices in order, the components
/// in order of their lowest index.
fn components(
    ops: Operands<'_>,
    contacts: &[Contact],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<usize>>, BooleanError> {
    let mut sets = Sets((0..contacts.len()).collect());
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
                    Some(&j) => sets.join(i, j),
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
            if pi.distance(*pj) <= ci.reach.max(cj.reach) {
                sets.join(i, j);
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
                && sets.find(i) != sets.find(j)
                && one_touch(ops, contacts, c, d, budget, stop)?
            {
                sets.join(i, j);
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..contacts.len() {
        groups.entry(sets.find(i)).or_default().push(i);
    }
    Ok(groups.into_values().collect())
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
/// edges crossing at the vertex are not one touch even where the piece stays in reach: there
/// `c` is a tangency of its own along the piece (PF983's 4.003 ledge round, whose arc runs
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
        if at_end == AtEnd::Apart {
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
        if piece_near(gc, (tg, tv), reach, &near, budget).map_err(|x| match x {
            PieceError::Boolean(b) => b,
            PieceError::Curve(x) => curve_error(x, g, other),
        })? {
            return Ok(true);
        }
    }
    Ok(false)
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
enum PieceError {
    Boolean(BooleanError),
    Curve(CurveError),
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
fn piece_near(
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
fn as_vertex(ops: Operands<'_>, side: Side, c: &Contact) -> Option<VertexId> {
    let (end, far) = own_end(ops, side, c)?;
    if far > 0.0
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
fn own_end<'b>(ops: Operands<'b>, side: Side, c: &Contact) -> Option<(scx_brep::Vertex<'b>, f64)> {
    let m = member(c, side);
    match m.on {
        On::Vertex(v) => Some((ops.of(side).vertex(v)?, 0.0)),
        On::Edge { edge, .. } => {
            let end = end_near(ops, side, edge, m.point)?;
            Some((end, m.point.distance(end.point())))
        }
        On::Face { .. } => None,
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
    let mut todo = components(ops, contacts, budget, stop)?;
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
) -> Result<Vec<Point>, BooleanError> {
    let mut drafts = Vec::new();
    for group in split_chains(ops, touched, contacts, budget, stop)? {
        let of = || group.iter().filter_map(|&i| contacts.get(i));
        spread(ops, &group, contacts)?;
        let tangent = of().any(|c| c.tangent);
        let on = [
            normalise(ops, touched, Side::A, of()),
            normalise(ops, touched, Side::B, of()),
        ];
        drafts.push((on, tangent));
    }
    // The order of the points does not depend on the order contacts were found in.
    let mut points: Vec<(Point, [Vec<Member>; 2])> = drafts
        .into_iter()
        .map(|(on, tangent)| {
            let all: Vec<Point3> = on.iter().flatten().map(|m| m.point).collect();
            let mean = mean(&all);
            let point = Point {
                at: mean,
                anchor: None,
                gap: 0.0,
                on: [
                    on[0].iter().map(|m| m.on).collect(),
                    on[1].iter().map(|m| m.on).collect(),
                ],
                tangent,
            };
            (point, on)
        })
        .collect();
    points.sort_by(|(p, _), (q, _)| order(p, q));
    let mut out = Vec::with_capacity(points.len());
    for (mut point, [ma, mb]) in points {
        let va = vertices_of(ops, Side::A, &ma)?.first().copied();
        let vb = vertices_of(ops, Side::B, &mb)?.first().copied();
        let anchor = va
            .map(|v| (Side::A, v))
            .or_else(|| vb.map(|v| (Side::B, v)));
        if let Some((side, v)) = anchor
            && let Some(vx) = ops.of(side).vertex(v)
        {
            point.at = vx.point();
        }
        point.anchor = anchor;
        point.gap = ma
            .iter()
            .chain(&mb)
            .map(|m| m.point.distance(point.at))
            .fold(0.0, f64::max);
        out.push(point);
    }
    Ok(out)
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
    let (mut lo, mut hi) = (
        Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for &(p, _) in &places {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    if places.len() < 2 || lo.distance(hi) <= cap {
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
        if !matches!((sa, sb), (Surface::Plane(_), Surface::Plane(_))) {
            continue;
        }
        let (Some(ua), Some(ub)) = (face_a.uv_box(), face_b.uv_box()) else {
            continue;
        };
        // Stage 4's accuracies and closed form for the pair (PF2329 S3: a rim record
        // counts where the faces meet, `pair_accuracy`).
        let [acc_a, acc_b] = pair_accuracy(ops, [(face_a, pa), (face_b, pb)], budget, stop)?;
        if let Closed::Solved(Intersection::Coincident(_)) =
            ops.closed_form([sa, sb], [&ua, &ub], acc_a, acc_b)?
        {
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
    Ok(out)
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
}
