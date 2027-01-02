// Written for solidcorex. Apache-2.0.
//! A law of several pieces, or one asked along a tangent chain of edges, is blended on its
//! edges placed and cut at its breaks (row `PT200`; the pin's `fillet_variable` with a
//! knotted law, `blend_law_corners`, and its law along a tangent chain, `chain_of_radii`,
//! #19147).
//!
//! Each piece of an [`EdgeLaw`] is one polynomial, which the definition's
//! [`scx_surface::blend::Law`] holds, and a span's series never crosses a break. So before
//! the blend, the ask's edges are walked as one open chain from the law's `from`, each edge
//! given its share of the law, and each cut at every break inside its share
//! ([`scx_brep::Draft::split_edge`]). The pieces stay in the one ask (one chain, so each
//! break's vertex, with only the two pieces at it, is a plain join), and the law is
//! [`EdgeLaw::placed`] on every edge and piece, so each reads its own part of the law. A
//! trace step lands on the break, as the pin's does on a law corner (pin #22016,
//! `landed_on_through_point`): the join's limit is the vertex.
//!
//! An edge's share is its length over the chain's (row `PF5833`), so the law runs evenly along
//! the whole chain: a break falls at one place and the radius changes at one rate per
//! millimetre across a joint, however the edges' curves are parametrised. The pin's share
//! (#19147) is the parameter interval stretched so the speeds agree where two edges meet:
//! the same for lines and arcs, but on another curve it moves with the curve's parameter.
//!
//! The pin cuts its round only at the law's corners and marches a smooth knot through; here
//! every break is cut, smooth or not (a span's series may not cross a polynomial break), so a
//! smooth knot leaves an edge between two faces of the round that meet tangent there.
//!
//! [`LawRound::CrossSection`]'s sections are the ball's great circles, the same either side
//! of a break, so the pieces' faces meet on one section. [`LawRound::RollingBall`]'s touch
//! circles differ either side of a corner (the slope changes): the pieces end on them, and the
//! corner ball's zone (where its circles lie apart) or the pieces' crossing (where they run
//! past each other) joins them ([`crate::law_corner`]).
//!
//! A touch circle also differs where the edge's own curvature jumps, inside one edge (a spline
//! that runs straight and then bends, as [`crate::law_corner`]'s line into an arc): the ball's
//! centre goes on at another speed, so the radius changes at another rate along its way. The
//! edge is cut there too ([`bends`], row `PF6966`), and the pieces meet as at the law's corners.
//!
//! Asks with no law of several pieces or edges, or on such an edge, cost one scan of the asks
//! and of their edges' curves and nothing else.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, LawUnmapped};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, SplitError, VertexId};
use scx_curve::proximity::Overlap;
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{
    ArcLengthMap, BlendError, LAW_RUN_ON, LawRound, Measure, Section, Unmapped, linear,
};

use crate::corner::{CornerEvent, SetbackWhy, reflex_at};
use crate::error::{PlanError, TraceError};
use crate::flat_corner::two_faces;
use crate::geom::{BlendFace, FaceEnd, FaceRail};
use crate::plan::{CornerKind, EndKind, Plan};
use crate::pole_fault::unfinished;
use crate::runout::{leaving, outward};
use crate::size::Lengthwise;
use crate::{BlendAsk, Chamfer, InsertError, Size, SizeError};

/// The body with the asked law edges cut at their laws' breaks.
pub(crate) struct Cut {
    /// The cut body.
    pub body: Brep,
    /// What the cut changed.
    pub changes: Changes,
    /// The asks on the cut body: each law edge's pieces in its place, the law placed.
    pub asks: Vec<BlendAsk>,
    /// Each piece of a cut edge to the asked edge it is part of.
    pub back: BTreeMap<EdgeId, EdgeId>,
    /// Whether a law runs along an edge through its sampled arc-length map, or an edge's share
    /// of a chain rests on such a map or on the estimate of a length that has none (row
    /// `PF5833`): the blend built owes [`scx_num::cert::Owed::LawArcLength`].
    pub mapped: bool,
    /// The asked edges a law runs on in their own parameter because no map of their length
    /// could be made, with why.
    pub not_mapped: Vec<(EdgeId, LawUnmapped)>,
}

/// A knot inside an edge where its curve is not smooth to the second order.
#[derive(Debug, Clone, Copy)]
struct Bend {
    /// The parameter.
    t: f64,
    /// How far the unit tangent turns there (its chord).
    turn: f64,
    /// How far the curvature jumps there.
    jump: f64,
}

/// The [`Bend`]s of `edge` where the curvature jumps: a NURBS curve's knots that leave it no
/// second derivative. Empty for every other curve.
fn bends(body: &Brep, edge: EdgeId) -> Vec<Bend> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(edge).map(scx_brep::Edge::shape)
    else {
        return Vec::new();
    };
    let Curve::Nurbs(n) = curve else {
        return Vec::new();
    };
    let knots = n.knot_vector();
    // the unit tangent and the curvature on one side
    let read = |t: f64, side: Approach| {
        let [d1, d2] = curve.jet::<2>(t, side).d;
        let speed2 = d1.dot(d1);
        (
            d1 * (1.0 / d1.length()),
            (d2 - d1 * (d1.dot(d2) / speed2)) * (1.0 / speed2),
        )
    };
    (knots.breakpoints())
        .filter(|&(t, times)| {
            times + 1 >= knots.degree() && interval.min() < t && t < interval.max()
        })
        .map(|(t, _)| {
            let (below, above) = (read(t, Approach::Below), read(t, Approach::Above));
            Bend {
                t,
                turn: (above.0 - below.0).length(),
                jump: (above.1 - below.1).length(),
            }
        })
        .filter(|b| b.jump > 0.0)
        .collect()
}

/// Whether the touch circle of `law`'s ball on `edge` turns at the bend `at` by enough to part
/// the round there: `r` the radius and `r'` its rate along the edge, the centre stands about `r`
/// off the edge, so its speed jumps by `r jump`, its direction against the feet by `r' r jump` and
/// the circle's middle by `r` times that. The estimate is out by what the faces' angle and the
/// edge's bend make of it, so a sixteenth of the accuracy `tol` is asked: a cut too many meets
/// in one circle, and one too few is still read by [`scx_surface::blend::Blend::balls_fold`],
/// which refuses it.
///
/// Not where the tangent itself turns by enough to move the ball, `r turn` past `tol`: the two
/// sides then have two balls and no corner ball to share.
///
/// `law` is placed on `edge` with the piece that holds the bend.
fn parts(law: &crate::EdgeLaw, body: &Brep, edge: EdgeId, at: Bend, tol: f64) -> bool {
    let read = || -> Option<[f64; 2]> {
        let g = body.edge(edge)?;
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            return None;
        };
        // over a stretch beside the bend, inside its piece of the law
        let past = at.t + 1e-10 * interval.length();
        let on = law.on(edge, curve, [at.t, past], g.ends()).ok()?;
        // both read from above, so their quotient is the rate along the length on either side
        let speed = curve.jet::<1>(at.t, Approach::Above).d[0].length();
        let r = on.at(at.t);
        Some([r * r * (on.rate(at.t) / speed).abs() * at.jump, r * at.turn])
    };
    read().is_some_and(|[by, moved]| by > tol / 16.0 && moved <= tol)
}

/// A place an edge is cut at: its parameter, and the law's pieces that hold the edge above it
/// and below it (one piece at a [`Bend`], two at a break).
#[derive(Debug, Clone, Copy)]
struct Place {
    t: f64,
    above: usize,
    below: usize,
}

/// [`Cut`] of `body` for `asks`; `None` where no ask's law has more than one piece or edge, nor
/// varies on an edge that is no line or circle (its arc-length map is then made here, once, and
/// placed; row `PF5833`). An edge whose curvature jumps is cut there too, where a rolling ball's
/// touch circle jumps with it ([`bends`]).
///
/// # Errors
///
/// [`InsertError::Plan`] with a [`SizeError`] for a law whose `from` is not an end of its
/// chain ([`SizeError::LawNotOnEdge`]), edges that are not one open chain from there
/// ([`SizeError::LawChain`]), or an edge that does not cut
/// ([`SizeError::LawBreaks`]); [`InsertError::Full`] and [`InsertError::Finish`] for the
/// draft.
pub(crate) fn cut(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    let curved = |e: &EdgeId| {
        body.edge(*e).is_some_and(|g| {
            matches!(g.shape(), EdgeShape::Curve { curve, .. }
                if !matches!(curve, Curve::Line(_) | Curve::Circle(_)))
        })
    };
    let placed = |a: &BlendAsk| {
        matches!(&a.size, Size::Law(l) if l.pieces() > 1
            || a.edges.len() > 1
            || (l.constant().is_none() && a.edges.iter().any(curved)))
    };
    if !asks.iter().any(placed) {
        return Ok(None);
    }
    let refuse = |ask: usize, edge: EdgeId, cause: SizeError| {
        InsertError::Plan(PlanError::Trace {
            ask,
            cause: TraceError::Size { edge, cause },
        })
    };
    let tol = cx.doc.resolution().approx().mm();
    let mut draft = body.clone().into_draft();
    let mut out = asks.to_vec();
    let mut back = BTreeMap::new();
    let (mut mapped, mut not_mapped) = (false, Vec::new());
    let mut budget = cx.budget();
    let stop = cx.stop;
    for (i, ask) in out.iter_mut().enumerate() {
        let Size::Law(law) = &ask.size else {
            continue;
        };
        if !placed(ask) {
            continue;
        }
        if ask.edges.is_empty() {
            continue;
        }
        let mut pay = || {
            stop.check()?;
            budget.charge(1)?;
            Ok::<(), InsertError>(())
        };
        // a constant law reads the same whatever its shares
        let measured = law.constant().is_none();
        let links = chain(body, &ask.edges, law.from(), measured, &mut pay)?
            .map_err(|(e, c)| refuse(i, e, c))?;
        // the shares rest on the sampled lengths too, whatever each edge's own part reads
        // (an edge with no map takes the middle of a bracket of its length: an estimate that
        // moves every other edge's part of the law)
        mapped |= links.len() > 1 && links.iter().any(|l| l.made.is_ok() || l.unsure > 0.0);
        let total: f64 = links.iter().map(|l| l.share).sum();
        // how far a joint's place in the law may lie from where the shares put it
        let unsure = links.iter().map(|l| l.unsure).sum::<f64>() / total;
        let mut placed_law = crate::EdgeLaw::clone(law);
        let mut pieces = Vec::with_capacity(links.len() + law.pieces());
        let mut run = 0.0;
        for (n, link) in links.iter().enumerate() {
            let e = link.edge;
            let s0 = run / total;
            run += link.share;
            // the chain's far end is 1 exactly
            let s1 = if n + 1 == links.len() {
                1.0
            } else {
                run / total
            };
            let Some((tf, length)) = place(link.ends, s0, s1) else {
                return Err(refuse(i, e, SizeError::LawChain { edge: e }));
            };
            // the original edge's arc-length map (row PF5833), made once on its whole
            // interval: its breaks are cut where the law's parameter `tf + b length`, read as
            // a fraction of the edge's length, falls (the map's inverse), and every piece
            // keeps the map, so the law reads on across a smooth break as on the uncut edge
            let [lo, hi] = [
                link.ends[0].min(link.ends[1]),
                link.ends[0].max(link.ends[1]),
            ];
            // decided on this edge's share of the whole law, before any cut
            let made = law
                .lengthwise(e, link.made.clone(), [s0, s1])
                .map_err(|c| refuse(i, e, c))?;
            if let Lengthwise::NotMade(why) = made {
                not_mapped.push((e, why));
            }
            let map = made.map();
            mapped |= map.is_some();
            let breaks = || refuse(i, e, SizeError::LawBreaks { edge: e });
            let Some((first, inner)) = inner_breaks(law, [s0, s1], unsure) else {
                return Err(breaks());
            };
            let up = length > 0.0;
            // each break's parameter, with the pieces either side of it: the one starting there
            // lies above it where the law runs up the parameter, below it where it runs down
            let mut at: Vec<Place> = inner
                .clone()
                .map(|j| {
                    let u = tf + law.breaks().get(j).copied().unwrap_or(f64::NAN) * length;
                    let t = map.as_ref().map_or(u, |m| m.inverse(u));
                    let (above, below) = if up { (j, j - 1) } else { (j - 1, j) };
                    Place { t, above, below }
                })
                .collect();
            if !apart(body, e, [lo, hi], &at) {
                return Err(breaks());
            }
            // the ball's round with a section of its own circle: the others' sections do not
            // turn with the centre's way
            if law.round() == LawRound::RollingBall && ask.section == Section::Circle {
                for bend in bends(body, e) {
                    let u = map.as_ref().map_or(bend.t, |m| m.map(bend.t));
                    let past =
                        |&j: &usize| (law.breaks().get(j)).is_some_and(|&b| b <= (u - tf) / length);
                    let j = first + inner.clone().filter(past).count();
                    let whole = [tf, tf + length];
                    let here = crate::EdgeLaw::clone(law).placed_along(e, whole, map.clone(), j);
                    if !parts(&here, body, e, bend, tol) {
                        continue;
                    }
                    at.push(Place {
                        t: bend.t,
                        above: j,
                        below: j,
                    });
                    // on a break or an end of the edge already
                    if !apart(body, e, [lo, hi], &at) {
                        at.pop();
                    }
                }
            }
            // cut from the top of the parameter down: `e` keeps the bottom each time
            at.sort_by(|a, b| b.t.total_cmp(&a.t));
            let mut cut = Vec::with_capacity(at.len() + 1);
            for p in &at {
                let (_, new) = draft.split_edge(e, p.t).map_err(|c| match c {
                    SplitError::Full(_) => InsertError::Full,
                    _ => breaks(),
                })?;
                back.insert(new, e);
                cut.push((new, p.above));
            }
            cut.push((e, at.last().map_or(first, |p| p.below)));
            for &(piece, j) in &cut {
                placed_law = placed_law.placed_along(piece, [tf, tf + length], map.clone(), j);
            }
            pieces.push(e);
            pieces.extend(cut.iter().map(|c| c.0).filter(|&x| x != e));
        }
        ask.size = Size::law(placed_law);
        ask.edges = pieces;
    }
    cx.scratch.note_charged(budget.uncounted());
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))?;
    Ok(Some(Cut {
        body,
        changes,
        asks: out,
        back,
        mapped,
        not_mapped,
    }))
}

/// The pin's refusal of a radius law on an edge closed on itself that ends at another radius
/// than it starts at (`FilletSession::refuse_law_ends_apart` over
/// `blend_refusal::law_ends_apart`, before the edges are prepared). The edge's two ends are one
/// vertex, so the round ends there twice, with a ball of the law's radius at the edge's start
/// and one of its radius at the end; the closed round meets itself in one section only where
/// the two balls are one within the body's intersection tolerance
/// ([`scx_num::units::Resolution::xsect`], the pin's `xsect_tol_3d_of_brep`).
///
/// The balls are compared by a lower bound on how far apart their centres stand: both touch
/// the same face at the vertex, each centre its own radius off it, and a point's distance to a
/// face changes no faster than the point moves, so the centres stand at least `|r0 - r1|`
/// apart whatever the angle between the faces. The bound is shrunk by the rounding of the two
/// radii and their difference, sixteen `eps` of the larger (the pin's), so a law whose balls
/// are one is never refused. A law the edge's map does not take, or whose radii are not finite,
/// is left to the trace's own refusals; so is a chord-width law (the pin's laws are radii).
///
/// # Errors
///
/// [`SizeError::LawEndsApart`] in [`TraceError::Size`], naming the first such edge.
pub(crate) fn ends_apart(body: &Brep, asks: &[BlendAsk]) -> Result<(), InsertError> {
    let tolerance = body.resolution().xsect().mm();
    for (i, a) in asks.iter().enumerate() {
        let Size::Law(law) = &a.size else { continue };
        if law.measure() != Measure::Radius {
            continue;
        }
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else { continue };
            let ends = edge.ends();
            if ends[0] != ends[1] {
                continue;
            }
            let Ok((curve, [ta, tb])) = crate::chain::curve_of(body, e) else {
                continue;
            };
            let Ok(on) = law.on(e, curve, [ta, tb], ends) else {
                continue;
            };
            let (start, end) = (on.at(ta), on.at(tb));
            if !(start.is_finite() && end.is_finite()) {
                continue;
            }
            let rounding = 16.0 * f64::EPSILON * start.abs().max(end.abs());
            if (start - end).abs() - rounding >= tolerance {
                return Err(InsertError::Plan(PlanError::Trace {
                    ask: i,
                    cause: TraceError::Size {
                        edge: e,
                        cause: SizeError::LawEndsApart {
                            edge: e,
                            start,
                            end,
                            tolerance,
                        },
                    },
                }));
            }
        }
    }
    Ok(())
}

/// Where a law runs to zero at an end of its chain, the round has no width at the vertex
/// there and its rails meet on it. That is built where every other asked edge at the vertex
/// runs to zero there too: a round of some width beside one of none is not. Decided before
/// any trace runs.
///
/// # Errors
///
/// [`SizeError::LawNotPositive`], naming the law's edge: at a vertex shared with a round of
/// some width other than a turn (row `PF712`, whose mitre [`crate::law_turn`] takes), on a
/// closed chain (its ends are one vertex), and under a [`Section::Smooth`]
/// (its control points are read over the wedge of its size, which is not one at no width).
/// [`TraceError::Blend`] for a curved rolling-ball law of another section, and [`InsertError::ViaSetback`] for
/// two rounds whose rails cross at once from the vertex (the rest is [`apart_at_zeros`]'s).
pub(crate) fn zero_ends(body: &Brep, asks: &[BlendAsk]) -> Result<(), InsertError> {
    let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
    // the chains' vertices where a law is zero, each with its ask and its edge there
    let mut zeros: Vec<(usize, EdgeId, VertexId)> = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let Size::Law(law) = &a.size else { continue };
        let Some(&first) = a.edges.first().filter(|_| law.zero_end()) else {
            continue;
        };
        if matches!(a.section, Section::Smooth { .. }) {
            return Err(not_positive(i, first));
        }
        // a curved rolling-ball law is the net of its touch circles (row PF1092), with a
        // circle or a chord section only
        if law.round() == LawRound::RollingBall
            && !matches!(a.section, Section::Circle | Section::Chord)
            && (0..law.pieces()).any(|j| !linear(law.values(j)))
        {
            return Err(InsertError::Plan(PlanError::Trace {
                ask: i,
                cause: TraceError::Blend {
                    cause: BlendError::RollingBallLaw,
                },
            }));
        }
        let at: Vec<(EdgeId, VertexId)> = a
            .edges
            .iter()
            .flat_map(|&e| ends(e).into_iter().flatten().map(move |v| (e, v)))
            .collect();
        let known = zeros.len();
        for &(e, v) in &at {
            let open = at.iter().filter(|(_, w)| *w == v).count() == 1;
            if open && law.zero_at_end(v == law.from()) {
                zeros.push((i, e, v));
            }
        }
        let asked = [true, false].into_iter().filter(|&k| law.zero_at_end(k));
        if zeros.len() - known != asked.count() {
            return Err(not_positive(i, first));
        }
    }
    for &(i, edge, v) in &zeros {
        let beside = asks.iter().enumerate().any(|(j, a)| {
            a.edges
                .iter()
                .any(|&e| ends(e).is_some_and(|x| x.contains(&v)) && !zeros.contains(&(j, e, v)))
        });
        // a turn (row PF712): the vertex's third edge stays sharp, and the corner's route
        // (`law_turn`) mitres the zero round with the other, or refuses it typed
        if beside && !turn_at(body, asks, v) {
            return Err(not_positive(i, edge));
        }
    }
    for (k, &(i, e, v)) in zeros.iter().enumerate() {
        let rest = zeros.iter().skip(k + 1).filter(|z| z.2 == v);
        for &(j, g, _) in rest {
            if let (Some(a), Some(b)) = (asks.get(i), asks.get(j))
                && cross_at(body, v, [(a, e), (b, g)]) == Some(true)
            {
                return Err(not_apart(v));
            }
        }
    }
    Ok(())
}

/// A wall, the way a foot leaves the vertex on it, and whether the wall is a bore's ([`closing_feet`]).
type Foot = (FaceId, Vec3, bool);

/// The wall along which two equal chamfers of held distances, on edges `e` and `g` that end at `v`,
/// run into each other, where the walls of each edge turn tangent there (rows `PF7293`, `PF8082`).
///
/// **Why they meet.** The walls are cylinders of one radius that bend away from the wedge and
/// touch at `v`, so their axes cross and one plane, the common tangent plane at `v`, touches
/// each along its own ruling through `v`. The edge lies in a plane the two walls mirror each
/// other in, so the chord between two feet at equal distances is square to that plane. At `v`
/// the section leaves along the tangent plane, so near `v` a chord of the whole distance would
/// pass through the walls: the distance narrows to the chord that touches both. That chord lies
/// in the tangent plane, so its feet are on the two rulings, exactly, at every station until the
/// whole distance fits. Two chamfers whose feet leave `v` the same way along one ruling thus
/// share it up to the nearer of their whole sections: there they meet in one edge.
///
/// **What is read.** The point where each axis is nearest `v`'s, one radius inside its wall:
/// where these stand within the body's resolution of each other the walls touch and are of one
/// radius within it. Walls of another kind, unequal distances, a wall that bends towards the
/// wedge, and any reading that does not decide give `None`. That the rails as built do run
/// together is [`rails_together`]'s to prove.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
fn meet_along(
    body: &Brep,
    asks: &[BlendAsk],
    v: VertexId,
    pair: [EdgeId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    let mut ends: Vec<[(FaceId, Vec3); 2]> = Vec::with_capacity(2);
    for e in pair {
        let asked = asks.iter().find(|a| a.edges.contains(&e));
        let d = match asked.map(|a| &a.size) {
            Some(Size::Chamfer(Chamfer::Equal(d))) => *d,
            Some(Size::Chamfer(Chamfer::Distances { first, second, .. })) if first == second => {
                *first
            }
            _ => return Ok(None),
        };
        let Some(feet) = closing_feet(body, e, v, budget, stop)? else {
            return Ok(None);
        };
        let hollow = match crate::plan::character(body, e, d.mm(), budget, stop) {
            Ok(crate::plan::Character::Sharp(bend)) => bend == crate::plan::Bend::Convex,
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Ok(crate::plan::Character::Smooth) | Err(_) => return Ok(None),
        };
        // the wedge a chamfer fills lies off a boss's wall, the one it takes off lies
        // off a bore's: the wall bends away from it in both
        if feet.iter().any(|f| f.2 != hollow) {
            return Ok(None);
        }
        ends.push(feet.map(|(f, way, _)| (f, way)));
    }
    let [a, b] = ends.as_slice() else {
        return Ok(None);
    };
    Ok(a.iter()
        .find(|(f, way)| b.iter().any(|(o, x)| o == f && x.dot(*way) > 0.0))
        .map(|&(f, _)| f))
}

/// The two walls of edge `e` where they are cylinders of one radius that touch at its end `v`
/// ([`meet_along`]): each with the way along its ruling through `v` that leaves the edge
/// into it, and whether it is a bore's (its material outside the cylinder). `None` where they
/// are not, or a way does not read (the edge runs along the ruling).
fn closing_feet(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Foot; 2]>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let walls = edge.fins().all(|f| {
        body.face(f.face)
            .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
    });
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(None);
    };
    if !walls {
        return Ok(None);
    }
    let t = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    let at = match crate::chain::read(body, e, t, budget, stop) {
        Ok(at) => at,
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let wall = |k: usize| {
        let (&f, &n, &into) = (at.faces.get(k)?, at.n.get(k)?, at.into.get(k)?);
        let Surface::Cylinder(c) = body.face(f)?.surface() else {
            return None;
        };
        let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
        let axis = o + z * (at.p - o).dot(z);
        let hollow = crate::chain::outward(body, f, n)?.dot(at.p - axis) < 0.0;
        let way = into.dot(z);
        // clear of the rounding of the reading's unit vectors, some 1e-15
        let read = way.abs() > 1e-8;
        read.then(|| ((f, if way > 0.0 { z } else { -z }, hollow), axis))
    };
    let (Some((a, p)), Some((b, q))) = (wall(0), wall(1)) else {
        return Ok(None);
    };
    let near = body.resolution().approx().mm();
    Ok(((p - q).length() <= near).then_some([a, b]))
}

/// Where rounds run to zero at one vertex ([`zero_ends`]), two that share a face must keep
/// their rails apart on it: proved to meet nowhere but within the resolution of a vertex
/// where both vanish ([`rails_apart`]). Rails that cross would need a corner between the two
/// rounds, however narrow.
///
/// # Errors
///
/// [`InsertError::ViaSetback`] of [`SetbackWhy::RailsNotApart`] where the rails are not
/// proved apart, and of [`SetbackWhy::ChamfersMeetAlong`] where two chamfers run into each other
/// along a wall ([`meet_along`]) and their rails are not proved one line there
/// ([`rails_together`]); [`InsertError::Exhausted`] or [`InsertError::Stopped`] where the reading
/// runs out of `budget` or is stopped ([`spans_apart`]).
pub(crate) fn apart_at_zeros(
    body: &Brep,
    asks: &[BlendAsk],
    plan: &Plan,
    all: &[Vec<BlendFace>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let kind = CornerKind::End(EndKind::Vanishes);
    let vanishing: Vec<VertexId> = plan
        .corners()
        .iter()
        .filter(|c| c.kind() == kind)
        .map(crate::plan::Corner::vertex)
        .collect();
    for c in plan.corners() {
        if c.kind() != kind || c.blended().len() < 2 {
            continue;
        }
        let v = c.vertex();
        let ends_here = |f: &&BlendFace| {
            f.ends()
                .iter()
                .any(|e| matches!(e, FaceEnd::Corner { vertex } if *vertex == v))
        };
        let faces: Vec<&BlendFace> = all.iter().flatten().filter(ends_here).collect();
        for (i, f) in faces.iter().enumerate() {
            for g in faces.iter().skip(i + 1) {
                let Some(close) = rails_close(body, v, &vanishing, f, g, budget, stop)? else {
                    return Err(not_apart(v));
                };
                if close.is_empty() {
                    continue;
                }
                // perf: PF8082: on rails not read apart only, the walls' reading at `v` and one
                // overlap proved a pair of them
                let pair = [f, g].map(|x| x.at_vertex(body, v));
                let Some(face) = meet_along(body, asks, v, pair, budget, stop)? else {
                    return Err(not_apart(v));
                };
                let end = |x: &BlendFace| {
                    x.ends()
                        .iter()
                        .position(|e| matches!(e, FaceEnd::Corner { vertex } if *vertex == v))
                };
                let together = match (end(f), end(g)) {
                    (Some(i), Some(k)) => rails_together(body, v, &close, [i, k], budget, stop)?,
                    _ => false,
                };
                if !together {
                    return Err(InsertError::ViaSetback {
                        vertex: v,
                        event: CornerEvent::End(EndKind::Vanishes),
                        why: SetbackWhy::ChamfersMeetAlong { face },
                    });
                }
            }
        }
    }
    Ok(())
}

/// The rails of `f` and `g` on a face they share that are not proved to meet nowhere but at `v`
/// (and at another vanishing corner both faces end at), in pairs; `None` where that is not read.
///
/// The rails are read span by span ([`spans_apart`]): two spans are apart where their
/// certified boxes are, or where a plane through `v`, or through another vertex the two
/// edges end at, is proved to hold them on its two sides. A rail that runs on round its face
/// past the reach of one plane (two equal bores' crossing ellipses, each round's rail from one
/// crossing to the other, row PF5982) is so read near each of its ends and boxed apart between
/// them. Where the edges run straight on through each other (a mitre's joint split where its
/// faces are tangent, row PF1255) there is no such plane: each shared face is curved there,
/// and a rail's hull projected on its tangent plane folds back over the apex once the rail
/// turns round the face. The cones are then read in the face's parameter plane
/// ([`uv_cone`]), the edges half a turn apart there too.
fn rails_close<'f>(
    body: &Brep,
    v: VertexId,
    vanishing: &[VertexId],
    f: &'f BlendFace,
    g: &'f BlendFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<[&'f FaceRail; 2]>>, InsertError> {
    let mut close = Vec::new();
    let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let least = body.resolution().approx().mm();
    let (Some(a), Some(b)) = (
        leaving(body, f.at_vertex(body, v), v),
        leaving(body, g.at_vertex(body, v), v),
    ) else {
        return Ok(None);
    };
    // each face's end at a vertex, by its index ([`BlendFace::ends`]), where it ends there
    let end_at = |x: &BlendFace, w: VertexId| {
        x.ends()
            .iter()
            .position(|e| matches!(e, FaceEnd::Corner { vertex } if *vertex == w))
    };
    let Some(here) = Apex::new(p, a, b, end_at(f, v).zip(end_at(g, v))) else {
        // no plane: the edges run straight on through each other, read on the faces' charts
        let Some(core::cmp::Ordering::Less) = a.dot(b).partial_cmp(&0.0) else {
            return Ok(None);
        };
        for r in f.rails() {
            for s in g.rails().iter().filter(|s| s.face() == r.face()) {
                let (Some(cr), Some(cs)) =
                    (uv_cone(body, r, a, 1.0, p), uv_cone(body, s, b, -1.0, p))
                else {
                    return Ok(None);
                };
                if !cones_apart(cr, cs, core::f64::consts::PI) {
                    close.push([r, s]);
                }
            }
        }
        return Ok(Some(close));
    };
    // the other vertex both edges end at, where their rails may close in again: a contact
    // there is let pass only where both faces end there and it is a vanishing corner
    let (Some(fe), Some(ge)) = (f.edges().ends(body), g.edges().ends(body)) else {
        return Ok(None);
    };
    let mut apexes = vec![here];
    for w in fe.into_iter().filter(|&w| w != v && ge.contains(&w)) {
        let (Some(a), Some(b), Some(at)) = (
            leaving(body, f.at_vertex(body, w), w),
            leaving(body, g.at_vertex(body, w), w),
            body.vertex(w).map(scx_brep::Vertex::point),
        ) else {
            continue;
        };
        let meet = end_at(f, w)
            .zip(end_at(g, w))
            .filter(|_| vanishing.contains(&w));
        if let Some(there) = Apex::new(at, a, b, meet) {
            apexes.push(there);
        }
    }
    for r in f.rails() {
        for s in g.rails().iter().filter(|s| s.face() == r.face()) {
            let rails = [r, s].map(|x| Rail {
                curve: x.curve(),
                over: [x.over().min(), x.over().max()],
            });
            if !spans_apart(rails, &apexes, least, budget, stop)? {
                close.push([r, s]);
            }
        }
    }
    Ok(Some(close))
}

/// Whether each two rails of `close` run together from `v` to the end of one of them
/// ([`one_from`]): they meet along that rail and nowhere else, and the insert makes one edge of
/// them there ([`crate::touch`], "Rails that run together"). `at` is the index of each face's end
/// at `v`.
fn rails_together(
    body: &Brep,
    v: VertexId,
    close: &[[&FaceRail; 2]],
    at: [usize; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    let within = body.resolution().zone().mm();
    for pair in close {
        let rails = pair.map(|x| Rail {
            curve: x.curve(),
            over: [x.over().min(), x.over().max()],
        });
        if !one_from(rails, at, p, within, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether two rails, whose ends `at` (0 the low parameter's, 1 the high one's) are to be at `p`,
/// run together from there to the other end of one of them, proved to `within`.
///
/// [`Curve::proved_overlap`] proves every point of the run it gives on either rail within `within`
/// of the run on the other, and says nothing of what the run leaves out. That is read here
/// ([`left_out`]).
fn one_from(
    [r, s]: [Rail<'_>; 2],
    at: [usize; 2],
    p: Point3,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (Some(ro), Some(so)) = (
        Extent1d::new(r.over[0], r.over[1]),
        Extent1d::new(s.over[0], s.over[1]),
    ) else {
        return Ok(false);
    };
    match r
        .curve
        .proved_overlap(&ro, s.curve, &so, within, budget, stop)
    {
        Ok(Overlap::Proved(run)) => Ok(left_out(
            [r, s],
            run.intervals.map(|i| [i.min(), i.max()]),
            at,
            p,
            within,
        )),
        Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(InsertError::Stopped),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// Whether a proved `run` of two rails (its parameters on each) leaves out only what stays within
/// `within` of its ends: on both rails the stretch before it from the end `at`, which is at `p`,
/// and on one of them the stretch past it too, so that one is covered whole. A stretch is read by
/// its certified box, never by its two ends: a rail may bow out past the run and end back at it.
fn left_out(
    rails: [Rail<'_>; 2],
    run: [[f64; 2]; 2],
    at: [usize; 2],
    p: Point3,
    within: f64,
) -> bool {
    let small = |curve: &Curve, a: f64, b: f64| {
        if a >= b {
            return a == b;
        }
        let q = curve.enclose_over(a, b);
        let w = |i: Ivl| (Ivl::from(i.hi) - Ivl::from(i.lo)).hi;
        norm3_upper([w(q.x), w(q.y), w(q.z)]) <= within
    };
    // a rail's stretch left out at its low end, or at its high one
    let tail = |rail: &Rail<'_>, [lo, hi]: [f64; 2], low: bool| {
        if low {
            small(rail.curve, rail.over[0], lo)
        } else {
            small(rail.curve, hi, rail.over[1])
        }
    };
    let from = |rail: &Rail<'_>, run: [f64; 2], low: bool| {
        let end = if low { rail.over[0] } else { rail.over[1] };
        (rail.curve.point(end) - p).length() <= within && tail(rail, run, low)
    };
    let ([r, s], [on_r, on_s]) = (&rails, run);
    let [r_low, s_low] = at.map(|k| k == 0);
    from(r, on_r, r_low) && from(s, on_s, s_low) && (tail(r, on_r, !r_low) || tail(s, on_s, !s_low))
}

/// A rail as [`spans_apart`] reads it: its 3-D curve and the run of parameters it spans.
#[derive(Clone, Copy)]
struct Rail<'a> {
    curve: &'a Curve,
    over: [f64; 2],
}

/// A vertex two rounds' edges end at, as their rails are read from it: its point, the two
/// edges' unit directions leaving it, the unit normal of the plane they span, the angle
/// between them, and, where both rounds vanish there, the index of each rail's end at it
/// (`[first, second]`, as [`BlendFace::ends`] indexes them): only there may the rails touch.
struct Apex {
    at: Point3,
    a: Vec3,
    b: Vec3,
    n: Vec3,
    between: f64,
    meet: Option<(usize, usize)>,
}

impl Apex {
    /// `None` where the two directions span no plane.
    fn new(at: Point3, a: Vec3, b: Vec3, meet: Option<(usize, usize)>) -> Option<Self> {
        let n = a.cross(b).normalized()?.as_vec();
        Some(Self {
            at,
            a: a.normalized()?.as_vec(),
            b: b.normalized()?.as_vec(),
            n,
            between: fmath::atan2(a.cross(b).length(), a.dot(b)),
            meet,
        })
    }
}

/// Whether two cones from one apex, each the least and greatest angle from its own edge's
/// direction (turning toward the other's), have no direction in common, the edges `between`
/// apart.
fn cones_apart([a0, a1]: [f64; 2], [b0, b1]: [f64; 2], between: f64) -> bool {
    let inner = a1 + b1 < between - ANGLE_SLACK;
    let outer = -a0 - b0 < core::f64::consts::TAU - between - ANGLE_SLACK;
    inner && outer
}

/// One span of a rail as [`spans_apart`] reads it: its parameters, its certified box, and its
/// derivative's enclosure.
#[derive(Clone, Copy)]
struct Span {
    t: [f64; 2],
    point: Point3<Ivl>,
    d: Vec3<Ivl>,
}

impl Span {
    fn over(curve: &Curve, t: [f64; 2]) -> Self {
        Self {
            t,
            point: curve.enclose_over(t[0], t[1]),
            d: curve.enclose_jet_over(t[0], t[1]).d[0],
        }
    }

    /// Whether the two spans' boxes are apart.
    fn off(&self, other: &Self) -> bool {
        let off = |p: Ivl, q: Ivl| p.hi < q.lo || q.hi < p.lo;
        let (p, q) = (self.point, other.point);
        off(p.x, q.x) || off(p.y, q.y) || off(p.z, q.z)
    }

    /// The span's halves on `curve`; `None` where no parameter lies between its ends.
    fn halves(&self, curve: &Curve) -> Option<[Self; 2]> {
        let [lo, hi] = self.t;
        let mid = 0.5 * (lo + hi);
        (lo < mid && mid < hi).then(|| [[lo, mid], [mid, hi]].map(|t| Self::over(curve, t)))
    }
}

/// Whether the rails `[r, s]` on one face meet nowhere but within `least` of an apex where
/// both vanish: every pair of their spans ([`each_span`]), halved where need be
/// ([`APART_HALVINGS`]), has certified boxes apart, or is held on the two sides of a plane
/// through an apex ([`sides`]). A pair that is neither is not
/// read apart, so rails that cross anywhere else are never passed. Each span's box and
/// derivative are enclosed once.
///
/// The work is charged to the operation's `budget`, the `stop` polled at each charge: a unit
/// a span sought and enclosed (the first before the rail is read at all), a unit a plane
/// test, and a unit at the first of each [`BOX_BLOCK`] box comparisons (the pair walk is the
/// product of the rails' spans).
///
/// # Errors
///
/// [`InsertError::Exhausted`] where the budget runs out, [`InsertError::Stopped`] where the
/// stop is set.
fn spans_apart(
    [r, s]: [Rail<'_>; 2],
    apexes: &[Apex],
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut pay = |n: u64| -> Result<(), InsertError> {
        stop.check()?;
        budget.charge(n)?;
        Ok(())
    };
    let mut read = |x: Rail<'_>| -> Result<Vec<Span>, InsertError> {
        let mut out = Vec::new();
        each_span(x.curve, x.over, &mut || pay(1), &mut |t| {
            out.push(Span::over(x.curve, t));
        })?;
        Ok(out)
    };
    let (rs, ss) = (read(r)?, read(s)?);
    let mut boxes = 0;
    for x in &rs {
        for y in &ss {
            if boxes == 0 {
                pay(1)?;
            }
            boxes = (boxes + 1) % BOX_BLOCK;
            if x.off(y) {
                continue;
            }
            // the pairs left to hold apart, each with the halvings it took
            let mut left = vec![(*x, *y, 0_u32)];
            while let Some((x, y, depth)) = left.pop() {
                if x.off(&y) {
                    continue;
                }
                let mut held = false;
                for ap in apexes {
                    pay(1)?;
                    if sides(ap, [r, s], [&x, &y], least) {
                        held = true;
                        break;
                    }
                }
                if held {
                    continue;
                }
                if depth == APART_HALVINGS {
                    return Ok(false);
                }
                // both enclosures narrow with the span: the pair is read again in quarters
                pay(4)?;
                let (Some(xs), Some(ys)) = (x.halves(r.curve), y.halves(s.curve)) else {
                    return Ok(false);
                };
                for p in xs {
                    left.extend(ys.map(|q| (p, q, depth + 1)));
                }
            }
        }
    }
    Ok(true)
}

/// How many times [`spans_apart`] halves a pair of spans neither boxed apart nor held by a
/// plane (row PF7170): several rounds closing on one vertex leave it a narrow angle apart, and
/// a rail that runs from there round its face in one span turns through more than that angle.
/// Halved ten times it turns through a thousandth of it.
const APART_HALVINGS: u32 = 10;

/// Box comparisons of [`spans_apart`]'s pair walk charged as one unit of work: each is six
/// float comparisons, far under a unit's evaluation.
const BOX_BLOCK: u32 = 64;

/// Each of a curve's spans over `[t0, t1]` in turn, to `visit` once `pay` has taken its
/// unit: a NURBS curve's knot spans, any other curve whole. Each span's end is sought by
/// bisection, the first knot past its start, so a short trim of a long knot vector reads
/// a few knots a span, none before the first charge, and nothing is gathered ahead.
///
/// # Errors
///
/// `pay`'s, as soon as it refuses.
fn each_span<E>(
    curve: &Curve,
    [t0, t1]: [f64; 2],
    pay: &mut impl FnMut() -> Result<(), E>,
    visit: &mut impl FnMut([f64; 2]),
) -> Result<(), E> {
    let mut lo = t0;
    loop {
        pay()?;
        let knots: &[f64] = if let Curve::Nurbs(n) = curve {
            n.knots()
        } else {
            &[]
        };
        let next = knots.get(knots.partition_point(|&k| k <= lo)).copied();
        let hi = next.filter(|&k| k < t1).unwrap_or(t1);
        visit([lo, hi]);
        // each span ends past its start, so the walk ends at `t1`
        if hi.partial_cmp(&t1) != Some(core::cmp::Ordering::Less) {
            return Ok(());
        }
        lo = hi;
    }
}

/// Whether a plane through the apex, containing its normal, is proved to hold span `x` of
/// rail `r` on one side and span `y` of rail `s` on the other, but for points within `least`
/// of the apex where both rails end there and both rounds vanish ([`Apex::meet`]).
///
/// The plane is proposed from the spans' directions in rounded arithmetic ([`span_angles`]):
/// a line between the two cones of directions in the plane of the edges, the bisector of the
/// room the cones leave. The sides are then proved by outward interval products against that
/// plane's normal `w`: a span not ending at the apex by its box, `w . (box - apex)` above 0;
/// a span ending there by its derivative, as a chord from the end `e` is a mean of it, so
/// `w . (q - apex) >= w . (e - apex) + t min(w . d)` for `t` the parameters from the end:
/// with the end on the right side so is the span, else the points on the wrong side lie
/// within `|e - apex| + max|d| (-w . (e - apex)) / min(w . d)` of the apex, which must be
/// within `least`. A common point of the spans is on the wrong side
/// of one of them, so it lies there too.
fn sides(ap: &Apex, [r, s]: [Rail<'_>; 2], [x, y]: [&Span; 2], least: f64) -> bool {
    let y_axis = ap.n.cross(ap.a);
    let end = |rail: Rail<'_>, span: &Span, k: Option<usize>| -> Option<f64> {
        match k? {
            0 if span.t[0] == rail.over[0] => Some(1.0),
            1 if span.t[1] == rail.over[1] => Some(-1.0),
            _ => None,
        }
    };
    let (er, es) = (
        end(r, x, ap.meet.map(|m| m.0)),
        end(s, y, ap.meet.map(|m| m.1)),
    );
    // each span's angles from its own edge, s's then turned on by the angle between them, so
    // neither cone is cut at a half-turn from its edge
    let (Some(cr), Some(cs)) = (
        span_angles(x, er, ap.at, ap.a, y_axis),
        span_angles(y, es, ap.at, ap.b, ap.n.cross(ap.b))
            .map(|[l, h]| [l + ap.between, h + ap.between]),
    ) else {
        return false;
    };
    // r's directions below the line at `theta` (within a half-turn), s's above
    let lo = cr[1].max(cs[1] - core::f64::consts::PI);
    let hi = (cr[0] + core::f64::consts::PI).min(cs[0]);
    if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
        return false;
    }
    let theta = 0.5 * (lo + hi);
    let w = ap.a * fmath::sin(theta) - y_axis * fmath::cos(theta);
    let reach = |rail: Rail<'_>, span: &Span, sign: Option<f64>, k: f64| -> Option<f64> {
        let dot = |v: Vec3<Ivl>| {
            v.x.times_point(k * w.x) + v.y.times_point(k * w.y) + v.z.times_point(k * w.z)
        };
        let from = |q: Point3<Ivl>| {
            Vec3::new(
                q.x - Ivl::from(ap.at.x),
                q.y - Ivl::from(ap.at.y),
                q.z - Ivl::from(ap.at.z),
            )
        };
        let Some(sign) = sign else {
            return (dot(from(span.point)).lo > 0.0).then_some(0.0);
        };
        let d = Vec3::new(
            span.d.x.times_point(sign),
            span.d.y.times_point(sign),
            span.d.z.times_point(sign),
        );
        let rise = dot(d).lo;
        if rise.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let t = if sign > 0.0 {
            rail.over[0]
        } else {
            rail.over[1]
        };
        let e = from(rail.curve.enclose_over(t, t));
        // the end itself on the right side: every point of the span is
        if dot(e).lo > 0.0 {
            return Some(0.0);
        }
        let short = -dot(e).lo;
        // the reach in outward arithmetic, its upper end; none where it is not finite
        let size =
            |v: Vec3<Ivl>| Ivl::from(v.x.mag()) + Ivl::from(v.y.mag()) + Ivl::from(v.z.mag());
        let reach = size(e) + size(d) * Ivl::from(short) / Ivl::from(rise);
        reach.hi.is_finite().then_some(reach.hi)
    };
    match (reach(r, x, er, 1.0), reach(s, y, es, -1.0)) {
        (Some(a), Some(b)) => a.max(b) <= least,
        _ => false,
    }
}

/// The least and greatest angle, from `x` turning toward `y` (axes of the edges' plane), of the directions of `span`'s points from `apex` in rounded arithmetic, to propose a
/// plane ([`sides`]); `None` where those directions are not held within a half-turn. A span
/// ending at the apex (`end`, the sign that turns its derivative away from the end) is read by
/// its derivative, every chord from that end being a mean of it; any other by its box's
/// corners.
fn span_angles(span: &Span, end: Option<f64>, apex: Point3, x: Vec3, y: Vec3) -> Option<[f64; 2]> {
    let [bx, by, bz] = match end {
        Some(sign) => [span.d.x, span.d.y, span.d.z].map(|c| c.times_point(sign)),
        None => [
            span.point.x - Ivl::from(apex.x),
            span.point.y - Ivl::from(apex.y),
            span.point.z - Ivl::from(apex.z),
        ],
    };
    let mut angles = Vec::with_capacity(8);
    for px in [bx.lo, bx.hi] {
        for py in [by.lo, by.hi] {
            for pz in [bz.lo, bz.hi] {
                let d = Vec3::new(px, py, pz);
                let (u, w) = (d.dot(x), d.dot(y));
                if fmath::hypot(u, w).partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                    return None;
                }
                angles.push(fmath::atan2(w, u));
            }
        }
    }
    let [first, last] = angles
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[l, h], &t| {
            [t.min(l), t.max(h)]
        });
    (last - first < core::f64::consts::PI).then_some([first, last])
}

/// The least and greatest of `angles`, and 0 (the edge's own direction).
fn widest(angles: impl Iterator<Item = f64>) -> [f64; 2] {
    angles.fold([0.0, 0.0], |[lo, hi], t| [t.min(lo), t.max(hi)])
}

/// The least and greatest angle, on its support's parameter plane, of `rail`'s directions
/// from its end at `p` (its end nearer `p`) to its points, from the edge's direction `x`
/// there (read into the plane through the surface's first partials), turning by `turn` (1
/// or -1). The chart maps the face one to one, so cones apart there are apart on the face,
/// and a linear map keeps the edges' directions opposite. The rail is read by the spans of
/// its 3-D curve: a span away from the end by the pcurve's enclosure of its points, the
/// span at the end by the enclosure of its derivative (every chord from the end is a mean of
/// it). `None` where a box holds the end or a derivative box holds 0, or where the surface
/// has no tangent plane at the end.
fn uv_cone(body: &Brep, rail: &FaceRail, x: Vec3, turn: f64, p: Point3) -> Option<[f64; 2]> {
    let surface = body.face(rail.face())?.surface();
    let [t0, t1] = [rail.over().min(), rail.over().max()];
    let off = |t: f64| (rail.curve().point(t) - p).length();
    let at_start = off(t0) <= off(t1);
    let pc = rail.on_support();
    let apex = pc.point(if at_start { t0 } else { t1 });
    let jet = surface.jet::<1>(apex, [Approach::Above, Approach::Above]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    // x = du su + dv sv, by the first fundamental form
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (xu, xv) = (x.dot(su), x.dot(sv));
    let det = e * g - f * f;
    if !(det > 0.0 && det.is_finite()) {
        return None;
    }
    let (du, dv) = ((g * xu - f * xv) / det, (e * xv - f * xu) / det);
    let angle = |wu: f64, wv: f64| fmath::atan2(turn * (du * wv - dv * wu), du * wu + dv * wv);
    // the angles of a box's corners, `None` where it holds the origin (a box's directions
    // lie between its corners'; one across the far direction reads wider, never narrower)
    let corners = |[u, v]: [Ivl; 2]| -> Option<[f64; 4]> {
        if u.lo <= 0.0 && 0.0 <= u.hi && v.lo <= 0.0 && 0.0 <= v.hi {
            return None;
        }
        Some([(u.lo, v.lo), (u.lo, v.hi), (u.hi, v.lo), (u.hi, v.hi)].map(|(a, b)| angle(a, b)))
    };
    let mut breaks = vec![t0];
    if let Curve::Nurbs(n) = rail.curve() {
        breaks.extend(n.knots().iter().copied().filter(|&k| k > t0 && k < t1));
        breaks.dedup();
    }
    breaks.push(t1);
    let last = breaks.len().checked_sub(2)?;
    let mut angles = Vec::with_capacity(4 * breaks.len());
    for (i, w) in breaks.windows(2).enumerate() {
        let [lo, hi] = [*w.first()?, *w.last()?];
        let at_end = if at_start { i == 0 } else { i == last };
        let corners = if at_end {
            let d = pc.enclose_jet_over(lo, hi).d[0];
            // a chord toward the end is the derivative's mean, reversed
            let s = if at_start { 1.0 } else { -1.0 };
            corners([d.x * Ivl::from(s), d.y * Ivl::from(s)])?
        } else {
            let q = pc.enclose_over(lo, hi);
            corners([q.x - Ivl::from(apex.x), q.y - Ivl::from(apex.y)])?
        };
        angles.extend(corners);
    }
    Some(widest(angles.into_iter()))
}

/// The angle two rails' cones must keep between them, in radians: the rounding of the angles.
const ANGLE_SLACK: f64 = 1e-9;

/// How far each rail of `ask`'s law round leaves its edge per unit along it at `v`, where
/// the law is zero: the angle, in radians. `None` unless the ask is one line edge between two
/// planes, where a foot is `r tan(b/2)` back for the angle `b` between the planes' normals.
fn leaves_at(body: &Brep, ask: &BlendAsk, v: VertexId) -> Option<f64> {
    let (Size::Law(law), [e]) = (&ask.size, ask.edges.as_slice()) else {
        return None;
    };
    let edge = body.edge(*e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let long = (edge.end().point() - edge.start().point()).length();
    let [m, n] = two_faces(body, *e)?.map(|f| outward(body, f));
    let (m, n) = (m?, n?);
    // the law's value beside its zero end, over that piece's share of the edge
    let j = if v == law.from() { 0 } else { law.pieces() - 1 };
    let (values, breaks) = (law.values(j), law.breaks());
    let beside = if v == law.from() {
        values.get(1)?
    } else {
        values.get(values.len().checked_sub(2)?)?
    };
    let over = (breaks.get(j + 1)? - breaks.get(j)?) * long;
    let rate = beside * (values.len() - 1) as f64 / over;
    let half = 0.5 * fmath::atan2(m.cross(n).length(), m.dot(n));
    let back = match law.measure() {
        Measure::Radius => fmath::tan(half),
        Measure::ChordWidth => 0.5 / fmath::cos(half),
    };
    Some(fmath::atan2(rate * back, 1.0))
}

/// Whether the rails of the two asks' rounds cross at once on a plane the edges share at
/// `v`, by the directions they leave `v` in: the angles they turn through from their edges
/// are more than the face's angle there. [`apart_at_zeros`] could not prove these apart.
fn cross_at(body: &Brep, v: VertexId, [f, g]: [(&BlendAsk, EdgeId); 2]) -> Option<bool> {
    let beside = two_faces(body, g.1)?;
    let shared = two_faces(body, f.1)?
        .into_iter()
        .find(|a| beside.contains(a))?;
    if reflex_at(body, shared, v)? {
        return None;
    }
    let (a, b) = (leaving(body, f.1, v)?, leaving(body, g.1, v)?);
    let between = fmath::atan2(a.cross(b).length(), a.dot(b));
    Some(leaves_at(body, f.0, v)? + leaves_at(body, g.0, v)? > between)
}

/// Whether `v` is a turn of the plan's ([`crate::CornerKind::Turn`]) that the law turn's
/// mitre builds with a round run to zero ([`crate::law_turn`]): a vertex of three edges, two
/// of them asked in separate asks, both analytic rounds
/// ([`crate::law_turn::analytic_round`]), and the third sharp. A net beside it reaches the
/// sharp edge apart from the zero end, which no mitre of nets builds, so it stays refused
/// here, as cheaply as before.
fn turn_at(body: &Brep, asks: &[BlendAsk], v: VertexId) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let edges: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
    let asked: Vec<usize> = edges
        .iter()
        .filter_map(|e| asks.iter().position(|a| a.edges.contains(e)))
        .collect();
    edges.len() == 3
        && matches!(asked.as_slice(), [i, j] if i != j)
        && asked
            .iter()
            .all(|&i| asks.get(i).is_some_and(crate::law_turn::analytic_round))
}

/// The corner at `v` of rounds whose rails are not proved apart, which is not built.
fn not_apart(v: VertexId) -> InsertError {
    InsertError::ViaSetback {
        vertex: v,
        event: CornerEvent::End(EndKind::Vanishes),
        why: SetbackWhy::RailsNotApart,
    }
}

fn not_positive(ask: usize, edge: EdgeId) -> InsertError {
    InsertError::Plan(PlanError::Trace {
        ask,
        cause: TraceError::Size {
            edge,
            cause: SizeError::LawNotPositive { edge, low: 0.0 },
        },
    })
}

/// The width, in millimetres, asked of an edge's length where its table is not made.
const SHARE_WIDTH: f64 = 1e-9;

/// The law's inner breaks an edge taking the share `[s0, s1]` is cut at, and the piece its share
/// starts on: those inside the share, less the ones at its ends ([`crate::EdgeLaw::breaks_in`]:
/// the vertex there is the break). `None` where a break is neither: it lies nearer an end than
/// the shares are known, `unsure` in fractions of the law, yet the law tells the two apart.
fn inner_breaks(
    law: &crate::EdgeLaw,
    [s0, s1]: [f64; 2],
    unsure: f64,
) -> Option<(usize, core::ops::Range<usize>)> {
    let (first, inner) = law.breaks_in([s0, s1]);
    // (the chain's own two ends are the law's exactly)
    let clear = |j: usize| {
        law.breaks()
            .get(j)
            .is_some_and(|&x| (s0 == 0.0 || x - s0 > unsure) && (s1 == 1.0 || s1 - x > unsure))
    };
    inner.clone().all(clear).then_some((first, inner))
}

/// Whether the edge `e` of `body`, over the parameters `ends`, can be cut at the places `at`:
/// each lies inside it, no two one parameter, and each piece reaches farther from its start than
/// the zone of the body's resolution at its middle or its end, so that it is an edge of the body
/// and not one point of it.
fn apart(body: &Brep, e: EdgeId, [lo, hi]: [f64; 2], at: &[Place]) -> bool {
    let Some(EdgeShape::Curve { curve, .. }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return false;
    };
    let least = body.resolution().zone().mm();
    let mut ts: Vec<f64> = at.iter().map(|a| a.t).collect();
    ts.push(hi);
    ts.sort_by(f64::total_cmp);
    let mut from = lo;
    at.is_empty()
        || ts.into_iter().all(|t| {
            let (a, start) = (from, curve.point(from));
            from = t;
            let far = |x: f64| (curve.point(x) - start).length() > least;
            a < t && t <= hi && (far(0.5 * a + 0.5 * t) || far(t))
        })
}

/// One edge of a law's chain.
#[derive(Debug)]
struct Link {
    edge: EdgeId,
    /// The map of the edge's length, or why none is made.
    made: Result<Arc<ArcLengthMap>, Unmapped>,
    /// The edge's parameters at its end toward the law's `from` and at its other end.
    ends: [f64; 2],
    /// Its share of the chain (module docs).
    share: f64,
    /// How far, in the share's unit, the share may lie from the edge's own where it is an
    /// estimate: half the width of the bracket of its length, for an edge with no map.
    unsure: f64,
}
/// The edge parameter where the law's `s = 0` falls and the edge length of a unit of `s`, for an edge of the chain
/// running `ends` (edge parameters, its far end second, so a reversed edge runs down) over
/// the chain's shares `s0` to `s1`; `None` when the shares have no width or the placement
/// is not finite (the pin's `chain_law_map`: shares that round together, as a running sum
/// of halvings does, are refused rather than placed by a zero width).
fn place([ts, te]: [f64; 2], s0: f64, s1: f64) -> Option<(f64, f64)> {
    if !(s0.is_finite() && s1.is_finite() && s1 > s0) {
        return None;
    }
    let length = (te - ts) / (s1 - s0);
    let tf = ts - s0 * length;
    (length.is_finite() && tf.is_finite() && (tf + length).is_finite()).then_some((tf, length))
}

/// `edges` walked as one open chain from vertex `from`, each with its share (module docs),
/// or the edge that refuses and why.
///
/// Each edge that is no line or circle is measured where `measured`, `pay` called for each step.
///
/// # Errors
///
/// What `pay` returns; within, the edge that refuses.
fn chain(
    body: &Brep,
    edges: &[EdgeId],
    from: VertexId,
    measured: bool,
    pay: &mut impl FnMut() -> Result<(), InsertError>,
) -> Result<Result<Vec<Link>, (EdgeId, SizeError)>, InsertError> {
    let mut lengths = BTreeMap::new();
    for &e in edges {
        if let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
            && measured
            && !matches!(curve, Curve::Line(_) | Curve::Circle(_))
        {
            let over = [interval.min(), interval.max()];
            // perf: about 3.5M instructions a knot span (each of its 32 pieces read by 40 points of
            // quadrature), once an edge: 17.6M on a quartic edge, 1.5% of its chain's blend under
            // Sample (0.9% under Prove); 1.73G on an edge of 500 spans (PF5833)
            let made = ArcLengthMap::for_edge_paid(curve, over, LAW_RUN_ON, pay)?;
            lengths.insert(e, made.map(Arc::new));
        }
    }
    Ok(links(body, edges, from, &lengths))
}

/// [`chain`], its uneven edges' lengths read.
fn links(
    body: &Brep,
    edges: &[EdgeId],
    from: VertexId,
    lengths: &BTreeMap<EdgeId, Result<Arc<ArcLengthMap>, Unmapped>>,
) -> Result<Vec<Link>, (EdgeId, SizeError)> {
    let mut left = edges.to_vec();
    let mut links: Vec<Link> = Vec::with_capacity(edges.len());
    let mut at = from;
    let (mut stretch, mut exit) = (1.0, None::<f64>);
    while let Some(&head) = left.first() {
        let next = left
            .iter()
            .position(|&e| body.edge(e).is_some_and(|g| g.ends().contains(&at)));
        let Some(k) = next else {
            let e = head;
            return Err(if links.is_empty() {
                (e, SizeError::LawNotOnEdge { edge: e, from })
            } else {
                (e, SizeError::LawChain { edge: e })
            });
        };
        let e = left.remove(k);
        let not_on = (e, SizeError::LawNotOnEdge { edge: e, from });
        let g = body.edge(e).ok_or(not_on)?;
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            return Err((e, SizeError::LawBreaks { edge: e }));
        };
        let (lo, hi) = (interval.min(), interval.max());
        let (ends, side, far) = match g.ends() {
            // An edge closed on itself is a law's whole chain alone (the pin runs it from its
            // interval's start, its two ends tied); in a longer chain it is a loop.
            [a, b] if a == b && !(a == at && edges.len() == 1) => return Err(not_on),
            [a, b] if a == at => ([lo, hi], [Approach::Above, Approach::Below], b),
            [a, _] => ([hi, lo], [Approach::Below, Approach::Above], a),
        };
        let speed = |t: f64, s: Approach| curve.jet::<1>(t, s).d[0].length();
        // an edge alone is the whole chain, and a chain with an uneven edge takes its
        // edges' lengths, whatever the speeds at their ends
        let (entry, leave) = if edges.len() == 1 || !lengths.is_empty() {
            (1.0, 1.0)
        } else {
            (speed(ends[0], side[0]), speed(ends[1], side[1]))
        };
        if !(entry.is_finite() && leave.is_finite() && entry > 0.0 && leave > 0.0) {
            return Err((e, SizeError::LawChain { edge: e }));
        }
        if let Some(before) = exit {
            stretch *= entry / before;
        }
        exit = Some(leave);
        let made = lengths
            .get(&e)
            .cloned()
            .unwrap_or(Err(Unmapped::ConstantSpeed));
        // on lines and arcs alone the speeds' stretch is the length over the first edge's
        // speed: the pin's arithmetic, kept to the bit
        let (share, unsure) = if edges.len() == 1 || lengths.is_empty() {
            ((hi - lo) * stretch, 0.0)
        } else {
            match &made {
                Ok(map) => (map.length(), 0.0),
                Err(Unmapped::ConstantSpeed) => ((hi - lo) * speed(ends[0], side[0]), 0.0),
                // no table: the length itself is bounded all the same, as widely as the bracket
                // found says, whatever width was asked
                Err(_) => curve
                    .length_bracket(*interval, SHARE_WIDTH)
                    .map_or((f64::NAN, 0.0), |b| {
                        (0.5 * (b.lower + b.upper), 0.5 * (b.upper - b.lower))
                    }),
            }
        };
        if !(share.is_finite() && share > 0.0) {
            return Err((e, SizeError::LawChain { edge: e }));
        }
        links.push(Link {
            edge: e,
            made,
            ends,
            share,
            unsure,
        });
        at = far;
        // an open chain: it does not come back to its start
        if at == from && !left.is_empty() {
            return Err((e, SizeError::LawChain { edge: e }));
        }
    }
    if let [_, .., last] = links.as_slice()
        && at == from
    {
        return Err((last.edge, SizeError::LawChain { edge: last.edge }));
    }
    Ok(links)
}

#[cfg(test)]
mod tests {
    use super::place;

    use std::sync::Arc;

    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Apex, Rail, each_span, left_out, one_from, spans_apart};
    use crate::InsertError;

    /// The default resolution's `least`, in mm.
    const LEAST: f64 = 5e-6;

    fn apart(r: &Curve, s: &Curve, ap: &Apex) -> bool {
        paid(r, s, ap, &mut Budget::unlimited(), &Stop::default()).unwrap()
    }

    fn paid(
        r: &Curve,
        s: &Curve,
        ap: &Apex,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let rail = |c| Rail {
            curve: c,
            over: [0.0, 1.0],
        };
        spans_apart(
            [rail(r), rail(s)],
            core::slice::from_ref(ap),
            LEAST,
            budget,
            stop,
        )
    }

    fn line(from: [f64; 3], to: [f64; 3]) -> Curve {
        let p = |c: [f64; 3]| Point3::new(c[0], c[1], c[2]);
        Curve::Line(Line::through(p(from), p(to)).unwrap())
    }

    /// The degree-one NURBS from `from` to `to` over [0, 1], with a knot at each of `inner`.
    fn polyline(from: [f64; 3], to: [f64; 3], inner: &[f64]) -> Curve {
        let mut knots = vec![0.0, 0.0];
        knots.extend_from_slice(inner);
        knots.extend([1.0, 1.0]);
        let at = |t: f64| -> [f64; 3] { core::array::from_fn(|i| from[i] + t * (to[i] - from[i])) };
        let mut pts = vec![from];
        pts.extend(inner.iter().map(|&t| at(t)));
        pts.push(to);
        let k = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    }

    fn unit(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z).normalized().unwrap().as_vec()
    }

    /// t2's first probe (review of row PF5982): two rails start 2^-18 mm from the apex, inside
    /// its `least`, and leave along the edges' bisector's two sides so nearly parallel that
    /// they cross at (1/32, 1/32, 0), over 4,400 resolutions out. A chord's derivative cone
    /// from the rail's own end says nothing of the chord from the apex: they are not apart,
    /// as lines, as one-span and as split degree-one NURBS, read from either parameter end.
    #[test]
    fn rails_that_start_near_the_apex_and_cross_beyond_it_are_not_apart() {
        let (d, h) = (
            scx_num::fmath::powi(2.0, -18),
            scx_num::fmath::powi(2.0, -13),
        );
        let (r0, r1) = ([0.0, d, 0.0], [1.0, d + 1.0 - h, 0.0]);
        let (s0, s1) = ([d, 0.0, 0.0], [d + 1.0 - h, 1.0, 0.0]);
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let o = Point3::new(0.0, 0.0, 0.0);
        let starts = Apex::new(o, x, y, Some((0, 0))).unwrap();
        let ends = Apex::new(o, x, y, Some((1, 1))).unwrap();
        for knots in [&[][..], &[0.5][..]] {
            let (r, s) = (polyline(r0, r1, knots), polyline(s0, s1, knots));
            assert!(!apart(&r, &s, &starts), "nurbs {knots:?} from the start");
            let (r, s) = (polyline(r1, r0, knots), polyline(s1, s0, knots));
            assert!(!apart(&r, &s, &ends), "nurbs {knots:?} from the end");
        }
        assert!(!apart(&line(r0, r1), &line(s0, s1), &starts));
        assert!(!apart(&line(r1, r0), &line(s1, s0), &ends));
    }

    /// t2's second probe: both rails the same line from the apex, along the normal of the
    /// edges' plane. Projected on that plane each is a rounding error from the apex, so no
    /// angle of it is known: the very same line is never apart from itself.
    #[test]
    fn one_line_along_the_planes_normal_is_not_apart_from_itself() {
        let (a, b) = (unit(1.0, 6.0, 4.0), unit(0.0, 1.0, 1.0));
        let ap = Apex::new(Point3::new(0.0, 0.0, 0.0), a, b, Some((0, 0))).unwrap();
        let l = line([0.0; 3], [2.0, -1.0, 1.0]);
        assert!(!apart(&l, &l, &ap));
    }

    /// The degree-one NURBS through `pts`, its knots at 0, 1, 2, ...
    fn through(pts: &[[f64; 3]]) -> (Curve, [f64; 2]) {
        let end = f64::from(u32::try_from(pts.len()).unwrap() - 1);
        let mut knots = vec![0.0];
        knots.extend((0..pts.len()).map(|i| f64::from(u32::try_from(i).unwrap())));
        knots.push(end);
        let k = KnotVector::new(1, knots).unwrap();
        let c = NurbsCurve::new(k, pts.to_vec(), None).unwrap();
        (Curve::Nurbs(Arc::new(c)), [0.0, end])
    }

    fn rails<'a>(r: &'a (Curve, [f64; 2]), s: &'a (Curve, [f64; 2])) -> [Rail<'a>; 2] {
        [r, s].map(|(curve, over)| Rail { curve, over: *over })
    }

    /// The zone the rails below are held to, in mm.
    const ZONE: f64 = 1e-5;

    fn one(r: &(Curve, [f64; 2]), s: &(Curve, [f64; 2]), at: [usize; 2]) -> bool {
        let o = Point3::new(0.0, 0.0, 0.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::default());
        [(rails(r, s), at), (rails(s, r), [at[1], at[0]])]
            .map(|(x, at)| one_from(x, at, o, ZONE, &mut budget, &stop).unwrap())
            .iter()
            .all(|&x| x)
    }

    /// Rails of one line from the touch, one the shorter: one edge up to its end, whichever way
    /// either runs. The far end of both at one point is no touch.
    #[test]
    fn rails_of_one_line_from_the_touch_are_one_to_the_shorter_end() {
        let (long, short) = (
            through(&[[0.0; 3], [2.0, 0.0, 0.0]]),
            through(&[[0.0; 3], [1.0, 0.0, 0.0]]),
        );
        let back = through(&[[1.0, 0.0, 0.0], [0.0; 3]]);
        let turned = through(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0]]);
        assert!(one(&long, &short, [0, 0]));
        assert!(one(&long, &back, [0, 1]));
        assert!(one(&turned, &short, [0, 0]));
        assert!(!one(&long, &back, [0, 0]), "the wrong end at the touch");
        let off = through(&[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        assert!(!one(&off, &short, [0, 0]), "one passes the touch");
    }

    /// t2's control (review of row PF8082): both run together from the touch to x = 1; one turns
    /// away and ends at x = 2, the other bows out 0.01 and ends back within half a zone of x = 1.
    /// The proved run up to x = 1 leaves the bow out, and its two ends lie at one point.
    #[test]
    fn a_rail_that_bows_out_and_ends_back_at_the_run_is_not_covered() {
        let turned = through(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0]]);
        let bowed = through(&[
            [0.0; 3],
            [1.0, 0.0, 0.0],
            [1.0, -0.01, 0.0],
            [1.0, 0.4 * ZONE, 0.0],
        ]);
        let o = Point3::new(0.0, 0.0, 0.0);
        let run = [[0.0, 1.0]; 2];
        assert!(!left_out(rails(&turned, &bowed), run, [0, 0], o, ZONE));
        assert!(!left_out(rails(&bowed, &turned), run, [0, 0], o, ZONE));
        assert!(!one(&turned, &bowed, [0, 0]));
        // the same bow inside the shared stretch
        let inside = through(&[
            [0.0; 3],
            [0.5, 0.0, 0.0],
            [0.5, -0.01, 0.0],
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
        ]);
        assert!(!one(
            &through(&[[0.0; 3], [2.0, 0.0, 0.0]]),
            &inside,
            [0, 0]
        ));
    }

    /// The pair walk's work is charged to the operation's budget (review of row PF5982): a set
    /// stop ends it before any span is read; a limit that pays for reading both rails' 17
    /// spans runs out inside the walk, where the spans near the apex need plane tests; given
    /// enough, the answer is the one an unlimited budget gives.
    #[test]
    fn the_span_walk_is_charged_and_stopped() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let ap = Apex::new(Point3::new(0.0, 0.0, 0.0), x, y, Some((0, 0))).unwrap();
        let knots: Vec<f64> = (1..17).map(|i| f64::from(i) / 17.0).collect();
        let r = polyline([0.0; 3], [1.0, 0.3, 0.0], &knots);
        let s = polyline([0.0; 3], [0.3, 1.0, 0.0], &knots);
        let stop = Stop::default();
        stop.set();
        let got = paid(&r, &s, &ap, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        let mut all = Budget::unlimited();
        assert!(paid(&r, &s, &ap, &mut all, &Stop::default()).unwrap());
        assert!(all.used() > 34, "{}", all.used());
        let mut tight = Budget::new(35);
        let got = paid(&r, &s, &ap, &mut tight, &Stop::default());
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
        let mut enough = Budget::new(all.used());
        assert!(paid(&r, &s, &ap, &mut enough, &Stop::default()).unwrap());
    }

    /// The rail's spans are sought one at a time, each after its charge (review of row
    /// PF5982): a set stop or an empty budget reads none; a trim three spans long of a
    /// 65,536-span knot vector reads three, and the walk of two such trims costs a unit a span
    /// and one for its box comparisons.
    #[test]
    fn spans_are_read_only_as_paid() {
        let n = 65_536_u32;
        let knots: Vec<f64> = (1..n).map(|i| f64::from(i) / f64::from(n)).collect();
        let long = polyline([0.0; 3], [1.0, 0.3, 0.0], &knots);
        let other = polyline([0.0; 3], [0.3, 1.0, 0.0], &knots);
        let trim = [0.5, 0.5 + 3.0 / f64::from(n)];
        let mut seen = Vec::new();
        let stop = Stop::default();
        stop.set();
        let got = each_span(&long, trim, &mut || stop.check(), &mut |t| {
            seen.push(t);
        });
        assert!(got.is_err() && seen.is_empty(), "{seen:?}");
        let mut none = Budget::new(0);
        let got = each_span(&long, trim, &mut || none.charge(1), &mut |t| {
            seen.push(t);
        });
        assert!(got.is_err() && seen.is_empty(), "{seen:?}");
        let mut paid_for = Budget::unlimited();
        each_span(&long, trim, &mut || paid_for.charge(1), &mut |t| {
            seen.push(t);
        })
        .unwrap();
        let at = |i: u32| 0.5 + f64::from(i) / f64::from(n);
        assert_eq!(seen, [[at(0), at(1)], [at(1), at(2)], [at(2), at(3)]]);
        assert_eq!(paid_for.used(), 3);
        let rail = |c| Rail {
            curve: c,
            over: trim,
        };
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let ap = Apex::new(Point3::new(0.0, 0.0, 0.0), x, y, None).unwrap();
        let mut low = Budget::new(7);
        let apart = spans_apart(
            [rail(&long), rail(&other)],
            core::slice::from_ref(&ap),
            LEAST,
            &mut low,
            &Stop::default(),
        );
        assert!(apart.unwrap());
        assert_eq!(low.used(), 7);
    }

    /// The control: rails from the apex itself, each leaving near its own edge, are apart
    /// from either end and split, but not where the rounds are not both known to vanish
    /// there; a rail started off the apex by more than its `least`, crossing the other just
    /// beyond it, is not apart.
    #[test]
    fn rails_leaving_the_apex_apart_are_apart_only_where_both_vanish() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let o = Point3::new(0.0, 0.0, 0.0);
        let starts = Apex::new(o, x, y, Some((0, 0))).unwrap();
        let ends = Apex::new(o, x, y, Some((1, 1))).unwrap();
        let (r1, s1) = ([1.0, 0.3, 0.0], [0.3, 1.0, 0.0]);
        for knots in [&[][..], &[0.25, 0.5][..]] {
            let (r, s) = (polyline([0.0; 3], r1, knots), polyline([0.0; 3], s1, knots));
            assert!(apart(&r, &s, &starts), "nurbs {knots:?} from the start");
            let none = Apex::new(o, x, y, None).unwrap();
            assert!(!apart(&r, &s, &none), "nurbs {knots:?}, no vanishing end");
            let (r, s) = (polyline(r1, [0.0; 3], knots), polyline(s1, [0.0; 3], knots));
            assert!(apart(&r, &s, &ends), "nurbs {knots:?} from the end");
        }
        // started 1e-5 off the apex on s's side, r crosses s about 1.1e-5 out
        let off = [0.0, 1e-5, 0.0];
        assert!(!apart(&line(off, r1), &line([0.0; 3], s1), &starts));
    }

    /// The pin's `chain_law_map` test: 56 shares 1, 1/2, ... are each above zero, but their
    /// running sum rounds to the total before the last two, so some edge's shares have no
    /// width and it is refused; a placement over a quarter to three quarters of an edge
    /// running either way puts the law's ends half an edge's run either side.
    #[test]
    fn shares_that_round_together_are_refused() {
        let shares: Vec<f64> = (0..56).map(|i| scx_num::fmath::powi(2.0, -i)).collect();
        let total: f64 = shares.iter().sum();
        let mut run = 0.0;
        let mut refused = 0;
        for share in shares {
            let from = run / total;
            run += share;
            if place([0.0, 1.0], from, run / total).is_none() {
                refused += 1;
            }
        }
        assert!(refused > 0);
        assert_eq!(place([0.0, 1.0], 0.5, 0.5), None);
        assert_eq!(place([2.0, 4.0], 0.25, 0.75), Some((1.0, 4.0)));
        assert_eq!(place([4.0, 2.0], 0.25, 0.75), Some((5.0, -4.0)));
    }

    /// Bodies whose straight edges are held unevenly, cut for a law.
    mod shares {
        use std::sync::Arc;

        use scx_brep::op::{LawUnmapped, PlainCx};
        use scx_brep::{Brep, Document, EdgeId, EdgeShape};
        use scx_curve::Curve;
        use scx_num::budget::{Budget, Stop};
        use scx_num::cert::Proofs;
        use scx_num::fmath;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector2d::Point2;
        use scx_num::vector3d::Point3;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_surface::blend::{LawRound, Measure, Section};
        use scx_testkit::bodies::made::{self, Region, Segment, Span};

        use super::super::{Cut, cut};
        use crate::{BlendAsk, EdgeLaw, InsertError, Size};

        /// How the first piece of the asked edge is held.
        #[derive(Clone, Copy, Debug, PartialEq)]
        enum Held {
            /// As its line.
            Line,
            /// By a degree-one spline whose span `2^-50` wide holds its middle half.
            Fast,
            /// By a quadratic that stands still at its start.
            Still,
        }

        /// The box 3 long, its edge along x cut at `joint` (none where 3) and the part before it
        /// held as `held`.
        fn bar(joint: f64, held: Held) -> Brep {
            let doc = Document::default();
            let q = Point2::new;
            let c = [q(0.0, 0.0), q(3.0, 0.0), q(3.0, 3.0), q(0.0, 3.0)];
            let sides =
                (c.iter().zip(c.iter().cycle().skip(1))).map(|(a, b)| Segment::line(*a, *b));
            let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(3.0));
            let b = made::extrude(&region, &Frame::WORLD, span, &doc)
                .unwrap()
                .body;
            let mut draft = b.edit();
            let whole = along(&b)[0];
            if joint < 3.0 {
                let EdgeShape::Curve { curve, interval } = b.edge(whole).unwrap().shape() else {
                    panic!("a line")
                };
                let x = |t: f64| curve.point(t).x;
                let (lo, hi) = (interval.min(), interval.max());
                let t = lo + (hi - lo) * (joint - x(lo)) / (x(hi) - x(lo));
                draft.split_edge(whole, t).unwrap();
            }
            let b = draft.finish(&doc).unwrap().0;
            if held == Held::Line {
                return b;
            }
            let first = along(&b)[0];
            let start = b.edge(first).unwrap().start().point().x;
            let place = |x: f64| [if start == 0.0 { x } else { start - x }, 0.0, 0.0];
            let h = fmath::powi(2.0, -50);
            let half = 0.5 * joint;
            let (degree, knots, xs) = match held {
                Held::Fast => (
                    1,
                    vec![0.0, 0.0, h, 2.0 * h, 1.0, 1.0],
                    vec![0.0, half * h, half * (1.0 + 2.0 * h), joint],
                ),
                _ => (2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, joint]),
            };
            let points = xs.into_iter().map(place).collect();
            let n = NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, None).unwrap();
            let mut draft = b.edit();
            draft.edge_mut(first).unwrap().shape = EdgeShape::Curve {
                interval: n.domain(),
                curve: Curve::Nurbs(Arc::new(n)),
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            for f in b.faces() {
                draft
                    .write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
                    .unwrap();
            }
            draft.finish(&doc).unwrap().0
        }

        /// The edges along the bar's asked side, from x = 0.
        fn along(b: &Brep) -> Vec<EdgeId> {
            let on = |p: Point3| p.y.abs() < 1e-9 && p.z.abs() < 1e-9;
            let mut found: Vec<(f64, EdgeId)> = b
                .edges()
                .map(|e| (e.start().point(), e.end().point(), e.id()))
                .filter(|(p, q, _)| on(*p) && on(*q))
                .map(|(p, q, e)| (p.x.min(q.x), e))
                .collect();
            found.sort_by(|a, b| a.0.total_cmp(&b.0));
            found.into_iter().map(|f| f.1).collect()
        }

        /// The bar cut for the law of `radii` over `knots` from the asked side's end at x = `from`.
        fn cut_by(b: &Brep, from: f64, knots: &[f64], radii: &[f64]) -> Result<Cut, InsertError> {
            let at = Point3::new(from, 0.0, 0.0);
            let from = b.vertices().find(|v| (v.point() - at).length() < 1e-9);
            let radii: Vec<Length> = radii.iter().map(|&r| Length::from_mm(r)).collect();
            let law = EdgeLaw::bspline(
                Measure::Radius,
                LawRound::CrossSection,
                knots.len() - radii.len() - 1,
                knots,
                &radii,
                from.unwrap().id(),
            )
            .unwrap();
            let ask = BlendAsk {
                edges: along(b),
                size: Size::law(law),
                section: Section::Circle,
            };
            let doc = Document::default();
            Ok(cut(b, &[ask], &mut PlainCx::new().cx(&doc))?.unwrap())
        }

        /// Where the asked side's vertices lie, its two ends left out.
        fn inner(b: &Brep) -> Vec<f64> {
            let mut xs: Vec<f64> = along(b)
                .iter()
                .flat_map(|&e| b.edge(e).unwrap().ends())
                .map(|v| b.vertex(v).unwrap().point().x)
                .filter(|x| *x > 1e-9 && *x < 3.0 - 1e-9)
                .collect();
            xs.sort_by(f64::total_cmp);
            xs.dedup();
            xs
        }

        /// t2's edge (review 1227F), 2 long, half of it in a span `2^-50` wide in the parameter,
        /// and a line 1 long after it: a break at half the law lies half way along the whole, at
        /// 1.5, from either end; and one at three quarters of the edge alone at its three
        /// quarters. Each rests on the sampled length.
        #[test]
        fn a_break_lies_by_length_past_a_span_of_hardly_any_parameter() {
            let b = bar(2.0, Held::Fast);
            let knots = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
            for from in [0.0, 3.0] {
                let c = cut_by(&b, from, &knots, &[0.4, 0.4, 0.6, 0.6]).unwrap();
                let xs = inner(&c.body);
                assert!(xs.len() == 2 && c.mapped, "{from}: {xs:?}");
                assert!((xs[0] - 1.5).abs() < 1e-9 && xs[1] == 2.0, "{from}: {xs:?}");
            }
            let b = bar(3.0, Held::Fast);
            for (from, at) in [(0.0, 0.75), (3.0, 0.25)] {
                let knots = [0.0, 0.0, 0.0, at, 1.0, 1.0, 1.0];
                let c = cut_by(&b, from, &knots, &[0.4, 0.4, 0.6, 0.6]).unwrap();
                let xs = inner(&c.body);
                assert!(xs.len() == 1 && c.mapped, "{from}: {xs:?}");
                assert!((xs[0] - 2.25).abs() < 1e-9, "{from}: {xs:?}");
            }
        }

        /// A last (or first) piece of the law no longer than a point, running to a radius of its
        /// own, is refused by name, not left out: alone, and at a joint of two edges.
        #[test]
        fn a_piece_too_short_to_cut_is_refused_not_lost() {
            let g = 5e-10;
            let one = bar(3.0, Held::Line);
            let two = bar(1.0, Held::Line);
            let third = 1.0 / 3.0;
            for (b, knots, radii) in [
                (&one, vec![0.0, 0.0, 1.0 - g, 1.0, 1.0], vec![0.4, 0.4, 0.8]),
                (&one, vec![0.0, 0.0, g, 1.0, 1.0], vec![0.8, 0.4, 0.4]),
                (
                    &two,
                    vec![0.0, 0.0, third, third + g, 1.0, 1.0],
                    vec![0.4, 0.4, 0.8, 0.8],
                ),
            ] {
                let refused = cut_by(b, 0.0, &knots, &radii)
                    .err()
                    .map(|e| format!("{e:?}"));
                assert!(
                    refused.as_ref().is_some_and(|e| e.contains("LawBreaks")),
                    "{knots:?}: {refused:?}"
                );
            }
            // a short piece that is an edge of the body is cut
            let c = cut_by(&one, 0.0, &[0.0, 0.0, 0.99, 1.0, 1.0], &[0.4, 0.4, 0.8]).unwrap();
            assert!((inner(&c.body)[0] - 2.97).abs() < 1e-12);
        }

        /// The short piece of the law leaves its radius and comes back to it (0.4, 0.6 in its
        /// middle, 0.4), so it agrees with its neighbour at both its ends: refused all the same,
        /// at either end of an edge alone and on either side of a joint of two edges.
        #[test]
        fn a_short_piece_that_returns_to_its_radius_is_refused_not_lost() {
            let g = 1.0 / 2_147_483_648.0;
            let one = bar(3.0, Held::Line);
            let two = bar(1.0, Held::Line);
            let third = 1.0 / 3.0;
            let last = vec![0.4, 0.4, 0.4, 0.8, 0.4];
            let first = vec![0.4, 0.8, 0.4, 0.4, 0.4];
            let inside = vec![0.4, 0.4, 0.4, 0.8, 0.4, 0.4, 0.4];
            for (b, breaks, radii) in [
                (&one, vec![1.0 - g], &last),
                (&one, vec![g], &first),
                (&two, vec![third, third + g], &inside),
                (&two, vec![third - g, third], &inside),
            ] {
                let mut knots = vec![0.0; 3];
                knots.extend(breaks.iter().flat_map(|&k| [k, k]));
                knots.extend([1.0; 3]);
                for from in [0.0, 3.0] {
                    let refused = cut_by(b, from, &knots, radii)
                        .err()
                        .map(|e| format!("{e:?}"));
                    assert!(
                        refused.as_ref().is_some_and(|e| e.contains("LawBreaks")),
                        "{from} {breaks:?}: {refused:?}"
                    );
                }
            }
        }

        /// A break within a rounding of a joint, the law running gently on both its sides, is the
        /// joint: no edge is cut there.
        #[test]
        fn a_break_at_a_joint_is_the_joint() {
            let b = bar(1.0, Held::Line);
            for off in [0.0, 3e-10, -3e-10] {
                let knots = [0.0, 0.0, 1.0 / 3.0 + off, 1.0, 1.0];
                let c = cut_by(&b, 0.0, &knots, &[0.4, 0.6, 0.5]).unwrap();
                assert_eq!(inner(&c.body), [1.0], "{off}");
            }
        }

        /// An edge that stands still has no map; the middle of a bracket of its length moves the
        /// other edge's part of the law, so the body owes the length all the same.
        #[test]
        fn a_share_that_is_an_estimate_is_owed() {
            let b = bar(1.0, Held::Still);
            let knots = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
            let c = cut_by(&b, 0.0, &knots, &[0.4, 0.4, 0.6, 0.6]).unwrap();
            let xs = inner(&c.body);
            assert!((xs[1] - 1.5).abs() < 1e-8 && c.mapped, "{xs:?}");
            assert_eq!(c.not_mapped, [(along(&b)[0], LawUnmapped::NoSpeed)]);
        }
    }
}
