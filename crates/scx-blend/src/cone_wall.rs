// Written for solidcorex. Apache-2.0.
//! The round on a plane and a cone wall along a ruling, where the ball's rail leaves the
//! cone (row `PT17`, ruling (a) of 12-05; [`crate::RollWhy::ConeWall`] with no cause), and
//! the chamfer there (row `PF1290`): the run's face is then the chord between the rails of
//! the ball at the chamfer's offsets, and the region is written the same way.
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`): the round's sheet,
//! traced on the supports continued past their faces, is cut at the body's faces (the
//! creases) and sewn in.
//!
//! **Here**, as [`crate::crease_trim`] does for a chamfer: one Boolean, `B \ W`, where `W` is
//! the solid between the round and the edge. The chain is traced with both supports continued
//! past their faces from the start ([`crate::plan::plan_continuing`]), and `W` is written
//! exactly, as one draft with five faces:
//!
//! - the round: the run's face ([`crate::geom::square_ended`], the certified net the insert
//!   builds for the same run), its ends cut by the edge's end faces' planes;
//! - the two strips on the supports' own surfaces (the same surfaces as the body's faces, so
//!   the Boolean meets them as coincident), each between the edge's line and its rail; every
//!   pcurve exact ([`scx_surface::pcurve_of`]: a line on the plane, a conic through the cone's chart),
//!   the rail's the trace's own on its support;
//! - the two caps on those planes, each between the edge's end point, the rib and the rails'
//!   ends, bounded by the planes' sections of the supports (a line, a conic). An end face that
//!   is no plane leaves the cap square to the edge past it ([`past_end`], row
//!   `PF6026`), and the Boolean cuts the round at the face: only where the body is proved to
//!   have nothing in `W` past the end ([`nothing_past`]). Where it has (an end bowed out, or
//!   another part of the body there), `W` is first cut back by the end face's own surface,
//!   continued and proved to cross it as one sheet ([`crate::carried_end`], row `PF7157`).
//!
//! **A plate over the end's mouth** (row `PF11822`): a blend wider than the mouth leaves its supports
//! at the plate's underside, below where the end face carried on meets it. `W` is cut at that plane as
//! well ([`under`], [`ceiling`]), so the plate stays whole.
//!
//! `W` then lies between the end faces' planes as written, and is taken from the body (row
//! SD8: the caps once stood square to the edge past its ends and `W` was cut by the slab
//! between the end faces with a second Boolean; on the planes themselves that Boolean has
//! nothing to cut). The band must reach past both ends of the edge, the rails crossing both
//! planes. Where the ball's centres fold back on the edge itself the refusal stands
//! ([`crate::WallCause::Folds`]); where they fold back past an end (in the WR-609 reach the
//! trace would run past it), the band ends at the fold, so the march past that end stops
//! `MARCH_TO` of the way to it.
//!
//! **Two rounds that turn at a vertex** (row `PF9582`: the uprights where a bore tapered both
//! ways from its middle cuts a block's side). Neither ends on a face of its own there: the end
//! face is the other round's cone. Where the two regions are mirror images in the plane through
//! the vertex halving the turn ([`mitred`], decided from the plane, the two cones and the sizes
//! before anything is traced), each is capped on that plane, as [`crate::crease`] caps two
//! rounds between planes: they lie on either side of it, back to back, and each round runs up
//! to the crease the two meet along (the pin's mitred corner, its sheets trimmed at the
//! creases). Both are cut on the plane through the vertex itself, and once both are written
//! their supports are proved mirrored as far as either region reaches ([`back_to_back`]). Two
//! that are no mirror images are not built here.
//!
//! **Two chamfers that turn at a vertex** (the rim of a pocket beside a thin wall, its faces nets)
//! are capped on that plane too, whatever their three faces are: nothing is read off the faces
//! ([`Alike::Taken`]). Both regions are written up to the plane, proved to have nothing in common
//! ([`back_to_back`]) and taken away, and then nothing may be left of either's cap
//! ([`caps_left`]): the two sheets then meet along the plane all the way, without a step. Where a
//! part of a cap is left (walls that lean unlike each other), the corner is not built here.
//!
//! **A round that ends where its edge runs on smoothly** (row `PF9703`: one of those uprights
//! alone) is capped through its edge's end there as a round that stays on its faces is ([`smooth_end`]).
//!
//! The strips and caps are exact. The round is the insert's net, certified, or sampled where
//! the caller samples: its rails then record what they owe, as the insert's do.
//! A chamfer's net, held along its faces' sections, is sampled in every mode
//! (`Owed::ChamferAlong`): the edges of its face on the body carry that record too.

use scx_bodyq::{PointClass, classify_point};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, VertexId};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Basis, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::{Blend, Section};
use scx_surface::{Closed, Cone, Hulls, Plane, Surface};

use crate::balance::nested;
use crate::carry_on::{stopped, stops};
use crate::crease::ceiling;
use crate::crease::over_ends::{self, Reach, Star};
use crate::crease_trim::{Creased, Cut, end_plane};
use crate::geom::Off;
use crate::on_edge::EndCut;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, closed_region};
use crate::{
    Bend, BlendAsk, CornerKind, FaceEnd, FaceRail, GeomError, InsertError, MadeFace, Plan,
    PlanError, Planned, Rib,
};

/// Where centres fold back past an end, how far the march runs on past that end, as a share
/// of the way to the fold (the trace ends short of the fold, where the band ends).
const MARCH_TO: f64 = 0.75;

/// The solid `W` of one edge ([`tool`]) and what is made of it.
struct Tool {
    body: Brep,
    /// The round's face on `body`, or its pieces where an end cuts it.
    rounds: Vec<FaceId>,
    /// Where an end is cut by the body's own end face ([`cut_back`]): how far `body`'s surfaces
    /// are from the faces the solid has, and what that distance owes.
    carried: Option<(f64, Option<Basis>)>,
    /// The edge it is made along.
    edge: EdgeId,
    /// The blend of its run.
    blend: Blend,
    /// The box about `body`.
    held: Extent3d,
    /// From the edge's one end to the other, both on the caps.
    run: Vec3,
    /// The ends at which it is capped on the mitre with the round it turns into there.
    turns: Vec<Mitred>,
    /// The faces of `body` on the mitres nothing may be left of ([`Alike::Taken`]).
    met: Vec<FaceId>,
    /// The ends it runs on past, their faces more than one, each with the first of them and where `W`
    /// may stand there.
    over: Vec<(FaceId, Reach)>,
    /// What a held chamfer's sampled rails owe, and how far they are off (row `PF1992`).
    sampled: Option<(Basis, f64)>,
}

/// The body less the rounds of `plan`'s edges (the module docs), one region `W` an edge; the
/// centres of a lone edge fold back at the edge parameter `fold` where given. `None` where a
/// round is not built here (the crease's refusal then stands): a chain of more than one edge,
/// a fold on the edge or beside other edges, a region that is not made ([`tool`]), or a
/// Boolean stage that does not read one yet. Nothing is tried again: each `None` is the one
/// answer.
///
/// `through`: the end the crease trim was asked to run on through (row `PF14120`), on a convex curved
/// end face that is smooth with a face of the edge: `W` runs on past the part there, where a round
/// that ends by itself at such a vertex is capped flat ([`smooth_end`]).
///
/// `held`: a chord must be one the trace holds along both faces ([`crate::Size::held_law`], rows `PF1992`
/// and `PF9050`), whatever its walls. Asked where a net wall brought the request here, and wherever
/// it has more than one edge (row `PF6003`).
///
/// **More than one edge** (row `PF6003`, two rims of a slit chamfered at once): every region is
/// made on `body` as it stands, so they are taken only where no two come within the zone of
/// each other ([`apart`]): what one takes away then changes nothing another was made from. Two
/// capped on one mitre ([`back_to_back`]) lie on either side of its plane and share only that
/// cap. Regions not proved one or the other are not built.
///
/// # Errors
///
/// A spent budget or a stop; [`InsertError::BreaksThrough`] where a region opens other air
/// ([`crate::room::opened`]).
pub(crate) fn cone_wall(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    (fold, through): (Option<(f64, Point3)>, Option<VertexId>),
    held: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let chains = plan.chains();
    let alone = chains.len() == 1;
    let held = held || !alone;
    // several edges: no fold (whose it is is not said), and each region taken away
    if !alone && (fold.is_some() || chains.iter().any(|c| c.bend() != Bend::Convex)) {
        return Ok(None);
    }
    let mut tools: Vec<Tool> = Vec::with_capacity(chains.len());
    let (zone, tol) = (
        cx.doc.resolution().zone().mm(),
        cx.doc.resolution().approx().mm(),
    );
    for planned in chains {
        let Some(made) = tool(
            body,
            (plan, planned),
            asks,
            (fold, through),
            held,
            budget,
            cx,
        )?
        else {
            return Ok(None);
        };
        for t in &tools {
            if !apart(t, &made, zone)
                && !back_to_back(t, &made, tol, budget, cx)?
                && !apart_across(t, &made, zone, budget, cx.stop)?
            {
                return Ok(None);
            }
        }
        tools.push(made);
    }
    take(body, plan, asks, (&tools, through), budget, cx)
}

/// Whether the regions of two edges are proved more than `zone` apart: by their boxes, or by the
/// ranges of their faces along the line between the boxes' middles, or along that line square to
/// either's edge. Boxes on the world's axes alone answer by how the body is turned (row `PF9155`):
/// two upright regions 11 apart and 19 long are apart as they stand, and their boxes meet once the
/// block is tilted. The line between the middles alone answers so too where the regions are long
/// beside their distance (a narrow pocket's two long rims, 58 long and 3 apart): it leans along
/// them once the pocket is tilted.
// perf: one range of each face of the two regions along up to three lines, only where their boxes
// meet
fn apart(a: &Tool, b: &Tool, zone: f64) -> bool {
    if scx_num::certified::above(a.held.min_distance_squared(&b.held), zone * zone) {
        return true;
    }
    let between = b.held.mid() - a.held.mid();
    let square = |t: &Tool| {
        let run = t.run.normalized()?.as_vec();
        Some(between - run * between.dot(run))
    };
    [Some(between), square(a), square(b)]
        .into_iter()
        .filter_map(|way| Some(way?.normalized()?.as_vec()))
        .any(|way| parts(a, b, way, zone))
}

/// Whether the unit `way` proves all of `b` more than `zone` farther along it than `a`: by the ranges of
/// their faces.
fn parts(a: &Tool, b: &Tool, way: Vec3, zone: f64) -> bool {
    let over = |t: &Tool| {
        t.body
            .faces()
            .map(|f| f.surface().range_along(way, f.uv_cover()?))
            .reduce(|m, r| Some(m?.hull(r?)))
            .flatten()
    };
    over(a).zip(over(b)).is_some_and(|m| farther(m, zone))
}

/// Whether the second of two ranges along one unit way lies more than `zone` past the first.
fn farther((a, b): (Ivl, Ivl), zone: f64) -> bool {
    // (the way is a unit vector to rounding)
    scx_num::certified::above((b - a).lo, zone * (1.0 + 1e-12))
}

/// [`apart`] along the normals of the faces of either region, each at the middle of its face: two regions
/// that run beside each other on a narrow rib, nearer than they are wide (row PF13414). The line between
/// the middles of their boxes leans off the way across once the part is tilted, by more than the gap.
///
/// A net is read by its control points along the way too: a round's partials, boxed on the world's axes
/// with its weights, spread over its length by far more than the gap once the part is tilted.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each face and each span of its net, before its hulls are made and
/// again before all are read along one normal.
// perf: one range of each face of the two along each face's normal, and its net's hulls made once, only
// for two that were refused before
fn apart_across(
    a: &Tool,
    b: &Tool,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let spans = |s: &Surface| {
        s.exact_net().map_or(0, |n| {
            let along = |axis| n.knots(axis).len();
            along(ParamAxis::U) * along(ParamAxis::V)
        })
    };
    let all = a.body.faces().chain(b.body.faces());
    let once = all.map(|f| 1 + spans(f.surface()) as u64).sum();
    budget.charge(once)?;
    let read = |t: &Tool| {
        let faces = t.body.faces().map(|f| {
            let (s, uv) = (f.surface().clone(), f.uv_cover()?);
            // the hulls hold no point past the net
            let on_net = s.exact_net().is_some_and(|n| {
                let d = n.domain();
                d.contains_point(uv.min(), 0.0) && d.contains_point(uv.max(), 0.0)
            });
            let hulls = on_net.then(|| s.hulls_over(&uv)).flatten();
            Some((s, uv, hulls))
        });
        faces.collect::<Option<Vec<_>>>()
    };
    let Some((one, two)) = read(a).zip(read(b)) else {
        return Ok(false);
    };
    let over = |faces: &[(Surface, Extent2d, Option<Hulls>)], way: Vec3| {
        let ranges = faces.iter().map(|(s, uv, hulls)| {
            let own = s.range_along(way, *uv)?;
            let net = hulls.as_ref().and_then(|h| {
                let cells = (0..).map_while(|k| h.get(k));
                cells.map(|c| c.range_along(way)).reduce(Ivl::hull)
            });
            Some(net.map_or(own, |r| own.narrowed(r)))
        });
        ranges.reduce(|m, r| Some(m?.hull(r?))).flatten()
    };
    let between = b.held.mid() - a.held.mid();
    for (s, uv, _) in one.iter().chain(&two) {
        stop.check()?;
        budget.charge(once)?;
        let Some(way) = s.normal(uv.mid(), [Approach::Above; 2]) else {
            continue;
        };
        let way = way.as_vec();
        let way = if way.dot(between) < 0.0 { -way } else { way };
        if over(&one, way)
            .zip(over(&two, way))
            .is_some_and(|m| farther(m, zone))
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The face of `run` whose surface run on holds a foot although the face goes on over a smooth edge
/// onto another surface before it, with that edge, `None` for one not told; `None` where neither
/// foot has gone so. Read at the edge's middle alone, and past a first smooth edge within sixteen
/// zones of the picked one not at all: a partial safeguard, no proof that the blend is the one asked.
///
/// Both supports are continued past their faces from the start, so the region of such a blend is not
/// the one asked (row `PF9530`): a chamfer's distance is along the faces (ruling D59), and a ball there touches
/// the surface where the body no longer has it. 2.303835 on past two arcs of r 2 written as nets, which
/// end at 2.094395 on a flat, and 0.941490 on the other wall took 13.905108 for 13.810112, and a round of 3 past
/// arcs of 4 14.905457 for 11.710994. [`crate::crease`] refuses both between analytic faces.
///
/// # Errors
///
/// The budget's and the stop's.
// perf: for a blend on a wall no closed form takes only: a foot read on each face at the edge's middle, and
// the face's edges met with four bounds
fn foot_past_smooth(
    body: &Brep,
    run: &crate::trace::Run,
    size: &crate::Size,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, Option<EdgeId>)>, InsertError> {
    use crate::angle_feet::Passed;
    let e = run.lead();
    let Some(EdgeShape::Curve { interval, .. }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(None);
    };
    let sides = run.blend().supports().iter().zip(run.faces());
    for ((support, face), [lo, hi]) in sides.zip(run.rails()) {
        let Some(rail) = Extent1d::new(lo, hi) else {
            return Ok(Some((face, None)));
        };
        let uv = support
            .rail()
            .point(interval.mid().clamp(rail.min(), rail.max()));
        let s = support.surface();
        let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
            return Ok(Some((face, None)));
        };
        let foot = (s.point(uv), n.as_vec());
        match crate::angle_feet::passed(body, e, face, foot, size.scale().mm(), budget, stop)? {
            Passed::Nothing => {}
            Passed::Smooth(over) => return Ok(Some((face, Some(over)))),
            Passed::Untold => return Ok(Some((face, None))),
        }
    }
    Ok(None)
}

/// The body less every one of `tools`, one Boolean each in plan order, their changes composed
/// into one edit of `body` (tool `i`'s region is its operand `i + 1`).
///
/// # Errors
///
/// As [`cone_wall`].
fn take(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    (tools, through): (&[Tool], Option<VertexId>),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    for (chain, (t, planned)) in tools.iter().zip(plan.chains()).enumerate() {
        budget.charge(1)?;
        cx.stop.check()?;
        // perf: the op is 1.7-2.7x the pin's on the cone-wall rounds and chamfers (5.2x at turn
        // 0.2 r 2), release op-only counts after row SD8's caps on the end faces' planes (7-8%
        // less than with the slab's Boolean); the rest is the certified net and this Boolean's
        // proofs (docs/13 "The cone-wall round's Boolean B \ W"; SD8, PF1231)
        let done = match crate::set_aside::cut(&at, t.edge, &t.body, budget, cx) {
            Ok(done) => done,
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Err(_) => return Ok(None),
        };
        let done = done.ok_or(InsertError::InTheWay { edge: t.edge })?;
        // held to the crease trim's checks of what a cut leaves: something, in no more pieces,
        // and no other air opened
        let left = crate::crease::solids(&done.body);
        if left == 0 || left > crate::crease::solids(&at) {
            return Ok(None);
        }
        if let Some(refused) = crate::room::opened(
            body,
            (&at, changes.as_ref()),
            (t.edge, planned.ask()),
            None,
            &done.body,
            &done.changes,
        ) {
            return Err(refused);
        }
        // nor may a region run on past its end change a face farther off, or a piece of the edge
        // there that nobody picked
        if !t.over.is_empty()
            && crate::crease::strays_past(
                body,
                (&at, changes.as_ref()),
                (plan, chain, asks),
                (t.edge, &t.over, through),
                &done,
                cx.doc.resolution().approx().mm(),
                budget,
                cx.stop,
            )?
        {
            return Ok(None);
        }
        // what the Boolean states of the edges it made is of the surfaces it met them on
        let result = match t.carried {
            Some((carried, rests)) => {
                let Some(b) =
                    crate::carried_end::restated(done.body, &done.changes, carried, rests, *cx.doc)
                else {
                    return Ok(None);
                };
                b
            }
            None => done.body,
        };
        let k = u32::try_from(chain + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(k)
            } else {
                o
            }
        };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &result, renumber),
        });
        at = result;
    }
    if caps_left(changes.as_ref(), tools) {
        return Ok(None);
    }
    let table: Vec<(&[FaceId], EdgeId)> = tools
        .iter()
        .map(|t| (t.rounds.as_slice(), t.edge))
        .collect();
    let (changes, rounds) = crate::crease::own_pieces(changes.unwrap_or_default(), &table);
    let mut made = Vec::with_capacity(tools.len());
    for (chain, (t, planned)) in tools.iter().zip(plan.chains()).enumerate() {
        let before = made.len();
        made.extend(
            changes
                .faces
                .created
                .iter()
                .filter(|(f, os)| rounds.contains(f) && os.contains(Origin::Edge(t.edge)))
                .map(|(f, _)| MadeFace {
                    wedge: None,
                    face: *f,
                    edge: t.edge,
                    chain,
                    ask: planned.ask(),
                    blend: crate::MadeBlend::Rolled(t.blend.clone()),
                }),
        );
        let Some(new) = made.get(before..).filter(|m| !m.is_empty()) else {
            return Ok(None);
        };
        if let Some((basis, far)) = t.sampled {
            let Some(b) = crate::crease_sheet::record_sampled(&at, basis, far, new, cx)? else {
                return Ok(None);
            };
            at = b;
        }
    }
    Ok(Some((at, changes, made, Vec::new())))
}

/// Whether a part of a cap two regions were to meet on is left on the body once every one of
/// `tools` is taken ([`Alike::Taken`]), `changes` theirs in [`take`]'s numbers.
fn caps_left(changes: Option<&Changes>, tools: &[Tool]) -> bool {
    let caps: Vec<Origin> = (1..)
        .zip(tools)
        .flat_map(|(k, t)| {
            let of = move |f: &FaceId| Origin::Operand(Operand::from_raw(k), Entity::Face(*f));
            t.met.iter().map(of)
        })
        .collect();
    let left = |os: &scx_brep::Origins| caps.iter().any(|c| os.contains(*c));
    changes.is_some_and(|c| {
        c.faces.created.iter().any(|(_, os)| left(os))
            // (a piece of a cap taken into a face beside it is left too)
            || (c.faces.merged.iter()).any(|m| m.taken.iter().any(|o| caps.contains(o)))
    })
}

/// The region `W` of `planned`'s one edge (the module docs), its centres folding back at the
/// edge parameter `fold` where given; `None` where it is not made: a chain of more than one
/// edge, a fold on the edge, an end past which `W` is neither proved to meet nothing
/// ([`nothing_past`]) nor cut back by the end face as one sheet ([`cut_back`]), no trace across both end faces' planes, or a piece that does not build.
///
/// # Errors
///
/// A spent budget or a stop.
fn tool(
    body: &Brep,
    (plan, planned): (&Plan, &Planned),
    asks: &[BlendAsk],
    (fold, through): (Option<(f64, Point3)>, Option<VertexId>),
    held: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Tool>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let [link] = planned.chain().links() else {
        return Ok(None);
    };
    let Some(edge) = link.pieces().single() else {
        return Ok(None);
    };
    // the edge's own ask: the trace below continues this edge's faces, no other's
    let Some(ask) = asks.get(planned.ask()) else {
        return Ok(None);
    };
    // the trace holds a chamfer of distances along both its faces, however they bend
    // ([`crate::Size::held_law`], row `PF9050`); any other chord stands on a wall of the edge's middle
    if held && ask.section == Section::Chord && !ask.size.held_law(ask.section) {
        return Ok(None);
    }
    let whole = asks;
    let asks = [BlendAsk {
        edges: vec![edge],
        ..ask.clone()
    }];
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let &[fa, fb] = fins.as_slice() else {
        return Ok(None);
    };
    let [v0, v1] = e.ends();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let (ts, te) = (interval.min(), interval.max());
    // centres that fold back on the edge itself leave part of it with no ball: refused
    if fold.is_some_and(|(t, _)| ts <= t && t <= te) {
        return Ok(None);
    }
    // centres that fold back past an end, but before their ball has left the body through
    // that end's face (the fold's centre on the edge's side of the end face's plane): the
    // body by that face has no ball, so there is no round to build; refused at once, before
    // any trace (decided from the centre in closed form, no tolerance)
    if let Some((t, centre)) = fold {
        let (v, chain_faces) = (if t < ts { v0 } else { v1 }, [fa, fb]);
        let keep = curve.point(0.5 * (ts + te));
        match end_plane(body, v, &chain_faces, keep) {
            Some(c) if (centre - c.at).dot(c.normal) < 0.0 => {}
            _ => return Ok(None),
        }
    }
    let fold = fold.map(|(t, _)| t);
    // centres that fold back past an end (in the reach the trace runs past it): the band
    // ends at the fold, so the march past that end stops short of it
    let to = [
        fold.filter(|t| *t < ts).map(|t| ts - MARCH_TO * (ts - t)),
        fold.filter(|t| *t > te).map(|t| te + MARCH_TO * (t - te)),
    ];
    let past = match crate::plan::plan_continuing(
        body,
        &asks,
        [fa, fb],
        to,
        tolerance,
        budget,
        cx.stop,
        plan.reads(cx.settings.proofs),
        cx.promotes(),
    ) {
        Ok(p) => p,
        Err(err @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
            return Err(InsertError::Plan(err));
        }
        Err(_) => return Ok(None),
    };
    let [chain] = past.chains() else {
        return Ok(None);
    };
    let Some(trace) = chain.trace() else {
        return Ok(None);
    };
    let [run] = trace.runs() else {
        return Ok(None);
    };
    let Some(spine) = run.blend().spine().single().cloned() else {
        return Ok(None);
    };
    if let Some((face, over)) = foot_past_smooth(body, run, &ask.size, budget, cx.stop)? {
        let chain = plan.chains().iter().position(|c| core::ptr::eq(c, planned));
        let (Some(over), Some(chain)) = (over, chain) else {
            return Ok(None);
        };
        // the crease's own refusal of this blend between analytic faces
        return Err(InsertError::Unrolled {
            overflow: Box::new(crate::Overflow::Off { chain, edge, face }),
            why: crate::RollWhy::Rollover { edge: over },
        });
    }
    // the band must run past both ends of the edge: where the ball's centres fold back short
    // of an end the trace ends there, and the round is not built
    let rails = run.rails();
    let [[a_lo, a_hi], [b_lo, b_hi]] = rails;
    let lo = a_lo.max(b_lo);
    let hi = a_hi.min(b_hi);
    if !(lo < ts && hi > te) {
        return Ok(None);
    }
    // the caps on the edge's end faces' planes, at its ends (row SD8), each normal along
    // the edge: the start's toward the edge, the end's away from it
    let mut chain_faces: Vec<FaceId> = fins.clone();
    chain_faces.extend(run.faces());
    let keep = curve.point(0.5 * (ts + te));
    // at an end face that is not a plane, square to the edge past it ([`past_end`])
    let mut caps = Vec::with_capacity(2);
    let mut run_on = Vec::new();
    let mut turns = Vec::new();
    // the ends capped where the edge runs on smoothly
    let mut smooth_at = Vec::new();
    // the ends `W` runs on past, their faces more than one
    let mut over: Vec<Over> = Vec::new();
    for (v, t, way) in [(v0, ts, -1.0), (v1, te, 1.0)] {
        if plan.corner(v).map(crate::Corner::kind) == Some(CornerKind::Turn) {
            let Some(m) = mitred(body, plan, planned, whole, (v, tol), budget, cx.stop)? else {
                return Ok(None);
            };
            // where the edge's own line stands on the shared plane: its end is only within the
            // zone of the vertex
            let Some(on) = m.station(&spine, t, tol) else {
                return Ok(None);
            };
            caps.push((on, m.cut));
            turns.push(m);
            continue;
        }
        // where the edge runs on smoothly the round ends on the same cap as one that stays on
        // its faces ([`crate::corner::smooth_cap`]), through the vertex
        if planned.bend() == Bend::Convex {
            let size = ask.size.scale().mm();
            let smooth = smooth_end(
                body,
                (plan, run),
                (v, way),
                (&spine, t),
                (size, tol),
                budget,
                cx.stop,
            )?;
            // but at the end the trim was asked to run on through, a flat cap would leave a step there
            if smooth.is_some() && through == Some(v) {
                let Some(star) = over_ends::star(body, edge, v, budget, cx.stop)? else {
                    return Ok(None);
                };
                if !over_ends::convex_end(body, v, &star.edges, size, budget, cx)? {
                    return Ok(None);
                }
                let within = if way < 0.0 { lo } else { hi };
                let Some(cap) = past_body(body, &spine, (t, way, within), size) else {
                    return Ok(None);
                };
                over.push(Over {
                    vertex: v,
                    star,
                    way,
                    from: t,
                    to: cap.0,
                });
                caps.push(cap);
                continue;
            }
            if let Some(c) = smooth {
                caps.push((t, c));
                smooth_at.push(v);
                continue;
            }
        }
        let cap = match end_plane(body, v, &chain_faces, keep) {
            Some(c) => Some((t, c)),
            None if planned.bend() == Bend::Convex
                && crate::crease_trim::end_face(body, v, &chain_faces).is_some() =>
            {
                let feet = |t: f64| {
                    let supports = run.blend().supports().each_ref();
                    supports.map(|s| s.surface().point(s.rail().point(t)))
                };
                let square = past_end(
                    &spine,
                    &End {
                        t,
                        way,
                        feet: feet(t),
                        within: [lo, hi],
                    },
                );
                let to = if way < 0.0 { lo } else { hi };
                // about as far as `W` reaches from the edge past the end, read at two stations: it
                // chooses the cap, and nothing rests on it (a rail may bow out between them)
                let wide = [t, to]
                    .iter()
                    .flat_map(|t| feet(*t).map(|q| spine.point(*t).distance(q)))
                    .fold(0.0, f64::max);
                let sheet = end_sheet(
                    body,
                    v,
                    &chain_faces,
                    (curve, *interval, tol),
                    (t, to),
                    (wide, feet(t)),
                    budget,
                    cx,
                )?;
                // the cap stands past what the end face holds out past the edge's end there
                let cap = match (square, &sheet) {
                    (Some(c), Some(s)) if (c.0 - t).abs() <= s.reach => s.cap(&spine, way),
                    (None, Some(s)) => s.cap(&spine, way),
                    (c, _) => c,
                };
                run_on.push((t, way, sheet.map(|s| s.cut)));
                cap
            }
            // an end on several faces, every edge there convex or smooth (row PF13001): the part
            // lies behind all of them, so `W` runs on past the part, and the Boolean cuts the
            // round at each face
            None if planned.bend() == Bend::Convex => {
                let size = ask.size.scale().mm();
                match over_ends::star(body, edge, v, budget, cx.stop)? {
                    Some(star)
                        if star.ends.len() > 1
                            && over_ends::convex_end(body, v, &star.edges, size, budget, cx)? =>
                    {
                        let within = if way < 0.0 { lo } else { hi };
                        let cap = past_body(body, &spine, (t, way, within), size);
                        if let Some((to, _)) = cap {
                            over.push(Over {
                                vertex: v,
                                star,
                                way,
                                from: t,
                                to,
                            });
                        }
                        cap
                    }
                    _ => None,
                }
            }
            None => None,
        };
        let Some(cap) = cap else {
            return Ok(None);
        };
        caps.push(cap);
    }
    let &[(t0, p0), (t1, p1)] = caps.as_slice() else {
        return Ok(None);
    };
    let stations = [t0, t1];
    // each cap's plane and each rail's crossing of it
    let mut frames = Vec::with_capacity(2);
    // the edge's own ends there
    let mut tips = Vec::with_capacity(2);
    // per station, each rail's crossing
    let mut crossings: Vec<f64> = Vec::with_capacity(4);
    for (t, dir, v) in [(t0, p0.normal, v0), (t1, -p1.normal, v1)] {
        // two mitred rounds are cut, sectioned and capped on one plane, through the vertex they
        // share
        let turn = turns.iter().find(|m| m.vertex == v);
        let Some((tip, frame)) = capped_at(&spine, t, dir, turn) else {
            return Ok(None);
        };
        let through = frame.origin();
        tips.push(tip);
        frames.push(frame);
        for (s, [r_lo, r_hi]) in run.blend().supports().iter().zip(rails) {
            let rail = |t: f64| s.surface().point(s.rail().point(t));
            // a rail whose foot at `t` stands on the plane already ends at `t` itself, where the
            // spine has a knot: a crossing solved for comes a rounding beside it, and the rail
            // then keeps a hair of its next span, which turns on the spot (row PF9187)
            if smooth_at.contains(&v) && r_lo <= t && t <= r_hi && on_plane(rail(t), frame, tol) {
                crossings.push(t);
                continue;
            }
            // settled to rounding: the rail's end there is a vertex on the cap's plane
            let spans = run.spans().iter().map(scx_surface::blend::RailSpan::t);
            let Some(c) = crate::corner::crossing_in_spans(rail, (through, dir), t, spans, tol)
            else {
                return Ok(None);
            };
            if !(r_lo <= c && c <= r_hi) {
                return Ok(None);
            }
            crossings.push(c);
        }
    }
    let (&[f0, f1], &[tip0, tip1]) = (frames.as_slice(), tips.as_slice()) else {
        return Ok(None);
    };
    let tips = [tip0, tip1];
    let &[c00, c01, c10, c11] = crossings.as_slice() else {
        return Ok(None);
    };
    let (Some(o0), Some(o1)) = (Extent1d::new(c00, c10), Extent1d::new(c01, c11)) else {
        return Ok(None);
    };
    let Some(res) = Resolution::new(tolerance * 2.0) else {
        return Ok(None);
    };
    // where an end's own surface may cut `W` the net's distance shares the tolerance with the
    // continuations' and the crossing's move: it is asked for half
    // perf: a net of about 2^(1/4) as many spans, on a body with such an end only
    let fit = if run_on.iter().any(|(_, _, sheet)| sheet.is_some()) {
        0.5 * tol
    } else {
        tol
    };
    let [s0, _] = run.faces();
    let face = match crate::geom::square_ended(
        body,
        run,
        [(v0, s0, f0), (v1, s0, f1)],
        [o0, o1],
        fit,
        res,
        budget,
        cx.stop,
    ) {
        Ok(f) => f,
        Err(GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(GeomError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let (FaceEnd::Capped { rib: rib0, .. }, FaceEnd::Capped { rib: rib1, .. }) =
        (&face.ends()[0], &face.ends()[1])
    else {
        return Ok(None);
    };
    let supports: Vec<Surface> = run
        .faces()
        .iter()
        .filter_map(|f| body.face(*f).map(|x| x.surface().clone()))
        .collect();
    // a NURBS support as the same surface over a domain holding its rail (PF1302)
    let mut continued = Vec::with_capacity(supports.len());
    // the most a support's continuation moved it: the ends' share the tolerance with it
    let mut moved: f64 = 0.0;
    for (s, r) in supports.iter().zip(face.rails()) {
        let Some((c, by)) = continued_net(s, r, tol) else {
            return Ok(None);
        };
        moved = moved.max(by);
        continued.push(c);
    }
    let supports = continued;
    let Some((off, stands)) =
        rails_off(&face, &supports, cx.settings.proofs, tol, budget, cx.stop)?
    else {
        return Ok(None);
    };
    let Some(along) = along_edge(&spine, stations, tips) else {
        return Ok(None);
    };
    let pieces = Pieces {
        spine: &spine,
        along: &along,
        tips,
        frames: [f0, f1],
        mitres: [v0, v1].map(|v| turns.iter().any(|m| m.vertex == v)),
        supports: &supports,
        round: face.surface(),
        rails: face.rails(),
        off,
        sampled: face.sampled(),
        ribs: [rib0, rib1],
        mid: 0.5 * (ts + te),
        res: cx.doc.resolution(),
        tol,
        doc: cx.doc,
    };
    let Some(sections) = sections(&pieces, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(on_nets) = net_pcurves(&pieces, &sections, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(written) = write(&pieces, sections, &on_nets) else {
        return Ok(None);
    };
    let Written {
        body: w,
        round,
        caps: capped,
        inside: beside,
    } = written;
    // past an end face that is no plane `W` runs on: what it meets there is proved first
    let [r0, r1] = face.rails();
    // the ends the body reaches past, each with the sheet that cuts `W` back there
    let mut end_cuts: Vec<CapCut> = Vec::new();
    for (t, way, sheet) in run_on {
        let (Some(out), Some(held)) = (spine.tangent_dir(t, Approach::Above), w.bounding_box())
        else {
            return Ok(None);
        };
        let cap = if way < 0.0 { t0 } else { t1 };
        // a point of `W` between the end and the cap: beside the edge, short of the round
        let m = 0.5 * (t + cap);
        let e = spine.point(m);
        let chord = r0.curve().point(m) + (r1.curve().point(m) - r0.curve().point(m)) * 0.5;
        let inside = e + (chord - e) * 0.2;
        let end = (spine.point(t), out.as_vec() * way);
        let near = if way < 0.0 { capped[0] } else { capped[1] };
        if cap_past(&w, near, end, budget, cx)?
            && nothing_past(body, &held, end, inside, budget, cx)?
        {
            continue;
        }
        let Some(cut) = sheet else {
            return Ok(None);
        };
        end_cuts.push((cut, (spine.point(cap), out.as_vec())));
    }
    // where `W` runs on past several faces its cap is proved past the body, and those faces to stand
    // clear of its section on the way there
    let mut passed = Vec::with_capacity(over.len());
    for o in over {
        let (Some(out), Some(held)) = (spine.tangent_dir(o.to, Approach::Above), w.bounding_box())
        else {
            return Ok(None);
        };
        let at = |back: f64| {
            let size = ask.size.scale().mm();
            let [run] = spine.jet::<1>(o.to, Approach::Above).d;
            o.to - o.way * back * CAP_ROOM * size / run.length()
        };
        let end = (spine.point(at(0.5)), out.as_vec() * o.way);
        let m = at(0.25);
        let e = spine.point(m);
        let chord = r0.curve().point(m) + (r1.curve().point(m) - r0.curve().point(m)) * 0.5;
        let inside = e + (chord - e) * 0.2;
        let near = if o.way < 0.0 { capped[0] } else { capped[1] };
        if !(cap_past(&w, near, end, budget, cx)?
            && nothing_past(body, &held, end, inside, budget, cx)?)
        {
            return Ok(None);
        }
        let rails = [r0.curve(), r1.curve()];
        let middle = spine.point(0.5 * (ts + te));
        let Some(reach) = o.reach(body, &spine, rails, middle, tol, budget, cx.stop)? else {
            return Ok(None);
        };
        // the crease trim's own refusal of such an end names the face
        let faces = o.star.ends.iter().copied();
        if (reach.leaning(body, faces, budget, cx.stop)?).is_some() {
            return Ok(None);
        }
        passed.push((o.star.first, reach));
    }
    // the rails' distances from the supports the body has: each continuation's and each rail's
    // own share the tolerance with the ends', the rails' as they are read. The edges state all that
    // the trace states of the rails, as their uses in `W` do: more than they are off
    let carried = moved + off.iter().flatten().copied().fold(0.0, f64::max);
    let (w, rounds, carried) = if end_cuts.is_empty() {
        (w, vec![round], None)
    } else {
        let Some(cut) = cut_back(
            body,
            &w,
            (round, capped, tol - (moved + stands)),
            (&end_cuts, beside),
            budget,
            cx,
        )?
        else {
            return Ok(None);
        };
        // the rails' distances owe what the rails do: `W` states those of its uses only
        let rests = cut
            .0
            .edges()
            .filter_map(|e| e.accuracy().map(|r| r.basis))
            .chain(face.sampled())
            .filter(|b| b.owes().is_some())
            .reduce(Basis::join);
        (cut.0, cut.1, Some((carried + cut.2, rests)))
    };
    // a plate over the end's mouth stays whole: `W` ends where the rails leave their supports too
    let [s0, s1] = run.faces();
    let mut cut = (w, rounds);
    for (v, t) in [(v0, ts), (v1, te)] {
        let on = [(s0, r0.curve().point(t)), (s1, r1.curve().point(t))];
        let grows = match run.blend().size() {
            scx_surface::blend::Size::Law(law) if law.varies() => {
                let long = body
                    .edge(edge)
                    .map_or(0.0, |e| (e.end().point() - e.start().point()).length());
                // the law's parameter runs evenly along a straight edge, the only kind asked
                let step = (te - ts) / long * if v == v0 { -1.0 } else { 1.0 };
                ceiling::Grows::With(law, t, step)
            }
            _ => ceiling::Grows::No,
        };
        match ceiling::past_support(body, edge, v, (on, grows), &cut.0, tol, budget, cx)? {
            Ok(Some(past)) => {
                let Some(c) = under(cut, past, (face.surface(), beside), budget, cx)? else {
                    return Ok(None);
                };
                cut = c;
            }
            Ok(None) => {}
            Err(()) => return Ok(None),
        }
    }
    let (w, rounds) = cut;
    let Some(held) = w.bounding_box() else {
        return Ok(None);
    };
    let sampled = face.sampled().filter(|_| run.blend().held_along());
    let sampled = sampled.map(|basis| {
        let far = (face.rails().iter())
            .filter_map(FaceRail::bound)
            .fold(0.0, f64::max);
        (basis, far)
    });
    // (found by their planes: a cut at the other end numbers the faces anew)
    let mut met = Vec::new();
    for m in turns.iter().filter(|m| matches!(m.alike, Alike::Taken)) {
        let on = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(p) => {
                let f = p.frame();
                [f0, f1]
                    .iter()
                    .any(|g| g.origin() == m.cut.at && f.origin() == g.origin() && f.z() == g.z())
            }
            _ => false,
        };
        let caps: Vec<FaceId> = w.faces().filter(on).map(scx_brep::Face::id).collect();
        if caps.is_empty() {
            return Ok(None);
        }
        met.extend(caps);
    }
    Ok(Some(Tool {
        body: w,
        rounds,
        carried,
        edge,
        blend: run.blend().clone(),
        held,
        run: tips[1] - tips[0],
        turns,
        met,
        over: passed,
        sampled,
    }))
}

/// `W` and the round's faces in it, kept on the side of the plane at `at` that its normal `back`
/// points to (row `PF11822`, [`ceiling`]): as they are where all of `W` lies there. `on` is the
/// round's surface and `inside` the point of `W` beside the edge. `None` where the plane does not
/// part `W` there.
///
/// # Errors
///
/// A spent budget or a stop.
fn under(
    (w, rounds): (Brep, Vec<FaceId>),
    (at, back): (Point3, Vec3),
    (on, inside): (&Surface, Point3),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Vec<FaceId>)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    ceiling::pay_box(&w, budget, cx.stop)?;
    let reaches = |b: Extent3d| b.corners().iter().any(|q| (*q - at).dot(back) < -tol);
    if !w.bounding_box().is_some_and(reaches) {
        return Ok(Some((w, rounds)));
    }
    let Some(by) = crate::own_plane::surface(at, back) else {
        return Ok(None);
    };
    let cut = EndCut {
        by,
        read: 0.0,
        front: true,
        reach: crate::on_edge::Reach::Plane(back),
    };
    let one = core::iter::once(&cut);
    let Some(kept) = crate::on_edge::cut_ends(w, one, inside, &[], budget, cx)? else {
        return Ok(None);
    };
    ceiling::pay_box(&kept, budget, cx.stop)?;
    let rounds: Vec<FaceId> = (kept.faces().filter(|f| f.surface() == on))
        .map(scx_brep::Face::id)
        .collect();
    Ok((!rounds.is_empty()).then_some((kept, rounds)))
}

/// What `W` states of each rail's distance from its support, and the most one is read off it.
type RailsOff = ([Option<f64>; 2], f64);

/// How far each of `face`'s rails stands off its support in `supports`, as `W` states it, and the
/// most a rail is read off its support itself, which the ends share the tolerance with (row
/// `PF9155`: 5.3e-6 stated by the trace, of its section, on rails that stand far closer than that).
/// `None` where a gap is not enclosed. The continuation rounds a net's points anew, so the bound the
/// trace gave is not of this surface, and the gap is read again: at stations only where `proofs`
/// samples and the round's net is sampled, else enclosed. A net may owe a proof in every mode
/// (`Owed::ChamferAlong`), and only [`Proofs::Sample`] takes the stations' word for its rails.
///
/// # Errors
///
/// A spent budget or a stop.
fn rails_off(
    face: &crate::BlendFace,
    supports: &[Surface],
    proofs: Proofs,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RailsOff>, InsertError> {
    let sampling = face.sampled().is_some() && proofs.samples();
    let mut off = [None; 2];
    let mut stands: f64 = 0.0;
    for ((o, s), r) in off.iter_mut().zip(supports).zip(face.rails()) {
        *o = r.bound;
        let (Surface::Nurbs(_), Some(b)) = (s, r.bound) else {
            stands = stands.max(r.bound.unwrap_or(0.0));
            continue;
        };
        *o = match crate::geom::rail_gap(s, r, sampling, tol, budget, stop) {
            Ok(g) => {
                stands = stands.max(g);
                Some(b.max(g))
            }
            Err(Off::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(Off::Stopped) => return Err(InsertError::Stopped),
            Err(Off::Gap(_)) => return Ok(None),
        };
    }
    Ok(Some((off, stands)))
}

/// The plane two regions are capped on where the edge of `planned` turns at `v` into another
/// asked edge, its normal toward the edge of `planned`: through the vertex, halving the turn.
/// Between two chamfers the regions are proved to meet on it once they are made
/// ([`Alike::Taken`]), whichever way the crease between them bends. Else `None` unless the
/// crease between the two cones is convex, as the edges are, and the two
/// regions are mirror images in the plane (the module docs): both edges
/// straight, on one plane and each on a cone, the two cones proved mirrored within `tol` as far
/// from the vertex as the edges reach ([`mirror_gap`]), and both sections circles of one radius.
fn mitred(
    body: &Brep,
    plan: &Plan,
    planned: &Planned,
    asks: &[BlendAsk],
    (v, tol): (VertexId, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mitred>, InsertError> {
    // the two edges and the crease between the two cones, no other
    let Some(([_, _], &[crease])) = plan.corner(v).map(|c| (c.blended(), c.others())) else {
        return Ok(None);
    };
    let Some(cut) = mirrored(body, plan, planned, asks, v, tol) else {
        return Ok(None);
    };
    if matches!(cut.alike, Alike::Taken) {
        return Ok(Some(cut));
    }
    // a crease that bends the other way from the rounds may be turned about instead (a swept
    // turn), which is not decided here
    let size = asks.get(planned.ask()).map_or(0.0, |a| a.size.scale().mm());
    let convex =
        crate::plan::convex(body, crease, size, budget, stop).map_err(InsertError::Plan)?;
    Ok(convex.then_some(cut))
}

/// Whether `corner` turns between two blends that [`mitred`] caps on one plane, one of them off
/// its face with no trace: a turn the routes of a traced corner cannot read ([`crate::corner`]).
pub(crate) fn turns(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &crate::Corner) -> bool {
    let tol = body.resolution().approx().mm();
    let (&[first, second], &[_]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let legs = [first, second].map(|e| crate::corner::planned_of(plan, e));
    let [Some(one), Some(two)] = legs else {
        return false;
    };
    (one.trace().is_none() || two.trace().is_none())
        && mirrored(body, plan, one, asks, corner.vertex(), tol).is_some()
}

/// Whether `p` stands on the plane of `frame` to the rounding of the numbers its distance is
/// read from, and that rounding leaves it within `tol`: false in doubt.
///
/// The distance is enclosed from the frame's origin, so how far off the two lie together counts
/// only as far as the plane's normal has a part that way (review 1320E: a rail 1e-4 off a plane
/// square to `z`, both 2^35 along `x`, is off it). What the two were rounded to is that weighted
/// size, and for the rail's own evaluation the way between them and [`EFF_ZERO`].
fn on_plane(p: Point3, frame: Frame, tol: f64) -> bool {
    let from = frame.origin();
    let z = frame.z().as_vec();
    let parts = [(p.x, from.x, z.x), (p.y, from.y, z.y), (p.z, from.z, z.z)];
    let (mut off, mut size) = (Ivl::from(0.0), (p - from).length());
    for (p, o, n) in parts {
        off = off + Ivl::difference(p, o) * Ivl::from(n);
        size += (p.abs() + o.abs()) * n.abs();
    }
    let rounding = 8.0 * f64::EPSILON * size;
    off.mag() <= EFF_ZERO + rounding && off.mag() + rounding <= tol
}

/// The edge's end at its station `t` and the frame of the cap there, square to `dir`: through
/// that end, or at a mitre (`turn`) through the vertex the two rounds share, so that both are
/// written on one plane. The parameter of a line stored far off is too coarse to put its point
/// on that plane, so the end is then taken along the edge onto it ([`Mitred::tip`]).
fn capped_at(spine: &Curve, t: f64, dir: Vec3, turn: Option<&Mitred>) -> Option<(Point3, Frame)> {
    let (tip, origin) = match turn {
        Some(m) => (m.tip(spine, t)?, m.cut.at),
        None => (spine.point(t), spine.point(t)),
    };
    // the reference axis least along the plane's normal, chosen up front
    let up = if dir.z.abs() < dir.x.abs().max(dir.y.abs()) {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Some((tip, Frame::new(origin, dir, up)?))
}

/// An end of a region capped on the mitre with the round it turns into.
#[derive(Debug, Clone, Copy)]
struct Mitred {
    vertex: VertexId,
    /// The plane, through the vertex itself, its normal toward the region's own edge.
    cut: Cut,
    alike: Alike,
}

/// How the two regions capped on one mitre are proved to meet all over it.
#[derive(Debug, Clone, Copy)]
#[allow(clippy::large_enum_variant)] // two a region at most: a box would save nothing
enum Alike {
    /// By their supports, one plane and two cones, which are mirror images in the mitre: the two
    /// cones, the region's own first, and the normal of the plane both edges lie on.
    Mirrored { cones: [Cone; 2], square: Vec3 },
    /// By what they take: the two have nothing in common, and nothing of either's cap is left
    /// once both are taken ([`caps_left`]). For two chamfers, whatever their faces.
    Taken,
}

impl Mitred {
    /// The parameter near `t` where the edge's line `spine` crosses the plane; `None` where it
    /// does not cross it, or not within `tol`.
    fn station(&self, spine: &Curve, t: f64, tol: f64) -> Option<f64> {
        let Cut { at, normal } = self.cut;
        let [along] = spine.jet::<1>(t, Approach::Above).d;
        let step = (at - spine.point(t)).dot(normal) / along.dot(normal);
        let on = t + step;
        // a step over a zero is not finite, and fails here
        ((spine.point(on) - at).dot(normal).abs() <= tol).then_some(on)
    }

    /// The point of the edge's line on the plane, from its station `on`: what the parameter's
    /// own rounding leaves is taken in space, along the line. `None` where that is not finite.
    fn tip(&self, spine: &Curve, on: f64) -> Option<Point3> {
        let Cut { at, normal } = self.cut;
        let [along] = spine.jet::<1>(on, Approach::Above).d;
        let from = spine.point(on);
        let step = (at - from).dot(normal) / along.dot(normal);
        step.is_finite().then(|| from + along * step)
    }

    /// Whether everything of the supports within `reach` of the vertex is proved within `tol`
    /// of the mirror image of the other region's. Never between two chamfers, whose faces are
    /// not read ([`Alike::Taken`]).
    fn holds(&self, reach: f64, tol: f64) -> bool {
        let Cut { at, normal } = self.cut;
        let Alike::Mirrored {
            cones: [one, two],
            square,
        } = &self.alike
        else {
            return false;
        };
        // a point of the flat at most `reach` from the vertex leaves it by twice its share
        let lean = square.map(Ivl::from).dot(normal.map(Ivl::from)).mag();
        (Ivl::from(2.0) * Ivl::from(lean) * Ivl::from(reach)).hi <= tol
            && mirror_gap(one, two, (at, normal), reach) <= tol
    }
}

/// Whether `a` and `b` are capped back to back on one mitre: on the same plane through the
/// vertex they share, from either side, and with supports that are mirror images as far from
/// the vertex as either region reaches (its caps past the edge included), or, between two
/// chamfers, with nothing in common ([`Alike::Taken`]).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: between two chamfers at a turn, one Boolean of two regions of five faces
fn back_to_back(
    a: &Tool,
    b: &Tool,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let pair = |m: &&Mitred| {
        b.turns
            .iter()
            .any(|n| m.vertex == n.vertex && m.cut.at == n.cut.at && m.cut.normal == -n.cut.normal)
    };
    let mut taken = false;
    for m in a.turns.iter().filter(pair) {
        let reach = [&a.held, &b.held]
            .into_iter()
            .flat_map(Extent3d::corners)
            .map(|q| (q - m.cut.at).length())
            .fold(0.0, f64::max);
        let n = b.turns.iter().find(|n| n.vertex == m.vertex);
        match (m.alike, n) {
            (Alike::Mirrored { .. }, Some(n)) if m.holds(reach, tol) && n.holds(reach, tol) => {
                return Ok(true);
            }
            (Alike::Taken, Some(n)) => taken |= matches!(n.alike, Alike::Taken),
            _ => {}
        }
    }
    if !taken {
        return Ok(false);
    }
    let both = nested(budget, cx, |cx| {
        scx_boolean::boolean(&a.body, &b.body, scx_boolean::BooleanOp::Intersect, cx)
    });
    match both {
        Ok(both) => Ok(both.body.faces().next().is_none()),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(false),
    }
}

/// [`mitred`]'s plane, whichever way the crease bends.
fn mirrored(
    body: &Brep,
    plan: &Plan,
    planned: &Planned,
    asks: &[BlendAsk],
    v: VertexId,
    tol: f64,
) -> Option<Mitred> {
    let corner = plan.corner(v)?;
    let [link] = planned.chain().links() else {
        return None;
    };
    let edge = link.pieces().single()?;
    let next = plan.chains().iter().find(|c| {
        let [l] = c.chain().links() else {
            return false;
        };
        (l.pieces().single()).is_some_and(|e| e != edge && corner.blended().contains(&e))
    })?;
    let [turned] = next.chain().links() else {
        return None;
    };
    if next.bend() != planned.bend() {
        return None;
    }
    let at = body.vertex(v)?.point();
    let (ask, other) = (asks.get(planned.ask())?, asks.get(next.ask())?);
    // two chamfers held to one size along the face they share: a plane between them whatever
    // their faces are
    if ask.size.held_law(ask.section) && other.size.held_law(other.section) {
        if ask.size != other.size {
            return None;
        }
        let ways = [edge, turned.pieces().single()?].map(|e| Way::read(body, e, v, tol));
        let [Some(one), Some(two)] = ways else {
            return None;
        };
        let shared = one.faces.iter().filter(|f| two.faces.contains(f)).count();
        let normal = (shared == 1).then(|| halving(&one, &two, tol)).flatten()?;
        return Some(Mitred {
            vertex: v,
            cut: Cut { at, normal },
            alike: Alike::Taken,
        });
    }
    let one = Leg::read(body, edge, v)?;
    let two = Leg::read(body, turned.pieces().single()?, v)?;
    // one radius, both sections circles: a chamfer's corner is a facet or a mitre of its own
    let radius = |a: &BlendAsk| a.size.radius().filter(|_| a.section == Section::Circle);
    if one.flat != two.flat || radius(ask)? != radius(other)? {
        return None;
    }
    let normal = halving(&one.way, &two.way, tol)?;
    let Surface::Plane(p) = body.face(one.flat)?.surface() else {
        return None;
    };
    let reach = one.way.length.max(two.way.length);
    let found = Mitred {
        vertex: v,
        cut: Cut { at, normal },
        alike: Alike::Mirrored {
            cones: [one.cone, two.cone],
            square: p.frame().z().into(),
        },
    };
    // over the edges here; over all the regions reach once they are made ([`back_to_back`])
    found.holds(reach, tol).then_some(found)
}

/// The normal of the plane that halves the turn between two edges at one vertex, toward the
/// first: each edge leaves the plane, on its own side, by more than the tolerance, so which way
/// the caps face is decided. `None` where one does not.
fn halving(one: &Way, two: &Way, tol: f64) -> Option<Vec3> {
    let normal = (one.along - two.along).normalized()?.as_vec();
    let leaves = |l: &Way, n: Vec3| scx_num::certified::above(l.along.dot(n) * l.length, tol);
    (leaves(one, normal) && leaves(two, -normal)).then_some(normal)
}

/// A straight edge seen from the vertex it turns at.
struct Way {
    /// Its direction away from the vertex, and its length.
    along: Vec3,
    length: f64,
    /// The faces it is between.
    faces: [FaceId; 2],
}

/// A straight edge between a plane and a cone, seen from the vertex it turns at.
struct Leg {
    way: Way,
    flat: FaceId,
    cone: Cone,
}

/// A cone where it stands beside a point, enclosed: the point's foot on its axis seen from the
/// point, the radius there, the way along the axis it opens, and how fast.
struct Beside {
    foot: Vec3<Ivl>,
    radius: Ivl,
    opens: Vec3<Ivl>,
    slope: Ivl,
}

/// `cone` beside the point `p`, enclosed from its stored origin and axis: where they are far
/// off, what they do not decide widens the enclosures instead of being rounded away.
fn beside(cone: &Cone, p: Point3) -> Beside {
    let frame = cone.frame();
    let (z, o) = (Vec3::from(frame.z()).map(Ivl::from), frame.origin());
    let from = p.map(Ivl::from) - o.map(Ivl::from);
    // the axis is a unit vector to rounding only
    let h = from.dot(z) / z.dot(z);
    let slope = cone.slope();
    let sign = Ivl::from(if slope < 0.0 { -1.0 } else { 1.0 });
    Beside {
        foot: z * h - from,
        radius: Ivl::from(cone.radius().mm()) + h * Ivl::from(slope),
        opens: z.map(|c| c * sign),
        slope: Ivl::from(slope.abs()),
    }
}

/// The most a point of `one` within `reach` of `at` is from `two`, once mirrored in the plane
/// through `at` square to `normal`; infinite where that is not enclosed.
///
/// A point of a cone is `f + v z + (r + k v) d` from `at`, `f` the foot of `at`, `d` square to
/// the axis `z`, and `|v| <= reach`. Mirrored, it is held against the point of the other cone at
/// the same `v`, `d` turned with the axis: the two are apart by at most the feet's, the radii's
/// and `v` times the slopes' differences, and the axes' times `v` and the radius there.
fn mirror_gap(one: &Cone, two: &Cone, (at, normal): (Point3, Vec3), reach: f64) -> f64 {
    let (a, b) = (beside(one, at), beside(two, at));
    let most = |x: Ivl| Ivl::from(x.mag());
    let n = normal.map(Ivl::from);
    let apart = |x: Vec3<Ivl>, y: Vec3<Ivl>| {
        let twice = Ivl::from(2.0) * x.dot(n) / n.dot(n);
        most((x - n * twice - y).norm())
    };
    let reach = Ivl::from(reach);
    let wide = most(a.radius) + most(a.slope) * reach;
    // the sections' own axes are square and of unit length to rounding only
    let rounding = Ivl::from(8.0 * scx_num::certified::unit_error());
    let gap = apart(a.foot, b.foot)
        + most(a.radius - b.radius)
        + most(a.slope - b.slope) * reach
        + (apart(a.opens, b.opens) + rounding) * (reach + wide);
    if gap.hi.is_nan() {
        f64::INFINITY
    } else {
        gap.hi
    }
}

impl Way {
    /// `edge` from `v`, a curve that lies on a line within `tol` read as that line.
    fn read(body: &Brep, edge: EdgeId, v: VertexId, tol: f64) -> Option<Self> {
        let e = body.edge(edge)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let (_, dir) = crate::flat::line_of(curve, *interval, tol)?;
        let along = match e.ends() {
            [a, b] if a == b => return None,
            [a, _] if a == v => dir,
            [_, b] if b == v => -dir,
            _ => return None,
        };
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        Some(Self {
            along,
            length: curve
                .point(interval.min())
                .distance(curve.point(interval.max())),
            faces: faces.try_into().ok()?,
        })
    }
}

impl Leg {
    fn read(body: &Brep, edge: EdgeId, v: VertexId) -> Option<Self> {
        let e = body.edge(edge)?;
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        } = e.shape()
        else {
            return None;
        };
        // the line's own direction: its end points are rounded where they stand
        let way = match e.ends() {
            [a, _] if a == v => line.direction(),
            [_, b] if b == v => -line.direction(),
            _ => return None,
        };
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let &[fa, fb] = faces.as_slice() else {
            return None;
        };
        let (flat, cone) = match (body.face(fa)?.surface(), body.face(fb)?.surface()) {
            (Surface::Plane(_), Surface::Cone(c)) => (fa, *c),
            (Surface::Cone(c), Surface::Plane(_)) => (fb, *c),
            _ => return None,
        };
        Some(Self {
            way: Way {
                along: way.normalized()?.as_vec(),
                length: way.length() * interval.length(),
                faces: [fa, fb],
            },
            flat,
            cone,
        })
    }
}

/// The cap of `W` at the vertex `v` the round's edge runs on from smoothly into one not asked,
/// `t` its parameter on the edge and `way` the edge's way out there (row `PF9703`: one upright
/// of a waisted bore alone): square to the edge, or holding the crease that leans over the round
/// there, as [`crate::corner::held_out`] reads it for a round that stays on its faces. Its normal
/// is toward the edge. `None` where that is not read. It passes through the edge's end as its
/// curve gives it at `t`, which the vertex's own point stands off by what the edge records.
///
/// The one other edge at `v`, the crease between a support and the face past it, must be convex
/// as the round's is, or a line in the cap's plane (the side of a plate turned out past the
/// edge's end, row `PF9187`): the support then runs on over the cap up to `v`. Where a concave one
/// leaves that plane (a bore widest in the middle) the face past it cuts back under the cap, which
/// would leave a step in that face: `None`, as the round that stays on its faces is refused there.
///
/// # Errors
///
/// A spent budget or a stop.
fn smooth_end(
    body: &Brep,
    (plan, run): (&Plan, &crate::Run),
    (v, way): (VertexId, f64),
    (spine, t): (&Curve, f64),
    (size, tol): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cut>, InsertError> {
    let Some(corner) = plan.corner(v) else {
        return Ok(None);
    };
    let CornerKind::End(_) = corner.kind() else {
        return Ok(None);
    };
    let edge = run.lead();
    let (on, creases): (Vec<EdgeId>, Vec<EdgeId>) = (corner.others().iter().copied())
        .partition(|&o| crate::plan::continues_at(body, edge, o, v));
    if on.is_empty() {
        return Ok(None);
    }
    let &[crease] = creases.as_slice() else {
        return Ok(None);
    };
    let out = match crate::corner::held_out(body, run, v) {
        Some(Some(held)) => held,
        Some(None) => match spine.tangent_dir(t, Approach::Above) {
            Some(d) => d.as_vec() * way,
            None => return Ok(None),
        },
        None => return Ok(None),
    };
    let at = spine.point(t);
    let in_plane = || {
        crate::side_trim::straight(body, crease, tol)
            && body.edge(crease).is_some_and(|x| {
                [x.start(), x.end()]
                    .iter()
                    .all(|q| (q.point() - at).dot(out).abs() <= tol)
            })
    };
    if !crate::plan::convex(body, crease, size, budget, stop).map_err(InsertError::Plan)?
        && !in_plane()
    {
        return Ok(None);
    }
    Ok(Some(Cut { at, normal: -out }))
}

/// An end of the edge whose cap [`past_end`] places.
struct End {
    /// The edge's parameter there, and which way it leaves the edge.
    t: f64,
    way: f64,
    /// The ball's feet there.
    feet: [Point3; 2],
    /// Where the band runs from and to.
    within: [f64; 2],
}

/// The cap of `W` past an end face that is no plane (row `PF6026`): square to the edge, a
/// quarter of the section past the end (a choice, checked by [`cap_past`]), so the Boolean cuts
/// the round at the end face itself, as the pin cuts its sheet by the end face's surface
/// (`bound_open_fillet_ends`). The station and the cut, its normal towards the edge; `None`
/// where the band ends short of it. The cap alone proves nothing of what `W` meets past the
/// end: [`cap_past`] and [`nothing_past`] do, once `W` is written.
fn past_end(spine: &Curve, end: &End) -> Option<(f64, Cut)> {
    let at = spine.point(end.t);
    let [a, b] = end.feet;
    let size = (a - at).length().max((b - at).length());
    let [run] = spine.jet::<1>(end.t, Approach::Above).d;
    let t = end.t + end.way * 0.25 * size / run.length();
    if !(end.within[0] < t && t < end.within[1]) {
        return None;
    }
    let normal = spine.tangent_dir(t, Approach::Above)?.as_vec() * -end.way;
    let at = spine.point(t);
    Some((t, Cut { at, normal }))
}

/// An end of the edge that `W` runs on past ([`past_body`]).
struct Over {
    vertex: VertexId,
    /// The faces the edge ends on there, and the other edges.
    star: Star,
    way: f64,
    /// The end's station, and the cap's.
    from: f64,
    to: f64,
}

impl Over {
    /// Where `W` may stand past the end: its section there runs straight on, the spine and both `rails`
    /// lines within `tol` as far as the cap. `None` where they are not, or run apart by more than that.
    #[allow(clippy::too_many_arguments)]
    fn reach(
        &self,
        body: &Brep,
        spine: &Curve,
        rails: [&Curve; 2],
        middle: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Reach>, InsertError> {
        let Some(over) = Extent1d::new(self.from.min(self.to), self.from.max(self.to)) else {
            return Ok(None);
        };
        for c in [spine, rails[0], rails[1]] {
            let line = c.line_within_paid(over, tol, || crate::opposite::pay(budget, stop, 1))?;
            if line.is_none() {
                return Ok(None);
            }
        }
        let [at, end] = [self.from, self.to].map(|t| spine.point(t));
        let Some(out) = (end - at).normalized() else {
            return Ok(None);
        };
        let out = out.as_vec();
        let feet = |t: f64| rails.map(|c| c.point(t) - spine.point(t));
        let square = |v: Vec3| v - out * v.dot(out);
        let straight = (feet(self.from).iter().zip(feet(self.to)))
            .all(|(a, b)| square(*a - b).length() <= tol);
        if !straight {
            return Ok(None);
        }
        let place = (self.vertex, at, middle);
        // the lines, and the rails', are each within `tol`
        Ok(Reach::new(body, place, out, feet(self.from), 3.0 * tol))
    }
}

/// How far past the body [`past_body`] sets its cap, in sizes of the blend: a choice, proved by
/// [`cap_past`] and [`nothing_past`] at half of it.
const CAP_ROOM: f64 = 0.25;

/// The cap of `W` past an end at `t` on several faces (row `PF13001`): square to the edge, past
/// the box of `body`, or as far as the band runs (`within`) where that is less. `None` where the
/// band ends too short of the end for it.
fn past_body(
    body: &Brep,
    spine: &Curve,
    (t, way, within): (f64, f64, f64),
    size: f64,
) -> Option<(f64, Cut)> {
    let at = spine.point(t);
    let out = spine.tangent_dir(t, Approach::Above)?.as_vec() * way;
    let [run] = spine.jet::<1>(t, Approach::Above).d;
    let b = body.bounding_box()?;
    let far = (b.mid() - at).dot(out)
        + 0.5 * (b.size().x * out.x.abs() + b.size().y * out.y.abs() + b.size().z * out.z.abs());
    let room = CAP_ROOM * size;
    let most = (within - t) * way * run.length() - 0.5 * room;
    let go = (far.max(0.0) + room).min(most);
    if go.partial_cmp(&room) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let t = t + way * go / run.length();
    let normal = spine.tangent_dir(t, Approach::Above)?.as_vec() * -way;
    let at = spine.point(t);
    Some((t, Cut { at, normal }))
}

/// How far along `out` the space past an edge's end at `at` begins: more than the zone past it,
/// and past the rounding of products as large as `size`.
fn past(at: Point3, out: Vec3, zone: f64, size: f64) -> f64 {
    at.to_vec().dot(out) + zone + 16.0 * f64::EPSILON * (at.to_vec().length() + size)
}

/// How many pieces [`least_along`] encloses a curve in.
const CAP_PIECES: u32 = 64;

/// A lower bound on how far along `out` the curve `c` goes over `o`.
fn least_along(c: &Curve, o: Extent1d, out: Vec3) -> f64 {
    let at = |k: u32| {
        if k == CAP_PIECES {
            o.max()
        } else {
            o.min() + o.length() * f64::from(k) / f64::from(CAP_PIECES)
        }
    };
    (0..CAP_PIECES)
        .map(|k| {
            let e = c.enclose_over(at(k), at(k + 1));
            (e.x * Ivl::from(out.x) + e.y * Ivl::from(out.y) + e.z * Ivl::from(out.z)).lo
        })
        // a piece with no reading leaves the whole with none
        .fold(f64::INFINITY, |m, x| {
            if m.is_nan() || x.is_nan() {
                f64::NAN
            } else {
                m.min(x)
            }
        })
}

/// Whether the whole cap `cap` of `W` is proved more than the zone past the edge's end `at`
/// along `out`, the way the edge leaves the body there: in the part [`nothing_past`] proves
/// empty, so nothing of the cap is left on the body. An edge that turns past its end can bring
/// a cap square to it back before the end.
///
/// The cap is plane, so it goes least far along `out` on its boundary: each edge is enclosed,
/// less what the edge, its use and its vertices record.
///
/// # Errors
///
/// A spent budget or a stop.
fn cap_past(
    w: &Brep,
    cap: FaceId,
    (at, out): (Point3, Vec3),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(f) = w.face(cap) else {
        return Ok(false);
    };
    let Some(held) = w.bounding_box() else {
        return Ok(false);
    };
    let end = past(at, out, w.resolution().zone().mm(), held.size().length());
    for u in f.uses() {
        budget.charge(1)?;
        cx.stop.check()?;
        let Some(e) = w.edge(u.record().edge) else {
            return Ok(false);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(false);
        };
        let ends = e
            .ends()
            .into_iter()
            .filter_map(|v| w.vertex(v)?.accuracy().map(|r| r.acc.length().mm()))
            .fold(0.0, f64::max);
        let slack = e.accuracy().map_or(0.0, |r| r.acc.length().mm())
            + u.bound().map_or(0.0, |r| r.acc.length().mm())
            + ends;
        if !scx_num::certified::above(least_along(curve, *interval, out) - slack, end) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The most parts [`nothing_past`] and [`stands_out`] halve one face into.
const PARTS: usize = 1024;

/// Whether it is proved that `body` has no material in the part of the box `within` more than
/// the zone past `at` along `out` (an edge's end, and the way the edge leaves the body there):
/// no face of the body, the end face and the supports among them, comes into that part, so it
/// is all material or all empty, and `inside`, a point of it, is outside the body.
///
/// Each face's box ([`scx_brep::Face::uv_cover`]) is halved until each part is enclosed before the end or clear of the
/// box; a part that stays in it is no proof, also where the face's trim leaves it out.
///
/// # Errors
///
/// A spent budget or a stop.
fn nothing_past(
    body: &Brep,
    within: &Extent3d,
    (at, out): (Point3, Vec3),
    inside: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    if !((inside - at).dot(out) > zone && within.min_distance_to_point(inside) <= 0.0) {
        return Ok(false);
    }
    // the end along `out`, less the rounding of the products
    let end = at.to_vec().dot(out) + zone;
    let end = end - 16.0 * f64::EPSILON * (at.to_vec().length() + within.size().length());
    for f in body.faces() {
        let (s, Some(whole)) = (f.surface(), f.uv_cover()) else {
            return Ok(false);
        };
        let mut open = vec![whole];
        let mut seen = 0_usize;
        while let Some(b) = open.pop() {
            budget.charge(1)?;
            cx.stop.check()?;
            seen += 1;
            if seen > PARTS {
                return Ok(false);
            }
            if s.range_along(out, b).is_some_and(|r| r.hi <= end)
                || s.box_over(b)
                    .is_some_and(|x| x.min_distance_squared(within) > 0.0)
            {
                continue;
            }
            let Some(halves) = halves(s, b) else {
                return Ok(false);
            };
            open.extend(halves);
        }
    }
    match classify_point(body, inside, budget, cx.stop) {
        Ok(PointClass::In(r)) => Ok(body.region(r).is_some_and(|r| !r.is_solid())),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// The end face of the edge's end at a vertex, as the cut that can end `W` there ([`end_sheet`]).
struct Sheet {
    /// The end face's surface as the cut ([`crate::on_edge::end_cut`], as the end of a round
    /// rolled on an edge is cut).
    cut: EndCut,
    /// A square cap nearer the vertex than this (in edge parameters) is
    /// moved to `past`. For a net this is the estimate from [`stands_out`].
    reach: f64,
    /// The proposed station within the reach of both rails.
    past: f64,
}

impl Sheet {
    /// The cap of `W` square to the edge at [`Sheet::past`], its normal towards the edge.
    fn cap(&self, spine: &Curve, way: f64) -> Option<(f64, Cut)> {
        let normal = spine.tangent_dir(self.past, Approach::Above)?.as_vec() * -way;
        let at = spine.point(self.past);
        Some((self.past, Cut { at, normal }))
    }
}

/// The end of the edge at `v`, parameter `t`, on an end face that is no plane (row `PF7157`),
/// the rails ending at `to` and `W` about `wide` across there. It chooses the cap and proves
/// nothing of it ([`stands_out`]). `None` where the edge is no line, no one end face is there, its
/// surface is none the cut takes, or it reads as far out as the rails within `wide` of the edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn end_sheet(
    body: &Brep,
    v: VertexId,
    chain_faces: &[FaceId],
    (curve, interval, tol): (&Curve, Extent1d, f64),
    (t, to): (f64, f64),
    (wide, feet): (f64, [Point3; 2]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Sheet>, InsertError> {
    let Some((_, dir)) = crate::flat::line_of(curve, interval, tol) else {
        return Ok(None);
    };
    let (Some(g), Ok(line)) = (
        crate::crease_trim::end_face(body, v, chain_faces),
        Line::new(curve.point(interval.min()), dir),
    ) else {
        return Ok(None);
    };
    let at = curve.point(t);
    let cut = crate::on_edge::end_cut(body, g, at, &line, tol, cx.promotes(), budget, cx.stop)?;
    let Some(cut) = cut else {
        return Ok(None);
    };
    let speed =
        (curve.point(interval.max()) - curve.point(interval.min())).length() / interval.length();
    let room = (to - t).abs();
    let Some(f) = body.face(g) else {
        return Ok(None);
    };
    let out = dir * (to - t).signum();
    // At the foot of a cone, the wall of a bore can cross the edge's line twice.
    // The span of the whole face includes the far crossing. Put the square cap
    // inside the bore, no farther than halfway to the closest approach to its
    // axis. This only chooses a station: the written region must still meet
    // just the near sheet, and the split must take the entire cap away.
    if let Surface::Cylinder(c) = &cut.by {
        // The section argument needs a straight ruling. On a bore the
        // material is on the radially outward side of the cylinder.
        if !matches!(curve, Curve::Line(_))
            || cut.front != (c.sense() == Sense::Forward)
            || !chain_faces.iter().any(|&id| {
                matches!(
                    body.face(id).map(scx_brep::Face::surface),
                    Some(Surface::Cone(_))
                )
            })
        {
            return Ok(None);
        }
        let axis = c.frame().z().as_vec();
        let across = out.cross(axis);
        let from = (at - c.frame().origin()).cross(axis);
        let closest = -from.dot(across) / across.length_squared();
        if !(closest.is_finite() && closest > 0.0) {
            return Ok(None);
        }
        let step = 0.5 * room.min(closest / speed);
        return Ok(Some(Sheet {
            cut,
            reach: step,
            past: t + step.copysign(to - t),
        }));
    }
    if !matches!(cut.by, Surface::Plane(_) | Surface::Nurbs(_)) {
        return Ok(None);
    }
    let Some(reach) = stands_out(f, (at, out), wide, budget, cx)? else {
        return Ok(None);
    };
    // the rails run on to the end's surface carried on, past where the face ends: along an end that
    // leans away from the edge they reach it last (row PF13414)
    let reach = reach.max(leans_out(body, (g, v), (at, out), feet)) / speed;
    if !scx_num::certified::above(room, reach) {
        return Ok(None);
    }
    let past = 0.5 * (reach + room);
    Ok(Some(Sheet {
        cut,
        reach,
        past: t + past.copysign(to - t),
    }))
}

/// How far past `at` along the unit `out` the lines through the two `feet` along it meet the plane that
/// touches the end face `g` at its vertex `v`, which is `at`: 0 where they meet it sooner, or run along it. As [`stands_out`] it
/// chooses where `W` is capped and proves nothing.
fn leans_out(
    body: &Brep,
    (g, v): (FaceId, VertexId),
    (at, out): (Point3, Vec3),
    feet: [Point3; 2],
) -> f64 {
    let Some(n) = crate::free_cap::outward_at(body, g, v) else {
        return 0.0;
    };
    let past = |q: Point3| (at - q).dot(n) / out.dot(n);
    let far = feet.map(past).into_iter().fold(0.0, f64::max);
    if far.is_finite() { far } else { 0.0 }
}

/// How finely [`stands_out`] reads a face, as a share of the width it asks within.
const FINE: f64 = 0.125;

/// About how far the face `f` stands out past `at` along the unit `out`, within `wide` of the
/// line through `at` along it; 0 where it does not (row `PF9155`). What the face does farther
/// off, where `W` is not, holds no cap off: a wall that leans over a short blend stands out far
/// past the rails, but not beside them.
///
/// This chooses where `W` is capped and proves nothing: `wide` is read at two stations, and the
/// surface is read in another frame, its points rounded anew. What holds the end is asked of `W`
/// as it is written: [`cap_past`] and [`nothing_past`], or [`cut_back`], which proves the sheet
/// across `W` and refuses a piece with a cap left on it or without the point inside.
///
/// The face's own box ([`scx_brep::Face::uv_cover`]) is halved, the part that may stand out
/// farthest first, and the parts proved farther off than `wide` are left out, until that part is
/// read to [`FINE`], or [`PARTS`] times. The surface is read in a frame along `out`, so the answer turns with the
/// body. `None` where it cannot be enclosed.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: some tens of boxes of the end net, where its whole box was one
fn stands_out(
    f: scx_brep::Face<'_>,
    (at, out): (Point3, Vec3),
    wide: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let read = || {
        let frame = Frame::toward_first(at, out, &[Vec3::X, Vec3::Y, Vec3::Z])?;
        let (s, map) = f
            .surface()
            .transformed(&frame.to_affine().inverse()?)
            .ok()?;
        let uv = f.uv_cover()?;
        let uv = Extent2d::from_corners(map.apply(uv.min()), map.apply(uv.max()))?;
        Some((s, uv))
    };
    let Some((s, whole)) = read() else {
        return Ok(None);
    };
    // each part not proved off the line, with how far along it runs
    let mut open: Vec<(Extent2d, [f64; 2])> = Vec::new();
    let mut next = vec![whole];
    for left in (0..PARTS).rev() {
        for uv in next.drain(..) {
            budget.charge(1)?;
            cx.stop.check()?;
            let Some(b) = s.box_over(uv) else {
                return Ok(None);
            };
            let (lo, hi) = (b.min(), b.max());
            if !(lo.z.is_finite() && hi.z.is_finite()) {
                return Ok(None);
            }
            let off = |lo: f64, hi: f64| lo.max(-hi).max(0.0);
            let beside = scx_num::fmath::hypot(off(lo.x, hi.x), off(lo.y, hi.y));
            if beside <= wide && hi.z > 0.0 {
                open.push((uv, [lo.z, hi.z]));
            }
        }
        let ends = open.iter().map(|(_, [_, hi])| *hi).enumerate();
        let Some((k, _)) = ends.max_by(|a, b| a.1.total_cmp(&b.1)) else {
            return Ok(Some(0.0));
        };
        let (uv, [lo, hi]) = open.swap_remove(k);
        // (or as far as it was read)
        if left == 0 || hi - lo.max(0.0) <= FINE * wide {
            return Ok(Some(hi));
        }
        let Some(halves) = halves(&s, uv) else {
            return Ok(None);
        };
        next.extend(halves);
    }
    Ok(None)
}

/// The two halves of `b`, cut across the way `s` runs farther over it.
fn halves(s: &Surface, b: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (b.min(), b.max());
    let m = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let across = |a: Point2, b: Point2| s.point(a).distance(s.point(b));
    let along_u = across(Point2::new(lo.x, m.y), Point2::new(hi.x, m.y))
        >= across(Point2::new(m.x, lo.y), Point2::new(m.x, hi.y));
    let [a, b] = if along_u {
        [[lo.x, lo.y, m.x, hi.y], [m.x, lo.y, hi.x, hi.y]]
    } else {
        [[lo.x, lo.y, hi.x, m.y], [lo.x, m.y, hi.x, hi.y]]
    };
    let half = |[x0, y0, x1, y1]: [f64; 4]| Extent2d::from_bounds(x0, y0, x1, y1);
    Some([half(a)?, half(b)?])
}

/// An end face's surface as the cut that ends `W`, with the cap `W` runs on to: its point and
/// normal.
type CapCut = (EndCut, (Point3, Vec3));

/// `W` run past the ends that are no planes, cut back by each end face's surface continued
/// across it as one sheet (`cuts`, each with its cap's point and normal;
/// [`crate::carried_end::end_sheet`], [`crate::on_edge::cut_ends`]), and the round's faces in it.
/// `body` is what `W` is taken from; `capped` are `W`'s caps, and `left` what the rails' distances
/// from the supports leave of the tolerance for the ends'. With them, the most an end moved.
/// `None` where a sheet is not proved, a cut does not part `W`, or the piece kept does not hold
/// `inside`, the point beside the edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn cut_back(
    body: &Brep,
    w: &Brep,
    (round, capped, left): (FaceId, [FaceId; 2], f64),
    (cuts, inside): (&[CapCut], Point3),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Vec<FaceId>, f64)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let (Some(on), Some(size), Some(body_box)) = (
        w.face(round).map(|f| f.surface().clone()),
        w.bounding_box(),
        body.bounding_box(),
    ) else {
        return Ok(None);
    };
    let mut across = Vec::with_capacity(cuts.len());
    let mut most: f64 = 0.0;
    for (c, (foot, along)) in cuts {
        // out of the body, and how far back the section beside `inside` is
        let ahead = (*foot - inside).dot(*along);
        let out = *along * ahead.signum();
        // no point of `W` is farther from the edge's line than its box's corners are
        let radius = size
            .corners()
            .into_iter()
            .map(|q| (q - *foot).cross(*along).length() / along.length())
            .fold(0.0, f64::max);
        budget.charge(1)?;
        cx.stop.check()?;
        let back = ahead.abs() / along.length();
        let Some(swath) = crate::carried_end::Swath::along(*foot, out, radius, back) else {
            return Ok(None);
        };
        let Some(swath) = swath.of(w, &capped, tol, &c.by, budget, cx.stop)? else {
            return Ok(None);
        };
        let Some((by, shift)) = crate::carried_end::end_sheet(c, &swath, left) else {
            return Ok(None);
        };
        most = most.max(shift);
        across.push(EndCut { by, ..c.clone() });
    }
    // a cap the whole body lies short of may be left on the piece kept: the end's sheet runs
    // past it only where there is no body to take from (an end hollowed between its edges,
    // whose surface runs on outward beyond them)
    let caps: Vec<(Point3, Vec3)> = cuts
        .iter()
        .map(|(_, cap)| *cap)
        .filter(|(at, along)| {
            let sign = if (inside - *at).dot(*along) < 0.0 {
                1.0
            } else {
                -1.0
            };
            body_box
                .corners()
                .into_iter()
                .any(|q| (q - *at).dot(*along) * sign >= -tol)
        })
        .collect();
    let Some(kept) = crate::on_edge::cut_ends(w.clone(), across.iter(), inside, &caps, budget, cx)?
    else {
        return Ok(None);
    };
    match classify_point(&kept, inside, budget, cx.stop) {
        Ok(PointClass::In(_)) => {}
        Ok(_) => return Ok(None),
        Err(e) => return crate::on_edge::refused(e.kind(), cx),
    }
    let rounds: Vec<FaceId> = kept
        .faces()
        .filter(|f| *f.surface() == on)
        .map(scx_brep::Face::id)
        .collect();
    Ok((!rounds.is_empty()).then_some((kept, rounds, most)))
}

/// What `W` is written from ([`write`]).
struct Pieces<'a> {
    spine: &'a Curve,
    /// The edge between the stations, and its span ([`along_edge`]).
    along: &'a (Curve, Extent1d),
    /// The edge's ends themselves, each on its cap's plane ([`capped_at`]).
    tips: [Point3; 2],
    /// The caps' planes: the end faces'.
    frames: [Frame; 2],
    /// Which of them are mitres.
    mitres: [bool; 2],
    /// The supports' surfaces, support `j` rail `j`'s.
    supports: &'a [Surface],
    round: &'a Surface,
    rails: &'a [FaceRail; 2],
    /// How far each rail stands off its support in `supports`, at most.
    off: [Option<f64>; 2],
    /// What the rails' bounds owe where the round's net is sampled ([`BlendFace::sampled`]).
    sampled: Option<Basis>,
    ribs: [&'a Rib; 2],
    /// A spine parameter inside the edge.
    mid: f64,
    res: Resolution,
    tol: f64,
    doc: &'a scx_brep::Document,
}

/// `W` written, and its round's face.
struct Written {
    body: Brep,
    /// The round's face.
    round: FaceId,
    /// The caps' faces, at the start and the end.
    caps: [FaceId; 2],
    /// A point inside, beside the edge.
    inside: Point3,
}

/// `W` written by the region writer ([`closed_region`], the module docs); `None` where a
/// piece does not build.
#[allow(clippy::too_many_lines)]
fn write(p: &Pieces<'_>, cuts: Vec<Placed>, on_nets: &OnNets) -> Option<Written> {
    let [r0, r1] = p.rails;
    let [rib0, rib1] = p.ribs;
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return None;
    };
    // the vertices: the edge's ends (0, 1), and the rails' ends (2 + 2j + k)
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let vertices = [a0, a1, e00, e01, e10, e11];
    let vr = |j: usize, k: usize| 2 + 2 * j + k;
    let mut edges: Vec<RegionEdge> = Vec::with_capacity(9);
    let mut add = |curve: Curve, over: Extent1d, ends: [usize; 2], accuracy| {
        edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy,
        });
        edges.len() - 1
    };
    // the edge between the stations
    let l = add(p.along.0.clone(), p.along.1, [0, 1], None);
    // the rails
    let [er0, er1] = [
        add(r0.curve().clone(), r0.over(), [vr(0, 0), vr(0, 1)], None),
        add(r1.curve().clone(), r1.over(), [vr(1, 0), vr(1, 1)], None),
    ];
    // the ribs, each from rail 0's end to rail 1's or back: (edge, forward), start then end
    let ribs = [(rib0, e00, e10, 0), (rib1, e01, e11, 1)].map(|(rib, p0, p1, k)| {
        let o = rib.over();
        let start = rib.curve().point(o.min());
        let forward = (start - p0).length() <= (start - p1).length();
        let vs = if forward {
            [vr(0, k), vr(1, k)]
        } else {
            [vr(1, k), vr(0, k)]
        };
        (
            add(rib.curve().clone(), o, vs, rib.sampled.clone()),
            forward,
        )
    });
    // the caps' sections of each support, from the edge's point to the rail's end: (edge,
    // forward) for support 0 at the start and the end, then support 1's
    let mut sections: Vec<(usize, bool)> = Vec::with_capacity(4);
    let mut pieces = cuts.into_iter();
    for j in 0..2 {
        for k in 0..2 {
            let (curve, over, forward) = pieces.next()?;
            let vs = if forward {
                [k, vr(j, k)]
            } else {
                [vr(j, k), k]
            };
            sections.push((add(curve, over, vs, None), forward));
        }
    }
    let use_of = |edge: usize, forward: bool, pcurve: Option<Curve2>, bound| RegionUse {
        edge,
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        pcurve,
        bound,
    };
    // a section's use, run out from the edge's point (`out`) or back to it; on its support
    // (`on_support`) a traced support's use carries the fitted pcurve, on the cap the writer
    // finds the exact one
    let sec = |j: usize, k: usize, out: bool, on_support: bool| {
        let &(e, forward) = sections.get(2 * j + k)?;
        let pc = on_support
            .then(|| on_nets.get(j).and_then(|n| n.as_ref()?.get(1 + k).cloned()))
            .flatten();
        Some(use_of(e, forward == out, pc, None))
    };
    // a rib's use, run from rail 0's end (`from_rail0`) or from rail 1's
    let rib_use = |k: usize, from_rail0: bool, on: Option<Curve2>| {
        let &(e, forward) = ribs.get(k)?;
        Some(use_of(e, forward == from_rail0, on, None))
    };
    let rail_bound = |off: Option<f64>| {
        match p.sampled {
            Some(b) => crate::insert::sampled_bound(off, b),
            None => crate::insert::use_bound(off),
        }
        .ok()
    };
    let mut faces = Vec::with_capacity(5);
    // the strips: along the edge, out to the rail at the end, back along the rail, in at the
    // start
    let sides = [(sa, r0, er0), (sb, r1, er1)];
    for (j, ((s, r, e), off)) in sides.into_iter().zip(p.off).enumerate() {
        faces.push(RegionFace {
            surface: s.clone(),
            uses: vec![
                use_of(
                    l,
                    true,
                    on_nets.get(j).and_then(|n| n.as_ref()?.first().cloned()),
                    None,
                ),
                sec(j, 1, true, true)?,
                use_of(e, false, Some(r.on_support().clone()), rail_bound(off)?),
                sec(j, 0, false, true)?,
            ],
        });
    }
    // the round: along rail 0, across the end's rib, back along rail 1, across the start's
    let round_at = faces.len();
    faces.push(RegionFace {
        surface: p.round.clone(),
        uses: vec![
            use_of(er0, true, Some(r0.on_blend().clone()), None),
            rib_use(1, true, Some(rib1.on_blend().clone()))?,
            use_of(er1, false, Some(r1.on_blend().clone()), None),
            rib_use(0, false, Some(rib0.on_blend().clone()))?,
        ],
    });
    // the caps: out along support 0's section, across the rib, back along support 1's
    for (k, (cap, rib)) in caps_on.into_iter().zip([rib0, rib1]).enumerate() {
        faces.push(RegionFace {
            surface: cap,
            uses: vec![
                sec(0, k, true, false)?,
                rib_use(k, true, rib.on_face.clone())?,
                sec(1, k, false, false)?,
            ],
        });
    }
    // a point inside, beside the edge at the middle station: a fifth of the way from the
    // edge to the chord between the feet, short of the round
    let m = p.spine.point(p.mid);
    let (f0, f1) = (r0.curve().point(p.mid), r1.curve().point(p.mid));
    let chord_mid = f0 + (f1 - f0) * 0.5;
    let inside = m + (chord_mid - m) * 0.2;
    let got = closed_region(&vertices, edges, faces, inside, *p.doc);
    let (body, ids) = got.ok()?;
    let id = |k: usize| ids.get(round_at + k).copied();
    Some(Written {
        body,
        round: id(0)?,
        caps: [id(1)?, id(2)?],
        inside,
    })
}

/// `s` continued past its face as the trace continued it, as a surface whose own domain
/// holds the rail `r` on it: a NURBS surface is the same surface over a domain grown to the
/// box of the rail's pcurve at its ends and middle, grown again by that box's size in each direction so the
/// cap's sections and the edge run on it too ([`NurbsSurface::extended`]: every line of the
/// net continued as its end piece's polynomial, bit for bit on its own domain), the march's
/// continuation, a ruled direction continued as its own segments so an extruded wall stays an
/// extrusion (row PF1999, [`NurbsSurface::extended_ruled_bounded`]); with it that
/// continuation's certified bound (`0` for any other kind). `None` where that continuation's certified bound exceeds `tol` or does not
/// build. Any other kind continues as itself.
///
/// [`NurbsSurface::extended`]: scx_nurbs_surface::NurbsSurface::extended
/// [`NurbsSurface::extended_ruled_bounded`]: scx_nurbs_surface::NurbsSurface::extended_ruled_bounded
fn continued_net(s: &Surface, r: &FaceRail, tol: f64) -> Option<(Surface, f64)> {
    let Surface::Nurbs(n) = s else {
        return Some((s.clone(), 0.0));
    };
    let o = r.over();
    let mut held = n.domain();
    for t in [o.min(), o.mid(), o.max()] {
        let q = r.on_support().point(t);
        held = held.union(Extent2d::from_bounds(q.x, q.y, q.x, q.y)?);
    }
    // each direction by its own size: the two parameters need not measure alike (an arc's angle
    // beside a length), and an arc run on by the other's size passes where its weights vanish
    let size = Vec2::new(held.x_interval().length(), held.y_interval().length());
    let held = held.expanded_vec(size)?;
    let (grown, bound) = n.extended_ruled_bounded(held).ok()?;
    let within = grown.moved_by(bound)?;
    (within <= tol).then(|| (Surface::Nurbs(std::sync::Arc::new(grown)), within))
}

/// The edge between the cap stations `[s0, s1]` on the spine, and the span of it that is
/// that piece: on a line the line through its ends `tips` over `[0, 1]`; on a NURBS
/// edge (row PF1986) the spine itself continued past its ends to the stations, each end piece
/// as its own polynomial ([`scx_nurbs::NurbsCurve::extended`]), as the trace and the
/// supports ([`continued_net`]) continue it, so it lies on both continued supports. `None`
/// for any other kind, or where it does not build.
fn along_edge(
    spine: &Curve,
    [s0, s1]: [f64; 2],
    [from, to]: [Point3; 2],
) -> Option<(Curve, Extent1d)> {
    match spine {
        Curve::Line(_) => Some((
            Curve::Line(Line::through(from, to).ok()?),
            Extent1d::new(0.0, 1.0)?,
        )),
        Curve::Nurbs(n) => {
            let over = Extent1d::new(s0, s1)?;
            let grown = n.extended(over).ok()?;
            Some((Curve::Nurbs(std::sync::Arc::new(grown)), over))
        }
        _ => None,
    }
}

/// Per support, on a NURBS one (`None` on any other, whose pcurves are the exact writer's):
/// the pcurves of the edge's line between the stations, then of its sections by the caps at
/// the start and the end, each by its edge's parameter.
type OnNets = Vec<Option<[Curve2; 3]>>;

/// The pcurves [`OnNets`] holds: on a NURBS support, where no closed form gives them, each
/// fitted and certified within the tolerance (`scx_surface::fit_pcurve`, exact where
/// [`scx_surface::pcurve_of`] has one), so the use needs no record of its own; `None` where
/// one does not fit (PF1302).
///
/// # Errors
///
/// A spent budget or a stop.
fn net_pcurves(
    p: &Pieces<'_>,
    cuts: &[Placed],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OnNets>, InsertError> {
    let (line, unit) = (&p.along.0, p.along.1);
    let aim = scx_surface::PcurveAim::within(p.tol);
    let mut out = Vec::with_capacity(2);
    for (j, s) in p.supports.iter().enumerate() {
        if !matches!(s, Surface::Nurbs(_)) {
            out.push(None);
            continue;
        }
        let mut three = Vec::with_capacity(3);
        let mut asks = vec![(line, unit)];
        for k in 0..2 {
            let Some((c, over, _)) = cuts.get(2 * j + k) else {
                return Ok(None);
            };
            asks.push((c, *over));
        }
        for (c, over) in asks {
            match scx_surface::fit_pcurve(c, s, over, aim, p.res, budget, stop) {
                Ok(f) => three.push(f.curve()),
                Err(scx_surface::PcurveFitError::Exhausted(x)) => {
                    return Err(InsertError::from(x));
                }
                Err(scx_surface::PcurveFitError::Stopped) => {
                    return Err(InsertError::from(Stopped));
                }
                Err(_) => return Ok(None),
            }
        }
        let Ok(three) = <[Curve2; 3]>::try_from(three) else {
            return Ok(None);
        };
        out.push(Some(three));
    }
    Ok(Some(out))
}

/// The diagonal of the box about `n`'s control points: how far any section of its spans
/// can reach from a point of it.
fn net_size(n: &scx_nurbs_surface::NurbsSurface<3>) -> f64 {
    Extent3d::hull(n.points().points().iter().map(|&p| Point3::from(p)))
        .map_or(f64::INFINITY, |b| b.size().length())
}

/// A section's curve, the span of it that is the cut, and whether it runs from the edge's point
/// to the rail's end.
type Placed = (Curve, Extent1d, bool);

/// The edge's ends, and the rails' ends (rail 0's start and end, then
/// rail 1's).
fn spots(p: &Pieces<'_>) -> ([Point3; 2], [Point3; 4]) {
    let [r0, r1] = p.rails;
    let rail_end = |r: &FaceRail, k: usize| {
        let o = r.over();
        r.curve().point(if k == 0 { o.min() } else { o.max() })
    };
    (
        p.tips,
        [
            rail_end(r0, 0),
            rail_end(r0, 1),
            rail_end(r1, 0),
            rail_end(r1, 1),
        ],
    )
}

/// The caps' sections of each support, from the edge's point to the rail's end, support 0's
/// at the start and the end of the edge, then support 1's ([`section`]); `None` where one is
/// not found.
///
/// # Errors
///
/// A spent budget or a stop (PF1489): the inversions that place the section's ends are metered
/// and cancelled by the caller's.
fn sections(
    p: &Pieces<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Placed>>, InsertError> {
    let (Some(sa), Some(sb)) = (p.supports.first(), p.supports.get(1)) else {
        return Ok(None);
    };
    let ([a0, a1], [e00, e01, e10, e11]) = spots(p);
    let caps_on = p.frames.map(|f| Surface::Plane(Plane::new(f)));
    let mut cuts = Vec::with_capacity(4);
    for (s, ends_j) in [(sa, [e00, e01]), (sb, [e10, e11])] {
        let ends = [a0, a1].into_iter().zip(ends_j);
        for ((cap, mitre), ends) in caps_on.iter().zip(p.mitres).zip(ends) {
            let Some(cut) = section(s, cap, ends, mitre, p.res, budget, stop)? else {
                return Ok(None);
            };
            cuts.push(cut);
        }
    }
    Ok(Some(cuts))
}

/// Whether the net `s` is proved to lie within half the zone of the plane that touches it at `uv`, over
/// its whole domain.
///
/// # Errors
///
/// A spent budget or a stop, asked before each block of control points.
// perf: a unit a control point, for a net a cap cuts aslant of its lines only
fn flat(
    s: &Surface,
    uv: Point2,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (Surface::Nurbs(net), Some(n)) = (s, s.normal(uv, [Approach::Above; 2])) else {
        return Ok(false);
    };
    let d = net.domain();
    let over = [d.x_interval(), d.y_interval()].map(|e| Ivl::new(e.min(), e.max()));
    let plane = (s.point(uv), n.as_vec());
    scx_surface::net_on_plane_by(s, over, plane, 0.5 * res.zone().mm(), |points| {
        stop.check()?;
        budget.charge(points).map_err(InsertError::from)
    })
}

/// The section of the support `s` by the cap's plane `cap`, from `from` (the edge's point)
/// to `to` (the rail's end): a line on a plane, else the closed form's curve whose span holds
/// both, over the piece between them, and whether the curve runs from `from` to `to`. A mitre
/// (`mitre`) cuts a net across its lines, where there is no closed form: the line between the two
/// then, which its pcurve proves to lie on the net or refuses ([`net_pcurves`]). So does a cap square
/// to an edge that runs aslant over its face, and there the line is taken on a net proved flat alone
/// ([`flat`], row PF13414): on one that twists or bows along the edge the feet stand off the size asked
/// though every section is straight, and nothing after this would tell.
fn section(
    s: &Surface,
    cap: &Surface,
    (from, to): (Point3, Point3),
    mitre: bool,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, InsertError> {
    let straight = || {
        Some((
            Curve::Line(Line::through(from, to).ok()?),
            Extent1d::new(0.0, 1.0)?,
            true,
        ))
    };
    if let Surface::Plane(_) = s {
        return Ok(straight());
    }
    let tol = res.approx().mm();
    // The foot's uv; a spent budget or a set stop ends the build, an undecided foot is none
    // and any other failure is the build's refusal (row `PF1555`).
    let mut uv = |surface: &Surface, q: Point3| -> Result<Option<Point2>, InsertError> {
        let inverted = surface.invert(q, None, None, budget, stop);
        Ok(crate::foot::on_surface(inverted)?.map(|i| i.foot().at))
    };
    let mut around = |surface: &Surface| -> Result<Option<Extent2d>, InsertError> {
        let (Some(a), Some(b)) = (uv(surface, from)?, uv(surface, to)?) else {
            return Ok(None);
        };
        let pad = 0.5 * ((a.x - b.x).abs().max((a.y - b.y).abs())) + tol;
        Ok(Extent2d::spanning(a, b).and_then(|e| e.expanded(pad)))
    };
    // a NURBS support is its net over its own domain only: the box about the two ends,
    // padded, is cut to it, as the closed form answers only inside that domain (row PF1986,
    // w 1 h 1.5 r 3: the caps stand far past the edge's ends, and the pad reached past the
    // continued wall's edge)
    let se = match s {
        Surface::Nurbs(n) => around(s)?.and_then(|e| e.intersect(n.domain())),
        _ => around(s)?,
    };
    // a NURBS support's section by the cap (an extrusion's carried generator) is answered only
    // for whole spans, so the cap's box is grown by the net's size to hold them (PF1302)
    let ce = match s {
        Surface::Nurbs(n) => around(cap)?.and_then(|e| e.expanded(net_size(n))),
        _ => around(cap)?,
    };
    let boxes = (se, ce);
    let (Some(se), Some(ce)) = boxes else {
        return Ok(None);
    };
    let got = analytic::intersect(s, &se, cap, &ce, [Accuracy::ZERO; 2], res);
    let Closed::Solved(Intersection::Pieces { curves, .. }) = got else {
        return Ok(match s {
            Surface::Nurbs(_) if mitre || flat(s, se.mid(), res, budget, stop)? => straight(),
            _ => None,
        });
    };
    // Each end's place on a piece: certified for a NURBS piece (a carried generator), under the
    // caller's budget and stop; a spent budget or a stop ends the build.
    let mut at = |curve: &Curve, span: &Extent1d, q: Point3| -> Result<Option<f64>, InsertError> {
        match curve.invert_within(q, Some(span), budget, stop) {
            Ok(f) => {
                let f = f.foot();
                Ok((f.distance <= tol).then_some(f.at))
            }
            Err(scx_curve::CurveError::Exhausted(x)) => Err(InsertError::from(x)),
            Err(scx_curve::CurveError::Stopped) => Err(InsertError::from(Stopped)),
            Err(_) => Ok(None),
        }
    };
    for piece in curves {
        let (Some(t0), Some(t1)) = (
            at(&piece.curve, &piece.span, from)?,
            at(&piece.curve, &piece.span, to)?,
        ) else {
            continue;
        };
        let Some(over) = Extent1d::new(t0.min(t1), t0.max(t1)) else {
            continue;
        };
        return Ok(Some((piece.curve, over, t0 <= t1)));
    }
    Ok(None)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The plane `z = 0` as one bilinear NURBS patch over `[-50, 50]^2`: a support whose foot
    /// is a certified search, charged to a budget and polled against a stop.
    fn net_plane() -> Surface {
        let knots = || KnotVector::new(1, vec![-50.0, -50.0, 50.0, 50.0]).unwrap();
        let points = vec![
            [-50.0, -50.0, 0.0],
            [-50.0, 50.0, 0.0],
            [50.0, -50.0, 0.0],
            [50.0, 50.0, 0.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// A flat net's proof is paid by the control point, and ends as the budget or the stop does, never as
    /// a net that is not flat.
    #[test]
    fn a_nets_flatness_is_paid_and_stopped() {
        for side in [3_u32, 60] {
            let knots: Vec<f64> = [0.0]
                .into_iter()
                .chain((0..side).map(f64::from))
                .chain([f64::from(side - 1)])
                .collect();
            let k = KnotVector::new(1, knots).unwrap();
            let points =
                (0..side).flat_map(|i| (0..side).map(move |j| [f64::from(i), f64::from(j), 0.0]));
            let points = Net::new(side as usize, side as usize, points.collect()).unwrap();
            let n = NurbsSurface::new(k.clone(), k, points, None).unwrap();
            let s = Surface::Nurbs(std::sync::Arc::new(n));
            let read = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let got = flat(
                    &s,
                    Point2::new(0.5, 0.5),
                    Resolution::default(),
                    &mut budget,
                    stop,
                );
                (got, budget.charged())
            };
            let (got, paid) = read(u64::MAX, &Stop::new());
            assert!(
                got.unwrap() && paid >= u64::from(side * side),
                "{side}: {paid}"
            );
            assert!(read(paid, &Stop::new()).0.unwrap());
            let (short, _) = read(paid - 1, &Stop::new());
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let (stopped, paid) = read(u64::MAX, &stop);
            assert!(
                matches!(stopped, Err(InsertError::Stopped)) && paid == 0,
                "{stopped:?}"
            );
        }
    }

    /// The rails of a chamfer held along a net wall owe `ChamferAlong` in every mode, and only under
    /// Sample is their distance from the continued walls read at stations: Defer encloses it, the
    /// same bits as Prove (row `PF9155`: it decides whether an end's sheet fits).
    #[test]
    fn a_held_chamfers_rails_are_read_at_stations_under_sample_alone() {
        use scx_num::cert::Owed;
        use scx_num::units::Length;
        use scx_planar::{Region, Segment};
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let p = |x: f64, y: f64| Point2::new(x, y);
        let bowed = Segment::bezier(&[
            p(0.0, 8.0),
            p(-1.5, 6.5),
            p(-1.5, 4.5),
            p(-0.75, 2.25),
            p(0.0, 0.0),
        ]);
        let outline = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
            Segment::line(p(10.0, 8.0), p(0.0, 8.0)),
            bowed.unwrap(),
        ];
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        // turned, so that no rail lies along an axis
        let up = Vec3::new(1.0, 2.0, 3.0);
        let at = Frame::new(Point3::new(3.0, -7.0, 11.0), up, Vec3::X).unwrap();
        let mut plain = scx_brep::op::PlainCx::new();
        let span = scx_make::Span::new(mm(0.0), mm(10.0));
        let body = scx_make::extrude(&region, &at, span, &mut plain.cx(&doc)).unwrap();
        let body = scx_bodyq::nurbs_twin(&body.body, &[]).unwrap().body;
        let foot = at.origin();
        let edge = body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let q = curve.point(interval.mid()) - foot;
                    q.cross(up).length() < 1e-9 && q.length() > 1.0
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap();
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            unreachable!()
        };
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let asks = [BlendAsk {
            edges: vec![edge.id()],
            size: crate::Size::Chamfer(crate::Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        }];
        let (tol, stop) = (doc.resolution().approx(), Stop::new());
        let read = |proofs: Proofs| {
            let budget = &mut Budget::unlimited();
            let faces = [fins[0], fins[1]];
            let reads = proofs.into();
            let plan = crate::plan::plan_continuing(
                &body, &asks, faces, [None; 2], tol, budget, &stop, reads, false,
            )
            .unwrap();
            let run = &plan.chains()[0].trace().unwrap().runs()[0];
            let [s0, _] = run.faces();
            let ends = edge.ends();
            let square = |v: VertexId, t: f64| {
                let spine = run.blend().spine().single().unwrap();
                (v, s0, Frame::new(spine.point(t), up, Vec3::X).unwrap())
            };
            let face = crate::geom::square_ended(
                &body,
                run,
                [
                    square(ends[0], interval.min()),
                    square(ends[1], interval.max()),
                ],
                [*interval; 2],
                0.5 * tol.mm(),
                Resolution::new(tol * 2.0).unwrap(),
                budget,
                &stop,
            )
            .unwrap();
            let owed = face.sampled().and_then(|b| b.owes());
            assert_eq!(owed, Some(Owed::ChamferAlong), "{proofs:?}");
            let walls: Vec<Surface> = run
                .faces()
                .iter()
                .zip(face.rails())
                .map(|(f, r)| {
                    let wall = body.face(*f).unwrap().surface();
                    continued_net(wall, r, tol.mm()).unwrap().0
                })
                .collect();
            // the one face, read under each mode
            [Proofs::Prove, Proofs::Defer, Proofs::Sample].map(|proofs| {
                let budget = &mut Budget::unlimited();
                let (_, stands) = rails_off(&face, &walls, proofs, tol.mm(), budget, &stop)
                    .unwrap()
                    .unwrap();
                stands
            })
        };
        for built in [Proofs::Prove, Proofs::Defer] {
            let [prove, defer, sample] = read(built);
            assert_eq!(defer.to_bits(), prove.to_bits(), "{built:?}");
            assert_ne!(sample.to_bits(), prove.to_bits(), "{built:?}");
        }
    }

    /// Row `PF6026`: the space past an edge's end at `y = 10`, a box from `y = 9` to 13, holds
    /// nothing of a block that ends there, and something of one 1 longer; the point read is
    /// outside both.
    #[test]
    fn a_body_that_reaches_past_the_end_is_not_proved_clear_of_it() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let within =
            Extent3d::from_corners(Point3::new(0.0, 9.0, 0.0), Point3::new(5.0, 13.0, 5.0))
                .unwrap();
        for (long, clear) in [(10.0, true), (11.0, false)] {
            let size = [10.0, long, 10.0].map(scx_num::units::Length::from_mm);
            let body = scx_testkit::bodies::made::block(&Frame::WORLD, size, &doc)
                .unwrap()
                .body;
            let end = (Point3::new(0.0, 10.0, 5.0), Vec3::Y);
            let inside = Point3::new(1.0, 12.0, 1.0);
            let got = nothing_past(&body, &within, end, inside, &mut Budget::unlimited(), &cx);
            assert_eq!(got.unwrap(), clear, "{long} long");
        }
    }

    /// Row `PF6026`: past an end where the edge leaves along x and then turns, `(t, t^2 / 4)`,
    /// the plane square to it at `t = 1` comes back to `x = -0.375` at `y = 3`, though its point
    /// on the edge stands 1 ahead; one square to a straight edge stays 1 ahead.
    #[test]
    fn a_cap_past_a_turning_edge_can_come_back_before_the_end() {
        let least = |to: Point3| {
            let foot = Point3::new(1.0, if to.x < 0.0 { 0.25 } else { 0.0 }, 0.0);
            let side = Curve::Line(Line::through(foot, to).unwrap());
            least_along(&side, Extent1d::new(0.0, 1.0).unwrap(), Vec3::X)
        };
        let end = past(Point3::ORIGIN, Vec3::X, 1e-8, 10.0);
        let back = least(Point3::new(-0.375, 3.0, 0.0));
        assert!((back + 0.375).abs() < 1e-9 && back < end, "{back}");
        assert!(least(Point3::new(1.0, 3.0, 0.0)) > end);
    }

    /// PF1489: the inversions that place a section's ends on a curved support are metered by
    /// the caller's budget and cancelled by its stop, not an unlimited one of their own.
    #[test]
    fn a_sections_ends_are_placed_under_the_callers_budget_and_stop() {
        let support = net_plane();
        let cap = Surface::Plane(Plane::new(Frame::WORLD));
        let ends = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let res = scx_brep::Document::default().resolution();
        let ok = section(
            &support,
            &cap,
            ends,
            false,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(ok.is_ok(), "{ok:?}");
        let mut none = Budget::new(0);
        let spent = section(&support, &cap, ends, false, res, &mut none, &Stop::new());
        assert!(matches!(spent, Err(InsertError::Exhausted(_))), "{spent:?}");
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::unlimited();
        let stopped = section(&support, &cap, ends, false, res, &mut budget, &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }

    /// A cone about `+-z` (`up` its axis's sign), its frame's origin `h` along the axis from
    /// the point `z = 0`, of stored radius `r` there and half-angle `a`.
    fn cone(up: f64, h: f64, r: f64, a: f64) -> Cone {
        let axis = Vec3::new(0.0, 0.0, up);
        let origin = Point3::new(0.0, 0.0, up * h);
        let frame = Frame::new(origin, axis, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let radius = scx_num::units::Length::from_mm(r);
        Cone::new(frame, radius, a, Sense::Forward).unwrap()
    }

    /// Two cones stored far off whose radii at the waist are 7.49999445 and 7.50000666 by the
    /// exact arithmetic of their numbers, though both read 7.5 when each product is rounded
    /// first (review 1315N): they are no mirror images. The same pair stored at the waist is
    /// one, and is not one from the first radius that differs by more than the tolerance.
    #[test]
    fn cones_stored_far_off_are_mirror_images_only_where_their_numbers_decide_it() {
        let a = 0.099_668_652_491_162_04;
        let at = Point3::new(7.5, 0.0, 0.0);
        let plane = (at, Vec3::new(0.0, 0.0, 1.0));
        let tol = Resolution::DEFAULT.approx().mm();
        let gap = |one: &Cone, two: &Cone| mirror_gap(one, two, plane, 12.0);
        let far = [
            cone(1.0, 1e12, 100_000_000_007.5, a),
            cone(-1.0, 1_000_000_000_002.0, 100_000_000_007.700_01, a),
        ];
        assert!(gap(&far[0], &far[1]) > 1.2e-5);
        // nor is the first with its own image, which its numbers do not place there
        let image = cone(-1.0, 1e12, 100_000_000_007.5, a);
        assert!(gap(&far[0], &image) > tol);
        for h in [0.0, 12.0, 1e3] {
            let r = 7.5 + h * scx_num::fmath::tan(a);
            let one = cone(1.0, h, r, a);
            let near = gap(&one, &cone(-1.0, h, r, a));
            assert!(near < 1e-11, "{h}: {near}");
            let off = gap(&one, &cone(-1.0, h, r + 1.5 * tol, a));
            assert!(off > tol && off < 2.0 * tol, "{h}: {off}");
        }
    }

    /// Two edges cut 7e-6 short of the vertex they share, on either side of it: each is taken
    /// to the one plane through the vertex, not to a plane of its own.
    #[test]
    fn both_ends_at_a_mitre_are_taken_to_the_vertex_s_plane() {
        let wall = cone(1.0, 0.0, 7.5, 0.1);
        let at = Point3::new(7.5, 0.0, 0.0);
        for side in [1.0, -1.0] {
            let along = Vec3::new(0.1, 0.0, side);
            let m = Mitred {
                vertex: VertexId::from_raw(0),
                cut: Cut {
                    at,
                    normal: Vec3::new(0.0, 0.0, side),
                },
                alike: Alike::Mirrored {
                    cones: [wall, wall],
                    square: Vec3::new(0.0, 1.0, 0.0),
                },
            };
            let spine = Curve::Line(Line::new(at, along).unwrap());
            let on = m.station(&spine, 7e-6, 1e-6).unwrap();
            assert!((spine.point(on) - at).length() < 1e-15, "{on}");
            // an edge along the plane crosses it nowhere
            let flat = Curve::Line(Line::new(at, Vec3::new(1.0, 0.0, 0.0)).unwrap());
            assert!(m.station(&flat, 1.0, 1e-6).is_none());
        }
    }

    /// Two edges stored `2^35` away from the vertex they share, whose parameters there are a
    /// step of `2^-17` apart: neither has a station on the shared plane, one stopping 3.8e-6
    /// short on either side. Both caps are the one plane through the vertex all the same, and
    /// both edges end on it.
    #[test]
    fn caps_at_a_mitre_are_one_plane_where_no_parameter_reaches_it() {
        let (h, u) = (34_359_738_368.0, 1.0 / 131_072.0);
        let wall = cone(1.0, 0.0, 7.5, 0.1);
        let at = Point3::new(7.5, 0.0, 0.5 * u);
        let ends = [(1.0, -h), (-1.0, h + u)].map(|(side, z)| {
            let m = Mitred {
                vertex: VertexId::from_raw(0),
                cut: Cut {
                    at,
                    normal: Vec3::new(0.0, 0.0, side),
                },
                alike: Alike::Mirrored {
                    cones: [wall, wall],
                    square: Vec3::new(0.0, 1.0, 0.0),
                },
            };
            let from = Point3::new(7.5 - h / 8.0, 0.0, z);
            let spine = Curve::Line(Line::new(from, Vec3::new(0.125, 0.0, side)).unwrap());
            let on = m.station(&spine, h, 5e-6).unwrap();
            assert_eq!((spine.point(on).z - at.z).abs(), 0.5 * u);
            // the start of the one edge and the end of the other: both frames face up
            capped_at(&spine, on, Vec3::new(0.0, 0.0, 1.0), Some(&m)).unwrap()
        });
        for (tip, frame) in ends {
            assert_eq!(frame.origin(), at);
            assert_eq!(tip.z, at.z);
            assert!((tip - at).length() < 1e-6, "{tip:?}");
        }
        assert_eq!(ends[0], ends[1]);
    }

    /// Review 1320E: a rail's point 1e-4 off a cap square to `z` is off it wherever the two lie
    /// along `x`, and one on it stays on it. A cap that leans the way they are far off, where a
    /// double there steps by more than the tolerance, decides nothing.
    #[test]
    fn a_rail_is_on_a_cap_by_their_distance_not_by_how_far_off_they_lie() {
        let tol = Resolution::DEFAULT.approx().mm();
        let far = 34_359_738_368.0;
        let cap = |x: f64, z: Vec3| {
            Frame::new(Point3::new(x, 0.0, 0.0), z, Vec3::new(0.0, 1.0, 0.0)).unwrap()
        };
        let up = Vec3::new(0.0, 0.0, 1.0);
        for x in [0.0, far] {
            assert!(!on_plane(Point3::new(x, 0.0, 1e-4), cap(x, up), tol), "{x}");
            assert!(!on_plane(Point3::new(x, 2.0, 1e-9), cap(x, up), tol), "{x}");
            assert!(on_plane(Point3::new(x, 2.0, 0.0), cap(x, up), tol), "{x}");
            assert!(on_plane(Point3::new(x, 2.0, 1e-15), cap(x, up), tol), "{x}");
        }
        let lean = Vec3::new(1.0, 0.0, 1.0);
        assert!(on_plane(Point3::new(0.0, 2.0, 0.0), cap(0.0, lean), tol));
        assert!(!on_plane(Point3::new(far, 2.0, 0.0), cap(far, lean), tol));
    }
}
