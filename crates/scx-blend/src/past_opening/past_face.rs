// Written for solidcorex. Apache-2.0.
//! A convex blend between two curved walls whose rails run on past the flat face the walls
//! end at, where the edge itself stops short of that face (row `PF7084`, the case lab's
//! `crossed_bores` leaning).
//!
//! Two bores crossing at a lean leave a neck between them under the face they come out of.
//! The edge where they meet turns back below the face, but a ball rolled along it touches the
//! walls beyond the face: the blend takes the neck, and the two openings run into one. The
//! right body is the part less what the ball on the walls continued cannot reach, cut at the
//! face. It is built so, by the parent module's steps: a column stood on the face over the
//! blend's reach there, filled with the material the walls bound, the blend on the filled
//! part, and the column cut away again. Every face passed gets its column before the one
//! blend.
//!
//! **Decided from the geometry**, before anything is built ([`carried`]):
//! - every overflow of the plan is of a convex chain between two walls, each exactly a
//!   cylinder or cone, or a NURBS surface not shown flat (below). An overflow along a flat face is not taken here: its rolls and the
//!   crease trim take it ([`crate::overflow`], [`crate::outline`], [`crate::crease`]);
//! - a contact of the blend, its own rail's (a chamfer's as a round's), stands past a flat
//!   face beside a wall by more than its certified bound and the part's tolerance
//!   ([`rail`]), and no end of the edge is on that face. Where a contact found is within them of
//!   the face the blend is refused, naming the face ([`RollWhy::Level`]). Where the plan read no
//!   overflow the face is asked about too, by the contact's bound alone, between exact walls
//!   under exact planes ([`level_unread`]). Each rail is read by itself ([`stand`]): one past a
//!   face does not hide the other level with it;
//! - the contacts past that face, or level with it, do not go on from the highest station read to
//!   a free end of the link (row `PF8623`, [`runs_out`]): there the end's own routes take the
//!   blend. Each link is read alone, at its own ends that no other link of the chain joins. A
//!   contact is told against the face's plane, not its outline, so an end past that plane beyond
//!   a dip below it does not count: it may be under a higher part of the solid. A station or an
//!   end that does not solve is left out ([`contacts_along`]);
//! - no edge of the part but those between the face and the walls comes into the column's box
//!   ([`clear`], by enclosures), the columns stand apart ([`Pass::apart`]), and no fill has
//!   material in common with the part;
//! - the part is one solid.
//!
//! **Walls and faces written as NURBS surfaces** (row `PF7262`) stay what they are; no exact
//! surface is put in their place, so the route does not ask whether geometry may be promoted.
//! - A net ends where its control points do, which need not reach over the column. Each such
//!   wall is carried on by its end pieces' own continuation until no side of it stands in a
//!   column ([`carried_on`]). The face, its edges and its parameters do not change.
//! - A wall's material over the column is the side of that surface the part is solid on: a box of
//!   the column and a point of the edge, which the wall runs through, is cut by the surface
//!   itself, and the column taken within that side ([`Pass::block`]). A net that does not
//!   divide the box gives no fill, and the blend is refused.
//! - A net wall is taken unless every control point of it is within the part's tolerance of one
//!   plane, read along its normal in the middle ([`level`]). They hold the surface between them,
//!   so nothing is sampled. A net so flat is no wall of this route, as a plane is none; it is not
//!   put on a plane.
//! - No net is taken as a plane. A contact stands past a face written as a net
//!   where it is higher than every control point of the face along a normal of it ([`level`]),
//!   which shows it past the surface whatever its shape. The column is cut by the net.
//!
//! It is asked before the check that a blend takes all of the part between its rails
//! ([`crate::band_cut`]), whose sections see the neck go and not that the part stays whole
//! round it: here a part of one solid must come out as one ([`parted`], [`RollWhy::Loose`]).
//!
//! The lean, equal walls and a crossing at which the rounds vanish are not asked about: on
//! the filled part they are what they are on any part with room. Once it applies, a step
//! that gives nothing is the blend's refusal.
//!
//! **Sampled: which faces are passed, and how wide.** A contact found past a face proves that the
//! blend passes it, by the contact's own bound. The highest contact found is no greatest one:
//! a peak narrower than two stations may stand unseen ([`stand`]). So a contact level with a face
//! is refused because level and past are not told apart there, not because none is higher, and
//! a face no contact is found past gets no column. That builds nothing by itself: with no column
//! the plan's own overflow is the refusal, and with one the new plan still has to hold.
//!
//! The stations also choose the column's extent, widened
//! past them by half the blend's size. The blend on the filled part is planned afresh with its
//! own certified leaves. A column's sides and top are no part of the answer: where the blend
//! comes on one of them, or beside it, no body is given ([`super::untouched`]), so a column too
//! small, or an exit the stations missed, is refused and not shaped by the column.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, RegionId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{
    Block, Columns, FIND, Made, Meter, PastOpening, Quadric, ROUNDING, Step, Support, built,
    columns, edge_middle, faces_at, faces_of, neighbours_of, one_size, support,
};
use crate::insert::{Blended, InsertError};
use crate::plan::{Overflow, Plan};
use crate::trace::{At, Run, Trace};
use crate::{Bend, BlendAsk, BlendOptions, RollWhy, TraceError};

/// The intervals an edge is read over for the column's extent.
const STATIONS: u32 = 64;

/// How far the column reaches past the contacts read, in sizes of the blend.
const PAST: f64 = 0.5;

/// How often a stretch of an edge is halved to show it clear of a column, or of a rail to show
/// it short of a face.
const HALVINGS: u32 = 12;

/// The blend's contacts at a parameter of the edge, the faces they were solved on in the same
/// order, and their certified bound.
#[derive(Clone, Copy)]
pub(super) struct Contacts {
    pub(super) t: f64,
    pub(super) faces: [FaceId; 2],
    pub(super) feet: [Point3; 2],
    pub(super) bound: f64,
}

/// One rail's contact: its face, its place and its certified bound.
#[derive(Clone, Copy)]
struct Foot {
    face: FaceId,
    at: Point3,
    bound: f64,
}

/// A flat face beside the walls of an edge that no end of the edge is on, the edge starting on
/// the material's side of it.
struct Beside {
    face: FaceId,
    /// A point of its plane, and its unit normal out of the part; of a net, its [`Level`].
    origin: Point3,
    out: Vec3,
    /// How far below that plane the face may lie ([`Level::sag`]).
    sag: f64,
    /// The walls whose rail is enclosed short of it ([`shown_short`]).
    settled: Vec<FaceId>,
}

impl Beside {
    /// How far `p` stands over the face's plane ([`Level`] for a net), out of the part.
    fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.out)
    }
}

/// Where one rail's contacts stand against a flat face ([`stand`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Stand {
    /// One is shown past it.
    Past,
    /// None found is shown past it, and one is not shown short of it. It is no claim that none
    /// stands higher.
    Level,
    /// Every one found is shown short of it. One may still be past, between two stations.
    Short,
}

/// Where the contacts of one rail stand to a face that spans `sag` along its normal, each
/// `(height, bound)`, over its highest, read by its own bound and `least`: the highest can be
/// level by a wide bound where a lower one is past by a narrow one.
fn stand(contacts: impl IntoIterator<Item = (f64, f64)>, sag: f64, least: f64) -> Stand {
    let mut out = Stand::Short;
    for (height, bound) in contacts {
        if height > bound + least {
            return Stand::Past;
        }
        // a height that is no number is not shown short
        if height >= -(bound + least + sag) || (height + bound).is_nan() {
            out = Stand::Level;
        }
    }
    out
}

/// Where the blend passes one flat face.
struct Pass {
    /// The face.
    face: FaceId,
    /// Its plane, z out of the part ([`Level`] for a net).
    frame: Frame,
    /// How far below the frame's plane the face may lie ([`Level::sag`]).
    sag: f64,
    /// The least and greatest of the contacts about the pass, in the frame.
    lo: [f64; 2],
    hi: [f64; 2],
    /// The highest contact over the face, and its height.
    top: (Point3, f64),
    /// The edge, its walls and a point of it.
    edge: EdgeId,
    walls: [FaceId; 2],
    on: Point3,
}

/// What the contacts of one edge's blend say of the flat faces asked about ([`passes_along`]).
struct Along {
    /// The faces it is shown past.
    past: Vec<Pass>,
    /// The faces a rail of it is level with.
    level: Vec<FaceId>,
    /// Whether some rail was read short of a face, which is by samples alone.
    sampled: bool,
    /// The faces the blend's own end stands past or level with ([`runs_out`]).
    ends: Vec<FaceId>,
}

impl Pass {
    /// Whether the columns of `self` and `o`, each `past` wider than its contacts, meet.
    fn meets(&self, o: &Self, past: f64) -> bool {
        let apart =
            |a: &Self, b: &Self| a.hi.iter().zip(b.lo).any(|(hi, lo)| hi + past < lo - past);
        self.face == o.face && !apart(self, o) && !apart(o, self)
    }

    /// The corners of its column, `past` wider and higher than its contacts, stood on the face.
    fn corners(&self, past: f64) -> Vec<Point3> {
        let (o, x, y, z) = axes(&self.frame);
        let ends = |k: usize| {
            [(self.lo, -past), (self.hi, past)]
                .map(|(v, d)| v.get(k).copied().unwrap_or(f64::NAN) + d)
        };
        let heights = [-self.sag, self.top.1 + past];
        ends(0)
            .into_iter()
            .flat_map(|a| ends(1).map(|b| (a, b)))
            .flat_map(|(a, b)| heights.map(|h| o + x * a + y * b + z * h))
            .collect()
    }

    /// The box a net wall is split in, per axis of the frame: the column `past` wider than its
    /// contacts and the point of the edge, `past` over both. The wall runs through that point,
    /// so it crosses the box where it may pass the column by (row `PF7262`: a chamfer's
    /// contacts past the face are the other wall's alone).
    fn block(&self, past: f64) -> [[f64; 2]; 3] {
        let (o, x, y, z) = axes(&self.frame);
        let on = [x, y, z].map(|d| (self.on - o).dot(d));
        let foot = -(past + self.sag);
        let column = [
            [self.lo[0] - past, self.hi[0] + past],
            [self.lo[1] - past, self.hi[1] + past],
            [foot, self.top.1 + past],
        ];
        let mut out = column;
        for (e, at) in out.iter_mut().zip(on) {
            *e = [e[0].min(at) - past, e[1].max(at) + past];
        }
        out
    }

    /// Whether `q` is in or within `past` of its [`Self::block`].
    fn holds(&self, q: Point3, past: f64) -> bool {
        let (o, x, y, z) = axes(&self.frame);
        self.block(past).iter().zip([x, y, z]).all(|(e, d)| {
            let h = (q - o).dot(d);
            e[0] - past <= h && h <= e[1] + past
        })
    }

    /// Whether the columns of `self` and `o` stand more than `room` apart along an axis of
    /// one of them; columns not shown so may meet.
    fn apart(&self, o: &Self, past: f64, room: f64) -> bool {
        let (a, b) = (self.corners(past), o.corners(past));
        let along = |d: Vec3, p: &[Point3]| {
            p.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let h = (*q - self.top.0).dot(d);
                    (lo.min(h), hi.max(h))
                })
        };
        [&self.frame, &o.frame].into_iter().any(|f| {
            let (_, x, y, z) = axes(f);
            [x, y, z].into_iter().any(|d| {
                let (p, q) = (along(d, &a), along(d, &b));
                p.1 + room < q.0 || q.1 + room < p.0
            })
        })
    }
}

/// The blend `asks` carried on past the flat faces its rails pass, where the plan's overflows
/// are all of that kind (the module doc); `None` where the route does not apply. What the
/// columns and the blend on them spend is on `budget` whichever way the route ends, so the
/// routes asked after it go on from there.
///
/// # Errors
///
/// A spent budget or a stop; the first overflow, refused as a rail leaving its face partway,
/// where the route applies and a step of it gives nothing.
pub(crate) fn carried(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Blended>, InsertError> {
    // a chain with an overflow does not speak for the others
    if let Some(refused) = level_unread(body, plan, asks, cx, budget)? {
        return Err(refused);
    }
    let Some(first) = plan.overflows().first() else {
        return Ok(None);
    };
    let Some((_, _, reach)) = one_size(asks, opts) else {
        return Ok(None);
    };
    // the solids are counted at the end in place of the check that a blend cuts the part
    if crate::crease::solids(body) != 1 {
        return Ok(None);
    }
    let mark = cx.scratch.owed_mark();
    let Some(mut passes) = passes(body, plan, asks, reach, cx, budget)? else {
        return Ok(None);
    };
    // walls written as NURBS surfaces end where their nets do: carried on by their own end
    // pieces over the columns, and the contacts read again on what the blend will run on
    // perf: PF7262: the stations a second time, on such walls only
    let mut held = None;
    if passes
        .iter()
        .flat_map(|p| p.walls)
        .any(|f| net(body, f).is_some())
    {
        let Some(on) = carried_on(body, &passes, reach * PAST, cx) else {
            return Ok(None);
        };
        let Some(again) = self::passes(&on, plan, asks, reach, cx, budget)? else {
            return Ok(None);
        };
        passes = again;
        held = Some(on);
    }
    let body = held.as_ref().unwrap_or(body);
    let Some(ext) = body.bounding_box() else {
        return Ok(None);
    };
    let near = ext.min().distance(ext.max()) * FIND;
    let past = reach * PAST;
    // two columns that may meet are filled with the material of different walls there
    let room = cx.doc.resolution().approx().mm();
    for (i, p) in passes.iter().enumerate() {
        if !passes.iter().skip(i + 1).all(|q| p.apart(q, past, room)) {
            return Ok(None);
        }
    }
    let mut plans = Vec::with_capacity(passes.len());
    for p in &passes {
        if !clear(body, p, past, budget)? {
            return Ok(None);
        }
        let Some(planned) = column_of(body, p, reach, near, cx) else {
            return Ok(None);
        };
        plans.push(planned);
    }
    let mut meter = Meter::new(cx, budget.used(), true, passes.first().map(|p| p.face))?;
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut on_columns = || {
        let refused = || InsertError::Unrolled {
            overflow: Box::new(*first),
            why: RollWhy::Partway,
        };
        let columns = match columns(body, &plans, true, &mut meter, cx)? {
            Columns::Made(c) => c,
            Columns::Inapplicable => return Ok(None),
            Columns::Failed => return Err(refused()),
        };
        let made = Made {
            picked: &picked,
            plans: &plans,
            columns,
            notches: &[],
            near: 0.0,
            retry: false,
            parted: false,
            clear: true,
            mark,
        };
        let done = built(body, asks, opts, made, &mut meter, cx)?.ok_or_else(refused)?;
        if let Some(edge) = parted(&done, passes.first().map(|p| p.edge)) {
            return Err(InsertError::Unrolled {
                overflow: Box::new(*first),
                why: RollWhy::Loose { edge },
            });
        }
        Ok(Some(done))
    };
    let done = on_columns();
    budget.record(meter.used().saturating_sub(budget.used()));
    done
}

/// The edge whose blend left `done`, made of a part of one solid, in more pieces or none: the
/// first whose faces are on two of them, or else `passed`, an edge whose blend passes a face;
/// `None` where the part is whole.
fn parted(done: &Blended, passed: Option<EdgeId>) -> Option<EdgeId> {
    let body = &done.done.body;
    if crate::crease::solids(body) == 1 {
        return None;
    }
    let solid = |f: FaceId| {
        body.regions()
            .filter(|r| r.is_solid())
            .find(|r| r.shells().any(|s| s.faces().any(|(g, _)| g.id() == f)))
            .map(scx_brep::Region::id)
    };
    let on: Vec<(EdgeId, RegionId)> = done
        .made
        .iter()
        .filter_map(|m| Some((m.edge, solid(m.face)?)))
        .collect();
    on.iter()
        .find(|(e, r)| on.iter().any(|(f, q)| e == f && r != q))
        .map(|&(e, _)| e)
        .or(passed)
}

/// The passes of every overflowing chain, those whose columns would meet taken as one; `None`
/// where an overflow is of another kind (the module doc).
fn passes(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    reach: f64,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<Pass>> {
    let least = cx.doc.resolution().approx().mm();
    let mut chains: Vec<usize> = Vec::new();
    for o in plan.overflows() {
        let (Overflow::Leaves { chain, .. } | Overflow::Off { chain, .. }) = o else {
            return Ok(None);
        };
        if !chains.contains(chain) {
            chains.push(*chain);
        }
    }
    let mut out: Vec<Pass> = Vec::new();
    for c in chains {
        let Some(chain) = plan.chains().get(c) else {
            return Ok(None);
        };
        let Some(ask) = asks.get(chain.ask()) else {
            return Ok(None);
        };
        if chain.bend() != Bend::Convex {
            return Ok(None);
        }
        let before = out.len();
        let mut level = None;
        let edges: Vec<EdgeId> = chain
            .chain()
            .links()
            .iter()
            .flat_map(|l| l.pieces().iter())
            .collect();
        for &e in &edges {
            let Some(beside) = beside(body, e, Some(least), budget)? else {
                return Ok(None);
            };
            let found = passes_along(
                body,
                e,
                &edges,
                &beside,
                chain.ask(),
                (ask, least),
                cx,
                budget,
            )?;
            let Some(found) = found else {
                return Ok(None);
            };
            // a face its own end is cut by is an end face, not one it passes (row PF8623)
            let passed = |f: &FaceId| !found.ends.contains(f);
            level = level.or_else(|| found.level.iter().copied().find(passed));
            out.extend(found.past.into_iter().filter(|p| passed(&p.face)));
        }
        if let (Some(face), Some(o)) = (level, plan.overflows().first()) {
            return Err(InsertError::Unrolled {
                overflow: Box::new(*o),
                why: RollWhy::Level { face },
            });
        }
        if out.len() == before {
            return Ok(None);
        }
    }
    Ok(Some(joined(out, reach * PAST)))
}

/// The refusal of a plan one of whose chains without an overflow has a contact within its
/// certified bound of a flat face its walls end at (row `PF6126`): the plan read no rail past the
/// face, and that contact does not say which side it is on, so its body would be one or the other
/// by rounding. Only the bound decides here, not the part's tolerance: a contact shown short of
/// the face, however near, is built as planned.
///
/// A rail whose traced curve is enclosed short of the face by more than its distance from the
/// true contacts ([`shown_short`]) is short everywhere. Where none shows it, the contacts are
/// read at samples, and a rail read short by them alone owes [`Owed::ContactHeightSampled`]: a
/// contact that comes level between two samples, or at one not solved, is not seen.
///
/// Between walls that are each exactly a cylinder or cone, and of faces that are exactly planes: a
/// wall or face written as a NURBS surface is not asked about here.
///
/// perf: the walls' kinds on every plan; between two curved walls, the traced rails enclosed
/// against the flat faces beside them; the contacts along the edge only where that leaves a rail
/// near a face.
fn level_unread(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<InsertError>, InsertError> {
    for (c, chain) in plan.chains().iter().enumerate() {
        if plan
            .overflows()
            .iter()
            .any(|o| crate::crease::overflow_chain(o) == c)
        {
            continue;
        }
        let (Bend::Convex, Some(ask), Some(trace)) =
            (chain.bend(), asks.get(chain.ask()), chain.trace())
        else {
            continue;
        };
        let links = chain.chain().links();
        let edges: Vec<EdgeId> = links.iter().flat_map(|l| l.pieces().iter()).collect();
        for &e in &edges {
            let mut near = Vec::new();
            for mut f in beside(body, e, None, budget)?.unwrap_or_default() {
                f.settled = shown_short(trace, e, &f, budget)?;
                if f.settled.len() < 2 {
                    near.push(f);
                }
            }
            let [a, _] = faces_of(body, e)[..] else {
                continue;
            };
            if near.is_empty() {
                continue;
            }
            let Some(found) =
                passes_along(body, e, &edges, &near, chain.ask(), (ask, 0.0), cx, budget)?
            else {
                continue;
            };
            if let Some(&face) = found.level.first() {
                return Ok(Some(InsertError::Unrolled {
                    overflow: Box::new(Overflow::Off {
                        chain: c,
                        edge: e,
                        face: a,
                    }),
                    why: RollWhy::Level { face },
                }));
            }
            if found.sampled {
                cx.scratch.owe(Owed::ContactHeightSampled, None);
            }
        }
    }
    Ok(None)
}

/// What a plan built past [`carried`] owes for its chains with an overflow: where a contact of one
/// stands within its own certified bound of a flat face its walls end at, the overflow says the
/// rail is off its face, and which side it is on is not proved in either mode (a rail level with
/// the rims along the whole edge is read off its face by a tie, `TraceError::StartsOutside`).
/// It owes [`Owed::ContactHeightSampled`], as a rail read short by its samples does.
///
/// [`carried`] refuses such a level where it applies, on a part of one solid; here another route
/// builds the plan (two bores that cut a wedge free of the part: the ball that touches both at the
/// height of the wedge's top takes the wedge whole, whichever side of it the contacts are).
///
/// perf: on plans with an overflow only, their walls' kinds; between two curved walls, the
/// contacts along the edge, a second time where [`carried`] read them.
pub(crate) fn owe_level(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), InsertError> {
    for (c, chain) in plan.chains().iter().enumerate() {
        let off = |o| crate::crease::overflow_chain(o) == c;
        let (true, Bend::Convex, Some(ask)) = (
            plan.overflows().iter().any(off),
            chain.bend(),
            asks.get(chain.ask()),
        ) else {
            continue;
        };
        let links = chain.chain().links();
        let edges: Vec<EdgeId> = links.iter().flat_map(|l| l.pieces().iter()).collect();
        for &e in &edges {
            let near = beside(body, e, None, budget)?.unwrap_or_default();
            if near.is_empty() {
                continue;
            }
            let ask = (ask, 0.0);
            let found = passes_along(body, e, &edges, &near, chain.ask(), ask, cx, budget)?;
            if found.is_some_and(|f| !f.level.is_empty()) {
                cx.scratch.owe(Owed::ContactHeightSampled, None);
                return Ok(());
            }
        }
    }
    Ok(())
}

/// The walls of `e` whose rail in `trace` is enclosed short of the face by more than the traced
/// rail may stand from the true contacts: its spans' own bounds, or, where its curve is
/// closed-form and has no spans, the tolerance it was traced to.
fn shown_short(
    trace: &Trace,
    e: EdgeId,
    face: &Beside,
    budget: &mut Budget,
) -> Result<Vec<FaceId>, InsertError> {
    let mut out: Vec<FaceId> = Vec::new();
    let mut open: Vec<FaceId> = Vec::new();
    for run in trace.runs().iter().filter(|r| r.covers(e)) {
        for (k, wall) in run.faces().into_iter().enumerate() {
            if !rail_short(run, k, face, budget)? {
                open.push(wall);
            } else if !out.contains(&wall) {
                out.push(wall);
            }
        }
    }
    out.retain(|w| !open.contains(w));
    Ok(out)
}

/// [`shown_short`] of rail `k` of one run.
fn rail_short(
    run: &Run,
    k: usize,
    face: &Beside,
    budget: &mut Budget,
) -> Result<bool, InsertError> {
    let (Some(s), Some(&[t0, t1])) = (run.blend().supports().get(k), run.rails().get(k)) else {
        return Ok(false);
    };
    let level = face.out.dot(face.origin - Point3::ORIGIN);
    let off = run
        .spans()
        .iter()
        .filter_map(|p| p.bound().get(k).copied())
        .reduce(f64::max)
        .unwrap_or_else(|| run.tolerance());
    // the height's own rounding, over the plane's distance from the origin
    let room = off + ROUNDING * (1.0 + level.abs());
    let short = |a: f64, b: f64| {
        let q = if a < b {
            s.rail().enclose_over(a, b)
        } else {
            s.rail().point_over(Ivl::from(a))
        };
        Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi)
            .and_then(|uv| s.surface().range_along(face.out, uv))
            .is_some_and(|h| h.hi - level < -room)
    };
    let mut left = vec![(t0.min(t1), t0.max(t1), 0)];
    while let Some((a, b, depth)) = left.pop() {
        budget.charge(1)?;
        if short(a, b) {
            continue;
        }
        let m = 0.5 * (a + b);
        let at = s.surface().point(s.rail().point(m));
        if depth == HALVINGS || face.height(at) >= -room {
            return Ok(false);
        }
        left.extend([(a, m, depth + 1), (m, b, depth + 1)]);
    }
    Ok(true)
}

/// Whether the wall `feet`, one rail's contacts, stand on is shown never to pass the flat `face`,
/// and each of them not shown short of it (`least` besides its bound) stands on a finite edge the
/// two share, where they run into each other smoothly: such a contact is where the rail rolls
/// over onto the face, and on neither side of it by nothing but rounding
/// (`angled_corner_block`'s bore, chamfered where the round between its two cut planes meets each).
///
/// The wall is the one the solver found the contacts on, not the nearest surface to them. It
/// never passes the face where the face's plane supports it over the heights the contacts take
/// along its axis ([`Quadric::crown`]), to the rounding of the coordinates; a plane that touches
/// it at one place and leans past it elsewhere does not. A contact off the shared edge's ends, on
/// the wall continued, is not excused, nor is one on any other wall.
fn rolls_over(
    body: &Brep,
    feet: &[Foot],
    face: &Beside,
    least: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(wall) = feet.first().map(|f| f.face) else {
        return Ok(false);
    };
    let Some(quadric) = Quadric::of(body, wall).filter(|_| feet.iter().all(|f| f.face == wall))
    else {
        return Ok(false);
    };
    let places: Vec<Point3> = feet.iter().map(|f| f.at).collect();
    if !quadric.under(face.origin, face.out, &places) {
        return Ok(false);
    }
    let mut joins = Vec::new();
    for edge in body.edges() {
        let of = faces_of(body, edge.id());
        if of.contains(&wall)
            && of.contains(&face.face)
            && let EdgeShape::Curve {
                curve: Curve::Line(line),
                interval,
            } = edge.shape()
        {
            joins.push((edge.id(), line, [interval.min(), interval.max()]));
        }
    }
    for foot in feet {
        if face.height(foot.at) < -(foot.bound + least) {
            continue;
        }
        let mut on = false;
        for (edge, line, [a, b]) in &joins {
            let (p, q) = (line.point(*a), line.point(*b));
            let s = (foot.at - p).dot(q - p) / (q - p).dot(q - p);
            if !(0.0..=1.0).contains(&s) {
                continue;
            }
            match crate::chain::smooth_at(body, *edge, a + s * (b - a), budget, cx.stop) {
                Ok(smooth) => on |= smooth,
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => {}
            }
        }
        if !on {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `found` with those whose columns, `past` wider than the contacts, meet taken as one.
fn joined(found: Vec<Pass>, past: f64) -> Vec<Pass> {
    let mut out: Vec<Pass> = Vec::new();
    for mut p in found {
        while let Some(k) = out
            .iter()
            .position(|q| q.meets(&p, past) && q.walls.iter().all(|w| p.walls.contains(w)))
        {
            let q = out.swap_remove(k);
            for (a, b) in p.lo.iter_mut().zip(q.lo) {
                *a = a.min(b);
            }
            for (a, b) in p.hi.iter_mut().zip(q.hi) {
                *a = a.max(b);
            }
            if q.top.1 > p.top.1 {
                p.top = q.top;
            }
        }
        out.push(p);
    }
    out
}

/// The flat faces beside the walls of `e` that no end of the edge is on and whose material's side
/// it starts on. `None` where a wall is not a cylinder or cone, or a face's side is not read. With
/// `nets`, the part's tolerance, a wall or face may be a NURBS surface too: a wall that is not flat
/// to it, and a face by its [`level`].
fn beside(body: &Brep, e: EdgeId, nets: Option<f64>, budget: &mut Budget) -> Step<Vec<Beside>> {
    let [a, b] = faces_of(body, e)[..] else {
        return Ok(None);
    };
    for f in [a, b] {
        let curved = matches!(Quadric::of(body, f), Some(Quadric::Cone { .. }))
            // a net is flat where its control points, which hold it between them, are
            || match nets {
                Some(least) => level(body, f, budget)?.is_some_and(|l| l.sag > least),
                None => false,
            };
        if !curved {
            return Ok(None);
        }
    }
    let (Some(on), Some(edge)) = (edge_middle(body, e), body.edge(e)) else {
        return Ok(None);
    };
    let touched: Vec<FaceId> = edge
        .ends()
        .into_iter()
        .flat_map(|v| faces_at(body, v))
        .collect();
    let mut out = Vec::new();
    for face in neighbours_of(body, &[a, b]) {
        let plane = matches!(Quadric::of(body, face), Some(Quadric::Plane { .. }));
        if touched.contains(&face) || !(plane || nets.is_some()) {
            continue;
        }
        let Some(Level { origin, n, sag }) = level(body, face, budget)? else {
            // a plane whose side is not read
            if plane {
                return Ok(None);
            }
            continue;
        };
        let f = Beside {
            face,
            origin,
            out: n,
            sag,
            settled: Vec::new(),
        };
        // the edge starts on the material's side of the face
        if f.height(on) < -sag {
            out.push(f);
        }
    }
    Ok(Some(out))
}

/// What the contacts of the blend along `e`, a link of the chain `chain` of ask `index`, say of
/// the flat faces `beside` its walls: those shown past, and those a rail is level with, neither
/// shown past them nor short of them by more than a contact's bound and `least`, and not rolling
/// over onto them ([`rolls_over`]). A face that itself spans more than the part's tolerance along
/// its normal says nothing of level.
#[allow(clippy::too_many_arguments)] // the edge as the trace reads it, and the faces
fn passes_along(
    body: &Brep,
    e: EdgeId,
    chain: &[EdgeId],
    beside: &[Beside],
    index: usize,
    (ask, least): (&BlendAsk, f64),
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Along> {
    let (Some(on), Some(edge)) = (edge_middle(body, e), body.edge(e)) else {
        return Ok(None);
    };
    let [a, b] = faces_of(body, e)[..] else {
        return Ok(None);
    };
    let walls = [a, b];
    let refused = |cause| InsertError::Plan(crate::PlanError::Trace { ask: index, cause });
    let (_, [t0, t1]) = crate::chain::curve_of(body, e).map_err(refused)?;
    let step = (t1 - t0) / f64::from(STATIONS);
    let at: Vec<f64> = (1..STATIONS).map(|i| t0 + step * f64::from(i)).collect();
    let rims = crate::closed::Rims::new(body);
    let stations = contacts_along(body, e, chain, ask, &at, &rims, cx, budget).map_err(refused)?;
    // the contacts at an end of the edge no other link of the chain is at
    let [from, to] = edge.ends();
    let ends: Vec<f64> = [(from, t0), (to, t1)]
        .into_iter()
        .filter(|(v, _)| {
            from != to
                && !chain
                    .iter()
                    .any(|&o| o != e && body.edge(o).is_some_and(|o| o.ends().contains(v)))
        })
        .map(|(_, t)| t)
        .collect();
    let at_ends = contacts_along(body, e, chain, ask, &ends, &rims, cx, budget).map_err(refused)?;
    let tolerance = cx.doc.resolution().approx().mm();
    let mut found = Along {
        past: Vec::new(),
        level: Vec::new(),
        sampled: false,
        ends: beside
            .iter()
            .filter(|face| runs_out(&stations, &at_ends, face, least))
            .map(|face| face.face)
            .collect(),
    };
    for face in beside {
        let Some(frame) = crate::fill_past_rim::frame_square_to(face.origin, face.out) else {
            return Ok(None);
        };
        let height = |p: Point3| face.height(p);
        let mut top: Option<Foot> = None;
        for k in 0..2 {
            let mut read = |at: &[f64]| {
                contacts_along(body, e, chain, ask, at, &rims, cx, budget).map_err(refused)
            };
            let feet = rail(&stations, step, k, height, &mut read)?;
            let told = stand(
                feet.iter().map(|f| (height(f.at), f.bound)),
                face.sag,
                least,
            );
            match told {
                Stand::Past => {
                    top = feet
                        .into_iter()
                        .chain(top)
                        .reduce(|p, q| if height(q.at) > height(p.at) { q } else { p });
                }
                Stand::Level => {
                    if face.sag <= tolerance && !rolls_over(body, &feet, face, least, budget, cx)? {
                        found.level.push(face.face);
                    }
                }
                Stand::Short => {
                    found.sampled |= !feet.iter().all(|f| face.settled.contains(&f.face));
                }
            }
        }
        let Some(top) = top else {
            continue;
        };
        // the contacts past the face, and the next either side of them
        let above: Vec<bool> = stations
            .iter()
            .map(|s| s.feet.iter().any(|&p| height(p) > -face.sag))
            .collect();
        let is = |k: Option<usize>| k.and_then(|k| above.get(k)).copied() == Some(true);
        let q = super::seen(&frame, top.at);
        let mut pass = Pass {
            face: face.face,
            frame,
            sag: face.sag,
            lo: [q.x, q.y],
            hi: [q.x, q.y],
            top: (top.at, height(top.at)),
            edge: e,
            walls,
            on,
        };
        for (i, s) in stations.iter().enumerate() {
            if !(is(Some(i)) || is(i.checked_sub(1)) || is(i.checked_add(1))) {
                continue;
            }
            for p in s.feet {
                let q = super::seen(&frame, p);
                pass.lo = [pass.lo[0].min(q.x), pass.lo[1].min(q.y)];
                pass.hi = [pass.hi[0].max(q.x), pass.hi[1].max(q.y)];
            }
        }
        found.past.push(pass);
    }
    Ok(Some(found))
}

/// Whether the rise the highest of `stations` is on goes on to one of the free ends `at_ends` of
/// the link and stands past the face, or level with it, there: the end faces cut the blend, and
/// no neck goes (row `PF8623`). An end past the face's plane beyond a dip below it is another
/// place, where the part may stand higher than the face: the neck goes as with no such end.
fn runs_out(stations: &[Contacts], at_ends: &[Contacts], face: &Beside, least: f64) -> bool {
    let reaches = |s: &Contacts| {
        let short = -(s.bound + least + face.sag);
        s.feet.iter().any(|&p| face.height(p) >= short)
    };
    let highest = |s: &Contacts| {
        let heights = s.feet.iter().map(|&p| face.height(p));
        heights.fold(f64::NEG_INFINITY, f64::max)
    };
    let peak = stations
        .iter()
        .max_by(|a, b| highest(a).total_cmp(&highest(b)))
        .map(|s| s.t);
    let between = |end: &Contacts, s: &Contacts| {
        peak.is_some_and(|p| s.t > p.min(end.t) && s.t < p.max(end.t))
    };
    at_ends
        .iter()
        .any(|end| reaches(end) && stations.iter().filter(|s| between(end, s)).all(reaches))
}

/// The contacts read of rail `k`: at `stations`, `step` apart, and about the highest of them by
/// `height`, sought on between its neighbours by golden sections, so that a rail that passes a
/// face between two stations is met there. A peak between two other stations is not looked for, so
/// this is no bound of the greatest height.
fn rail(
    stations: &[Contacts],
    step: f64,
    k: usize,
    height: impl Fn(Point3) -> f64,
    read: &mut impl FnMut(&[f64]) -> Result<Vec<Contacts>, InsertError>,
) -> Result<Vec<Foot>, InsertError> {
    const GOLDEN: f64 = 0.618_033_988_749_894_9;
    let foot = |s: &Contacts| {
        let (&face, &at) = s.faces.get(k).zip(s.feet.get(k))?;
        Some(Foot {
            face,
            at,
            bound: s.bound,
        })
    };
    let of = |s: &Contacts| foot(s).map_or(f64::NEG_INFINITY, |f| height(f.at));
    let mut out: Vec<Foot> = stations.iter().filter_map(foot).collect();
    let Some(top) = stations.iter().max_by(|x, y| of(x).total_cmp(&of(y))) else {
        return Ok(out);
    };
    let (mut a, mut b) = (top.t - step, top.t + step);
    // 40 sections shrink two steps to 1e-8 of them, below which a height near its
    // greatest does not change
    for _ in 0..40 {
        let (x, y) = (b - (b - a) * GOLDEN, a + (b - a) * GOLDEN);
        let [sx, sy] = read(&[x, y])?[..] else {
            break;
        };
        if of(&sx) > of(&sy) {
            b = y;
        } else {
            a = x;
        }
        out.extend([sx, sy].iter().filter_map(foot));
    }
    Ok(out)
}

/// The blend's contacts at the parameters `at` of `e`, its size measured along `chain` as the
/// trace measures it, on its walls continued: a station with
/// none (at a crossing where the blend vanishes) is left out.
#[allow(clippy::too_many_arguments)] // the trace's reads
pub(super) fn contacts_along(
    body: &Brep,
    e: EdgeId,
    chain: &[EdgeId],
    ask: &BlendAsk,
    at: &[f64],
    rims: &crate::closed::Rims<'_>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Contacts>, TraceError> {
    let mut out = Vec::with_capacity(at.len());
    let mut asked = at.iter();
    let stations: Vec<Option<f64>> = at.iter().map(|&t| Some(t)).collect();
    crate::trace::contacts_along(
        body,
        chain,
        e,
        &ask.size,
        ask.section,
        cx.doc.resolution().approx(),
        &stations,
        budget,
        cx.stop,
        rims,
        |s| {
            if let (Some(&t), At::Contact(c)) = (asked.next(), s) {
                out.push(Contacts {
                    t,
                    faces: c.faces,
                    feet: c.station.feet(),
                    bound: c.station.bound(),
                });
            }
            true
        },
    )?;
    Ok(out)
}

/// Whether every edge of the part but those between the passed face and the walls (and the
/// walls' own seams) is shown clear of the column's box, the box reaching as far below the
/// face as past the contacts: another opening, a feature on the face, the face's own outline
/// or another face passed would meet the blend there, and is not planned with it.
fn clear(body: &Brep, p: &Pass, past: f64, budget: &mut Budget) -> Result<bool, InsertError> {
    let own = [p.face, p.walls[0], p.walls[1]];
    let (o, x, y, z) = axes(&p.frame);
    let within = [
        (x, p.lo[0] - past, p.hi[0] + past),
        (y, p.lo[1] - past, p.hi[1] + past),
        (z, -(past + p.sag), p.top.1 + past),
    ];
    for edge in body.edges() {
        if faces_of(body, edge.id()).iter().all(|f| own.contains(f)) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let slack =
            body.resolution().approx().mm() + edge.accuracy().map_or(0.0, |a| a.acc.length().mm());
        let mut left = vec![(interval.min(), interval.max(), 0)];
        while let Some((a, b, depth)) = left.pop() {
            budget.charge(1)?;
            let q = curve.enclose_over(a, b);
            let outside = within.iter().any(|&(d, lo, hi)| {
                let h = (q.x - Ivl::from(o.x)) * Ivl::from(d.x)
                    + (q.y - Ivl::from(o.y)) * Ivl::from(d.y)
                    + (q.z - Ivl::from(o.z)) * Ivl::from(d.z);
                h.lo > hi + slack || h.hi < lo - slack
            });
            if outside {
                continue;
            }
            if depth == HALVINGS {
                return Ok(false);
            }
            let m = 0.5 * (a + b);
            left.extend([(a, m, depth + 1), (m, b, depth + 1)]);
        }
    }
    Ok(true)
}

/// A frame's origin and axes.
fn axes(f: &Frame) -> (Point3, Vec3, Vec3, Vec3) {
    (f.origin(), f.x().into(), f.y().into(), f.z().into())
}

/// The face's surface, where it is written as a NURBS surface.
fn net(body: &Brep, f: FaceId) -> Option<&Surface> {
    let s = body.face(f)?.surface();
    matches!(s, Surface::Nurbs(_)).then_some(s)
}

/// The level a face's points reach along a normal of it out of the part.
struct Level {
    /// A point no point of the face is over.
    origin: Point3,
    /// The normal.
    n: Vec3,
    /// How far under the origin the face may reach: 0 on a plane.
    sag: f64,
}

/// The [`Level`] of `f`: a plane's own, or a NURBS surface's at the middle of the face, over
/// the control points of the pieces the face is on, which hold the surface between them
/// ([`scx_nurbs_surface::hull::Hull::range_along`]). Nothing is asked of the net's shape: a
/// point over the level is past the face, and one between the level and the sag is not told.
/// `None` for another kind, or a net with no such bound.
fn level(body: &Brep, f: FaceId, budget: &mut Budget) -> Step<Level> {
    if let Some(Quadric::Plane { origin, .. }) = Quadric::of(body, f) {
        return Ok(crate::cliff::outward_at(body, f, origin).map(|n| Level {
            origin,
            n,
            sag: 0.0,
        }));
    }
    let Some((s @ Surface::Nurbs(net), over)) = body
        .face(f)
        .and_then(|face| Some((face.surface(), crate::flat::cover(face)?)))
    else {
        return Ok(None);
    };
    let mid = over.mid();
    let Some(n) = s
        .normal(mid, [Approach::Above; 2])
        .and_then(|n| crate::chain::outward(body, f, n.as_vec()))
    else {
        return Ok(None);
    };
    let (mut lo, mut hi, mut read) = (f64::INFINITY, f64::NEG_INFINITY, 0);
    let bounded = net.visit_hulls_over(&over, |h| {
        let r = h.range_along(n);
        (lo, hi, read) = (lo.min(r.lo), hi.max(r.hi), read + 1);
        Some(())
    });
    budget.charge(read)?;
    if bounded.is_none() || !(hi - lo).is_finite() {
        return Ok(None);
    }
    let at = s.point(mid);
    let up = hi - (at - Point3::new(0.0, 0.0, 0.0)).dot(n);
    Ok(Some(Level {
        origin: at + n * up,
        n,
        sag: hi - lo,
    }))
}

/// `body` with each wall of `passes` written as a NURBS surface carried on by its own end
/// pieces ([`scx_surface::extend`]) out of the columns, `past` wider than the contacts
/// ([`out_of`]): the surface on the face, its parameters, the edges and the ids are as they
/// were. Where the joints' knots are taken out it moves by a certified bound, which every use
/// of the wall carries on into the result ([`scx_brep::Draft::restate_surface`]). `None` where a wall
/// cannot be carried on so far.
///
/// The extent only has to be enough. A surface that does not divide its box gives no
/// fill, and the blend is refused.
fn carried_on(body: &Brep, passes: &[Pass], past: f64, cx: &Cx<'_>) -> Option<Brep> {
    let mut walls: Vec<FaceId> = Vec::new();
    for f in passes.iter().flat_map(|p| p.walls) {
        if net(body, f).is_some() && !walls.contains(&f) {
            walls.push(f);
        }
    }
    let mut draft = body.edit();
    for f in walls {
        let on: Vec<&Pass> = passes.iter().filter(|p| p.walls.contains(&f)).collect();
        let (surface, by) = out_of(net(body, f)?, &on, past)?;
        draft.restate_surface(f, surface, by)?;
    }
    draft.finish(cx.doc).ok().map(|(b, _)| b)
}

/// The NURBS surface `s` with each side of its domain that stands in the column of one of
/// `passes` moved out of it, `past` at a time, by its end pieces' own continuation. A
/// direction it is proved to close along has no end to move, and no side goes farther than
/// a column's own extent. A side is read at [`STATIONS`]: it sizes the surface only
/// ([`carried_on`]). With it, a bound of how far it is from `s` on the domain of `s`.
// perf: PF7262: the net continued again for every step of `past`
fn out_of(s: &Surface, passes: &[&Pass], past: f64) -> Option<(Surface, f64)> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    let [round_u, round_v] = [ParamAxis::U, ParamAxis::V].map(|a| n.closes(a));
    let far = passes
        .iter()
        .map(|p| {
            let sides = p.block(past).map(|e| e[1] - e[0]);
            sides.iter().map(|x| x * x).sum::<f64>().sqrt()
        })
        .fold(0.0, f64::max);
    let d = n.domain();
    // u low, v low, u high, v high
    let mut to = [d.x_min(), d.y_min(), d.x_max(), d.y_max()];
    let mut gone = [0.0; 4];
    let mut on = s.clone();
    let mut joints = Vec::new();
    let mut over = d;
    loop {
        let mut moved = false;
        let [u0, v0, u1, v1] = to;
        // each side: whether it is one of u, its value, whether it is the low one, its range
        let sides = [
            (true, u0, true, [v0, v1]),
            (false, v0, true, [u0, u1]),
            (true, u1, false, [v0, v1]),
            (false, v1, false, [u0, u1]),
        ];
        let ends = to.iter_mut().zip(&mut gone);
        for ((of_u, value, low, [a, b]), (end, gone)) in sides.into_iter().zip(ends) {
            if (of_u && round_u) || (!of_u && round_v) {
                continue;
            }
            // the side's points, and the least speed across it there
            let mut within = false;
            let mut speed = f64::INFINITY;
            for i in 0..=STATIONS {
                let t = a + (b - a) * f64::from(i) / f64::from(STATIONS);
                let inward = if low {
                    Approach::Above
                } else {
                    Approach::Below
                };
                let (at, from, across) = if of_u {
                    (Point2::new(value, t), [inward, Approach::Above], (1, 0))
                } else {
                    (Point2::new(t, value), [Approach::Above, inward], (0, 1))
                };
                let q = on.point(at);
                if passes.iter().any(|p| p.holds(q, past)) {
                    within = true;
                    let jet = on.jet::<1>(at, from);
                    speed = speed.min(jet.get(across.0, across.1)?.length());
                }
            }
            if !within {
                continue;
            }
            if !(speed > 0.0 && *gone <= far) {
                return None;
            }
            *end += past / speed * if low { -1.0 } else { 1.0 };
            *gone += past;
            moved = true;
        }
        if !moved {
            // perf: PF7262: the continuation built once more for its bound
            let own = scx_surface::extended_within(s, over)?;
            let (on, by) = joined_up(on, &joints);
            return Some((on, Ivl::from(own).add_ulp(Ivl::from(by)).hi));
        }
        over = Extent2d::from_bounds(to[0], to[1], to[2], to[3])?;
        let grown = scx_surface::extend(s, over);
        (on, joints) = grown.ok().map(|x| (x.surface, x.joints))?;
    }
}

/// `s`, continued past `joints`, without the knots there: the surface is one polynomial
/// piece across each ([`scx_surface::Continuity::SamePiece`]), so the knots are the
/// representation's, and a rail that crosses the joint would be asked to prove a crossing
/// where nothing changes. Taken out only within the rounding of the net's own points; a joint
/// that would move the surface more stays, and one without which a period of `s` is not proved
/// again (row `PF6060`: a wall trimmed past its seam). With it, the sum of the removals' certified bounds.
fn joined_up(s: Surface, joints: &[scx_surface::Joint]) -> (Surface, f64) {
    let Surface::Nurbs(n) = &s else {
        return (s, 0.0);
    };
    let mut out = (**n).clone();
    let mut by = 0.0;
    for j in joints {
        let size = out
            .points()
            .points()
            .iter()
            .flatten()
            .fold(1.0_f64, |m, x| m.max(x.abs()));
        let rounding = 1024.0 * f64::EPSILON * size;
        let times = out.knot_vector(j.axis).degree();
        let Ok(r) = out.remove_knot(j.axis, j.at, times, rounding) else {
            continue;
        };
        // the net without the knots records no period; a trim may run past the turn
        let round = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .filter(|&a| out.period(a).is_some())
            .try_fold(r.surface, NurbsSurface::with_period);
        if let Ok(joined) = round {
            out = joined;
            by = Ivl::from(by).add_ulp(Ivl::from(r.bound)).hi;
        }
    }
    (Surface::Nurbs(Arc::new(out)), by)
}

/// The column of pass `p`; `None` where a wall gives no support or the contacts no rectangle.
fn column_of(body: &Brep, p: &Pass, reach: f64, near: f64, cx: &Cx<'_>) -> Option<PastOpening> {
    let past = reach * PAST;
    let [x0, y0] = p.lo.map(|v| v - past);
    let [x1, y1] = p.hi.map(|v| v + past);
    let top = p.top.1 + past;
    let at = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| Point2::new(x, y));
    let sides: Vec<Segment> = at
        .iter()
        .zip(at.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let profile = Region::new(sides, Vec::new(), cx.doc.resolution()).ok()?;
    let (o, x, y, z) = axes(&p.frame);
    let corners: Vec<Point3> = at
        .iter()
        .flat_map(|q| [0.0, top].map(|h| o + x * q.x + y * q.y + z * h))
        .collect();
    let across = corners.first()?.distance(*corners.last()?) + x1 - x0 + top + reach;
    let [a, b] = p.walls;
    // perf: PF7262: a prism, a split and a common part per net wall and column
    // as it stands: a NURBS surface's side on which the part is, or is not, solid
    let side = |f: FaceId, solid: bool, block: Option<Box<Block>>| {
        Some(Support::Net {
            by: net(body, f)?.clone(),
            front: body.face(f)?.shell(FaceSide::Front).region().is_solid() == solid,
            block,
        })
    };
    let [bx, by, levels] = p.block(past);
    let block = Block {
        frame: p.frame,
        x: bx,
        y: by,
        levels,
    };
    let wall = |f| {
        side(f, true, Some(Box::new(block))).or_else(|| support(body, f, p.on, &corners, across))
    };
    // through a NURBS face, and cut by it: a face put on the plane beside it would not be one
    // surface with it
    let stands = side(p.face, false, None);
    let foot = if stands.is_some() {
        -(past + p.sag)
    } else {
        0.0
    };
    Some(PastOpening {
        frame: p.frame,
        profile,
        levels: [foot, top],
        cut_levels: [None; 2],
        exits: BTreeSet::new(),
        stands: stands.into_iter().collect(),
        supports: [wall(a)?, wall(b)?],
        lids: Vec::new(),
        // on a wall continued, inside the column's sides and top
        beyond: p.top.0,
        tolerance: near,
        walls: vec![p.face],
        both: true,
        caps: Vec::new(),
        rest: Vec::new(),
        gives: Vec::new(),
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::BooleanOp;

    use super::*;

    /// A pass of a face through `o` with outward normal `n`, its contacts over `lo..hi`, 1 high.
    fn pass(b: &Brep, face: usize, n: Vec3, lo: [f64; 2], hi: [f64; 2]) -> Pass {
        let id = |k: usize| b.faces().nth(k).unwrap().id();
        let o = Point3::new(0.0, 0.0, 0.0);
        let frame = crate::fill_past_rim::frame_square_to(o, n).unwrap();
        Pass {
            face: id(face),
            frame,
            sag: 0.0,
            lo,
            hi,
            top: (o + n, 1.0),
            edge: b.edges().next().unwrap().id(),
            walls: [id(face + 1), id(face + 2)],
            on: o,
        }
    }

    fn block() -> Brep {
        let doc = scx_brep::Document::default();
        let o = Point3::new(0.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let size = [scx_num::units::Length::from_mm(4.0); 3];
        scx_make::block(&frame, size, &mut scx_brep::op::PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A narrow peak past a face, 0.2 of a step wide and 0.5 high. Beside the highest station it
    /// is met. Between two others it is not seen: the answer is level or short by the
    /// contact found, and never past the face by it. A contact at the peak's top would prove it.
    #[test]
    fn a_narrow_peak_between_stations_is_met_or_left_unproved() {
        let least = 1e-6;
        let b = block();
        let faces = [0, 1].map(|k| b.faces().nth(k).unwrap().id());
        let contacts = |peak: f64, floor: f64| {
            move |t: f64| {
                let hill = floor - 1e-3 * (t - 8.0) * (t - 8.0);
                let z = hill.max(0.5 * (1.0 - (t - peak).abs() / 0.1));
                Contacts {
                    t,
                    faces,
                    feet: [Point3::new(t, 0.0, z), Point3::new(t, 0.0, -1.0)],
                    bound: 1e-9,
                }
            }
        };
        // where the rail stands, and the highest contact found
        let told = |feet: &[Foot]| {
            let top = feet.iter().map(|f| f.at.z).fold(f64::MIN, f64::max);
            let at = stand(feet.iter().map(|f| (f.at.z, f.bound)), 0.0, least);
            (at, top)
        };
        let ask = |peak: f64, floor: f64| {
            let at = contacts(peak, floor);
            let stations: Vec<Contacts> = (1..16).map(|i| at(f64::from(i))).collect();
            let mut read = |ts: &[f64]| Ok(ts.iter().map(|&t| at(t)).collect());
            told(&rail(&stations, 1.0, 0, |p| p.z, &mut read).unwrap())
        };
        // the sections' first look is 0.236 of a step to either side of the station
        assert!(matches!(ask(8.236, -0.5 * least), (Stand::Past, z) if z > 0.4));
        for (floor, seen) in [(-0.5 * least, Stand::Level), (-0.1, Stand::Short)] {
            assert_eq!(ask(3.5, floor).0, seen, "{floor}");
        }
        let there = [contacts(3.5, -0.1)(3.5)];
        let mut none = |_: &[f64]| Ok(Vec::new());
        let past = told(&rail(&there, 1.0, 0, |p| p.z, &mut none).unwrap());
        assert_eq!(past, (Stand::Past, 0.5));
    }

    /// Row PF6126 (t2 1231F): each rail is read by its own bounds, whichever is the higher. In
    /// units of 1e-13: at heights 3 and 0, both bounded by 1, one rail is past and the other level;
    /// at 3 bounded by 4 and 2 bounded by 1, the higher is level and the lower past. On one rail
    /// the lower contact's narrow bound shows it past.
    #[test]
    fn each_rail_stands_by_its_own_bound() {
        let u = |x: f64, y: f64| (x * 1e-13, y * 1e-13);
        let told = |rails: [(f64, f64); 2]| rails.map(|c| stand([c], 0.0, 0.0));
        assert_eq!(
            told([u(3.0, 1.0), u(0.0, 1.0)]),
            [Stand::Past, Stand::Level]
        );
        assert_eq!(
            told([u(0.0, 1.0), u(3.0, 1.0)]),
            [Stand::Level, Stand::Past]
        );
        assert_eq!(
            told([u(3.0, 4.0), u(2.0, 1.0)]),
            [Stand::Level, Stand::Past]
        );
        assert_eq!(
            told([u(2.0, 1.0), u(3.0, 4.0)]),
            [Stand::Past, Stand::Level]
        );
        assert_eq!(stand([u(3.0, 4.0), u(2.0, 1.0)], 0.0, 0.0), Stand::Past);
        assert_eq!(stand([u(-1.0, 1.0), u(-3.0, 1.0)], 0.0, 0.0), Stand::Level);
        assert_eq!(stand([u(-3.0, 1.0)], 0.0, 0.0), Stand::Short);
        assert_eq!(stand([u(-3.0, 1.0)], 0.0, 5e-13), Stand::Level);
        assert_eq!(stand([(f64::NAN, 1.0)], 0.0, 0.0), Stand::Level);
    }

    /// Row PF6126 (t2 1231F): `x^2 + z^2 = 100` under `z = 10 + 5e-10 y` turns by 5e-10 at the
    /// middle, which reads as smooth, and stands 5e-8 over the plane 100 along: the plane does not
    /// support it, and `z = 10` does. So with a cone of half angle 45 degrees under its tangent
    /// plane `z = x`, on the nappe it opens up on and not on the other.
    #[test]
    fn a_plane_supports_a_wall_only_where_the_wall_never_passes_it() {
        let round = Quadric::Cone {
            origin: Point3::ORIGIN,
            axis: Vec3::new(0.0, 1.0, 0.0),
            radius: 10.0,
            tan: 0.0,
        };
        let top = Point3::new(0.0, 0.0, 10.0);
        let along = [-100.0, 0.0, 100.0].map(|y| Point3::new(0.0, y, 10.0));
        let up = Vec3::new(0.0, 0.0, 1.0);
        assert!(round.under(top, up, &along));
        assert!(!round.under(top, up * -1.0, &along), "the wall is over it");
        let leaning = Vec3::new(0.0, -5e-10, 1.0);
        assert!(round.under(top, leaning, &along[1..2]), "at the middle");
        assert!(!round.under(top, leaning, &along));

        // radius `h` at the height `h`: the plane's normal points out of the cone, down and out
        let cone = Quadric::Cone {
            origin: Point3::ORIGIN,
            axis: up,
            radius: 0.0,
            tan: 1.0,
        };
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let out = Vec3::new(h, 0.0, -h);
        let at = |z: f64| [Point3::new(z, 0.0, z), Point3::new(2.0 * z, 0.0, 2.0 * z)];
        assert!(cone.under(Point3::ORIGIN, out, &at(1.0)));
        assert!(
            !cone.under(Point3::ORIGIN, out, &at(-1.0)),
            "the other nappe"
        );
    }

    /// Row PF6126 (t2 1231F): a contact level with a flat is excused only on the wall it was
    /// solved on, and only on the finite edge that wall shares with the flat. A block's edge
    /// rounded: the round's crown is its seam with the top.
    #[test]
    fn a_level_contact_is_excused_on_its_own_walls_finite_seam_alone() {
        let b = block();
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let ask = BlendAsk {
            edges: vec![b.edges().next().unwrap().id()],
            size: crate::Size::Radius(scx_num::units::Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let opts = BlendOptions::default();
        let b = crate::blend_with(&b, &[ask], &opts, &mut plain.cx(&doc))
            .unwrap()
            .done
            .body;
        let (seam, wall, flat) = b
            .edges()
            .find_map(|e| {
                let of = faces_of(&b, e.id());
                let is = |plane| {
                    of.iter().copied().find(|&f| {
                        matches!(
                            (Quadric::of(&b, f), plane),
                            (Some(Quadric::Plane { .. }), true)
                                | (Some(Quadric::Cone { .. }), false)
                        )
                    })
                };
                let line = matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                );
                line.then_some((e.id(), is(false)?, is(true)?))
            })
            .unwrap();
        let [p, q] = b.edge(seam).unwrap().ends()[..] else {
            panic!("a seam has two ends")
        };
        let [p, q] = [p, q].map(|v| b.vertex(v).unwrap().point());
        let out = crate::cliff::outward_at(&b, flat, p).unwrap();
        let face = Beside {
            face: flat,
            origin: p,
            out,
            sag: 0.0,
            settled: Vec::new(),
        };
        let other = b
            .faces()
            .map(scx_brep::Face::id)
            .find(|f| ![wall, flat].contains(f))
            .unwrap();
        let mut excused = |on: FaceId, s: f64| {
            let feet = [Foot {
                face: on,
                at: p + (q - p) * s,
                bound: 3e-13,
            }];
            let mut budget = Budget::unlimited();
            rolls_over(&b, &feet, &face, 0.0, &mut budget, &plain.cx(&doc)).unwrap()
        };
        assert!(excused(wall, 0.5));
        assert!(excused(wall, 0.1));
        assert!(!excused(wall, 1.5), "past the seam's end");
        assert!(!excused(wall, -0.5), "before its start");
        assert!(!excused(other, 0.5), "on another wall");
    }

    /// Two columns on one face over unlike walls are not joined, and stand apart only with
    /// room between them; columns on two faces at a corner are told apart in space.
    #[test]
    fn columns_over_unlike_walls_stand_apart_or_are_declined() {
        let b = block();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let one = || pass(&b, 0, z, [0.0, 0.0], [2.0, 2.0]);
        let unlike = |lo: [f64; 2], hi: [f64; 2]| Pass {
            face: one().face,
            ..pass(&b, 1, z, lo, hi)
        };
        // over each other, touching once widened by 0.5, and clear
        for (lo, apart) in [(1.0, false), (3.0, false), (3.1, true)] {
            let two = unlike([lo, 0.0], [lo + 2.0, 2.0]);
            assert_eq!(one().apart(&two, 0.5, 1e-3), apart, "{lo}");
            assert_eq!(two.apart(&one(), 0.5, 1e-3), apart, "{lo}");
            assert_eq!(joined(vec![one(), two], 0.5).len(), 2, "{lo}");
        }
        let side = pass(&b, 1, Vec3::new(1.0, 0.0, 0.0), [-1.0; 2], [1.0; 2]);
        let over = pass(&b, 0, z, [-1.0; 2], [1.0; 2]);
        assert!(!over.apart(&side, 0.5, 1e-3));
        let q = super::super::seen(&over.frame, Point3::new(-9.0, 0.0, 0.0));
        let away = pass(&b, 0, z, [q.x - 1.0, q.y - 1.0], [q.x + 1.0, q.y + 1.0]);
        assert!(away.apart(&side, 0.5, 1e-3));
    }

    /// A net is flat by its control points: one bulged between its corners, the middles of its
    /// sides and its own middle, all nine of which stay on the plane, spans more than the
    /// tolerance along its normal, and the plane's own net spans no more than the rounding.
    #[test]
    fn a_bulge_between_a_nets_nine_points_is_seen() {
        let b = block();
        let doc = scx_brep::Document::default();
        let least = doc.resolution().approx().mm();
        let f = b.faces().next().unwrap().id();
        let flat = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let mut budget = Budget::unlimited();
        assert!(level(&flat, f, &mut budget).unwrap().unwrap().sag < 1e-3 * least);
        let Surface::Nurbs(n) = flat.face(f).unwrap().surface() else {
            panic!("a net");
        };
        let n = n.elevate(ParamAxis::U, 2).unwrap();
        let n = n.elevate(ParamAxis::V, 2).unwrap();
        let up = level(&flat, f, &mut budget).unwrap().unwrap().n * (900.0 * least);
        // x (1 - x) (1 - 2 x) in the cubic basis: 0 at 0, a half and 1
        let c = [0.0, 1.0 / 3.0, -1.0 / 3.0, 0.0];
        let points = (0..4)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| {
                let q = Point3::from(*n.points().get(i, j).unwrap()) + up * (c[i] * c[j]);
                [q.x, q.y, q.z]
            })
            .collect();
        let bulged = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            scx_nurbs_surface::Net::new(4, 4, points).unwrap(),
            None,
        )
        .unwrap();
        let d = bulged.domain();
        let bulged = Surface::Nurbs(Arc::new(bulged));
        let plane = level(&flat, f, &mut budget).unwrap().unwrap();
        let off = |u: f64, v: f64| {
            let at = Point2::new(
                d.x_min() + (d.x_max() - d.x_min()) * u,
                d.y_min() + (d.y_max() - d.y_min()) * v,
            );
            (bulged.point(at) - plane.origin).dot(plane.n).abs()
        };
        for (u, v) in [0.0, 0.5, 1.0]
            .into_iter()
            .flat_map(|u| [0.0, 0.5, 1.0].map(|v| (u, v)))
        {
            assert!(off(u, v) < 1e-3 * least, "{u} {v}");
        }
        assert!(off(0.2, 0.2) > least);
        let mut draft = flat.edit();
        draft.face_mut(f).unwrap().surface = bulged;
        let (body, _) = draft.finish(&doc).unwrap();
        assert!(level(&body, f, &mut budget).unwrap().unwrap().sag > least);
    }

    /// The level of a face that passes the cut of its closed net by less than the uv box tells
    /// is over what lies past the cut too (row `PF7782`).
    #[test]
    fn a_level_is_over_a_bow_a_little_past_the_cut() {
        let least = scx_brep::Document::default().resolution().approx().mm();
        for base in [0.0, scx_num::fmath::powi(2.0, 34)] {
            let sag = |bow| {
                let (body, f) = crate::own_plane::tests::passing(
                    [8.0; 3],
                    ParamAxis::U,
                    base,
                    1.0 / 128.0,
                    bow,
                );
                let level = level(&body, f, &mut Budget::unlimited()).unwrap();
                level.unwrap().sag
            };
            assert!(sag(0.0) < least, "{base}: {}", sag(0.0));
            // the hull's height: its middle control point is four times the bow up
            assert!(sag(1e-3) > 1e-3, "{base}: {}", sag(1e-3));
        }
    }

    /// A round beside a face leaves it touched, and the faces across the part untouched.
    #[test]
    fn a_blend_beside_a_columns_side_is_seen() {
        let b = block();
        let edge = b.edges().next().unwrap().id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: crate::Size::Radius(scx_num::units::Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let opts = BlendOptions::default();
        let done = crate::blend_with(&b, &[ask], &opts, &mut plain.cx(&doc))
            .unwrap()
            .done;
        let ends = b.edge(edge).unwrap().ends();
        let near: Vec<FaceId> = ends.into_iter().flat_map(|v| faces_at(&b, v)).collect();
        for f in b.faces().map(scx_brep::Face::id) {
            let clear = super::super::untouched(&[f], &b, &done.body, &done.changes);
            assert_eq!(clear, !near.contains(&f), "{f:?}");
        }
    }

    /// The bored cube (radius 6, half 10, the second bore leaning 63.5 degrees) with a post
    /// beside the bores on its top face carrying a roof 1 over it.
    fn roofed(cx: &mut Cx<'_>) -> Brep {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let mm = scx_num::units::Length::from_mm;
        let at = |o: [f64; 3], z: [f64; 3]| {
            let o = Point3::new(o[0], o[1], o[2]);
            Frame::new(o, v(z), v([1.0, 0.0, 0.0])).unwrap()
        };
        let up = [0.0, 0.0, 1.0];
        let lean = 63.5_f64.to_radians();
        let (s, c) = (scx_num::fmath::sin(lean), scx_num::fmath::cos(lean));
        let mut body = scx_make::block(&at([-10.0; 3], up), [mm(20.0); 3], cx)
            .unwrap()
            .body;
        for (o, z) in [
            ([0.0, 0.0, -20.0], up),
            ([0.0, -20.0 * s, -20.0 * c], [0.0, s, c]),
        ] {
            let bore = scx_make::cylinder(&at(o, z), mm(6.0), mm(40.0), cx)
                .unwrap()
                .body;
            body = super::super::op(&body, &bore, BooleanOp::Subtract, cx)
                .unwrap()
                .unwrap()
                .body;
        }
        for (o, size) in [
            ([8.5, -10.0, 9.0], [1.5, 20.0, 2.5]),
            ([-10.0, -10.0, 11.0], [20.0, 20.0, 2.0]),
        ] {
            let more = scx_make::block(&at(o, up), size.map(mm), cx).unwrap().body;
            body = super::super::op(&body, &more, BooleanOp::Union, cx)
                .unwrap()
                .unwrap()
                .body;
        }
        body
    }

    /// The roof stands in the fill's way with no edge of it near: the fill is rejected after
    /// its Booleans, and what they spent stays on the budget the blend goes on with, so a
    /// limit that pays for the route, or for the rest, but not for both is exhaustion.
    #[test]
    fn a_rejected_fill_stays_on_the_budget() {
        let doc = scx_brep::Document::default();
        let stop = scx_num::budget::Stop::new();
        let settings = |limit| {
            scx_brep::op::Settings::new()
                .with_proofs(scx_brep::op::Proofs::Sample)
                .with_budget(limit)
        };
        let ample = settings(10_000_000_000);
        let mut scratch = scx_brep::op::Scratch::new();
        let body = roofed(&mut Cx::new(
            &doc,
            &ample,
            &mut scratch,
            &stop,
            &scx_brep::op::NoTrace,
        ));
        let bore = |f: &FaceId| {
            let s = body.face(*f).map(|f| f.surface().clone());
            matches!(s, Some(Surface::Cylinder(_)))
        };
        let edges: Vec<EdgeId> = body
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| {
                let f = faces_of(&body, e);
                f.len() == 2 && f.iter().all(bore)
            })
            .collect();
        let asks = [BlendAsk {
            edges,
            size: crate::Size::Radius(scx_num::units::Length::from_mm(1.5)),
            section: scx_surface::blend::Section::Circle,
        }];
        let opts = BlendOptions::default();
        // the route alone, on a budget of its own
        let mut scratch = scx_brep::op::Scratch::new();
        let mut cx = Cx::new(&doc, &ample, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let tolerance = doc.resolution().approx();
        let mut budget = cx.settings.budget();
        let proofs = cx.settings.proofs;
        let plan = crate::plan::plan_after(
            &body,
            &asks,
            crate::plan::Earlier::default(),
            tolerance,
            &mut budget,
            &stop,
            proofs.into(),
            cx.promotes(),
        )
        .unwrap();
        let planned = budget.used();
        let made = carried(&body, &plan, &asks, &opts, &mut cx, &mut budget).unwrap();
        assert!(made.is_none(), "the fill meets the roof");
        let (route, in_columns) = (budget.used() - planned, cx.scratch.charged());
        assert!(
            in_columns > 0 && in_columns <= route,
            "{in_columns} of {route}"
        );
        // the whole blend, which goes on from there to its refusal
        let blend = |limit: u64| {
            let settings = settings(limit);
            let mut scratch = scx_brep::op::Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
            let e = crate::insert::blend_once(&body, &asks, &opts, &mut cx).unwrap_err();
            (e, scratch.charged())
        };
        let (refused, all) = blend(10_000_000_000);
        assert_ne!(refused.kind(), scx_num::error::ErrorKind::Exhausted);
        let one = (route.max(all - route) + all) / 2;
        assert!(one > route && one > all - route && one < all);
        let (e, _) = blend(one);
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{one} of {all}: {e:?}"
        );
    }
}
