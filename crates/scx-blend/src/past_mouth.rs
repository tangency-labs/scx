// Written for solidcorex. Apache-2.0.
//! A chamfer or round of the rim of a flat face, wider than that face is there, beside a bent wall (row
//! `PF12949`, issue #3668): the inner rim of a hollow part's open end, blended by more than the wall is
//! thick.
//!
//! The blend's contact on the flat face, the *mouth*, runs past the mouth's other rim. The rail goes on
//! in the mouth's plane, and the blend comes out through the wall's far side: what is left of the wall
//! ends lower there. The crease trim builds that where every other face at the rim is a plane, or stands
//! about its edge's own axis, for the region the blend takes is then a prism or a turned one. In a bent
//! wall (a torus, a cylinder that leans, a net) it is neither.
//!
//! **Here** the region is read off a body whose mouth has room:
//! 1. a block under the mouth's plane, wider than the mouth and deeper than the blend;
//! 2. the piece of the block's emptiness that lies on the picked edges' walls (the hollow, for an inner
//!    rim) is cut from the whole block, so its top is the mouth carried on to all sides, whatever the
//!    wall's far side is;
//! 3. the edges are blended there as any others, their corners and ends too: a blend runs on past the end
//!    of an arc, or stops there, by the rule every blend has;
//! 4. the block less the blended block is the region, and the part less the region is the result.
//!
//! So a size past the wall gives what a size within it gives, cut off where the part ends, and nothing
//! changes at the wall's own thickness.
//!
//! **What it takes** ([`read`]) is read from the plan before anything is made: convex chains alone, each on
//! one flat face that a blend of the plan is off, one of the edges there no line, and its wall neither flat
//! nor about the edge's axis. Several mouths are cut one after the other. A choice that names an edge or a
//! vertex of the part (a setback, an end) is not carried to the block, so such a blend is left as it was.
//!
//! **What may be cut.** Only the mouth, the picked edges' own walls and the faces on the loops of the mouth that
//! hold a pick, and on the one loop across the wall from them ([`Reach`]): the outer loop for picks on inner
//! ones, and for picks on the outer loop the inner one, where there is one alone. Stock that lies flush with the
//! open end is part of the end, and is cut with it: its sides border the end. A face that does not border it (a
//! boss further down, the underside of flush stock, a second opening) is told, not cut ([`RollWhy::Blocked`]).
//!
//! **What is checked.** The hollow and the outside are two pieces of the block's emptiness (a mouth whose hollow
//! is open at the side is refused as before). Each picked edge is one edge of the block's, with the same ends, and
//! no two are the same one. The region has no face of the block's own sides or floor, so the blend ends where the
//! part has it end and not where the block does. The cut leaves as many solids as there were and opens no other
//! space, and leaves no face in the mouth's plane: stock that rises past the end where the blend would run beneath
//! it is not undercut. Of each picked edge nothing is left and a face of the blend is there. Two picks may have the same
//! face, where the cut ran theirs together.
//!
//! **Whose a piece is** is read as [`EntityChanges::kept`] and [`EntityChanges::from_operand`] read it: a piece
//! may live on under another's id, one it was merged into. Where one of several entities is asked for by name,
//! such a piece has none ([`Went`]).
//!
//! **What it costs** is all the caller's: every step runs on what the blend's budget has left ([`on_balance`]),
//! and each read of a body or of a history is paid for before it is made.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Became, Cx, Done, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, FaceSide, KeptIndex, Operand,
    Origin, PartError, RegionId, Tracked, VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::balance::on_balance;
use crate::carry_on::{stopped, stops};
use crate::crease_trim::Creased;
use crate::crease_trim::corners::pay_changes;
use crate::fill_past_rim::seen;
use crate::past_opening::{edge_middle_along, edges_beside, edges_through, prism};
use crate::{
    Bend, BlendAsk, BlendOptions, Chamfer, InsertError, MadeFace, NamedFit, Overflow, Plan,
    RollWhy, Size, TraceError,
};

/// How far the block goes past the blend, in the blend's reach from its edges: a size to build with, no bound on
/// the blend. That the blend ends short of the block's own sides is read off the region ([`region`]).
const PAST: f64 = 1.5;

/// The walks over a part of several solids to find those in a tool's way, part them from the rest and put them
/// back ([`crate::set_aside::cut_of`], which charges its Booleans alone): their boxes and picks twice, what is
/// in space, the contacts, the cavities, three partings, the look for what a parting lost, and the joining.
///
/// It is a price in units of the part, paid ahead. It bounds neither the passes really made, nor what is
/// sorted and written of the result, nor how soon a stop is noticed.
const ASIDE: usize = 12;

/// A picked edge on a mouth.
struct Rim {
    edge: EdgeId,
    /// The face across it.
    wall: FaceId,
    chain: usize,
    ask: usize,
}

/// A flat face and the picked edges on it.
struct Mouth {
    face: FaceId,
    /// Its normal, away from the part.
    up: Vec3,
    rims: Vec<Rim>,
    /// How far from its edges the blend reaches.
    reach: f64,
    /// The overflow a refusal names.
    overflow: Overflow,
}

/// The blends this module takes, read from the body; never empty.
pub(crate) struct Mouths(Vec<Mouth>);

impl Mouths {
    /// The overflow of the first.
    pub(crate) fn overflow(&self) -> Option<Overflow> {
        self.0.first().map(|m| m.overflow)
    }
}

/// The blends of `plan`, where they are this module's (module docs, "What it takes"); `None` for any
/// other plan.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn read(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mouths>, InsertError> {
    let mut mouths: BTreeMap<FaceId, Mouth> = BTreeMap::new();
    for o in plan.overflows() {
        pay(1, budget, stop)?;
        let Overflow::Off { face, .. } = *o else {
            continue;
        };
        // a net whose control points lie in one plane is flat too
        if !mouths.contains_key(&face)
            && let Some(n) = crate::flat::exact_plane(body, face, budget, stop)?
            && let Some(up) = crate::chain::outward(body, face, n)
        {
            let mouth = Mouth {
                face,
                up,
                rims: Vec::new(),
                reach: 0.0,
                overflow: *o,
            };
            mouths.insert(face, mouth);
        }
    }
    let named = !(opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner_at.is_empty()
        && opts.opened.is_empty()
        && opts.edge_extensions.is_empty()
        && opts.end_at.is_empty()
        && opts.pinched.is_empty()
        && opts.wedges.is_empty());
    if mouths.is_empty() || named {
        return Ok(None);
    }
    let mut bent = false;
    for (chain, planned) in plan.chains().iter().enumerate() {
        let Some(ask) = asks.get(planned.ask()) else {
            return Ok(None);
        };
        if planned.bend() != Bend::Convex {
            return Ok(None);
        }
        for edge in planned
            .chain()
            .links()
            .iter()
            .flat_map(|l| l.pieces().iter())
        {
            pay(1, budget, stop)?;
            let Some(e) = body.edge(edge) else {
                return Ok(None);
            };
            pay(e.fins().len(), budget, stop)?;
            let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let (face, wall) = match on[..] {
                [a, b] if mouths.contains_key(&a) && !mouths.contains_key(&b) => (a, b),
                [a, b] if mouths.contains_key(&b) && !mouths.contains_key(&a) => (b, a),
                _ => return Ok(None),
            };
            let (Some(m), EdgeShape::Curve { curve, .. }, Some(w)) =
                (mouths.get_mut(&face), e.shape(), body.face(wall))
            else {
                return Ok(None);
            };
            bent |= curve.as_line().is_none() && !turned(curve, w.surface(), tol);
            let reach = match crate::query::outward(body, edge, budget, stop) {
                Ok([(_, a), (_, b)]) => reach(ask, a.dot(b)),
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            };
            m.reach = m.reach.max(reach);
            m.rims.push(Rim {
                edge,
                wall,
                chain,
                ask: planned.ask(),
            });
        }
    }
    let mouths: Vec<Mouth> = mouths.into_values().collect();
    let whole = mouths
        .iter()
        .all(|m| !m.rims.is_empty() && m.reach.is_finite());
    Ok((bent && whole).then_some(Mouths(mouths)))
}

/// Whether the wall `s` is flat, or the edge `c` a circle it stands about: the crease trim's, whose region
/// is then turned about that axis.
fn turned(c: &Curve, s: &Surface, tol: f64) -> bool {
    let Curve::Circle(c) = c else {
        return matches!(s, Surface::Plane(_));
    };
    let (o, axis) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let about = |p: Point3| {
        let off = p - o;
        (off - axis * off.dot(axis)).length() <= tol
    };
    let along = |f: &Frame| Vec3::from(f.z()).cross(axis).length() <= 1e-9 && about(f.origin());
    match s {
        Surface::Plane(_) => true,
        Surface::Cylinder(s) => along(s.frame()),
        Surface::Cone(s) => along(s.frame()),
        Surface::Torus(s) => along(s.frame()),
        Surface::Sphere(s) => about(s.frame().origin()),
        _ => false,
    }
}

/// `n` units paid, the stop looked at first.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    #[cfg(test)]
    tests::paid(stop);
    stop.check()?;
    Ok(budget.charge(n as u64)?)
}

/// Pays for a walk over all of `b`, every slot of its tables.
fn pay_body(b: &Brep, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    let n = b.face_slots() + 2 * b.edge_slots() + b.vertex_slots();
    pay(n + b.shell_slots() + b.region_slots(), budget, stop)
}

/// The body with the blends `on` made (module docs); `None` where a step gives nothing, so the refusal
/// the blend had stands. What its steps owe and warn of
/// is left in the scratch only where the body is.
///
/// # Errors
///
/// [`InsertError::Unrolled`] where a region reaches a face it may not; a spent budget or a stop.
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    on: &Mouths,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let mark = cx.scratch.owed_mark();
    let made = crate::balance::told(budget, cx, |budget, cx| {
        blended(body, asks, on, opts, budget, cx)
    });
    if !matches!(made, Ok(Some(_))) {
        cx.scratch.take_owed(mark);
    }
    made
}

/// [`blend`], what its steps note in the scratch left there.
fn blended(
    body: &Brep,
    asks: &[BlendAsk],
    on: &Mouths,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    // perf: PF12949: a mouth costs four Booleans, three of a block with one pocket and one with the part,
    // and the blend made once on the block; only for sizes this module takes, refused before
    let mut regions: Vec<Region> = Vec::with_capacity(on.0.len());
    for m in &on.0 {
        let Some(r) = region(body, asks, m, opts, budget, cx)? else {
            return Ok(None);
        };
        // one takes nothing another was made from
        let zone = cx.doc.resolution().zone().mm();
        for o in &regions {
            pay(1, budget, cx.stop)?;
            if !o.held.are_disjoint(&r.held, zone) {
                return Ok(None);
            }
        }
        regions.push(r);
    }
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    for (step, (r, m)) in regions.iter().zip(&on.0).enumerate() {
        let Some(done) = taken(body, (&at, changes.as_ref()), r, m, budget, cx)? else {
            return Ok(None);
        };
        let k = operand(step);
        let renumber = |o: Operand| if o == TOOL { k } else { o };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => {
                #[cfg(test)]
                tests::composes(cx.stop);
                let pay = |n: usize| pay(n, budget, cx.stop);
                c.then_by(done.changes, &done.body, renumber, pay)?
            }
        });
        at = done.body;
    }
    let changes = changes.unwrap_or_default();
    // the blend's own faces in the result, each by the pieces of the region's face it is
    let went = Went::read(&changes, budget, cx.stop)?;
    let kept = changes.edges.kept_index(|n| pay(n, budget, cx.stop))?;
    let mut made = Vec::new();
    for (step, (r, m)) in regions.iter().zip(&on.0).enumerate() {
        let before = made.len();
        for (face, f) in &r.faces {
            for p in went.faces(operand(step), *face) {
                pay(1, budget, cx.stop)?;
                made.push(MadeFace {
                    face: p,
                    ..f.clone()
                });
            }
        }
        // the mouth carried on is no face of the part's: it would show under stock that stands on the mouth's
        // plane where the blend runs beneath it
        for f in &r.top {
            pay(1, budget, cx.stop)?;
            if went.faces(operand(step), *f).next().is_some() {
                return Ok(None);
            }
        }
        let new = made.get(before..).unwrap_or_default();
        if !covered(m, new, (&at, &kept), budget, cx.stop)? {
            return Ok(None);
        }
        for w in &r.said {
            for w in w.on_part((operand(step), &went), new, (body, &at), budget, cx.stop)? {
                cx.scratch.note_warning(w);
            }
        }
        if let Some((basis, far)) = r.sampled {
            pay_body(&at, budget, cx.stop)?;
            let Some(b) = crate::crease_sheet::record_sampled(&at, basis, far, new, cx)? else {
                return Ok(None);
            };
            at = b;
        }
    }
    let mut table: Vec<crate::crease::Owned> = Vec::with_capacity(regions.len());
    for r in &regions {
        pay(r.faces.len(), budget, cx.stop)?;
        let rounds = r.faces.iter().map(|(f, m)| (*f, m.edge));
        table.push(crate::crease::Owned::rounds(rounds.collect()));
    }
    // each origin is read for the rounds, and again as it is written
    pay_changes(&changes, budget, cx.stop)?;
    pay_changes(&changes, budget, cx.stop)?;
    let (changes, _) = crate::crease::own_tools(changes, &table);
    Ok(Some((at, changes, made, Vec::new())))
}

/// A Boolean's tool, in its history.
const TOOL: Operand = Operand::from_raw(1);

/// The region of the mouth `step`, in the history of all the cuts.
fn operand(step: usize) -> Operand {
    Operand::from_raw(u32::try_from(step + 1).unwrap_or(u32::MAX))
}

/// The region `r` of the mouth `m` taken from `at`, which the cuts before (`so_far`) made of `body`; `None`
/// where the Boolean refuses, or leaves another number of solids.
///
/// # Errors
///
/// A refusal where the cut opens another space or reaches a face it may not; a spent budget or a stop.
fn taken(
    body: &Brep,
    (at, so_far): (&Brep, Option<&Changes>),
    r: &Region,
    m: &Mouth,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, InsertError> {
    let Some(first) = m.rims.first() else {
        return Ok(None);
    };
    pay(m.rims.len(), budget, cx.stop)?;
    let picks: BTreeSet<EdgeId> = m.rims.iter().map(|r| r.edge).collect();
    let picked = |e: EdgeId| picks.contains(&e);
    pay(at.region_slots(), budget, cx.stop)?;
    if at.lumps().nth(1).is_some() {
        pay_body(&r.body, budget, cx.stop)?;
        for _ in 0..ASIDE {
            pay_body(at, budget, cx.stop)?;
        }
    }
    let done = match crate::set_aside::cut_of(at, &picked, &r.body, budget, cx) {
        Ok(done) => done.ok_or(InsertError::InTheWay { edge: first.edge })?,
        Err(e) => return failed(e, first.chain, cx).map(|()| None),
    };
    pay(
        at.region_slots() + done.body.region_slots(),
        budget,
        cx.stop,
    )?;
    if crate::crease::solids(&done.body) != crate::crease::solids(at) {
        return Ok(None);
    }
    // the pick's own air, on what the cuts before made of it, and each face the cut touched
    for b in [body, at, &done.body] {
        pay_body(b, budget, cx.stop)?;
    }
    for c in so_far.into_iter().chain([&done.changes]) {
        pay_changes(c, budget, cx.stop)?;
        pay_changes(c, budget, cx.stop)?;
    }
    let on = (at, so_far);
    let pick = (first.edge, first.ask);
    if let Some(e) = crate::room::opened(body, on, pick, None, &done.body, &done.changes) {
        return Err(e);
    }
    untouched(on, (&r.may, m), (&done.body, &done.changes), budget, cx)?;
    Ok(Some(done))
}

/// Refuses a cut of `at` (`out`, `changes`) that reached a face other than those the mouth's region `may`, or
/// what the cuts before (`so_far`) made of them.
fn untouched(
    (at, so_far): (&Brep, Option<&Changes>),
    (may, m): (&BTreeSet<FaceId>, &Mouth),
    (out, changes): (&Brep, &Changes),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let mut ok = may.clone();
    if let Some(c) = so_far {
        let now = Became::read(None, c, at, |n| pay(n, budget, cx.stop))?;
        for f in may {
            for g in now.of(Entity::Face(*f), |n| pay(n, budget, cx.stop))? {
                ok.extend(FaceId::of(g));
            }
        }
    }
    // a solid with no pick is out of the cut's way, or was set aside and put back as it was, under new ids
    pay(at.region_slots(), budget, cx.stop)?;
    if at.lumps().nth(1).is_some() {
        pay(m.rims.len(), budget, cx.stop)?;
        let picks: BTreeSet<EdgeId> = m.rims.iter().map(|r| r.edge).collect();
        pay_body(at, budget, cx.stop)?;
        pay_body(at, budget, cx.stop)?;
        for r in crate::set_aside::unpicked(at, &|e| picks.contains(&e)) {
            let shells = at.region(r).into_iter().flat_map(scx_brep::Region::shells);
            ok.extend(shells.flat_map(scx_brep::Shell::faces).map(|(f, _)| f.id()));
        }
    }
    pay_changes(changes, budget, cx.stop)?;
    let mut charge = || pay(1, budget, cx.stop);
    let changed = crate::crease::without_rewritten(at, out, changes, &mut charge)?;
    let Some(face) = crate::room::touched(&changed).find(|f| !ok.contains(f)) else {
        return Ok(());
    };
    // by the part's own name, where a cut before made the face of one of its
    let from = so_far.and_then(|c| c.faces.origins(face));
    let from = from.and_then(|os| os.iter().find_map(own_face));
    Err(InsertError::Unrolled {
        overflow: Box::new(m.overflow),
        why: RollWhy::Blocked {
            face: from.unwrap_or(face),
        },
    })
}

/// The face of the edited body itself that `o` names.
const fn own_face(o: &Origin) -> Option<FaceId> {
    match o {
        Origin::Face(f) => Some(*f),
        _ => None,
    }
}

/// Whether each pick on the mouth `m` is gone from the result `out`, with the pieces of it (`kept`, wherever
/// they went), and has a face among `made`: a face for each pick, which another pick may have too.
fn covered(
    m: &Mouth,
    made: &[MadeFace],
    (out, kept): (&Brep, &KeptIndex<EdgeId>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    pay(m.rims.len() + made.len(), budget, stop)?;
    let with: BTreeSet<EdgeId> = made.iter().map(|f| f.edge).collect();
    let picks: BTreeSet<EdgeId> = m.rims.iter().map(|r| r.edge).collect();
    let left = own(kept, &picks, |e| out.edge(e).is_some(), budget, stop)?;
    Ok(left.is_empty() && picks.is_subset(&with))
}

/// What a step made of the entities `of` of its own body, those still there and the ones another took in among
/// them (`kept`, its history); `live` where they are in its result.
fn own<I: Tracked>(
    kept: &KeptIndex<I>,
    of: &BTreeSet<I>,
    live: impl Fn(I) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<I>, InsertError> {
    let mut out = BTreeSet::new();
    for x in of {
        pay(1, budget, stop)?;
        for y in kept.of(*x) {
            pay(1, budget, stop)?;
            if live(y) {
                out.insert(y);
            }
        }
    }
    Ok(out)
}

/// What a history made of the entities of the tools it names, read once.
#[derive(Default)]
struct Went {
    /// The pieces of each: those made new, and the entities of the body that took one in.
    to: BTreeMap<(Operand, Entity), BTreeSet<Entity>>,
    /// The one of its own kind each piece is of; `None` for a piece of several, of a tool or of the body.
    of: BTreeMap<Entity, Option<Entity>>,
    /// Those found lying on an entity of the body, which is no piece of them.
    lying: BTreeSet<(Operand, Entity)>,
}

impl Went {
    fn read(c: &Changes, budget: &mut Budget, stop: &Stop) -> Result<Self, InsertError> {
        fn kind<I: Tracked>(
            all: &mut Went,
            c: &EntityChanges<I>,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<(), InsertError> {
            for (x, os) in &c.created {
                pay(1 + os.as_slice().len(), budget, stop)?;
                all.piece(*x, os.as_slice(), 0);
            }
            for m in &c.merged {
                pay(1 + m.taken.len(), budget, stop)?;
                // the survivor is the body's own besides
                all.piece(m.survivor, &m.taken, 1);
            }
            for on in &c.coincident {
                pay(1, budget, stop)?;
                all.lying.insert((on.operand, on.entity.into()));
            }
            Ok(())
        }
        let mut all = Self::default();
        kind(&mut all, &c.faces, budget, stop)?;
        kind(&mut all, &c.edges, budget, stop)?;
        kind(&mut all, &c.vertices, budget, stop)?;
        Ok(all)
    }

    /// Reads `x`, which came of `from` and of `others` entities of its kind besides.
    fn piece<I: Tracked>(&mut self, x: I, from: &[Origin], others: usize) {
        let x: Entity = x.into();
        let (mut one, mut sources) = (None, others);
        for o in from {
            let (tool, e) = match *o {
                Origin::Operand(k, e) => (Some(k), e),
                Origin::Face(f) => (None, Entity::Face(f)),
                Origin::Edge(e) => (None, Entity::Edge(e)),
                Origin::Vertex(v) => (None, Entity::Vertex(v)),
                _ => continue,
            };
            // an edge or a vertex can come of a face too
            if I::of(e).is_none() {
                continue;
            }
            sources += 1;
            if let Some(k) = tool {
                self.to.entry((k, e)).or_default().insert(x);
                one = Some(e);
            }
        }
        if one.is_some() {
            let one = one.filter(|_| sources == 1);
            // read twice, it has two sources
            (self.of.entry(x))
                .and_modify(|was| *was = None)
                .or_insert(one);
        }
    }

    /// The pieces of the face `f` of the tool `k`.
    fn faces(&self, k: Operand, f: FaceId) -> impl Iterator<Item = FaceId> + '_ {
        let to = self.to.get(&(k, Entity::Face(f)));
        to.into_iter().flatten().filter_map(|e| FaceId::of(*e))
    }

    /// Whether the face `f` of the tool `k` was found lying on one of the body's.
    fn lies(&self, k: Operand, f: FaceId) -> bool {
        self.lying.contains(&(k, Entity::Face(f)))
    }
}

/// What a warning of the blend on the block is about.
enum About {
    /// The part's own entity.
    Part(Entity),
    /// A face of the region.
    Region(FaceId),
    /// Something of the block's alone: said of the blend's first face.
    Blend,
}

/// A warning of the blend on the block, what its kind names already the part's.
struct Said {
    about: About,
    kind: WarningKind,
}

impl Said {
    /// It on the part's result `at`, once for each piece of the region's face it is about; `made` are the
    /// mouth's faces there, `went` what the cuts made of the region, their tool `k`.
    fn on_part(
        &self,
        (k, went): (Operand, &Went),
        made: &[MadeFace],
        (body, at): (&Brep, &Brep),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Warning>, InsertError> {
        pay(1, budget, stop)?;
        let first = made.first().map(|m| Entity::Face(m.face));
        let mut on: Vec<Entity> = match self.about {
            // an edge asked for is named though the blend took it away
            About::Part(e @ Entity::Edge(x)) if body.edge(x).is_some() => vec![e],
            About::Part(e @ Entity::Face(x)) if at.face(x).is_some() => vec![e],
            About::Part(e @ Entity::Vertex(x)) if at.vertex(x).is_some() => vec![e],
            About::Region(f) => {
                let mut pieces = Vec::new();
                for p in went.faces(k, f) {
                    pay(1, budget, stop)?;
                    pieces.push(Entity::Face(p));
                }
                pieces
            }
            About::Part(_) | About::Blend => Vec::new(),
        };
        if on.is_empty() {
            on.extend(first);
        }
        let kind = self.kind;
        Ok(on
            .into_iter()
            .map(|entity| Warning { entity, kind })
            .collect())
    }
}

/// The part's entity each of the block's is; `None` for one that is of several.
type Names = BTreeMap<Entity, Option<Entity>>;

/// What `x` is by `names`; itself where it is nothing there, or one of several, which `lost` is told.
fn named<I: Tracked>(x: I, names: &Names, lost: &mut bool) -> I {
    let to = names.get(&x.into()).and_then(|e| I::of((*e)?));
    to.unwrap_or_else(|| {
        *lost = true;
        x
    })
}

/// `w`, a warning of the blend on the block, with what it names as the part's by `names`; `None` where the kind
/// names something the part has not, or it is about one of several.
fn told(
    mut w: Warning,
    names: &Names,
    region: &Went,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Said>>, InsertError> {
    pay(1, budget, stop)?;
    let mut lost = [false; 3];
    let [no_edge, no_face, no_vertex] = &mut lost;
    let edge = |e: EdgeId| named(e, names, no_edge);
    let mut face = |f: FaceId| named(f, names, no_face);
    let mut vertex = |v: VertexId| named(v, names, no_vertex);
    if let WarningKind::BlendStoppedAtEnd { end, face: f, .. } = &mut w.kind {
        (*end, *f) = (vertex(*end), face(*f));
    } else {
        crate::insert::kind_named(&mut w.kind, edge, face, vertex);
    }
    if lost.contains(&true) {
        return Ok(None);
    }
    let kind = w.kind;
    let mut all = Vec::new();
    let mut say = |about| all.push(Said { about, kind });
    match (names.get(&w.entity), w.entity) {
        (Some(None), _) => return Ok(None),
        (Some(Some(e)), _) => say(About::Part(*e)),
        (None, Entity::Face(f)) => {
            for p in region.faces(TOOL, f) {
                pay(1, budget, stop)?;
                say(About::Region(p));
            }
        }
        (None, _) => {}
    }
    if all.is_empty() {
        let about = About::Blend;
        all.push(Said { about, kind });
    }
    Ok(Some(all))
}

/// The faces a mouth's region may cut (module docs, "What may be cut").
struct Reach {
    may: BTreeSet<FaceId>,
    /// Whether the picks are proved to lie on inner loops alone.
    inner: bool,
}

impl Reach {
    /// `None` where a loop of the mouth is not proved the outer one or an inner one: which loop is across the
    /// wall is then not told.
    fn read(
        body: &Brep,
        m: &Mouth,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Some(face) = body.face(m.face) else {
            return Ok(None);
        };
        pay(m.rims.len(), budget, stop)?;
        let picks: BTreeSet<EdgeId> = m.rims.iter().map(|r| r.edge).collect();
        let mut may = BTreeSet::from([m.face]);
        may.extend(m.rims.iter().map(|r| r.wall));
        let mut inner = true;
        let (mut outers, mut holes) = (Vec::new(), Vec::new());
        for l in &face.record().loops {
            let (mut beside, mut held) = (BTreeSet::new(), false);
            for u in &l.uses {
                pay(1, budget, stop)?;
                held |= picks.contains(&u.edge);
                if let Some(e) = body.edge(u.edge) {
                    pay(e.fins().len(), budget, stop)?;
                    beside.extend(e.fins().map(|f| f.face));
                }
            }
            let Some(outer) = l.is_outer_paid(face.surface(), |n| pay(n, budget, stop))? else {
                return Ok(None);
            };
            if held {
                inner &= !outer;
                may.append(&mut beside);
            } else if outer {
                outers.push(beside);
            } else {
                holes.push(beside);
            }
        }
        if let [across] = &(if inner { outers } else { holes })[..] {
            pay(across.len(), budget, stop)?;
            may.extend(across);
        }
        Ok(Some(Self { may, inner }))
    }
}

/// What the blend of one mouth takes from the part, made on a body whose mouth has room.
struct Region {
    body: Brep,
    held: Extent3d,
    /// Its faces the blend made, each as the blend's own of the part's edge.
    faces: Vec<(FaceId, MadeFace)>,
    /// What the blend's sampled rails owe, and how far they may be off.
    sampled: Option<(Basis, f64)>,
    /// The part's faces it may cut.
    may: BTreeSet<FaceId>,
    /// Its faces in the mouth's plane.
    top: BTreeSet<FaceId>,
    /// What the blend warned of.
    said: Vec<Said>,
}

/// The region of the mouth `m` (module docs); `None` where a step gives nothing, or a check on the block
/// fails.
///
/// # Errors
///
/// A spent budget, a stop, a defect of the blend, or an end whose place was not told.
fn region(
    body: &Brep,
    asks: &[BlendAsk],
    m: &Mouth,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Region>, InsertError> {
    let Some(reach) = Reach::read(body, m, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(block) = block(body, m, budget, cx)? else {
        return Ok(None);
    };
    let Some(wide) = widened(body, &block, m, reach.inner, budget, cx)? else {
        return Ok(None);
    };
    let Wide {
        body: wide,
        top,
        ends,
        mut names,
    } = wide;
    let Some(of) = same_edges(body, &wide, m, budget, cx)? else {
        return Ok(None);
    };
    let mut on: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
    for (e, r) in &of {
        pay(1, budget, cx.stop)?;
        on.entry(r.ask).or_default().push(*e);
        names.insert(Entity::Edge(*e), Some(Entity::Edge(r.edge)));
    }
    let mut carry = Vec::with_capacity(on.len());
    for (ask, edges) in &on {
        pay(1 + 3 * edges.len(), budget, cx.stop)?;
        let Some(ask) = asks.get(*ask).and_then(|a| carried(a, m, (&wide, edges))) else {
            return Ok(None);
        };
        carry.push(ask);
    }
    let opts = BlendOptions {
        named_fit: NamedFit::Estimated,
        ..opts.clone()
    };
    let earlier = crate::plan::Earlier::default();
    let mark = cx.scratch.owed_mark();
    let made = on_balance(
        budget,
        cx,
        |cx| crate::insert::blend_placed(&wide, &carry, &opts, earlier, cx),
        |b| b.as_ref().map_or(0, |b| b.done.report.work),
    )?;
    let made = match made {
        Ok(made) => made,
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Err(e) if e.end_unread() => {
            return Err(match of.values().next() {
                Some(r) => e.end_on_part(r.edge),
                None => e,
            });
        }
        Err(e) if e.kind() == ErrorKind::Defect => return Err(e),
        Err(_) => return Ok(None),
    };
    // a face of its own at a corner is not told of on the part
    pay(made.corners.len(), budget, cx.stop)?;
    if made.corners.iter().any(|c| !c.faces().is_empty()) {
        return Ok(None);
    }
    let mut warned = made.done.report.warnings;
    warned.append(&mut cx.scratch.take_warnings(mark));
    let blended = &made.done.body;
    let Some(cut) = less(&wide, blended, m, budget, cx)? else {
        return Ok(None);
    };
    // the block's own sides and floor are none of the region's
    let live = |f: FaceId| cut.body.face(f).is_some();
    let kept = (cut.changes.faces).kept_index(|n| pay(n, budget, cx.stop))?;
    if !own(&kept, &ends, live, budget, cx.stop)?.is_empty() {
        return Ok(None);
    }
    let top = own(&kept, &top, live, budget, cx.stop)?;
    let went = Went::read(&cut.changes, budget, cx.stop)?;
    let (mut faces, mut sampled) = (Vec::new(), None);
    for f in &made.made {
        pay(1, budget, cx.stop)?;
        let Some(r) = of.get(&f.edge) else {
            return Ok(None);
        };
        for piece in went.faces(TOOL, f.face) {
            pay(1, budget, cx.stop)?;
            let own = MadeFace {
                face: piece,
                edge: r.edge,
                chain: r.chain,
                ask: r.ask,
                blend: f.blend.clone(),
                wedge: None,
            };
            faces.push((piece, own));
        }
        for u in blended
            .face(f.face)
            .into_iter()
            .flat_map(scx_brep::Face::uses)
        {
            pay(1, budget, cx.stop)?;
            let Some(r) = u.edge().accuracy().filter(|r| r.basis.owes().is_some()) else {
                continue;
            };
            let (b, y) = (r.basis, r.acc.length().mm());
            sampled = Some(match sampled {
                None => (b, y),
                Some((a, x)) => (Basis::join(a, b), f64::max(x, y)),
            });
        }
    }
    let mut said = Vec::new();
    for w in warned {
        // what a face owes stands on its edges, and is carried from there
        if matches!(
            w.kind,
            WarningKind::Sampled { .. } | WarningKind::Decided { .. }
        ) {
            continue;
        }
        let Some(mut told) = told(w, &names, &went, budget, cx.stop)? else {
            return Ok(None);
        };
        said.append(&mut told);
    }
    pay_body(&cut.body, budget, cx.stop)?;
    let held = cut.body.bounding_box();
    Ok(held.filter(|_| !faces.is_empty()).map(|held| Region {
        body: cut.body,
        held,
        faces,
        sampled,
        may: reach.may,
        top,
        said,
    }))
}

/// The picks on the mouth `m` by the edge of the block `wide` each is: the one through its middle, with the
/// same ends. Both lie where the mouth's plane meets the wall, so that is the same stretch. `None` where one is
/// no such edge, or two are the same.
fn same_edges<'m>(
    body: &Brep,
    wide: &Brep,
    m: &'m Mouth,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<BTreeMap<EdgeId, &'m Rim>>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let beside = on_balance(budget, cx, |cx| edges_beside(wide, cx), |_| 0)??;
    let mut of: BTreeMap<EdgeId, &Rim> = BTreeMap::new();
    for r in &m.rims {
        pay(1, budget, cx.stop)?;
        let Some(middle) = edge_middle_along(body, r.edge) else {
            return Ok(None);
        };
        let through = |cx: &mut Cx<'_>| edges_through(wide, &beside, middle, tol, None, cx);
        let Some(found) = on_balance(budget, cx, through, |_| 0)?? else {
            return Ok(None);
        };
        let [e] = found[..] else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (body.edge(r.edge), wide.edge(e)) else {
            return Ok(None);
        };
        if !same_ends(&a, &b, tol) || of.insert(e, r).is_some() {
            return Ok(None);
        }
    }
    Ok(Some(of))
}

/// Whether the edges `a` and `b` have the same ends, in either order, or both close on themselves.
fn same_ends(a: &scx_brep::Edge<'_>, b: &scx_brep::Edge<'_>, tol: f64) -> bool {
    let closed = |e: &scx_brep::Edge<'_>| e.start().id() == e.end().id();
    if closed(a) || closed(b) {
        return closed(a) && closed(b);
    }
    let ends = |e: &scx_brep::Edge<'_>| [e.start().point(), e.end().point()];
    let ([p, q], [r, s]) = (ends(a), ends(b));
    let near = |x: Point3, y: Point3| (x - y).length() <= tol;
    near(p, r) && near(q, s) || near(p, s) && near(q, r)
}

/// `ask` for the edges the block has for its own, its first size on the same side of them; `None` where the
/// size names a wall while the ask has several edges here, or is a law along the part's own edges.
fn carried(ask: &BlendAsk, m: &Mouth, (wide, edges): (&Brep, &[EdgeId])) -> Option<BlendAsk> {
    let side = |along: FaceId| {
        let mut on = BTreeSet::new();
        for e in edges {
            for f in wide.edge(*e)?.fins().map(|f| f.face) {
                let top = crate::runout::outward(wide, f).is_some_and(|n| n.dot(m.up) > 0.5);
                if top == (along == m.face) {
                    on.insert(f);
                }
            }
        }
        let mut on = on.into_iter();
        on.next().filter(|_| on.next().is_none())
    };
    // a law may be long
    if matches!(ask.size, Size::Law(_)) {
        return None;
    }
    let mut size = ask.size.clone();
    match &mut size {
        Size::Radius(_)
        | Size::Touches(_)
        | Size::ChordWidth(_)
        | Size::Chamfer(Chamfer::Equal(_)) => {}
        Size::Chamfer(
            Chamfer::Distances { along, .. }
            | Chamfer::Offsets { along, .. }
            | Chamfer::DistanceAngle { along, .. },
        ) => *along = side(*along)?,
        Size::Law(_) => return None,
    }
    Some(BlendAsk {
        edges: edges.to_vec(),
        size,
        section: ask.section,
    })
}

/// How far from the edge a blend of `ask` reaches where the faces' outward normals make the angle of cosine
/// `along`: [`crate::past_voids::reach`], and for a distance and an angle the longer of the two sides at
/// the edge.
fn reach(ask: &BlendAsk, along: f64) -> f64 {
    if let Size::Chamfer(Chamfer::DistanceAngle {
        distance, angle, ..
    }) = ask.size
    {
        let wedge = core::f64::consts::PI - fmath::acos(along.clamp(-1.0, 1.0));
        let far = fmath::sin(wedge + angle);
        return if far > 0.0 {
            distance.mm() * (fmath::sin(angle) / far).max(1.0)
        } else {
            f64::INFINITY
        };
    }
    crate::past_voids::reach(ask, along)
}

/// The block under a mouth's plane.
struct Block {
    body: Brep,
    /// Its top, in the mouth's plane.
    top: BTreeSet<FaceId>,
    /// Its sides and its floor.
    ends: BTreeSet<FaceId>,
    /// The edges its top has with its sides.
    rim: BTreeSet<EdgeId>,
}

/// The block under the mouth's plane, as deep as the blend reaches and wider than the mouth.
fn block(
    body: &Brep,
    m: &Mouth,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Block>, InsertError> {
    // the mouth's box, and the four sides of the block, its top and floor
    for l in body.face(m.face).iter().flat_map(|f| &f.record().loops) {
        pay(1 + l.uses.len(), budget, cx.stop)?;
    }
    pay(6, budget, cx.stop)?;
    let read = || {
        let face = body.face(m.face)?;
        let (at, along) = match face.surface() {
            Surface::Plane(p) => (p.frame().origin(), Vec3::from(p.frame().x())),
            _ => edge_middle_along(body, m.rims.first()?.edge)?,
        };
        let frame = Frame::new(at, m.up, along)?;
        let b = face.bounding_box()?;
        let (lo, hi) = (b.min(), b.max());
        let corners = (0..8_u8).map(|i| {
            let of = |k: u8, a: f64, b: f64| if (i >> k) & 1 == 0 { a } else { b };
            seen(
                &frame,
                Point3::new(of(0, lo.x, hi.x), of(1, lo.y, hi.y), of(2, lo.z, hi.z)),
            )
        });
        let over = corners
            .map(Extent2d::from_point)
            .reduce(|a, b| Some(a?.union(b?)))??;
        Some((frame, over.expanded(PAST * m.reach)?))
    };
    let Some((frame, b)) = read() else {
        return Ok(None);
    };
    let (lo, hi) = (b.min(), b.max());
    let (right, left) = (Point2::new(hi.x, lo.y), Point2::new(lo.x, hi.y));
    let sides = [(lo, right), (right, hi), (hi, left), (left, lo)];
    let sides = sides
        .into_iter()
        .map(|(a, b)| Segment::line(a, b))
        .collect();
    let span = [-PAST * m.reach, 0.0];
    let make = |cx: &mut Cx<'_>| prism(&frame, sides, Vec::new(), span, cx);
    let Some(made) = on_balance(budget, cx, make, |_| 0)?? else {
        return Ok(None);
    };
    pay_body(&made, budget, cx.stop)?;
    let (mut top, mut ends) = (BTreeSet::new(), BTreeSet::new());
    let (mut across, mut floor) = (BTreeSet::new(), 0);
    for f in made.faces().map(scx_brep::Face::id) {
        let Some(n) = crate::runout::outward(&made, f) else {
            return Ok(None);
        };
        let along = n.dot(m.up);
        if along > 0.5 {
            top.insert(f);
            continue;
        }
        ends.insert(f);
        if along > -0.5 {
            across.insert(f);
        } else {
            floor += 1;
        }
    }
    if (top.len(), across.len(), floor) != (1, 4, 1) {
        return Ok(None);
    }
    let rim = made.edges().filter(|e| {
        let on = |of: &BTreeSet<FaceId>| e.fins().any(|f| of.contains(&f.face));
        on(&top) && on(&across)
    });
    let rim = rim.map(scx_brep::Edge::id).collect();
    Ok(Some(Block {
        body: made,
        top,
        ends,
        rim,
    }))
}

/// The block with room at the mouth.
struct Wide {
    body: Brep,
    /// What is left of the block's top.
    top: BTreeSet<FaceId>,
    /// What is left of the block's own sides and floor.
    ends: BTreeSet<FaceId>,
    /// The part's entity each of its is.
    names: Names,
}

/// `block` less the piece of its emptiness that lies on the picked edges' walls; `None` where that is all
/// of the emptiness, or not one piece, or is the outside though the picks are on `inner` loops: a hollow
/// open at the side, beside some other pocket.
fn widened(
    body: &Brep,
    block: &Block,
    m: &Mouth,
    inner: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Wide>, InsertError> {
    let Some(empty) = less(&block.body, body, m, budget, cx)? else {
        return Ok(None);
    };
    let went = Went::read(&empty.changes, budget, cx.stop)?;
    let solid = |f: FaceId| {
        let f = empty.body.face(f)?;
        let sides = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region());
        sides
            .into_iter()
            .find(|r| r.is_solid())
            .map(scx_brep::Region::id)
    };
    pay(m.rims.len(), budget, cx.stop)?;
    let walls: BTreeSet<FaceId> = m.rims.iter().map(|r| r.wall).collect();
    // a wall that lies on the block's own side: which piece is beside it is not told
    if walls.iter().any(|w| went.lies(TOOL, *w)) {
        return Ok(None);
    }
    let mut beside: BTreeSet<RegionId> = BTreeSet::new();
    for f in walls.iter().flat_map(|w| went.faces(TOOL, *w)) {
        pay(1, budget, cx.stop)?;
        beside.extend(solid(f));
    }
    let mut beside = beside.into_iter();
    let (Some(held), None) = (beside.next(), beside.next()) else {
        return Ok(None);
    };
    pay(empty.body.region_slots(), budget, cx.stop)?;
    if crate::crease::solids(&empty.body) < 2 {
        return Ok(None);
    }
    if inner {
        let live = |e: EdgeId| empty.body.edge(e).is_some();
        let kept = (empty.changes.edges).kept_index(|n| pay(n, budget, cx.stop))?;
        for e in own(&kept, &block.rim, live, budget, cx.stop)? {
            for f in empty
                .body
                .edge(e)
                .into_iter()
                .flat_map(scx_brep::Edge::fins)
            {
                pay(1, budget, cx.stop)?;
                if solid(f.face) == Some(held) {
                    return Ok(None);
                }
            }
        }
    }
    // read, and its draft written
    pay_body(&empty.body, budget, cx.stop)?;
    pay_body(&empty.body, budget, cx.stop)?;
    // with the voids of what goes, which another solid of the part's in the block leaves in it
    let hollow = match empty.body.part(&[held], cx.doc) {
        Ok((hollow, _)) => hollow,
        Err(PartError::Unfinished(u)) => {
            return Err(crate::pole_fault::unfinished(cx.doc.resolution())(u));
        }
        Err(_) => return Ok(None),
    };
    let Some(wide) = less(&block.body, &hollow, m, budget, cx)? else {
        return Ok(None);
    };
    let live = |f: FaceId| wide.body.face(f).is_some();
    let kept = (wide.changes.faces).kept_index(|n| pay(n, budget, cx.stop))?;
    let ends = own(&kept, &block.ends, live, budget, cx.stop)?;
    let mut names = BTreeMap::new();
    let top = own(&kept, &block.top, live, budget, cx.stop)?;
    for f in &top {
        names.insert(Entity::Face(*f), Some(Entity::Face(m.face)));
    }
    // the hollow keeps the names it had in the emptiness
    for (x, h) in Went::read(&wide.changes, budget, cx.stop)?.of {
        pay(1, budget, cx.stop)?;
        match h.map(|h| went.of.get(&h)) {
            Some(Some(b)) => names.insert(x, *b),
            // of several
            None => names.insert(x, None),
            // the block's own
            Some(None) => None,
        };
    }
    Ok(Some(Wide {
        body: wide.body,
        top,
        ends,
        names,
    }))
}

/// `a` less `b` for the mouth `m`, on what `budget` has left; `None` where the Boolean refuses.
fn less(
    a: &Brep,
    b: &Brep,
    m: &Mouth,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, InsertError> {
    let done = on_balance(
        budget,
        cx,
        |cx| boolean(a, b, BooleanOp::Subtract, cx),
        |r| r.as_ref().map_or(0, |d| d.report.work),
    )?;
    match done {
        Ok(done) => Ok(Some(done)),
        Err(e) => {
            let chain = m.rims.first().map_or(0, |r| r.chain);
            failed(e, chain, cx).map(|()| None)
        }
    }
}

/// A Boolean's failure `e` for the chain `chain`: a refusal leaves the refusal the blend had.
///
/// # Errors
///
/// A stop, a spent budget or a defect.
fn failed(e: BooleanError, chain: usize, cx: &Cx<'_>) -> Result<(), InsertError> {
    if stops(e.kind()) {
        return Err(stopped(e.kind(), cx));
    }
    if e.kind() == ErrorKind::Defect {
        return Err(InsertError::Crease {
            chain,
            cause: crate::crease::CreaseError::Boolean(e),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests;
