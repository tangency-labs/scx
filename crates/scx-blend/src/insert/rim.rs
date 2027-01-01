// Written for solidcorex. Apache-2.0.
//! A corner edge and its continuation across a rim. Round
//! the sharp corner first, then roll the rim around the new support.
//! At a reentrant corner this gives R + r on the cap, not a shelf.
use super::{
    BlendAsk, BlendOptions, Blended, Brep, Cx, EdgeId, FaceId, InsertError, Length, Surface,
};
use crate::{RimCorner, Size};
use scx_brep::{EdgeShape, Origin, Origins};
use scx_curve::Curve;
use scx_surface::blend::Section;
use std::collections::{BTreeMap, BTreeSet};

pub(super) mod ball;
mod local;

struct Rim {
    cap: FaceId,
    faces: BTreeSet<FaceId>,
    small: Length,
    /// Whether the material is outside its rounds.
    hollow: bool,
    arcs: BTreeMap<EdgeId, Vec<EdgeId>>,
}

fn across(body: &Brep, id: EdgeId) -> Option<BTreeSet<FaceId>> {
    Some(body.edge(id)?.fins().map(|f| f.face).collect())
}
fn sides(body: &Brep, id: FaceId) -> Option<BTreeSet<FaceId>> {
    Some(
        body.face(id)?
            .uses()
            .flat_map(|u| u.edge().fins())
            .map(|f| f.face)
            .filter(|&f| f != id)
            .collect(),
    )
}
fn one<T: Copy>(mut it: impl Iterator<Item = T>) -> Option<T> {
    let x = it.next()?;
    it.next().is_none().then_some(x)
}

fn read(b: &Brep, ask: &BlendAsk, fits: Option<&ball::Fits>) -> Option<(Vec<EdgeId>, Vec<Rim>)> {
    let (Size::Radius(big), Section::Circle) = (&ask.size, ask.section) else {
        return None;
    };
    let mut at = BTreeMap::new();
    let mut direct = Vec::new();
    let mut curved = Vec::new();
    for id in ask.edges.iter().copied().collect::<BTreeSet<_>>() {
        let e = b.edge(id)?;
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {
                direct.push(id);
                for v in e.ends() {
                    at.entry(v).or_insert_with(Vec::new).push(id);
                }
            }
            EdgeShape::Curve { .. } => curved.push(id),
            EdgeShape::Collapsed => return None,
        }
    }
    if direct.is_empty() || curved.is_empty() {
        return None;
    }
    // A selected upright can meet a rim at either end. Group by cap,
    // keeping the source arcs and the radius local to that end.
    let mut rims = BTreeMap::<FaceId, Rim>::new();
    let mut retained = BTreeSet::new();
    for arc in curved {
        let line = one(b
            .edge(arc)?
            .ends()
            .into_iter()
            .flat_map(|v| at.get(&v).into_iter().flatten().copied()))?;
        let supports = across(b, line)?;
        let mut found = None;
        let mut hollow = false;
        for g in across(b, arc)? {
            let Surface::Cylinder(c) = b.face(g)?.surface() else {
                continue;
            };
            hollow |= bends_in(b, g, c)?;
            let r = c.radius();
            let planes = sides(b, g)?;
            let f = one(planes.into_iter().filter(|p| {
                !supports.contains(p)
                    && b.face(*p)
                        .is_some_and(|t| matches!(t.surface(), Surface::Plane(_)))
            }))?;
            if found.replace((f, r)).is_some_and(|old| old != (f, r)) {
                return None;
            }
        }
        let (cap, small) = found?;
        // At an inner corner the cap arc has radius R + r. At an
        // outer corner only reorder when R - r is positive. Between
        // unequal rim radii keep the larger end in the ordinary blend
        // together with the upright, then restore the smaller end.
        // An inside corner is one the rim's rounds bend the other way
        // from. A concave wall edge and the hollow rounds of its pocket's
        // floor bend alike, as an outer corner and its rim do; beside
        // convex rounds it is an inside corner as before (row PF8003).
        let inside = !hollow
            && matches!(
                scx_bodyq::convex_mid(b, line, 1e-6),
                Ok(scx_bodyq::Convexity::Concave)
            );
        let stays = match fits {
            None => small.mm() >= big.mm() && !inside,
            Some(fits) => *fits.get(&arc)? == ball::Fit::Rolls,
        };
        if stays {
            retained.insert(cap);
            direct.push(arc);
            continue;
        }
        let rim = match rims.entry(cap) {
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::btree_map::Entry::Vacant(e) => e.insert(Rim {
                cap,
                faces: sides(b, cap)?,
                small,
                hollow,
                arcs: BTreeMap::new(),
            }),
        };
        if rim.small != small || across(b, arc)?.is_disjoint(&rim.faces) {
            return None;
        }
        rim.arcs.entry(line).or_default().push(arc);
    }
    if rims.is_empty() || rims.keys().any(|id| retained.contains(id)) {
        return None;
    }
    Some((direct, rims.into_values().collect()))
}

// A horn at an inside corner has a point for its second rail.
// It closes the gap between the two equal round ends on this cap.
fn horn(b: &Brep, id: FaceId, rim: &Rim) -> Option<[FaceId; 2]> {
    let f = b.face(id)?;
    let Surface::Torus(t) = f.surface() else {
        return None;
    };
    if t.major() != rim.small || t.minor() != rim.small || t.pole().is_none() {
        return None;
    }
    let Surface::Plane(p) = b.face(rim.cap)?.surface() else {
        return None;
    };
    let axis = p.frame().z().as_vec();
    if axis.cross(t.frame().z().as_vec()).length() > 64. * f64::EPSILON
        || ((t.frame().origin() - p.frame().origin()).dot(axis).abs() - rim.small.mm()).abs()
            > b.resolution().zone().mm()
    {
        return None;
    }
    let mut adjacent = sides(b, id)?;
    if !adjacent.remove(&rim.cap) {
        return None;
    }
    let [a, c]: [FaceId; 2] = adjacent.into_iter().collect::<Vec<_>>().try_into().ok()?;
    for g in [a, c] {
        let Surface::Cylinder(side) = b.face(g)?.surface() else {
            return None;
        };
        if side.radius() != rim.small
            || side.frame().z().as_vec().dot(axis).abs() > 64. * f64::EPSILON
        {
            return None;
        }
    }
    Some([a, c])
}

fn recognise(
    b: &Brep,
    rim: &Rim,
    local: bool,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<bool, InsertError> {
    let mut belt = BTreeSet::new();
    let mut corners = Vec::new();
    for &id in &rim.faces {
        if belt.contains(&id) {
            continue;
        }
        if let Some(pair) = horn(b, id, rim) {
            corners.push((id, pair));
            continue;
        }
        let chain = cx
            .metered(budget, |cx| scx_local::blend::identify(b, id, cx))
            .map_err(|cause| InsertError::RimRemoval {
                face: rim.cap,
                cause,
            })?;
        if budget.remaining() == 0
            && matches!(
                chain,
                scx_local::blend::Recognised::NotRecognised {
                    why: scx_local::blend::NotAFillet::TangencyUndecided { .. }
                }
            )
        {
            return Err(InsertError::Exhausted(scx_num::budget::Exhausted {
                limit: budget.limit(),
            }));
        }
        let scx_local::blend::Recognised::Found(chain) = chain else {
            return Ok(false);
        };
        for ((&f, supports), r) in chain
            .faces()
            .iter()
            .zip(chain.supports())
            .zip(chain.circles())
        {
            if supports.contains(&rim.cap) && *r == Some(rim.small.mm()) {
                belt.insert(f);
            }
        }
        if !belt.contains(&id) {
            return Ok(false);
        }
    }
    for (id, [a, c]) in corners {
        if belt.contains(&a) && belt.contains(&c) {
            belt.insert(id);
        }
    }
    Ok(if local {
        rim.faces.is_subset(&belt)
    } else {
        belt == rim.faces
    })
}

// Map a surviving wall to its original straight round. At an old
// corner two strips either meet directly or meet through a horn.
// The rule is per endpoint: a single strip can end in both styles.
fn preserve_turns(
    b: &Brep,
    rim: &Rim,
    removed: &scx_brep::Changes,
    first: &Blended,
    cap: FaceId,
    opts: &mut BlendOptions,
) -> Option<()> {
    use crate::{EdgeTurn, TurnChoice};
    let mut strips = BTreeMap::new();
    let mut horns = BTreeSet::new();
    for &id in &rim.faces {
        if let Some([a, c]) = horn(b, id, rim) {
            horns.insert((a.min(c), a.max(c)));
        } else if matches!(b.face(id)?.surface(), Surface::Cylinder(_)) {
            let Some(wall) = one(sides(b, id)?
                .into_iter()
                .filter(|g| *g != rim.cap && !rim.faces.contains(g)))
            else {
                continue;
            };
            for healed in removed.faces.kept(wall) {
                for current in first.done.changes.faces.kept(healed) {
                    strips.insert(current, id);
                }
            }
        }
    }
    let body = &first.done.body;
    let face = body.face(cap)?;
    for lp in face.loops() {
        for (u, v) in lp.uses().zip(lp.uses().cycle().skip(1)) {
            let strip = |e: scx_brep::Edge<'_>| {
                one(e.fins().filter_map(|fin| strips.get(&fin.face).copied()))
            };
            let (Some(a), Some(c)) = (strip(u.edge()), strip(v.edge())) else {
                continue;
            };
            let turn = if horns.contains(&(a.min(c), a.max(c))) {
                TurnChoice::Auto
            } else if sides(b, a)?.contains(&c) {
                TurnChoice::Mitre
            } else {
                continue;
            };
            opts.edge_turns.push(EdgeTurn {
                edge: u.edge().id(),
                turn,
                group: 0,
                vertex: Some(u.end().id()),
            });
        }
    }
    Some(())
}

/// Whether the material is outside the round `c`, the surface of the face `id`.
fn bends_in(b: &Brep, id: FaceId, c: &scx_surface::Cylinder) -> Option<bool> {
    let front = b.face(id)?.shell(scx_brep::FaceSide::Front).region();
    Some(front.is_solid() == (c.sense() == scx_num::frame::Sense::Forward))
}

/// The blend of one ask whose corners go on over a rim's rounds, by the rule asked
/// ([`BlendOptions::rim_corner`]); `None` where the ordinary construction has it.
pub(super) fn over(
    b: &Brep,
    ask: &BlendAsk,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    match opts.rim_corner {
        RimCorner::AsBefore => rolled_after(b, ask, opts, None, cx),
        RimCorner::Ball => ball::over(b, ask, opts, cx),
    }
}

/// The upright first and the rim's round about it after, at every corner [`read`] gives: by the rule
/// before the choice, or with `fits` where the ball does not fit.
fn rolled_after(
    b: &Brep,
    ask: &BlendAsk,
    opts: &BlendOptions,
    fits: Option<&ball::Fits>,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some((direct, mut rims)) = read(b, ask, fits) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let rule = if fits.is_some() {
        local::Read::Turned
    } else {
        local::Read::AsBefore
    };
    let mut payer = local::Payer {
        budget: &mut budget,
        stop: cx.stop,
        halted: None,
    };
    let plan = local::plan(b, &direct, &mut rims, ask, rule, &mut payer);
    let halted = payer.halted;
    cx.scratch.note_charged(budget.used());
    if let Some(halt) = halted {
        return Err(halt.into());
    }
    let partial = plan.is_some() && rims.len() == 1;
    let mut belt = BTreeSet::new();
    for rim in &rims {
        if !belt.is_disjoint(&rim.faces) || !recognise(b, rim, partial, cx, &mut budget)? {
            if fits.is_some() {
                // for the caller, who does not roll a ball that does not fit
                cx.stop.check()?;
                return Ok(None);
            }
            // A declined proof still charged the caller. Give the
            // original request only what remains, counting the proof once.
            let spent = budget.used();
            let mut result = cx.metered(&mut budget, |cx| {
                super::ordinary(b, std::slice::from_ref(ask), opts, cx)
            })?;
            result.done.report.work = result.done.report.work.saturating_add(spent);
            return Ok(Some(result));
        }
        belt.extend(rim.faces.iter().copied());
    }
    if let Some(plan) = plan {
        return local::over(b, plan, &rims, ask, opts, cx, &mut budget).map(Some);
    }
    let Some(primary) = rims.first() else {
        return Ok(None);
    };
    // From here on this is the chosen construction. Never repeat
    // the request on the original body after spending its budget.
    let lost = || InsertError::RimTopology { face: primary.cap };
    let recognition = budget.used();
    let refused = |cause| match cause {
        scx_local::LocalError::Stopped => InsertError::Stopped,
        _ => InsertError::RimRemoval {
            face: primary.cap,
            cause,
        },
    };
    let (removed, left) = cx
        .metered(&mut budget, |cx| {
            scx_local::delete_as_step(b, &belt.into_iter().collect::<Vec<_>>(), cx)
        })
        .map_err(refused)?;
    let charge = removed
        .report
        .work
        .saturating_sub(budget.used() - recognition);
    cx.scratch.note_charged(charge);
    budget.charge(charge)?;
    let mut old = BTreeMap::new();
    let mut picks = Vec::new();
    for e in direct {
        let Some(g) = one(removed.changes.edges.kept(e).into_iter()) else {
            return Err(lost());
        };
        old.insert(g, e);
        picks.push(g);
    }
    let large = BlendAsk {
        edges: picks,
        ..ask.clone()
    };
    let before = budget.used();
    let mut first = cx.metered(&mut budget, |cx| {
        super::ordinary(&removed.body, &[large], opts, cx)
    })?;
    let charge = first
        .done
        .report
        .work
        .saturating_sub(budget.used() - before);
    cx.scratch.note_charged(charge);
    budget.charge(charge)?;
    let mut corner_for = BTreeMap::new();
    for m in &mut first.made {
        if let Some(&e) = old.get(&m.edge) {
            m.edge = e;
            corner_for.insert(m.face, e);
        }
    }
    // Restore both ends on the same sharp result. A new corner wall
    // borders both caps, but each rail inherits only its own picked arc.
    let mut sources = BTreeMap::new();
    let mut restore = Vec::new();
    let mut restore_opts = opts.clone();
    for rim in &rims {
        let lost = || InsertError::RimTopology { face: rim.cap };
        let cap = one(removed.changes.faces.kept(rim.cap).into_iter()).ok_or_else(lost)?;
        let plane = one(first.done.changes.faces.kept(cap).into_iter())
            .and_then(|f| first.done.body.face(f))
            .ok_or_else(lost)?;
        if b.face(rim.cap)
            .is_none_or(|f| f.loops().count() != plane.loops().count())
        {
            return Err(lost());
        }
        preserve_turns(
            b,
            rim,
            &removed.changes,
            &first,
            plane.id(),
            &mut restore_opts,
        )
        .ok_or_else(lost)?;
        let mut edges = Vec::new();
        for u in plane.uses() {
            edges.push(u.edge().id());
            for f in u.edge().fins() {
                if let Some(arcs) = corner_for.get(&f.face).and_then(|e| rim.arcs.get(e)) {
                    sources.insert(u.edge().id(), arcs);
                }
            }
        }
        restore.push(BlendAsk {
            edges,
            size: Size::Radius(rim.small),
            section: Section::Circle,
        });
    }
    let mut last = cx.metered(&mut budget, |cx| {
        super::ordinary(&first.done.body, &restore, &restore_opts, cx)
    })?;
    // the sharp rim may run past a flat's outline until the rounds are back (row PF13934)
    cx.metered(&mut budget, |cx| {
        let left = left.through(&first.done.changes, cx)?;
        left.hold(&last.done.body, &last.done.changes, cx)
    })
    .map_err(refused)?;
    let mut answers = BTreeMap::new();
    for m in &last.made {
        if let Some(arcs) = sources.get(&m.edge) {
            answers.insert(m.face, *arcs);
        }
    }
    first.made.retain(|m| last.done.body.face(m.face).is_some());
    // the corners the arcs were are gone from `b`, and the restoring rounds' are the first's
    first.corners = crate::made_corner::joined(
        first.corners,
        last.corners,
        &first.done.changes,
        &last.done.changes,
        &last.done.body,
    );
    first.done = removed.kind().then(first.done).then(last.done);
    first.done.report.work = first.done.report.work.saturating_add(recognition);
    for (f, src) in &mut first.done.changes.faces.created {
        if let Some(arcs) = answers.get(f) {
            let mut origins = src.as_slice().to_vec();
            origins.extend(arcs.iter().copied().map(Origin::Edge));
            *src = Origins::new(origins);
        }
    }
    for m in &mut last.made {
        if let Some(e) = answers.get(&m.face).and_then(|v| v.first()) {
            // The per-cap requests are internal to one public ask.
            m.ask = 0;
            m.edge = *e;
            first.made.push(m.clone());
        }
    }
    Ok(Some(first))
}
