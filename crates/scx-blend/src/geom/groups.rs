// Written for solidcorex. Apache-2.0.
//! One net per group of a chain's faces on the same two supports (row `PF2489`, ruled 12-09
//! (a) refined): the pin builds one fillet geometry per smooth edge sequence
//! (`create_smooth_edge_sequence`, solidcore-blend `fillet_executive/p1.rs`) and splits it
//! into faces by the rails' classification intervals (`split_fillet_geom`,
//! `fillet_solver/p1.rs`), so its faces of consecutive links on one pair of supports are
//! pieces of one surface. Here a group is a maximal path of a chain's faces (runs and roll-on
//! pieces) of different links, on the same two supports in the same order, each meeting the
//! next at a [`EndAt::Join`] on the same vertex. Its first member's run is marched on along
//! the spine joined across the group's links ([`crate::trace::joined_run`]), the net is built
//! once over the whole group, and each member's face is built on that one net (the same
//! `Arc`) over its own part, its spine parameters read through the joined spine's maps.
//! Insert then merges the faces across their Join ribs, keyed by that shared surface.
//!
//! A face whose run or ends the shared net does not carry (a closed form, a pole, a mitred
//! net, a lens, a cap, a spoke, a crest, an open end, a law's size) keeps its own net, as
//! does every face of a group whose joined spine or march does not hold.
//!
//! **Planar groups** (row `PF2540`, beyond the pin, whose face is one B-spline): a group
//! whose every member's blend [`Blend::exact`](scx_surface::blend::Blend::exact) proves a
//! plane, the same plane, between two plane supports (the groove block's first top: the
//! chamfer along its line edge an exact plane, along the round's and the groove's conic
//! edges a net on that plane) is formed first, a closed form among its members too. Each
//! member's face is built on that plane as an exact round's is ([`super::build`]), its
//! rails the lines the plane meets the supports in, each on the line's own parameter run
//! along the member's spine, checked against the traced rails as an analytic rail is. The
//! faces carry the group's key and insert merges them across their Join ribs. No march and
//! no net: the faces left over form net groups as before.
//!
//! **Cost.** One march over the group's span and one net in place of a net per member (the
//! groove block's nine faces certify five nets, not nine); the members' own runs are traced
//! as before (`perf:` the joined march repeats them, row SD279). The net's first spans end at
//! the joined spine's joints, so no span is certified across a member's end.

use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::{Brep, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_surface::blend::{NetFit, Section, Size as BlendSize};

use scx_curve::{Curve, Line};
use scx_num::vector3d::Point3;
use scx_surface::blend::ExactRound;
use scx_surface::{Plane, Surface};

use super::{BlendFace, CHECKS, Ctx, EndAt, GeomError, NetBy, Ready, run_on, spans_on};
use crate::{Leave, Run};

/// One face of a chain, made ready, before it is built.
pub(super) struct Item<'r> {
    pub(super) run: Cow<'r, Run>,
    pub(super) ready: Ready,
    pub(super) leaves: &'r [Leave],
    pub(super) net: NetBy,
    pub(super) proofs: Proofs,
    /// Whether the run's leaves owing a proof are recorded on its face's ends (a run's, not a
    /// roll-on piece's).
    pub(super) owes: bool,
}

/// Each leave of `leaves` owing a proof recorded on `face`'s end it is at (its own end, or the
/// other where the face's ends are `swapped` against its run's), on its rail (the other
/// where `flip`: the face's supports are in the other order from its run's).
pub(super) fn owe_leaves(face: &mut BlendFace, leaves: &[Leave], swapped: bool, flip: bool) {
    for l in leaves {
        let end = if swapped { 1 - l.end() } else { l.end() };
        let rail = if flip { 1 - l.rail() } else { l.rail() };
        if let (Some(owed), Some(slot)) = (
            l.owed,
            face.ends_owed.get_mut(rail).and_then(|e| e.get_mut(end)),
        ) {
            *slot = Some((owed, l.gap()));
        }
    }
}

/// The faces of `items` built on one net per group (module docs), by item; `None` for an item
/// in no group (or in one that does not hold), which the caller builds on its own.
///
/// # Errors
///
/// The build's ([`Ctx::on_shared`]), the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(super) fn shared(
    body: &Brep,
    chain: usize,
    items: &mut [Item<'_>],
    tol: f64,
    fit: NetFit,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Option<BlendFace>>, GeomError> {
    let mut out: Vec<Option<BlendFace>> = vec![None; items.len()];
    // the groups `Blend::exact` proves lie on one plane first (row PF2540): each member on
    // that plane, no net
    let planes: Vec<Option<Plane>> = items.iter().map(plane_of).collect();
    for (k, path) in paths(body, items, |i| planes.get(i).copied().flatten().is_some())
        .into_iter()
        .enumerate()
    {
        if let Some(faces) = planar(body, items, &path, (chain, k), tol, fit, res, budget, stop)? {
            for (m, f) in path.iter().zip(faces) {
                if let Some(slot) = out.get_mut(m.item) {
                    *slot = Some(f);
                }
            }
        }
    }
    let taken: Vec<bool> = out.iter().map(Option::is_some).collect();
    let free =
        |i: usize| !taken.get(i).copied().unwrap_or(true) && items.get(i).is_some_and(eligible);
    for path in paths(body, items, free)
        .into_iter()
        .filter_map(|p| led_by_radial(items, p))
    {
        if let Some(faces) = group(body, items, &path, tol, fit, res, budget, stop)? {
            for (m, f) in path.iter().zip(faces) {
                if let Some(slot) = out.get_mut(m.item) {
                    *slot = Some(f);
                }
            }
        }
    }
    Ok(out)
}

/// `path` read so that a member with a radial end section (row `PF2362`) leads it, or as it
/// is where none has one; `None` where a member other than the lead has one. Such a run is on
/// its centre curve, not its edge, and ends on the radial plane: as the group's first member
/// the joined run is marched on from its own run, its spine and ends kept; as a later member
/// it would be read on its edge through the joined spine's maps, and its face would end on
/// the joined spine's section, off the radial joint's ball (20176's link 22, row PF2811).
fn led_by_radial(items: &[Item<'_>], path: Vec<Member>) -> Option<Vec<Member>> {
    let radial = |m: &Member| {
        items
            .get(m.item)
            .is_some_and(|it| it.run.radial(0) || it.run.radial(1))
    };
    let path = if path.iter().skip(1).any(radial) && path.first().is_some_and(|m| !radial(m)) {
        path.into_iter()
            .rev()
            .map(|m| Member {
                item: m.item,
                from: m.to,
                to: m.from,
            })
            .collect()
    } else {
        path
    };
    (!path.iter().skip(1).any(radial)).then_some(path)
}

/// A member of a group: its item, and its end toward the member before (none for the first).
#[derive(Debug, Clone, Copy)]
struct Member {
    item: usize,
    from: Option<usize>,
    to: Option<usize>,
}

/// Whether `it`'s face can be built on a shared net: on a net (not a closed form, a pole or a
/// mitred net), each end one the shared net carries. A run whose blend is an exact round
/// but whose face geom builds on a net (its rails no rigid copies of its spine, as a chamfer
/// between two planes along a conic spine) is on a net. A chamfer's or a round's section
/// (row PF2544): a group's joined run runs on past the group's own ends as far as the end
/// members' own runs may, so an end face's cut on the shared net reaches past the end as a
/// lone face's does.
fn eligible(it: &Item<'_>) -> bool {
    let r = &it.ready;
    it.net == NetBy::Fit
        && matches!(it.run.blend().section(), Section::Chord | Section::Circle)
        && r.exact.is_none()
        && it.run.closed().is_none()
        && r.caps.iter().all(Option::is_none)
        && r.ends.iter().all(|e| {
            matches!(
                e,
                EndAt::Join(..) | EndAt::Seam(..) | EndAt::Cut(..) | EndAt::Cuts(..)
            )
        })
}

/// Whether an edge with one face on both sides (a closed surface's seam) ends at `v`. The pin
/// splits its fillet geometry where a rail crosses an edge of its support (`split_fillet_geom`
/// by the classification intervals), a seam edge too; scx does not (row `PF2703`, beyond the
/// pin, docs/12 `seam-split-blend-face`): a seam is where a closed surface's parameter wraps,
/// no edge of its shape, so the blend's pieces either side of it are one surface and one face.
/// Only a group that closes on itself keeps its split at a seam ([`paths`]): a closed face
/// needs its seam.
fn on_a_seam(body: &Brep, v: VertexId) -> bool {
    body.vertex(v).is_some_and(|x| {
        x.edges().any(|e| {
            let mut faces = e.fins().map(|f| f.face);
            matches!((faces.next(), faces.next(), faces.next()), (Some(a), Some(b), None) if a == b)
        })
    })
}

/// The Join ends of the eligible items, each `(item, end)`, by vertex and sorted supports.
type JoinEnds = BTreeMap<(VertexId, [FaceId; 2]), Vec<(usize, usize)>>;

/// Per item and end, the item across its Join, that item's end there, and whether the Join's
/// vertex is on a support's seam ([`on_a_seam`]).
type Links = Vec<[Option<(usize, usize, bool)>; 2]>;

/// The groups of the items of `items` that `admit` takes (module docs), each in order from
/// one end of its path, two members or more. A group joins its members across a Join on a
/// support's seam too (row `PF2703`, [`on_a_seam`]), except a group that closes on itself: it
/// is cut at its seam Joins, where its closed face keeps its seam (a ring with none is no
/// group, as before).
fn paths(body: &Brep, items: &[Item<'_>], admit: impl Fn(usize) -> bool) -> Vec<Vec<Member>> {
    // each Join end of an admitted item, by its vertex and the item's supports
    let mut at = JoinEnds::new();
    for (i, it) in items.iter().enumerate() {
        if !admit(i) {
            continue;
        }
        for (end, e) in it.ready.ends.iter().enumerate() {
            if let EndAt::Join(v, _) = e {
                let [a, b] = it.run.faces();
                at.entry((*v, [a.min(b), a.max(b)]))
                    .or_default()
                    .push((i, end));
            }
        }
    }
    let mut next: Links = vec![[None, None]; items.len()];
    for ((v, _), pair) in &at {
        let [(a, ea), (b, eb)] = pair[..] else {
            continue;
        };
        let (Some(ia), Some(ib)) = (items.get(a), items.get(b)) else {
            continue;
        };
        if a == b || ia.run.edge() == ib.run.edge() {
            continue;
        }
        // perf: SD310: a group across a seam's vertex is traced on as one run, which costs
        // more than its pieces apart (open_shaft_flat's round fit 47,374 -> 51,768 units)
        let seam = on_a_seam(body, *v);
        if let Some(sa) = next.get_mut(a).and_then(|n| n.get_mut(ea)) {
            *sa = Some((b, eb, seam));
        }
        if let Some(sb) = next.get_mut(b).and_then(|n| n.get_mut(eb)) {
            *sb = Some((a, ea, seam));
        }
    }
    cut_rings_at_seams(&mut next);
    let mut seen = vec![false; items.len()];
    let mut out = Vec::new();
    for start in 0..items.len() {
        let Some(&[n0, n1]) = next.get(start) else {
            continue;
        };
        // a path starts at an item linked at one end only
        let to = match (n0, n1) {
            (Some(_), None) => 0,
            (None, Some(_)) => 1,
            _ => continue,
        };
        if seen.get(start).copied().unwrap_or(true) {
            continue;
        }
        let mut path = vec![Member {
            item: start,
            from: None,
            to: Some(to),
        }];
        let mut cur = next.get(start).and_then(|n| n.get(to)).copied().flatten();
        while let Some((i, from, _)) = cur {
            if path.iter().any(|m| m.item == i) {
                break;
            }
            let out_end = 1 - from;
            let onward = next.get(i).and_then(|n| n.get(out_end)).copied().flatten();
            path.push(Member {
                item: i,
                from: Some(from),
                to: onward.map(|_| out_end),
            });
            cur = onward;
        }
        for m in &path {
            if let Some(s) = seen.get_mut(m.item) {
                *s = true;
            }
        }
        if path.len() >= 2 {
            out.push(path);
        }
    }
    out
}

/// Each group of `next` that closes on itself (every member linked at both ends, back to the
/// first) unlinked at its Joins on a support's seam: its one face would be closed, and a
/// closed face keeps its seam.
fn cut_rings_at_seams(next: &mut Links) {
    for start in 0..next.len() {
        let mut ring = Vec::new();
        let (mut i, mut out_end) = (start, 0);
        loop {
            let Some((j, from, seam)) = next.get(i).and_then(|n| n.get(out_end)).copied().flatten()
            else {
                ring.clear();
                break;
            };
            ring.push((i, out_end, j, from, seam));
            if j == start {
                break;
            }
            if ring.len() > next.len() {
                ring.clear();
                break;
            }
            (i, out_end) = (j, 1 - from);
        }
        for (i, ei, j, ej, seam) in ring {
            if seam {
                for (k, e) in [(i, ei), (j, ej)] {
                    if let Some(slot) = next.get_mut(k).and_then(|n| n.get_mut(e)) {
                        *slot = None;
                    }
                }
            }
        }
    }
}

/// The plane `it`'s blend is ([`Blend::exact`](scx_surface::blend::Blend::exact), a
/// function of its definition), where it may be a planar group's member (row `PF2540`): both
/// supports planes, on a net or a closed form but no pole, mitred net or tangent close, no
/// cap, and each end one a group's member has. A chamfer between two planes is a plane
/// whatever its spine (the groove block's first top: an exact plane along the line, the
/// same plane along the round's and groove's conic edges, where its face is a net).
fn plane_of(it: &Item<'_>) -> Option<Plane> {
    let Some(ExactRound::Plane(p)) = it.run.exact() else {
        return None;
    };
    let r = &it.ready;
    let ok = it.net == NetBy::Fit
        && it.run.closed().is_none_or(|c| c.pole.is_none())
        && it.run.closes().iter().all(Option::is_none)
        && r.caps.iter().all(Option::is_none)
        && r.ends.iter().all(|e| {
            matches!(
                e,
                EndAt::Join(..) | EndAt::Seam(..) | EndAt::Cut(..) | EndAt::Cuts(..)
            )
        })
        && it
            .run
            .blend()
            .supports()
            .iter()
            .all(|s| matches!(s.surface(), Surface::Plane(_)));
    ok.then_some(p)
}

/// The line two planes meet in, its direction a unit vector; `None` where they are parallel.
fn meet(a: &Plane, b: &Plane) -> Option<Line> {
    let (n1, n2) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let d = n1.cross(n2).normalized()?.as_vec();
    let c = n1.dot(n2);
    let det = 1.0 - c * c;
    if !(det > 0.0) {
        return None;
    }
    // the point of both nearest a's origin: o + x n1 + y n2 on both planes
    let o = a.frame().origin();
    let (h1, h2) = (0.0, n2.dot(b.frame().origin() - o));
    let (x, y) = ((h1 - c * h2) / det, (h2 - c * h1) / det);
    Line::new(o + n1 * x + n2 * y, d).ok()
}

/// The faces of the group `path` built on one plane (row `PF2540`, module docs), in path
/// order, each the member's own face (its run, ends and ribs) on the first member's plane,
/// its rails the lines that plane meets the supports in, each on its own parameter (the
/// line's, run along the member's spine). `None`, and the members built as before, where a
/// member's supports are in the other order, its own plane faces the other way, or a rail
/// traced does not lie on the plane's line within the run's bound and the tolerance at
/// every station checked (as [`super::analytic_rail`] checks a closed form's rails).
///
/// The plane is the definition's own (every member's `Blend::exact` is a plane, the
/// rails checked on it as an analytic rail is), so the group needs no march and no net.
#[allow(clippy::too_many_arguments)]
fn planar(
    body: &Brep,
    items: &[Item<'_>],
    path: &[Member],
    key: (usize, usize),
    tol: f64,
    fit: NetFit,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<BlendFace>>, GeomError> {
    let Some(m0) = path.first().and_then(|m| items.get(m.item)) else {
        return Ok(None);
    };
    let Some(plane) = plane_of(m0) else {
        return Ok(None);
    };
    let lines = m0
        .run
        .blend()
        .supports()
        .each_ref()
        .map(|s| match s.surface() {
            Surface::Plane(q) => meet(&plane, q),
            _ => None,
        });
    let [Some(l0), Some(l1)] = lines else {
        return Ok(None);
    };
    let n = plane.frame().z().as_vec();
    let mut readies = Vec::with_capacity(path.len());
    for m in path {
        let Some(it) = items.get(m.item) else {
            return Ok(None);
        };
        let same = plane_of(it).is_some_and(|p| p.frame().z().as_vec().dot(n) > 0.0);
        if it.run.faces() != m0.run.faces() || !same {
            return Ok(None);
        }
        let reach = it.run.bound() + tol;
        let r = &it.ready;
        let mut curves = Vec::with_capacity(2);
        let mut overs = Vec::with_capacity(2);
        for ((s, over), line) in it
            .run
            .blend()
            .supports()
            .iter()
            .zip(r.overs)
            .zip([&l0, &l1])
        {
            budget.charge(1)?;
            let at = |t: f64| s.surface().point(s.rail().point(t));
            let d = line.direction();
            let along = |p: Point3| d.dot(p - line.origin());
            let off = |p: Point3| (p - line.point(along(p))).length();
            let holds = (0..CHECKS).all(|k| {
                let t = over.min() + over.length() * k as f64 / (CHECKS - 1) as f64;
                off(at(t)) <= reach
            });
            if !holds {
                return Ok(None);
            }
            // the line run along the member's spine, on its own parameter
            let (a, b) = (along(at(over.min())), along(at(over.max())));
            let (curve, a, b) = if a <= b {
                (*line, a, b)
            } else {
                (line.reversed(), -a, -b)
            };
            let Some(o) = Extent1d::new(a, b).filter(|x| x.length() > 0.0) else {
                return Ok(None);
            };
            curves.push(Curve::Line(curve));
            overs.push(o);
        }
        let (Ok(curves), Ok(overs)) = (
            <[Curve; 2]>::try_from(curves),
            <[Extent1d; 2]>::try_from(overs),
        ) else {
            return Ok(None);
        };
        readies.push(Ready {
            ends: r.ends.clone(),
            caps: [None, None],
            crossed: r.crossed,
            turned: r.turned,
            along: r.along,
            overs,
            exact: Some((ExactRound::Plane(plane), curves)),
            ahead: r.ahead,
            owed: r.owed,
            busy: r.busy.clone(),
        });
    }
    let mut out = Vec::with_capacity(path.len());
    for (m, ready) in path.iter().zip(readies) {
        let Some(it) = items.get(m.item) else {
            return Ok(None);
        };
        let mut face = super::build(
            body, &it.run, ready, tol, fit, it.net, it.proofs, res, budget, stop,
        )?;
        face.plane_group = Some(key);
        if it.owes {
            owe_leaves(&mut face, it.leaves, false, false);
        }
        out.push(face);
    }
    Ok(Some(out))
}

/// The largest length a blend's size names, as the joined spine's turn is judged at; `None`
/// for a law (its faces keep their own nets).
fn scale_of(size: &BlendSize) -> Option<f64> {
    match size {
        BlendSize::Constant(l) | BlendSize::ChordWidth(l) => Some(l.mm()),
        BlendSize::Offsets([a, b]) | BlendSize::Setbacks([a, b]) => Some(a.mm().max(b.mm())),
        _ => None,
    }
}

/// `ready` read on the joined spine through `map` (a member's own parameter to the spine's):
/// its span, rails and ends' parameters mapped, and its ends swapped where the map runs
/// backwards, so end 0 is the spine's lower, and its rails swapped where `flip` (its
/// supports in the other order from the group's). With whether its ends were swapped.
fn mapped(ready: &Ready, flip: bool, map: impl Fn(f64) -> Option<f64>) -> Option<(Ready, bool)> {
    let span = |x: Extent1d| -> Option<(Extent1d, bool)> {
        let (a, b) = (map(x.min())?, map(x.max())?);
        Some((Extent1d::new(a.min(b), a.max(b))?, a > b))
    };
    let (along, swapped) = span(ready.along)?;
    let [o0, o1] = ready.overs;
    let mut overs = [span(o0)?.0, span(o1)?.0];
    let end = |e: &EndAt| -> Option<EndAt> {
        Some(match e {
            EndAt::Join(v, t) => EndAt::Join(*v, map(*t)?),
            EndAt::Seam(v, t) => EndAt::Seam(*v, map(*t)?),
            EndAt::Cut(..) | EndAt::Cuts(..) => e.clone(),
            _ => return None,
        })
    };
    let [e0, e1] = &ready.ends;
    let mut ends = [end(e0)?, end(e1)?];
    // a crest's cap is no end of a group's member ([`eligible`])
    if ready.caps.iter().any(Option::is_some) {
        return None;
    }
    let caps = [None, None];
    let (mut crossed, mut turned, mut ahead) = (ready.crossed, ready.turned, ready.ahead);
    let mut owed = ready.owed;
    // a member whose supports are the group's in the other order: its rails swapped to the
    // group's
    if flip {
        overs.swap(0, 1);
        owed.swap(0, 1);
    }
    if swapped {
        ends.swap(0, 1);
        crossed.swap(0, 1);
        turned.swap(0, 1);
        ahead.swap(0, 1);
        for o in &mut owed {
            o.swap(0, 1);
        }
    }
    Some((
        Ready {
            ends,
            caps,
            crossed,
            turned,
            along,
            overs,
            exact: None,
            ahead,
            owed,
            busy: ready.busy.clone(),
        },
        swapped,
    ))
}

/// The faces of the group `path` built on one net (module docs), in path order; `None` where
/// the group's joined spine or march does not hold, or a member does not map onto it.
#[allow(clippy::too_many_arguments)]
fn group(
    body: &Brep,
    items: &[Item<'_>],
    path: &[Member],
    tol: f64,
    fit: NetFit,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<BlendFace>>, GeomError> {
    let (Some(first), Some(last)) = (path.first(), path.last()) else {
        return Ok(None);
    };
    let (Some(m0), Some(mk), Some(end0)) = (items.get(first.item), items.get(last.item), first.to)
    else {
        return Ok(None);
    };
    let Some(size) = scale_of(&m0.run.blend().size()) else {
        return Ok(None);
    };
    let links: Vec<_> = path
        .iter()
        .skip(1)
        .filter_map(|m| items.get(m.item).map(|it| it.run.edge()))
        .collect();
    let k = path.len() - 1;
    // the march runs to the last member's far end, its own span's
    let far = last.from.map_or(1, |f| 1 - f);
    let far_u = if far == 0 {
        mk.ready.along.min()
    } else {
        mk.ready.along.max()
    };
    // and may run on past it as far as that member's own run may (row PF2544: the round's cut
    // by its end face runs past the end, as a lone face's does)
    let past_u = mk.run.lim(far).unwrap_or(far_u);
    let to = |jr: &crate::trace::JoinedRun| Some((jr.t(k, far_u)?, jr.t(k, past_u)?));
    let typed = |cause| match cause {
        crate::TraceError::Exhausted(x) => GeomError::Exhausted(x),
        _ => GeomError::Stopped,
    };
    let Some(jr) =
        crate::trace::joined_run(body, &m0.run, end0, &links, to, size, tol, budget, stop)
            .map_err(typed)?
    else {
        return Ok(None);
    };
    // each member's ready read on the joined spine
    let mut members = Vec::with_capacity(path.len());
    for (i, m) in path.iter().enumerate() {
        let Some(it) = items.get(m.item) else {
            return Ok(None);
        };
        let flip = it.run.faces() != m0.run.faces();
        let Some(r) = mapped(&it.ready, flip, |u| jr.t(i, u)) else {
            return Ok(None);
        };
        // a run on past its end before the net (row PF1008) only at the group's own ends
        let inner = [m.from, m.to].map(|e| e.is_some());
        let inner = if r.1 { [inner[1], inner[0]] } else { inner };
        if r.0.ahead.iter().zip(inner).any(|(a, i)| *a && i) {
            return Ok(None);
        }
        members.push((it, r, flip));
    }
    let Some(wide) = members
        .iter()
        .map(|(_, (r, _), _)| r.along)
        .reduce(Extent1d::union)
    else {
        return Ok(None);
    };
    let (along, group) = (wide, wide);
    let busy = m0.ready.busy.clone();
    let ctx = Ctx {
        body,
        run: &jr.run,
        busy: &busy,
        crossed: [false, false],
        blend: jr.run.blend(),
        tol,
        fit,
        net: NetBy::Fit,
        proofs: m0.proofs,
        res,
        stop,
    };
    // the group's own ends run on before the net where a member's are (rows PF953, PF1008),
    // as [`super::build_face`] runs a run's
    let (mut run_ahead, mut wide) = (jr.run.clone(), wide);
    for end in 0..2 {
        let on = members.iter().any(|(_, (r, _), _)| {
            r.ahead.get(end).copied().unwrap_or(false)
                && (if end == 0 {
                    r.along.min() <= along.min()
                } else {
                    r.along.max() >= along.max()
                })
        });
        if !on {
            continue;
        }
        if let Some((r, over)) = run_on(&ctx, &run_ahead, wide, end, budget, stop)? {
            (run_ahead, wide) = (r, over);
        } else {
            wide = spans_on(&jr.run, wide, along, end);
        }
    }
    let on = Ctx {
        run: &run_ahead,
        blend: run_ahead.blend(),
        ..ctx
    };
    let [o0, _] = members
        .first()
        .map_or([along, along], |(_, (r, _), _)| r.overs);
    let net = on.shared_net(wide, along, o0.mid(), budget, stop)?;
    let mut out = Vec::with_capacity(members.len());
    for (it, (r, swapped), flip) in members {
        let Ready {
            ends,
            crossed,
            turned,
            along,
            overs,
            owed,
            busy,
            ..
        } = r;
        let mine = Ctx {
            busy: &busy,
            crossed,
            ..on
        };
        let mut face = mine.on_shared(&net, wide, along, overs, ends, Some(group), budget)?;
        face.edge = it.run.edge();
        face.turned = turned;
        face.against = swapped;
        for (slots, owed) in face.ends_owed.iter_mut().zip(owed) {
            for (slot, owed) in slots.iter_mut().zip(owed) {
                if slot.is_none() {
                    *slot = owed.map(|o| (o, 0.0));
                }
            }
        }
        if it.owes {
            owe_leaves(&mut face, it.leaves, swapped, flip);
        }
        out.push(face);
    }
    Ok(Some(out))
}
