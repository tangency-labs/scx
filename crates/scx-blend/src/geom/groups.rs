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
//! A later member traced on its centre curve (its faces' planes may fold, row `PF1087`) is
//! read onto the joined spine by its end balls, not its edge's parameter ([`balls`], row
//! `PF4568`): its end away from the group meets the link beyond on the section holding its
//! ball, as the pin's one solver of the sequence meets it.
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
//! **Round groups** (row `PF7072`, [`rounds`]): the closed forms left over, a path of them on
//! one pair of supports that are one blend by definition ([`one_blend`], row `PF9192`: the same
//! faces, sides, section and asked size), or whose surfaces are one point set to the records' own
//! rounding; both well within the resolution, all that parts them over the band counted at once
//! ([`form_gap`]) (a disc's rim in two edges, parted where the wall's seam or a bare vertex stands
//! on it: two tori whose radii, read from each edge, differ in the last place). Each member keeps its own
//! run, ends and rails and is built on the first member's surface, how far that moved under its
//! rails recorded on their uses ([`BlendFace`]'s `moved`). A member whose edge has the two
//! supports in the other order is turned to the first member's before that (row `PF9139`,
//! [`Item::other_way`]): a chamfer's two distances go with their faces. Insert merges the faces
//! across the Join ribs between them, so the round is one face that runs over the seam.
//!
//! **Cost.** One march over the group's span and one net in place of a net per member (the
//! groove block's nine faces certify five nets, not nine); the members' own runs are traced
//! as before (`perf:` the joined march repeats them, row SD279). The net's first spans end at
//! the joined spine's joints, so no span is certified across a member's end.

use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::{Brep, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_surface::blend::{NetFit, Section, Size as BlendSize};

use scx_curve::{Curve, Line};
use scx_num::vector3d::Point3;
use scx_surface::blend::{ExactRound, Support};
use scx_surface::{Plane, Surface};

use super::{BlendFace, CHECKS, Ctx, EndAt, GeomError, NetBy, Ready, run_on, spans_on};
use crate::trace::JoinedRun;
use crate::{Leave, Run};

/// One face of a chain, made ready, before it is built.
pub(super) struct Item<'r> {
    pub(super) run: Cow<'r, Run>,
    pub(super) ready: Ready,
    pub(super) net: NetBy,
    pub(super) proofs: Proofs,
    /// What its face's ends owe where the crossings they are cut at owe a proof.
    pub(super) owes: Vec<EndOwes>,
}

/// The proof owed at a face's end `end` on rail `rail`, by the run's own ends and rails, with
/// the gap measured there.
#[derive(Clone, Copy)]
pub(super) struct EndOwes {
    pub(super) rail: usize,
    pub(super) end: usize,
    pub(super) owed: Owed,
    pub(super) gap: f64,
}

impl EndOwes {
    /// What the leave `l` owes at the end it is at.
    pub(super) fn of(l: &Leave) -> Option<Self> {
        l.owed.map(|owed| Self {
            rail: l.rail(),
            end: l.end(),
            owed,
            gap: l.gap(),
        })
    }
}

/// Each of `owes` recorded on `face`'s end it is at (its own end, or the other where the
/// face's ends are `swapped` against its run's), on its rail (the other where `flip`: the
/// face's supports are in the other order from its run's).
pub(super) fn owe_ends(face: &mut BlendFace, owes: &[EndOwes], swapped: bool, flip: bool) {
    for o in owes {
        let end = if swapped { 1 - o.end } else { o.end };
        let rail = if flip { 1 - o.rail } else { o.rail };
        if let Some(slot) = face.ends_owed.get_mut(rail).and_then(|e| e.get_mut(end)) {
            // a debt of another kind stands beside it (f20 under Sample: a crossing decided with a
            // gap of 1.8e-15 and the held length); of one kind, the widest gap is what counts
            match slot.iter_mut().find(|(owed, _)| *owed == o.owed) {
                Some((_, gap)) => *gap = gap.max(o.gap),
                None => slot.push((o.owed, o.gap)),
            }
        }
    }
}

/// Whether `faces`, one item's, carry every debt of its `owes` (row `PF6732`): each on a face, at the
/// rail and end it names, of its kind and with no smaller a gap. A face's rails and ends may stand the
/// other way round from its run's, all of one item's alike.
pub(super) fn debts_kept(faces: &[BlendFace], owes: &[EndOwes]) -> bool {
    let slots: Vec<_> = faces.iter().map(|f| f.ends_owed.clone()).collect();
    owed_at(&slots, owes)
}

/// What a face's rail ends owe, by rail and end ([`BlendFace::ends_owed`]).
pub(crate) type EndSlots = [[Vec<(Owed, f64)>; 2]; 2];

/// [`debts_kept`] of the faces' [`BlendFace::ends_owed`].
fn owed_at(faces: &[EndSlots], owes: &[EndOwes]) -> bool {
    [(false, false), (true, false), (false, true), (true, true)]
        .into_iter()
        .any(|(swapped, flip)| {
            owes.iter().all(|o| {
                let end = if swapped { 1 - o.end } else { o.end };
                let rail = if flip { 1 - o.rail } else { o.rail };
                faces.iter().any(|slots| {
                    let slot = slots.get(rail).and_then(|e| e.get(end));
                    slot.is_some_and(|s| {
                        s.iter().any(|(owed, gap)| *owed == o.owed && *gap >= o.gap)
                    })
                })
            })
        })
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
    (chain, pinched): (usize, &[VertexId]),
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
    for (k, path) in paths(body, items, (usize::MAX, pinched), |i| {
        planes.get(i).copied().flatten().is_some()
    })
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
    // a ring on one net keeps one seam, however many its supports have (row PF7158)
    for path in paths(body, items, (1, pinched), free)
        .into_iter()
        .filter_map(|p| led_by_radial(body, items, p, tol))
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
/// A run on its centre curve for another cause (the faces' planes may fold, row PF1087) is
/// no radial end's: it joins the group as a later member, its ends read onto the joined spine
/// by their balls' centres ([`centred`], row PF4568). It leads only where no member on its
/// edge can: the joined spine is joined on from the first member's edge's curve.
fn led_by_radial(
    body: &Brep,
    items: &[Item<'_>],
    path: Vec<Member>,
    tol: f64,
) -> Option<Vec<Member>> {
    let radial = |m: &Member| {
        items
            .get(m.item)
            .is_some_and(|it| it.run.radial(0) || it.run.radial(1))
    };
    let off = |m: &Member| {
        items
            .get(m.item)
            .is_some_and(|it| off_edge(body, &it.run, tol))
    };
    let turn = if path.iter().skip(1).any(radial) {
        path.first().is_some_and(|m| !radial(m))
    } else {
        path.first().is_some_and(off) && path.last().is_some_and(|m| !off(m))
    };
    let path = if turn {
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

/// Whether `run`'s spine leaves its edge's curve at either end of the edge's interval (by
/// more than `tol`): the run is on its centre curve, not its edge.
fn off_edge(body: &Brep, run: &Run, tol: f64) -> bool {
    [0, 1].iter().any(|&end| off_edge_at(body, run, end, tol))
}

/// [`off_edge`] at the edge's end `end` alone (0 its start).
fn off_edge_at(body: &Brep, run: &Run, end: usize, tol: f64) -> bool {
    let Ok((curve, ends)) = run.along(body).and_then(|e| e.curve(body)) else {
        return false;
    };
    let spine = run.blend().spine();
    ends.get(end)
        .is_some_and(|&t| (spine.point(t) - curve.point(t)).length() > tol)
}

/// How a group member's ends are read onto the joined spine ([`balls`]).
enum Ends {
    /// Through the joint's map ([`JoinedRun::t`]): a member on its edge, or on its centre curve
    /// where that is the piece joined (row PF7705).
    Joint,
    /// By its balls' centres, at the ends away from its neighbours ([`centred`]): its own
    /// parameters there, increasing, each with its ball, none at an end toward a neighbour.
    Balls(Vec<(f64, Option<Point3>)>),
}

/// The balls at the ends of the later member `m` (the group's `i`th) that are read onto the
/// joined spine by their centres, where its run is on its centre curve and the group on its edges
/// (row PF4568; [`off_edge`]), or the other way about: its own run's ball at each end away from its
/// group neighbours, none at an end toward one. `None` where a ball is not found (the group is then
/// not built on one net).
///
/// The pin's smooth sequence is one solver on one spine (`create_smooth_edge_sequence`,
/// solidcore-blend `fillet_executive/p1.rs`), whose section at a station is its ball's centre
/// and that centre's feet (a chamfer's setbacks held stationwise too,
/// `ChamferDefinition::at_every_station`, the offsets following the feet's normals): two
/// solvers meeting at one centre meet on one section, whatever their parameters. So the
/// member's end away from its neighbours is read at the joined spine's section holding the
/// ball its own run has there ([`centred`]), the section the link beyond holds (a moved
/// joint, row PF1006); an end toward a neighbour stays at the joint, where both meet. A rail that
/// ends short of the other there (an end face not square to the edge) has its own section, read by
/// its own ball (row PF9123: read between the other's and the joint's, a rail's end stood 0.012 off
/// the flat it ends on). Its interior is the joined run's own march.
///
/// # Errors
///
/// The budget's.
fn balls(m: &Member, it: &Item<'_>, budget: &mut Budget) -> Result<Option<Ends>, GeomError> {
    let blend = it.run.blend();
    let along = it.ready.along;
    let mut out = Vec::with_capacity(4);
    for (e, u) in [along.min(), along.max()].into_iter().enumerate() {
        if m.from == Some(e) || m.to == Some(e) {
            out.push((u, None));
            continue;
        }
        let rails = it
            .ready
            .overs
            .map(|o| if e == 0 { o.min() } else { o.max() });
        for u in [u].into_iter().chain(rails) {
            if out.iter().any(|&(w, _)| w == u) {
                continue;
            }
            budget.charge(1).map_err(GeomError::Exhausted)?;
            let feet = blend.supports().each_ref().map(|s| s.rail().point(u));
            let Ok(st) = blend.station_from(u, feet) else {
                return Ok(None);
            };
            out.push((u, Some(st.centre())));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(Some(Ends::Balls(out)))
}

/// The map of the group's `i`th member onto the joined spine of `jr` by its `balls` ([`balls`]):
/// `(own, spine)` parameter pairs, increasing in the first, a ball's at the joined spine's section
/// holding it ([`closed::still::through`], on the member's side of its joint), an end with none at
/// the joint's map. `None` where no such section is found, or the sections do not follow one another
/// as the balls do.
fn centred(jr: &JoinedRun, i: usize, balls: &[(f64, Option<Point3>)]) -> Option<Vec<(f64, f64)>> {
    let &(toward, _) = balls.iter().find(|(_, b)| b.is_none())?;
    let joint = jr.t(i, toward)?;
    let mut out = Vec::with_capacity(balls.len());
    for &(u, ball) in balls {
        let lin = jr.t(i, u)?;
        let s = match ball {
            None => lin,
            Some(c) => crate::closed::still::through(&jr.spine, c, lin, |s| {
                (s - joint) * (lin - joint) > 0.0
            })?,
        };
        out.push((u, s));
    }
    let rising = out.last()?.1 > out.first()?.1;
    (out.windows(2))
        .all(|w| matches!(w, [a, b] if (b.1 > a.1) == rising && a.1 != b.1))
        .then_some(out)
}

/// `u` read through the `(own, spine)` pairs `a`: a pair's own where it is one, else on the line
/// through the two about it, outside them all through the first and the last; or by `jr`'s joint map
/// of member `i` where there are none.
fn read_on(jr: &JoinedRun, i: usize, a: Option<&[(f64, f64)]>, u: f64) -> Option<f64> {
    let Some(a) = a else {
        return jr.t(i, u);
    };
    if let Some(&(_, s)) = a.iter().find(|p| p.0 == u) {
        return Some(s);
    }
    let about = a.windows(2).find_map(|w| match w {
        [p, q] if p.0 < u && u < q.0 => Some((*p, *q)),
        _ => None,
    });
    let ((u0, s0), (u1, s1)) = about.or_else(|| Some((*a.first()?, *a.last()?)))?;
    let d = u1 - u0;
    (d != 0.0).then(|| s0 + (u - u0) * (s1 - s0) / d)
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
    matches!(it.net, NetBy::Fit | NetBy::Turn)
        && matches!(it.run.blend().section(), Section::Chord | Section::Circle)
        && r.exact.is_none()
        && it.run.closed().is_none()
        && r.caps.iter().all(Option::is_none)
        && r.ends.iter().all(|e| {
            matches!(
                e,
                EndAt::Join(..)
                    | EndAt::Seam(..)
                    | EndAt::Cut(..)
                    | EndAt::Cuts(..)
                    | EndAt::Corner(..)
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
/// is cut at its seam Joins (`cuts` of them at most), where its closed face keeps its seam (a
/// ring with none is no group, as before). None joins its members at a vertex of `pinched`: a wall
/// takes the blend's whole width there, so its faces end at it, and a ring open there runs on over
/// the seams.
fn paths(
    body: &Brep,
    items: &[Item<'_>],
    (cuts, pinched): (usize, &[VertexId]),
    admit: impl Fn(usize) -> bool,
) -> Vec<Vec<Member>> {
    // each Join end of an admitted item, by its vertex and the item's supports
    let mut at = JoinEnds::new();
    for (i, it) in items.iter().enumerate() {
        if !admit(i) {
            continue;
        }
        for (end, e) in it.ready.ends.iter().enumerate() {
            if let EndAt::Join(v, _) = e
                && !pinched.contains(v)
            {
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
        if a == b || ia.run.pieces().meets(ib.run.pieces()) {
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
    cut_rings_at_seams(&mut next, cuts);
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
/// closed face keeps its seam. At most `cuts` of a ring's Joins are unlinked: a round or net
/// group's one closed surface needs one seam however many its supports have.
fn cut_rings_at_seams(next: &mut Links, cuts: usize) {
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
        let seams = ring.into_iter().filter(|&(.., seam)| seam);
        for (i, ei, j, ej, _) in seams.take(cuts) {
            for (k, e) in [(i, ei), (j, ej)] {
                if let Some(slot) = next.get_mut(k).and_then(|n| n.get_mut(e)) {
                    *slot = None;
                }
            }
        }
    }
}

/// The share of the resolution's zone a member's form may move to its group's: a joint's (the
/// pin's `remove_join_knot`, `1e-3 * max_gap`).
const JOINT: f64 = 1e-3;

/// How an item of [`rounds`] is built.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct Grouped {
    /// By end, the group the item runs on in across it.
    pub(super) ends: [Option<(usize, usize)>; 2],
    /// How far, at most, any point of the item's own closed form over its band stands from the
    /// form it is built on: its rails are its own form's. `0` on its own form.
    pub(super) moved: f64,
}

/// The round groups of `items` not in `built` (module docs): each member's closed form made
/// the first member's, where the two are one blend by definition ([`one_blend`]) or all that
/// changes over the two bands is within the records' own rounding, and in both within [`JOINT`] of
/// the zone and the fit tolerance `tol`; any other keeps its own form
/// and its Join, and is built as it always was.
pub(super) fn rounds(
    body: &Brep,
    (chain, pinched): (usize, &[VertexId]),
    items: &mut [Item<'_>],
    built: &[Option<BlendFace>],
    tol: f64,
    res: Resolution,
) -> Vec<Grouped> {
    let mut out = vec![Grouped::default(); items.len()];
    let round = |i: usize| {
        let it = items.get(i)?;
        // a closed-form run that stands at a pole keeps its own build
        let free =
            matches!(built.get(i), Some(None)) && it.run.closed().is_none_or(|c| c.pole.is_none());
        match &it.ready.exact {
            // a spindle band is on the exact net of its own revolution
            Some((r, rails)) if free && !matches!(r, ExactRound::Spindle(_)) => {
                Some((r.clone(), band(rails, it.ready.overs)))
            }
            _ => None,
        }
    };
    let forms: Vec<Option<(ExactRound, Option<Extent3d>)>> = (0..items.len()).map(round).collect();
    if forms.iter().flatten().count() < 2 {
        return out;
    }
    let paths = paths(body, items, (1, pinched), |i| {
        forms.get(i).is_some_and(Option::is_some)
    });
    let allowed = tol.min(JOINT * res.zone().mm());
    for (k, path) in paths.into_iter().enumerate() {
        // past the planar groups' keys, one a path of two items or more
        let key = (chain, items.len() + k);
        let mut lead: Option<(ExactRound, [FaceId; 2])> = None;
        for (m, next) in path.iter().zip(path.iter().skip(1)) {
            let form = |m: &Member| forms.get(m.item).cloned().flatten();
            let (Some((a, over_a)), Some((b, over_b))) = (form(m), form(next)) else {
                lead = None;
                continue;
            };
            let faces = |m: &Member| items.get(m.item).map(|it| it.run.faces());
            let (Some(fa), Some(fb)) = (faces(m), faces(next)) else {
                lead = None;
                continue;
            };
            let (on, supports) = lead.take().unwrap_or((a, fa));
            // the supports in one order: the faces' normals and rails run alike. Two edges of one
            // rim, parted at a support's seam, can have their fins in opposite orders (row PF9139):
            // the member is then turned to the group's order whole, before its face is built
            let turned = match fb {
                same if same == supports => None,
                [x, y] if [y, x] == supports => {
                    match items.get(next.item).and_then(Item::other_way) {
                        Some(t) => Some(t),
                        None => continue,
                    }
                }
                _ => continue,
            };
            let b = match turned.as_ref().map(|t| &t.ready.exact) {
                None => b,
                Some(Some((round, _))) => round.clone(),
                Some(None) => continue,
            };
            let (Some(over_a), Some(over_b)) = (over_a, over_b) else {
                continue;
            };
            // two pieces of one blend by their definition are one form however their readings
            // round (row PF9192); of any others the forms themselves must be one to rounding
            let same = {
                let own = items.get(next.item).map(|it| it.run.as_ref());
                let member = turned.as_ref().map(|t| t.run.as_ref()).or(own);
                let before = items.get(m.item).map(|it| it.run.as_ref());
                before.zip(member).is_some_and(|(a, b)| one_blend(a, b))
            };
            let over = over_a.union(over_b);
            let moved = if same {
                form_gap(&on, &b, &over).filter(|gap| *gap <= allowed)
            } else {
                one_form(&on, &b, &over, allowed)
            };
            let Some(moved) = moved else {
                continue;
            };
            if let (Some(t), Some(slot)) = (turned, items.get_mut(next.item)) {
                *slot = t;
            }
            if let Some((r, _)) = items
                .get_mut(next.item)
                .and_then(|it| it.ready.exact.as_mut())
            {
                *r = on.clone();
            }
            if let Some(g) = out.get_mut(next.item) {
                g.moved = moved;
            }
            for (m, end) in [(m, m.to), (next, next.from)] {
                if let Some(slot) =
                    end.and_then(|e| out.get_mut(m.item).and_then(|g| g.ends.get_mut(e)))
                {
                    *slot = Some(key);
                }
            }
            lead = Some((on, supports));
        }
    }
    out
}

/// A box that holds the band between two rails over `overs`: the rails' own box, and half its
/// diagonal round it. A section is an arc of less than half a turn, or the chord, between two
/// points of the rails, so it stays within the ball on that chord. `None` where a rail has no
/// box.
fn band(rails: &[Curve; 2], overs: [Extent1d; 2]) -> Option<Extent3d> {
    let held = rails
        .iter()
        .zip(overs)
        .map(|(c, t)| {
            let p = c.enclose_over(t.min(), t.max());
            Extent3d::from_corners(
                Point3::new(p.x.lo, p.y.lo, p.z.lo),
                Point3::new(p.x.hi, p.y.hi, p.z.hi),
            )
        })
        .reduce(|a, b| Some(a?.union(b?)))??;
    held.expanded(0.5 * held.size().length())
}

/// Whether the closed forms of `a` and `b`, two links that meet at a [`EndAt::Join`] with their
/// supports in one order, are one surface by what they are made from (row `PF9192`): the same two
/// faces, each read as the same surface from the same side, one section, and one size as it was
/// asked. No number read at a station takes part. A spindle torus's view is read off its face
/// alone, so it is compared as it stands (row `PF11237`).
///
/// The closed form of such a blend is a function of those alone. Each link reads it at a station
/// of its own edge, so two pieces of a rim, parted where a wall's seam stands on it, state it a few
/// roundings apart, and whether that is over the rounding of the coordinates ([`one_form`]) is
/// chance. A chamfer's distances are compared as asked ([`Run::held_at`]): the offsets that hold
/// them on a wall that bends in the section are such a reading too, one for each link.
///
/// Two crossings of one pair of faces have one definition as well; [`form_gap`] says how far
/// apart the forms are, and a gap that a joint may not have ([`JOINT`]) keeps them two.
fn one_blend(a: &Run, b: &Run) -> bool {
    let [x, y] = [a.blend(), b.blend()];
    let size = match (a.held_at(), b.held_at()) {
        (Some(p), Some(q)) => p == q,
        (None, None) => x.size() == y.size(),
        _ => false,
    };
    let read = |(s, t): (&Support, &Support)| {
        let of = |s| Support::analytic(s).unwrap_or_else(|| Support::surface(s));
        s.side() == t.side()
            && of(s) == of(t)
            && [s, t].iter().all(|s| s.leads().is_empty())
            && s.spindle() == t.spindle()
    };
    size && x.section() == y.section()
        && a.faces() == b.faces()
        && x.supports().iter().zip(y.supports()).all(read)
}

/// How far, at most, any point of the closed form `b` over `over` stands from `a`, where the
/// two are one surface with one side out to within the records' rounding there and `allowed`;
/// `None` past that, or for forms of two kinds.
///
/// The whole change at once ([`form_gap`]), and a physical cap beside the rounding: the
/// rounding is of the farthest coordinate, which a move of the part grows and no size of the
/// part does.
fn one_form(a: &ExactRound, b: &ExactRound, over: &Extent3d, allowed: f64) -> Option<f64> {
    let cap = crate::own_splits::rounding(over)?.zone().mm().min(allowed);
    form_gap(a, b, over).filter(|gap| *gap <= cap)
}

/// A bound on how far any point of the closed form `b` over `over` stands from `a`; `None` for
/// two kinds or two sides.
///
/// Each kind is one shape about an axis, so `b` is carried onto `a` in steps whose moves add up:
/// turned about a point of its axis so the two axes run one way (a unit axis off by `|za - zb|`
/// moves a point `L` away by at most `L |za - zb|`), moved to `a`'s axis or centre, and its
/// sizes changed. `L` is the farthest the band is from the point turned about. The stored axes'
/// own lack of square and unit length, and rounding, are counted at the same distances.
///
/// Rounding is of those distances only, never of the coordinates' size: the two origins are
/// subtracted first, and every foot and apex is an offset from its form's own origin. One placed
/// in the world is rounded there, and two that differ can be one point (review 1227G).
fn form_gap(a: &ExactRound, b: &ExactRound, over: &Extent3d) -> Option<f64> {
    let mid = over.mid();
    let tilt = |f: &Frame, g: &Frame| {
        let (z, w) = (f.z().as_vec(), g.z().as_vec());
        (z - w).length().min((z + w).length())
    };
    // `size`: how far from the point turned about any point read stands
    let sum = |f: &Frame, g: &Frame, size: f64, apart: f64| {
        let skew = if f.x() == g.x() && f.y() == g.y() && f.z() == g.z() {
            0.0
        } else {
            skew(f) + skew(g)
        };
        let small = 32.0 * f64::EPSILON;
        (apart + size * (tilt(f, g) + skew + small)) * (1.0 + small)
    };
    // the band's farthest point from its middle
    let round = over.max_distance_to_point(mid);
    let apart = |x: Length, y: Length| (x.mm() - y.mm()).abs();
    let gap = match (a, b) {
        (ExactRound::Plane(p), ExactRound::Plane(q)) => {
            let (f, g) = (p.frame(), q.frame());
            let z = g.z().as_vec();
            if f.z().as_vec().dot(z) <= 0.0 {
                return None;
            }
            // the middle and its foot on `g`, from `g`'s origin; the foot from `f`'s
            let (d, m) = (g.origin() - f.origin(), mid - g.origin());
            let up = m.dot(z);
            let w = d + (m - z * up);
            let far = round + up.abs() + m.length() + d.length();
            sum(f, g, far, w.dot(f.z().as_vec()).abs())
        }
        (ExactRound::Cylinder(p), ExactRound::Cylinder(q)) if p.sense() == q.sense() => {
            let (f, g) = (p.frame(), q.frame());
            let (z, axis) = (f.z().as_vec(), g.z().as_vec());
            // the middle and the point of `g`'s axis beside it, from `g`'s origin; that point
            // from `f`'s
            let (d, m) = (g.origin() - f.origin(), mid - g.origin());
            let foot = axis * m.dot(axis);
            let w = d + foot;
            let far = round + (m - foot).length() + m.length() + d.length();
            let off = (w - z * w.dot(z)).length();
            sum(f, g, far, off + apart(p.radius(), q.radius()))
        }
        (ExactRound::Cone(p), ExactRound::Cone(q)) if p.sense() == q.sense() => {
            // the nappe opens along the axis the way the radius grows
            let opens =
                |c: &scx_surface::Cone| c.frame().z().as_vec() * (c.sense().sign() * c.slope());
            if opens(p).dot(opens(q)) <= 0.0 {
                return None;
            }
            // each apex from its own origin, along the axis
            let apex =
                |c: &scx_surface::Cone| c.frame().z().as_vec() * (c.sense().sign() * c.pole().v);
            let (at, other) = (apex(p), apex(q));
            let d = q.frame().origin() - p.frame().origin();
            let far = over.max_distance_to_point(q.frame().origin())
                + at.length()
                + other.length()
                + d.length();
            let angle = (p.half_angle().abs() - q.half_angle().abs()).abs();
            sum(
                p.frame(),
                q.frame(),
                far,
                (d + (other - at)).length() + far * angle,
            )
        }
        (ExactRound::Sphere(p), ExactRound::Sphere(q)) if p.sense() == q.sense() => {
            let (f, g) = (p.frame(), q.frame());
            let off = (g.origin() - f.origin()).length();
            // a sphere has no axis: only its stored frame's own skew counts
            let size = q.radius().mm() + off;
            let small = 32.0 * f64::EPSILON;
            (off + apart(p.radius(), q.radius()) + size * (skew(f) + skew(g) + small))
                * (1.0 + small)
        }
        (ExactRound::Torus(p), ExactRound::Torus(q)) if p.sense() == q.sense() => {
            let (f, g) = (p.frame(), q.frame());
            let off = (g.origin() - f.origin()).length();
            let size = q.major().mm() + q.minor().mm() + off;
            let sizes = apart(p.major(), q.major()) + apart(p.minor(), q.minor());
            sum(f, g, size, off + sizes)
        }
        _ => return None,
    };
    gap.is_finite().then_some(gap)
}

/// How far `f`'s stored axes are from square and unit length, summed: the share of its distance
/// from the origin a point placed on them can be off by.
fn skew(f: &Frame) -> f64 {
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    [x, y, z]
        .iter()
        .map(|a| (a.dot(*a) - 1.0).abs())
        .sum::<f64>()
        + [(x, y), (y, z), (z, x)]
            .iter()
            .map(|(a, b)| a.dot(*b).abs())
            .sum::<f64>()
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
    let ok = matches!(it.net, NetBy::Fit | NetBy::Turn)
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
pub(super) fn meet(a: &Plane, b: &Plane) -> Option<Line> {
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
            // the members' nets have taken their stations already
            on_plane: [None, None],
            ends: r.ends.clone(),
            caps: [None, None],
            crossed: r.crossed,
            mixed: r.mixed,
            turned: r.turned,
            fills: r.fills,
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
        // a member split at a valley's change-over (row PF5338) is refused: its net is the
        // group's one plane, which no valley crosses
        let built = super::build(
            body, &it.run, ready, tol, fit, it.net, it.proofs, res, budget, stop,
        )?;
        let mut face = super::one_face(&it.run, built)?;
        face.surface_group = [Some(key); 2];
        owe_ends(&mut face, &it.owes, false, false);
        out.push(face);
    }
    Ok(Some(out))
}

/// The largest length a blend's size names, as the joined spine's turn is judged at; `None`
/// for a law (its faces keep their own nets).
fn scale_of(size: &BlendSize) -> Option<f64> {
    match size {
        BlendSize::Constant(l)
        | BlendSize::ChordWidth(l)
        | BlendSize::Angled { distance: l, .. } => Some(l.mm()),
        BlendSize::Offsets([a, b]) | BlendSize::Setbacks([a, b]) | BlendSize::Chords([a, b]) => {
            Some(a.mm().max(b.mm()))
        }
        _ => None,
    }
}

/// Whether a piece that ends at a corner keeps its own trace under Prove: what the joined trace
/// owes, `joined`, is not what its own does. One change is taken: a chamfer held along its
/// faces' sections, whose own trace is sampled as well ([`Owed::ChamferAlong`]) and stays
/// recorded so, takes the sampled trace over a support's seam ([`Owed::TraceAtSeam`]), since a
/// seam does not split a blend (row `PF9123`).
fn keeps_its_trace(own: Option<Owed>, joined: Option<Owed>) -> bool {
    own != joined && (own, joined) != (Some(Owed::ChamferAlong), Some(Owed::TraceAtSeam))
}

/// `ready` read on the joined spine through `map` (a member's own parameter to the spine's):
/// its span, rails and ends' parameters mapped, and its ends swapped where the map runs
/// backwards, so end 0 is the spine's lower, and turned over where `flip` (its supports in the
/// other order from the group's, [`Ready::other_way`]). With whether its ends were swapped.
fn mapped(ready: &Ready, flip: bool, map: impl Fn(f64) -> Option<f64>) -> Option<(Ready, bool)> {
    // a member whose supports are the group's in the other order: turned to the group's first
    let other;
    let ready = if flip {
        other = ready.other_way()?;
        &other
    } else {
        ready
    };
    let span = |x: Extent1d| -> Option<(Extent1d, bool)> {
        let (a, b) = (map(x.min())?, map(x.max())?);
        Some((Extent1d::new(a.min(b), a.max(b))?, a > b))
    };
    let (along, swapped) = span(ready.along)?;
    let [o0, o1] = ready.overs;
    let overs = [span(o0)?.0, span(o1)?.0];
    let end = |e: &EndAt| -> Option<EndAt> {
        Some(match e {
            EndAt::Join(v, t) => EndAt::Join(*v, map(*t)?),
            EndAt::Seam(v, t) => EndAt::Seam(*v, map(*t)?),
            EndAt::Cut(..) | EndAt::Cuts(..) | EndAt::Corner(_) => e.clone(),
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
    let mut mixed = ready.mixed;
    let mut owed = ready.owed;
    if swapped {
        ends.swap(0, 1);
        crossed.swap(0, 1);
        mixed.swap(0, 1);
        turned.swap(0, 1);
        ahead.swap(0, 1);
        for o in &mut owed {
            o.swap(0, 1);
        }
    }
    Some((
        Ready {
            // the members' nets have taken their stations already
            on_plane: [None, None],
            ends,
            caps,
            crossed,
            mixed,
            turned,
            fills: ready.fills,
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

/// Row `PF7176`: member `b` begun where member `a`, the one before it, ends at the join they
/// share, `end` being that end of `a` on the joined spine: each was read onto the spine by its
/// own run, so the two parameters of the one section can differ by the rounding of a moved
/// joint's own solve, and the rails' edges would neither meet nor join there. A rail of `b`
/// that ends elsewhere keeps its end. `false` where the two sections' centres are further
/// apart than the resolution: the two are not cut from one surface at one section, so the
/// group does not hold.
/// `centre` is the joined spine's point.
fn on_one_section(
    centre: impl Fn(f64) -> Point3,
    [a, b]: [&mut Ready; 2],
    end: usize,
    res: Resolution,
) -> bool {
    let (Some(&EndAt::Join(v, t)), Some(&EndAt::Join(w, u))) =
        (a.ends.get(end), b.ends.get(1 - end))
    else {
        return true;
    };
    if v != w || t == u {
        return true;
    }
    if (centre(t) - centre(u)).length() > res.zone().mm() {
        return false;
    }
    let to = |x: Extent1d| -> Option<Extent1d> {
        if end == 1 && x.min() == u {
            x.with_min(t)
        } else if end == 0 && x.max() == u {
            x.with_max(t)
        } else {
            Some(x)
        }
    };
    let [o0, o1] = b.overs;
    let (Some(along), Some(o0), Some(o1)) = (to(b.along), to(o0), to(o1)) else {
        return false;
    };
    b.along = along;
    b.overs = [o0, o1];
    if let Some(at) = b.ends.get_mut(1 - end) {
        *at = EndAt::Join(w, t);
    }
    true
}

/// `path` as it is joined, and whether on its members' centre curves (row `PF7705`), read before
/// anything is marched. A group with a member on its edge is joined along the edges, a member on
/// its centre curve read onto them by its end's ball ([`balls`]). Where the first is on its centre
/// curve, or the edge of the last ends before the plane that holds that ball (its round runs on past
/// the edge into a corner), no spine along the edges carries the group: it is led by that member, on
/// along the others' centres, as the pin's one solver of the sequence is on the supports' offsets'
/// meeting.
fn centre_led<'a>(
    body: &Brep,
    items: &[Item<'_>],
    path: &'a [Member],
    tol: f64,
) -> (Cow<'a, [Member]>, bool) {
    let run = |m: Option<&Member>| m.and_then(|m| items.get(m.item)).map(|it| &it.run);
    let at = |m: Option<&Member>, joint: Option<usize>| {
        joint.is_some_and(|end| run(m).is_some_and(|r| off_edge_at(body, r, end, tol)))
    };
    if at(path.first(), path.first().and_then(|m| m.to)) {
        return (Cow::Borrowed(path), true);
    }
    let last = path.last();
    let held = || -> Option<bool> {
        let (m, it) = (last?, last.and_then(|m| items.get(m.item))?);
        let (curve, _) = it.run.along(body).ok()?.curve(body).ok()?;
        let along = it.ready.along;
        let u = if m.from? == 0 {
            along.max()
        } else {
            along.min()
        };
        let blend = it.run.blend();
        let c = blend.spine().point(u);
        Some(crate::closed::still::through(&curve.clone().into(), c, u, |_| true).is_some())
    };
    if !at(last, last.and_then(|m| m.from)) || held() != Some(false) {
        return (Cow::Borrowed(path), false);
    }
    let path = path.iter().rev().map(|m| Member {
        item: m.item,
        from: m.to,
        to: m.from,
    });
    (path.collect(), true)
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
    let asked = path;
    let (path, on_centres) = centre_led(body, items, asked, tol);
    let (Some(first), Some(last)) = (path.first(), path.last()) else {
        return Ok(None);
    };
    let (Some(m0), Some(mk), Some(end0)) = (items.get(first.item), items.get(last.item), first.to)
    else {
        return Ok(None);
    };
    let Some(size) = scale_of(m0.run.blend().size()) else {
        return Ok(None);
    };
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
    // row PF4568: a member on its centre curve is read onto the joined spine by its end balls
    let mut ends = Vec::with_capacity(path.len());
    for (i, m) in path.iter().enumerate() {
        let Some(it) = items.get(m.item) else {
            return Ok(None);
        };
        // read by its balls where the piece joined for it is not its own spine
        let b = if i == 0 || off_edge(body, &it.run, tol) == on_centres {
            Some(Ends::Joint)
        } else {
            balls(m, it, budget)?
        };
        let Some(b) = b else {
            return Ok(None);
        };
        ends.push(b);
    }
    let anchors = |jr: &JoinedRun, i: usize| -> Option<Option<Vec<(f64, f64)>>> {
        match ends.get(i)? {
            Ends::Joint => Some(None),
            Ends::Balls(b) => centred(jr, i, b).map(Some),
        }
    };
    let to = |jr: &JoinedRun| {
        let a = anchors(jr, k)?;
        let a = a.as_deref();
        let (far, past) = (read_on(jr, k, a, far_u)?, read_on(jr, k, a, past_u)?);
        // the centres are marched only so far past the last link
        let [lo, hi] = if on_centres {
            jr.spine.ends()
        } else {
            [None, None]
        };
        let past = past.max(lo.unwrap_or(past)).min(hi.unwrap_or(past));
        Some((far, past))
    };
    let typed = |cause| match cause {
        crate::TraceError::Exhausted(x) => GeomError::Exhausted(x),
        _ => GeomError::Stopped,
    };
    let mut centres = Vec::with_capacity(k);
    for m in path.iter().skip(1) {
        let (Some(it), Some(from)) = (items.get(m.item), m.from) else {
            return Ok(None);
        };
        let run = &it.run;
        let curve = if on_centres {
            let own = off_edge(body, run, tol);
            let c = crate::trace::centres_from(body, run, from, own, tol, budget, stop);
            let Some(c) = c.map_err(typed)? else {
                return Ok(None);
            };
            Some(c)
        } else {
            None
        };
        // its supports in the first member's order
        let [a, b] = run.blend().supports();
        let turned = run.faces() != m0.run.faces();
        let supports = if turned { [b, a] } else { [a, b] };
        centres.push((run.lead(), supports, curve, run.trace_debts()));
    }
    let links: Vec<_> = centres
        .iter()
        .map(|(edge, supports, c, owes)| crate::trace::NextLink {
            edge: *edge,
            supports: *supports,
            centres: c.as_ref(),
            owes: *owes,
        })
        .collect();
    let Some(mut jr) = crate::trace::joined_run(
        body,
        &m0.run,
        end0,
        &links,
        (&mk.run, far),
        to,
        size,
        tol,
        budget,
        stop,
    )
    .map_err(typed)?
    else {
        return Ok(None);
    };
    // a corner is met on the pieces' nets (where two rounds touch, only a certified one carries
    // its march), so where the caller asks for proofs a piece that ends at one is not given a
    // joined trace that owes another debt than its own ([`keeps_its_trace`]), over a support's
    // unrolled seam: neither for a proved one nor for a held chamfer's, which owes its rails
    // alone. Only the main debt of each trace is compared: one the first piece's trace has already
    // hides the seam's, and what the rim or an exit owes is not read (the faces record the rest,
    // [`Run::joined_debts`])
    // perf: the joined march is made before this is read off it
    let owed = jr.run.sampled();
    let at_corner = |m: &Member| {
        items.get(m.item).is_some_and(|it| {
            keeps_its_trace(it.run.sampled(), owed)
                && it.proofs.proves()
                && it.ready.ends.iter().any(|e| matches!(e, EndAt::Corner(_)))
        })
    };
    if owed.is_some() && path.iter().any(at_corner) {
        return Ok(None);
    }
    // each member's ready read on the joined spine
    let mut members = Vec::with_capacity(path.len());
    // the exact stations of a member that ends at a corner: its mitre ends on them (row PF2811)
    let mut stations: Vec<f64> = Vec::new();
    for (i, m) in path.iter().enumerate() {
        let Some(it) = items.get(m.item) else {
            return Ok(None);
        };
        let flip = it.run.faces() != m0.run.faces();
        let Some(a) = anchors(&jr, i) else {
            return Ok(None);
        };
        let a = a.as_deref();
        let Some(r) = mapped(&it.ready, flip, |u| read_on(&jr, i, a, u)) else {
            return Ok(None);
        };
        // a run on past its end before the net (row PF1008) only at the group's own ends: the
        // member's own ends toward its neighbours in the path (`from` and `to` are its end
        // indices), turned to the joined spine's order as `ahead` is (row PF4479: a member
        // joined at its end 0 was read as inner at its end 1, so a piece marched on from its
        // start kept a face of its own)
        let inner = [0, 1].map(|e| m.from == Some(e) || m.to == Some(e));
        let inner = if r.1 { [inner[1], inner[0]] } else { inner };
        if r.0.ahead.iter().zip(inner).any(|(a, i)| a.is_some() && i) {
            return Ok(None);
        }
        if r.0.ends.iter().any(|e| matches!(e, EndAt::Corner(_))) {
            for &t in it.run.stations() {
                let Some(t) = read_on(&jr, i, a, t) else {
                    return Ok(None);
                };
                if !stations.contains(&t) {
                    stations.push(t);
                }
            }
        }
        members.push((it, r, flip));
    }
    if !stations.is_empty() {
        jr.run = jr.run.at_stations(stations, Vec::new());
    }
    // two members meeting at a join meet on one section, or are no pieces of one surface
    for i in 1..members.len() {
        if let Some([.., a, b]) = members.get_mut(..=i)
            && !on_one_section(
                |t| jr.run.blend().spine().point(t),
                [&mut a.1.0, &mut b.1.0],
                end0,
                res,
            )
        {
            return Ok(None);
        }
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
    // a turn's solve reads the net at whichever member's corner it stands
    let turned = members.iter().any(|(it, ..)| it.net == NetBy::Turn);
    let net = if turned { NetBy::Turn } else { NetBy::Fit };
    let ctx = Ctx {
        body,
        run: &jr.run,
        busy: &busy,
        crossed: [false, false],
        mixed: [false, false],
        gone: [None; 2],
        fills: members.iter().all(|(_, (r, _), _)| r.fills),
        blend: jr.run.blend(),
        tol,
        fit,
        net,
        proofs: m0.proofs,
        res,
        stop,
    };
    // the group's own ends run on before the net where a member's are (rows PF953, PF1008),
    // as [`super::build_face`] runs a run's
    let (mut run_ahead, mut wide) = (jr.run.clone(), wide);
    let mut turned_back = false;
    for end in 0..2 {
        let far = members
            .iter()
            .filter(|(_, (r, _), _)| {
                if end == 0 {
                    r.along.min() <= along.min()
                } else {
                    r.along.max() >= along.max()
                }
            })
            .filter_map(|(_, (r, _), _)| r.ahead.get(end).copied().flatten())
            .reduce(f64::max);
        let Some(far) = far else {
            continue;
        };
        // the planned end of the member whose end the group's is ([`super::planned_until`])
        let planned_by = members
            .iter()
            .find(|(_, (r, _), _)| {
                if end == 0 {
                    r.along.min() <= along.min()
                } else {
                    r.along.max() >= along.max()
                }
            })
            .and_then(|(_, (r, _), _)| r.ends.get(end));
        let planes = match planned_by {
            Some(e) => super::end_planes(body, e, tol, budget, stop)?,
            None => Vec::new(),
        };
        let planned = (planes.as_slice(), jr.run.blend().spine().point(along.mid()));
        let on = run_on(&ctx, &run_ahead, wide, (end, far), planned, budget, stop)?;
        let turned;
        if let Some(on) = on {
            (run_ahead, wide, turned) = on;
        } else {
            (wide, turned) = spans_on(&jr.run, [wide, along], end, planned, tol, budget, stop)?;
        }
        turned_back |= turned;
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
    let ran_on = on.blend.held_along() && (turned_back || wide != along);
    let mut out = Vec::with_capacity(members.len());
    for (it, (r, swapped), flip) in members {
        let Ready {
            ends,
            caps,
            crossed,
            mixed,
            turned,
            fills,
            along,
            overs,
            owed,
            busy,
            ..
        } = r;
        let mine = Ctx {
            busy: &busy,
            crossed,
            mixed,
            gone: super::gone_at(turned),
            fills,
            ..on
        };
        let made = mine.on_shared(&net, along, overs, (ends, caps), Some(group), budget);
        let mut face = super::turns_back::told(made, turned_back, it.run.lead())?;
        if ran_on {
            let edge = it.run.lead();
            super::turns_back::refuse_folded(&face, turned_back, edge, res, budget, stop)?;
        }
        face.edges = it.run.pieces().clone();
        face.turned = turned;
        face.against = swapped;
        for (slots, owed) in face.ends_owed.iter_mut().zip(owed) {
            for (slot, owed) in slots.iter_mut().zip(owed) {
                if slot.is_empty() {
                    slot.extend(owed.map(|o| (o, 0.0)));
                }
            }
        }
        owe_ends(&mut face, &it.owes, swapped, flip);
        out.push(face);
    }
    if path.first().map(|m| m.item) != asked.first().map(|m| m.item) {
        out.reverse();
    }
    Ok(Some(out))
}

#[cfg(test)]
mod tests {
    use super::{EndAt, Owed, Ready, keeps_its_trace, on_one_section};
    use scx_brep::{EdgeShape, VertexId};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made;

    /// Row `PF9123` (t2 1300S): at a corner under Prove a held chamfer's piece takes the sampled
    /// trace over a seam, and every other change of the main debt keeps the piece on its own trace,
    /// whichever of the two owes the other kind.
    #[test]
    fn at_a_corner_only_the_seam_s_trace_takes_a_held_chamfer_s_place() {
        let kinds = [
            None,
            Some(Owed::ChamferAlong),
            Some(Owed::TraceAtSeam),
            Some(Owed::TraceContraction),
            Some(Owed::SampledTrace),
        ];
        for own in kinds {
            for joined in kinds {
                let taken = own == joined
                    || (own == Some(Owed::ChamferAlong) && joined == Some(Owed::TraceAtSeam));
                assert_eq!(
                    keeps_its_trace(own, joined),
                    !taken,
                    "{own:?} to {joined:?}"
                );
            }
        }
        for other in [Owed::TraceContraction, Owed::SampledTrace] {
            assert!(keeps_its_trace(Some(Owed::ChamferAlong), Some(other)));
            assert!(keeps_its_trace(Some(other), Some(Owed::TraceAtSeam)));
        }
        assert!(keeps_its_trace(None, Some(Owed::TraceAtSeam)));
    }

    /// t2 1245C: a debt is kept where its own rail and end carry it, of its kind and with its gap,
    /// the faces' rails and ends either way round. The same end owing on two pieces is one debt, and
    /// a smaller gap or another kind does not cover it.
    #[test]
    fn a_debt_is_kept_at_its_own_end() {
        use super::{EndOwes, owed_at};
        let owes = |rail, end, gap| EndOwes {
            rail,
            end,
            owed: Owed::ChamferAlong,
            gap,
        };
        let face = |at: &[(usize, usize, Owed, f64)]| {
            let mut slots = super::EndSlots::default();
            for &(rail, end, owed, gap) in at {
                slots[rail][end].push((owed, gap));
            }
            slots
        };
        let along = Owed::ChamferAlong;
        let two = [owes(0, 0, 1e-4), owes(0, 1, 2e-4)];
        let (first, last) = ((0, 0, along, 1e-4), (0, 1, along, 2e-4));
        assert!(owed_at(&[face(&[first]), face(&[last])], &two));
        // one end twice, the other lost
        assert!(!owed_at(&[face(&[first]), face(&[first])], &two));
        assert!(!owed_at(&[face(&[first, (0, 1, along, 1e-4)])], &two));
        assert!(!owed_at(
            &[face(&[first, (0, 1, Owed::TraceAtSeam, 2e-4)])],
            &two
        ));
        // the other way round, by its ends and by its rails
        let swapped = [(0, 1, along, 1e-4), (0, 0, along, 2e-4)];
        let flipped = [(1, 0, along, 1e-4), (1, 1, along, 2e-4)];
        assert!(owed_at(&[face(&swapped)], &two) && owed_at(&[face(&flipped)], &two));
        assert!(owed_at(&[], &[]));
        // two kinds at one end are two debts
        let crossing = EndOwes {
            owed: Owed::LeaveCross,
            ..owes(0, 1, 1e-15)
        };
        let both = [crossing, owes(0, 1, 0.0)];
        let only = |owed| [face(&[(0, 1, owed, 1e-15)])];
        assert!(!owed_at(&only(Owed::LeaveCross), &both) && !owed_at(&only(along), &both));
        let two = (0, 1, Owed::LeaveCross, 1e-15);
        assert!(owed_at(&[face(&[two, (0, 1, along, 0.0)])], &both));
    }

    /// Row `PF9192` (t2 1329B): a rim's chamfer of two unlike distances is one blend with itself,
    /// from whichever face it is asked; with its distances exchanged and its supports as they were
    /// it is another.
    #[test]
    fn unlike_distances_exchanged_are_another_blend() {
        use scx_brep::op::PlainCx;
        use scx_num::budget::{Budget, Stop};
        use scx_num::cert::Proofs;
        use scx_surface::blend::Section;
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let mut cx = PlainCx::new();
        let made = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &mut cx.cx(&doc)).unwrap();
        let (top, wall) = (made.faces.top, made.faces.wall);
        let body = made.body;
        let rim = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                [interval.min(), interval.mid()]
                    .iter()
                    .all(|t| (curve.point(*t).z - 20.0).abs() < 1e-9)
            })
            .unwrap()
            .id();
        let plan = |first: f64, second: f64, along| {
            let size = crate::Chamfer::Distances {
                first: mm(first),
                second: mm(second),
                along,
            };
            let ask = crate::BlendAsk {
                edges: vec![rim],
                size: crate::Size::Chamfer(size),
                section: Section::Chord,
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let proofs = Proofs::Sample.into();
            crate::plan::plan_under(&body, &[ask], mm(1e-5), &mut budget, &stop, proofs).unwrap()
        };
        let [one, same, other] = [
            plan(0.4, 0.8, top),
            plan(0.8, 0.4, wall),
            plan(0.8, 0.4, top),
        ];
        let run = |p: &'_ crate::Plan| p.chains()[0].trace().unwrap().runs()[0].clone();
        let [one, same, other] = [run(&one), run(&same), run(&other)];
        let sides = |r: &crate::Run| {
            r.blend()
                .supports()
                .each_ref()
                .map(scx_surface::blend::Support::side)
        };
        assert_eq!(one.faces(), other.faces());
        assert_eq!(sides(&one), sides(&other));
        assert!(super::one_blend(&one, &same) && super::one_blend(&same, &one));
        assert!(!super::one_blend(&one, &other) && !super::one_blend(&other, &one));
    }

    /// A member of a group over `[lo, hi]` of the joined spine, ending at the joins `vs`.
    fn member([lo, hi]: [f64; 2], vs: [VertexId; 2]) -> Ready {
        let along = Extent1d::new(lo, hi).unwrap();
        Ready {
            ends: [EndAt::Join(vs[0], lo), EndAt::Join(vs[1], hi)],
            caps: [None, None],
            crossed: [false; 2],
            mixed: [false; 2],
            turned: [None, None],
            fills: false,
            along,
            // rail 1 ends short of both joins, at a crossing of its own
            overs: [along, Extent1d::new(lo + 0.25, hi - 0.25).unwrap()],
            on_plane: [None; 2],
            exact: None,
            ahead: [None; 2],
            owed: [[None; 2]; 2],
            busy: Vec::new(),
        }
    }

    /// What of a member [`on_one_section`] may move.
    fn stations(r: &Ready) -> ([Extent1d; 3], [Option<f64>; 2]) {
        let at = |e: &EndAt| match e {
            EndAt::Join(_, t) => Some(*t),
            _ => None,
        };
        let [o0, o1] = r.overs;
        let [e0, e1] = &r.ends;
        ([r.along, o0, o1], [at(e0), at(e1)])
    }

    /// Row `PF7176`: two members whose sections at their join lie up to a zone apart, either
    /// way, are put on the first one's, a rail that ends elsewhere keeping its end; further
    /// apart they are no group, and each member is left as it was.
    #[test]
    fn members_meet_on_one_section_only_within_the_zone() {
        let doc = scx_brep::Document::default();
        let res = doc.resolution();
        let zone = res.zone().mm();
        let body = made::block(&Frame::WORLD, [1.0; 3].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let edge = body
            .edges()
            .find(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .unwrap();
        let [v, w] = edge.ends();
        // a spine at two units of its parameter to the millimetre
        let centre = |t: f64| Point3::new(0.5 * t, 0.0, 0.0);
        for end in 0..2 {
            for way in [-1.0, 1.0] {
                for (part, holds) in [(0.99, true), (1.01, false)] {
                    let gap = 2.0 * way * part * zone;
                    // `a` before the join at 0 and `b` past it, or the other way round
                    let (mut a, mut b) = if end == 1 {
                        (member([-4.0, 0.0], [w, v]), member([gap, 4.0], [v, w]))
                    } else {
                        (member([0.0, 4.0], [v, w]), member([-4.0, gap], [w, v]))
                    };
                    let (a0, b0) = (stations(&a), stations(&b));
                    assert_eq!(on_one_section(centre, [&mut a, &mut b], end, res), holds);
                    assert_eq!(stations(&a), a0);
                    if !holds {
                        assert_eq!(stations(&b), b0);
                        continue;
                    }
                    let ([along, o0, o1], at) = stations(&b);
                    let near = |x: Extent1d| if end == 1 { x.min() } else { x.max() };
                    assert_eq!([near(along), near(o0)], [0.0; 2]);
                    assert_eq!(at.get(1 - end), Some(&Some(0.0)));
                    assert_eq!(o1, b0.0[2]);
                }
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod form_tests {
    use scx_num::domain::ParamDomain;
    use scx_num::extent3d::Extent3d;
    use scx_num::fmath::hypot;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::ExactRound;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    use super::{form_gap, one_form};

    /// [`super::JOINT`] of the default zone.
    const ALLOWED: f64 = 1e-8;

    fn at(o: Point3, z: Vec3) -> Frame {
        Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap()
    }

    fn torus(z: f64, major: f64, minor: f64) -> ExactRound {
        let f = at(Point3::new(0.0, 0.0, z), Vec3::Z);
        ExactRound::Torus(
            Torus::new(
                f,
                Length::from_mm(major),
                Length::from_mm(minor),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    fn over(z: f64) -> Extent3d {
        Extent3d::from_corners(
            Point3::new(-50.0, -50.0, z - 12.0),
            Point3::new(50.0, 50.0, z + 12.0),
        )
        .unwrap()
    }

    /// Review 1222xO: the last place of a radius is one form, two zones' difference is not, and
    /// a move of the part along its axis, which changes no radius, changes neither answer
    /// though the coordinates' rounding there is 3e-5.
    #[test]
    fn a_translation_makes_no_two_forms_one() {
        for z in [0.0, 2_147_483_648.0] {
            let one = torus(z, 38.0, 12.0);
            let last = torus(z, 37.999_999_999_999_99, 12.0);
            let gap = one_form(&one, &last, &over(z), ALLOWED);
            assert!(gap.is_some_and(|g| g < 1e-11), "{z}: {gap:?}");
            for (major, minor) in [(38.000_02, 12.0), (38.0, 12.000_02), (38.000_000_1, 12.0)] {
                let other = torus(z, major, minor);
                assert_eq!(one_form(&one, &other, &over(z), ALLOWED), None, "{z}");
                assert_eq!(one_form(&other, &one, &over(z), ALLOWED), None, "{z}");
            }
        }
    }

    /// Review 1227G: two cones a real 7e-8 mm apart whose apices, placed in the world at 2^31,
    /// round to one point are two, and the last place of a radius is one, in both orders and
    /// wherever the part stands.
    #[test]
    fn cones_apart_are_two_though_their_apices_round_to_one_point() {
        let half = core::f64::consts::FRAC_PI_4;
        for z in [0.0, 2_147_483_648.0] {
            for s in [Sense::Forward, Sense::Reversed] {
                let cone = |at_z: f64, r: f64| {
                    let f = at(Point3::new(0.0, 0.0, at_z), Vec3::Z);
                    ExactRound::Cone(Cone::new(f, Length::from_mm(r), half, s).unwrap())
                };
                let one = cone(z, 10.0);
                let other = cone(z, 10.0 + 1e-7);
                let last = cone(z, 10.0_f64.next_up());
                // the same cone read from 2 mm on along its axis, and one 1e-7 off it there
                let on = cone(z + 2.0 * s.sign(), 12.0);
                let off = cone(z + 2.0 * s.sign(), 12.0 + 1e-7);
                for (a, b) in [(&one, &other), (&other, &one), (&one, &off), (&off, &one)] {
                    let gap = form_gap(a, b, &over(z)).unwrap();
                    assert!((7.07e-8..2e-7).contains(&gap), "{z}: {gap}");
                    assert_eq!(one_form(a, b, &over(z), ALLOWED), None, "{z}");
                }
                for (a, b) in [(&one, &last), (&last, &one), (&one, &on), (&on, &one)] {
                    let gap = one_form(a, b, &over(z), ALLOWED);
                    assert!(gap.is_some_and(|g| g < 1e-11), "{z}: {gap:?}");
                }
            }
        }
    }

    /// Planes and cylinders on tilted axes, one step of the coordinates apart at 2^31: the bound
    /// holds what truly parts them wherever the band's middle stands, though a foot placed in the
    /// world there is rounded by as much.
    #[test]
    fn a_foot_far_from_the_origin_loses_no_offset() {
        let mm = Length::from_mm;
        let s = Sense::Forward;
        let (x, step) = (2_147_483_648.0, 4.768_371_582_031_25e-7);
        let axis = *Vec3::new(1.0, 1.0, 0.3).normalized().unwrap();
        let o = Point3::new(x, x, x);
        for move_by in [Vec3::new(step, 0.0, 0.0), Vec3::new(0.0, step, step)] {
            let p = o + move_by;
            let up = move_by.dot(axis);
            let aside = (move_by - axis * up).length();
            let round = |o| Cylinder::new(at(o, axis), mm(20.0), s).unwrap();
            let flat = |o| ExactRound::Plane(Plane::new(at(o, axis)));
            for k in 0..200 {
                let t = 0.37 * f64::from(k) - 30.0;
                let mid = o + Vec3::new(t, 0.7 * t, -t);
                let band = Extent3d::from_corners(
                    mid - Vec3::new(5.0, 5.0, 5.0),
                    mid + Vec3::new(5.0, 5.0, 5.0),
                )
                .unwrap();
                for (a, b) in [(o, p), (p, o)] {
                    let gap = form_gap(&flat(a), &flat(b), &band).unwrap();
                    assert!(gap >= up.abs() * (1.0 - 1e-12), "{k}: {gap} under {up}");
                    assert!(gap < up.abs() + 1e-11, "{k}: {gap} for {up}");
                    let [a, b] = [a, b].map(|o| ExactRound::Cylinder(round(o)));
                    let gap = form_gap(&a, &b, &band).unwrap();
                    assert!(gap >= aside * (1.0 - 1e-12), "{k}: {gap} under {aside}");
                    assert!(gap < aside + 1e-11, "{k}: {gap} for {aside}");
                    assert_eq!(one_form(&a, &b, &band, ALLOWED), None);
                }
            }
        }
    }

    /// Changes that each fit and together do not are counted together, and what the caller's
    /// fit leaves room for is a cap too.
    #[test]
    fn the_changes_are_added_and_held_to_the_fit() {
        let one = torus(0.0, 38.0, 12.0);
        let far = Extent3d::from_corners(
            Point3::new(-1e6, -50.0, -12.0),
            Point3::new(50.0, 50.0, 12.0),
        )
        .unwrap();
        let d = 6e-9;
        assert!(one_form(&one, &torus(0.0, 38.0 + d, 12.0), &far, ALLOWED).is_some());
        assert!(one_form(&one, &torus(0.0, 38.0, 12.0 + d), &far, ALLOWED).is_some());
        assert_eq!(
            one_form(&one, &torus(0.0, 38.0 + d, 12.0 + d), &far, ALLOWED),
            None
        );
        assert_eq!(
            one_form(&one, &torus(0.0, 38.0 + d, 12.0), &far, 1e-9),
            None
        );
    }

    /// The bound against the farthest sampled point, each kind moved, turned and resized: never
    /// under it, and no more than some ten times over.
    #[test]
    fn the_bound_holds_the_farthest_point_of_each_kind() {
        let mm = Length::from_mm;
        let d = 1e-6;
        let (o, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z);
        let (p, w) = (
            Point3::new(d, -d, d),
            *Vec3::new(d, 0.0, 1.0).normalized().unwrap(),
        );
        let s = Sense::Forward;
        let pairs = [
            (
                ExactRound::Plane(Plane::new(at(o, z))),
                ExactRound::Plane(Plane::new(at(p, w))),
            ),
            (
                ExactRound::Cylinder(Cylinder::new(at(o, z), mm(20.0), s).unwrap()),
                ExactRound::Cylinder(Cylinder::new(at(p, w), mm(20.0 + d), s).unwrap()),
            ),
            (
                ExactRound::Cone(Cone::new(at(o, z), mm(20.0), 0.5, s).unwrap()),
                ExactRound::Cone(Cone::new(at(p, w), mm(20.0 + d), 0.5 + d, s).unwrap()),
            ),
            (
                ExactRound::Sphere(Sphere::new(at(o, z), mm(20.0), s).unwrap()),
                ExactRound::Sphere(Sphere::new(at(p, w), mm(20.0 + d), s).unwrap()),
            ),
            (torus(0.0, 38.0, 12.0), {
                ExactRound::Torus(Torus::new(at(p, w), mm(38.0 + d), mm(12.0 + d), s).unwrap())
            }),
        ];
        let band = over(0.0);
        let dist = |a: &ExactRound, q: Point3| match a {
            ExactRound::Plane(_) => q.z.abs(),
            ExactRound::Cylinder(_) => (hypot(q.x, q.y) - 20.0).abs(),
            ExactRound::Cone(c) => {
                let (rho, k) = (hypot(q.x, q.y), c.slope());
                (rho - 20.0 - k * q.z).abs() / hypot(k, 1.0)
            }
            ExactRound::Sphere(_) => (q.to_vec().length() - 20.0).abs(),
            ExactRound::Torus(_) => (hypot(hypot(q.x, q.y) - 38.0, q.z) - 12.0).abs(),
            _ => panic!("a kind not made here"),
        };
        for (a, b) in &pairs {
            let bound = form_gap(a, b, &band).unwrap();
            let s = b.surface();
            let side = |d: ParamDomain, t: f64| match d {
                ParamDomain::Periodic { period, .. } => period * t,
                ParamDomain::Bounded(e) => e.min() + e.length() * t,
                _ => 100.0 * t - 50.0,
            };
            let d = s.domain();
            let mut worst = 0.0_f64;
            for i in 0..=80 {
                for j in 0..=80 {
                    let (u, v) = (f64::from(i) / 80.0, f64::from(j) / 80.0);
                    let q = s.point(Point2::new(side(d.u, u), side(d.v, v)));
                    if band.min_distance_to_point(q) == 0.0 {
                        worst = worst.max(dist(a, q));
                    }
                }
            }
            assert!(worst > 0.0 && worst <= bound, "{b:?}: {worst} past {bound}");
            assert!(bound <= 20.0 * worst, "{b:?}: {bound} for {worst}");
        }
        assert_eq!(form_gap(&pairs[0].0, &pairs[1].0, &band), None);
    }
}
