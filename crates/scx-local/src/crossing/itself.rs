// Written for solidcorex. Apache-2.0.
//! A curved face of one loop that crosses itself, rebuilt where each lens of it is cut off by
//! the meet of the two walls across the lens (PF1998; the pin's `classify_one_loop` and
//! `cut_passing_walls` on a face of one loop, `resolve_crossing_loops_of_face`, #25013).
//!
//! A boss's wall whose foot, carried up a tilted top, rises past its own top rim: the foot
//! crosses the rim twice, and between the two crossings the wall's loop runs round a region
//! of the cylinder the other way (the foot above the rim), a lens. The true solid has no wall
//! there: the tilted top and the boss's top meet along their own section between the two
//! crossings, the top running on over the boss and the boss top cut back to it.
//!
//! 1. **Crossings.** Two edges of the loop cross where their curves meet transversally away
//!    from every end ([`super::draft_loop_crosses_itself`]'s test, each crossing kept). Each
//!    edge is cut there and the two passes share one vertex ([`super::cut_at`]).
//! 2. **Chains.** The loop's uses, so cut, are its stretches. A stretch goes on to the next
//!    in the loop, past a crossing to the stretch leaving it on the other pass (the pin's
//!    `classify_one_loop`), so the stretches close into simple chains.
//! 3. **Winding.** Each chain turns at its crossings, about the face's normal there (its
//!    front: a face lies left of its uses seen from its front). The four sectors round a
//!    transversal crossing wind `k + 1`, `k`, `k - 1`, `k`; the sector a chain turns left
//!    into is the one left of both passes (`k + 1`), the one it turns right round is right of
//!    both (`k - 1`). A face of one loop crossing itself into one region and one lens winds
//!    `1` and `-1` there (`k = 0`), so a chain that turns left at every crossing bounds the
//!    face and one that turns right at every crossing is a lens (the pin reads the same from
//!    the sign of each chain's area in uv). Built: any number of lenses, each of two
//!    stretches (a foot rising past its rim at two places crosses it four times, round two
//!    lenses; ledger-offset-43 slice 1). Where the
//!    region runs over the surface's seam, the seam's two uses are in two left-turning
//!    chains (each side of the seam a chain, as in uv): the seam lies inside the region and
//!    goes, and the rest closes into loops: one, or one a region where the lenses part the
//!    face (a foot over its rim on two sides leaves two pieces of wall), each its own face,
//!    the pin's one face per outer loop. A seam both of whose uses are in one chain (run to a
//!    pole the chain's region holds: a ball's face parted by a pin's side moved across it
//!    onto a ring, PF4888) bounds that region on both sides as before and stays; with no
//!    seam going, each left-turning chain is one loop as it runs.
//! 4. **Cut.** The walls across each lens's two stretches meet along their section
//!    ([`Work::section`], once a pair of walls); the one piece of it holding both of the
//!    lens's crossings, between them, is the new edge. Each wall runs along it instead of
//!    its lens stretch, the lens's edges go, and the face keeps the left-turning chains'
//!    loops.
//!
//! **Not built** (the face is left as it is, for the caller's check of the loops to refuse):
//! an odd number of crossings or other than two a lens, chains whose turns disagree or are
//! not proved, left-turning chains that do not close into loops, a lens of more than two
//! stretches, walls that are the face itself or one face, and a section with no piece, or more than one, holding both crossings, or a closed
//! one.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, FirstUses, LoopRecord, Origin,
};
use scx_num::extent1d::Extent1d;
use scx_num::invert::Inversion;
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{
    Crossing, Resolved, Stretch, absent, chained, cut_at, rerouted, unwritten, use_tangent,
};

use crate::error::{LocalDefect, LocalError};
use crate::replace::{NewCurve, ReplaceRefusal, Verdict, Work};

/// `body` with each curved face of one loop among `faces` whose loop crosses itself rebuilt
/// where each lens of it is cut off by its walls' meet (module docs), one face at a time;
/// `None` when no face is rebuilt. A face of a kind not built is left as it is, and named in
/// [`Itself::left`] (in `faces`' order), for a caller with no check of the loops after
/// (an offset's replacement) to refuse. Where no face is rebuilt, the [`Verdict`] read on
/// each other face of one loop not on a plane is kept ([`Itself::read`]), for the check of
/// the loops after to take instead of reading it again (SD192).
///
/// # Errors
///
/// [`LocalError`]: the stop flag and the draft's defects. A meet the section does not
/// certify leaves its face as it was.
pub(crate) fn resolve_loops_crossing_themselves(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(Option<Done<Resolved>>, Itself), LocalError> {
    let mut made: Option<Done<Resolved>> = None;
    let mut left = Vec::new();
    let mut read = BTreeMap::new();
    for &f in faces {
        let now = made.as_ref().map_or(body, |d| &d.body);
        let Some(verdict) = crate::replace::one_loop_verdict(now, f, cx.stop)? else {
            continue;
        };
        if verdict != Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f }) {
            read.insert(f, verdict);
            continue;
        }
        let Some(next) = resolve_face(now, f, cx)? else {
            left.push(f);
            continue;
        };
        made = Some(match made {
            None => next,
            Some(was) => {
                let changes = was.changes.then(next.changes, &next.body, |o| o);
                let work = was.report.work.saturating_add(next.report.work);
                Done::new(next.body, changes, Report::empty(work))
            }
        });
    }
    // A rebuilt face changes its neighbours' edges: what was read before is not kept.
    if made.is_some() {
        read.clear();
    }
    Ok((made, Itself { left, read }))
}

/// What [`resolve_loops_crossing_themselves`] found besides the faces it rebuilt.
pub(crate) struct Itself {
    /// The faces found crossing themselves but of a kind not rebuilt.
    pub(crate) left: Vec<FaceId>,
    /// The verdicts read on the faces not found crossing themselves, where none was rebuilt.
    pub(crate) read: BTreeMap<FaceId, Verdict>,
}

/// Face `f`'s self-crossing loop rebuilt, or `None` for a kind not built (module docs).
#[allow(clippy::too_many_lines)]
fn resolve_face(
    body: &Brep,
    f: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let res = body.resolution();
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let surface = face.surface().clone();
    if matches!(surface, Surface::Plane(_)) || face.loops().len() != 1 {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let stop = cx.stop;
    let mut draft = body.edit();

    // 1. Crossings.
    let found: Vec<Crossing> = {
        let Some(face) = draft.face(f) else {
            return Ok(None);
        };
        super::self_crossings(face, 0, res, &mut budget, stop, false)?
    };
    // Two crossings a lens.
    if found.len() < 2 || !found.len().is_multiple_of(2) {
        return Ok(None);
    }
    let Some(xs) = cut_at(&mut draft, &found, &mut budget, stop)? else {
        return Ok(None);
    };

    // 2. Chains.
    let record = draft
        .face(f)
        .ok_or_else(|| absent(f.into()))?
        .record()
        .clone();
    let [lp] = record.loops.as_slice() else {
        return Ok(None);
    };
    let mut st: Vec<Stretch> = Vec::with_capacity(lp.uses.len());
    for u in &lp.uses {
        let g = draft
            .edge(u.edge)
            .ok_or_else(|| absent(u.edge.into()))?
            .geometry();
        st.push(Stretch {
            from: 0,
            edge: u.edge,
            sense: u.sense,
            start: g.start(u.sense),
            end: g.end(u.sense),
        });
    }
    let n = st.len();
    let mut next: Vec<usize> = Vec::with_capacity(n);
    for (i, s) in st.iter().enumerate() {
        let follower = (i + 1) % n;
        if !xs.contains(&s.end) {
            next.push(follower);
            continue;
        }
        let leaving: Vec<usize> = (0..n)
            .filter(|&j| st.get(j).is_some_and(|t| t.start == s.end))
            .collect();
        let [a, b] = leaving[..] else {
            return Ok(None);
        };
        let other = if a == follower {
            b
        } else if b == follower {
            a
        } else {
            return Ok(None);
        };
        next.push(other);
    }
    let mut done = vec![false; n];
    let mut chains: Vec<Vec<usize>> = Vec::new();
    for seed in 0..n {
        if done.get(seed).copied().unwrap_or(true) {
            continue;
        }
        let mut chain = Vec::new();
        let mut i = seed;
        while let Some(slot) = done.get_mut(i)
            && !*slot
        {
            *slot = true;
            chain.push(i);
            i = next.get(i).copied().unwrap_or(n);
        }
        if i != seed {
            return Ok(None);
        }
        chains.push(chain);
    }

    // 3. Winding, by the turn of each chain at its crossings.
    let mut kept: Vec<Vec<usize>> = Vec::new();
    let mut lenses: Vec<Vec<usize>> = Vec::new();
    for chain in chains {
        let mut left: Option<bool> = None;
        for &i in &chain {
            let (Some(s), Some(t)) = (st.get(i), next.get(i).and_then(|&j| st.get(j))) else {
                return Ok(None);
            };
            if !xs.contains(&s.end) {
                continue;
            }
            let (Some(a), Some(b)) = (
                use_tangent(&draft, s.edge, s.sense, false),
                use_tangent(&draft, t.edge, t.sense, true),
            ) else {
                return Ok(None);
            };
            let p = draft
                .vertex(s.end)
                .ok_or_else(|| absent(s.end.into()))?
                .record()
                .point;
            let uv = surface.invert(p, None, None, &mut budget, stop)?.foot().at;
            let Some(nv) = surface.normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            let nv = nv.as_vec();
            let turn = nv.dot(a.cross(b));
            // The triple product's rounding is within a few units in the last place of the
            // lengths' product, as `crossing_side` reads a turn.
            if turn.abs() <= 64.0 * f64::EPSILON * nv.length() * a.length() * b.length() {
                return Ok(None);
            }
            if left.is_some_and(|l| l != (turn > 0.0)) {
                return Ok(None);
            }
            left = Some(turn > 0.0);
        }
        match left {
            Some(true) => kept.push(chain),
            Some(false) => lenses.push(chain),
            _ => return Ok(None),
        }
    }
    if lenses.is_empty() || 2 * lenses.len() != found.len() {
        return Ok(None);
    }
    // The region the kept chains bound is one: where it runs over the surface's seam, each
    // chain holds one use of the seam's edge (each side of it a chain in uv, as the pin's
    // `classify_one_loop` closes them). The seam then lies inside the region and goes; the
    // rest closes into the face's one loop. A seam whose two uses are in one chain bounds
    // that chain's region on both sides, as on the face before (a seam run to a pole the
    // region holds, PF4888): it stays, and each chain is a loop as it runs, the pin's
    // stretches followed round each chain (`classify_one_loop`).
    let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
    for (c, chain) in kept.iter().enumerate() {
        for &i in chain {
            let Some(s) = st.get(i) else {
                return Ok(None);
            };
            if kept.iter().skip(c + 1).flatten().any(|&j| {
                st.get(j)
                    .is_some_and(|t| t.edge == s.edge && t.sense != s.sense)
            }) {
                seams.insert(s.edge);
            }
        }
    }
    let as_loops = |chains: &[Vec<usize>]| -> Option<Vec<Vec<Stretch>>> {
        chains
            .iter()
            .map(|chain| chain.iter().map(|&i| st.get(i).cloned()).collect())
            .collect()
    };
    let kept = if seams.is_empty() {
        as_loops(&kept)
    } else {
        let rest: Vec<Stretch> = kept
            .iter()
            .flatten()
            .filter_map(|&i| st.get(i))
            .filter(|s| !seams.contains(&s.edge))
            .cloned()
            .collect();
        // Each closed chain bounds a region of its own: a face that comes apart (the lenses
        // between them) is one face a loop, the pin's one face per outer loop.
        chained(&rest)
    };
    let Some(kept) = kept.filter(|k| !k.is_empty()) else {
        return Ok(None);
    };
    // Each lens: two stretches between the same two crossings, on two walls.
    let mut cuts: Vec<(Stretch, Stretch, [FaceId; 2])> = Vec::with_capacity(lenses.len());
    for lens in &lenses {
        let [Some(s1), Some(s2)] = [lens.first(), lens.get(1)].map(|i| i.and_then(|&i| st.get(i)))
        else {
            return Ok(None);
        };
        if lens.len() != 2 || s1.end != s2.start || s2.end != s1.start || s1.edge == s2.edge {
            return Ok(None);
        }
        let mut walls: Vec<FaceId> = Vec::with_capacity(2);
        for s in [s1, s2] {
            let edge = draft.edge(s.edge).ok_or_else(|| absent(s.edge.into()))?;
            if edge.fins().len() != 2 {
                return Ok(None);
            }
            let Some(fin) = edge.fins().find(|x| x.face != f) else {
                return Ok(None);
            };
            walls.push(fin.face);
        }
        let [wa, wb] = walls[..] else {
            return Ok(None);
        };
        if wa == wb {
            return Ok(None);
        }
        cuts.push((s1.clone(), s2.clone(), [wa, wb]));
    }

    // 4. Cut: the walls across each lens met along their section.
    let mut work = Work {
        body,
        new: BTreeMap::new(),
        res,
        tol: res.xsect().mm(),
        budget: &mut budget,
        stop,
        calls: 0,
        off_trims: BTreeMap::new(),
        balls: BTreeMap::new(),
        largest: None,
        carry: None,
        given: BTreeMap::new(),
        images: BTreeMap::new(),
        touching: BTreeMap::new(),
        moves: crate::replace::Moves::default(),
        wide: BTreeMap::new(),
        no_wide: false,
        owed: Vec::new(),
        traced: Vec::new(),
        feet: crate::feet::Feet::default(),
        first: FirstUses::default(),
        sampled: None,
        fits: BTreeMap::new(),
        definitions: Vec::new(),
        reaches: BTreeMap::new(),
        walls: BTreeMap::new(),
        proposed: None,
        grown: None,
        riding: BTreeMap::new(),
        rounds: BTreeMap::new(),
        noded: Vec::new(),
        unplaced: None,
        doubted: BTreeSet::new(),
        barred: crate::replace::same_sense::Barred::default(),
        turns: BTreeMap::new(),
        node_runs: Vec::new(),
        cone_pairs: crate::replace::cone_pair::ConePairs::default(),
        held: crate::delete::Held::WORLD,
        open: BTreeSet::new(),
        inverts: false,
        passing: false,
        stage: crate::replace::Stage::Final,
        cut: BTreeSet::new(),
        distances: crate::delete::Distances::Automatic,
    };
    let corners = work.work_box(&BTreeSet::new())?;
    let tol = work.tol;
    // One section a pair of walls, whose pieces each lens across them reads (two lenses
    // between the same two walls, as where a foot rises past its rim twice, are two pieces).
    let mut sections: Vec<([FaceId; 2], Vec<scx_ssi::analytic::IntersectionCurve>)> = Vec::new();
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    let mut walls_met: BTreeSet<FaceId> = BTreeSet::new();
    for (s1, s2, [wa, wb]) in &cuts {
        let ends = [s1.start, s1.end];
        let (Some(a), Some(b)) = (draft.vertex(ends[0]), draft.vertex(ends[1])) else {
            return Ok(None);
        };
        let (pa, pb) = (a.record().point, b.record().point);
        let key = if wa < wb { [*wa, *wb] } else { [*wb, *wa] };
        let at = if let Some(at) = sections.iter().position(|(k, _)| *k == key) {
            at
        } else {
            // A meet the section does not certify (walls all but tangent) is a lens not
            // built.
            let pieces = match work.section(s1.edge, *wa, *wb, &corners) {
                Ok(NewCurve::Pieces(pieces, _)) => pieces,
                Ok(_) | Err(LocalError::Unsupported(_)) => return Ok(None),
                Err(e) => return Err(e),
            };
            sections.push((key, pieces));
            sections.len() - 1
        };
        let Some((_, pieces)) = sections.get(at) else {
            return Ok(None);
        };
        let mut held: Vec<(usize, f64, f64)> = Vec::new();
        for (k, c) in pieces.iter().enumerate() {
            let mut ts = [0.0; 2];
            let mut both = true;
            for (slot, p) in ts.iter_mut().zip([pa, pb]) {
                match work
                    .feet
                    .invert(&c.curve, p, Some(&c.span), work.budget, work.stop)?
                {
                    Inversion::Inside(foot) if foot.distance <= tol => *slot = foot.at,
                    _ => both = false,
                }
            }
            if both {
                held.push((k, ts[0], ts[1]));
            }
        }
        let [(k, ta, tb)] = held[..] else {
            return Ok(None);
        };
        let Some(piece) = pieces.get(k) else {
            return Ok(None);
        };
        let closed = piece
            .curve
            .point(piece.span.min())
            .distance(piece.curve.point(piece.span.max()))
            <= tol;
        let Some(interval) = Extent1d::new(ta.min(tb), ta.max(tb)) else {
            return Ok(None);
        };
        if closed {
            return Ok(None);
        }
        let forward = ta < tb;
        let m = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: piece.curve.clone(),
                interval,
            },
            if forward { ends } else { [ends[1], ends[0]] },
        ))?;
        if draft.derive(m, Origin::Free).is_err() {
            return Ok(None);
        }
        let lens_edges: BTreeSet<_> = [s1.edge, s2.edge].into_iter().collect();
        for wall in [*wa, *wb] {
            let rec = draft.face(wall).ok_or_else(|| absent(wall.into()))?;
            let Some((loops, 1)) = rerouted(
                &draft,
                &rec.record().loops,
                &lens_edges,
                &ends,
                &[(m, forward)],
            ) else {
                return Ok(None);
            };
            draft
                .edit_face(wall, |rec| rec.loops = loops)
                .ok_or_else(|| absent(wall.into()))?;
            walls_met.insert(wall);
        }
        gone.extend(lens_edges);
    }
    let calls = work.calls;
    work.note_traces(&mut draft);
    let mut written: Vec<FaceId> = vec![f];
    for (k, lp) in kept.iter().enumerate() {
        let uses: Vec<EdgeUse> = lp
            .iter()
            .map(|s| EdgeUse::new(s.edge, s.sense, unwritten()))
            .collect();
        if k == 0 {
            draft
                .edit_face(f, |rec| rec.loops = vec![LoopRecord::new(uses)])
                .ok_or_else(|| absent(f.into()))?;
        } else {
            let rec = FaceRecord::new(surface.clone(), record.sides, vec![LoopRecord::new(uses)]);
            let new = draft.add_face(rec)?;
            if draft.derive(new, Origin::Face(f)).is_err() {
                return Ok(None);
            }
            written.push(new);
        }
    }
    for e in gone.iter().chain(&seams) {
        if draft.edge(*e).is_some_and(|x| !x.is_wire()) {
            return Ok(None);
        }
        draft.remove_edge(*e);
    }
    for g in written.into_iter().chain(walls_met) {
        draft
            .write_pcurves_fitting(g, cx.doc, cx.settings.proofs, &mut budget, stop)
            .map_err(|e| match stop.check() {
                Err(_) => LocalError::Stopped,
                Ok(()) => LocalDefect::Pcurves(e).into(),
            })?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Some(Done::new(made, changes, Report::empty(calls))))
}
