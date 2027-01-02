// Written for solidcorex. Apache-2.0.
//! The steps of [`super::plan`] for the runs with a wall that leans over the face or is round along it (rows
//! `PF6516` and `PF12540`): which runs there are ([`leaning_runs`]), and the column of one ([`leaning_column`]).
//!
//! The column is read in this order: the walls carried on ([`walls_to_carry`]), how far along the pick they hold
//! its blend ([`hold_until`]), what the run spans and which picks it ends ([`span_of_run`]), where those blends end
//! ([`ends_of_run`]), the box taken away below ([`box_below`]) and the walls given back past the ends
//! ([`end_walls`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::EdgeId;
use scx_brep::op::Cx;
use scx_num::vector2d::Point2;
use scx_planar::Segment;

use super::side::{Asked, Below, Ended, Footing, Ground, Left, PlannedRun, Side};
use super::{
    ABOVE, Chain, Covered, EndWall, FeetOfRun, Foot, GROW, Leaning, PicksOn, REACH, ReadRun,
    Rounded, RoundedRun, RunOn, WallColumn, WallsRead, all_standing, box_around, carried_run,
    carried_under, covered_until, ends, ends_on, far_run, feet_of_run, goes_round, leaning_walls,
    lowest_pick, outline_of, outline_rounds, picks_beside, rounded_runs, run_on, runs_on,
    stop_plane,
};
use crate::WallFoot;
use crate::edge_reach::Over;
use crate::fill_past_rim::seen;
use crate::insert::InsertError;
use crate::opening::{self, Bound};
use crate::past_opening::faces_of;

/// The runs of a face with a leaning wall.
pub(super) struct LeaningRuns {
    /// Each run with its walls where they are read already, and the earlier rounds between them.
    pub(super) carried: Vec<(ReadRun, Vec<Rounded>)>,
    /// The picks beside each foot ([`picks_beside`]).
    pub(super) beside_feet: BTreeMap<EdgeId, Vec<EdgeId>>,
    /// The feet left out.
    pub(super) leant: Vec<EdgeId>,
}

/// The runs of the feet `there` with a leaning wall, joined with the square planar walls that are in no closed one of
/// the upright runs `found`.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn leaning_runs(
    side: &Side<'_>,
    there: &Footing,
    found: &[Chain],
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<LeaningRuns, InsertError> {
    let Asked {
        body, size, reach, ..
    } = *side.asked;
    let Ground { f, up, frame, .. } = side.ground;
    let on_face = &side.on_face;
    let Footing {
        round_walls,
        ref planar,
        ref slanted,
        ref curved,
        ..
    } = *there;
    // the runs with a leaning wall (row PF6516): its feet and the square planar ones
    // that close no loop
    let mut open = slanted.clone();
    if !slanted.is_empty() {
        let in_loop = |g: EdgeId| {
            found
                .iter()
                .any(|c| c.closed && c.edges.iter().any(|&(x, _)| x == g))
        };
        open.extend(planar.iter().filter(|(g, _)| !in_loop(*g)));
    }
    let mut leant: Vec<EdgeId> = Vec::new();
    // the picks beside the feet of those runs
    let mut budget = cx.budget();
    let beside_feet = if slanted.is_empty() {
        Ok(BTreeMap::new())
    } else {
        picks_beside(
            body,
            f,
            on_face.iter().copied(),
            loops,
            &mut budget,
            cx.stop,
        )
    };
    cx.scratch.note_charged(budget.uncounted());
    let beside_feet = beside_feet?;
    let (joined, left_out) = if slanted.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        // (at a sharp edge the contact line lies farther in than the size; asked only beside
        // curved walls)
        let mut blend = [0.0_f64; 2];
        for &q in on_face.iter().filter(|_| !curved.is_empty()) {
            blend[0] = blend[0].max(reach(q, f, cx)?.most());
            for w in faces_of(body, q) {
                blend[1] = blend[1].max(reach(q, w, cx)?.most());
            }
        }
        let mut budget = cx.budget();
        let set = (size, blend, &frame);
        let read = rounded_runs(body, up, (&open, curved), on_face, set, &mut budget, cx);
        cx.scratch.note_charged(budget.uncounted());
        read?
    };
    leant.extend(left_out);
    let mut carried: Vec<(ReadRun, Vec<Rounded>)> = Vec::new();
    if round_walls {
        let mut picks = PicksOn {
            deep: Vec::with_capacity(on_face.len()),
            ends: BTreeSet::new(),
        };
        for &q in on_face {
            picks.deep.push((q, reach(q, f, cx)?.most()));
            picks.ends.extend(ends(body, q).into_iter().flatten());
        }
        let mut budget = cx.budget();
        let mut read = Ok(());
        for RoundedRun { walls: run, rounds } in joined {
            if !rounds.is_empty() {
                carried.push(((run, None), rounds));
                continue;
            }
            let on = (up, &frame, size);
            match carried_run(body, run, on, &picks, &mut budget, cx) {
                Ok(more) => carried.extend(more.into_iter().map(|run| (run, Vec::new()))),
                Err(e) => {
                    read = Err(e);
                    break;
                }
            }
        }
        cx.scratch.note_charged(budget.uncounted());
        read?;
    } else {
        let runs = joined.into_iter();
        carried.extend(runs.map(|run| ((run.walls, None), run.rounds)));
    }
    Ok(LeaningRuns {
        carried,
        beside_feet,
        leant,
    })
}

/// One of [`leaning_runs`].
pub(super) struct LeaningRun {
    /// The walls' feet.
    pub(super) run: Vec<Foot>,
    /// The earlier rounds between the walls.
    pub(super) rounds: Vec<Rounded>,
    /// The feet of both, the walls' first.
    pub(super) feet: Vec<EdgeId>,
}

/// The column of the run `on`, whose walls are `read` already or not. `beside_feet`: the picks beside each foot.
///
/// # Errors
///
/// Why it gets none.
pub(super) fn leaning_column(
    side: &Side<'_>,
    there: &Footing,
    (on, read): (&LeaningRun, Option<WallsRead>),
    beside_feet: &BTreeMap<EdgeId, Vec<EdgeId>>,
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<PlannedRun, Left> {
    let Asked {
        size, tolerance, ..
    } = *side.asked;
    let Ground { f, frame, .. } = side.ground;
    let feet = &on.feet;
    let (mut walls, mut outline) = walls_to_carry(side, there, (on, read), cx)?;
    hold_until(side, on, &mut walls, cx)?;
    let (mut spanned, (of_run, at_ends)) =
        span_of_run(side, on, (&mut walls, &mut outline), beside_feet, cx)?;
    let holds = (walls.convex, &mut spanned);
    let ended = ends_of_run(side, on, (&of_run, &at_ends), holds, loops, cx)?;
    let Some(rect_corners) = box_around(&spanned, GROW * size) else {
        return Err(Left::Out);
    };
    let rect = outline_of(&rect_corners);
    let (below_outline, below, standing) = box_below(side, (rect_corners, &rect), &at_ends, cx)?;
    let ends = end_walls(side, (on, &walls), (&at_ends, ended), (rect_corners, &rect))?;
    let column = WallColumn {
        frame,
        outer: rect,
        holes: Vec::new(),
        below,
        above: ABOVE * size,
        below_outline,
        tolerance,
        face: f,
        feet: feet.clone(),
        ends,
        carried: None,
        leaning: Some(walls),
        standing,
    };
    Ok((column, outline))
}

/// The walls of the run `on` carried on through the face, and the feet they make there: `read`, or read here.
///
/// # Errors
///
/// Why the run gets no column: no wall in it leans, it holds nothing of a blend, no pick is near, or its walls can't
/// be carried on together.
fn walls_to_carry(
    side: &Side<'_>,
    there: &Footing,
    (on, read): (&LeaningRun, Option<WallsRead>),
    cx: &mut Cx<'_>,
) -> Result<WallsRead, Left> {
    let Asked {
        body, size, judged, ..
    } = *side.asked;
    let Ground { f, up, frame, .. } = side.ground;
    let on_face = &side.on_face;
    let slanted = &there.slanted;
    let LeaningRun { run, rounds, feet } = on;
    if !run.iter().any(|foot| slanted.contains(foot)) {
        return Err(Left::Out);
    }
    // walls that start where a pick ends and cover none of it hold nothing of its blend: carried
    // on through the face they would hold nearly all of it (row PF8833)
    if !judged.iter().any(|r| r.side == f && feet.contains(&r.foot))
        && crate::side_trim::past_the_ends(body, f, feet, on_face)
    {
        return Err(Left::Out);
    }
    if far_run(body, feet, on_face, REACH * size, cx)? {
        return Err(Left::Out);
    }
    let read = if read.is_some() {
        read
    } else {
        let mut budget = cx.budget();
        let on = (up, &frame, size);
        let read = leaning_walls(body, run, on, (&mut budget, cx.stop));
        cx.scratch.note_charged(budget.uncounted());
        read?
    };
    let Some((mut walls, outline)) = read else {
        return Err(Left::Out);
    };
    // a round between walls that stand on their half-spaces' union is not carried on
    if !rounds.is_empty() && !walls.convex {
        return Err(Left::Noted);
    }
    walls.rounds.clone_from(rounds);
    Ok((walls, outline))
}

/// Sets how far along the one pick of the face its blend was judged to run beside the walls ([`Leaning::until`]).
///
/// # Errors
///
/// Why the run gets no column: that place can't be read.
fn hold_until(
    side: &Side<'_>,
    on: &LeaningRun,
    walls: &mut Leaning,
    cx: &mut Cx<'_>,
) -> Result<(), Left> {
    let Asked { body, judged, .. } = *side.asked;
    let f = side.ground.f;
    let on_face = &side.on_face;
    let LeaningRun { run, rounds, feet } = on;
    // (a run that several picks meet keeps all its walls' planes hold, for a station of
    // one pick bounds nothing beside another)
    let mut here = judged
        .iter()
        .filter(|r| r.side == f && feet.contains(&r.foot));
    if let ([_], Some(beside), None) = (on_face.as_slice(), here.next(), here.next()) {
        let of = (run.as_slice(), rounds.as_slice());
        let mut budget = cx.budget();
        let read = covered_until(body, of, walls.convex, beside, &mut budget, cx);
        cx.scratch.note_charged(budget.uncounted());
        match read? {
            Covered::ByWalls => {}
            Covered::To(station) => walls.until = Some(station),
            // it would give back too much, or too little
            Covered::Unread => {
                return Err(Left::Noted);
            }
        }
    }
    Ok(())
}

/// What the run `on` spans on the face, its rounds' arcs put into `outline`, and its feet with the picks they end.
/// Sets whether its one wall holds all its picks' blends ([`Leaning::holds_all`]).
///
/// # Errors
///
/// Why the run gets no column: a round's arc can't be read, or a pick ends on a round that can't end its blend.
fn span_of_run(
    side: &Side<'_>,
    on: &LeaningRun,
    (walls, outline): (&mut Leaning, &mut Vec<Segment>),
    beside_feet: &BTreeMap<EdgeId, Vec<EdgeId>>,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Segment>, FeetOfRun), Left> {
    let Asked {
        body, opts, size, ..
    } = *side.asked;
    let Ground { up, frame, .. } = side.ground;
    let Side {
        corners,
        ref on_face,
        ..
    } = *side;
    let LeaningRun { run, rounds, feet } = on;
    let mut budget = cx.budget();
    let arcs = outline_rounds(body, rounds, (&frame, GROW * size), &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    let Some(arcs) = arcs? else {
        return Err(Left::Noted);
    };
    outline.extend(arcs);
    let mut budget = cx.budget();
    let read = feet_of_run(feet, beside_feet, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.uncounted());
    let (of_run, at_ends) = read?;
    // one flat wall on one straight foot that ends several picks holds the blend of each on its
    // whole plane, which it is then the only bound of (row PF13424)
    let alone = feet.len() == 1 && walls.round.is_empty() && walls.until.is_none();
    walls.holds_all = alone
        && matches!(at_ends.as_slice(), [(_, [_, p]), rest @ ..]
        if rest.iter().any(|(_, [_, q])| q != p));
    let mut spanned = outline.clone();
    for &q in on_face {
        let part = (walls.holds_all && goes_round(beside_feet, q)).then_some(&corners);
        let under = run
            .iter()
            .filter_map(|&at| carried_under(body, (q, part), at, up, size));
        spanned.extend(under.map(|[a, z]| Segment::line(seen(&frame, a), seen(&frame, z))));
    }
    // a pick that ends on a round ends on no plane: on the run as a whole, or not here
    let on_round = |i: usize| i >= run.len();
    let ends_on_round = at_ends.iter().any(|&(i, _)| on_round(i));
    if ends_on_round && !(walls.convex && opts.wall_foot == WallFoot::Stop) {
        return Err(Left::Noted);
    }
    Ok((spanned, (of_run, at_ends)))
}

/// Where the blend of each pick in `at_ends` ends, for walls whose material is their common part (`convex`), with
/// what it reaches there put into `spanned`.
///
/// # Errors
///
/// Why the run gets no column: a pick ends on a round that doesn't hold its blend with the whole arc.
fn ends_of_run(
    side: &Side<'_>,
    on: &LeaningRun,
    (of_run, at_ends): (&BTreeSet<EdgeId>, &[(usize, [EdgeId; 2])]),
    (convex, spanned): (bool, &mut Vec<Segment>),
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Ended, Left> {
    let Asked {
        body,
        opts,
        size,
        reach,
        resolution,
        ..
    } = *side.asked;
    let Ground {
        f,
        natural,
        up,
        frame,
        ..
    } = side.ground;
    let corners = side.corners;
    let run = &on.run;
    let on_round = |i: usize| i >= run.len();
    // where each end's blend ends, and as far on as it stops on a front's plane there
    let mut ended = BTreeMap::new();
    if convex {
        for &(_, [g, q]) in at_ends {
            let deep = reach(q, f, cx)?;
            let at = ((f, natural), [g, q]);
            let set = (opts, resolution);
            let mut end = if side.asked.front_at(f, g, q).is_some() {
                Some((Bound::Around, true))
            } else {
                ends_on(body, at, of_run, (deep, size), set, loops, cx)?
            };
            if matches!(end, Some((_, true))) {
                let own = (deep.most(), size, up);
                match stop_plane(body, [g, q], own, corners, &frame) {
                    Some(on) => spanned.extend(on),
                    // not known how far it holds the blend: no route
                    None => end = None,
                }
            }
            ended.insert([g, q], end);
        }
    }
    // (a round's foot that leads back bounds the blend with a part of its arc alone)
    let whole = |&(i, at): &(usize, [EdgeId; 2])| {
        let end = ended.get(&at).and_then(Option::as_ref);
        !on_round(i) || matches!(end, Some((Bound::Across { until: None, .. }, _)))
    };
    if !at_ends.iter().all(whole) {
        return Err(Left::Noted);
    }
    Ok(ended)
}

/// The box taken away below a run, whose own box has the corners `rect_corners` and the outline `rect`.
///
/// # Errors
///
/// Why the run gets no column: a pick that can't be blended first stands over the box, near the face.
fn box_below(
    side: &Side<'_>,
    (rect_corners, rect): ([Point2; 4], &[Segment]),
    at_ends: &[(usize, [EdgeId; 2])],
    cx: &mut Cx<'_>,
) -> Result<Below, Left> {
    let Asked {
        body,
        picked,
        size,
        groups,
        tolerance,
        ..
    } = *side.asked;
    let Ground {
        frame,
        ref clear,
        ref held,
        ..
    } = side.ground;
    let Side {
        corners,
        below,
        ref on_face,
        ..
    } = *side;
    let [c0, _, c2, _] = rect_corners;
    let off_face = || picked.iter().filter(|q| !on_face.contains(q));
    // the picks its feet end, and how each runs on past there
    let ends_there = at_ends.iter().map(|&(_, at)| at);
    let on: Vec<RunOn> = ends_there
        .filter_map(|at| runs_on(body, at, tolerance))
        .collect();
    // the box below is taken away to the part's end past a wall that ends a picked
    // edge, as the loops' (below; row PF6593), not where a pick stands over that
    let far = run_on(&rect_corners, corners, &on, GROW * size, &frame);
    let [f0, _, f2, _] = far;
    let over_far = Over::Box([f0, f2]);
    let nothing_over = lowest_pick(body, off_face(), &frame, over_far, tolerance, cx)?.is_none();
    // it holds walls only, as the loops': up to two sizes short of the lowest
    // picked edge over it, none where that leaves nothing
    let (below_outline, below, standing) = if nothing_over {
        (outline_of(&far), below, Vec::new())
    } else {
        let over = Over::Box([c0, c2]);
        let (below, on) = match lowest_pick(body, off_face(), &frame, over, tolerance, cx)? {
            None => (below, Vec::new()),
            Some(lowest) if lowest - 2.0 * size > tolerance => {
                (below.min(lowest - 2.0 * size), Vec::new())
            }
            Some(_) => {
                let off = ([clear.as_slice(), held], groups);
                let on = all_standing(body, off, on_face, &frame, over, tolerance, cx)?;
                match on {
                    Some(on) => (below, on),
                    None => return Err(Left::Out),
                }
            }
        };
        (rect.to_vec(), below, on)
    };
    Ok((below_outline, below, standing))
}

/// The walls of the run `on` that end a pick, each with what bounds the blend there (`ended`).
///
/// # Errors
///
/// [`Left::NoRoute`] where it isn't known what does.
fn end_walls(
    side: &Side<'_>,
    (on, walls): (&LeaningRun, &Leaning),
    (at_ends, mut ended): (&[(usize, [EdgeId; 2])], Ended),
    (rect_corners, rect): ([Point2; 4], &[Segment]),
) -> Result<Vec<EndWall>, Left> {
    let Asked {
        body,
        size,
        tolerance,
        ..
    } = *side.asked;
    let frame = side.ground.frame;
    let corners = side.corners;
    let LeaningRun { run, rounds, feet } = on;
    let on_round = |i: usize| i >= run.len();
    // the walls of the run that end a picked edge of the face
    let mut ends = Vec::new();
    for &(i, [g, q]) in at_ends {
        let wall = walls.walls.get(i).copied();
        if wall.is_none() && !on_round(i) {
            continue;
        }
        let Some(on) = runs_on(body, [g, q], tolerance) else {
            continue;
        };
        let past = run_on(&rect_corners, corners, &[on], GROW * size, &frame);
        let past = (past != rect_corners).then(|| outline_of(&past));
        let Some(end) = EndWall::new(body, [g, q], (rect.to_vec(), past)) else {
            continue;
        };
        let mut others = Vec::new();
        let mut beside_it = Vec::new();
        let mut ran = Some(0.0);
        let mut on_plane = false;
        // (walls that stand on their half-spaces' union hold all past the
        // end's own plane)
        if walls.convex {
            match ended.remove(&[g, q]).flatten().map(|(end, _)| end) {
                // (flat walls: their feet are straight, and none leads back)
                Some(Bound::Across { until: Some(_), .. }) => {
                    return Err(Left::NoRoute);
                }
                Some(Bound::Across { feet: by, past, .. }) => {
                    ran = past;
                    let rest = feet.iter().zip(&walls.walls).enumerate();
                    let by: BTreeSet<EdgeId> = by.into_iter().collect();
                    others.extend(
                        rest.filter(|&(j, (e, _))| j != i && by.contains(e))
                            .map(|(_, (_, &w))| w),
                    );
                    beside_it.extend(
                        rounds
                            .iter()
                            .filter(|r| r.feet.iter().any(|g| by.contains(g)))
                            .cloned(),
                    );
                }
                Some(Bound::Around) => on_plane = true,
                // not known where the blend ends: no route, not one that
                // gives all of it back
                None => return Err(Left::NoRoute),
            }
        }
        ends.push(EndWall {
            plane: wall,
            others,
            rounds: beside_it,
            ran,
            on_plane,
            front: side.asked.front_at(side.ground.f, g, q),
            ..end
        });
    }
    Ok(ends)
}
