// Written for solidcorex. Apache-2.0.
//! The steps of [`super::plan`] for the runs of walls ruled along the face's normal: the picks whose end walls are
//! planned ([`picks_walled`]), and the column of one run ([`upright_column`]).
//!
//! The column is read in this order: what the run does at its open ends ([`ends_at_picks`]), its pieces
//! ([`pieces_of`]), where the blends it ends come to their end ([`ends_of_run`]), its boxes ([`boxes`]), the region
//! its walls stand on ([`region_of_run`]), the walls given back past the ends ([`end_walls`]) and the box taken away
//! below ([`box_below`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::EdgeId;
use scx_brep::op::Cx;
use scx_num::vector2d::Point2;
use scx_planar::Segment;

use super::side::{Asked, Below, Ended, Footing, Ground, Left, PlannedRun, Side};
use super::{
    ABOVE, Chain, Cones, EndWall, GROW, REACH, Region2, RunOn, WallColumn, all_standing, beside,
    beyond_open_run, blended, box_around, closes_to_point, ends_on, far_run, feet_of_run,
    interval_of, lowest_pick, outline_of, piece, run_into, run_on, runs_on, stop_plane,
    straightened, turning,
};
use crate::carry_on::concave_edge;
use crate::edge_reach::Over;
use crate::insert::InsertError;
use crate::opening::{self, Bound};
use crate::past_opening::faces_of;

/// The picks whose end walls are planned: where a run of `found` closes the face to a point against one, or a blend
/// was judged to reach a foot on this face.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn picks_walled(
    side: &Side<'_>,
    found: &[Chain],
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Vec<EdgeId>, InsertError> {
    let Asked {
        body,
        picked,
        opts,
        carry,
        judged,
        reach,
        ..
    } = *side.asked;
    let f = side.ground.f;
    // the picked edges whose ends' walls are planned, both ends together: the box below
    // takes both walls away, so one left out would be cut under (row PF6593). Where the
    // face closes to a point at either end (a wall's foot meets the edge at an acute
    // angle, the pin's `FaceClosesToPoint`, row PF5420); or, at any angle, where the
    // blend was judged to reach a foot on this face (a window's filled corner past its
    // straight or widening side, row PF6617). Plain square or open ends name the size
    // that fits instead (SolidCraft's chamfer wider than its wall)
    let on_this = judged.iter().filter(|j| j.side == f);
    let mut walled: Vec<EdgeId> = on_this.map(|j| j.pick).collect();
    for run in found.iter().filter(|c| !c.closed) {
        let (Some(&(first, _)), Some(&(last, _))) = (run.edges.first(), run.edges.last()) else {
            continue;
        };
        for (end, ahead) in [(first, false), (last, true)] {
            if let Some(g) = beside(body, f, end, ahead, loops, cx)?
                && picked.contains(&g)
            {
                // or, at any angle, where the route was chosen for a corner of two walls there
                let corner = if carry == Cones::AtEnds {
                    let deep = reach(g, f, cx)?.most();
                    let mut budget = cx.budget();
                    let read =
                        run_into::at_corner(body, (f, end), (g, deep, opts), &mut budget, cx);
                    cx.scratch.note_charged(budget.used());
                    read?.is_some()
                } else {
                    false
                };
                if corner || closes_to_point(body, g, end) {
                    walled.push(g);
                }
            }
        }
    }
    Ok(walled)
}

/// The column of one of the runs [`super::chains`] found. `leant`: the feet of the leaning runs; `walled`: the picks
/// of [`picks_walled`].
///
/// # Errors
///
/// Why it gets none.
pub(super) fn upright_column(
    side: &Side<'_>,
    there: &Footing,
    Chain {
        edges: chain,
        closed,
    }: Chain,
    (leant, walled): (&[EdgeId], &[EdgeId]),
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<PlannedRun, Left> {
    let Asked {
        body,
        size,
        resolution,
        tolerance,
        ..
    } = *side.asked;
    let Ground { f, frame, .. } = side.ground;
    let on_face = &side.on_face;
    let run: Vec<EdgeId> = chain.iter().map(|&(g, _)| g).collect();
    let mut budget = cx.budget();
    let read = feet_of_run(&run, &BTreeMap::new(), &mut budget, cx.stop);
    cx.scratch.note_charged(budget.uncounted());
    let (of_run, _) = read?;
    // carried on with a leaning wall it runs on into (above)
    if run.iter().any(|g| leant.contains(g)) {
        return Err(Left::Out);
    }
    // within the blend's reach of a picked edge of this face
    if far_run(body, &run, on_face, REACH * size, cx)? {
        return Err(Left::Out);
    }
    let at_pick = ends_at_picks(side, (&chain, closed), walled, loops, cx)?;
    let (chain, pieces) = pieces_of(side, there, chain)?;
    let Some(on) = at_pick
        .iter()
        .map(|&at| runs_on(body, at, tolerance))
        .collect::<Option<Vec<RunOn>>>()
    else {
        return Err(Left::Out);
    };
    let each_foot = pieces.clone();
    // an open run is carried on by its ends' own tangents, so made straight after
    let pieces: Vec<Segment> = if closed {
        straightened(pieces.into_iter().flatten(), resolution)
    } else {
        pieces.into_iter().flatten().collect()
    };
    let mut spanned = pieces.clone();
    let ended = ends_of_run(side, (&at_pick, &of_run), &mut spanned, loops, cx)?;
    let Some(near_box) = box_around(&spanned, GROW * size) else {
        return Err(Left::Out);
    };
    let (far_box, box_corners, lowest) = boxes(side, near_box, &on, cx)?;
    let rect = outline_of(&box_corners);
    let run_pieces = pieces.clone();
    let (outer, holes) = region_of_run(side, (&chain, closed), pieces, (box_corners, &rect))?;
    let ends = end_walls(
        side,
        there,
        (&chain, &each_foot),
        (&at_pick, ended),
        [box_corners, far_box],
    )?;
    let over = (near_box, lowest);
    let (below_outline, below, standing) = box_below(side, closed, over, (rect, &outer), cx)?;
    Ok((
        WallColumn {
            frame,
            outer,
            holes,
            below,
            above: ABOVE * size,
            below_outline,
            tolerance,
            face: f,
            feet: run,
            ends,
            carried: None,
            leaning: None,
            standing,
        },
        run_pieces,
    ))
}

/// The feet of a run that end a pick, each with the pick.
///
/// # Errors
///
/// Why the run gets no column: it's open, and the part doesn't fall away past one of its ends.
fn ends_at_picks(
    side: &Side<'_>,
    (chain, closed): (&[(EdgeId, bool)], bool),
    walled: &[EdgeId],
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Vec<[EdgeId; 2]>, Left> {
    let Asked {
        body, picked, size, ..
    } = *side.asked;
    let f = side.ground.f;
    // the run's feet that end a picked edge
    let mut at_pick: Vec<[EdgeId; 2]> = Vec::new();
    // an open run: a wall whose foot runs off the face where the part falls away
    // either side of it (the face's next edges convex), not one that ends on it
    if !closed {
        let (Some(&(first, _)), Some(&(last, _))) = (chain.first(), chain.last()) else {
            return Err(Left::Out);
        };
        let mut falls = true;
        for (end, ahead) in [(first, false), (last, true)] {
            let Some(g) = beside(body, f, end, ahead, loops, cx)? else {
                falls = false;
                break;
            };
            // the run's end on a picked edge, the wall past the edge's end
            // (`walled`, above)
            if picked.contains(&g) {
                if walled.contains(&g) {
                    at_pick.push([end, g]);
                    continue;
                }
                falls = false;
                break;
            }
            let mut budget = cx.budget();
            let concave = concave_edge(body, g, size, &mut budget, cx);
            cx.scratch.note_charged(budget.uncounted());
            let mut next_blended = false;
            for w in faces_of(body, g) {
                if w != f && blended(body, w, g, picked, size, cx)? {
                    next_blended = true;
                }
            }
            match concave? {
                Some(false) => {}
                // the run's end on a blended wall (a pocket's next side, its rim
                // picked too): the wall's foot turns onto that side, whose own
                // column takes it on (row PF5612)
                Some(true) if next_blended => {}
                _ => {
                    falls = false;
                    break;
                }
            }
        }
        if !falls {
            return Err(Left::Out);
        }
    }
    Ok(at_pick)
}

/// A run's feet with the face on their left, and the pieces of each ([`piece`]).
type Pieces = (Vec<(EdgeId, bool)>, Vec<Vec<Segment>>);

/// The pieces of the run `chain`.
///
/// # Errors
///
/// Why the run gets no column: a foot can't be read.
fn pieces_of(side: &Side<'_>, there: &Footing, chain: Vec<(EdgeId, bool)>) -> Result<Pieces, Left> {
    let body = side.asked.body;
    let Ground { against, frame, .. } = side.ground;
    let Footing { feet, walls, .. } = there;
    // the run as seen from the outward side with the face on its left
    let chain: Vec<(EdgeId, bool)> = if against {
        chain.iter().rev().map(|&(g, r)| (g, !r)).collect()
    } else {
        chain
    };
    let mut pieces = Vec::with_capacity(chain.len());
    for &(g, reversed) in &chain {
        let Some(at) = feet.iter().position(|&(x, _)| x == g) else {
            break;
        };
        let Some(&wall) = walls.get(at) else {
            break;
        };
        let Some(over) = interval_of(body, g) else {
            break;
        };
        let Some(p) = piece(body, (g, over), reversed, wall, &frame) else {
            break;
        };
        pieces.push(p);
    }
    if pieces.len() != chain.len() {
        return Err(Left::Out);
    }
    Ok((chain, pieces))
}

/// Where the blend of each pick in `at_pick` ends, with what it reaches there put into `spanned`.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
fn ends_of_run(
    side: &Side<'_>,
    (at_pick, of_run): (&[[EdgeId; 2]], &BTreeSet<EdgeId>),
    spanned: &mut Vec<Segment>,
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Ended, InsertError> {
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
    // where each end's blend ends, and as far on as it stops on a front's plane there
    let mut ended = BTreeMap::new();
    for &[end, pick] in at_pick {
        let deep = reach(pick, f, cx)?;
        let at = ((f, natural), [end, pick]);
        let set = (opts, resolution);
        let mut read = if side.asked.front_at(f, end, pick).is_some() {
            Some((Bound::Around, true))
        } else {
            ends_on(body, at, of_run, (deep, size), set, loops, cx)?
        };
        if matches!(read, Some((_, true))) {
            let own = (deep.most(), size, up);
            match stop_plane(body, [end, pick], own, corners, &frame) {
                Some(on) => spanned.extend(on),
                None => read = None,
            }
        }
        ended.insert([end, pick], read);
    }
    Ok(ended)
}

/// The box that holds what a blend can take past the run's ends (`on`), the box the run gets, which is that one or
/// `near_box`, and the lowest pick over `near_box` where the run gets that.
type Boxes = ([Point2; 4], [Point2; 4], Option<f64>);

/// [`Boxes`] of a run whose own box is `near_box`.
///
/// # Errors
///
/// A spent budget or a stop.
fn boxes(
    side: &Side<'_>,
    near_box: [Point2; 4],
    on: &[RunOn],
    cx: &mut Cx<'_>,
) -> Result<Boxes, InsertError> {
    let Asked {
        body,
        picked,
        size,
        tolerance,
        ..
    } = *side.asked;
    let frame = side.ground.frame;
    let Side {
        corners,
        ref on_face,
        ..
    } = *side;
    // the box below holds walls only: a picked edge running through it above the
    // face (a rim over a slot whose floor is this face, a pick on the wall itself
    // far up it) would be given back unblended with it. The lowest height along the
    // outward normal of a picked edge over a region or its outline (t2's 1218zzCB);
    // the face's own picks, at height 0, are not over it
    let off_face = || picked.iter().filter(|q| !on_face.contains(q));
    // a wall that ends a picked edge is taken away to the part's end past it, or
    // the blend, run on past the edge's end, would meet what the box left standing
    // (row PF6593: a size 3.2 refused where 4 built); not where a pick stands over
    // the larger box
    let far_box = run_on(&near_box, corners, on, GROW * size, &frame);
    let [lo, _, hi, _] = far_box;
    let over_far = lowest_pick(body, off_face(), &frame, Over::Box([lo, hi]), tolerance, cx)?;
    let (box_corners, lowest) = if over_far.is_none() {
        (far_box, None)
    } else {
        let [lo, _, hi, _] = near_box;
        let over = Over::Box([lo, hi]);
        let lowest = lowest_pick(body, off_face(), &frame, over, tolerance, cx)?;
        (near_box, lowest)
    };
    Ok((far_box, box_corners, lowest))
}

/// The region the walls of a run stand on, within its box.
///
/// # Errors
///
/// Why the run gets no column: that region can't be made.
fn region_of_run(
    side: &Side<'_>,
    (chain, closed): (&[(EdgeId, bool)], bool),
    pieces: Vec<Segment>,
    (box_corners, rect): ([Point2; 4], &[Segment]),
) -> Result<Region2, Left> {
    let Asked {
        body, resolution, ..
    } = *side.asked;
    let frame = side.ground.frame;
    // the wall's side: right of the run as the face's loops run it (the face on
    // their left seen from its outward side): within a closed run turning
    // clockwise (a boss), outside one turning counter-clockwise (a pocket's sides
    // round the face), past an open one (a step)
    let (outer, holes) = if closed {
        let Some(turn) = turning(body, chain, &frame) else {
            return Err(Left::Out);
        };
        if turn < 0.0 {
            (pieces, Vec::new())
        } else {
            (rect.to_vec(), vec![pieces])
        }
    } else {
        let Some(region) = beyond_open_run(&pieces, &box_corners, resolution) else {
            return Err(Left::Out);
        };
        region
    };
    Ok((outer, holes))
}

/// The walls of a run that end a pick, each with what bounds the blend there (`ended`).
///
/// # Errors
///
/// Why the run gets no column: the wall at an end can't be read; [`Left::NoRoute`] where it isn't known what bounds
/// the blend there.
fn end_walls(
    side: &Side<'_>,
    there: &Footing,
    (chain, each_foot): (&[(EdgeId, bool)], &[Vec<Segment>]),
    (at_pick, mut ended): (&[[EdgeId; 2]], Ended),
    [box_corners, far_box]: [[Point2; 4]; 2],
) -> Result<Vec<EndWall>, Left> {
    let Asked {
        body, resolution, ..
    } = *side.asked;
    let frame = side.ground.frame;
    let Footing { feet, walls, .. } = there;
    let mut ends = Vec::new();
    for (&(g, _), foot) in chain.iter().zip(each_foot) {
        for &[end, pick] in at_pick.iter().filter(|[end, _]| *end == g) {
            // one foot carried on straight each way: no hole
            let within = |corners| beyond_open_run(foot, corners, resolution).map(|(o, _)| o);
            let Some(o) = within(&box_corners) else {
                continue;
            };
            let past = if box_corners == far_box {
                None
            } else {
                let Some(past) = within(&far_box) else {
                    continue;
                };
                Some(past)
            };
            let Some(wall) = EndWall::new(body, [end, pick], (o, past)) else {
                continue;
            };
            let mut ran = Some(0.0);
            let mut on_plane = false;
            let read = ended.remove(&[end, pick]).flatten();
            let stands = match read.map(|(end, _)| end) {
                Some(Bound::Across {
                    feet: by,
                    whole,
                    until,
                    past,
                }) => {
                    ran = past;
                    // the last foot no farther than it bounds the opening
                    let cut = until.zip(by.last().copied());
                    let part = |g: EdgeId, reversed: bool, foot: &[Segment]| {
                        let Some((over, _)) = cut.filter(|&(_, last)| last == g) else {
                            return Some(foot.to_vec());
                        };
                        let at = feet.iter().position(|&(x, _)| x == g)?;
                        piece(body, (g, over), reversed, *walls.get(at)?, &frame)
                    };
                    let by: Option<Vec<Vec<Segment>>> = chain
                        .iter()
                        .zip(each_foot)
                        .filter(|((g, _), _)| by.contains(g))
                        .map(|(&(g, reversed), foot)| part(g, reversed, foot))
                        .collect();
                    by.and_then(|by| beyond_open_run(&by.concat(), &far_box, resolution))
                        .map(|region| Some((region, whole)))
                }
                Some(Bound::Around) => {
                    on_plane = true;
                    Some(None)
                }
                None => None,
            };
            // where the blend ends is not known, or not made: no route, not one that
            // gives all of it back
            let Some(run) = stands else {
                return Err(Left::NoRoute);
            };
            ends.push(EndWall {
                run,
                ran,
                on_plane,
                front: side.asked.front_at(side.ground.f, end, pick),
                ..wall
            });
        }
    }
    if ends.len() != at_pick.len() {
        return Err(Left::Out);
    }
    Ok(ends)
}

/// The box taken away below a run, of the outline `rect`. `lowest`: the lowest pick over `near_box`.
///
/// # Errors
///
/// Why the run gets no column: a pick that can't be blended first stands over the box, near the face.
fn box_below(
    side: &Side<'_>,
    closed: bool,
    (near_box, lowest): ([Point2; 4], Option<f64>),
    (rect, outer): (Vec<Segment>, &[Segment]),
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
        below, ref on_face, ..
    } = *side;
    let off_face = || picked.iter().filter(|q| !on_face.contains(q));
    // the box below: the run's whole box where no pick stands over it; else, where
    // the lowest pick over it stands more than its band (a size) and a size to
    // spare above the face, that box up to there (a wall carrying a pick of its
    // own far up it, row PF5612, t2's 1218zzCB: the wall's material above stays
    // in the part, its pick blended there); else an open run's region past it, where
    // no pick stands over that (a pocket's rim chamfered all round, its floor the
    // wall: the other sides' rims stand over the face's side of the run, row
    // PF5612); else the whole box where every pick over it stands clear of the
    // face, blended first as the part is drawn (a low step's top edge, row
    // PF6819); a closed run's is otherwise not planned
    let (below_outline, below, standing) = if let Some(lowest) = lowest {
        if lowest - 2.0 * size > tolerance {
            (rect, below.min(lowest - 2.0 * size), Vec::new())
        } else if !closed
            && lowest_pick(
                body,
                off_face(),
                &frame,
                Over::Outline(outer),
                tolerance,
                cx,
            )?
            .is_none()
        {
            (outer.to_vec(), below, Vec::new())
        } else if let Some(on) = all_standing(
            body,
            ([clear, held], groups),
            on_face,
            &frame,
            Over::Box([near_box[0], near_box[2]]),
            tolerance,
            cx,
        )? {
            (rect, below, on)
        } else {
            return Err(Left::Out);
        }
    } else {
        (rect, below, Vec::new())
    };
    Ok((below_outline, below, standing))
}
