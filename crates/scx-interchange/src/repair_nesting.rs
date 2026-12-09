// Written for solidcorex. Apache-2.0.
//! Step 7 of [`super::repair`]: each closed shell turned by where it lies ([`by_nesting`]), and
//! where a point lies against a closed shell, read by a ray over a grid of its facets
//! ([`reading_over`]) or by the solid angle of every facet ([`winding`]).
//!
//! The pin's `faceted_exchange::repair` (`by_nesting`, `ShellTree`, `Holding`, `Round`,
//! `Views`, `reading_over`, `FacetGrid`, `ray_reading_over`, `in_facet`, #26415 and its
//! follow-ups #26934, #26939, #26943, #26944), ported whole. Deviations: corners are
//! [`Point3`]s; cancel is asked of the caller's `stop`, as the module's other steps do; the refusal is [`RepairRefusal`]. The pin's
//! exact turn and side (`orient_xy`, `exact_turn`, `side_of_plane` and its whole-number
//! fallback `repair_exact.rs`) are [`orient2d`] and [`orient3d`], exact for every finite input,
//! so a side is never undecided here; the pin's `None` for a coordinate too small for its
//! expansions does not arise ([`Reading::Unknown`] is left for a corner the mesh lacks and for
//! a ray that grazes, which the solid angle then reads). No recursion.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap};

use super::{MOST_FILL_WORK, Tri, cross, dot, pieces, runs_forward, sorted_tri, sub, unit};
use crate::difference;
use crate::error::RepairRefusal;
use scx_num::fmath as det;
use scx_num::predicates::{orient2d, orient3d};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

type V3 = Point3;
/// Bounds as coordinate arrays, low and high.
type Bounds = ([f64; 3], [f64; 3]);

/// Each closed edge-connected shell of `tris` turned by where it lies and how it was given
/// (`given`: the facets as given, over the same corners): a shell inside no other looks out of
/// its material; a shell inside others given looking out stays so, as a solid given inside
/// another (material over material) stays a solid; any other is a cavity in material and a
/// solid in space (below). The way a shell was given is the way most of its given facets run:
/// each counts once, against the shell's facet over the same corners, or, where the passes
/// split it, against its pieces (`splits`: each split as made, the facet and a piece of it, as
/// [`super::split_at_corners`] and [`super::remove_slivers`] record them), so a facet split at
/// T-junctions, on any of its sides, still counts, and copies given both ways cancel. A nested
/// shell given looking in, with no given facet left to count, or with a tie, is turned by
/// where it lies: the winding of the shells round it (each looking out counts one, each
/// looking in minus one; each placed before it, by the shell right round it or, where two
/// round it have one size, by all of them) above 0 is material, where it looks in; 0 or less
/// is space (a void included), where it looks out. Where its place cannot be told (a probe
/// that decides nothing, or shells round each other on one surface), it keeps the way it was
/// given. Whether one shell lies inside another is its [`winding`] number at a point of the
/// first.
///
/// A shell can lie inside another only within its bounds, so the shells that could hold one
/// are found in a tree of bounds over all ([`ShellTree`]), by the shell's own bounds; only
/// those are weighed. Every candidate weighed and every facet a winding number reads is
/// charged to the work, polled for `stop`, and held to [`MOST_FILL_WORK`]: past it the
/// repair refuses ([`RepairRefusal::Limit`]) rather than return shells it did not turn. Gives
/// the work it charged.
///
/// The pin's `by_nesting`; its closures over the shells' state are kept as closures here, so
/// the pin's order of every read and charge is the same.
pub(super) fn by_nesting(
    points: &[V3],
    tris: &mut [Tri],
    given: &[Tri],
    splits: &[(Tri, Tri)],
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<u64, RepairRefusal> {
    by_nesting_in(points, tris, given, splits, &mut Views::default(), stop)
}

/// [`by_nesting`] with the grids it reads by (a test reads which probe stages decided).
pub(super) fn by_nesting_in(
    points: &[V3],
    tris: &mut [Tri],
    given: &[Tri],
    splits: &[(Tri, Tri)],
    grids: &mut Views,
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<u64, RepairRefusal> {
    let turned = difference::orient(points, tris).map_err(|_| RepairRefusal::Invalid)?;
    tris.copy_from_slice(&turned);
    let piece = pieces(tris);
    let mut shells: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, of) in piece.iter().enumerate() {
        shells.entry(*of).or_default().push(i);
    }
    // Turning and grouping the facets is not charged: a cancel asked for meanwhile is seen here,
    // before a mesh of one shell returns as done.
    stop()?;
    if shells.len() < 2 {
        return Ok(0);
    }
    let shell_tris: Vec<(usize, Vec<Tri>)> = shells
        .iter()
        .map(|(k, m)| (*k, m.iter().filter_map(|i| tris.get(*i).copied()).collect()))
        .collect();
    let mut work = 0u64;
    // Each shell's bounds; every facet read is charged to the work, and so polled.
    let mut bounds: Vec<Bounds> = Vec::new();
    for (_, mine) in &shell_tris {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for t in mine {
            charge(&mut work, 1, stop)?;
            for p in t.iter().filter_map(|i| points.get(*i as usize)) {
                for ((l, h), v) in lo.iter_mut().zip(hi.iter_mut()).zip(p.to_array()) {
                    *l = l.min(v);
                    *h = h.max(v);
                }
            }
        }
        bounds.push((lo, hi));
    }
    let given_votes = votes(&shell_tris, given, splits, &mut work, stop)?;
    // Every shell given looking out, as `orient` has turned it: none is turned, wherever it
    // lies, so there is nothing to search for.
    if given_votes.iter().all(|v| *v > 0) {
        // A cancel asked for while the votes were counted (too little work to poll) is seen
        // before the mesh returns.
        stop()?;
        return Ok(work);
    }
    // Each shell's facets in the order its probes take them (#26939): by their corners' places,
    // each facet's corners sorted, so neither the order the facets come in nor where each
    // facet starts changes which probe decides. For shells that do not cross, any probe that
    // decides gives the same answer, so this changes no result; for crossing shells (a
    // self-intersecting mesh) it makes the answer the same whatever the facet order. Made for a
    // shell the first time it is probed, and kept: most shells (given looking out) never are.
    // Each facet keyed, and each one sorted, is charged to the work, and so polled.
    // (Kept in [`Views::order`], which every reading already carries.)
    let probes_of = |me: usize,
                     order: &mut HashMap<usize, Vec<Tri>>,
                     work: &mut u64|
     -> Result<(), RepairRefusal> {
        if order.contains_key(&me) {
            return Ok(());
        }
        let Some((_, mine)) = shell_tris.get(me) else {
            return Ok(());
        };
        let mut keyed: Vec<([V3; 3], Tri)> = Vec::new();
        for t in mine {
            charge(work, 1, stop)?;
            keyed.push((corners_in_order(points, *t), *t));
        }
        keyed.sort_by(|(a, _), (b, _)| cmp_corners(a, b));
        charge(work, keyed.len() as u64, stop)?;
        order.insert(me, keyed.into_iter().map(|(_, t)| t).collect());
        Ok(())
    };
    let tree = ShellTree::new(&bounds, &mut work, stop)?;
    let mut flip: BTreeSet<usize> = BTreeSet::new();
    // Grids of each shell's facets seen along the axes, made the first time a point is read
    // against the shell ([`Views`]). A point is read over the corners as given, every side
    // decided exactly.
    // Whether shell `me` lies inside shell `other` (which holds its bounds): as a probe of it
    // reads, or `None` where no probe could tell.
    let lies_inside = |me: usize,
                       other: usize,
                       grids: &mut Views,
                       work: &mut u64|
     -> Result<Option<bool>, RepairRefusal> {
        // `mine` in the probes' order picks the probes; every reading of a shell takes its
        // facets as `shell_tris` holds them, since the grids kept for it index those.
        probes_of(me, &mut grids.order, work)?;
        // Taken out while the probe reads (it borrows the grids), and put back.
        let Some(mine) = grids.order.remove(&me) else {
            return Ok(None);
        };
        let read = match (shell_tris.get(me), bounds.get(me), shell_tris.get(other)) {
            (Some((_, my_own)), Some(my_bounds), Some((_, theirs))) => probe(
                points, &mine, my_own, *my_bounds, me, theirs, other, grids, work, stop,
            ),
            _ => Ok(None),
        };
        grids.order.insert(me, mine);
        read
    };
    // How large a shell's bounds are (their three extents summed): a shell inside another has
    // bounds within the other's, so no larger.
    let size = |i: usize| bounds.get(i).map_or(0.0, |(l, h)| extent(l, h));
    // The shells that hold the bounds of shell `me`, smallest first ([`Round`]).
    let round = |me: usize| Round {
        holding: Holding::new(bounds.get(me).copied().unwrap_or(([0.0; 3], [0.0; 3]))),
        given: 0,
        last: None,
        listed: None,
        dense: false,
    };
    // The shells a ray from a corner of shell `me` meets, whose bounds hold its, after
    // `last`, smallest first; `None` where more than [`Views::FEW`] facets lie by the ray
    // along every axis. A shell `me` lies inside holds that corner, so the ray leaves it
    // through a facet over the corner: one whose shadow's bounds hold the corner's, with a
    // corner no lower. So a shell with no such facet holds no corner of `me`, and is passed
    // over, however its bounds lie (a ring round `me`, its hole holding `me`, holds `me`'s
    // bounds and not `me`).
    let crossed = |me: usize,
                   last: Option<(u64, usize)>,
                   grids: &mut Views,
                   work: &mut u64|
     -> Result<Option<Vec<usize>>, RepairRefusal> {
        let (Some(corner), Some((lo, hi))) = (
            shell_tris
                .get(me)
                .and_then(|(_, mine)| mine.first())
                .and_then(|t| points.get(t[0] as usize))
                .copied(),
            bounds.get(me).copied(),
        ) else {
            return Ok(None);
        };
        if grids.all.is_none() {
            let mut facets = Vec::new();
            let mut owners = Vec::new();
            for (shell, (_, mine)) in shell_tris.iter().enumerate() {
                for t in mine {
                    charge(work, 1, stop)?;
                    facets.push(*t);
                    owners.push(shell);
                }
            }
            grids.all = Some((facets, owners));
        }
        // The ray runs up the first axis (z, then x, then y) along which at most
        // [`Views::FEW`] facets lie by it, as [`reading_over`] chooses for one shell: shells
        // laid across z (rings round x) put the shadows of many over a ray up z, and few over
        // one along their own axis (#26934). Each axis's grid is made the first time it is
        // asked. Turning the axes keeps every facet's shadow and which side of it a point lies
        // on, so a shell round the corner has a facet over it along every axis.
        let mut chosen: Option<(Vec<usize>, usize)> = None;
        for axis in 0..3usize {
            grids.turn_for(points, axis, work, stop)?;
            let corners = Views::along(&grids.turned, points, axis);
            let Some(slot) = grids.all_grids.get_mut(axis) else {
                continue;
            };
            if slot.is_none() {
                let Some((facets, _)) = grids.all.as_ref() else {
                    return Ok(None);
                };
                *slot = Some(FacetGrid::new(corners, facets, work, stop)?);
            }
            let Some(grid) = slot.as_ref() else {
                continue;
            };
            let at = Views::turn(corner, axis);
            if let Some(near) = grid.near(Point2::new(at.x, at.y), Views::FEW, work, stop)? {
                chosen = Some((near, axis));
                break;
            }
        }
        let Some((near, axis)) = chosen else {
            return Ok(None);
        };
        let corners = Views::along(&grids.turned, points, axis);
        let up = Views::turn(corner, axis).z;
        let Some((facets, owners)) = grids.all.as_ref() else {
            return Ok(None);
        };
        let mut found: BTreeSet<(u64, usize)> = BTreeSet::new();
        for i in near {
            charge(work, 1, stop)?;
            let (Some(t), Some(shell)) = (facets.get(i), owners.get(i)) else {
                continue;
            };
            let over = t
                .iter()
                .filter_map(|c| corners.get(*c as usize))
                .any(|q| q.z >= up);
            let holds = bounds.get(*shell).is_some_and(|(l, h)| {
                l.iter().zip(&lo).all(|(a, b)| a <= b) && h.iter().zip(&hi).all(|(a, b)| b <= a)
            });
            let key = (Holding::key(size(*shell)), *shell);
            if *shell != me && over && holds && last.is_none_or(|l| key > l) {
                found.insert(key);
            }
        }
        Ok(Some(found.into_iter().map(|(_, shell)| shell).collect()))
    };
    // The next shell round `me` in the search `r`.
    let next_round = |me: usize,
                      r: &mut Round,
                      grids: &mut Views,
                      work: &mut u64|
     -> Result<Option<usize>, RepairRefusal> {
        if r.listed.is_none() && !r.dense && r.given >= Round::MANY {
            match crossed(me, r.last, grids, work)? {
                Some(listed) => r.listed = Some(listed.into_iter()),
                None => r.dense = true,
            }
        }
        if let Some(listed) = r.listed.as_mut() {
            return Ok(listed.next());
        }
        let next = r.holding.next(&tree, work, stop)?;
        if let Some(shell) = next {
            r.given = r.given.saturating_add(1);
            r.last = Some((Holding::key(size(shell)), shell));
        }
        Ok(next)
    };
    // The shells `me` lies inside, each shell round it read. `None` where one could not be
    // told.
    let count_round = |me: usize,
                       grids: &mut Views,
                       work: &mut u64|
     -> Result<Option<Vec<usize>>, RepairRefusal> {
        let mut holders = Vec::new();
        let mut holding = round(me);
        while let Some(other) = next_round(me, &mut holding, grids, work)? {
            charge(work, 1, stop)?;
            if other == me {
                continue;
            }
            match lies_inside(me, other, grids, work)? {
                Some(true) => holders.push(other),
                Some(false) => {}
                None => return Ok(None),
            }
        }
        Ok(Some(holders))
    };
    // The shell `me` lies right inside, if it is told: the smallest shell round it that it lies
    // inside, larger than it, with no other as large round it (two shells of one size, one
    // inside the other, are not told apart by size). Every shell round that one is round `me`
    // too, and every shell round `me` but that one is round that one too (shells that do not
    // cross are nested; one inside that one, round `me`, would be smaller, and read first), so
    // `me` lies inside one shell more than it. Otherwise the shells it lies inside, each read.
    let parent = |me: usize, grids: &mut Views, work: &mut u64| -> Result<Link, RepairRefusal> {
        let mut found: Option<usize> = None;
        let mut holding = round(me);
        while let Some(other) = next_round(me, &mut holding, grids, work)? {
            charge(work, 1, stop)?;
            if other == me {
                continue;
            }
            if let Some(p) = found {
                if size(other) <= size(p) {
                    return Ok(Err(count_round(me, grids, work)?));
                }
                return Ok(Ok(p));
            }
            match lies_inside(me, other, grids, work)? {
                Some(true) if size(other) > size(me) => found = Some(other),
                Some(true) => return Ok(Err(count_round(me, grids, work)?)),
                Some(false) => {}
                None => return Ok(Err(None)),
            }
        }
        Ok(match found {
            Some(p) => Ok(p),
            None => Err(Some(Vec::new())),
        })
    };
    // Where each shell looked at lies, and its way: the winding number of the shells round it
    // (each looking out counts one, each looking in minus one; `None` where it could not be
    // told), and whether it looks out.
    let mut placed: HashMap<usize, (Option<i64>, bool)> = HashMap::new();
    // What `parent` gave for each shell asked.
    let mut links: HashMap<usize, Link> = HashMap::new();
    // The way of shell `at` lying where the shells round it wind `wind`. Given looking out
    // (most of its facets): out wherever it lies, as a solid may lie inside another. Else, in
    // material (a winding above 0) it is a cavity, and in space (0 or less: outside all, or in
    // a void) a solid, whichever way most of its facets were given; where that could not be
    // told, the way it was given (looking in, or tied, out).
    let looks_out = |at: usize, wind: Option<i64>| {
        let votes = given_votes.get(at).copied().unwrap_or(0).signum();
        if votes > 0 {
            return true;
        }
        wind.map_or(votes != -1, |w| w <= 0)
    };
    for (me, (k, _)) in shell_tris.iter().enumerate() {
        // Given looking out: it stays so wherever it lies, so where it lies is not looked for
        // (it is still in the tree, as a shell that may hold others).
        if given_votes.get(me).is_some_and(|v| *v > 0) {
            continue;
        }
        // A shell is placed from the shells round it: the one it lies right inside, placed
        // first, adds its own way to the winding there; where no single shell lies right round
        // it (two of one size), every shell round it is placed first and their ways summed. So
        // every shell round one is placed before it, whatever order the shells come in. The
        // shells still to place are kept on a stack, not by recursion. A shell met again while
        // it waits (shells round each other: on one surface) cannot be placed: where it lies
        // is not told, and it keeps the way it was given.
        let mut pending = vec![me];
        let mut waiting: BTreeSet<usize> = BTreeSet::from([me]);
        while let Some(&at) = pending.last() {
            if placed.contains_key(&at) {
                pending.pop();
                waiting.remove(&at);
                continue;
            }
            if let std::collections::hash_map::Entry::Vacant(slot) = links.entry(at) {
                slot.insert(parent(at, grids, &mut work)?);
            }
            let mut next = None;
            let wind = match links.get(&at) {
                Some(Ok(p)) => match placed.get(p) {
                    Some((wind, out)) => wind.map(|w| w.saturating_add(if *out { 1 } else { -1 })),
                    None if waiting.contains(p) => None,
                    None => {
                        next = Some(*p);
                        None
                    }
                },
                Some(Err(Some(holders))) => {
                    let mut sum = Some(0i64);
                    for h in holders {
                        // given looking out, it looks out wherever it lies: its way is known
                        if given_votes.get(*h).is_some_and(|v| *v > 0) {
                            sum = sum.map(|w| w.saturating_add(1));
                            continue;
                        }
                        match placed.get(h) {
                            // a holder whose place could not be told keeps the way it was
                            // given, which says nothing of where this one lies (two shells
                            // on one surface, each round the other)
                            Some((None, _)) => sum = None,
                            Some((_, out)) => {
                                sum = sum.map(|w| w.saturating_add(if *out { 1 } else { -1 }));
                            }
                            None if waiting.contains(h) => sum = None,
                            None => {
                                next = Some(*h);
                                break;
                            }
                        }
                    }
                    sum
                }
                Some(Err(None)) | None => None,
            };
            if let Some(h) = next {
                pending.push(h);
                waiting.insert(h);
                continue;
            }
            placed.insert(at, (wind, looks_out(at, wind)));
            pending.pop();
            waiting.remove(&at);
        }
        let out = placed.get(&me).is_none_or(|(_, out)| *out);
        if !out {
            flip.insert(*k);
        }
    }
    for (t, of) in tris.iter_mut().zip(&piece) {
        charge(&mut work, 1, stop)?;
        if flip.contains(of) {
            let [a, b, c] = *t;
            *t = [a, c, b];
        }
    }
    // A cancel asked for after the last poll is seen before the turned mesh is returned.
    stop()?;
    Ok(work)
}

/// What [`by_nesting`]'s search gives for a shell: the shell it lies right inside, or else the
/// shells round it, each read (`None` where one could not be told).
type Link = Result<usize, Option<Vec<usize>>>;

/// The middle of `l` and `h` along `axis` (0 past their length).
fn mid<const N: usize>(l: &[f64; N], h: &[f64; N], axis: usize) -> f64 {
    match (l.get(axis), h.get(axis)) {
        (Some(l), Some(h)) => (l + h) * 0.5,
        _ => 0.0,
    }
}

/// Bounds `lo`..`hi` widened to hold `l`..`h`.
fn widen<const N: usize>(lo: &mut [f64; N], hi: &mut [f64; N], l: &[f64; N], h: &[f64; N]) {
    for (((lo, hi), l), h) in lo.iter_mut().zip(hi.iter_mut()).zip(l).zip(h) {
        *lo = lo.min(*l);
        *hi = hi.max(*h);
    }
}

/// How far `hi` lies past `lo` along each axis.
fn apart<const N: usize>(lo: &[f64; N], hi: &[f64; N]) -> [f64; N] {
    let mut out = [0.0; N];
    for ((o, l), h) in out.iter_mut().zip(lo).zip(hi) {
        *o = h - l;
    }
    out
}

/// The sum of a box's three extents.
fn extent(lo: &[f64; 3], hi: &[f64; 3]) -> f64 {
    lo.iter().zip(hi).map(|(l, h)| h - l).sum::<f64>()
}

/// Each shell's vote on the way it was given: every given facet counts once, + where it runs
/// as the shell runs now (outward after `orient`) over it, - where it runs against it. What
/// lies over a given facet is the facet itself or, where the passes split it, its pieces:
/// `splits` holds each split as it was made, the facet split and a piece it gave, both running
/// the same way round, so a piece is known by the facet it came from, not by where it lies (a
/// facet of the shell that only lies over it, or touches its edge, is none of its pieces). A
/// facet's pieces, and theirs where they were split again, vote together and only when they
/// agree; a facet with nothing left has no vote. Part of the pin's `by_nesting`.
fn votes(
    shell_tris: &[(usize, Vec<Tri>)],
    given: &[Tri],
    splits: &[(Tri, Tri)],
    work: &mut u64,
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<Vec<i64>, RepairRefusal> {
    let mut present: HashMap<Tri, (usize, bool)> = HashMap::new();
    for (me, (_, mine)) in shell_tris.iter().enumerate() {
        for t in mine {
            charge(work, 1, stop)?;
            present.insert(sorted_tri(*t), (me, runs_forward(*t)));
        }
    }
    let mut split_into: HashMap<Tri, Vec<(Tri, Tri)>> = HashMap::new();
    for (whole, piece) in splits {
        charge(work, 1, stop)?;
        split_into
            .entry(sorted_tri(*whole))
            .or_default()
            .push((*whole, *piece));
    }
    // Copies of one facet given (the same corners) are followed once: each counts +1 where it
    // runs as the first of them, -1 where it runs against it, and the sum weighs the vote the
    // first one gets (so copies given opposite ways stop, and a majority counts as many).
    let mut copies: HashMap<Tri, (Tri, i64)> = HashMap::new();
    for g in given {
        charge(work, 1, stop)?;
        let (first, count) = copies.entry(sorted_tri(*g)).or_insert((*g, 0));
        *count += if runs_forward(*first) == runs_forward(*g) {
            1
        } else {
            -1
        };
    }
    let mut given_votes = vec![0i64; shell_tris.len()];
    for (g, count) in copies.values() {
        if *count == 0 {
            continue;
        }
        // The facet, then its pieces, each turned to run round the way `g` runs.
        let mut ways: Vec<(usize, bool)> = Vec::new();
        let mut todo = vec![*g];
        // Each facet met, and the way round it was met: one met both ways (two pieces moved
        // onto it opposite ways round) is followed, and counted, both ways, so they disagree.
        let mut seen: BTreeSet<(Tri, bool)> = BTreeSet::new();
        while let Some(t) = todo.pop() {
            charge(work, 1, stop)?;
            let key = sorted_tri(t);
            if !seen.insert((key, runs_forward(t))) {
                continue;
            }
            // A facet the passes split or moved is gone: a facet over its corners now is a new
            // one (a hole's fill may lay one, either way round), and does not take its vote;
            // the facet votes through its pieces alone.
            if !split_into.contains_key(&key) {
                if let Some((me, forward)) = present.get(&key) {
                    ways.push((*me, *forward == runs_forward(t)));
                }
                continue;
            }
            for (whole, piece) in split_into.get(&key).into_iter().flatten() {
                charge(work, 1, stop)?;
                let [p, q, r] = *piece;
                todo.push(if runs_forward(*whole) == runs_forward(t) {
                    *piece
                } else {
                    [p, r, q]
                });
            }
        }
        let Some(first) = ways.first().copied() else {
            continue;
        };
        if ways.iter().all(|w| *w == first)
            && let Some(slot) = given_votes.get_mut(first.0)
        {
            *slot = slot.saturating_add(if first.1 {
                *count
            } else {
                count.saturating_neg()
            });
        }
    }
    Ok(given_votes)
}

/// Whether shell `me` (its facets `mine` in the probes' order, `my_own` as the grids index
/// them, its bounds `my_bounds`) lies inside shell `other` (its facets `theirs`): as a probe of
/// it reads, or `None` where no probe could tell. Part of the pin's `by_nesting`
/// (`lies_inside`).
///
/// A facet centre of this shell, weighed where it is: a point of a shell that lies apart from
/// the other is inside it or not, however thin the gap. Where the shells touch or share a
/// plane (a bore's caps in the outer caps' planes), a centre may lie on a facet of the other,
/// where the reading is [`Reading::On`]: that facet says nothing, and the next is tried. A
/// centre is used only where it lies on its own facet exactly: one that rounding put a hair off
/// it might lie a hair past a facet of the other, and read the wrong side of it. Next, this
/// shell's corners are read, exactly where they are: a corner that lies on the other shell
/// (where two shells touch) says nothing. Only when every centre and corner is such is one
/// centre nudged a hair into this shell's own material (it faces out after `orient`), a
/// millionth of the facet's size but no more than a thousandth of the shell's thinnest extent,
/// and it is used only where this shell's own winding number says it did land in that
/// material (a concave shell may be thinner there than its bounds): a point of its material
/// lies on the same side of the other shell as all of it, as the two do not cross. A shell all
/// of whose probes go unread (two shells on one surface) cannot be placed.
#[allow(clippy::too_many_arguments)]
fn probe(
    points: &[V3],
    mine: &[Tri],
    my_own: &[Tri],
    my_bounds: Bounds,
    me: usize,
    theirs: &[Tri],
    other: usize,
    grids: &mut Views,
    work: &mut u64,
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<Option<bool>, RepairRefusal> {
    let decides = |reading: Reading| match reading {
        Reading::Number(w) if (w - 0.5).abs() > 0.25 => Some(w > 0.5),
        _ => None,
    };
    for stage in 0..3u8 {
        if stage == 1 {
            let mut seen: BTreeSet<u32> = BTreeSet::new();
            // each facet's corners in their sorted order, as the facets are
            let in_order = mine.iter().flat_map(|t| {
                let mut c = *t;
                c.sort_by(|i, j| {
                    cmp_point(
                        &points.get(*i as usize).copied().unwrap_or_default(),
                        &points.get(*j as usize).copied().unwrap_or_default(),
                    )
                });
                c
            });
            for corner in in_order {
                charge(work, 1, stop)?;
                if !seen.insert(corner) {
                    continue;
                }
                let Some(at) = points.get(corner as usize).copied() else {
                    continue;
                };
                let reading = reading_over(points, theirs, at, other, grids, work, stop)?;
                if let Some(inside) = decides(reading) {
                    #[cfg(test)]
                    grids.decided_by.push(stage);
                    return Ok(Some(inside));
                }
            }
            continue;
        }
        let nudge = if stage == 0 { 0.0 } else { 1e-6 };
        // A hair: a millionth of the facet's size, and no more than a thousandth of this
        // shell's thinnest extent, so the point stays in its material (the pin's constants).
        let thinnest = my_bounds
            .1
            .iter()
            .zip(&my_bounds.0)
            .map(|(h, l)| h - l)
            .fold(f64::INFINITY, f64::min);
        for t in mine {
            let [Some(a), Some(b), Some(c)] = t.map(|i| points.get(i as usize)) else {
                continue;
            };
            let n = cross(sub(*b, *a), sub(*c, *a));
            let area2 = dot(n, n).sqrt();
            let Some(n) = unit(n) else {
                continue;
            };
            let step = (nudge * area2.sqrt()).min(1e-3 * thinnest);
            // the centre summed over the corners in their sorted order, so it is the same
            // point wherever the facet starts
            let [p, q, r] = corners_in_order(points, *t);
            let at = V3::new(
                (p.x + q.x + r.x) / 3.0 - step * n.x,
                (p.y + q.y + r.y) / 3.0 - step * n.y,
                (p.z + q.z + r.z) / 3.0 - step * n.z,
            );
            if nudge == 0.0 {
                charge(work, 1, stop)?;
                // In the corners as given, as the reading below weighs it first, and on the
                // facet itself: rounding may put a centre of a long, thin facet beside it in
                // its plane, where it may lie past a facet of the other shell.
                if side_of_plane(points, *t, at) != Some(0)
                    || in_facet(points, *t, at) != Some(true)
                {
                    continue;
                }
            } else {
                match reading_over(points, my_own, at, me, grids, work, stop)? {
                    Reading::Number(own) if own > 0.75 => {}
                    _ => continue,
                }
            }
            let reading = reading_over(points, theirs, at, other, grids, work, stop)?;
            if let Some(inside) = decides(reading) {
                #[cfg(test)]
                grids.decided_by.push(stage);
                return Ok(Some(inside));
            }
        }
    }
    Ok(None)
}

/// `n` more units of work for [`by_nesting`]: past [`MOST_FILL_WORK`] the repair refuses, and
/// every [`WINDING_POLL`] units it asks `stop`.
pub(super) fn charge(
    work: &mut u64,
    n: u64,
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<(), RepairRefusal> {
    let before = *work;
    *work = work.saturating_add(n);
    if *work > MOST_FILL_WORK {
        return Err(RepairRefusal::Limit);
    }
    if before / WINDING_POLL != *work / WINDING_POLL {
        stop()?;
    }
    Ok(())
}

/// A tree of bounds over a mesh's shells, for [`by_nesting`]: the shells are halved, again
/// and again, along the longest spread of their centres, and each node keeps the bounds of all
/// the shells under it, down to leaves of a few shells. The shells whose bounds hold given
/// bounds are found by going down only into the nodes whose bounds hold them, so shells that
/// cannot hold them, of any shape, size or place, are passed over a node at a time.
pub(super) struct ShellTree {
    nodes: Vec<ShellNode>,
    bounds: Vec<Bounds>,
}

/// A node of a [`ShellTree`] or [`FacetGrid`] still to make: its members, and the slot of its
/// parent to fill.
type TreeTask = (Vec<usize>, Option<(usize, bool)>);

/// One node of a [`ShellTree`]: the bounds of the shells under it, and either those shells (a
/// leaf) or its two halves (indices into the nodes).
struct ShellNode {
    lo: [f64; 3],
    hi: [f64; 3],
    /// The size of the smallest shell under it (its bounds' three extents summed).
    least: f64,
    leaf: Vec<usize>,
    halves: Option<(usize, usize)>,
}

/// Points a parent's half at the node made at `me`.
fn link_half(halves: Option<&mut (usize, usize)>, first: bool, me: usize) {
    if let Some(pair) = halves {
        if first {
            pair.0 = me;
        } else {
            pair.1 = me;
        }
    }
}

impl ShellTree {
    /// Most shells in a leaf.
    const LEAF: usize = 8;

    /// The tree over `bounds`; each shell is charged to `work` at each depth it is sorted at.
    pub(super) fn new(
        bounds: &[Bounds],
        work: &mut u64,
        stop: &dyn Fn() -> Result<(), RepairRefusal>,
    ) -> Result<Self, RepairRefusal> {
        let centre = |i: usize, axis: usize| bounds.get(i).map_or(0.0, |(l, h)| mid(l, h, axis));
        let size = |i: usize| bounds.get(i).map_or(0.0, |(l, h)| extent(l, h));
        let mut nodes: Vec<ShellNode> = Vec::new();
        let mut todo: Vec<TreeTask> = vec![((0..bounds.len()).collect(), None)];
        while let Some((mut shells, parent)) = todo.pop() {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            let mut c_lo = [f64::INFINITY; 3];
            let mut c_hi = [f64::NEG_INFINITY; 3];
            let mut least = f64::INFINITY;
            for i in &shells {
                charge(work, 1, stop)?;
                let Some((l, h)) = bounds.get(*i) else {
                    continue;
                };
                least = least.min(extent(l, h));
                let c = [0, 1, 2].map(|axis| mid(l, h, axis));
                widen(&mut lo, &mut hi, l, h);
                widen(&mut c_lo, &mut c_hi, &c, &c);
            }
            let me = nodes.len();
            if let Some((up, first)) = parent {
                link_half(nodes.get_mut(up).and_then(|n| n.halves.as_mut()), first, me);
            }
            // The longest spread of the centres; shells all at one centre (nested round it) are
            // halved by size instead, so the small ones' half does not hold a larger one, and
            // shells of one size at one centre stay one leaf.
            let spread = apart(&c_lo, &c_hi);
            let axis = (0..3usize).fold(0, |best, a| {
                if spread.get(a) > spread.get(best) {
                    a
                } else {
                    best
                }
            });
            let by_centre = spread.get(axis).is_some_and(|s| *s > 0.0);
            let sizes_differ = shells
                .first()
                .is_some_and(|f| shells.iter().any(|i| size(*i) != size(*f)));
            if shells.len() <= Self::LEAF || !(by_centre || sizes_differ) {
                nodes.push(ShellNode {
                    lo,
                    hi,
                    least,
                    leaf: shells,
                    halves: None,
                });
                continue;
            }
            if by_centre {
                shells.sort_by(|a, b| centre(*a, axis).total_cmp(&centre(*b, axis)));
            } else {
                shells.sort_by(|a, b| size(*a).total_cmp(&size(*b)));
            }
            let half = shells.len() >> 1;
            let second: Vec<usize> = shells.split_off(half);
            nodes.push(ShellNode {
                lo,
                hi,
                least,
                leaf: Vec::new(),
                halves: Some((me, me)),
            });
            todo.push((second, Some((me, false))));
            todo.push((shells, Some((me, true))));
        }
        Ok(Self {
            nodes,
            bounds: bounds.to_vec(),
        })
    }

    /// The shells whose bounds hold the bounds `inner` (a point is bounds of no size); each node
    /// and shell looked at is charged to `work`.
    #[cfg(test)]
    pub(super) fn holding(
        &self,
        inner: Bounds,
        work: &mut u64,
        stop: &dyn Fn() -> Result<(), RepairRefusal>,
    ) -> Result<Vec<usize>, RepairRefusal> {
        let mut found = Vec::new();
        let mut each = Holding::new(inner);
        while let Some(i) = each.next(self, work, stop)? {
            found.push(i);
        }
        Ok(found)
    }
}

/// Two points in a fixed total order: by x, then y, then z ([`f64::total_cmp`]).
fn cmp_point(a: &V3, b: &V3) -> Ordering {
    a.x.total_cmp(&b.x)
        .then_with(|| a.y.total_cmp(&b.y))
        .then_with(|| a.z.total_cmp(&b.z))
}

/// A facet's corners, sorted by [`cmp_point`]: the same whichever corner the facet starts at.
/// A corner missing from `points` reads as the origin.
fn corners_in_order(points: &[V3], t: Tri) -> [V3; 3] {
    let mut c = t.map(|i| points.get(i as usize).copied().unwrap_or_default());
    c.sort_by(cmp_point);
    c
}

/// Two facets' sorted corners ([`corners_in_order`]) in a fixed total order.
fn cmp_corners(a: &[V3; 3], b: &[V3; 3]) -> Ordering {
    a.iter()
        .zip(b)
        .map(|(p, q)| cmp_point(p, q))
        .find(|o| o.is_ne())
        .unwrap_or(Ordering::Equal)
}

/// A search of a [`ShellTree`] for the shells whose bounds hold `inner`, under way, smallest
/// first: the nodes and shells still to look at, each by the size of the smallest shell it can
/// give (its bounds' three extents summed), the smallest taken next.
struct Holding {
    inner: Bounds,
    todo: BinaryHeap<std::cmp::Reverse<(u64, bool, usize)>>,
}

impl Holding {
    /// A search for the shells whose bounds hold `inner`, found one at a time, smallest first
    /// ([`Holding::next`]), so one that has what it needs stops there.
    fn new(inner: Bounds) -> Self {
        Self {
            inner,
            todo: BinaryHeap::from([std::cmp::Reverse((0, false, 0))]),
        }
    }

    /// A size as a key that sorts as the size does (sizes are at least 0).
    fn key(size: f64) -> u64 {
        size.max(0.0).to_bits()
    }

    /// The next shell of `tree` whose bounds hold the search's: none smaller is left. Each node
    /// and shell looked at is charged to `work`.
    fn next(
        &mut self,
        tree: &ShellTree,
        work: &mut u64,
        stop: &dyn Fn() -> Result<(), RepairRefusal>,
    ) -> Result<Option<usize>, RepairRefusal> {
        let inner = self.inner;
        let holds = |lo: &[f64; 3], hi: &[f64; 3]| {
            lo.iter().zip(&inner.0).all(|(l, x)| l <= x)
                && hi.iter().zip(&inner.1).all(|(h, x)| x <= h)
        };
        while let Some(std::cmp::Reverse((_, shell, k))) = self.todo.pop() {
            charge(work, 1, stop)?;
            if shell {
                return Ok(Some(k));
            }
            let Some(node) = tree.nodes.get(k) else {
                continue;
            };
            if !holds(&node.lo, &node.hi) {
                continue;
            }
            match node.halves {
                Some((a, b)) => {
                    for half in [a, b] {
                        if let Some(n) = tree.nodes.get(half) {
                            self.todo
                                .push(std::cmp::Reverse((Self::key(n.least), false, half)));
                        }
                    }
                }
                None => {
                    for i in &node.leaf {
                        charge(work, 1, stop)?;
                        if let Some((lo, hi)) = tree.bounds.get(*i)
                            && holds(lo, hi)
                        {
                            self.todo.push(std::cmp::Reverse((
                                Self::key(extent(lo, hi)),
                                true,
                                *i,
                            )));
                        }
                    }
                }
            }
        }
        Ok(None)
    }
}

/// A search for the shells round a shell, for [`by_nesting`], smallest first: by their bounds
/// ([`Holding`]) while that gives few, then, past [`Round::MANY`], only the shells a ray up from
/// one of its corners meets (shells whose bounds hold its but that lie apart from it, as rings
/// round it do, are passed over without being read).
struct Round {
    holding: Holding,
    /// How many shells the search by bounds has given.
    given: usize,
    /// The last shell given, by its size's key and its index.
    last: Option<(u64, usize)>,
    /// The shells the ray meets, still to give.
    listed: Option<std::vec::IntoIter<usize>>,
    /// Whether the ray was asked and found too many facets by it: the search by bounds goes
    /// on, and the ray is not asked again, since it would find the same facets before each
    /// shell still to give.
    dense: bool,
}

impl Round {
    /// How many shells the search by bounds gives before the ray is asked.
    const MANY: usize = 32;
}

/// How many units of [`by_nesting`]'s work pass between reading whether to stop.
pub(super) const WINDING_POLL: u64 = 4096;

/// What reading a closed, outward shell at a point gives ([`winding`], [`ray_reading_over`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Reading {
    /// How many times the shell winds round the point: 1 inside its material, 0 outside.
    Number(f64),
    /// The point lies on a facet of the shell.
    On,
    /// Not told: the ray grazes an edge or a corner, or a corner is missing.
    Unknown,
}

/// How many times the closed, outward `triangles` over `points` wind round `at`: 1 inside the
/// material, 0 outside or in a cavity (the solid angle each facet spans from `at`, summed over
/// a full turn; A. van Oosterom, J. Strackee, "The Solid Angle of a Plane Triangle", IEEE
/// TBME 1983). A point in the plane of a facet but off it gets nothing from it; a point on a
/// facet (or its edge) has no number, as it lies on the shell: [`Reading::On`]. Which side of a
/// facet's plane the point lies on is decided exactly ([`side_of_plane`]) where the rounded
/// volume is too small to tell, so a point a hair off a large facet is off it, on the side it
/// is. Each facet read is charged to `work` ([`charge`]), so a cancel is seen while one large
/// shell is read.
pub(super) fn winding(
    points: &[V3],
    triangles: &[Tri],
    at: V3,
    work: &mut u64,
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<Reading, RepairRefusal> {
    let mut sum = 0.0;
    for t in triangles {
        charge(work, 1, stop)?;
        let [Some(a), Some(b), Some(c)] = t.map(|i| points.get(i as usize)) else {
            continue;
        };
        let (a, b, c) = (sub(*a, at), sub(*b, at), sub(*c, at));
        let (la, lb, lc) = (dot(a, a).sqrt(), dot(b, b).sqrt(), dot(c, c).sqrt());
        let mut over = dot(a, cross(b, c));
        let under = la * lb * lc + dot(a, b) * lc + dot(a, c) * lb + dot(b, c) * la;
        // The rounded volume's sign holds where it is well past its rounding error (a few
        // units in the last place of the corners' product; the pin's 1e-12); below that the
        // side is decided exactly, and the volume keeps its size but takes that side.
        if over.abs() <= 1e-12 * la * lb * lc {
            let Some(side) = side_of_plane(points, *t, at) else {
                return Ok(Reading::Unknown);
            };
            if side == 0 {
                // In its plane exactly: on the facet (its edges too) or beside it; beside it,
                // or where the facet has no area (it then sees no solid angle), it adds nothing.
                match in_facet(points, *t, at) {
                    Some(true) => return Ok(Reading::On),
                    Some(false) => continue,
                    None => return Ok(Reading::Unknown),
                }
            }
            over = f64::from(side) * over.abs().max(f64::MIN_POSITIVE);
        }
        sum += 2.0 * det::atan2(over, under);
    }
    Ok(Reading::Number(sum / (4.0 * std::f64::consts::PI)))
}

/// Each shell's facets as a ray along each axis reads them, made the first time they are
/// needed ([`reading_over`]).
#[derive(Default)]
pub(super) struct Views {
    /// The corners with their coordinates turned round once and twice, `(y, z, x)` and
    /// `(z, x, y)`: a ray up z over them runs along x, or along y, over the corners as given (a
    /// turn of the axes keeps each facet's way round, and the side each point lies on).
    turned: [Vec<V3>; 2],
    /// A grid of each shell's facets seen along each axis, by shell and axis (0 along z, 1
    /// along x, 2 along y).
    grids: HashMap<(usize, usize), FacetGrid>,
    /// Every shell's facets, with the shell of each, gathered the first time a search for the
    /// shells round one gives many ([`Round`]).
    all: Option<(Vec<Tri>, Vec<usize>)>,
    /// A grid of those facets seen along each axis, made the first time a ray along that axis
    /// is asked (#26934).
    all_grids: [Option<FacetGrid>; 3],
    /// Each probed shell's facets in the probes' order (made by `by_nesting` the first time
    /// the shell is probed).
    order: HashMap<usize, Vec<Tri>>,
    /// The stage of the probes that decided each placing, in order (0 a facet centre, 1 a
    /// corner, 2 a nudged centre), as the pin's tests read it.
    #[cfg(test)]
    pub(super) decided_by: Vec<u8>,
}

impl Views {
    /// The most facets a ray along z is left to look at before the rays along x and y are
    /// weighed too.
    const FEW: usize = 256;

    /// `p` with its coordinates turned round as for `axis`.
    fn turn(p: V3, axis: usize) -> V3 {
        match axis {
            1 => V3::new(p.y, p.z, p.x),
            2 => V3::new(p.z, p.x, p.y),
            _ => p,
        }
    }

    /// Makes the corners turned round for `axis` the first time they are needed, each
    /// charged.
    fn turn_for(
        &mut self,
        points: &[V3],
        axis: usize,
        work: &mut u64,
        stop: &dyn Fn() -> Result<(), RepairRefusal>,
    ) -> Result<(), RepairRefusal> {
        if let Some(turned) = axis.checked_sub(1).and_then(|k| self.turned.get_mut(k))
            && turned.is_empty()
        {
            for p in points {
                charge(work, 1, stop)?;
                turned.push(Views::turn(*p, axis));
            }
        }
        Ok(())
    }

    /// The corners as a ray along `axis` sees them: `points` along z, else as turned round
    /// ([`Views::turn_for`] made them).
    fn along<'a>(turned: &'a [Vec<V3>; 2], points: &'a [V3], axis: usize) -> &'a [V3] {
        match axis.checked_sub(1) {
            Some(k) => turned.get(k).map_or(points, Vec::as_slice),
            None => points,
        }
    }
}

/// Where `at` lies against the closed, outward `facets` of shell `shell`: by a ray from it over
/// a grid of them (made the first time, kept in `views`), and by the solid angle of every facet
/// where the ray cannot decide ([`ray_reading_over`], [`winding`]). The ray runs up z, unless
/// more than [`Views::FEW`] facets lie by it there (as for a ray up the axis of a fan, through
/// its centre, every facet of which is beside it): then along whichever axis leaves the fewest.
pub(super) fn reading_over(
    points: &[V3],
    facets: &[Tri],
    at: V3,
    shell: usize,
    views: &mut Views,
    work: &mut u64,
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<Reading, RepairRefusal> {
    // The facets a ray along an axis looks at: along the first axis (z, then x, then y) where
    // they are at most [`Views::FEW`], the search for more stopped there; where every axis has
    // more, along the one with the fewest.
    let mut best: Option<(Vec<usize>, usize)> = None;
    for most in [Views::FEW, usize::MAX] {
        for axis in 0..3usize {
            views.turn_for(points, axis, work, stop)?;
            let corners = Views::along(&views.turned, points, axis);
            if let std::collections::hash_map::Entry::Vacant(slot) =
                views.grids.entry((shell, axis))
            {
                slot.insert(FacetGrid::new(corners, facets, work, stop)?);
            }
            let p = Views::turn(at, axis);
            let Some(grid) = views.grids.get(&(shell, axis)) else {
                continue;
            };
            let Some(listed) = grid.near(Point2::new(p.x, p.y), most, work, stop)? else {
                continue;
            };
            if best
                .as_ref()
                .is_none_or(|(fewest, _)| listed.len() < fewest.len())
            {
                best = Some((listed, axis));
            }
            if most == Views::FEW {
                break;
            }
        }
        if best.is_some() {
            break;
        }
    }
    let reading = match best {
        Some((listed, axis)) => {
            let corners = Views::along(&views.turned, points, axis);
            let at = Views::turn(at, axis);
            ray_reading_over(corners, facets, &listed, at, work, stop)?
        }
        None => Reading::Unknown,
    };
    match reading {
        Reading::Unknown => winding(points, facets, at, work, stop),
        known => Ok(known),
    }
}

/// A shell's facets seen from above (along z), for [`ray_reading_over`]: a tree of the bounds
/// of their shadows on the plane, halved again and again at the middle of their centres along
/// the longer spread, down to leaves of a few, each node keeping the bounds of all the shadows
/// under it. The facets whose shadows' bounds hold a point are found by going down only into
/// the nodes whose bounds hold it, so facets away from the point, of any size or shape (long
/// strips as well as small ones), are passed over a node at a time, and a point looks at about
/// as many facets as lie by it. A shadow much smaller than its bounds (a sliver across them, as
/// the facets of a fan are) is cut across its longer side into slabs, up to
/// [`FacetGrid::MOST_SLABS`], each with the bounds of the shadow's part in it (a hair wider, so
/// rounding never leaves out a point of it): so a point beside a sliver, within its bounds but
/// off it, is passed over.
pub(super) struct FacetGrid {
    nodes: Vec<ShadowNode>,
    /// The bounds of each slab of each facet's shadow, and the facet's index in the facets.
    shadows: Vec<(usize, [f64; 2], [f64; 2])>,
}

/// One node of a [`FacetGrid`]: the bounds of the shadows under it, and either those facets (a
/// leaf) or its two halves (indices into the nodes).
struct ShadowNode {
    lo: [f64; 2],
    hi: [f64; 2],
    leaf: Vec<usize>,
    halves: Option<(usize, usize)>,
}

impl FacetGrid {
    /// Most facets in a leaf.
    const LEAF: usize = 8;
    /// Most slabs a shadow is cut into.
    const MOST_SLABS: u32 = 8;

    /// The slabs of the shadow `a`, `b`, `c` ([`FacetGrid`]): where its bounds are long (at
    /// least `long` along their longer side) and at least four times the shadow, they are cut
    /// across that side into as many slabs as they are larger than twice the shadow (at most
    /// [`FacetGrid::MOST_SLABS`]), each with the bounds of the shadow's part in it: the corners
    /// in it and where the edges cross its walls, widened by a hair over their rounding.
    pub(super) fn slabs(
        a: [f64; 2],
        b: [f64; 2],
        c: [f64; 2],
        long: f64,
    ) -> Vec<([f64; 2], [f64; 2])> {
        let lo = [a[0].min(b[0]).min(c[0]), a[1].min(b[1]).min(c[1])];
        let hi = [a[0].max(b[0]).max(c[0]), a[1].max(b[1]).max(c[1])];
        // Coordinates along the longer side and across it, and back.
        let wide = hi[0] - lo[0] >= hi[1] - lo[1];
        let along = |p: [f64; 2]| if wide { p[0] } else { p[1] };
        let across = |p: [f64; 2]| if wide { p[1] } else { p[0] };
        let point = |u: f64, v: f64| if wide { [u, v] } else { [v, u] };
        let area = ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs() * 0.5;
        let bounds = (hi[0] - lo[0]) * (hi[1] - lo[1]);
        // As many slabs as the bounds are larger than twice the shadow; a shadow with no area
        // (seen edge on) is a segment, cut as finely as allowed.
        let ratio = if area > 0.0 {
            bounds / (2.0 * area)
        } else {
            f64::INFINITY
        };
        let most = f64::from(Self::MOST_SLABS);
        let count = if ratio.is_nan() || ratio < 2.0 {
            1
        } else if ratio >= most {
            Self::MOST_SLABS
        } else {
            // in [2, MOST_SLABS): the cast keeps the whole part
            ratio as u32
        };
        if count <= 1 || bounds.is_nan() || bounds <= 0.0 || along(hi) - along(lo) < long {
            return vec![(lo, hi)];
        }
        let size = |p: [f64; 2]| p[0].abs().max(p[1].abs());
        // A hair over the rounding of a crossing: a share of the bounds and of the coordinates.
        // A crossing is `y = across(p) + d (r / l)` with `d = across(q) - across(p)`,
        // `r = x - along(p)` and `l = along(q) - along(p)`, at a wall `x` as computed (the
        // slab's own bound, so its rounding does not count). Each difference of two stored
        // numbers rounds once, to within `u` of itself, however small it is, so `r / l` is
        // within `γ_3` of itself, and `|r / l| <= 1` as `x` lies between the two ends: an
        // edge nearly parallel to the walls (`l` small) brings no larger error. With the
        // product and the sum, `y` is within `γ_6 (|across(p)| + 2 |d|)` of the exact
        // crossing, below `1e-14` of the coordinates plus `1e-9` of the bounds across (`|d|`
        // is at most those bounds). Where `r / l` underflows, the error is a subnormal times
        // `|d|`, far below the same hair. (The pin's bound, as it writes it.)
        let hair = (across(hi) - across(lo)) * 1e-9 + size(a).max(size(b)).max(size(c)) * 1e-14;
        let wall = |k: u32| {
            if k == 0 {
                along(lo)
            } else if k >= count {
                along(hi)
            } else {
                along(lo) + (along(hi) - along(lo)) * (f64::from(k) / f64::from(count))
            }
        };
        let mut out = Vec::new();
        for k in 0..count {
            let (from, to) = (wall(k), wall(k + 1));
            let mut low = f64::INFINITY;
            let mut high = f64::NEG_INFINITY;
            for p in [a, b, c] {
                if from <= along(p) && along(p) <= to {
                    low = low.min(across(p));
                    high = high.max(across(p));
                }
            }
            for (p, q) in [(a, b), (b, c), (c, a)] {
                for x in [from, to] {
                    let (s, t) = (along(p) - x, along(q) - x);
                    if s * t <= 0.0 && along(p) != along(q) {
                        let y = across(p)
                            + (across(q) - across(p)) * ((x - along(p)) / (along(q) - along(p)));
                        low = low.min(y);
                        high = high.max(y);
                    }
                }
            }
            if low > high {
                continue;
            }
            let (low, high) = ((low - hair).max(across(lo)), (high + hair).min(across(hi)));
            out.push((point(from, low), point(to, high)));
        }
        out
    }

    /// The tree over `facets`; each facet is charged to `work` at each depth it is sorted at.
    pub(super) fn new(
        points: &[V3],
        facets: &[Tri],
        work: &mut u64,
        stop: &dyn Fn() -> Result<(), RepairRefusal>,
    ) -> Result<Self, RepairRefusal> {
        // Long: a sixty-fourth of the longer side of the shell's shadow (the pin's share).
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for t in facets {
            charge(work, 1, stop)?;
            for p in t.iter().filter_map(|i| points.get(*i as usize)) {
                lo = [lo[0].min(p.x), lo[1].min(p.y)];
                hi = [hi[0].max(p.x), hi[1].max(p.y)];
            }
        }
        let long = (hi[0] - lo[0]).max(hi[1] - lo[1]) / 64.0;
        let mut shadows = Vec::new();
        for (i, t) in facets.iter().enumerate() {
            charge(work, 1, stop)?;
            // A facet naming a corner the mesh lacks has no shadow.
            if let [Some(a), Some(b), Some(c)] = t.map(|i| points.get(i as usize)) {
                let slabs = Self::slabs([a.x, a.y], [b.x, b.y], [c.x, c.y], long);
                charge(work, slabs.len() as u64, stop)?;
                shadows.extend(slabs.into_iter().map(|(lo, hi)| (i, lo, hi)));
            }
        }
        let centre =
            |i: usize, axis: usize| shadows.get(i).map_or(0.0, |(_, l, h)| mid(l, h, axis));
        let mut nodes: Vec<ShadowNode> = Vec::new();
        let mut todo: Vec<TreeTask> = vec![((0..shadows.len()).collect(), None)];
        while let Some((mut mine, parent)) = todo.pop() {
            let mut lo = [f64::INFINITY; 2];
            let mut hi = [f64::NEG_INFINITY; 2];
            let mut c_lo = [f64::INFINITY; 2];
            let mut c_hi = [f64::NEG_INFINITY; 2];
            for i in &mine {
                charge(work, 1, stop)?;
                let Some((_, l, h)) = shadows.get(*i) else {
                    continue;
                };
                widen(&mut lo, &mut hi, l, h);
                // A centre not finite (a shadow out to infinity) is no centre to halve at.
                let c = [0, 1].map(|axis| mid(l, h, axis));
                for ((c, c_lo), c_hi) in c.iter().zip(&mut c_lo).zip(&mut c_hi) {
                    if c.is_finite() {
                        *c_lo = c_lo.min(*c);
                        *c_hi = c_hi.max(*c);
                    }
                }
            }
            let me = nodes.len();
            if let Some((up, first)) = parent {
                link_half(nodes.get_mut(up).and_then(|n| n.halves.as_mut()), first, me);
            }
            // The longer spread of the centres; shadows all at one centre stay one leaf.
            let [across, up] = apart(&c_lo, &c_hi);
            let axis = usize::from(up > across);
            let spread = if axis == 1 { up } else { across };
            if mine.len() <= Self::LEAF || spread.partial_cmp(&0.0) != Some(Ordering::Greater) {
                nodes.push(ShadowNode {
                    lo,
                    hi,
                    leaf: mine,
                    halves: None,
                });
                continue;
            }
            mine.sort_by(|a, b| centre(*a, axis).total_cmp(&centre(*b, axis)));
            let half = mine.len() >> 1;
            let second: Vec<usize> = mine.split_off(half);
            nodes.push(ShadowNode {
                lo,
                hi,
                leaf: Vec::new(),
                halves: Some((me, me)),
            });
            todo.push((second, Some((me, false))));
            todo.push((mine, Some((me, true))));
        }
        Ok(Self { nodes, shadows })
    }

    /// The facets whose shadows' bounds hold the point `p`, or `None` once more than `most` are
    /// found (the search stops there); each node and facet looked at is charged to `work`.
    pub(super) fn near(
        &self,
        p: Point2,
        most: usize,
        work: &mut u64,
        stop: &dyn Fn() -> Result<(), RepairRefusal>,
    ) -> Result<Option<Vec<usize>>, RepairRefusal> {
        let holds = |lo: &[f64; 2], hi: &[f64; 2]| {
            lo[0] <= p.x && lo[1] <= p.y && p.x <= hi[0] && p.y <= hi[1]
        };
        let mut found = Vec::new();
        let mut todo = vec![0usize];
        while let Some(k) = todo.pop() {
            charge(work, 1, stop)?;
            let Some(node) = self.nodes.get(k) else {
                continue;
            };
            if !holds(&node.lo, &node.hi) {
                continue;
            }
            match node.halves {
                Some((a, b)) => todo.extend([a, b]),
                None => {
                    for i in &node.leaf {
                        charge(work, 1, stop)?;
                        if let Some((facet, lo, hi)) = self.shadows.get(*i)
                            && holds(lo, hi)
                        {
                            if found.len() > most {
                                return Ok(None);
                            }
                            found.push(*facet);
                        }
                    }
                }
            }
        }
        // A point on the wall between two slabs of one shadow is in both.
        found.sort_unstable();
        found.dedup();
        if found.len() > most {
            return Ok(None);
        }
        Ok(Some(found))
    }
}

/// How many times the closed, outward `facets` wind round `at`, read along a ray straight up
/// from it: each facet the ray passes through counts +1 where it faces up (the ray leaves the
/// material) and -1 where it faces down. Only the facets `listed` (those whose shadows' bounds
/// hold `at`'s, [`FacetGrid::near`]) are looked at, each charged to `work`. Where `at` lies in
/// a facet's shadow, and on which side of its plane, is decided exactly ([`orient2d`],
/// [`side_of_plane`]). A ray through an edge or a corner of the shadows is taken as moved an
/// infinitesimal step along x (and a smaller one along y) ([`turn_of_move`], Edelsbrunner and
/// Mücke's simulation of simplicity), so it passes through exactly one of the facets round
/// that edge or corner on each side, and each crossing counts once. A point on a facet reads
/// [`Reading::On`], whether the moved ray passes through that facet or not (a point on the rim
/// of its shadow, as at a silhouette's corner, is looked for in its plane); a corner the mesh
/// lacks reads [`Reading::Unknown`] (and the caller weighs every facet's solid angle instead).
pub(super) fn ray_reading_over(
    points: &[V3],
    facets: &[Tri],
    listed: &[usize],
    at: V3,
    work: &mut u64,
    stop: &dyn Fn() -> Result<(), RepairRefusal>,
) -> Result<Reading, RepairRefusal> {
    let p = [at.x, at.y];
    let mut number = 0i64;
    for i in listed {
        charge(work, 1, stop)?;
        let Some(t) = facets.get(*i) else {
            continue;
        };
        let [Some(a), Some(b), Some(c)] = t.map(|k| points.get(k as usize)) else {
            continue;
        };
        let (a2, b2, c2) = ([a.x, a.y], [b.x, b.y], [c.x, c.y]);
        // Not under the facet's shadow at all: passed over without exact arithmetic.
        if p[0] < a2[0].min(b2[0]).min(c2[0])
            || p[0] > a2[0].max(b2[0]).max(c2[0])
            || p[1] < a2[1].min(b2[1]).min(c2[1])
            || p[1] > a2[1].max(b2[1]).max(c2[1])
        {
            continue;
        }
        let up = orient_xy(a2, b2, c2);
        if up == 0 {
            // A facet seen edge on: the moved ray misses it; the point may lie on it.
            match side_of_plane(points, *t, at) {
                None => return Ok(Reading::Unknown),
                Some(0) => match in_facet(points, *t, at) {
                    None => return Ok(Reading::Unknown),
                    Some(true) => return Ok(Reading::On),
                    Some(false) => {}
                },
                Some(_) => {}
            }
            continue;
        }
        let (e1, e2, e3) = (turn_at(a2, b2, p), turn_at(b2, c2, p), turn_at(c2, a2, p));
        let moved = [(e1, a2, b2), (e2, b2, c2), (e3, c2, a2)]
            .map(|(e, x, y)| if e == 0 { turn_of_move(x, y) } else { e });
        if moved.iter().any(|s| *s != up) {
            // The moved ray misses the facet; the point itself may still lie on its rim (a
            // corner or an edge of the shadow the move leaves, as at a silhouette's corner).
            let on_rim = [e1, e2, e3].contains(&0) && ![e1, e2, e3].contains(&-up);
            if on_rim {
                // Seen from above at one of the facet's corners, the only point of it there is
                // that corner (it is not seen edge on).
                if [a2, b2, c2].contains(&p) {
                    if [a, b, c].iter().any(|corner| **corner == at) {
                        return Ok(Reading::On);
                    }
                    continue;
                }
                match side_of_plane(points, *t, at) {
                    None => return Ok(Reading::Unknown),
                    Some(0) => return Ok(Reading::On),
                    Some(_) => {}
                }
            }
            continue;
        }
        // Under the facet's shadow: through it if the facet lies above the point (behind it
        // where it faces up, in front where it faces down). In its plane, the point lies in
        // the facet's closed shadow, so on it.
        let Some(side) = side_of_plane(points, *t, at) else {
            return Ok(Reading::Unknown);
        };
        if side == 0 {
            return Ok(Reading::On);
        }
        if side == up {
            number += i64::from(up);
        }
    }
    // a count of facets, far below 2^53: exact as a float
    Ok(Reading::Number(number as f64))
}

/// Whether `at`, in the plane of facet `t` (as [`side_of_plane`] has found), lies on it, its
/// edges and corners included: seen along the axis the facet's normal is nearest, the turns
/// from each edge to `at` ([`orient_xy`]) are none against the facet's own (the next axis where
/// the facet is seen edge on there, exactly). A facet with no area (its corners in a line)
/// holds no point: its neighbours along its line hold those. `None` only where a corner is
/// missing.
pub(super) fn in_facet(points: &[V3], t: Tri, at: V3) -> Option<bool> {
    let [Some(a), Some(b), Some(c)] = t.map(|i| points.get(i as usize).copied()) else {
        return None;
    };
    let n = cross(sub(b, a), sub(c, a));
    let size = |i: usize| n.to_array().get(i).map_or(0.0, |v| v.abs());
    let mut axes = [2usize, 0, 1];
    axes.sort_by(|i, j| size(*j).total_cmp(&size(*i)));
    let flat = |p: V3, along: usize| match along {
        0 => [p.y, p.z],
        1 => [p.z, p.x],
        _ => [p.x, p.y],
    };
    // The rounded normal only orders the projections: the first whose exact turn is not 0 is
    // used, and a facet with none such has no area.
    for along in axes {
        let (a, b, c, p) = (
            flat(a, along),
            flat(b, along),
            flat(c, along),
            flat(at, along),
        );
        let turn = orient_xy(a, b, c);
        if turn == 0 {
            continue;
        }
        for (x, y) in [(a, b), (b, c), (c, a)] {
            if orient_xy(x, y, p) == -turn {
                return Some(false);
            }
        }
        return Some(true);
    }
    Some(false)
}

/// The turn from `a` to `b` to `p` ([`orient_xy`]); at `a` or `b` itself (a ray up a fan's
/// centre) 0 without exact arithmetic.
fn turn_at(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> i32 {
    if p == a || p == b {
        return 0;
    }
    orient_xy(a, b, p)
}

/// The turn from `a` to `b` to a point on their line once it is moved an infinitesimal step `e`
/// along x and `e²` along y: the sign of `a.y - b.y`, or where that is 0 of `b.x - a.x` (0 only
/// where `a` and `b` are one point).
pub(super) fn turn_of_move(a: [f64; 2], b: [f64; 2]) -> i32 {
    let sign = |d: f64| i32::from(d > 0.0) - i32::from(d < 0.0);
    if a[1] != b[1] {
        return sign(a[1] - b[1]);
    }
    sign(b[0] - a[0])
}

/// The turn from `a` to `b` to `c` in the plane, exactly: `1` counter-clockwise, `-1`
/// clockwise, `0` in a line ([`orient2d`]; the pin's `orient_xy` and `exact_turn`).
pub(super) fn orient_xy(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> i32 {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    orient2d(p(a), p(b), p(c)) as i32
}

/// The side of the plane of facet `t` the point `at` lies on, exactly: `1` behind it (its
/// normal, by the right-hand rule, points away from `at`), `-1` in front of it, `0` in the
/// plane; the sign of the volume `det(a - at, b - at, c - at)` [`winding`] reads
/// ([`orient3d`]; the pin's `side_of_plane`). `None` only where a corner is missing.
pub(super) fn side_of_plane(points: &[V3], t: Tri, at: V3) -> Option<i32> {
    let [Some(a), Some(b), Some(c)] = t.map(|i| points.get(i as usize).copied()) else {
        return None;
    };
    Some(orient3d(a, b, c, at) as i32)
}
