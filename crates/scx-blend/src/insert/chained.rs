// Written for solidcorex. Apache-2.0.
//! The loops of a face that a round's rails cross off and come back to
//! ([`Insert::reloop`](super::Insert::reloop)), joined end to end by their vertices.
//!
//! A closed face uses its seam once from each side, so two uses start at each of the seam's
//! vertices, a torus's four at its one, and a sphere's pole has the use of no length beside the
//! seam's two. A vertex alone does not say which goes on there. The stored loops do: a use that
//! followed another there and still starts where that one ends goes on from it, and no other use
//! or rail may. So the loops fall into *runs* first, cut only where a use is gone. A run's end is
//! an end the round made, or the end of the use that went.
//!
//! The runs and the rails are then joined at their open ends. Where exactly one of them can go on
//! from an end the join is forced. Where two could (a rail that ends on the seam's own vertex,
//! two notches that touch), the vertices do not say which side each lies on, and none is taken.
//!
//! At a vertex the caller *carried* a seam to, across a rail, three ends meet and which goes on is
//! known: the loop comes along one part of the rail, goes out along the seam's run and back, and on
//! along the rail's other part.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeUse, FaceRecord, LoopRecord, PaidRegion, UvSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;

use super::clear::{Outline, pay};
use super::{FacePiece, InsertError, spend, turned_uses};

/// A use a stored loop still has, with the vertices it runs from and to; `None` where the use
/// is gone.
pub(super) type Held = Option<(EdgeUse, [VertexId; 2])>;

/// Uses that follow each other, each with its number in the stored loops (`usize::MAX` for a
/// rail's).
struct Run {
    uses: Vec<(usize, EdgeUse)>,
    ends: [VertexId; 2],
}

/// The rails' pieces that go into a face's loops.
pub(super) enum Rails {
    /// Each runs the way its face's loop does.
    Told(Vec<FacePiece>),
    /// Which way the loop runs along each is told by the vertices alone.
    Untold(Vec<FacePiece>),
}

/// The loops that what is left of the `stored` ones makes with the rails' `pieces`, in the order
/// of the first use each has of the stored loops, and starting there. `None` where an end has
/// nothing, or more than one thing, to go on to, or a piece is left over. At each vertex of
/// `carried` (sorted) the one stored run that starts and ends there goes between the two pieces that end
/// there; so do the two runs of a seam whose far end is cut off, in from one piece and out to the other,
/// where the pieces' ways are told ([`Rails::Told`]).
///
/// The work is one unit for each stored use, each piece and each join.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(super) fn chained(
    stored: Vec<Vec<Held>>,
    pieces: Rails,
    carried: &[VertexId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec<EdgeUse>>>, InsertError> {
    let mut loops: Vec<Vec<(usize, EdgeUse)>> = Vec::new();
    let mut runs: Vec<Run> = Vec::new();
    let mut number = 0;
    for mut uses in stored {
        // whether each use goes on from the one before it in the loop
        let ends: Vec<Option<[VertexId; 2]>> =
            uses.iter().map(|u| u.as_ref().map(|u| u.1)).collect();
        let before = ends.iter().cycle().skip(ends.len().saturating_sub(1));
        let mut goes_on: Vec<bool> = ends
            .iter()
            .zip(before)
            .map(|(e, b)| matches!((b, e), (Some(b), Some(e)) if b[1] == e[0]))
            .collect();
        let cut = goes_on.iter().position(|on| !on);
        // each use's number, then the loop from its first cut on
        let mut numbers: Vec<usize> = (number..number + uses.len()).collect();
        number += uses.len();
        let from = cut.unwrap_or(0);
        uses.rotate_left(from);
        goes_on.rotate_left(from);
        numbers.rotate_left(from);
        let whole = cut.is_none();
        let mut open: Option<Run> = None;
        for ((held, on), n) in uses.into_iter().zip(goes_on).zip(numbers) {
            spend(budget, stop)?;
            let Some((u, ends)) = held else {
                runs.extend(open.take());
                continue;
            };
            match &mut open {
                Some(run) if on => {
                    run.uses.push((n, u));
                    run.ends[1] = ends[1];
                }
                _ => runs.extend(open.replace(Run {
                    uses: vec![(n, u)],
                    ends,
                })),
            }
        }
        match open {
            Some(run) if whole => loops.push(run.uses),
            open => runs.extend(open),
        }
    }
    let stored = runs.len();
    let (pieces, told) = match pieces {
        Rails::Told(pieces) => (pieces, true),
        Rails::Untold(pieces) => (pieces, false),
    };
    for (uses, ends) in pieces {
        spend(budget, stop)?;
        runs.push(Run {
            uses: uses.into_iter().map(|u| (usize::MAX, u)).collect(),
            ends,
        });
    }
    // what may be gone on to from each vertex: a run from its start, a rail from either end but
    // where its way is told
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, run) in runs.iter().enumerate() {
        at.entry(run.ends[0]).or_default().push(i);
        if i >= stored && !told {
            at.entry(run.ends[1]).or_default().push(i);
        }
    }
    let mut runs: Vec<Option<Run>> = runs.into_iter().map(Some).collect();
    // a run out along a carried seam and back is gone on to from its rail, never begun with
    let seamed =
        |run: &Run| run.ends[0] == run.ends[1] && carried.binary_search(&run.ends[0]).is_ok();
    for first in 0..stored {
        let Some(run) = (runs.get_mut(first)).and_then(|r| r.take_if(|r| !seamed(r))) else {
            continue;
        };
        let (mut lp, mut end, mut last) = (run.uses, run.ends[1], first);
        loop {
            spend(budget, stop)?;
            // each end is come to once at most, so its list is read once; a rail stands in the
            // list of the end it came to as well. A carried seam's vertex is come to twice, by a
            // rail and by the seam's run
            let on = if carried.binary_search(&end).is_ok() {
                let from_rail = last >= stored;
                let list = at.get(&end).map_or(&[][..], Vec::as_slice);
                // the loop's own first run is taken by then, and is where it closes
                let goes = |i: &&usize| {
                    let left = runs.get(**i).is_some_and(Option::is_some);
                    (**i < stored) == from_rail && (left || **i == first)
                };
                list.iter().filter(goes).copied().collect()
            } else {
                let mut on = at.remove(&end).unwrap_or_default();
                if last >= stored {
                    on.retain(|&i| i != last);
                }
                on
            };
            let &[next] = on.as_slice() else {
                return Ok(None);
            };
            if next == first {
                break;
            }
            let Some(mut run) = runs.get_mut(next).and_then(Option::take) else {
                return Ok(None);
            };
            if run.ends[0] != end {
                let mut uses: Vec<EdgeUse> = run.uses.into_iter().map(|u| u.1).collect();
                turned_uses(&mut uses);
                run.uses = uses.into_iter().map(|u| (usize::MAX, u)).collect();
                run.ends.reverse();
            }
            (end, last) = (run.ends[1], next);
            lp.extend(run.uses);
        }
        loops.push(lp);
    }
    if runs.iter().any(Option::is_some) {
        return Ok(None);
    }
    for lp in &mut loops {
        let first = lp
            .iter()
            .enumerate()
            .min_by_key(|(_, u)| u.0)
            .map_or(0, |(k, _)| k);
        lp.rotate_left(first);
    }
    loops.sort_by_key(|lp| lp.first().map(|u| u.0));
    let bare = |lp: Vec<(usize, EdgeUse)>| lp.into_iter().map(|u| u.1).collect();
    Ok(Some(loops.into_iter().map(bare).collect()))
}

/// `loops` without each of the `seams` whose two uses are in two of them, one each way: the two are
/// one there, end to end, as what is on the two sides of such a seam is one region. A seam in several
/// pieces goes piece by piece: once the first is out, the two uses of the next follow one another, and
/// go too. A loop starts where the first of those it is made of did, or at the use after. A unit for
/// each use and each seam, and as much again where a seam goes.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(super) fn unseamed(
    loops: Vec<Vec<EdgeUse>>,
    seams: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<EdgeUse>>, InsertError> {
    if seams.is_empty() || loops.len() < 2 {
        return Ok(loops);
    }
    let mut at: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
    for &seam in seams {
        spend(budget, stop)?;
        at.insert(seam, Vec::new());
    }
    // the uses in a row, each with its loop and its neighbours in it
    let mut uses: Vec<Option<EdgeUse>> = Vec::new();
    let mut of: Vec<usize> = Vec::new();
    let mut around: Vec<[usize; 2]> = Vec::new();
    for (i, lp) in loops.iter().enumerate() {
        let (from, n) = (uses.len(), lp.len());
        for (k, u) in lp.iter().enumerate() {
            spend(budget, stop)?;
            if let Some(places) = at.get_mut(&u.edge) {
                places.push(from + k);
            }
            uses.push(Some(u.clone()));
            of.push(i);
            around.push([from + (k + n - 1) % n, from + (k + 1) % n]);
        }
    }
    // which loop each has gone into
    let mut into: Vec<usize> = (0..loops.len()).collect();
    let mut cut = false;
    for seam in seams {
        let Some(&[a, b]) = at.get(seam).map(Vec::as_slice) else {
            continue;
        };
        let sense = |k: usize| uses.get(k).and_then(Option::as_ref).map(|u| u.sense);
        if sense(a) == sense(b) {
            continue;
        }
        let (Some(&[a0, a1]), Some(&[b0, b1])) = (around.get(a), around.get(b)) else {
            continue;
        };
        let [i, j] = [a, b].map(|k| root(&mut into, of.get(k).copied().unwrap_or(k)));
        // both in one loop and apart: the region is on both sides of it, and it stays. The last
        // two uses of a loop stay as well
        if i == j && ((a1 != b && b1 != a) || (a1 == b && b1 == a)) {
            continue;
        }
        if let Some(x) = into.get_mut(i.max(j)) {
            *x = i.min(j);
        }
        // a loop of the seam alone leaves the other's ends to each other
        let joins = match (a1 == a, b1 == b) {
            (true, _) => [(b0, b1); 2],
            (_, true) => [(a0, a1); 2],
            _ => [(a0, b1), (b0, a1)],
        };
        for (from, to) in joins {
            if let Some(n) = around.get_mut(from) {
                n[1] = to;
            }
            if let Some(n) = around.get_mut(to) {
                n[0] = from;
            }
        }
        for k in [a, b] {
            if let Some(u) = uses.get_mut(k) {
                *u = None;
            }
        }
        cut = true;
    }
    if !cut {
        return Ok(loops);
    }
    let mut out: Vec<Vec<EdgeUse>> = Vec::with_capacity(loops.len());
    for start in 0..uses.len() {
        let mut lp: Vec<EdgeUse> = Vec::new();
        let mut k = start;
        while let Some(u) = uses.get_mut(k).and_then(Option::take) {
            spend(budget, stop)?;
            lp.push(u);
            k = around.get(k).map_or(k, |n| n[1]);
        }
        if !lp.is_empty() {
            out.push(lp);
        }
    }
    Ok(out)
}

/// The loop that loop `i` has gone into.
fn root(into: &mut [usize], mut i: usize) -> usize {
    while let Some(&up) = into.get(i).filter(|up| **up != i) {
        let over = into.get(up).copied().unwrap_or(up);
        if let Some(x) = into.get_mut(i) {
            *x = over;
        }
        i = over;
    }
    i
}

/// The faces the `loops` bound on `rec`'s surface: each outer loop, in the order given, with the
/// openings that lie inside it after it. `None` where a loop's turn does not show, or where an
/// opening is not proved inside exactly one outer loop and outside every other (one the round took
/// with the strip under it is inside none).
///
/// An opening is first proved clear of every outer loop, all along both ([`Outline::is_clear_of`]):
/// one that touches a loop, or runs over it, is not placed. Then all of it lies where any end of its
/// uses does, and where a loop's record starts says nothing. An end is not read as a point, which is
/// rounded, but as the box that holds it ([`PaidRegion::use_ends`]).
///
/// The work is paid step by step before it is done: a unit for each loop, what its boundary's reading
/// takes ([`PaidRegion::read`]), each box of the search for a meeting, and what each opening's end
/// takes against each outer loop ([`PaidRegion::side_cell`]).
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(super) fn parted(
    loops: Vec<LoopRecord>,
    rec: &FaceRecord,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec<LoopRecord>>>, InsertError> {
    let mut spent = |n: u64| pay(budget, stop, n);
    // each loop's region on the surface alone
    let mut outer: Vec<PaidRegion> = Vec::new();
    let mut openings: Vec<PaidRegion> = Vec::new();
    for lp in loops {
        spent(1)?;
        let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp]);
        let alone = PaidRegion::read(alone, &mut spent)?;
        match alone.is_bounded() {
            Some(true) => outer.push(alone),
            Some(false) => openings.push(alone),
            None => return Ok(None),
        }
    }
    let mut held: Vec<Vec<LoopRecord>> = outer.iter().map(|_| Vec::new()).collect();
    if !openings.is_empty() {
        let mut outlines = Vec::with_capacity(outer.len());
        for alone in &outer {
            for lp in &alone.record().loops {
                let Some(outline) = Outline::of(lp, alone.use_ends(), budget, stop)? else {
                    return Ok(None);
                };
                outlines.push((alone, outline));
            }
        }
        for opening in openings {
            let [lp] = opening.record().loops.as_slice() else {
                return Ok(None);
            };
            let Some(outline) = Outline::of(lp, opening.use_ends(), budget, stop)? else {
                return Ok(None);
            };
            for (_, theirs) in &outlines {
                if !outline.is_clear_of(theirs, &rec.surface, budget, stop)? {
                    return Ok(None);
                }
            }
            // clear of every end, all of it is on one side of each, so any point of it that is told
            // says which: one on a piece's own seam is not, and the next is asked
            let mut inside: Option<usize> = None;
            'corners: for (at, _) in opening.use_ends() {
                let Some(at) = Extent2d::from_bounds(at.x.lo, at.y.lo, at.x.hi, at.y.hi) else {
                    continue;
                };
                let mut found: Option<usize> = None;
                for (k, (alone, _)) in outlines.iter().enumerate() {
                    match alone.side_cell(at, &mut |n| pay(budget, stop, n))? {
                        Some(UvSide::Inside) if found.is_none() => found = Some(k),
                        Some(UvSide::Inside) => return Ok(None),
                        Some(UvSide::Outside) => {}
                        Some(UvSide::Near) | None => continue 'corners,
                    }
                }
                inside = found;
                break;
            }
            let Some(into) = inside.and_then(|k| held.get_mut(k)) else {
                return Ok(None);
            };
            into.extend(opening.into_record().loops);
        }
    }
    Ok(Some(
        (outer.into_iter().zip(held))
            .map(|(alone, held)| alone.into_record().loops.into_iter().chain(held).collect())
            .collect(),
    ))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeId, UseGeom};
    use scx_curve::{Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_surface::Cylinder;

    use super::*;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The loops of the first face of `b` on a surface with a seam, less the uses `gone` says,
    /// by loop and place.
    fn held(b: &Brep, gone: impl Fn(usize, usize) -> bool) -> Vec<Vec<Held>> {
        let twice = |f: &scx_brep::Face<'_>| {
            let uses: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
            uses.iter()
                .any(|e| uses.iter().filter(|x| *x == e).count() == 2)
        };
        let face = b.faces().find(twice).unwrap();
        let loops = &face.record().loops;
        let of = |i: usize, k: usize, u: &EdgeUse| {
            let [a, z] = b.edge(u.edge).unwrap().ends();
            let ends = if u.sense == Sense::Forward {
                [a, z]
            } else {
                [z, a]
            };
            (!gone(i, k)).then(|| (u.clone(), ends))
        };
        loops
            .iter()
            .enumerate()
            .map(|(i, l)| {
                l.uses
                    .iter()
                    .enumerate()
                    .map(|(k, u)| of(i, k, u))
                    .collect()
            })
            .collect()
    }

    fn named(loops: &[Vec<EdgeUse>]) -> Vec<Vec<(EdgeId, Sense)>> {
        loops
            .iter()
            .map(|l| l.iter().map(|u| (u.edge, u.sense)).collect())
            .collect()
    }

    fn free(stored: Vec<Vec<Held>>) -> Option<Vec<Vec<EdgeUse>>> {
        chained(
            stored,
            Rails::Untold(Vec::new()),
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn closed_bodies() -> [Brep; 3] {
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let cx = &mut plain.cx(&doc);
        let cylinder = scx_make::cylinder(&Frame::WORLD, mm(5.0), mm(8.0), cx).unwrap();
        let sphere = scx_make::sphere(&Frame::WORLD, mm(5.0), cx).unwrap();
        let torus = scx_make::torus(&Frame::WORLD, mm(9.0), mm(2.0), cx).unwrap();
        [cylinder.body, sphere.body, torus.body]
    }

    /// A seam's vertices, a pole's use of no length and a torus's one vertex, at which four uses
    /// start: a loop nothing left comes back as it was stored.
    #[test]
    fn a_loop_nothing_left_stays_as_it_was() {
        for b in closed_bodies() {
            let stored = held(&b, |_, _| false);
            let want: Vec<Vec<EdgeUse>> = stored
                .iter()
                .map(|l| l.iter().flatten().map(|u| u.0.clone()).collect())
                .collect();
            assert_eq!(named(&free(stored).unwrap()), named(&want));
        }
    }

    /// The torus's loop without two of its four uses: both that are left start and end at the
    /// one vertex, and nothing says how they were to be joined.
    #[test]
    fn two_ways_on_from_one_vertex_are_not_told_apart() {
        let [_, _, torus] = closed_bodies();
        assert_eq!(held(&torus, |_, _| false)[0].len(), 4);
        assert!(free(held(&torus, |_, k| k % 2 == 1)).is_none());
        // one use gone: the other three are one run, back at its start
        let one = free(held(&torus, |_, k| k == 1)).unwrap();
        assert_eq!(one.iter().map(Vec::len).collect::<Vec<_>>(), [3]);
    }

    /// A rail closes the loop a use left, from either of its ends; two rails between the same
    /// two vertices do not say which of them goes there.
    #[test]
    fn a_rail_goes_in_from_either_end_and_only_alone() {
        let [cylinder, _, _] = closed_bodies();
        let whole = held(&cylinder, |_, _| false);
        // a use that runs from one vertex to another: the seam's
        let k = whole[0]
            .iter()
            .position(|u| u.as_ref().is_some_and(|u| u.1[0] != u.1[1]))
            .unwrap();
        let (seam, ends) = whole[0][k].clone().unwrap();
        let mut back = vec![seam.clone()];
        turned_uses(&mut back);
        let ways = [(vec![seam], ends), (back, [ends[1], ends[0]])];
        let want: Vec<EdgeUse> = whole[0].iter().flatten().map(|u| u.0.clone()).collect();
        for way in ways.clone() {
            let stored = held(&cylinder, |_, at| at == k);
            let got = chained(
                stored,
                Rails::Untold(vec![way]),
                &[],
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert_eq!(
                named(&got.unwrap().unwrap()),
                named(core::slice::from_ref(&want))
            );
        }
        let stored = held(&cylinder, |_, at| at == k);
        let two = chained(
            stored,
            Rails::Untold(ways.to_vec()),
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(two.unwrap().is_none());
        // told, a rail goes in its own way only
        for (way, goes) in ways.into_iter().zip([true, false]) {
            let stored = held(&cylinder, |_, at| at == k);
            let rails = Rails::Told(vec![way]);
            let got = chained(stored, rails, &[], &mut Budget::unlimited(), &Stop::new());
            assert_eq!(got.unwrap().is_some(), goes);
        }
    }

    /// A seam carried to a vertex goes in between the two parts of the one rail there. With a second rail
    /// through the vertex, in any order, nothing says which the loop goes on by.
    #[test]
    fn a_carried_seam_goes_in_between_the_parts_of_one_rail() {
        let v = VertexId::from_raw;
        let used = |e: u32, sense| {
            let at = UseGeom::Point(Point2::new(0.0, 0.0));
            EdgeUse::new(EdgeId::from_raw(e), sense, at)
        };
        let on = Sense::Forward;
        // a side from 2 to 1, and the seam out from 0 to 5 and back
        let stored = || {
            vec![
                vec![Some((used(1, on), [v(2), v(1)])), None],
                vec![
                    Some((used(2, on), [v(0), v(5)])),
                    Some((used(2, Sense::Reversed), [v(5), v(0)])),
                    None,
                ],
            ]
        };
        let part = |e: u32, ends: [u32; 2]| (vec![used(e, on)], ends.map(v));
        let ask = |parts: Vec<FacePiece>| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            chained(stored(), Rails::Told(parts), &[v(0)], &mut budget, &stop).unwrap()
        };
        let one = [part(3, [1, 0]), part(4, [0, 2])];
        for parts in [one.to_vec(), one.iter().rev().cloned().collect()] {
            let want = [(1, on), (3, on), (2, on), (2, Sense::Reversed), (4, on)];
            let want = want.map(|(e, s)| (EdgeId::from_raw(e), s)).to_vec();
            assert_eq!(named(&ask(parts).unwrap()), [want]);
        }
        let mut two = [one, [part(6, [7, 0]), part(8, [0, 7])]].concat();
        for _ in 0..two.len() {
            two.rotate_left(1);
            assert!(ask(two.clone()).is_none());
        }
    }

    /// The loops on the two sides of a seam are one without it, whole or in pieces; a seam both of
    /// whose uses run one way, or are apart in one loop, stays.
    #[test]
    fn the_two_sides_of_a_seam_are_one_loop() {
        let lp = |uses: &[(u32, Sense)]| {
            let of = |&(e, sense): &(u32, Sense)| {
                let at = UseGeom::Point(Point2::new(0.0, 0.0));
                EdgeUse::new(EdgeId::from_raw(e), sense, at)
            };
            LoopRecord::new(uses.iter().map(of).collect())
        };
        let (on, back) = (Sense::Forward, Sense::Reversed);
        let without = |loops: &[&[(u32, Sense)]], seams: &[u32]| {
            let seams: Vec<EdgeId> = seams.iter().map(|&e| EdgeId::from_raw(e)).collect();
            let loops = loops.iter().map(|l| lp(l).uses).collect();
            let got = unseamed(loops, &seams, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let raw = |l: Vec<(EdgeId, Sense)>| l.into_iter().map(|(e, s)| (e.raw(), s)).collect();
            named(&got).into_iter().map(raw).collect::<Vec<Vec<_>>>()
        };
        let whole: [&[_]; 2] = [&[(9, on), (1, on), (2, on)], &[(3, on), (9, back), (4, on)]];
        assert_eq!(
            without(&whole, &[9]),
            [[(1, on), (2, on), (4, on), (3, on)]]
        );
        let pieces: [&[_]; 2] = [
            &[(8, on), (9, on), (1, on)],
            &[(9, back), (8, back), (2, on)],
        ];
        for seams in [[8, 9], [9, 8]] {
            let got = without(&pieces, &seams);
            let mut left: Vec<u32> = got.concat().iter().map(|u| u.0).collect();
            left.sort_unstable();
            assert_eq!((got.len(), left), (1, vec![1, 2]));
        }
        let alone: [&[_]; 2] = [&[(9, on)], &[(1, on), (9, back), (2, on)]];
        assert_eq!(without(&alone, &[9]), [[(1, on), (2, on)]]);
        let stay: [&[_]; 2] = [&[(9, on), (1, on)], &[(9, on), (2, on)]];
        assert_eq!(without(&stay, &[9]), stay);
        let one: [&[_]; 1] = [&[(9, on), (1, on), (9, back), (2, on)]];
        assert_eq!(without(&one, &[9]), one);
    }

    /// Seams between more loops, one in the next, cost what the loops are long.
    #[test]
    fn many_seams_cost_what_the_loops_are_long() {
        let ask = |n: u32, units: u64| {
            let at = UseGeom::Point(Point2::new(0.0, 0.0));
            let of = |e: u32, sense| EdgeUse::new(EdgeId::from_raw(e), sense, at.clone());
            // loop k: seam k - 1 back, a use of its own, seam k on
            let loops = (0..=n)
                .map(|k| {
                    let back = (k > 0).then(|| of(k - 1, Sense::Reversed));
                    let on = (k < n).then(|| of(k, Sense::Forward));
                    let own = Some(of(10_000 + k, Sense::Forward));
                    [back, own, on].into_iter().flatten().collect()
                })
                .collect();
            let seams: Vec<EdgeId> = (0..n).map(EdgeId::from_raw).collect();
            let mut budget = Budget::new(units);
            let got = unseamed(loops, &seams, &mut budget, &Stop::new());
            got.map(|l| (l.iter().map(Vec::len).collect::<Vec<_>>(), budget.used()))
        };
        let used = |n: u32| {
            let (left, used) = ask(n, u64::MAX).unwrap();
            assert_eq!(left, [n as usize + 1]);
            assert!(matches!(ask(n, used - 1), Err(InsertError::Exhausted(_))));
            used
        };
        assert!(used(4000) < 11 * used(400));
    }

    /// Every use, rail and join is paid for, and the work ends where it is stopped.
    #[test]
    fn the_joins_are_paid_for() {
        let [_, _, torus] = closed_bodies();
        let ask = |units: u64| {
            let mut budget = Budget::new(units);
            let stored = held(&torus, |_, k| k == 1);
            let got = chained(
                stored,
                Rails::Untold(Vec::new()),
                &[],
                &mut budget,
                &Stop::new(),
            );
            got.map(|l| (l.is_some(), budget.used()))
        };
        let (made, used) = ask(1000).unwrap();
        assert!(made && used >= 4);
        assert_eq!(ask(used), Ok((true, used)));
        assert!(matches!(ask(used - 1), Err(InsertError::Exhausted(_))));
        let stop = Stop::new();
        stop.set();
        let stored = held(&torus, |_, _| false);
        let got = chained(
            stored,
            Rails::Untold(Vec::new()),
            &[],
            &mut Budget::unlimited(),
            &stop,
        );
        assert!(matches!(got, Err(InsertError::Stopped)));
    }

    /// A box in uv from `[u0, v0]` to `[u1, v1]`: counter-clockwise, or an opening's way.
    fn boxed([u0, v0]: [f64; 2], [u1, v1]: [f64; 2], opening: bool) -> LoopRecord {
        let mut at = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        if opening {
            at.reverse();
        }
        let uses = (0..4).map(|k| {
            let [a, b] = [at[k], at[(k + 1) % 4]].map(|[x, y]| Point2::new(x, y));
            EdgeUse::new(
                EdgeId::from_raw(k as u32),
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                },
            )
        });
        LoopRecord::new(uses.collect())
    }

    /// A loop of straight sides through `at`, in that order.
    fn sided(at: &[[f64; 2]]) -> LoopRecord {
        let next = at.iter().cycle().skip(1);
        let uses = at.iter().zip(next).enumerate().map(|(k, (a, b))| {
            let [a, b] = [a, b].map(|[x, y]| Point2::new(*x, *y));
            EdgeUse::new(
                EdgeId::from_raw(k as u32),
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                },
            )
        });
        LoopRecord::new(uses.collect())
    }

    /// The same loop from each of its uses on.
    fn turned(lp: &LoopRecord) -> Vec<LoopRecord> {
        (0..lp.uses.len())
            .map(|k| {
                let mut uses = lp.uses.clone();
                uses.rotate_left(k);
                LoopRecord::new(uses)
            })
            .collect()
    }

    /// The rod of 5 whose wall the loops lie on.
    fn wall() -> FaceRecord {
        let rod = Cylinder::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
        let sides = [scx_brep::ShellId::from_raw(0); 2];
        FaceRecord::new(rod.into(), sides, Vec::new())
    }

    type Places = Option<Vec<Vec<usize>>>;

    /// [`parted`] of `loops` on the wall of a rod, by the places of the loops in each face.
    fn faces_within(
        loops: &[LoopRecord],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Places, InsertError> {
        let got = parted(loops.to_vec(), &wall(), budget, stop)?;
        let place = |l: &LoopRecord| loops.iter().position(|x| x == l).unwrap();
        Ok(got.map(|faces| {
            faces
                .iter()
                .map(|f| f.iter().map(place).collect())
                .collect()
        }))
    }

    fn faces_of(loops: &[LoopRecord]) -> Places {
        faces_within(loops, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// [`parted`] is right on the least budget that is enough, and out of it on any less.
    fn paid(loops: &[LoopRecord]) -> u64 {
        let mut all = Budget::unlimited();
        let want = faces_within(loops, &mut all, &Stop::new()).unwrap();
        let used = all.used();
        let on = |units| faces_within(loops, &mut Budget::new(units), &Stop::new());
        assert_eq!(on(used), Ok(want));
        for short in [0, 1, used / 3, used / 2, used - used / 10, used - 1] {
            let got = on(short);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        used
    }

    fn pieces_with(more: &[LoopRecord]) -> Vec<LoopRecord> {
        let pieces = [
            boxed([0.0, 0.0], [2.0, 4.0], false),
            boxed([3.0, 0.0], [5.0, 4.0], false),
        ];
        [&pieces[..], more].concat()
    }

    /// Two pieces of a wall: each opening goes to the piece it is in, one drawn a turn over too.
    /// One in neither is not placed.
    #[test]
    fn an_opening_goes_with_the_piece_it_is_in() {
        // the wall's own u is a length: once round the rod of 5
        let turn = std::f64::consts::TAU * 5.0;
        let all = pieces_with(&[
            boxed([3.5, 1.0], [4.0, 2.0], true),
            boxed([0.5, 1.0], [1.0, 2.0], true),
            boxed([1.2 + turn, 1.0], [1.4 + turn, 2.0], true),
        ]);
        assert_eq!(faces_of(&all), Some(vec![vec![0, 3, 4], vec![1, 2]]));
        // the order of the loops is the faces' order, whichever comes first
        let back: Vec<LoopRecord> = all.iter().rev().cloned().collect();
        assert_eq!(faces_of(&back), Some(vec![vec![3, 2], vec![4, 0, 1]]));
        let off = boxed([2.3, 1.0], [2.7, 2.0], true);
        assert_eq!(faces_of(&pieces_with(&[off])), None);
        assert_eq!(faces_of(&all[2..]), None);
    }

    /// An opening that touches a piece's border, at a corner or along a side, or runs over it, is
    /// placed nowhere, wherever its record starts; one just clear of it is placed the same from
    /// every start.
    #[test]
    fn where_an_opening_s_record_starts_says_nothing() {
        let diamond = |x: f64| sided(&[[1.25, 2.0], [1.6, 2.5], [x, 2.0], [1.6, 1.5]]);
        for bad in [
            diamond(2.0),
            boxed([1.5, 1.0], [3.5, 2.0], true),
            boxed([1.5, 1.0], [2.0, 2.0], true),
            boxed([1.5, 1.0], [2.5, 2.0], true),
            boxed([-0.25, 1.0], [0.25, 2.0], true),
            // round the whole of a piece
            boxed([-0.5, -0.5], [2.5, 4.5], true),
        ] {
            for lp in turned(&bad) {
                assert_eq!(
                    faces_of(&pieces_with(std::slice::from_ref(&lp))),
                    None,
                    "{lp:?}"
                );
            }
        }
        for lp in turned(&diamond(1.999_99)) {
            let got = faces_of(&pieces_with(std::slice::from_ref(&lp)));
            assert_eq!(got, Some(vec![vec![0, 2], vec![1]]), "{lp:?}");
        }
    }

    /// A piece over `u = 0`: an opening over it too is in the piece, drawn on any turn and from any
    /// start; one that runs over the piece's border there is not, on any turn.
    #[test]
    fn an_opening_over_the_start_of_the_turn() {
        let turn = std::f64::consts::TAU * 5.0;
        let piece = boxed([-1.0, 0.0], [1.0, 4.0], false);
        for k in [-2.0, -1.0, 0.0, 1.0, 3.0] {
            let at =
                |a: f64, b: f64| turned(&boxed([a + k * turn, 1.0], [b + k * turn, 2.0], true));
            for lp in at(-0.25, 0.25) {
                let got = faces_of(&[piece.clone(), lp]);
                assert_eq!(got, Some(vec![vec![0, 1]]), "{k}");
            }
            for lp in at(0.5, 1.5) {
                assert_eq!(faces_of(&[piece.clone(), lp]), None, "{k}");
            }
        }
    }

    /// A seam the piece has on both sides is no border of it.
    #[test]
    fn an_opening_over_a_seam_of_its_piece() {
        // round the rod once, its seam (edge 1) up at one end and down at the other
        let turn = std::f64::consts::TAU * 5.0;
        let mut whole = boxed([0.0, 0.0], [turn, 4.0], false);
        whole.uses[3].edge = whole.uses[1].edge;
        whole.uses[3].sense = Sense::Reversed;
        if let UseGeom::Pcurve { curve, .. } = &mut whole.uses[3].geom {
            let up = Point2::new(0.0, 4.0) - Point2::new(0.0, 0.0);
            *curve = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), up).unwrap());
        }
        for lp in turned(&boxed([-0.25, 1.0], [0.25, 2.0], true)) {
            assert_eq!(faces_of(&[whole.clone(), lp]), Some(vec![vec![0, 1]]));
        }
        // a corner on the seam itself, on either of its two sides
        for u in [0.0, turn] {
            let on = sided(&[[u, 1.0], [u - 0.3, 1.5], [u, 2.0], [u + 0.3, 1.5]]);
            for lp in turned(&on) {
                assert_eq!(faces_of(&[whole.clone(), lp]), Some(vec![vec![0, 1]]));
            }
        }
        for lp in turned(&boxed([-0.25, 3.0], [0.25, 4.0], true)) {
            assert_eq!(faces_of(&[whole.clone(), lp]), None);
        }
    }

    /// An opening whose top is a curve seen through a chart shifted far out, `s = (t + 1.25 A) / 1.25` at
    /// `A = 2^52`: over `[A, A + 1]` it ends at 1.25, and at 1 by the shift's plain numbers; where it starts is held to 1. It is read to
    /// where it ends: clear of a border past that it is placed, and with a border between the two it is
    /// not, from any start.
    #[test]
    fn an_opening_ends_where_its_curve_does_not_where_that_rounds_to() {
        use scx_curve::{Chart, ChartKind, Curve, OnChart, ParamShift};
        let far = 4_503_599_627_370_496.0;
        let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
        let points = vec![[0.0, 2.0, 0.0], [2.0, 2.0, 0.0]];
        let line = scx_nurbs::NurbsCurve::<3>::new(knots, points, None).unwrap();
        let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
        let ends = [Point2::new(0.0, 2.0), Point2::new(2.0, 2.0)];
        let over = Extent1d::new(0.0, 2.0).unwrap();
        let on = OnChart::new(Curve::Nurbs(std::sync::Arc::new(line)), chart, over, ends).unwrap();
        let shift = ParamShift::try_affine(1.25 * far, 1.25).unwrap();
        let curve = Curve2::OnChart(std::sync::Arc::new(on.reparametrized(shift).unwrap()));
        assert_eq!(curve.point(far + 1.0).x, 1.0);
        let mut opening = sided(&[[0.0, 2.0], [1.25, 2.0], [1.25, 1.0], [0.0, 1.0]]);
        opening.uses[0].geom = UseGeom::Pcurve {
            curve,
            interval: Extent1d::new(far, far + 1.0).unwrap(),
        };
        let plane = scx_surface::Plane::new(Frame::WORLD);
        let flat = FaceRecord::new(
            plane.into(),
            [scx_brep::ShellId::from_raw(0); 2],
            Vec::new(),
        );
        for (to, placed) in [(3.0, true), (1.1, false)] {
            let border = boxed([-2.5, 0.0], [to, 4.0], false);
            for lp in turned(&opening) {
                let loops = vec![border.clone(), lp.clone()];
                let got = parted(loops, &flat, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert_eq!(got, placed.then(|| vec![vec![border.clone(), lp]]), "{to}");
            }
        }
    }

    /// One bad opening after several good ones: none is placed.
    #[test]
    fn a_late_opening_on_the_border_places_none() {
        let mut more: Vec<LoopRecord> = (0..6)
            .map(|k| 0.2 + 0.3 * f64::from(k))
            .map(|u| boxed([u, 1.0], [u + 0.1, 2.0], true))
            .collect();
        let want = vec![vec![0, 2, 3, 4, 5, 6, 7], vec![1]];
        assert_eq!(faces_of(&pieces_with(&more)), Some(want));
        more.push(sided(&[[1.95, 3.0], [1.97, 3.5], [2.0, 3.0], [1.97, 2.5]]));
        for lp in turned(&more.pop().unwrap()) {
            let all = pieces_with(&[&more[..], &[lp]].concat());
            assert_eq!(faces_of(&all), None);
        }
    }

    /// One closed spline of `n` straight spans round a circle about `(u, v)`.
    fn dense([u, v]: [f64; 2], r: f64, n: usize, opening: bool) -> LoopRecord {
        let at = |k: usize| {
            let (s, c) = scx_num::fmath::sin_cos(std::f64::consts::TAU * (k % n) as f64 / n as f64);
            [u + r * c, v + if opening { -r * s } else { r * s }]
        };
        let points = (0..=n).map(at).collect();
        let inner = (0..=n).map(|k| k as f64);
        let knots = [0.0].into_iter().chain(inner).chain([n as f64]).collect();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let curve = scx_nurbs::NurbsCurve::<2>::new(knots, points, None).unwrap();
        LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(std::sync::Arc::new(curve)),
                interval: Extent1d::new(0.0, n as f64).unwrap(),
            },
        )])
    }

    /// The work is paid before it is done: for many sides nowhere near the opening, and for the
    /// spans of a trim that is one use.
    #[test]
    fn the_places_of_the_openings_are_paid_for() {
        let opening = boxed([0.5, 1.0], [1.0, 2.0], true);
        let few = paid(&pieces_with(std::slice::from_ref(&opening)));
        // the far piece's top in 400 sides
        let mut far = vec![[3.0, 0.0], [5.0, 0.0]];
        far.extend((0..400).map(|k| [5.0 - 2.0 * f64::from(k) / 400.0, 4.0]));
        far.push([3.0, 4.0]);
        let near = boxed([0.0, 0.0], [2.0, 4.0], false);
        let many = paid(&[near, sided(&far), opening]);
        assert!(many >= few + 400, "{many} for {few}");
        // one use of 5,000 spans, as the border and as the opening
        let border = dense([10.0, 0.0], 3.0, 5_000, false);
        let hole = dense([10.0, 0.0], 1.0, 5_000, true);
        for (all, dense) in [
            ([border.clone(), boxed([9.0, -1.0], [11.0, 1.0], true)], 1),
            ([border, hole], 2),
        ] {
            assert_eq!(faces_of(&all), Some(vec![vec![0, 1]]));
            assert!(paid(&all) >= dense * 5_000);
        }
    }

    /// A stop set while the openings are placed ends the work.
    #[test]
    fn a_stop_ends_the_search_for_a_meeting() {
        // each with a slanted side along the border's, 3 long and 4e-4 off it: no box of the one is
        // clear of the other's until both are that small, so all of them take many seconds
        let c = 4.0 - 4e-4;
        let border = sided(&[[0.0, 0.0], [4.0, 0.0], [8.0, 4.0], [4.0, 4.0]]);
        let long = sided(&[[c + 0.5, 0.5], [4.5, 3.5], [c + 3.5, 3.5]]);
        let one = [border.clone(), long.clone()];
        assert_eq!(faces_of(&one), Some(vec![vec![0, 1]]));
        assert!(paid(&one) > 20_000);
        let all: Vec<LoopRecord> = (core::iter::once(border))
            .chain(core::iter::repeat_n(long, 20_000))
            .collect();
        let stop = Stop::new();
        std::thread::scope(|on| {
            on.spawn(|| {
                std::thread::sleep(core::time::Duration::from_millis(100));
                stop.set();
            });
            let got = parted(all, &wall(), &mut Budget::unlimited(), &stop);
            assert_eq!(got.err(), Some(InsertError::Stopped));
        });
    }
}
