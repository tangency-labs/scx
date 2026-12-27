// Written for solidcorex. Apache-2.0.
//! Loops of one face that touch at a vertex: a hole whose rim touches the face's outer loop at
//! one point, or two holes that touch each other. Some systems write each as a bound of its
//! own. ISO 10303-42 has the distinct bounds of a face share no vertex (`face`, informal
//! proposition 2), and an edge loop may pass through a vertex twice (`edge_loop`): its form of
//! such a face is one loop through the vertex twice. The kernel's is the same: it takes no face
//! whose loops share a vertex (`VertexOnTwoLoops`) and takes the one loop.
//!
//! Where two loops each pass once through a vertex and no other loop does, the face lies in two
//! corners there: between the first loop's way in and the second's way out, and between the
//! second's way in and the first's way out (each loop runs with the face on its left). The one
//! loop that bounds the same region runs along the first loop to the vertex, round the second,
//! and on along the first. The uses alone decide it: no direction is measured, so a rim tangent
//! to the edge it touches (the usual case) is read like any other.
//!
//! Loops joined this way stay one connected boundary only while they touch as a tree. Two loops
//! that touch at two vertices, or a ring of loops each touching the next, cut the face in two,
//! which is two faces and not one loop. Where three or more passes meet at one vertex, which way
//! in goes with which way out depends on how the loops lie round it. Such loops are left as
//! written ([`Joins::left`]), and the build refuses them as before.
//!
//! The pin's `assembly::touching::join`, ported as it is.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::{EdgeId, FaceRecord, LoopRecord, ShellId, UseGeom, VertexId};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

/// A use of a loop: the loop, and the use's position in it.
pub(super) type At = (usize, usize);

/// What [`join`] makes of a face's loops.
#[derive(Debug, Default, PartialEq, Eq)]
pub(super) struct Joins<V> {
    /// Each loop made of several: the loop that stays (the face's outer loop where it is one of
    /// them, else the first of them) and its uses in order.
    pub(super) walks: Vec<(usize, Vec<At>)>,
    /// Per loop, whether it is now part of another.
    pub(super) gone: Vec<bool>,
    /// The vertices at which loops touch and are left as written, in ascending order.
    pub(super) left: Vec<V>,
}

/// The face's loops that touch at one vertex, joined into one loop through it (see the
/// module's notes). `starts` gives, per loop, the vertex each of its uses starts at; `outer` is
/// the face's outer loop; `sound` says, per loop, that it runs the way its place in the face
/// has it run (the outer loop round its region, the others round their holes): only such loops
/// are joined; `same_place` says that two uses that start at one vertex start at one place of
/// the face's uv too (not a period apart).
pub(super) fn join<V: Ord + Copy>(
    starts: &[Vec<V>],
    outer: Option<usize>,
    sound: &[bool],
    same_place: &dyn Fn(At, At) -> bool,
) -> Joins<V> {
    let count = starts.len();
    let mut joins = Joins {
        walks: Vec::new(),
        gone: vec![false; count],
        left: Vec::new(),
    };
    // Each vertex's passes: the uses that start at it.
    let mut passes: BTreeMap<V, Vec<At>> = BTreeMap::new();
    for (l, vs) in starts.iter().enumerate() {
        for (k, &v) in vs.iter().enumerate() {
            passes.entry(v).or_default().push((l, k));
        }
    }
    // The loops that touch, as sets; a set with a touch that cannot be joined is left whole.
    let mut parent: Vec<usize> = (0..count).collect();
    let mut blocked = vec![false; count];
    let mut partner: BTreeMap<At, At> = BTreeMap::new();
    let mut touches: Vec<(V, usize)> = Vec::new();
    let is_sound = |l: usize| sound.get(l).copied().unwrap_or(false);
    for (&v, at) in &passes {
        let Some(&(first, _)) = at.first() else {
            continue;
        };
        if at.iter().all(|&(l, _)| l == first) {
            continue;
        }
        touches.push((v, first));
        let pair = match at.as_slice() {
            &[a, b] if is_sound(a.0) && is_sound(b.0) && same_place(a, b) => Some((a, b)),
            _ => None,
        };
        // A touch between two loops already joined another way closes a ring of loops.
        let ring = pair.is_some_and(|(a, b)| {
            union_find::root(&mut parent, a.0) == union_find::root(&mut parent, b.0)
        });
        let root = union_find::root(&mut parent, first);
        for &(l, _) in at {
            let other = union_find::root(&mut parent, l);
            if other != root {
                let was = blocked.get(other).copied().unwrap_or(false);
                if let Some(slot) = parent.get_mut(other) {
                    *slot = root;
                }
                if was && let Some(slot) = blocked.get_mut(root) {
                    *slot = true;
                }
            }
        }
        match pair {
            Some((a, b)) if !ring => {
                partner.insert(a, b);
                partner.insert(b, a);
            }
            _ => {
                if let Some(slot) = blocked.get_mut(root) {
                    *slot = true;
                }
            }
        }
    }
    if touches.is_empty() {
        return joins;
    }
    for (v, l) in touches {
        let root = union_find::root(&mut parent, l);
        if blocked.get(root).copied().unwrap_or(false) {
            joins.left.push(v);
        }
    }
    // Each set that can be joined, walked from the loop that stays: along a loop, and at a use
    // whose start another loop of the set touches, round that loop first (and round the loops
    // that one touches, likewise) before the use itself.
    let mut stays: BTreeMap<usize, usize> = BTreeMap::new();
    for l in 0..count {
        let root = union_find::root(&mut parent, l);
        if blocked.get(root).copied().unwrap_or(false) {
            continue;
        }
        let stay = stays.entry(root).or_insert(l);
        if outer == Some(l) {
            *stay = l;
        }
    }
    let mut visited = vec![false; count];
    for &stay in stays.values() {
        let mut walk: Vec<At> = Vec::new();
        // (loop, the position its walk starts at, how many of its uses are walked).
        let mut stack: Vec<(usize, usize, usize)> = vec![(stay, 0, 0)];
        if let Some(slot) = visited.get_mut(stay) {
            *slot = true;
        }
        while let Some((l, from, mut done)) = stack.pop() {
            let n = starts.get(l).map_or(0, Vec::len);
            while done < n {
                // Round the loop from `from`: `from` and `done` are both under `n`.
                let round = from + done;
                let at = (l, if round < n { round } else { round - n });
                if let Some(&(other, position)) = partner.get(&at)
                    && let Some(seen) = visited.get_mut(other)
                    && !*seen
                {
                    *seen = true;
                    stack.push((l, from, done));
                    stack.push((other, position, 0));
                    break;
                }
                walk.push(at);
                done += 1;
            }
        }
        if walk.iter().any(|&(l, _)| l != stay) {
            for &(l, _) in &walk {
                if l != stay
                    && let Some(slot) = joins.gone.get_mut(l)
                {
                    *slot = true;
                }
            }
            joins.walks.push((stay, walk));
        }
    }
    joins
}

/// A face's written loops `records` on `surface` (its sides `sides`, its outer loop `outer`)
/// with the loops that touch at one vertex joined into one loop through it ([`join`]):
/// whether any were. A loop is sound where it alone bounds a region and is the outer loop, or
/// alone bounds none and is not. Two uses at one vertex start at one place where they are less
/// than half a period apart in each periodic direction (the pin's test; across a direction
/// with no period one vertex is one place).
pub(super) fn join_touching(
    surface: &Surface,
    sides: [ShellId; 2],
    ends: &BTreeMap<EdgeId, [VertexId; 2]>,
    outer: Option<usize>,
    records: &mut Vec<LoopRecord>,
) -> bool {
    let Some(starts) = records
        .iter()
        .map(|r| {
            r.uses
                .iter()
                .map(|u| {
                    let [a, z] = *ends.get(&u.edge)?;
                    Some(if u.sense == Sense::Forward { a } else { z })
                })
                .collect::<Option<Vec<VertexId>>>()
        })
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    // Most faces have no vertex on two loops: nothing more is asked of them.
    let mut first: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut touch = false;
    for (l, vs) in starts.iter().enumerate() {
        for v in vs.iter().copied().collect::<BTreeSet<_>>() {
            touch |= *first.entry(v).or_insert(l) != l;
        }
    }
    if !touch {
        return false;
    }
    let sound: Vec<bool> = records
        .iter()
        .enumerate()
        .map(|(i, r)| {
            FaceRecord::new(surface.clone(), sides, vec![r.clone()]).is_bounded_region()
                == Some(outer == Some(i))
        })
        .collect();
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let place = |(l, k): At| -> Option<Point2> {
        let u = records.get(l)?.uses.get(k)?;
        Some(match &u.geom {
            UseGeom::Pcurve { curve, interval } => curve.point(match u.sense {
                Sense::Forward => interval.min(),
                Sense::Reversed => interval.max(),
            }),
            UseGeom::Point(p) => *p,
        })
    };
    let same_place = |a: At, b: At| {
        let (Some(p), Some(q)) = (place(a), place(b)) else {
            return false;
        };
        let apart = |d: f64, period: Option<f64>| period.is_some_and(|t| d.abs() >= 0.5 * t);
        !(apart(p.x - q.x, periods[0]) || apart(p.y - q.y, periods[1]))
    };
    let joins = join(&starts, outer, &sound, &same_place);
    if joins.walks.is_empty() {
        return false;
    }
    let mut out: Vec<Option<LoopRecord>> = records.drain(..).map(Some).collect();
    let mut made: BTreeMap<usize, LoopRecord> = BTreeMap::new();
    for (stay, walk) in &joins.walks {
        let uses = walk
            .iter()
            .filter_map(|&(l, k)| {
                out.get(l)
                    .and_then(Option::as_ref)
                    .and_then(|r| r.uses.get(k))
                    .cloned()
            })
            .collect();
        made.insert(*stay, LoopRecord::new(uses));
    }
    for (l, slot) in out.iter_mut().enumerate() {
        if let Some(r) = made.remove(&l) {
            *slot = Some(r);
        } else if joins.gone.get(l).copied().unwrap_or(false) {
            *slot = None;
        }
    }
    records.extend(out.into_iter().flatten());
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all(_: At, _: At) -> bool {
        true
    }

    /// The vertices a walk passes, in order.
    fn route(starts: &[Vec<u32>], walk: &[At]) -> Vec<u32> {
        walk.iter()
            .filter_map(|&(l, k)| starts.get(l).and_then(|s| s.get(k)).copied())
            .collect()
    }

    fn walk_of(joins: &Joins<u32>, i: usize) -> &[At] {
        joins.walks.get(i).map_or(&[][..], |w| w.1.as_slice())
    }

    /// A hole that touches the outer loop at one vertex is walked between the two outer uses
    /// that meet there, from its use that starts at the vertex.
    #[test]
    fn a_hole_touching_the_outer_loop_is_walked_at_the_vertex() {
        let starts = vec![vec![1, 2, 3, 4], vec![7, 3, 8]];
        let joins = join(&starts, Some(0), &[true, true], &all);
        assert_eq!(
            joins.walks,
            vec![(
                0,
                vec![(0, 0), (0, 1), (1, 1), (1, 2), (1, 0), (0, 2), (0, 3)]
            )]
        );
        assert_eq!(route(&starts, walk_of(&joins, 0)), [1, 2, 3, 8, 7, 3, 4]);
        assert_eq!(joins.gone, [false, true]);
        assert!(joins.left.is_empty());
        // The outer loop stays whichever is written first, and loops apart stay as written.
        let starts = vec![vec![7, 3, 8], vec![20, 21], vec![1, 2, 3, 4]];
        let joins = join(&starts, Some(2), &[true; 3], &all);
        assert_eq!(
            joins.walks,
            vec![(
                2,
                vec![(2, 0), (2, 1), (0, 1), (0, 2), (0, 0), (2, 2), (2, 3)]
            )]
        );
        assert_eq!(joins.gone, [true, false, false]);
    }

    /// Loops that touch as a chain (the outer loop, a hole on it, a hole on that hole) are one
    /// loop; two holes that touch away from the outer loop are one inner loop, the first.
    #[test]
    fn loops_that_touch_as_a_tree_are_one_loop() {
        let starts = vec![vec![1, 2, 3], vec![2, 5, 6], vec![6, 9]];
        let joins = join(&starts, Some(0), &[true; 3], &all);
        assert_eq!(joins.walks.len(), 1);
        assert_eq!(route(&starts, walk_of(&joins, 0)), [1, 2, 5, 6, 9, 6, 2, 3]);
        assert_eq!(joins.gone, [false, true, true]);
        let starts = vec![vec![1, 2, 3], vec![10, 11], vec![11, 12]];
        let joins = join(&starts, Some(0), &[true; 3], &all);
        assert_eq!(joins.walks, vec![(1, vec![(1, 0), (2, 0), (2, 1), (1, 1)])]);
        assert_eq!(joins.gone, [false, false, true]);
    }

    /// What is not one loop is left as written, with the vertices it touches at: two loops that
    /// touch at two vertices, a ring of three loops, three passes at one vertex, a loop that
    /// runs the wrong way, and two uses a period apart; a loop joined to any of them too.
    #[test]
    fn loops_that_cut_the_face_or_meet_three_at_a_vertex_are_left() {
        let none = |joins: &Joins<u32>, left: &[u32]| {
            assert!(joins.walks.is_empty(), "{joins:?}");
            assert!(joins.gone.iter().all(|g| !g), "{joins:?}");
            assert_eq!(joins.left, left);
        };
        let two = [vec![1, 2, 3, 4], vec![2, 9, 4]];
        none(&join(&two, Some(0), &[true; 2], &all), &[2, 4]);
        let ring = [vec![1, 2, 3], vec![2, 5, 6], vec![6, 3]];
        none(&join(&ring, Some(0), &[true; 3], &all), &[2, 3, 6]);
        let three = [vec![1, 2, 3], vec![2, 5], vec![2, 6]];
        none(&join(&three, Some(0), &[true; 3], &all), &[2]);
        let wrong = [vec![1, 2, 3], vec![2, 5], vec![5, 6]];
        none(&join(&wrong, Some(0), &[true, true, false], &all), &[2, 5]);
        let apart = [vec![1, 2, 3], vec![2, 5]];
        none(&join(&apart, Some(0), &[true; 2], &|_, _| false), &[2]);
        // A loop through one of its own vertices twice (a seam's ends) touches no other loop.
        let seam = [vec![1, 2, 1, 3], vec![7, 8]];
        none(&join(&seam, Some(0), &[true; 2], &all), &[]);
        // Beside loops left as written, others are still joined.
        let mixed = [vec![1, 2, 3, 4], vec![2, 9, 4], vec![20, 21], vec![21, 22]];
        let joins = join(&mixed, Some(0), &[true; 4], &all);
        assert_eq!(joins.walks, vec![(2, vec![(2, 0), (3, 0), (3, 1), (2, 1)])]);
        assert_eq!(joins.left, [2, 4]);
    }
}
