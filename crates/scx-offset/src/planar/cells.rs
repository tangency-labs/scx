// Written for solidcorex. Apache-2.0.
//! The cells an arrangement parts a plane into, and how often each loop of it winds round each cell
//! (row `PF11837`).
//!
//! What stands above a plane winds round a point of it as often as its cut with the plane does: its
//! polygons close but for that cut, so every other side is there twice, once each way. So nothing above
//! the plane has to be looked at, neither a wall square to it nor one that leans a hair, and what does not reach
//! the plane changes nothing on it.
//!
//! The cut is read as [`super::arrange`] joined it. Every segment is a run of pieces there from its first
//! end to its last, however short it is, so a loop stays a loop, or is one point where all of it lies within the
//! zone of that. Crossing a piece changes a winding number by how often the segments run along it, and
//! the plane outside all of them has none. That tells every cell without a sample: no place in one is nearer to
//! the truth than another.
//!
//! Where the joining left pieces that cross, they are cut there first ([`super::Arranged::cells`]): all of them
//! are looked at, for the count of corners, sides and ways round is one of how they hang together and holds
//! for some drawings that cross, and for two parts that cross each other always (t2 1396M). Where some still
//! do, or the segments do not close, there are no such cells, and the arrangement is declined.

use std::cmp::Ordering;

use scx_base::union_find;
use scx_num::predicates::orient2d;

use super::{Budget, OffsetError, Point2, Stop, get, read, signed_area, wind_paid};

const ZERO: Point2 = Point2::new(0.0, 0.0);

/// The cells of some pieces, that outside all of them first.
pub(super) struct Cells {
    /// The cell to the left of each piece, and that to its right.
    beside: Vec<[usize; 2]>,
    /// Twice the area of each cell over the length of its outline: how wide a strip is, and the radius of
    /// a disc. A mean: a cell may be wider in one place and narrower in another.
    pub(super) width: Vec<f64>,
}

/// A way round one side of some pieces that hang together, the cell on its left.
struct Cycle {
    /// Its sides: twice the piece, and one more where it runs back along it.
    sides: Vec<usize>,
    pts: Vec<Point2>,
    area: f64,
    length: f64,
    lo: Point2,
    hi: Point2,
}

/// The sides leaving a corner at `v`, each with where it leads, counter-clockwise; `None` where two leave it
/// the same way.
fn fan(v: Point2, mut leaving: Vec<(usize, Point2)>) -> Option<Vec<usize>> {
    let back = |p: Point2| p.y < v.y || (p.y <= v.y && p.x < v.x);
    let order = |a: Point2, b: Point2| {
        back(a)
            .cmp(&back(b))
            .then_with(|| orient2d(v, a, b).reverse())
    };
    leaving.sort_by(|a, b| order(a.1, b.1));
    let same = |w: &[(usize, Point2)]| matches!(w, [a, b] if order(a.1, b.1) == Ordering::Equal);
    if leaving.windows(2).any(same) {
        return None;
    }
    Some(leaving.into_iter().map(|l| l.0).collect())
}

impl Cells {
    /// The cells of `pieces`, whose ends are the corners `ends` names, one place each and no two of which may
    /// meet elsewhere: that is not found out here, though `None` where it shows. Each piece is charged its two sides, and each part that hangs together the
    /// cells it may lie in.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn of(
        pieces: &[[Point2; 2]],
        ends: &[[usize; 2]],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, OffsetError> {
        read(budget, 2 * pieces.len(), stop)?;
        let count = ends.iter().flatten().max().map_or(0, |m| m + 1);
        let mut at = vec![ZERO; count];
        let mut leaving: Vec<Vec<(usize, Point2)>> = vec![Vec::new(); count];
        let mut part: Vec<usize> = (0..count).collect();
        for (k, (&[a, b], &[v, w])) in pieces.iter().zip(ends).enumerate() {
            for (v, p, side, to) in [(v, a, 2 * k, b), (w, b, 2 * k + 1, a)] {
                if let (Some(at), Some(l)) = (at.get_mut(v), leaving.get_mut(v)) {
                    *at = p;
                    l.push((side, to));
                }
            }
            union_find::join(&mut part, v, w);
        }
        // The side after each one, round the cell on its left, and the corner each leaves.
        let mut next = vec![0_usize; 2 * pieces.len()];
        let mut first: Vec<Option<usize>> = vec![None; count];
        let mut corners: Vec<usize> = vec![0; count];
        for (v, l) in leaving.into_iter().enumerate() {
            read(budget, l.len(), stop)?;
            let Some(round) = fan(get(&at, v, ZERO), l) else {
                return Ok(None);
            };
            let back = round.iter().cycle().skip(round.len().saturating_sub(1));
            for (&side, &to) in round.iter().zip(back) {
                if let Some(n) = next.get_mut(side ^ 1) {
                    *n = to;
                }
            }
            if round.is_empty() {
                continue;
            }
            let root = union_find::root(&mut part, v);
            if let (Some(n), Some(f)) = (corners.get_mut(root), first.get_mut(root)) {
                *n += 1;
                let left = |v: usize| {
                    let p = get(&at, v, ZERO);
                    (p.x, p.y)
                };
                // The leftmost corner of each part.
                if f.is_none_or(|f| left(v) < left(f)) {
                    *f = Some(v);
                }
            }
        }
        let from = |side: usize| {
            let [a, b] = get(pieces, side / 2, [ZERO; 2]);
            if side.is_multiple_of(2) { a } else { b }
        };
        let leaves = |side: usize| {
            let [v, w] = get(ends, side / 2, [0; 2]);
            if side.is_multiple_of(2) { v } else { w }
        };
        let mut on: Vec<Option<usize>> = vec![None; next.len()];
        let mut cycles: Vec<Cycle> = Vec::new();
        for start in 0..next.len() {
            if get(&on, start, None).is_some() {
                continue;
            }
            let (mut sides, mut side) = (Vec::new(), start);
            while let Some(o @ None) = on.get_mut(side) {
                *o = Some(cycles.len());
                sides.push(side);
                side = get(&next, side, start);
            }
            read(budget, sides.len(), stop)?;
            let pts: Vec<Point2> = sides.iter().map(|&s| from(s)).collect();
            let o = get(&pts, 0, ZERO);
            let near: Vec<Point2> = pts.iter().map(|&p| (p - o).to_point()).collect();
            let fold = |f: fn(f64, f64) -> f64, init: f64| {
                pts.iter().fold(Point2::new(init, init), |m, p| {
                    Point2::new(f(m.x, p.x), f(m.y, p.y))
                })
            };
            cycles.push(Cycle {
                area: signed_area(&near),
                length: sides
                    .iter()
                    .map(|&s| (from(s ^ 1) - from(s)).length())
                    .sum(),
                lo: fold(f64::min, f64::INFINITY),
                hi: fold(f64::max, f64::NEG_INFINITY),
                sides,
                pts,
            });
        }
        // Of the ways round each part one is round the outside: left of the side that leaves its leftmost
        // corner the farthest round.
        let mut outside: Vec<Option<usize>> = vec![None; cycles.len()];
        let mut ways: Vec<usize> = vec![0; count];
        let root_of = |part: &mut Vec<usize>, c: &Cycle| {
            let side = c.sides.first().copied().unwrap_or(0);
            let v = leaves(side);
            union_find::root(part, v)
        };
        for c in &cycles {
            let root = root_of(&mut part, c);
            if let Some(n) = ways.get_mut(root) {
                *n += 1;
            }
        }
        let mut sides_of: Vec<usize> = vec![0; count];
        let mut top: Vec<Option<usize>> = vec![None; count];
        read(budget, next.len(), stop)?;
        for side in 0..next.len() {
            let v = leaves(side);
            let root = union_find::root(&mut part, v);
            if let Some(n) = sides_of.get_mut(root) {
                *n += 1;
            }
            if get(&first, root, None) == Some(v)
                && let Some(t) = top.get_mut(root)
                && t.is_none_or(|t| orient2d(from(side), from(t ^ 1), from(side ^ 1)).is_gt())
            {
                *t = Some(side);
            }
        }
        for (root, t) in top.iter().enumerate() {
            let Some(side) = *t else { continue };
            // Pieces that do not cross part the plane by Euler's count.
            let [v, e, f] = [&corners, &sides_of, &ways].map(|n| get(n, root, 0));
            if v + f != e / 2 + 2 {
                return Ok(None);
            }
            if let Some(o) = get(&on, side, None).and_then(|c| outside.get_mut(c)) {
                *o = Some(root);
            }
        }
        // Each other way round is a cell, less the parts in it.
        let mut cell: Vec<usize> = vec![0; cycles.len()];
        let mut sizes: Vec<(f64, f64)> = vec![(f64::INFINITY, 0.0)];
        for ((c, out), id) in cycles.iter().zip(&outside).zip(&mut cell) {
            if out.is_none() {
                if c.area < -tol * c.length {
                    return Ok(None);
                }
                *id = sizes.len();
                sizes.push((c.area, c.length));
            }
        }
        for (i, (c, out)) in cycles.iter().zip(&outside).enumerate() {
            let Some(root) = *out else { continue };
            read(budget, cycles.len(), stop)?;
            let q = get(&first, root, None).map_or(ZERO, |v| get(&at, v, ZERO));
            let mut least: Option<(f64, usize)> = None;
            for ((d, other), &id) in cycles.iter().zip(&outside).zip(&cell) {
                let there = d.lo.x <= q.x && q.x <= d.hi.x && d.lo.y <= q.y && q.y <= d.hi.y;
                if other.is_some()
                    || !there
                    || root_of(&mut part, d) == root
                    || least.is_some_and(|l| l.0 <= d.area)
                {
                    continue;
                }
                if wind_paid(&d.pts, |p| *p, q, budget, stop)? != 0 {
                    least = Some((d.area, id));
                }
            }
            let id = least.map_or(0, |l| l.1);
            if let Some(o) = cell.get_mut(i) {
                *o = id;
            }
            if let Some(s) = sizes.get_mut(id) {
                *s = (s.0 + c.area, s.1 + c.length);
            }
        }
        let of = |side: usize| get(&on, side, None).map_or(0, |c| get(&cell, c, 0));
        Ok(Some(Self {
            beside: (0..pieces.len())
                .map(|k| [of(2 * k), of(2 * k + 1)])
                .collect(),
            width: sizes.iter().map(|&(a, l)| 2.0 * a / l).collect(),
        }))
    }

    /// The cell to the left of piece `k`, and that to its right.
    pub(super) fn beside(&self, k: usize) -> [usize; 2] {
        get(&self.beside, k, [0; 2])
    }

    /// How often each of `kinds` loops winds round each cell, where `steps` names for each piece the kinds that run
    /// along it and how often, against it counted less. `None` where some kind does not close. Each cell is charged
    /// the kinds, and each piece its steps and the kinds.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn wound(
        &self,
        steps: &[Vec<(usize, i32)>],
        kinds: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Vec<i32>>>, OffsetError> {
        let mut by: Vec<Vec<usize>> = vec![Vec::new(); self.width.len()];
        read(budget, self.beside.len() + by.len(), stop)?;
        for (k, sides) in self.beside.iter().enumerate() {
            for &c in sides {
                if let Some(b) = by.get_mut(c) {
                    b.push(k);
                }
            }
        }
        let mut round: Vec<Option<Vec<i32>>> = vec![None; by.len()];
        if let Some(outside) = round.first_mut() {
            *outside = Some(vec![0; kinds]);
        }
        let mut open = vec![0_usize];
        while let Some(c) = open.pop() {
            for &k in by.get(c).into_iter().flatten() {
                read(budget, kinds + 1, stop)?;
                let [left, right] = self.beside(k);
                let (to, way) = if c == right { (left, 1) } else { (right, -1) };
                let Some(mut there) = round.get(c).cloned().flatten() else {
                    continue;
                };
                for &(kind, n) in steps.get(k).into_iter().flatten() {
                    if let Some(t) = there.get_mut(kind) {
                        *t += way * n;
                    }
                }
                match round.get_mut(to) {
                    Some(Some(was)) if *was != there => return Ok(None),
                    Some(new @ None) => {
                        *new = Some(there);
                        open.push(to);
                    }
                    _ => {}
                }
            }
        }
        Ok(round.into_iter().collect())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::super::{Arranged, arrange};
    use super::*;

    /// Whether no two pieces meet but at an end of both, by each pair.
    fn embedded(made: &Arranged) -> bool {
        let all: Vec<_> = made
            .pieces
            .iter()
            .copied()
            .zip(made.ends.iter().copied())
            .collect();
        let mut pairs = (0..all.len()).flat_map(|i| (0..i).map(move |j| (i, j)));
        pairs.all(|(i, j)| {
            let ((p, v), (q, w)) = (all[i], all[j]);
            let on = |p: [Point2; 2], x: Point2| {
                let [lo, hi] = [f64::min, f64::max].map(|f| (f(p[0].x, p[1].x), f(p[0].y, p[1].y)));
                orient2d(p[0], p[1], x).is_eq()
                    && (lo.0..=hi.0).contains(&x.x)
                    && (lo.1..=hi.1).contains(&x.y)
            };
            let end = |p: [Point2; 2], v: [usize; 2], q: [Point2; 2], w: [usize; 2]| {
                (0..2).any(|k| !v.contains(&w[k]) && on(p, q[k]))
            };
            let parted = |p: [Point2; 2], q: [Point2; 2]| {
                let [a, b] = q.map(|x| orient2d(p[0], p[1], x));
                a.is_ne() && a == b.reverse()
            };
            let shared = v.iter().any(|v| w.contains(v));
            let crosses = !shared && parted(p, q) && parted(q, p);
            !(crosses || end(p, v, q, w) || end(q, w, p, v))
        })
    }

    /// The segments between the corners of each of `loops`, and which loop each is of.
    fn sides(loops: &[Vec<Point2>]) -> (Vec<[Point2; 2]>, Vec<usize>) {
        let of = |(i, l): (usize, &Vec<Point2>)| {
            let l = l.clone();
            (0..l.len()).map(move |j| ([l[j], l[(j + 1) % l.len()]], i))
        };
        loops.iter().enumerate().flat_map(of).unzip()
    }

    /// `loops` in one arrangement: whether it is told, and the winding numbers and width of each cell, by width. No
    /// pieces that are told cross.
    fn read_on(loops: &[Vec<Point2>]) -> Option<Vec<(f64, Vec<i32>)>> {
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let (segs, of) = sides(loops);
        let mut made = arrange(&segs, 1e-5, &mut all, &stop).unwrap();
        let cells = made.cells(1e-5, &mut all, &stop).unwrap()?;
        assert!(embedded(&made), "{loops:?}");
        let finite = |p: &Point2| p.x.is_finite() && p.y.is_finite();
        assert!(made.verts.iter().all(finite), "{loops:?}");
        let mut steps = vec![Vec::new(); made.pieces.len()];
        for r in made.runs {
            steps[r.piece].push((of[r.seg], if r.back { -1 } else { 1 }));
        }
        let round = cells.wound(&steps, loops.len(), &mut all, &stop).unwrap()?;
        let mut made: Vec<_> = cells.width.iter().copied().zip(round).collect();
        made.sort_by(|a, b| b.0.total_cmp(&a.0));
        Some(made)
    }

    /// Regular loops of `(x, y, radius, sides)`, as [`read_on`] reads them.
    fn told(loops: &[(f64, f64, f64, usize)]) -> Option<Vec<(f64, Vec<i32>)>> {
        let round = |&(x, y, r, n): &(f64, f64, f64, usize)| {
            let at = |j: usize| {
                let (s, c) = scx_num::fmath::sin_cos(std::f64::consts::TAU * j as f64 / n as f64);
                Point2::new(x + r * c, y + r * s)
            };
            (0..n).map(at).collect()
        };
        read_on(&loops.iter().map(round).collect::<Vec<_>>())
    }

    fn windings(loops: &[(f64, f64, f64, usize)]) -> Vec<Vec<i32>> {
        told(loops).unwrap().into_iter().map(|c| c.1).collect()
    }

    /// A loop in a loop, one across a side of it and one beside it; a ring of 600 sides under the zone in the
    /// inner one, and one all of whose corners are one place.
    #[test]
    fn each_cell_is_wound_by_the_loops_round_it() {
        let square = (0.0, 0.0, 10.0, 4);
        assert_eq!(windings(&[square]), [[0], [1]]);
        let made = windings(&[square, (0.0, 0.0, 3.0, 5)]);
        assert_eq!(made, [[0, 0], [1, 0], [1, 1]]);
        let made = windings(&[square, (30.0, 0.0, 3.0, 5)]);
        assert_eq!(made, [[0, 0], [1, 0], [0, 1]]);
        let mut made = windings(&[square, (5.0, 5.0, 1.0, 40)]);
        made.sort();
        assert_eq!(made, [[0, 0], [0, 1], [1, 0], [1, 1]]);
        let ring = [square, (0.0, 0.0, 3.0, 5), (0.1, 0.0, 9e-4, 600)];
        let made = told(&ring).unwrap();
        let last = made.last().unwrap();
        assert_eq!((made.len(), &last.1[..]), (4, &[1, 1, 1][..]));
        assert!((last.0 / 9e-4 - 1.0).abs() < 0.02, "{}", last.0);
        let made = windings(&[square, (0.1, 0.0, 4e-6, 50)]);
        assert_eq!(made, [[0, 0], [1, 0]]);
    }

    /// A loop through these corners, in tenths of the zone.
    fn small(corners: &[[i32; 2]]) -> Vec<Point2> {
        let at = |c: &[i32; 2]| Point2::new(f64::from(c[0]) * 1e-6, f64::from(c[1]) * 1e-6);
        corners.iter().map(at).collect()
    }

    /// Two triangles some zones across. Joined in this order a piece of the first crosses two of the second, and the
    /// count of corners, pieces and ways round holds all the same (t2 1396M). In the other order none
    /// does, nor with the second one well to the right.
    #[test]
    fn pieces_that_cross_unseen_by_the_count_are_cut() {
        let one = small(&[[-44, -39], [23, -17], [-56, 59]]);
        let two = small(&[[-53, -34], [73, -13], [-46, 59]]);
        let right = small(&[[127, -34], [253, -13], [134, 59]]);
        let stop = Stop::new();
        let across = [[0, 0], [0, 1], [0, 1], [1, 0], [1, 1]];
        for (loops, crosses, want) in [
            ([&one, &two], true, &across[..]),
            ([&two, &one], false, &across[..]),
            ([&one, &right], false, &[[0, 0], [0, 1], [1, 0]]),
        ] {
            let loops = loops.map(Clone::clone);
            let mut all = Budget::unlimited();
            let mut made = arrange(&sides(&loops).0, 1e-5, &mut all, &stop).unwrap();
            assert_eq!(embedded(&made), !crosses);
            let counted = Cells::of(&made.pieces, &made.ends, 1e-5, &mut all, &stop);
            assert!(counted.unwrap().is_some());
            assert_eq!(made.uncross(1e-5, &mut all, &stop), Ok(crosses));
            let mut round: Vec<Vec<i32>> =
                read_on(&loops).unwrap().into_iter().map(|c| c.1).collect();
            round.sort();
            assert_eq!(round, want);
        }
    }

    /// The joining may leave two pieces that cross and are parallel to rounding, whose determinant is none: a side
    /// joined to a line it nearly runs along. They are cut at a place where both are, and the cells are told.
    #[test]
    fn pieces_that_cross_all_but_parallel_are_cut_where_both_are() {
        let sets: [&[&[[i32; 2]]]; 2] = [
            &[
                &[[21, 1], [35, -38], [-56, 60]],
                &[[22, -13], [-7, 4], [8, -19], [-53, 45]],
            ],
            &[
                &[[-12, 43], [9, -24], [-29, 55], [20, -14]],
                &[[-17, 29], [10, -43], [-53, 58]],
            ],
        ];
        for set in sets {
            let loops: Vec<_> = set.iter().map(|l| small(l)).collect();
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            let mut made = arrange(&sides(&loops).0, 1e-5, &mut all, &stop).unwrap();
            assert_eq!(made.uncross(1e-5, &mut all, &stop), Ok(true));
            let finite = |p: &Point2| p.x.abs() < 1e-4 && p.y.abs() < 1e-4;
            assert!(made.verts.iter().all(finite), "{:?}", made.verts);
            assert!(read_on(&loops).is_some());
        }
    }

    /// Two to four loops of three to five corners drawn some zones across, or some of them wide, in any order: no
    /// pieces cross where cells are told, and all of these are.
    #[test]
    fn no_cells_are_told_of_pieces_that_cross() {
        let mut draw = scx_base::hash::Rng::new(1396);
        let mut some = move |n: usize| ((draw.next_f64() * n as f64) as usize).min(n - 1);
        let (mut told, mut crossed, mut unseen) = (0_u32, 0, 0);
        for _ in 0..LOOPS {
            let wide = [60, 60, 200, 3000][some(4)];
            let loops: Vec<Vec<Point2>> = (0..2 + some(3))
                .map(|_| {
                    let round: Vec<[i32; 2]> = (0..3 + some(3))
                        .map(|_| [0; 2].map(|_| some(2 * wide + 1) as i32 - wide as i32))
                        .collect();
                    small(&round)
                })
                .collect();
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            let made = arrange(&sides(&loops).0, 1e-5, &mut all, &stop).unwrap();
            if !embedded(&made) {
                crossed += 1;
                let counted = Cells::of(&made.pieces, &made.ends, 1e-5, &mut all, &stop);
                unseen += usize::from(counted.unwrap().is_some());
            }
            told += u32::from(read_on(&loops).is_some());
        }
        assert!(crossed > 50 && unseen > 5, "{crossed} {unseen}");
        assert_eq!(told, LOOPS);
    }

    /// How many sets of loops are drawn.
    const LOOPS: u32 = 5_000;

    /// Parts that have no corner in common: two squares that cross, one with a corner within a side of the other,
    /// and two along one line. Each part by itself is counted right, and the pieces are cut.
    #[test]
    fn parts_that_meet_are_cut_as_one() {
        let square = |x: f64, y: f64, r: f64| {
            [(-r, -r), (r, -r), (r, r), (-r, r)].map(|(p, q)| Point2::new(x + p, y + q))
        };
        let tip = [(1.0, 0.0), (3.0, -1.0), (3.0, 1.0), (2.5, 1.5)].map(|(x, y)| Point2::new(x, y));
        // Where they meet, and the pieces with those cut.
        for (other, pieces) in [
            (square(1.0, 1.0, 1.0), 12),
            (tip, 9),
            (square(1.5, 0.0, 0.5), 9),
            (square(5.0, 0.0, 1.0), 8),
        ] {
            let verts: Vec<Point2> = square(0.0, 0.0, 1.0).into_iter().chain(other).collect();
            let laid = (0..8).map(|i| (i, i, i / 4 * 4 + (i + 1) % 4)).collect();
            let mut made = Arranged::of(verts, laid, 0.0);
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            let counted = Cells::of(&made.pieces, &made.ends, 1e-5, &mut all, &stop);
            assert!(counted.unwrap().is_some());
            assert_eq!(embedded(&made), pieces == 8);
            for limit in [0, 15, 16, 20] {
                let mut again = Arranged::of(made.verts.clone(), Vec::new(), 0.0);
                again.pieces.clone_from(&made.pieces);
                again.ends.clone_from(&made.ends);
                let short = again.uncross(1e-5, &mut Budget::new(limit), &stop);
                assert_eq!(short, Err(OffsetError::Exhausted), "{limit}");
            }
            assert!(made.cells(1e-5, &mut all, &stop).unwrap().is_some());
            assert!(embedded(&made));
            assert_eq!(made.pieces.len(), pieces);
        }
    }

    /// Pieces that cross without a place there are no cells, nor is a loop that does not close wound.
    #[test]
    fn a_crossing_or_an_open_loop_is_declined() {
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let p = [(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)].map(|(x, y)| Point2::new(x, y));
        let ends = [[0, 1], [1, 2], [2, 3], [0, 3], [0, 2], [1, 3]];
        let mut cells = |ends: &[[usize; 2]]| {
            let pieces: Vec<_> = ends.iter().map(|e| e.map(|v| p[v])).collect();
            Cells::of(&pieces, ends, 1e-5, &mut all, &stop).unwrap()
        };
        assert!(cells(&ends).is_none());
        let open = cells(&ends[..2]).unwrap();
        let mut all = Budget::unlimited();
        let steps = vec![vec![(0, 1)]; 2];
        assert!(open.wound(&steps, 1, &mut all, &stop).unwrap().is_none());
        let mut short = Budget::new(3);
        let made = open.wound(&steps, 1, &mut short, &stop);
        assert!(matches!(made, Err(OffsetError::Exhausted)));
    }
}
