// Written for solidcorex. Apache-2.0.
//! The box pairs one face pair is asked over (`super::pair`), kept as what they are: groups of
//! two lists, every box of one face's list against every box of the other's (the first face's
//! rest against the second's box, and each band's pieces against the other face's box less
//! that band). The corner holes, the strips past a joint's end and a vanishing face's run cut
//! each face's boxes alone ([`Asks::cut`]), so a group stays two lists through them. A cusp's
//! product cut ([`Asks::cut_product`]) parts a group into groups of two lists, each keeping
//! the group it came from.
//!
//! **The order.** The pairs were a list: each cut replaced a pair `(x, y)` by every piece of
//! `x` against every piece of `y`, the first face's outer. So a pair's place is its group,
//! then each level's index of its two boxes in turn, the first face's first: each box keeps
//! its path (its index in its group's list, then its index among the pieces of each cut), and
//! [`Asks::pairs`] yields the pairs in that order, the list's: by the group each came from,
//! then by the two paths taken level by level.
//!
//! **The sweep** (Ericson, *Real-Time Collision Detection*, 2005, §7.5: sort and sweep). Only
//! a pair whose images are within `reach` of each other along every axis is asked
//! (`super::boxes_apart`). Along one axis, the axis of the largest spread of the second
//! face's images in the group, the second face's boxes are sorted by their images' low ends;
//! for each box of the first face a binary search finds the ones whose low ends lie within
//! `reach` of its high end (the rounded gap rises with the low end), and of those the ones
//! `boxes_apart` does not part are formed. So the pairs formed are the list's pairs that
//! `boxes_apart` keeps, in the list's order, and their answers are the list's. A box whose
//! image is not had (or not finite) is apart from nothing.

use core::cmp::Ordering;

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::interval::Ivl;

/// One face's boxes in a group, each with its path ([`Asks`] module doc, "The order").
#[derive(Default, Clone)]
struct Side {
    boxes: Vec<Extent2d>,
    /// The paths, `depth` indices a box, one after another.
    paths: Vec<usize>,
}

impl Side {
    fn path(&self, i: usize, depth: usize) -> &[usize] {
        self.paths.get(i * depth..(i + 1) * depth).unwrap_or(&[])
    }
}

/// One group of two lists, every box of one against every box of the other, and the group
/// of [`Asks::new`] it came from.
struct Group {
    from: usize,
    sides: [Side; 2],
}

/// The box pairs of one face pair (module doc).
pub(super) struct Asks {
    groups: Vec<Group>,
    /// The indices in each box's path: one for its group's list, one a cut.
    depth: usize,
}

impl Asks {
    /// Groups of every box of the first list against every box of the second, in order.
    pub(super) fn new(groups: impl IntoIterator<Item = (Vec<Extent2d>, Vec<Extent2d>)>) -> Self {
        let side = |boxes: Vec<Extent2d>| Side {
            paths: (0..boxes.len()).collect(),
            boxes,
        };
        Self {
            groups: groups
                .into_iter()
                .enumerate()
                .map(|(from, (a, b))| Group {
                    from,
                    sides: [side(a), side(b)],
                })
                .collect(),
            depth: 1,
        }
    }

    /// Each box of face `k`'s lists replaced by its pieces `cut[k]` gives it, in order.
    pub(super) fn cut(&mut self, cut: [&dyn Fn(Extent2d) -> Vec<Extent2d>; 2]) {
        let depth = self.depth;
        for g in &mut self.groups {
            for (side, f) in g.sides.iter_mut().zip(cut) {
                let mut next = Side::default();
                for (i, &bx) in side.boxes.iter().enumerate() {
                    let path = side.path(i, depth);
                    for (j, piece) in f(bx).into_iter().enumerate() {
                        next.boxes.push(piece);
                        next.paths.extend_from_slice(path);
                        next.paths.push(j);
                    }
                }
                *side = next;
            }
        }
        self.depth += 1;
    }

    /// Each pair whose first box meets `pa` and second box meets `pb`, both with area,
    /// replaced by the first box's pieces outside `pa` against the second box, then the first
    /// box's part in `pa` against the second box's pieces outside `pb`, in place; every other
    /// pair kept (a product proved to meet only along a joint, `cusp::Taken`). A group parts
    /// into four: the first face's boxes clear of `pa` against all, those meeting it against
    /// the second face's clear of `pb`, and the two replacements against the second face's
    /// boxes meeting `pb`; the new level of the paths orders each pair's replacements.
    pub(super) fn cut_product(&mut self, pa: Extent2d, pb: Extent2d) {
        let depth = self.depth;
        let area = |b: &Extent2d| b.x_min() < b.x_max() && b.y_min() < b.y_max();
        let met = |bx: Extent2d, p: Extent2d| bx.intersect(p).filter(area);
        let mut groups = Vec::new();
        for g in core::mem::take(&mut self.groups) {
            let [a, b] = &g.sides;
            // each box with its path at the new level
            let push = |side: &mut Side, bx: Extent2d, path: &[usize], at: usize| {
                side.boxes.push(bx);
                side.paths.extend_from_slice(path);
                side.paths.push(at);
            };
            let [mut a_clear, mut a_met, mut a_out, mut a_in]: [Side; 4] = Default::default();
            for (i, &x) in a.boxes.iter().enumerate() {
                let path = a.path(i, depth);
                match met(x, pa) {
                    Some(xi) => {
                        push(&mut a_met, x, path, 0);
                        let pieces = super::corner::less(x, pa);
                        let n = pieces.len();
                        for (j, piece) in pieces.into_iter().enumerate() {
                            push(&mut a_out, piece, path, j);
                        }
                        push(&mut a_in, xi, path, n);
                    }
                    None => push(&mut a_clear, x, path, 0),
                }
            }
            let [mut b_all, mut b_clear, mut b_met, mut b_out]: [Side; 4] = Default::default();
            for (i, &y) in b.boxes.iter().enumerate() {
                let path = b.path(i, depth);
                push(&mut b_all, y, path, 0);
                if met(y, pb).is_some() {
                    push(&mut b_met, y, path, 0);
                    for (l, piece) in super::corner::less(y, pb).into_iter().enumerate() {
                        push(&mut b_out, piece, path, l);
                    }
                } else {
                    push(&mut b_clear, y, path, 0);
                }
            }
            for sides in [
                [a_clear, b_all],
                [a_met, b_clear],
                [a_out, b_met.clone()],
                [a_in, b_out],
            ] {
                if sides.iter().all(|s| !s.boxes.is_empty()) {
                    groups.push(Group {
                        from: g.from,
                        sides,
                    });
                }
            }
        }
        self.groups = groups;
        self.depth += 1;
    }

    /// The order of the pair of box `i` of group `g`'s first face and box `j` of its second
    /// (module doc, "The order"): the group it came from, then the two paths level by level.
    fn order(
        &self,
        (g, i, j): (usize, usize, usize),
        (h, k, l): (usize, usize, usize),
    ) -> Ordering {
        let (Some(s), Some(t)) = (self.groups.get(g), self.groups.get(h)) else {
            return Ordering::Equal;
        };
        let depth = self.depth;
        let [sa, sb] = &s.sides;
        let [ta, tb] = &t.sides;
        let (pa, pb) = (sa.path(i, depth), sb.path(j, depth));
        let (qa, qb) = (ta.path(k, depth), tb.path(l, depth));
        s.from.cmp(&t.from).then_with(|| {
            pa.iter()
                .zip(pb)
                .flat_map(|(x, y)| [*x, *y])
                .cmp(qa.iter().zip(qb).flat_map(|(x, y)| [*x, *y]))
        })
    }

    /// Whether some pair has face `k`'s box where `moves` holds.
    pub(super) fn any_on(&self, k: usize, moves: impl Fn(Extent2d) -> bool) -> bool {
        self.groups.iter().any(|g| {
            g.sides.iter().all(|s| !s.boxes.is_empty())
                && g.sides
                    .get(k)
                    .is_some_and(|s| s.boxes.iter().any(|&bx| moves(bx)))
        })
    }

    /// The first pair in order: of each group with both, its first box of each face (each
    /// face's boxes are kept in their paths' order), the least of those.
    pub(super) fn first(&self) -> Option<(Extent2d, Extent2d)> {
        let g = (0..self.groups.len())
            .filter(|&g| {
                self.groups
                    .get(g)
                    .is_some_and(|x| x.sides.iter().all(|s| !s.boxes.is_empty()))
            })
            .min_by(|&g, &h| self.order((g, 0, 0), (h, 0, 0)))?;
        let [a, b] = &self.groups.get(g)?.sides;
        Some((*a.boxes.first()?, *b.boxes.first()?))
    }

    /// Every pair whose images are not apart (`super::boxes_apart`), in order (module doc),
    /// each face's boxes' images read through `image` (face, box).
    pub(super) fn pairs(
        &self,
        reach: f64,
        mut image: impl FnMut(usize, Extent2d) -> Option<Extent3d>,
    ) -> Vec<(Extent2d, Extent2d)> {
        let mut found: Vec<(usize, usize, usize)> = Vec::new();
        for (g, Group { sides: [a, b], .. }) in self.groups.iter().enumerate() {
            if a.boxes.is_empty() || b.boxes.is_empty() {
                continue;
            }
            let ia: Vec<Option<Extent3d>> = a.boxes.iter().map(|&x| image(0, x)).collect();
            let ib: Vec<Option<Extent3d>> = b.boxes.iter().map(|&x| image(1, x)).collect();
            let axis = widest(&ib);
            // A finite image's extent along the axis; `None` for an image not had or not finite,
            // which the sweep does not order.
            let span = |e: Option<Extent3d>| {
                let e = e?;
                let (lo, hi) = (e.min(), e.max());
                let s = match axis {
                    0 => (lo.x, hi.x),
                    1 => (lo.y, hi.y),
                    _ => (lo.z, hi.z),
                };
                (s.0.is_finite() && s.1.is_finite()).then_some(s)
            };
            let mut sorted: Vec<(f64, usize)> = Vec::new();
            let mut unswept: Vec<usize> = Vec::new();
            for (j, &e) in ib.iter().enumerate() {
                match span(e) {
                    Some((lo, _)) => sorted.push((lo, j)),
                    None => unswept.push(j),
                }
            }
            sorted.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            let image_b = |j: usize| ib.get(j).copied().flatten();
            for (i, &e) in ia.iter().enumerate() {
                let near = match span(e) {
                    Some((_, hi)) => {
                        sorted.partition_point(|s| (Ivl::from(s.0) - Ivl::from(hi)).lo <= reach)
                    }
                    None => sorted.len(),
                };
                let kept = sorted
                    .get(..near)
                    .unwrap_or(&[])
                    .iter()
                    .map(|s| s.1)
                    .chain(unswept.iter().copied())
                    .filter(|&j| !super::boxes_apart(e, image_b(j), reach));
                found.extend(kept.map(|j| (g, i, j)));
            }
        }
        found.sort_by(|&x, &y| self.order(x, y));
        found
            .into_iter()
            .filter_map(|(g, i, j)| {
                let [a, b] = &self.groups.get(g)?.sides;
                Some((*a.boxes.get(i)?, *b.boxes.get(j)?))
            })
            .collect()
    }
}

/// The axis (0, 1, 2) along which `boxes` spread widest; the first where none is had.
fn widest(boxes: &[Option<Extent3d>]) -> usize {
    let mut hull = Hull3d::EMPTY;
    for &e in boxes.iter().flatten() {
        hull.add_extent(e);
    }
    let wide = (hull.finish()).map_or([0.0; 3], |b| [b.x_length(), b.y_length(), b.z_length()]);
    (0..3)
        .max_by(|&x, &y| {
            let w = |k: usize| wide.get(k).copied().unwrap_or(0.0);
            w(x).total_cmp(&w(y)).then(y.cmp(&x))
        })
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use scx_num::vector3d::Point3;

    use super::*;

    fn uv(x0: f64, x1: f64) -> Extent2d {
        Extent2d::from_bounds(x0, 0.0, x1, 1.0).unwrap()
    }

    /// The image of a uv box `[x0, x1] x [0, 1]`: the segment along x at height 0.
    fn image(bx: Extent2d) -> Option<Extent3d> {
        Extent3d::from_corners(
            Point3::new(bx.x_min(), 0.0, 0.0),
            Point3::new(bx.x_max(), 0.0, 0.0),
        )
    }

    /// The list the pairs were: each cut replaces a pair by its boxes' pieces' product, the
    /// first face's outer.
    fn listed(
        groups: &[(Vec<Extent2d>, Vec<Extent2d>)],
        cuts: &[[&dyn Fn(Extent2d) -> Vec<Extent2d>; 2]],
    ) -> Vec<(Extent2d, Extent2d)> {
        let mut list: Vec<(Extent2d, Extent2d)> = groups
            .iter()
            .flat_map(|(a, b)| a.iter().flat_map(move |&x| b.iter().map(move |&y| (x, y))))
            .collect();
        for [fa, fb] in cuts {
            list = list
                .iter()
                .flat_map(|&(x, y)| {
                    let ys = fb(y);
                    fa(x)
                        .into_iter()
                        .flat_map(move |x| ys.clone().into_iter().map(move |y| (x, y)))
                })
                .collect();
        }
        list
    }

    /// The pairs formed are the list's pairs whose images are not apart, in the list's order,
    /// through two-sided and one-sided cuts.
    #[test]
    fn swept_pairs_are_the_lists_survivors_in_its_order() {
        let groups = vec![
            (vec![uv(0.0, 4.0), uv(10.0, 14.0)], vec![uv(0.0, 20.0)]),
            (
                vec![uv(2.0, 3.0), uv(11.0, 12.0)],
                vec![uv(0.0, 1.5), uv(5.0, 6.0), uv(11.5, 13.0)],
            ),
        ];
        let halves = |bx: Extent2d| {
            let m = bx.mid().x;
            vec![uv(bx.x_min(), m), uv(m, bx.x_max())]
        };
        let whole = |bx: Extent2d| vec![bx];
        let thirds = |bx: Extent2d| {
            let w = (bx.x_max() - bx.x_min()) / 3.0;
            (0..3)
                .map(|k| {
                    uv(
                        bx.x_min() + w * f64::from(k),
                        bx.x_min() + w * f64::from(k + 1),
                    )
                })
                .collect()
        };
        let cuts: [[&dyn Fn(Extent2d) -> Vec<Extent2d>; 2]; 3] =
            [[&halves, &thirds], [&whole, &halves], [&thirds, &whole]];
        let mut asks = Asks::new(groups.clone());
        for c in cuts {
            asks.cut(c);
        }
        let reach = 0.25;
        let apart = |x: Extent2d, y: Extent2d| super::super::boxes_apart(image(x), image(y), reach);
        let want: Vec<_> = listed(&groups, &cuts)
            .into_iter()
            .filter(|&(x, y)| !apart(x, y))
            .collect();
        let got = asks.pairs(reach, |_, bx| image(bx));
        assert!(!want.is_empty());
        assert_eq!(got.len(), want.len());
        assert!(
            got.iter()
                .zip(&want)
                .all(|(g, w)| g.0.are_same(&w.0) && g.1.are_same(&w.1))
        );
        assert!(got.len() < listed(&groups, &cuts).len());
        assert!(asks.first().is_some_and(|(x, _)| x.mid().x < 1.0));
    }

    /// A product cut between two one-sided cuts gives the list's pairs, in the list's order:
    /// each pair whose boxes meet both regions replaced in place by the first box's pieces
    /// outside its region against the second box, then its part inside against the second's
    /// pieces outside.
    #[test]
    fn a_product_cut_keeps_the_lists_pairs_in_its_order() {
        let groups = vec![
            (vec![uv(0.0, 4.0), uv(10.0, 14.0)], vec![uv(0.0, 20.0)]),
            (vec![uv(2.0, 3.0)], vec![uv(0.0, 1.5), uv(5.0, 6.0)]),
        ];
        let halves = |bx: Extent2d| {
            let m = bx.mid().x;
            vec![uv(bx.x_min(), m), uv(m, bx.x_max())]
        };
        let whole = |bx: Extent2d| vec![bx];
        let (pa, pb) = (uv(1.0, 3.0), uv(4.0, 12.0));
        let area = |b: &Extent2d| b.x_min() < b.x_max() && b.y_min() < b.y_max();
        let mut want = listed(&groups, &[[&halves, &whole]]);
        want = want
            .iter()
            .flat_map(|&(x, y)| match (x.intersect(pa), y.intersect(pb)) {
                (Some(xi), Some(yi)) if area(&xi) && area(&yi) => {
                    let mut out: Vec<(Extent2d, Extent2d)> = super::super::corner::less(x, pa)
                        .into_iter()
                        .map(|xr| (xr, y))
                        .collect();
                    out.extend(
                        super::super::corner::less(y, pb)
                            .into_iter()
                            .map(|yr| (xi, yr)),
                    );
                    out
                }
                _ => vec![(x, y)],
            })
            .collect();
        want = want
            .iter()
            .flat_map(|&(x, y)| halves(y).into_iter().map(move |y| (x, y)))
            .collect();
        let mut asks = Asks::new(groups);
        asks.cut([&halves, &whole]);
        asks.cut_product(pa, pb);
        asks.cut([&whole, &halves]);
        // no image is had, so no pair is apart: every pair, in order
        let got = asks.pairs(0.0, |_, _| None);
        assert_eq!(got.len(), want.len());
        assert!(
            got.iter()
                .zip(&want)
                .all(|(g, w)| g.0.are_same(&w.0) && g.1.are_same(&w.1))
        );
        assert!(
            asks.first()
                .zip(want.first())
                .is_some_and(|(g, w)| g.0.are_same(&w.0) && g.1.are_same(&w.1))
        );
    }
}
