// Written for solidcorex. Apache-2.0.
//! Consistent winding of indexed source facets (the pin's `faceted_exchange::winding`, #27300).
//! Only an edge with exactly two uses joins two facets into one sheet.
//!
//! Deviations: the pin's `on_reverse` hook, called each time a facet's second and third corners
//! change places, is [`Oriented::reversed`]: per facet, whether they changed places in the end,
//! for the caller to swap corner attributes by. The facets are returned, not changed in place.

use crate::Map;
use crate::error::MeshRefusal;
use std::collections::hash_map::Entry;

type Tri = [u32; 3];
type Result<T> = core::result::Result<T, MeshRefusal>;

/// A side paired with no other side.
const UNPAIRED: u32 = u32::MAX;

fn edges([a, b, c]: Tri) -> [(u32, u32); 3] {
    [(a, b), (b, c), (c, a)]
}

/// Facets with each sheet wound one way, as [`orient_like_source`] gives them.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Oriented {
    /// The facets, in their source order.
    pub triangles: Vec<Tri>,
    /// Per facet: whether its second and third corners changed places, so that corner
    /// attributes given with the source facet (shading normals) change places with them.
    pub reversed: Vec<bool>,
    /// Whether every edge has two uses, running opposite ways, after the repair.
    pub closed: bool,
}

/// For side `k` of facet `i` (its `k`-th edge), the side it is paired with as `3 j + l`, or
/// [`UNPAIRED`]. An edge with a third use pairs none of its uses.
fn paired_sides(triangles: &[Tri]) -> Result<Vec<[u32; 3]>> {
    if triangles.len() > (u32::MAX / 3) as usize {
        return Err(MeshRefusal::Limit);
    }
    let mut links = vec![[UNPAIRED; 3]; triangles.len()];
    let sides = links.as_flattened_mut();
    // per edge (smaller corner first): its first side, or UNPAIRED after a third use
    let mut first_sides: Map<(u32, u32), u32> = Map::default();
    for (i, &t) in (0u32..).zip(triangles) {
        for (slot, (a, b)) in (0u32..).zip(edges(t)) {
            let current = 3 * i + slot;
            let first = match first_sides.entry((a.min(b), a.max(b))) {
                Entry::Vacant(entry) => {
                    entry.insert(current);
                    continue;
                }
                Entry::Occupied(entry) => entry.into_mut(),
            };
            if *first == UNPAIRED {
                continue;
            }
            let link = sides.get_mut(*first as usize).ok_or(MeshRefusal::Invalid)?;
            if *link == UNPAIRED {
                *link = current;
                *sides
                    .get_mut(current as usize)
                    .ok_or(MeshRefusal::Invalid)? = *first;
            } else {
                // A third use disconnects the first pair. Further uses stay unpaired.
                let second = std::mem::replace(link, UNPAIRED);
                *sides.get_mut(second as usize).ok_or(MeshRefusal::Invalid)? = UNPAIRED;
                *first = UNPAIRED;
            }
        }
    }
    Ok(links)
}

/// The facets with each sheet wound the way most of its source facets run. A sheet split
/// evenly keeps its first facet's way. A cavity whose first facet is given inverted so stays
/// a cavity, where winding a sheet by its first facet turns it outwards (#27300).
///
/// # Errors
///
/// [`MeshRefusal::Limit`] for more facets than sides can be numbered in a `u32`.
pub fn orient_like_source(triangles: &[Tri]) -> Result<Oriented> {
    orient_sheets(triangles.to_vec(), |_, sheet, reversed, _| {
        Ok(reversed > sheet.len() / 2)
    })
}

/// Wind each sheet as its first facet runs, then turn the whole sheet over where
/// `reverse_sheet` says so. It is given the facets, the sheet's facets (in walk order, for it
/// to reorder as it likes), how many of them the walk turned over, and whether every side of
/// the sheet has a partner.
pub(crate) fn orient_sheets(
    mut triangles: Vec<Tri>,
    mut reverse_sheet: impl FnMut(&[Tri], &mut [u32], usize, bool) -> Result<bool>,
) -> Result<Oriented> {
    let mut links = paired_sides(&triangles)?;
    let mut reversed = vec![false; triangles.len()];
    let mut seen = vec![false; triangles.len()];
    let mut stack = Vec::new();
    let mut sheet = Vec::new();
    let mut all_closed = !triangles.is_empty();
    for start in (0u32..).take(triangles.len()) {
        if std::mem::replace(
            seen.get_mut(start as usize).ok_or(MeshRefusal::Invalid)?,
            true,
        ) {
            continue;
        }
        let mut closed = true;
        let mut turned = 0;
        sheet.clear();
        stack.push(start);
        while let Some(i) = stack.pop() {
            sheet.push(i);
            let tri = *triangles.get(i as usize).ok_or(MeshRefusal::Invalid)?;
            let sides = *links.get(i as usize).ok_or(MeshRefusal::Invalid)?;
            for (edge, side) in edges(tri).into_iter().zip(sides) {
                if side == UNPAIRED {
                    closed = false;
                    continue;
                }
                let next = side / 3;
                let j = next as usize;
                let t = triangles.get_mut(j).ok_or(MeshRefusal::Invalid)?;
                let same = edges(*t).contains(&edge);
                if std::mem::replace(seen.get_mut(j).ok_or(MeshRefusal::Invalid)?, true) {
                    // Contradictory directions around a cycle cannot form a closed shell.
                    all_closed &= !same;
                    continue;
                }
                if same {
                    let [a, b, c] = *t;
                    *t = [a, c, b];
                    // the sides [ab, bc, ca] become [ac, cb, ba]
                    let l = links.get_mut(j).ok_or(MeshRefusal::Invalid)?;
                    let [ab, bc, ca] = *l;
                    *l = [ca, bc, ab];
                    let r = reversed.get_mut(j).ok_or(MeshRefusal::Invalid)?;
                    *r = !*r;
                    turned += 1;
                }
                stack.push(next);
            }
        }
        all_closed &= closed;
        if reverse_sheet(&triangles, &mut sheet, turned, closed)? {
            for &i in &sheet {
                let j = i as usize;
                let t = triangles.get_mut(j).ok_or(MeshRefusal::Invalid)?;
                let [a, b, c] = *t;
                *t = [a, c, b];
                let r = reversed.get_mut(j).ok_or(MeshRefusal::Invalid)?;
                *r = !*r;
            }
        }
    }
    Ok(Oriented {
        triangles,
        reversed,
        closed: all_closed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The pin's #27300 body: a cube of side 30 with a cavity of side 10 inside it, its
    /// facets wound outwards on the outer cube and inwards on the cavity.
    fn cube_with_cavity() -> (Vec<[f64; 3]>, Vec<Tri>) {
        let mut points = Vec::new();
        let mut faces = Vec::new();
        for (offset, lo, hi) in [(0, 0., 30.), (8, 10., 20.)] {
            points.extend((0..8).map(|i| [1, 2, 4].map(|bit| if i & bit == 0 { lo } else { hi })));
            for [a, b, c, d] in [
                [0, 2, 3, 1],
                [4, 5, 7, 6],
                [0, 1, 5, 4],
                [2, 6, 7, 3],
                [0, 4, 6, 2],
                [1, 3, 7, 5],
            ] {
                for [a, b, c] in [[a, b, c], [a, c, d]] {
                    faces.push(if offset == 0 {
                        [a, b, c]
                    } else {
                        [a, c, b].map(|v| v + offset)
                    });
                }
            }
        }
        (points, faces)
    }

    /// Six times the volume the facets enclose.
    fn volume6(points: &[[f64; 3]], faces: &[Tri]) -> f64 {
        faces
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| points[i as usize]);
                a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                    + a[2] * (b[0] * c[1] - b[1] * c[0])
            })
            .sum()
    }

    #[test]
    fn mesh_import_preserves_a_cavity_with_one_reversed_triangle() {
        // The pin's app test of the same name (#27300), at the level of the walk:
        // facet 12 is the cavity's first, 17 one inside its sheet.
        let (points, faces) = cube_with_cavity();
        for turned in [12, 17] {
            let mut given = faces.clone();
            given[turned].swap(1, 2);
            let oriented = orient_like_source(&given).unwrap();
            assert!(oriented.closed);
            assert_eq!(oriented.triangles, faces, "reversed facet {turned}");
            // The inner cube removes 10^3 from the outer 30^3.
            assert_eq!(volume6(&points, &oriented.triangles), 6. * 26_000.);
            for (i, r) in oriented.reversed.iter().enumerate() {
                assert_eq!(*r, i == turned, "facet {i}");
            }
        }
    }

    #[test]
    fn an_even_split_keeps_the_first_facets_way_and_a_third_use_pairs_nothing() {
        // Not upstream. Two facets over one edge, the second given the same way: one each.
        let two = orient_like_source(&[[0, 1, 2], [1, 0, 3]]).unwrap();
        assert_eq!(two.triangles, [[0, 1, 2], [1, 0, 3]]);
        assert!(!two.closed);
        let flip = orient_like_source(&[[0, 1, 2], [0, 1, 3]]).unwrap();
        assert_eq!(flip.triangles, [[0, 1, 2], [0, 3, 1]]);
        assert_eq!(flip.reversed, [false, true]);
        // Three facets on edge 0-1: none of them joins another, so none is turned.
        let fan = [[0, 1, 2], [0, 1, 3], [0, 1, 4]];
        let three = orient_like_source(&fan).unwrap();
        assert_eq!(three.triangles, fan);
        assert_eq!(three.reversed, [false; 3]);
        assert!(!three.closed);
        assert_eq!(
            orient_like_source(&[]).unwrap(),
            Oriented {
                triangles: Vec::new(),
                reversed: Vec::new(),
                closed: false
            }
        );
    }

    #[test]
    fn a_nonorientable_surface_is_not_closed() {
        // The pin's app test `mesh_winding_cannot_close_a_nonorientable_surface`: the
        // six-vertex projective plane. Each side belongs to two facets, but no winding makes
        // them all run opposite ways.
        let faces = [
            [0, 1, 2],
            [0, 1, 3],
            [0, 2, 4],
            [0, 3, 5],
            [0, 4, 5],
            [1, 2, 5],
            [1, 3, 4],
            [1, 4, 5],
            [2, 3, 4],
            [2, 3, 5],
        ];
        assert!(!orient_like_source(&faces).unwrap().closed);
    }
}
