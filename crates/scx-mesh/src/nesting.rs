// Written for solidcorex. Apache-2.0.
//! Whether a closed shell of a mesh crosses another one, and which vertex speaks for it when it
//! does not (the pin's `mesh_reduce::nesting`, #34327).
//!
//! One point of a shell speaks for all of it only when its surface crosses no other. Walking on
//! a shell from a place inside another to one outside it goes over a line where the two meet
//! (points alone do not part a closed surface). So the shells cross exactly when, beside the
//! lines where they meet, the first is somewhere inside the other and somewhere outside it.
//! [`beside`] reads that for one triangle of each, on exact signs. Surfaces that only touch, at
//! points, along edges or on whole triangles, are on one side only beside the contact, or lie on
//! each other, and do not cross.
//!
//! **How deep.** Coordinates stand for places within the resolution, and those of a file that
//! rounded them for places within its rounding ([`TriMesh::accuracy`]). A pair of triangles is a
//! crossing when no move as short as that ([`Slack::deep`]) takes the two apart
//! ([`depth`]). One that is shallower tells no side ([`Beside::shallow`]), and neither does
//! a contact: every vertex clear of the other shell then has to say the same
//! ([`crate::joined`]). The pin allows every mesh the rounding of a text file, about 1.7e-3, and
//! so takes a cavity 1e-3 through a wall for one in it.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `nesting::met_shells` | [`met_shells`]; the triangle across a side is the mesh's neighbour table |
//! | `beside`, `between`, `height`, `run_on`, `shared_length`, `pass_deeper` (as [`depth`]), `ends_in_plane`, `passes_through` | the same names; no sign is ever unknown here, the predicates being exact over all of `f64` |
//! | `check_crossings`' `rounding` | [`Slack`], from the mesh's own accuracy |
//! | `first_corner` | [`speaker`]: a vertex clear of the other shell, so the order of the triangles does not choose the answer |
//!
//! Units of work charged: one per pair of triangles whose boxes meet, and per triangle a vertex
//! is held against.

use core::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::predicates::{orient2d, orient3d};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::closed::to_triangle;
use crate::error::MeshError;
use crate::faceted::{charge, corners, point, poll, triangle};
use crate::mesh::{TriMesh, VertexId};
use crate::qualify::triangles_apart;

type Triangle = [Point3; 3];

/// What two surfaces may be apart, or through each other, and still only touch.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Slack {
    /// The resolution: nearer than this is a contact.
    pub touch: f64,
    /// How deep two triangles that touched can pass through each other: the resolution, and
    /// twice what the mesh's own rounding moves a corner, the root of 3 times a coordinate's.
    pub deep: f64,
}

impl Slack {
    pub(crate) fn of(mesh: &TriMesh, zone: f64) -> Self {
        Self {
            touch: zone,
            deep: zone + 2.0 * 3.0_f64.sqrt() * mesh.accuracy().mm(),
        }
    }
}

/// Where a surface is beside the lines where it meets a shell.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[allow(clippy::struct_excessive_bools)] // four things seen, each on its own
pub(crate) struct Beside {
    /// Some of it is inside the shell.
    pub inside: bool,
    /// Some of it is outside the shell.
    pub outside: bool,
    /// Some of it passes through the shell, no deeper than the slack.
    pub shallow: bool,
    /// Some of it is within the resolution of the shell.
    pub touches: bool,
    /// How deep it passes through the shell, by the deepest pair of triangles ([`depth`]); 0 where
    /// they meet along whole edges only.
    pub depth: f64,
}

impl Beside {
    /// Whether the surface crosses the shell. One that does not, is beside it at all and passes
    /// nowhere through it shallowly is whole on the one side.
    pub(crate) const fn crosses(self) -> bool {
        self.inside && self.outside
    }

    fn add(&mut self, o: Self) {
        self.inside |= o.inside;
        self.outside |= o.outside;
        self.shallow |= o.shallow;
        self.touches |= o.touches;
        self.depth = self.depth.max(o.depth);
    }
}

/// For each shell of `from`, the shells of `others` it is inside or outside of beside the lines
/// where they meet, or touches. `shells` lists each shell's triangles; `near` is the triangle across each
/// side of each triangle. A shell in both lists is not held against itself.
pub(crate) fn met_shells(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    shells: &[Vec<u32>],
    [from, others]: [&[usize]; 2],
    slack: Slack,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BTreeMap<usize, Beside>>, MeshError> {
    if from.is_empty() || others.is_empty() {
        return Ok(vec![BTreeMap::new(); from.len()]);
    }
    let of = |s: usize| shells.get(s).map_or(&[][..], Vec::as_slice);
    // The walls with their shells and boxes. A box is missing only for a corner that is not
    // finite, which no mesh holds.
    let (walls, boxes): (Vec<(u32, usize)>, Vec<Extent3d>) = others
        .iter()
        .flat_map(|&s| of(s).iter().map(move |&t| (t, s)))
        .filter_map(|(t, s)| Some(((t, s), Extent3d::hull(corners(mesh, t))?)))
        .unzip();
    charge(budget, walls.len())?;
    let tree = BoxTree::new(&boxes);
    let mut space = Overlaps::new();
    let mut all = Vec::with_capacity(from.len());
    for &shell in from {
        poll(stop)?;
        let mut met = BTreeMap::<usize, Beside>::new();
        for &t in of(shell) {
            let facet = corners(mesh, t);
            let Some(bounds) = Extent3d::hull(facet) else {
                continue;
            };
            let found = tree.overlapping_in(&bounds, slack.touch, &mut space);
            charge(budget, found.len())?;
            for &(w, other) in found.iter().filter_map(|&k| walls.get(k)) {
                if other == shell {
                    continue;
                }
                let seen = met.entry(other).or_default();
                seen.add(beside(mesh, near, w, facet, slack.deep));
                if !seen.touches {
                    seen.touches = !triangles_apart(corners(mesh, w), facet, slack.touch);
                }
            }
        }
        met.retain(|_, seen| *seen != Beside::default());
        all.push(met);
    }
    Ok(all)
}

/// Which side of the plane of `t` the point `p` is: 1 outside (where `t` is seen
/// counter-clockwise), -1 inside, 0 on it.
fn off(t: &Triangle, p: Point3) -> i8 {
    sign(orient3d(t[0], t[1], t[2], p).reverse())
}

const fn sign(o: Ordering) -> i8 {
    match o {
        Ordering::Less => -1,
        Ordering::Equal => 0,
        Ordering::Greater => 1,
    }
}

/// Whether all three corners are strictly on one side.
fn one_side(s: [i8; 3]) -> bool {
    s == [1; 3] || s == [-1; 3]
}

/// Whether some corner is strictly on either side.
fn both_sides(s: [i8; 3]) -> bool {
    s.contains(&1) && s.contains(&-1)
}

/// Where `facet` is beside the line where it meets triangle `t`: inside `t`'s shell, outside
/// it, or neither (they meet in points at most, or it runs on along the shell).
fn beside(mesh: &TriMesh, near: &[[u32; 3]], t: u32, facet: Triangle, deep: f64) -> Beside {
    let w = corners(mesh, t);
    let none = Beside::default();
    let wall_sides = w.map(|p| off(&facet, p));
    if one_side(wall_sides) {
        return none;
    }
    let facet_sides = facet.map(|p| off(&w, p));
    if one_side(facet_sides) {
        return none;
    }
    // The facet's plane runs through the inside of the wall: there the shell is the wall's plane.
    if both_sides(wall_sides) {
        let through =
            ends_in_plane(facet, facet_sides).is_some_and(|ends| passes_through(&w, ends));
        let depth = if through {
            depth(&w, &run_on(facet, facet_sides))
        } else {
            0.0
        };
        let crosses = depth > deep;
        return Beside {
            inside: crosses && facet_sides.contains(&-1),
            outside: crosses && facet_sides.contains(&1),
            shallow: through && !crosses,
            touches: false,
            depth,
        };
    }
    // The wall stands on the facet's plane with one side: there the shell is the two triangles of
    // that side. A wall in that plane says nothing that those across its sides do not.
    let v = triangle(mesh, t);
    let (i, a, b, top) = match wall_sides {
        [0, 0, s] if s != 0 => (0, v[0], v[1], w[2]),
        [s, 0, 0] if s != 0 => (1, v[1], v[2], w[0]),
        [0, s, 0] if s != 0 => (2, v[2], v[0], w[1]),
        _ => return none,
    };
    let [from, to] = [a, b].map(|v| point(mesh, v));
    let Some(seen) = Drop2::of(&facet) else {
        return none;
    };
    let turns = facet.map(|p| seen.turn(from, to, p));
    let mut through_side = 0.0;
    let meets = if both_sides(turns) {
        let through = passes_through(&facet, [End::At(from), End::At(to)]);
        if through {
            through_side = depth(&facet, &run_on(w, wall_sides));
        }
        if through && through_side <= deep {
            return Beside {
                shallow: true,
                depth: through_side,
                ..none
            };
        }
        through
    } else {
        shared_length([from, to], &facet, turns) > deep
    };
    // The triangle across the side, wound as its shell is: it runs the side backwards.
    let across = near.get(t as usize).and_then(|n| n.get(i)).and_then(|&u| {
        let far = triangle(mesh, u).into_iter().find(|&v| v != a && v != b)?;
        Some(point(mesh, far))
    });
    let (Some(next), true) = (across, meets) else {
        return none;
    };
    let across = [to, from, next];
    let fold = off(&w, next);
    // Two triangles on one side of an edge lie on each other when the far corner of either is
    // within the slack of the other.
    let clear = |t: &Triangle, far: Point3, p: Point3| {
        if height(&facet, far) <= deep || height(t, p) <= deep {
            0
        } else {
            off(t, p)
        }
    };
    let mut found = Beside {
        depth: through_side,
        ..none
    };
    for (&p, _) in facet.iter().zip(turns).filter(|&(_, turn)| turn != 0) {
        found.add(between(fold, clear(&w, top, p), clear(&across, next, p)));
    }
    found
}

/// Where the half-plane from an edge of a shell through a point is, from the point's sides of
/// the planes of the edge's two triangles (positive outside) and one's far corner's side of the
/// other (`fold`, negative at a ridge and positive in a valley). Two triangles folded flat onto
/// each other leave it open.
const fn between(fold: i8, here: i8, there: i8) -> Beside {
    let (in_both, in_one) = (here == -1 && there == -1, here == -1 || there == -1);
    let (out_both, out_one) = (here == 1 && there == 1, here == 1 || there == 1);
    let (inside, outside) = match fold {
        -1 => (in_both, out_one),
        1 => (in_one, out_both),
        _ => (in_both, out_both),
    };
    Beside {
        inside,
        outside,
        shallow: false,
        touches: false,
        depth: 0.0,
    }
}

/// How far `p` is from the plane of `t`; 0 for a triangle of no area, which says nothing.
fn height(t: &Triangle, p: Point3) -> f64 {
    let n = (t[1] - t[0]).cross(t[2] - t[0]);
    let length = n.length();
    if length > 0.0 {
        (n.dot(p - t[0]) / length).abs()
    } else {
        0.0
    }
}

/// A triangle that stands on a plane with one side, taken twice as long, through the plane: it
/// then passes through what it stood on. Any other triangle as it is.
fn run_on(t: Triangle, sides: [i8; 3]) -> Triangle {
    let [a, b, c] = t;
    let past = |top: Point3, p: Point3| p + (p - top);
    match sides {
        [s, 0, 0] if s != 0 => [a, past(a, b), past(a, c)],
        [0, s, 0] if s != 0 => [past(b, a), b, past(b, c)],
        [0, 0, s] if s != 0 => [past(c, a), past(c, b), c],
        _ => t,
    }
}

/// How long the segment `side` runs along the side of `facet` on its line, the one between the
/// two corners whose `turns` from it are 0. Nought without such a side.
fn shared_length([from, to]: [Point3; 2], facet: &Triangle, turns: [i8; 3]) -> f64 {
    let [a, b, c] = *facet;
    let on = match turns {
        [0, 0, _] => [a, b],
        [_, 0, 0] => [b, c],
        [0, _, 0] => [c, a],
        _ => return 0.0,
    };
    let length = (to - from).length();
    if length <= 0.0 {
        return 0.0;
    }
    let [a, b] = on.map(|p| (to - from).dot(p - from) / length);
    a.max(b).min(length) - a.min(b).max(0.0)
}

/// How deep two triangles that meet pass through each other: the length of the shortest move that
/// takes them apart. That is along a triangle's normal or square to a side of each, as those are the normals of
/// the faces of the two triangles' difference; along any other direction it is only longer.
fn depth(a: &Triangle, b: &Triangle) -> f64 {
    let sides = |[p, q, r]: &Triangle| [*q - *p, *r - *q, *p - *r];
    let (first, second) = (sides(a), sides(b));
    let normals = [first[0].cross(first[1]), second[0].cross(second[1])];
    let square = first
        .iter()
        .flat_map(|u| second.iter().map(move |v| u.cross(*v)));
    let deep = normals.into_iter().chain(square).filter_map(|way: Vec3| {
        let length = way.length();
        if length <= 0.0 {
            return None;
        }
        let span = |t: &Triangle| {
            t.iter()
                .map(|p| way.dot(*p - a[0]) / length)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                })
        };
        let ((a_low, a_high), (b_low, b_high)) = (span(a), span(b));
        Some((a_high - b_low).min(b_high - a_low))
    });
    deep.fold(f64::INFINITY, f64::min)
}

/// An end of the piece a plane cuts from a triangle.
#[derive(Clone, Copy)]
enum End {
    /// A corner in the plane.
    At(Point3),
    /// Where the side from a corner above to one below passes the plane.
    Side(Point3, Point3),
}

/// The two ends of the piece a plane cuts from a triangle, from its corners' sides `s` of the
/// plane. `None` where it cuts a point at most, or the triangle lies in it.
fn ends_in_plane([a, b, c]: Triangle, s: [i8; 3]) -> Option<[End; 2]> {
    if s == [0; 3] {
        return None;
    }
    let mut ends = [(a, b, s[0], s[1]), (b, c, s[1], s[2]), (c, a, s[2], s[0])]
        .into_iter()
        .filter_map(|(p, q, at, next)| match (at, next) {
            (0, _) => Some(End::At(p)),
            (1, -1) => Some(End::Side(p, q)),
            (-1, 1) => Some(End::Side(q, p)),
            _ => None,
        });
    Some([ends.next()?, ends.next()?])
}

/// Whether the piece between `ends`, in the plane of `wall`, runs through the inside of `wall`.
/// Its line must do so: then the piece misses it exactly when both ends are on or past one and
/// the same side of `wall`.
fn passes_through(wall: &Triangle, ends: [End; 2]) -> bool {
    let Some(seen) = Drop2::of(wall) else {
        return false;
    };
    let [a, b, c] = *wall;
    let turn = seen.turn(a, b, c);
    [(a, b), (b, c), (c, a)].into_iter().all(|(p, q)| {
        ends.iter().any(|end| match *end {
            End::At(x) => seen.turn(p, q, x) == turn,
            End::Side(above, below) => off(&[above, below, p], q) == -1,
        })
    })
}

/// The view of a triangle along a coordinate axis that keeps its area.
#[derive(Clone, Copy)]
struct Drop2(u8);

impl Drop2 {
    /// `None` for a triangle of no area.
    fn of([a, b, c]: &Triangle) -> Option<Self> {
        [Self(0), Self(1), Self(2)]
            .into_iter()
            .find(|d| d.turn(*a, *b, *c) != 0)
    }

    const fn at(self, p: Point3) -> Point2 {
        match self.0 {
            0 => Point2 { x: p.y, y: p.z },
            1 => Point2 { x: p.z, y: p.x },
            _ => Point2 { x: p.x, y: p.y },
        }
    }

    /// The turn from the line `a b` to `c`: 1 left, -1 right, 0 on it.
    fn turn(self, a: Point3, b: Point3, c: Point3) -> i8 {
        sign(orient2d(self.at(a), self.at(b), self.at(c)))
    }
}

/// The triangles of `other` no farther from `p` than `slack`, each with at least how far it is.
pub(crate) fn contacts<'a>(
    mesh: &'a TriMesh,
    p: Point3,
    other: &'a [u32],
    slack: f64,
) -> impl Iterator<Item = (f64, u32)> + 'a {
    let near = move |t: &&u32| {
        let [a, b, c] = corners(mesh, **t);
        let past = |x: f64, [a, b, c]: [f64; 3]| {
            x < a.min(b).min(c) - slack || x > a.max(b).max(c) + slack
        };
        !(past(p.x, [a.x, b.x, c.x]) || past(p.y, [a.y, b.y, c.y]) || past(p.z, [a.z, b.z, c.z]))
    };
    other
        .iter()
        .filter(near)
        .map(move |&t| (to_triangle(p, &corners(mesh, t)).lo, t))
        .filter(move |&(d, _)| d <= slack)
}

/// At least how far `p` is from `other`, where that is no more than `slack`; `None` where `p` is
/// clear of it.
pub(crate) fn nearest(mesh: &TriMesh, p: Point3, other: &[u32], slack: f64) -> Option<f64> {
    contacts(mesh, p, other, slack)
        .map(|(d, _)| d)
        .min_by(f64::total_cmp)
}

/// The vertex that speaks for `shell` against `other`, which it is known not to cross: its first
/// one farther from `other` than `slack`, or, where there is none, the one with the greatest
/// proven distance. `Err` holds the shell's first vertex where no distance is proven.
// perf: PF8001, one pass over `other` for each vertex up to the first clear one, so the shell's
// vertices times the triangles of `other` where every vertex is nearer than the slack.
pub(crate) fn speaker(
    mesh: &TriMesh,
    shell: &[u32],
    other: &[u32],
    slack: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<VertexId, VertexId>, MeshError> {
    let mut seen = BTreeSet::new();
    let mut farthest: Option<(f64, VertexId)> = None;
    for v in shell.iter().flat_map(|&t| triangle(mesh, t)) {
        if !seen.insert(v) {
            continue;
        }
        poll(stop)?;
        charge(budget, other.len())?;
        let Some(d) = nearest(mesh, point(mesh, v), other, slack) else {
            return Ok(Ok(v));
        };
        if farthest.is_none_or(|(most, _)| d > most) {
            farthest = Some((d, v));
        }
    }
    Ok(match farthest {
        Some((d, v)) if d > 0.0 => Ok(v),
        Some((_, v)) => Err(v),
        None => Err(VertexId(0)),
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;
