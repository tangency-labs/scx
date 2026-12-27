// Written for solidcorex. Apache-2.0.
//! The parts of a body joined into one mesh that is closed where the parts are (the pin's
//! `faceted_exchange::mend`).
//!
//! A body is read from an interchange file part by part: an extrusion, a shell, what a cut
//! left of another. Whoever shows the body takes corners that coincide for one corner, and a
//! closed surface for one whose every edge two triangles share, running opposite ways along
//! it. Parts put side by side as they come fail that in several ways, each of which [`join`]
//! puts right where it can:
//!
//! - **The same triangle twice.** A surface written with both of its sides (a pane of glass, a
//!   duct's sheet) keeps one of them. Two solids that touch over a whole face lose both: the
//!   face is inside their union.
//! - **A face that meets its neighbours part way along its edge.** The edge is split there, so
//!   the faces share whole edges.
//! - **Corners a hair's breadth apart.** They become one corner; along open edges, corners as
//!   far apart as single precision puts them.
//! - **One facet left out** of a shell is put in.
//! - **Solids that touch along an edge, or lie in each other.** Each stays closed on its own:
//!   where they share corners, those are told apart.
//!
//! What still is not closed after that, and has no open edge, is tried two more ways: its
//! faces turned to look outwards (a surface model need not say which way they look), and
//! faces that lie on each other in part cut to what each has alone. Either is kept only when
//! it closes the body.
//!
//! What stays open is a surface that bounds no solid in the interchange file: a surface model,
//! an open shell, a tube without its ends, faces whose edges do not meet.
//!
//! Deviations: corners are [`Point3`]s and bounds [`Extent3d`]s; the working triangles and
//! the part each came from are one [`Sheet`] whose steps change it in place, while the cut of
//! overlapping faces and the turn of sheets outward give new triangles; [`solids`] refuses
//! (as [`Mesh::append`]) where the pin wraps an index. Every map has a fixed hasher.

use std::collections::BTreeMap;

use scx_base::union_find;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::difference;
use crate::error::MeshRefusal;
use crate::mesh::Mesh;
use crate::{Map, Set};

/// Corners nearer than this (mm) are one corner.
const SAME: f64 = 1e-3;
/// What is open is brought together more freely: corners on edges only one face has are one
/// when nearer than this (mm), and such a corner nearer such an edge than this, between its
/// ends, lies on it. A file written in single precision has its numbers some thousandths of a
/// millimetre off, tens of metres from its origin, and what closes there must not stay open
/// for that; what is closed already is not touched.
const ON_EDGE: f64 = 0.02;
/// Most cells of the search grid one edge is looked up in; a longer edge is checked against
/// every open corner.
const MOST_CELLS: i64 = 512;

/// `f` of the matching coordinates of `a` and `b`.
fn zip_with<A: Copy, B: Copy, T>(a: [A; 3], b: [B; 3], f: impl Fn(A, B) -> T) -> [T; 3] {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [f(a0, b0), f(a1, b1), f(a2, b2)]
}

/// The triangle's corners, starting at its corner `k`.
fn rotated([a, b, c]: [u32; 3], k: usize) -> [u32; 3] {
    match k {
        0 => [a, b, c],
        1 => [b, c, a],
        _ => [c, a, b],
    }
}

/// The item at `at` taken out, the last one put in its place.
fn swap_out<T>(items: &mut Vec<T>, at: usize) {
    if let Some(last) = items.pop()
        && let Some(slot) = items.get_mut(at)
    {
        *slot = last;
    }
}

/// The bits of a point, `-0` and `+0` one: corners the same when exactly equal.
fn bits(p: Point3) -> [u64; 3] {
    p.to_array().map(|x| (x + 0.0).to_bits())
}

/// A mesh being put together: corners that coincide are one, and each triangle remembers the
/// part it came from.
#[derive(Default)]
struct Joined {
    points: Vec<Point3>,
    /// The corners by the cell of a grid of [`SAME`] they lie in.
    cells: Map<[i64; 3], Vec<u32>>,
    sheet: Sheet,
}

impl Joined {
    /// The corner at `p`: one already there within [`SAME`] of it, whichever cell of the grid
    /// that one fell in, or a new one. The cells are twice [`SAME`] wide, so those to look in
    /// are its own and the nearer neighbour each way: eight.
    fn corner(&mut self, p: Point3) -> u32 {
        let at = p.to_array().map(|c| c / (2.0 * SAME));
        let cell = at.map(|c| c.floor() as i64);
        let side = at.map(|c| if c - c.floor() < 0.5 { -1 } else { 1 });
        let [cx, cy, cz] = cell;
        let [sx, sy, sz] = side;
        for dx in [0, sx] {
            for dy in [0, sy] {
                for dz in [0, sz] {
                    let near = [
                        cx.saturating_add(dx),
                        cy.saturating_add(dy),
                        cz.saturating_add(dz),
                    ];
                    let Some(there) = self.cells.get(&near) else {
                        continue;
                    };
                    for index in there {
                        let Some(&q) = self.points.get(*index as usize) else {
                            continue;
                        };
                        if q.distance_squared(p) <= SAME * SAME {
                            return *index;
                        }
                    }
                }
            }
        }
        let index = self.points.len() as u32;
        self.points.push(p);
        self.cells.entry(cell).or_default().push(index);
        index
    }

    fn add(&mut self, mesh: &Mesh, part: u32) {
        for t in mesh.triangles() {
            let Some([a, b, c]) = mesh.corners(*t) else {
                continue;
            };
            if ![a, b, c].iter().all(|p| p.is_finite()) {
                continue;
            }
            let t = [self.corner(a), self.corner(b), self.corner(c)];
            let [x, y, z] = t;
            if x != y && y != z && x != z {
                self.sheet.triangles.push(t);
                self.sheet.part.push(part);
            }
        }
    }

    fn mesh(&self) -> Mesh {
        used(&self.points, &self.sheet.triangles)
    }
}

/// The triangles over only the corners they use, in order of first use.
fn used(points: &[Point3], triangles: &[[u32; 3]]) -> Mesh {
    let mut new = vec![u32::MAX; points.len()];
    let mut positions = Vec::new();
    let mut kept = Vec::new();
    'triangles: for t in triangles {
        let mut corners = [0; 3];
        for (slot, i) in corners.iter_mut().zip(t) {
            let (Some(at), Some(p)) = (new.get_mut(*i as usize), points.get(*i as usize)) else {
                continue 'triangles;
            };
            if *at == u32::MAX {
                *at = positions.len() as u32;
                positions.push(*p);
            }
            *slot = *at;
        }
        kept.push(corners);
    }
    Mesh::new(positions, kept)
}

/// Triangles over a mesh's corners, each with the part it came from, kept in step.
#[derive(Default, Clone)]
struct Sheet {
    triangles: Vec<[u32; 3]>,
    part: Vec<u32>,
}

fn sides([a, b, c]: [u32; 3]) -> [(u32, u32); 3] {
    [(a, b), (b, c), (c, a)]
}

fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// How many triangles use each edge.
fn uses(triangles: &[[u32; 3]]) -> Map<(u32, u32), u32> {
    let mut uses: Map<(u32, u32), u32> = Map::default();
    uses.reserve(triangles.len() * 2);
    for t in triangles {
        for (a, b) in sides(*t) {
            *uses.entry(key(a, b)).or_default() += 1;
        }
    }
    uses
}

/// Whether every edge is shared by exactly two triangles, and there are some.
fn closed(triangles: &[[u32; 3]]) -> bool {
    !triangles.is_empty() && uses(triangles).values().all(|n| *n == 2)
}

/// What to do with faces that lie on each other.
#[derive(Clone, Copy, PartialEq)]
enum Twice {
    /// One of them stays: a surface given with both its sides.
    KeepOne,
    /// A pair that face opposite ways goes, and of the rest one stays: a face inside a shape
    /// made of blocks.
    Cancel,
    /// A pair that face opposite ways goes, the rest stay: solids that touch there, and solids
    /// that lie in each other.
    Meet,
    /// They stay as they are.
    Leave,
}

fn normal(points: &[Point3], t: [u32; 3]) -> Option<Vec3> {
    let [a, b, c] = t.map(|i| points.get(i as usize).copied());
    let (a, b, c) = (a?, b?, c?);
    let n = (b - a).cross(c - a);
    let length = n.dot(n).sqrt();
    (length > 1e-9).then(|| n / length)
}

/// The flat faces of the parts, of two triangles or more: the triangles of one part that lie
/// in one plane, face the same way and hang together over edges only the two of them share.
/// Triangles `keep` has lost are no part of any.
fn flat_faces(
    points: &[Point3],
    triangles: &[[u32; 3]],
    part: &[u32],
    keep: &[bool],
) -> Vec<Vec<usize>> {
    let normals: Vec<Option<Vec3>> = triangles.iter().map(|t| normal(points, *t)).collect();
    let kept = |index: &usize| keep.get(*index).copied().unwrap_or(false);
    let mut at_edge: Map<(u32, u32, u32), Vec<(usize, bool)>> = Map::default();
    at_edge.reserve(triangles.len() * 2);
    for (index, t) in triangles
        .iter()
        .enumerate()
        .filter(|(index, _)| kept(index))
    {
        let Some(&owner) = part.get(index) else {
            continue;
        };
        for (a, b) in sides(*t) {
            at_edge
                .entry((owner, a.min(b), a.max(b)))
                .or_default()
                .push((index, a < b));
        }
    }
    let mut group: Vec<usize> = (0..triangles.len()).collect();
    for pair in at_edge.values() {
        let &[(first, way), (second, other)] = pair.as_slice() else {
            continue;
        };
        // Neighbours of one face run opposite ways along the edge between them.
        if way == other {
            continue;
        }
        if let (Some(Some(n)), Some(Some(m))) = (normals.get(first), normals.get(second))
            && n.dot(*m) > 1.0 - 1e-9
        {
            union_find::join(&mut group, first, second);
        }
    }
    let mut faces: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for index in (0..triangles.len()).filter(kept) {
        faces
            .entry(union_find::root(&mut group, index))
            .or_default()
            .push(index);
    }
    // By their first triangle: each face's root is its least triangle, so in root order.
    faces.into_values().filter(|face| face.len() > 1).collect()
}

/// Faces (each a list of triangles) that have the same outline lie on each other: deal with
/// each such group as `rule` says (it is given one triangle of each face). Gives the
/// triangles that go, and a triangle of each of two faces that went as a pair.
fn settle(
    points: &[Point3],
    triangles: &[[u32; 3]],
    faces: &[Vec<usize>],
    rule: &impl Fn(&[usize]) -> Twice,
    keep: &mut [bool],
) -> Vec<(usize, usize)> {
    let mut met = Vec::new();
    // A face by its outline: the edges only one of its triangles has.
    let mut groups: Map<Vec<(u32, u32)>, Vec<usize>> = Map::default();
    groups.reserve(faces.len());
    for (at, face) in faces.iter().enumerate() {
        let mut edges: Map<(u32, u32), u32> = Map::default();
        edges.reserve(face.len() * 3);
        for t in face.iter().filter_map(|index| triangles.get(*index)) {
            for (a, b) in sides(*t) {
                *edges.entry(key(a, b)).or_default() += 1;
            }
        }
        let mut outline: Vec<(u32, u32)> = edges
            .into_iter()
            .filter(|(_, n)| *n == 1)
            .map(|(edge, _)| edge)
            .collect();
        outline.sort_unstable();
        groups.entry(outline).or_default().push(at);
    }
    let mut groups: Vec<&Vec<usize>> = groups.values().filter(|g| g.len() > 1).collect();
    groups.sort_by_key(|g| g.first().copied());
    let first = |face: &usize| faces.get(*face).and_then(|face| face.first()).copied();
    let normal_of = |face: &usize| {
        first(face)
            .and_then(|t| triangles.get(t))
            .and_then(|t| normal(points, *t))
    };
    for group in groups {
        let Some(facing) = group.first().and_then(normal_of) else {
            continue;
        };
        let (mut one_way, mut other_way): (Vec<usize>, Vec<usize>) = group
            .iter()
            .partition(|face| normal_of(face).is_some_and(|n| n.dot(facing) > 0.0));
        let of_each: Vec<usize> = group.iter().filter_map(first).collect();
        let rule = rule(&of_each);
        if rule == Twice::Leave {
            continue;
        }
        let mut drop = |face: usize| {
            for index in faces.get(face).into_iter().flatten() {
                if let Some(kept) = keep.get_mut(*index) {
                    *kept = false;
                }
            }
        };
        if rule != Twice::KeepOne {
            while let (Some(a), Some(b)) = (one_way.last().copied(), other_way.last().copied()) {
                drop(a);
                drop(b);
                if let (Some(a), Some(b)) = (first(&a), first(&b)) {
                    met.push((a, b));
                }
                one_way.pop();
                other_way.pop();
            }
        }
        if rule != Twice::Meet {
            one_way
                .into_iter()
                .chain(other_way)
                .skip(1)
                .for_each(&mut drop);
        }
    }
    met
}

/// The triangles left when what lies on something else is dealt with as `rule` says: first
/// triangles with the same three corners, then flat faces with the same outline, however each
/// is cut into triangles. With them, a triangle of each of two faces that went as a pair.
fn without_doubles(
    points: &[Point3],
    sheet: &Sheet,
    rule: impl Fn(&[usize]) -> Twice,
) -> (Vec<usize>, Vec<(usize, usize)>) {
    let triangles = &sheet.triangles;
    let mut keep = vec![true; triangles.len()];
    let singly: Vec<Vec<usize>> = (0..triangles.len()).map(|index| vec![index]).collect();
    let mut met = settle(points, triangles, &singly, &rule, &mut keep);
    let faces = flat_faces(points, triangles, &sheet.part, &keep);
    met.extend(settle(points, triangles, &faces, &rule, &mut keep));
    let kept = keep
        .iter()
        .enumerate()
        .filter(|(_, keep)| **keep)
        .map(|(at, _)| at)
        .collect();
    (kept, met)
}

/// Steps a full turn about an edge is told in: faces nearer than one are at the same angle.
const TURN: f64 = 67_108_864.0;

/// The faces at an edge more than two share, as the pairs that bound what is solid between
/// them: going round the edge, a face that has the solid ahead of it and the next one, that
/// has it behind. `None` when they do not go in such pairs: a surface with a fin.
fn pairs_about(
    points: &[Point3],
    triangles: &[[u32; 3]],
    (low, high): (u32, u32),
    faces: &[(usize, bool)],
) -> Option<Vec<(usize, usize)>> {
    let forward = faces.iter().filter(|(_, forward)| *forward).count();
    if !faces.len().is_multiple_of(2) || forward * 2 != faces.len() {
        return None;
    }
    let (from, to) = (*points.get(low as usize)?, *points.get(high as usize)?);
    let axis = to - from;
    let length = axis.dot(axis).sqrt();
    if length < 1e-12 {
        return None;
    }
    let axis = axis / length;
    // Where each face leaves the edge, square to it.
    let away = |index: usize| -> Option<Vec3> {
        let third = triangles
            .get(index)?
            .iter()
            .copied()
            .find(|c| *c != low && *c != high)?;
        let to_third = *points.get(third as usize)? - from;
        let along = to_third.dot(axis);
        let square = to_third - axis * along;
        let length = square.dot(square).sqrt();
        (length > 1e-12).then(|| square / length)
    };
    let u = away(faces.first()?.0)?;
    let w = axis.cross(u);
    let mut round: Vec<(i64, bool, usize)> = Vec::new();
    for (index, forward) in faces {
        let d = away(*index)?;
        let angle = fmath::atan2(d.dot(w), d.dot(u)) / core::f64::consts::TAU * TURN;
        // The angle is a whole number of steps within half a turn either way: its remainder
        // is exact.
        round.push((angle.round().rem_euclid(TURN) as i64, !*forward, *index));
    }
    round.sort_unstable();
    // A face that runs along the edge low to high has the solid at lesser angles, one that
    // runs the other way at greater ones: round the edge they take turns. Faces at one angle
    // come in the order that keeps the turns, whichever kind went before them.
    let in_turns = |mut backward: bool| -> Option<Vec<(usize, usize)>> {
        let mut order: Vec<(bool, usize)> = Vec::new();
        let mut rest = round.as_slice();
        while let Some((angle, _, _)) = rest.first() {
            let here = rest.iter().take_while(|(a, _, _)| a == angle).count();
            let (same, after) = rest.split_at_checked(here)?;
            rest = after;
            let mut left: Vec<Option<(bool, usize)>> = same
                .iter()
                .map(|(_, backward, index)| Some((*backward, *index)))
                .collect();
            for _ in 0..left.len() {
                let next = left
                    .iter_mut()
                    .find(|face| face.is_some_and(|(b, _)| b != backward))?;
                order.extend(next.take());
                backward = !backward;
            }
        }
        (order.first()?.0 != order.last()?.0).then_some(())?;
        let mut pairs = Vec::new();
        for (at, (backward, index)) in order.iter().enumerate() {
            if *backward {
                pairs.push((*index, order.get(at + 1).or_else(|| order.first())?.1));
            }
        }
        Some(pairs)
    };
    in_turns(true).or_else(|| in_turns(false))
}

/// An edge with the faces at it, each with whether it runs along the edge low to high.
type FacesAt = ((u32, u32), Vec<(usize, bool)>);

/// Which triangles hang together over the edges at which a solid has only two: a number for
/// each, the same for those that do.
fn sheets(triangles: &[[u32; 3]], at_edge: &[FacesAt]) -> Vec<usize> {
    let mut sheet: Vec<usize> = (0..triangles.len()).collect();
    for (_, faces) in at_edge {
        if let &[(first, _), (second, _)] = faces.as_slice() {
            union_find::join(&mut sheet, first, second);
        }
    }
    (0..triangles.len())
        .map(|index| union_find::root(&mut sheet, index))
        .collect()
}

/// The mesh with corners told apart where solids only touch. Whoever shows a mesh takes equal
/// corners for one corner and a closed surface for one whose every edge two triangles share;
/// where solids touch along an edge four share it. There the faces are paired as they bound
/// the solids: those of one solid (`of` tells which a triangle is of) with each other; among
/// them two of one sheet (see [`sheets`]) when each sheet has two, else as they lie round the
/// edge. Each pair gets corners of its own, moved by the least a number can differ from the
/// place they share. Triangles naming a missing corner are passed over (the pin gives no
/// mesh).
fn apart(points: &[Point3], triangles: &[[u32; 3]], of: impl Fn(usize) -> u32) -> Mesh {
    let mut all: Map<(u32, u32), Vec<(usize, bool)>> = Map::default();
    all.reserve(triangles.len() * 2);
    for (index, t) in triangles.iter().enumerate() {
        for (a, b) in sides(*t) {
            all.entry(key(a, b)).or_default().push((index, a < b));
        }
    }
    // The faces at each edge, solid by solid; two faces are a pair whosever they are.
    let mut at_edge: Vec<FacesAt> = Vec::new();
    for (edge, faces) in all {
        if faces.len() <= 2 {
            at_edge.push((edge, faces));
            continue;
        }
        let mut solids: BTreeMap<u32, Vec<(usize, bool)>> = BTreeMap::new();
        for face in faces {
            solids.entry(of(face.0)).or_default().push(face);
        }
        at_edge.extend(solids.into_values().map(|faces| (edge, faces)));
    }
    at_edge.sort_unstable_by_key(|(edge, faces)| (*edge, faces.first().copied()));
    let sheet = sheets(triangles, &at_edge);
    let by_sheet = |faces: &[(usize, bool)]| -> Option<Vec<(usize, usize)>> {
        let mut sorted: Vec<(usize, bool, usize)> = faces
            .iter()
            .map(|(index, forward)| (sheet.get(*index).copied().unwrap_or(0), *forward, *index))
            .collect();
        sorted.sort_unstable();
        sorted
            .chunks(2)
            .map(|two| match two {
                [a, b] if a.0 == b.0 && a.1 != b.1 => Some((a.2, b.2)),
                _ => None,
            })
            .collect::<Option<Vec<_>>>()
            .filter(|pairs| {
                // Two of each sheet, and no sheet with four.
                pairs.len() * 2 == faces.len()
                    && sorted
                        .chunks(2)
                        .filter_map(|two| two.first().map(|first| first.0))
                        .collect::<Set<_>>()
                        .len()
                        == pairs.len()
            })
    };
    // A triangle's corner, as a number; corners go together across the edges of a pair.
    let slot = |index: usize, corner: u32| {
        index * 3
            + triangles
                .get(index)
                .and_then(|t| t.iter().position(|c| *c == corner))
                .unwrap_or(0)
    };
    let mut group: Vec<usize> = (0..triangles.len() * 3).collect();
    let tie = |group: &mut [usize], first: usize, second: usize, (a, b): (u32, u32)| {
        for corner in [a, b] {
            union_find::join(group, slot(first, corner), slot(second, corner));
        }
    };
    for (edge, faces) in &at_edge {
        let pairs = if faces.len() > 2 {
            by_sheet(faces).or_else(|| pairs_about(points, triangles, *edge, faces))
        } else {
            None
        };
        match pairs {
            Some(pairs) => pairs
                .into_iter()
                .for_each(|(first, second)| tie(&mut group, first, second, *edge)),
            None => faces.windows(2).for_each(|pair| {
                if let [(first, _), (second, _)] = pair {
                    tie(&mut group, *first, *second, *edge);
                }
            }),
        }
    }
    let mut positions: Vec<Point3> = Vec::new();
    let mut out = Vec::new();
    let mut taken: Set<[u64; 3]> = Set::default();
    taken.reserve(points.len());
    let mut new: Map<usize, u32> = Map::default();
    new.reserve(points.len());
    'triangles: for (index, t) in triangles.iter().enumerate() {
        let mut corners = [0; 3];
        for (at, (slot, corner)) in corners.iter_mut().zip(t).enumerate() {
            let Some(mut p) = points.get(*corner as usize).copied() else {
                continue 'triangles;
            };
            *slot = *new
                .entry(union_find::root(&mut group, index * 3 + at))
                .or_insert_with(|| {
                    while !taken.insert(bits(p)) {
                        p.x = p.x.next_up();
                    }
                    positions.push(p);
                    positions.len() as u32 - 1
                });
        }
        out.push(corners);
    }
    Mesh::new(positions, out)
}

/// Close the holes one triangle would fill: three edges that only one face each has, running
/// round three corners. A shell written as closed with one facet left out is closed again.
/// Gives the triangles that fill them.
fn fill_triangles(triangles: &[[u32; 3]]) -> Vec<[u32; 3]> {
    let uses = uses(triangles);
    // Each open edge as the face that is missing would run along it: against the one there.
    let mut onward: Map<u32, Vec<u32>> = Map::default();
    for t in triangles {
        for (a, b) in sides(*t) {
            if uses.get(&key(a, b)) == Some(&1) {
                onward.entry(b).or_default().push(a);
            }
        }
    }
    let runs = |from: u32, to: u32| onward.get(&from).is_some_and(|ends| ends.contains(&to));
    let mut starts: Vec<u32> = onward.keys().copied().collect();
    starts.sort_unstable();
    let mut filled = Vec::new();
    for u in starts {
        for v in onward
            .get(&u)
            .into_iter()
            .flatten()
            .copied()
            .filter(|v| *v > u)
        {
            for w in onward
                .get(&v)
                .into_iter()
                .flatten()
                .copied()
                .filter(|w| *w > u && *w != v)
            {
                if runs(w, u) {
                    filled.push([u, v, w]);
                }
            }
        }
    }
    filled
}

fn sorted(mut t: [u32; 3]) -> [u32; 3] {
    t.sort_unstable();
    t
}

impl Sheet {
    /// The triangle at `at` taken out, the last one put in its place.
    fn swap_out(&mut self, at: usize) {
        swap_out(&mut self.triangles, at);
        swap_out(&mut self.part, at);
    }

    /// Split the triangles whose open edge another open corner lies on, so that faces meeting
    /// part way along an edge share whole edges. Returns whether anything was split.
    fn split_at_corners(&mut self, points: &[Point3]) -> bool {
        let uses = uses(&self.triangles);
        let open = |a: u32, b: u32| uses.get(&key(a, b)).is_some_and(|n| *n == 1);
        let mut corners: Vec<u32> = uses
            .iter()
            .filter(|(_, n)| **n == 1)
            .flat_map(|((a, b), _)| [*a, *b])
            .collect();
        if corners.is_empty() {
            return false;
        }
        corners.sort_unstable();
        corners.dedup();
        // The open corners by the cell of a grid they lie in.
        let (mut low, mut high) = ([f64::MAX; 3], [f64::MIN; 3]);
        for p in corners.iter().filter_map(|c| points.get(*c as usize)) {
            low = zip_with(low, p.to_array(), f64::min);
            high = zip_with(high, p.to_array(), f64::max);
        }
        let cell = (zip_with(high, low, |h, l| h - l)
            .into_iter()
            .fold(0.0, f64::max)
            / 48.0)
            .max(1.0);
        let at = |p: Point3| zip_with(p.to_array(), low, |x, l| ((x - l) / cell).floor() as i64);
        let mut grid: Map<[i64; 3], Vec<u32>> = Map::default();
        for c in &corners {
            if let Some(p) = points.get(*c as usize) {
                grid.entry(at(*p)).or_default().push(*c);
            }
        }
        let mut split = false;
        let mut found: Vec<(f64, u32)> = Vec::new();
        for index in 0..self.triangles.len() {
            let Some(&[t0, t1, t2]) = self.triangles.get(index) else {
                continue;
            };
            for (a, b, c) in [(t0, t1, t2), (t1, t2, t0), (t2, t0, t1)] {
                if !open(a, b) {
                    continue;
                }
                let (Some(&pa), Some(&pb)) = (points.get(a as usize), points.get(b as usize))
                else {
                    continue;
                };
                let ab = pb - pa;
                let length2 = ab.dot(ab);
                if length2 < SAME * SAME {
                    continue;
                }
                found.clear();
                let mut check = |v: u32| {
                    if v == a || v == b || v == c {
                        return;
                    }
                    let Some(&pv) = points.get(v as usize) else {
                        return;
                    };
                    let av = pv - pa;
                    let along = av.dot(ab) / length2;
                    let margin = ON_EDGE / length2.sqrt();
                    if along <= margin || along >= 1.0 - margin {
                        return;
                    }
                    let off = av - ab * along;
                    if off.dot(off) < ON_EDGE * ON_EDGE {
                        found.push((along, v));
                    }
                };
                let (from, to) = (at(pa.map(|x| x - ON_EDGE)), at(pb.map(|x| x - ON_EDGE)));
                let (from, to) = (
                    zip_with(from, to, |f, t| f.min(t) - 1),
                    zip_with(from, to, |f, t| f.max(t) + 1),
                );
                let cells = zip_with(from, to, |f, t| t - f + 1)
                    .into_iter()
                    .product::<i64>();
                if cells > MOST_CELLS {
                    for v in &corners {
                        check(*v);
                    }
                } else {
                    let ([x0, y0, z0], [x1, y1, z1]) = (from, to);
                    for x in x0..=x1 {
                        for y in y0..=y1 {
                            for z in z0..=z1 {
                                for v in grid.get(&[x, y, z]).into_iter().flatten() {
                                    check(*v);
                                }
                            }
                        }
                    }
                }
                if found.is_empty() {
                    continue;
                }
                found.sort_by(|x, y| x.0.total_cmp(&y.0));
                found.dedup_by_key(|x| x.1);
                let Some(&owner) = self.part.get(index) else {
                    break;
                };
                // A fan from the corner across: the same turn as the triangle had.
                let mut from = a;
                let mut first = true;
                for (_, v) in found.iter().copied().chain([(1.0, b)]) {
                    let piece = [from, v, c];
                    if first {
                        if let Some(slot) = self.triangles.get_mut(index) {
                            *slot = piece;
                        }
                        first = false;
                    } else {
                        self.triangles.push(piece);
                        self.part.push(owner);
                    }
                    from = v;
                }
                split = true;
                // Its other edges are looked at when the triangles are gone through again.
                break;
            }
        }
        split
    }

    /// Corners of open edges that lie within [`ON_EDGE`] of each other made one corner, and
    /// the triangles that leaves without area taken out. Returns whether any were.
    fn weld_open(&mut self, points: &[Point3]) -> bool {
        let uses = uses(&self.triangles);
        let mut open: Vec<u32> = uses
            .iter()
            .filter(|(_, n)| **n == 1)
            .flat_map(|((a, b), _)| [*a, *b])
            .collect();
        open.sort_unstable();
        open.dedup();
        let mut cells: Map<[i64; 3], Vec<u32>> = Map::default();
        cells.reserve(open.len());
        let mut one: Map<u32, u32> = Map::default();
        for corner in open {
            let Some(p) = points.get(corner as usize).copied() else {
                continue;
            };
            let cell = p.to_array().map(|c| (c / ON_EDGE).floor() as i64);
            let [cx, cy, cz] = cell;
            let mut found = None;
            'cells: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        let near = [
                            cx.saturating_add(dx),
                            cy.saturating_add(dy),
                            cz.saturating_add(dz),
                        ];
                        for other in cells.get(&near).into_iter().flatten() {
                            let Some(&q) = points.get(*other as usize) else {
                                continue;
                            };
                            if q.distance_squared(p) <= ON_EDGE * ON_EDGE {
                                found = Some(*other);
                                break 'cells;
                            }
                        }
                    }
                }
            }
            match found {
                Some(other) => {
                    one.insert(corner, other);
                }
                None => cells.entry(cell).or_default().push(corner),
            }
        }
        if one.is_empty() {
            return false;
        }
        let mut at = 0;
        while let Some(t) = self
            .triangles
            .get(at)
            .map(|t| t.map(|c| one.get(&c).copied().unwrap_or(c)))
        {
            let [x, y, z] = t;
            if x == y || y == z || x == z {
                self.swap_out(at);
            } else {
                if let Some(slot) = self.triangles.get_mut(at) {
                    *slot = t;
                }
                at += 1;
            }
        }
        true
    }

    /// Faces that meet part way along each other's edges made to share whole edges, and holes
    /// of one facet closed.
    fn mend(&mut self, points: &[Point3]) {
        self.weld_open(points);
        // A split leaves triangles whose other open edges may need one too: a triangle has
        // three edges, so a few rounds do.
        for _ in 0..6 {
            if !self.split_at_corners(points) {
                break;
            }
        }
        let before = self.triangles.len();
        let filled = fill_triangles(&self.triangles);
        if filled.is_empty() {
            return;
        }
        self.triangles.extend(filled);
        let owner = self.part.last().copied().unwrap_or(0);
        self.part.resize(self.triangles.len(), owner);
        // A facet that would lie on another closes nothing.
        let mut seen: Set<[u32; 3]> = self
            .triangles
            .iter()
            .take(before)
            .map(|t| sorted(*t))
            .collect();
        let mut at = before;
        while let Some(&t) = self.triangles.get(at) {
            if seen.insert(sorted(t)) {
                at += 1;
            } else {
                self.swap_out(at);
            }
        }
    }

    /// The triangles at `kept`, with their parts.
    fn taken(&self, kept: &[usize]) -> Self {
        Self {
            triangles: kept
                .iter()
                .filter_map(|at| self.triangles.get(*at).copied())
                .collect(),
            part: kept
                .iter()
                .filter_map(|at| self.part.get(*at).copied())
                .collect(),
        }
    }
}

/// One part put right on its own: what lies on something else, and faces meeting part way
/// along edges. With it, whether it is closed once solids that only touch are told apart.
fn tidy(mesh: &Mesh) -> (Mesh, bool) {
    let mut joined = Joined::default();
    joined.add(mesh, 0);
    if closed(&joined.sheet.triangles) {
        return (joined.mesh(), true);
    }
    let points = &joined.points;
    let mended = |kept: &[usize]| {
        let mut sheet = joined.sheet.taken(kept);
        sheet.part = vec![0; sheet.triangles.len()];
        sheet.mend(points);
        sheet.triangles
    };
    let shut = |triangles: &[[u32; 3]]| closed(apart(points, triangles, |_| 0).triangles());
    let single = || mended(&without_doubles(points, &joined.sheet, |_| Twice::KeepOne).0);
    let cancelled = without_doubles(points, &joined.sheet, |_| Twice::Cancel).0;
    let (triangles, is_shut) = if cancelled.is_empty() {
        // Nothing but a surface given with both its sides: one of them is the surface.
        (single(), false)
    } else if shut(&joined.sheet.triangles) {
        // Solids that touch, or a solid and a sheet: all of it stays.
        return (joined.mesh(), true);
    } else {
        // Faces inside a shape made of blocks, when taking them out closes it; else what is
        // there twice is there once.
        let cancelled = mended(&cancelled);
        if shut(&cancelled) {
            (cancelled, true)
        } else {
            let single = single();
            let is_shut = shut(&single);
            (single, is_shut)
        }
    };
    (used(points, &triangles), is_shut)
}

/// Most pieces one triangle may be cut into by those that lie on it.
const MOST_PIECES: usize = 256;

/// A corner of a piece of a triangle: where it lies in the triangle's plane, and in space.
type Corner = ([f64; 2], Point3);

fn area2(piece: &[Corner]) -> f64 {
    piece
        .iter()
        .zip(piece.iter().cycle().skip(1))
        .map(|(([ax, ay], _), ([bx, by], _))| ax * by - bx * ay)
        .sum()
}

/// A piece that turns left, cut along the line from `a` to `b`: what of it lies to the left
/// of the line, and what to the right.
fn split(piece: &[Corner], [ax, ay]: [f64; 2], [bx, by]: [f64; 2]) -> (Vec<Corner>, Vec<Corner>) {
    const ON: f64 = 1e-7;
    let along = [bx - ax, by - ay];
    let length = fmath::hypot(along[0], along[1]).max(1e-300);
    let side = |([x, y], _): &Corner| (along[0] * (y - ay) - along[1] * (x - ax)) / length;
    let (mut left, mut right) = (Vec::new(), Vec::new());
    for (p, q) in piece.iter().zip(piece.iter().cycle().skip(1)) {
        let (s, t) = (side(p), side(q));
        if s >= -ON {
            left.push(*p);
        }
        if s <= ON {
            right.push(*p);
        }
        if (s > ON && t < -ON) || (s < -ON && t > ON) {
            let k = s / (s - t);
            let ([px, py], from) = *p;
            let ([qx, qy], to) = *q;
            let at = (
                [px + (qx - px) * k, py + (qy - py) * k],
                Point3::from_array(zip_with(from.to_array(), to.to_array(), |x, y| {
                    x + (y - x) * k
                })),
            );
            left.push(at);
            right.push(at);
        }
    }
    (left, right)
}

/// Whether a piece is more than a sliver: wider than a tenth of a micrometre.
fn wide(piece: &[Corner]) -> bool {
    let round: f64 = piece
        .iter()
        .zip(piece.iter().cycle().skip(1))
        .map(|(([ax, ay], _), ([bx, by], _))| fmath::hypot(bx - ax, by - ay))
        .sum();
    piece.len() >= 3 && area2(piece) > 1e-4 * round
}

/// A piece less what of it a triangle (turning left) covers: the piece itself when the
/// triangle covers none of it.
fn minus(piece: Vec<Corner>, triangle: &[[f64; 2]; 3]) -> Vec<Vec<Corner>> {
    let [p, q, r] = *triangle;
    let edges = [(p, q), (q, r), (r, p)];
    let mut covered = piece.clone();
    for (a, b) in edges {
        covered = split(&covered, a, b).0;
        if !wide(&covered) {
            return vec![piece];
        }
    }
    let (mut out, mut rest) = (Vec::new(), piece);
    for (a, b) in edges {
        let (left, right) = split(&rest, a, b);
        if wide(&right) {
            out.push(right);
        }
        rest = left;
        if !wide(&rest) {
            break;
        }
    }
    out
}

/// A triangle of [`flatten`] as it lies in its plane.
struct Laid {
    index: usize,
    /// Whether it looks the way its plane's normal does.
    up: bool,
    /// Its corners in the plane, turning left, and in space.
    corners: [Corner; 3],
    low: [f64; 2],
    high: [f64; 2],
}

/// Faces that lie on each other in part put right, in each plane: where two look opposite
/// ways (solids that touch over part of a face; a face a cut left lying on the one it was cut
/// from) both lose what they share, and where two look the same way the later loses it. What
/// [`settle`] does for faces with the same outline, for any that overlap. The pieces meet
/// their neighbours part way along edges, which [`Sheet::mend`] puts right after. Gives the
/// corners and triangles after the cut, `None` when nothing was cut.
fn flatten(points: &[Point3], sheet: &Sheet) -> Option<(Vec<Point3>, Sheet)> {
    let triangles = &sheet.triangles;
    // The triangles by the plane they lie in: its normal, the one of the two that has its
    // largest part positive, and how far it is from the origin. Ordered, so the triangles of
    // one plane come in the same order on every run.
    let mut planes: Vec<Option<Vec3>> = Vec::new();
    let mut buckets: BTreeMap<([i32; 3], i64), Vec<usize>> = BTreeMap::new();
    for (index, t) in triangles.iter().enumerate() {
        let facing = normal(points, *t).map(|n| {
            let most = n
                .to_array()
                .into_iter()
                .max_by(|x, y| x.abs().total_cmp(&y.abs()));
            if most.is_some_and(|most| most < 0.0) {
                -n
            } else {
                n
            }
        });
        if let (Some(n), Some(&corner)) = (facing, points.get(t[0] as usize)) {
            let level = n.dot(corner.to_vec());
            buckets
                .entry((
                    n.to_array().map(|x| (x * 1e4).round() as i32),
                    (level / ON_EDGE).floor() as i64,
                ))
                .or_default()
                .push(index);
        }
        planes.push(facing);
    }
    let mut group: Vec<usize> = (0..triangles.len()).collect();
    for ((facing, level), members) in &buckets {
        let Some(&head) = members.first() else {
            continue;
        };
        let next = buckets
            .get(&(*facing, level.saturating_add(1)))
            .and_then(|above| above.first());
        for other in members.iter().skip(1).chain(next) {
            union_find::join(&mut group, head, *other);
        }
    }
    let mut in_plane: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for index in buckets.values().flatten() {
        in_plane
            .entry(union_find::root(&mut group, *index))
            .or_default()
            .push(*index);
    }

    let mut cut: Map<usize, (bool, Vec<Vec<Corner>>)> = Map::default();
    for members in in_plane.values().filter(|members| members.len() > 1) {
        let Some(&head) = members.first() else {
            continue;
        };
        let Some(Some(n)) = planes.get(head).copied() else {
            continue;
        };
        let Some(&origin) = triangles.get(head).and_then(|t| points.get(t[0] as usize)) else {
            continue;
        };
        let least = (0..3)
            .zip(n.to_array())
            .min_by(|(_, x), (_, y)| x.abs().total_cmp(&y.abs()))
            .map_or(0, |(at, _)| at);
        let seed = Vec3::from_array([0, 1, 2].map(|at| if at == least { 1.0 } else { 0.0 }));
        let u = n.cross(seed);
        let length = u.dot(u).sqrt();
        let u = u / length;
        let v = n.cross(u);
        let mut laid: Vec<Laid> = Vec::new();
        for index in members {
            let Some(t) = triangles.get(*index) else {
                continue;
            };
            let [Some(a), Some(b), Some(c)] = t.map(|c| points.get(c as usize).copied()) else {
                continue;
            };
            let corners = [a, b, c].map(|p| {
                let from = p - origin;
                ([from.dot(u), from.dot(v)], p)
            });
            if corners
                .iter()
                .any(|(_, p)| (*p - origin).dot(n).abs() > ON_EDGE)
            {
                continue;
            }
            let up = area2(&corners) > 0.0;
            let [first, second, third] = corners;
            let corners = if up { corners } else { [first, third, second] };
            let low = corners.iter().fold([f64::MAX; 2], |[lx, ly], ([x, y], _)| {
                [lx.min(*x), ly.min(*y)]
            });
            let high = corners.iter().fold([f64::MIN; 2], |[hx, hy], ([x, y], _)| {
                [hx.max(*x), hy.max(*y)]
            });
            laid.push(Laid {
                index: *index,
                up,
                corners,
                low,
                high,
            });
        }
        // Those that overlap, found along one axis.
        laid.sort_by(|a, b| a.low[0].total_cmp(&b.low[0]));
        let mut over: Vec<Vec<usize>> = vec![Vec::new(); laid.len()];
        for (i, first) in laid.iter().enumerate() {
            for (j, second) in laid.iter().enumerate().skip(i + 1) {
                if second.low[0] >= first.high[0] {
                    break;
                }
                if second.low[1] < first.high[1]
                    && first.low[1] < second.high[1]
                    && overlap(&first.corners.map(|c| c.0), &second.corners.map(|c| c.0))
                {
                    if let Some(list) = over.get_mut(i) {
                        list.push(j);
                    }
                    if let Some(list) = over.get_mut(j) {
                        list.push(i);
                    }
                }
            }
        }
        for (flat, over) in laid.iter().zip(&over) {
            let takers: Vec<&Laid> = over
                .iter()
                .filter_map(|j| laid.get(*j))
                .filter(|other| other.up != flat.up || other.index < flat.index)
                .collect();
            if takers.is_empty() {
                continue;
            }
            let mut pieces = vec![flat.corners.to_vec()];
            for taker in takers {
                let triangle = taker.corners.map(|c| c.0);
                pieces = pieces
                    .into_iter()
                    .flat_map(|piece| minus(piece, &triangle))
                    .collect();
                if pieces.len() > MOST_PIECES {
                    return None;
                }
            }
            cut.insert(flat.index, (flat.up, pieces));
        }
    }
    if cut.is_empty() {
        return None;
    }
    // The triangles again, those that were cut as their pieces.
    let mut points = points.to_vec();
    let mut known: Map<[u64; 3], u32> = Map::default();
    let mut out = Sheet::default();
    for (index, (t, owner)) in sheet.triangles.iter().zip(&sheet.part).enumerate() {
        let Some((up, pieces)) = cut.get(&index) else {
            out.triangles.push(*t);
            out.part.push(*owner);
            continue;
        };
        for piece in pieces {
            let corners: Vec<u32> = piece
                .iter()
                .map(|(_, p)| {
                    let bits = bits(*p);
                    // Its own corners are the ones it had; a new one is new once.
                    t.iter()
                        .copied()
                        .find(|c| {
                            points
                                .get(*c as usize)
                                .is_some_and(|q| self::bits(*q) == bits)
                        })
                        .unwrap_or_else(|| {
                            *known.entry(bits).or_insert_with(|| {
                                points.push(*p);
                                points.len() as u32 - 1
                            })
                        })
                })
                .collect();
            let (Some(&a), Some(&first)) = (corners.first(), piece.first()) else {
                continue;
            };
            for (pair, ends) in corners.windows(2).zip(piece.windows(2)).skip(1) {
                let (&[b, c], &[at_b, at_c]) = (pair, ends) else {
                    continue;
                };
                if a != b && b != c && a != c && wide(&[first, at_b, at_c]) {
                    out.triangles.push(if *up { [a, b, c] } else { [a, c, b] });
                    out.part.push(*owner);
                }
            }
        }
    }
    Some((points, out))
}

/// Most triangles a surface may have for its sheets to be turned outward: each sheet is
/// looked at against all of it.
const MOST_TO_TURN: usize = 40_000;

/// The sheets of a surface that has no open edge, each turned to face out of what the surface
/// bounds: a surface model need not say which way its faces look, and where several solids'
/// skins meet along an edge, the faces there pair up only when each looks outwards. A sheet is
/// what hangs together over the edges two faces share; whether it looks outwards is told by
/// what a line from just in front of it crosses on its way out. Gives the triangles when any
/// was turned.
fn turned_outward(points: &[Point3], triangles: &[[u32; 3]]) -> Option<Vec<[u32; 3]>> {
    const WAYS: [Vec3; 3] = [
        Vec3::new(0.371_390_7, 0.557_086_0, 0.742_781_4),
        Vec3::new(-0.666_666_7, 0.333_333_3, 0.666_666_7),
        Vec3::new(0.267_261_2, -0.801_783_7, 0.534_522_5),
    ];
    if triangles.len() > MOST_TO_TURN {
        return None;
    }
    let mut at_edge: Map<(u32, u32), Vec<(usize, bool)>> = Map::default();
    at_edge.reserve(triangles.len() * 2);
    for (index, t) in triangles.iter().enumerate() {
        for (a, b) in sides(*t) {
            at_edge.entry(key(a, b)).or_default().push((index, a < b));
        }
    }
    if at_edge.values().any(|faces| faces.len() < 2) {
        return None;
    }
    // The sheets, each triangle turned to agree with the first of its sheet.
    let mut sheet = vec![usize::MAX; triangles.len()];
    let mut turned = vec![false; triangles.len()];
    let mut sheets: Vec<Vec<usize>> = Vec::new();
    for seed in 0..triangles.len() {
        match sheet.get_mut(seed) {
            Some(slot) if *slot == usize::MAX => *slot = sheets.len(),
            _ => continue,
        }
        let mut members = vec![seed];
        let mut at = 0;
        while let Some(index) = members.get(at).copied() {
            at += 1;
            let Some(&t) = triangles.get(index) else {
                continue;
            };
            for (a, b) in sides(t) {
                let Some(&[first, second]) = at_edge.get(&key(a, b)).map(Vec::as_slice) else {
                    continue;
                };
                let (other, way) = if first.0 == index { second } else { first };
                // Neighbours of one way round run opposite ways along the edge between them.
                let turn = turned.get(index).copied().unwrap_or(false) ^ ((a < b) == way);
                let Some(&there) = sheet.get(other) else {
                    continue;
                };
                if there == usize::MAX {
                    if let Some(slot) = sheet.get_mut(other) {
                        *slot = sheets.len();
                    }
                    if let Some(slot) = turned.get_mut(other) {
                        *slot = turn;
                    }
                    members.push(other);
                } else if turned.get(other) != Some(&turn) {
                    // A strip with a half turn in it has no outside.
                    return None;
                }
            }
        }
        sheets.push(members);
    }
    let corners = |t: &[u32; 3]| -> Option<[Point3; 3]> {
        let [a, b, c] = t.map(|c| points.get(c as usize).copied());
        Some([a?, b?, c?])
    };
    // How many triangles a line from `from` along `way` crosses; `None` when it grazes one.
    let crossed = |from: Point3, way: Vec3| -> Option<usize> {
        let mut count = 0;
        for [a, b, c] in triangles.iter().filter_map(corners) {
            let (e1, e2) = (b - a, c - a);
            let p = way.cross(e2);
            let det = e1.dot(p);
            let size = e1.dot(e1).sqrt() * e2.dot(e2).sqrt();
            if det.abs() <= 1e-9 * size {
                continue;
            }
            let s = from - a;
            let u = s.dot(p) / det;
            let q = s.cross(e1);
            let v = way.dot(q) / det;
            let along = e2.dot(q) / det;
            if along <= 0.0 || u < -1e-9 || v < -1e-9 || u + v > 1.0 + 1e-9 {
                continue;
            }
            if u < 1e-9 || v < 1e-9 || u + v > 1.0 - 1e-9 {
                return None;
            }
            count += 1;
        }
        Some(count)
    };
    let mut turn_these: Vec<usize> = Vec::new();
    for members in &sheets {
        // Its largest triangles speak for it.
        let mut largest: Vec<(f64, usize)> = members
            .iter()
            .filter_map(|index| {
                let [a, b, c] = triangles.get(*index).and_then(corners)?;
                let n = (b - a).cross(c - a);
                Some((n.dot(n), *index))
            })
            .collect();
        largest.sort_by(|x, y| y.0.total_cmp(&x.0));
        let (mut inwards, mut outwards) = (0, 0);
        for (area, index) in largest.into_iter().take(5) {
            let Some([a, b, c]) = triangles.get(index).and_then(corners) else {
                continue;
            };
            let n = (b - a).cross(c - a);
            let length = area.sqrt();
            if length < 1e-9 {
                continue;
            }
            let facing = if turned.get(index) == Some(&true) {
                -1.0
            } else {
                1.0
            };
            let ahead =
                |a: f64, b: f64, c: f64, n: f64| (a + b + c) / 3.0 + n / length * facing * 1e-4;
            let from = Point3::new(
                ahead(a.x, b.x, c.x, n.x),
                ahead(a.y, b.y, c.y, n.y),
                ahead(a.z, b.z, c.z, n.z),
            );
            // A point in front of a face that looks outwards is outside: a line from it
            // crosses the surface an even number of times.
            match WAYS.iter().find_map(|way| crossed(from, *way)) {
                Some(count) if count % 2 == 1 => inwards += 1,
                Some(_) => outwards += 1,
                None => {}
            }
        }
        let turn = inwards > outwards;
        turn_these.extend(
            members
                .iter()
                .copied()
                .filter(|index| turned.get(*index).is_some_and(|turned| *turned != turn)),
        );
    }
    if turn_these.is_empty() {
        return None;
    }
    let mut out = triangles.to_vec();
    for index in &turn_these {
        if let Some(t) = out.get_mut(*index) {
            let [a, b, c] = *t;
            *t = [a, c, b];
        }
    }
    Some(out)
}

/// A mesh as its shells: what of it hangs together over the corners its triangles name and is
/// closed, each on its own, and the rest of it as one. A reader hands over an item's shells
/// side by side in one mesh, their corners their own (a surface model of several solids'
/// skins); told apart here, each closed one is a solid whatever it lies against.
fn shells(mesh: &Mesh) -> Vec<Mesh> {
    let positions = mesh.positions();
    let mut group: Vec<usize> = (0..positions.len()).collect();
    let within = |t: &&[u32; 3]| t.iter().all(|c| (*c as usize) < positions.len());
    for &[a, b, c] in mesh.triangles().iter().filter(within) {
        for (from, to) in [(a, b), (b, c)] {
            union_find::join(&mut group, from as usize, to as usize);
        }
    }
    let mut pieces: BTreeMap<usize, Vec<[u32; 3]>> = BTreeMap::new();
    for t in mesh.triangles().iter().filter(within) {
        pieces
            .entry(union_find::root(&mut group, t[0] as usize))
            .or_default()
            .push(*t);
    }
    if pieces.len() < 2 {
        return vec![mesh.clone()];
    }
    let mut out = Vec::new();
    let mut rest: Vec<[u32; 3]> = Vec::new();
    for piece in pieces.into_values() {
        if closed(&piece) {
            out.push(used(positions, &piece));
        } else {
            rest.extend(piece);
        }
    }
    if !rest.is_empty() {
        out.push(used(positions, &rest));
    }
    out
}

/// The parts of a body as one mesh: each put right on its own; solids that touch over whole
/// faces made one solid; what is given twice kept once; and solids that only touch along an
/// edge told apart (see `apart`). Triangles naming a missing corner, or with a corner that is
/// not finite, are passed over.
#[must_use]
pub fn join(parts: &[Mesh]) -> Mesh {
    let parts: Vec<Mesh> = parts.iter().flat_map(shells).collect();
    let tidied: Vec<(Mesh, bool)> = parts
        .iter()
        .filter(|part| !part.is_empty())
        .map(tidy)
        .collect();
    let mut joined = Joined::default();
    for (at, (mesh, _)) in tidied.iter().enumerate() {
        joined.add(mesh, at as u32);
    }
    let solid = |part: u32| tidied.get(part as usize).is_some_and(|(_, closed)| *closed);
    // Solids that lost the face between them are one solid.
    let mut one: Vec<usize> = (0..tidied.len()).collect();
    let points = joined.points;
    let mut sheet = joined.sheet;
    if tidied.len() > 1 {
        // A part given twice is there once.
        let mut own: Vec<Vec<[u32; 3]>> = vec![Vec::new(); tidied.len()];
        for (t, part) in sheet.triangles.iter().zip(&sheet.part) {
            let least = (0..3)
                .zip(*t)
                .min_by_key(|(_, corner)| *corner)
                .map_or(0, |(at, _)| at);
            if let Some(own) = own.get_mut(*part as usize) {
                own.push(rotated(*t, least));
            }
        }
        let mut known: Set<Vec<[u32; 3]>> = Set::default();
        let again: Vec<bool> = own
            .into_iter()
            .map(|mut own| {
                own.sort_unstable();
                !known.insert(own)
            })
            .collect();
        let once = |part: &u32| !again.get(*part as usize).copied().unwrap_or(false);
        sheet.triangles = sheet
            .triangles
            .iter()
            .zip(&sheet.part)
            .filter(|(_, part)| once(part))
            .map(|(t, _)| *t)
            .collect();
        sheet.part.retain(once);

        let (kept, met) = without_doubles(&points, &sheet, |group| {
            // Solids that touch share the face inside their union; open parts that have the
            // same face have it twice. What one part has twice is as that part was put
            // right, and a solid keeps its face whatever lies on it.
            let part_of = |at: &usize| sheet.part.get(*at).copied();
            let apart = group
                .windows(2)
                .any(|pair| matches!(pair, [a, b] if part_of(a) != part_of(b)));
            let solids = group
                .iter()
                .filter(|at| part_of(at).is_some_and(solid))
                .count();
            match (apart, solids) {
                (true, 0) => Twice::KeepOne,
                (true, all) if all == group.len() => Twice::Meet,
                _ => Twice::Leave,
            }
        });
        for (a, b) in met {
            if let (Some(&a), Some(&b)) = (sheet.part.get(a), sheet.part.get(b)) {
                union_find::join(&mut one, a as usize, b as usize);
            }
        }
        if kept.len() < sheet.triangles.len() {
            sheet = sheet.taken(&kept);
        }
        sheet.mend(&points);
    }
    // A solid stays closed whatever touches it; the open parts may close each other.
    let of: Vec<u32> = (0..tidied.len() as u32)
        .map(|part| {
            if solid(part) {
                union_find::root(&mut one, part as usize) as u32
            } else {
                u32::MAX
            }
        })
        .collect();
    let told = |points: &[Point3], triangles: &[[u32; 3]], part: &[u32]| {
        apart(points, triangles, |index| {
            part.get(index)
                .and_then(|part| of.get(*part as usize))
                .copied()
                .unwrap_or(u32::MAX)
        })
    };
    let made = told(&points, &sheet.triangles, &sheet.part);
    if shown_closed(&made) {
        return made.outwards();
    }
    // What has no open edge and still is not closed may have faces that look the wrong way.
    if let Some(turned) = turned_outward(&points, &sheet.triangles) {
        let again = told(&points, &turned, &sheet.part);
        if shown_closed(&again) {
            return again.outwards();
        }
    }
    // Or faces that lie on each other in part.
    if let Some((points, mut sheet)) = flatten(&points, &sheet) {
        sheet.mend(&points);
        let again = told(&points, &sheet.triangles, &sheet.part);
        if shown_closed(&again) {
            return again.outwards();
        }
        if let Some(turned) = turned_outward(&points, &sheet.triangles) {
            let again = told(&points, &turned, &sheet.part);
            if shown_closed(&again) {
                return again.outwards();
            }
        }
    }
    made
}

/// Whether a mesh is closed as whoever shows it sees it: corners the same when exactly equal,
/// every edge shared by two triangles that run opposite ways along it.
#[must_use]
pub fn shown_closed(mesh: &Mesh) -> bool {
    let mut ids: Map<[u64; 3], u32> = Map::default();
    ids.reserve(mesh.positions().len());
    let mut ways: Map<(u32, u32), (u32, i32)> = Map::default();
    ways.reserve(mesh.triangles().len() * 2);
    for t in mesh.triangles() {
        let mut c = [0; 3];
        for (slot, i) in c.iter_mut().zip(t) {
            let Some(p) = mesh.positions().get(*i as usize) else {
                return false;
            };
            let next = ids.len() as u32;
            *slot = *ids.entry(bits(*p)).or_insert(next);
        }
        for (a, b) in sides(c) {
            let way = ways.entry(key(a, b)).or_default();
            way.0 += 1;
            way.1 += if a < b { 1 } else { -1 };
        }
    }
    !ways.is_empty() && ways.values().all(|(count, net)| *count == 2 && *net == 0)
}

/// A piece of a mesh being taken out: its corners by their bits, the corners, its triangles.
type Piece = (Map<[u64; 3], u32>, Vec<Point3>, Vec<[u32; 3]>);

/// The closed pieces of a closed mesh [`join`] made: what hangs together over corners that are
/// exactly equal. A mesh that is open comes back whole.
#[must_use]
pub fn islands(mesh: &Mesh) -> Vec<Mesh> {
    if !shown_closed(mesh) {
        return vec![mesh.clone()];
    }
    let mut ids: Map<[u64; 3], usize> = Map::default();
    ids.reserve(mesh.positions().len());
    let corner: Vec<usize> = mesh
        .positions()
        .iter()
        .map(|p| {
            let next = ids.len();
            *ids.entry(bits(*p)).or_insert(next)
        })
        .collect();
    let mut group: Vec<usize> = (0..ids.len()).collect();
    let of = |i: u32| corner.get(i as usize).copied().unwrap_or(0);
    for &[a, b, c] in mesh.triangles() {
        for (from, to) in [(a, b), (b, c)] {
            union_find::join(&mut group, of(from), of(to));
        }
    }
    // Each piece's corners and triangles, its corners welded where exactly equal.
    let mut pieces: BTreeMap<usize, Piece> = BTreeMap::new();
    for t in mesh.triangles() {
        // `shown_closed` found every corner there.
        let Some(points) = mesh.corners(*t) else {
            continue;
        };
        let (ids, positions, triangles) = pieces
            .entry(union_find::root(&mut group, of(t[0])))
            .or_default();
        let t = points.map(|p| {
            *ids.entry(bits(p)).or_insert_with(|| {
                positions.push(p);
                positions.len() as u32 - 1
            })
        });
        triangles.push(t);
    }
    pieces
        .into_values()
        .map(|(_, positions, triangles)| Mesh::new(positions, triangles))
        .collect()
}

/// How many times planar triangles wind round `q`: the exact solid angle each subtends,
/// summed and divided by a full sphere (the pin's `mesh_reduce::volume::winding_number`).
/// About one inside a closed outward shell, nought outside; only shells' nesting reads it,
/// never a body's shape.
fn winding_number(triangles: &[[Point3; 3]], q: Point3) -> f64 {
    let mut angle = 0.;
    for [a, b, c] in triangles {
        let (a, b, c) = (*a - q, *b - q, *c - q);
        let (la, lb, lc) = (a.length(), b.length(), c.length());
        angle += 2.
            * fmath::atan2(
                a.dot(b.cross(c)),
                la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb,
            );
    }
    angle / (4. * core::f64::consts::PI)
}

/// Assign inward shells of a closed boundary to the smallest enclosing outward shell. A
/// separate inside-out solid is not a void. Material boundaries have disjoint shells; once
/// their extents fit, a point on the inner shell determines which side it lies on: the
/// outward shell owns it when it winds round that point (a winding number above one half). A
/// shell with no corners is no cavity.
///
/// # Errors
///
/// [`MeshRefusal::Invalid`] when an outward shell that is weighed as an owner has a triangle
/// naming a corner it does not have, or a corner that is not finite.
pub fn cavity_owners(shells: &[Mesh]) -> Result<Vec<Option<usize>>, MeshRefusal> {
    let mut owners = vec![None; shells.len()];
    if shells.len() < 2 {
        return Ok(owners);
    }
    let volumes: Vec<f64> = shells.iter().map(Mesh::volume_mm3).collect();
    if !volumes.iter().any(|v| *v < 0.0) {
        return Ok(owners);
    }
    let bounds: Vec<Option<Extent3d>> = shells.iter().map(Mesh::bounds).collect();
    // The outward shells, smallest first.
    let mut positive: Vec<(f64, usize)> = volumes
        .iter()
        .enumerate()
        .filter(|(_, v)| **v > 0.0)
        .map(|(i, v)| (*v, i))
        .collect();
    positive.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut solids: Vec<Option<Vec<[Point3; 3]>>> = vec![None; shells.len()];
    let holes = volumes
        .iter()
        .enumerate()
        .zip(owners.iter_mut())
        .filter(|((_, v), _)| **v < 0.0);
    for ((hole, &volume), owner) in holes {
        let (Some(Some(inner)), Some(&corner)) = (
            bounds.get(hole),
            shells.get(hole).and_then(|shell| shell.positions().first()),
        ) else {
            continue;
        };
        for &(size, i) in &positive {
            let (Some(Some(outer)), Some(shell), Some(solid)) =
                (bounds.get(i), shells.get(i), solids.get_mut(i))
            else {
                continue;
            };
            let fits = zip_with(
                zip_with(outer.min().to_array(), outer.max().to_array(), |lo, hi| {
                    (lo, hi)
                }),
                zip_with(inner.min().to_array(), inner.max().to_array(), |a, b| {
                    (a, b)
                }),
                |(lo, hi), (a, b)| lo <= a && b <= hi,
            )
            .iter()
            .all(|fit| *fit);
            if size <= -volume || !fits {
                continue;
            }
            let triangles = match solid {
                Some(triangles) => triangles,
                None => solid.insert(solid_triangles(shell)?),
            };
            if winding_number(triangles, corner).abs() > 0.5 {
                *owner = Some(i);
                break;
            }
        }
    }
    Ok(owners)
}

/// A shell's triangles by their corners, refused when one names a corner the shell does not
/// have or a corner is not finite.
fn solid_triangles(shell: &Mesh) -> Result<Vec<[Point3; 3]>, MeshRefusal> {
    shell
        .triangles()
        .iter()
        .map(|t| {
            let corners = shell.corners(*t).ok_or(MeshRefusal::Invalid)?;
            if !corners.iter().all(|p| p.is_finite()) {
                return Err(MeshRefusal::Invalid);
            }
            Ok(corners)
        })
        .collect()
}

/// A closed boundary that looks out of the material it bounds. The mesh is welded and taken
/// apart into its shells ([`islands`]); when some inside-out shell is a cavity of another
/// ([`cavity_owners`]), every shell stays as it is but a separate inside-out solid, which is
/// turned. Otherwise every sheet is oriented as [`difference::orient`] does it.
///
/// # Errors
///
/// [`MeshRefusal::Invalid`] for a mesh with corners that are not finite or triangles naming
/// corners it does not have; [`MeshRefusal::Limit`] as [`Mesh::append`].
pub fn outward(mesh: &Mesh) -> Result<Mesh, MeshRefusal> {
    let mesh = mesh.welded()?;
    let shells = islands(&mesh);
    let owners = cavity_owners(&shells)?;
    if owners.iter().any(Option::is_some) {
        let mut boundary = Mesh::default();
        for (shell, owner) in shells.into_iter().zip(owners) {
            let shell = if owner.is_none() && shell.volume_mm3() < 0.0 {
                shell.inside_out()
            } else {
                shell
            };
            boundary.append(&shell)?;
        }
        return Ok(boundary);
    }
    let triangles = difference::orient(mesh.positions(), mesh.triangles())?;
    let (positions, _) = mesh.into_parts();
    Ok(Mesh::new(positions, triangles))
}

/// The solids of a closed mesh [`join`] made, each a mesh of its own: its closed pieces, those
/// that lie against each other over a face taken together (a wall cut into the blocks round
/// its window is one solid; the two halves a doorway leaves are two). A mesh that is open, or
/// that has a sheet of no volume among its pieces, comes back whole.
///
/// # Errors
///
/// [`MeshRefusal::Limit`] as [`Mesh::append`] (the pin wraps).
pub fn solids(mesh: &Mesh) -> Result<Vec<Mesh>, MeshRefusal> {
    let pieces = islands(mesh);
    if pieces.len() < 2 || pieces.iter().any(|piece| piece.volume_mm3().abs() < 1e-6) {
        return Ok(vec![mesh.clone()]);
    }
    let faces: Vec<Vec<Flat>> = pieces.iter().map(flats).collect();
    let boxes: Vec<Option<Extent3d>> = pieces.iter().map(Mesh::bounds).collect();
    let mut group: Vec<usize> = (0..pieces.len()).collect();
    for (first, (first_box, first_faces)) in boxes.iter().zip(&faces).enumerate() {
        for (second, (second_box, second_faces)) in
            boxes.iter().zip(&faces).enumerate().skip(first + 1)
        {
            let near = match (first_box, second_box) {
                (Some(first_box), Some(second_box)) => near(first_box, second_box),
                _ => false,
            };
            if near
                && union_find::root(&mut group, first) != union_find::root(&mut group, second)
                && lie_against(first_faces, second_faces)
            {
                union_find::join(&mut group, first, second);
            }
        }
    }
    let mut solids: BTreeMap<usize, Mesh> = BTreeMap::new();
    for (at, piece) in pieces.iter().enumerate() {
        solids
            .entry(union_find::root(&mut group, at))
            .or_default()
            .append(piece)?;
    }
    Ok(solids.into_values().collect())
}

/// Whether two boxes come within [`ON_EDGE`] of each other on every axis.
fn near(first: &Extent3d, second: &Extent3d) -> bool {
    zip_with(
        zip_with(first.min().to_array(), first.max().to_array(), |a, b| {
            (a, b)
        }),
        zip_with(second.min().to_array(), second.max().to_array(), |a, b| {
            (a, b)
        }),
        |(low, high), (l, h)| low <= h + ON_EDGE && l <= high + ON_EDGE,
    )
    .iter()
    .all(|near| *near)
}

/// A triangle as it lies in its plane: the plane's unit normal and distance from the origin,
/// and its corners.
struct Flat {
    normal: Vec3,
    level: f64,
    corners: [Point3; 3],
}

fn flats(mesh: &Mesh) -> Vec<Flat> {
    mesh.triangles()
        .iter()
        .filter_map(|t| {
            let corners = mesh.corners(*t)?;
            let [a, b, c] = corners;
            let n = (b - a).cross(c - a);
            let length = n.dot(n).sqrt();
            let normal = (length > 1e-9).then(|| n / length)?;
            Some(Flat {
                normal,
                level: normal.dot(a.to_vec()),
                corners,
            })
        })
        .collect()
}

/// Most pairs of triangles two pieces are compared over; heavier pieces are taken for one
/// solid unlooked at.
const MOST_PAIRS: usize = 4_000_000;

/// Whether two closed pieces lie against each other over some area: a triangle of each in one
/// plane, facing opposite ways, that overlap.
fn lie_against(first: &[Flat], second: &[Flat]) -> bool {
    if first.len().saturating_mul(second.len()) > MOST_PAIRS {
        return true;
    }
    first.iter().any(|a| {
        // The two coordinates the plane is seen in most squarely.
        let drop = (0..3)
            .zip(a.normal.to_array())
            .max_by(|(_, x), (_, y)| x.abs().total_cmp(&y.abs()))
            .map_or(2, |(at, _)| at);
        let seen = |p: Point3| match drop {
            0 => [p.y, p.z],
            1 => [p.z, p.x],
            _ => [p.x, p.y],
        };
        let mine = a.corners.map(seen);
        second.iter().any(|b| {
            a.normal.dot(b.normal) < -1.0 + 1e-9
                && (a.level + b.level).abs() < ON_EDGE
                && overlap(&mine, &b.corners.map(seen))
        })
    })
}

/// Whether two triangles in a plane overlap over some area: no edge of either has them on
/// opposite sides of it.
fn overlap(first: &[[f64; 2]; 3], second: &[[f64; 2]; 3]) -> bool {
    let apart = |of: &[[f64; 2]; 3]| {
        let [p, q, r] = *of;
        [(p, q), (q, r), (r, p)]
            .into_iter()
            .any(|([fx, fy], [tx, ty])| {
                let across = [ty - fy, fx - tx];
                let length = fmath::hypot(across[0], across[1]);
                if length < 1e-12 {
                    return false;
                }
                let along = |[x, y]: &[f64; 2]| (x * across[0] + y * across[1]) / length;
                let span = |t: &[[f64; 2]; 3]| {
                    t.iter()
                        .map(along)
                        .fold((f64::MAX, f64::MIN), |(low, high), x| {
                            (low.min(x), high.max(x))
                        })
                };
                let ((low, high), (l, h)) = (span(first), span(second));
                high.min(h) - low.max(l) <= SAME
            })
    };
    !apart(first) && !apart(second)
}

#[cfg(test)]
#[path = "mend_tests.rs"]
mod tests;
