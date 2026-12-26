// Written for solidcorex. Apache-2.0.
//! Needles taken out of a closed mesh before its faces are grown (row PF7346).
//!
//! A **needle** is a triangle whose third corner lies within the resolution of its longest
//! side: geometry under the resolution, which a body does not hold. Kept as a facet, it lies
//! flat with a neighbour across a short side, and the face the two make runs along the long
//! side and back beside itself, closer than one point is told from another.
//!
//! **How.** The needle `A B M` and the triangle `B A C` across its long side `A B` are made
//! `M A C` and `B M C`: the side `A B` turns to `M C`. The needle is gone, `M` splits the side
//! it lay on (it is where the triangles across the short sides end), and the surface moves by
//! the tetrahedron `A B C M`, no thicker than the resolution. The mesh keeps its vertices and
//! its count of triangles, and stays closed and manifold: `M C` is taken only where the mesh
//! has no such side yet. It is the source's treatment (the pin's `mesh_reconstruction::weld`
//! and `resolve_slivers`, #18259: the needle dropped, the one triangle on its long side split
//! at the third corner) as one step, at scx's resolution in place of the pin's weld distance,
//! `1e-7` of the mesh's size. Two needles on one long side, which the pin keeps, are taken in
//! turn: the first side turned leaves two smaller needles, each beside a facet.
//!
//! **It ends.** A side is turned only where that leaves fewer needles, or as many and a
//! shorter side, so no set of triangles comes back. A needle no turn helps stays, for the
//! faces' own refusals: one whose third corner is so near an end of its long side that the
//! facet cut there is a needle again. A mesh that is all needles and no thicker than the
//! resolution is refused by name ([`MeshRefusal::OnlyNeedles`]).
//!
//! **The resolution** is the document's, the one length the finished body is stamped with and
//! every later test of it (the check, the Booleans) reads. It is no share of the triangle's
//! own longest side: what makes a needle harmful is that its long side and the two others are
//! one place to those tests, which its height in mm alone decides. By a ratio, a facet 1 mm
//! high would go from a side of 10 m and a needle 1e-6 high stay on one of 0.1 mm.
//!
//! **What is stated.** The needle's area, its height and the tetrahedron `A B C M` are read
//! from the exact cross product and determinant of the corners given ([`Expansion`]) and
//! rounded up, and so are their sums. No length of the mesh enters them, so neither its place
//! nor another part of it hides a needle. A triangle goes only where its height rounded up is
//! within the resolution, and adds nothing only where its corners lie exactly on one line.
//! That height bounds the move because the foot of `M` lies on `A B` itself and not past an end,
//! which holds wherever `A B` is the longest side: it is taken by the exact lengths, since
//! two sides of one rounded length can leave `M` past the end by more than the resolution.

use std::collections::{BTreeSet, VecDeque};

use scx_brep::op::{Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, RegionId};
use scx_make::{Defect, MakeError};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::distance::{Fit, Proof, Short};
use crate::error::{MeshError, MeshRefusal};
use crate::faceted::{NONE, PAD_SHARE, charge, neighbours, poll, sides};
use crate::mesh::{TriMesh, VertexId};

/// A mesh without its needles, its triangles under the numbers they had.
pub(crate) struct Threaded {
    /// The mesh.
    pub(crate) mesh: TriMesh,
    /// The triangles a turn made, the largest first.
    pub(crate) turned: Vec<u32>,
    /// The area of the needles (mm²), rounded up; 0 only where each one's corners lie exactly
    /// on one line.
    area: f64,
    /// The most that taking them out moved the volume (mm³), rounded up; 0 only where every one
    /// lay exactly in the plane of the triangle beside it.
    moved: f64,
    /// The farthest a point of the surface moved (mm): the needles' heights, summed over the
    /// turns that reached one triangle, rounded up.
    reach: f64,
}

impl Threaded {
    /// The fit asked of a body against [`Threaded::mesh`] so that it holds against the mesh
    /// given, at least the resolution.
    pub(crate) fn fit(&self, fit: Fit, zone: f64) -> Fit {
        Fit {
            deviation: Length::from_mm((fit.deviation.mm() - self.reach).max(zone)),
        }
    }

    /// `proof`, made against [`Threaded::mesh`], as it stands against the mesh given: its
    /// distances widened by how far the needles moved the surface. A fit so near the
    /// resolution that the sum passes it is not proved.
    pub(crate) fn proof(&self, proof: Proof, fit: Fit) -> Proof {
        if self.reach == 0.0 {
            return proof;
        }
        match proof {
            Proof::Proven { deviation, lower } => {
                let most = round_up(deviation.mm() + self.reach);
                if most > fit.deviation.mm() {
                    return Proof::Unproven {
                        why: Short::Precision,
                    };
                }
                Proof::Proven {
                    deviation: Length::from_mm(most),
                    lower: Length::from_mm((lower.mm() - self.reach).next_down().max(0.0)),
                }
            }
            other => other,
        }
    }

    /// `body`, made from [`Threaded::mesh`], with the needles recorded as left out
    /// ([`Brep::removed`]), and the warning that says so; as it was where none had a width.
    pub(crate) fn noted(
        &self,
        body: Brep,
        doc: Document,
    ) -> Result<(Brep, Option<Warning>), MeshError> {
        if self.area == 0.0 {
            return Ok((body, None));
        }
        let how = Removal::Collapsed;
        let mut draft = body.into_draft();
        draft.note_removed(Removed {
            how,
            area: self.area,
            bound: self.moved,
            owed: None,
        });
        let (body, _) = draft
            .finish(&doc)
            .map_err(|u| MeshError::Make(Box::new(MakeError::Defect(Defect::Finish(u.cause)))))?;
        let warning = Warning {
            entity: Entity::Region(RegionId::OUTSIDE),
            kind: WarningKind::FeatureRemoved { how },
        };
        Ok((body, Some(warning)))
    }
}

/// `mesh`, closed, without its needles (see the module); `None` where it has none that can go.
pub(crate) fn threaded(
    mesh: &TriMesh,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Threaded>, MeshError> {
    let points = mesh.positions();
    let mut tris = mesh.triangles().to_vec();
    charge(budget, tris.len())?;
    let mut ready: VecDeque<u32> = (0_u32..)
        .zip(&tris)
        .filter(|(_, t)| needle(points, t, zone).is_some())
        .map(|(i, _)| i)
        .collect();
    if ready.is_empty() {
        return Ok(None);
    }
    let mut near = neighbours(mesh);
    let mut edges: BTreeSet<(VertexId, VertexId)> = tris
        .iter()
        .flat_map(sides)
        .map(|(a, b)| side(a, b))
        .collect();
    let (mut area, mut moved) = (0.0_f64, 0.0_f64);
    let mut turned: BTreeSet<u32> = BTreeSet::new();
    let mut reach = vec![0.0_f64; tris.len()];
    // A needle no turn helps yet is looked at again when a turn beside it changes the
    // triangle across its long side.
    while let Some(t) = ready.pop_front() {
        poll(stop)?;
        charge(budget, 1)?;
        let Some(&tri) = tris.get(t as usize) else {
            continue;
        };
        let Some(Needle {
            side: k,
            height,
            area: width,
        }) = needle(points, &tri, zone)
        else {
            continue;
        };
        let u = across(&near, t, k);
        let (a, b, m) = turned_from(&tri, k);
        let Some(&other) = tris.get(u as usize) else {
            continue;
        };
        let Some(j) = sides(&other).iter().position(|&s| s == (b, a)) else {
            continue;
        };
        let (_, _, c) = turned_from(&other, j);
        if c == m || edges.contains(&side(m, c)) {
            continue;
        }
        // The two triangles after the turn, in the two's own places.
        let made = [[m, a, c], [b, m, c]];
        let count = |ts: [&[VertexId; 3]; 2]| {
            ts.into_iter()
                .filter(|t| needle(points, t, zone).is_some())
                .count()
        };
        let (before, after) = (count([&tri, &other]), count([&made[0], &made[1]]));
        if after > before || after == before && length(points, m, c) >= length(points, a, b) {
            continue;
        }
        let volume = tetrahedron(points, [a, b, c, m]);
        // beyond the doubles' range: nothing could be stated of the turn
        if !(width.is_finite() && volume.is_finite()) {
            continue;
        }
        if width > 0.0 {
            area = round_up(area + width);
        }
        if volume > 0.0 {
            moved = round_up(moved + volume);
        }
        let before = [t, u]
            .into_iter()
            .filter_map(|i| reach.get(i as usize))
            .fold(0.0, |x: f64, &y| x.max(y));
        let far = if height > 0.0 {
            round_up(before + height)
        } else {
            before
        };
        for i in [t, u] {
            if let Some(r) = reach.get_mut(i as usize) {
                *r = far;
            }
        }
        edges.remove(&side(a, b));
        edges.insert(side(m, c));
        // The triangles round the pair: over b -> m and m -> a beside the needle, over
        // a -> c and c -> b beside the other.
        let [over_bm, over_ma] = [across(&near, t, (k + 1) % 3), across(&near, t, (k + 2) % 3)];
        let [over_ac, over_cb] = [across(&near, u, (j + 1) % 3), across(&near, u, (j + 2) % 3)];
        for (i, tri) in [(t, made[0]), (u, made[1])] {
            if let Some(slot) = tris.get_mut(i as usize) {
                *slot = tri;
            }
        }
        // t is now m a c, u is b m c: the sides b m, m a, a c and c b run as they did
        for (i, round) in [(t, [over_ma, over_ac, u]), (u, [over_bm, t, over_cb])] {
            if let Some(slot) = near.get_mut(i as usize) {
                *slot = round;
            }
        }
        // the sides they run the other way
        for (x, run, now) in [(over_ac, (c, a), t), (over_bm, (m, b), u)] {
            let k = tris
                .get(x as usize)
                .and_then(|t| sides(t).iter().position(|&s| s == run));
            let round = near.get_mut(x as usize);
            if let Some(slot) = k.zip(round).and_then(|(k, r)| r.get_mut(k)) {
                *slot = now;
            }
        }
        turned.extend([t, u]);
        ready.extend([t, u, over_bm, over_ma, over_ac, over_cb]);
    }
    if tris.iter().all(|t| needle(points, t, zone).is_some()) && thin(points, &tris, zone) {
        return Err(MeshError::Refused(MeshRefusal::OnlyNeedles {
            triangles: tris.len(),
        }));
    }
    if turned.is_empty() {
        return Ok(None);
    }
    let size = |i: u32| {
        tris.get(i as usize).map_or(0.0, |t| {
            let [a, b, c] = t.map(|v| at(points, v));
            (b - a).cross(c - a).length()
        })
    };
    let mut turned: Vec<u32> = turned.into_iter().collect();
    turned.sort_by(|&x, &y| size(y).total_cmp(&size(x)).then(x.cmp(&y)));
    Ok(Some(Threaded {
        mesh: TriMesh::checked(points.to_vec(), tris, mesh.accuracy())?,
        turned,
        area,
        moved,
        reach: reach.into_iter().fold(0.0, f64::max),
    }))
}

/// A triangle whose third corner lies within the resolution of its longest side.
struct Needle {
    /// That side (0 to 2, from the corner of that number).
    side: usize,
    /// How far the corner lies from it (mm), rounded up; 0 only for a corner exactly on it.
    height: f64,
    /// The triangle's area (mm²), rounded up; 0 with the height.
    area: f64,
}

/// `t` as a needle; `None` where it is none, or where its height rounded up passes `zone`.
fn needle(points: &[Point3], t: &[VertexId; 3], zone: f64) -> Option<Needle> {
    let mut long = (0, -1.0);
    for (k, (a, b)) in sides(t).into_iter().enumerate() {
        let l = length(points, a, b);
        if l > long.1 {
            long = (k, l);
        }
    }
    let (a, b, m) = turned_from(t, long.0);
    // Two sides that round to one length give one area, and heights a unit or two apart, so
    // this filter may take either.
    // perf: the rounded height settles nearly every triangle. The cross product of two sides
    // no longer than `l`, each rounded, is within some eight units of the last place of `l`
    // squared, so a height past the zone by sixteen of `l` is past it.
    if off(points, m, a, b) > zone + PAD_SHARE * long.1 {
        return None;
    }
    let k = longest(points, t);
    let (a, b, m) = turned_from(t, k);
    let twice = norm3_upper(cross(points, a, b, m).map(|c| c.enclosure().mag()));
    let (height, area) = if twice == 0.0 {
        (0.0, 0.0)
    } else {
        let [x, y, z] = apart(points, a, b).map(|d| d.enclosure().square());
        let long = (x + y + z).sqrt();
        // The quotient is over the length's lower end: an upper bound.
        ((Ivl::from(twice) / long).hi, round_up(0.5 * twice))
    };
    (height <= zone).then_some(Needle {
        side: k,
        height,
        area,
    })
}

/// The longest side of `t` by the exact lengths, the first of equals. The angles at its two ends
/// are then not obtuse (`2 AB.AM = AB^2 + AM^2 - BM^2 >= 0`), so the third corner's foot lies on it.
fn longest(points: &[Point3], t: &[VertexId; 3]) -> usize {
    let [first, second, third] = sides(t).map(|(a, b)| {
        let [x, y, z] = apart(points, a, b).map(|d| d.mul(&d));
        x.add(&y).add(&z)
    });
    let longer = |x: &Expansion, y: &Expansion| x.sub(y).sign() > 0;
    let (k, long) = if longer(&second, &first) {
        (1, second)
    } else {
        (0, first)
    };
    if longer(&third, &long) { 2 } else { k }
}

/// `b - a`, exactly.
fn apart(points: &[Point3], a: VertexId, b: VertexId) -> [Expansion; 3] {
    let (a, b) = (at(points, a), at(points, b));
    [
        Expansion::difference(b.x, a.x),
        Expansion::difference(b.y, a.y),
        Expansion::difference(b.z, a.z),
    ]
}

/// `(b - a) x (m - a)`, exactly.
fn cross(points: &[Point3], a: VertexId, b: VertexId, m: VertexId) -> [Expansion; 3] {
    let ([x, y, z], [u, v, w]) = (apart(points, a, b), apart(points, a, m));
    [
        y.mul(&w).sub(&z.mul(&v)),
        z.mul(&u).sub(&x.mul(&w)),
        x.mul(&v).sub(&y.mul(&u)),
    ]
}

/// The volume of the tetrahedron `a b c m`, rounded up; 0 only for four corners in one plane.
fn tetrahedron(points: &[Point3], [a, b, c, m]: [VertexId; 4]) -> f64 {
    let ([x, y, z], [u, v, w]) = (cross(points, a, b, m), apart(points, a, c));
    let six = x.mul(&u).add(&y.mul(&v)).add(&z.mul(&w)).enclosure().mag();
    if six == 0.0 {
        0.0
    } else {
        (Ivl::from(six) / Ivl::from(6.0)).hi
    }
}

/// Whether the closed `tris` are no thicker than `zone` in the mean: twice their volume over
/// their area, which for a plate is its thickness. Asked only of a mesh whose every triangle is
/// a needle, and to rounding. It is a mean over the whole mesh and no bound on its thickest
/// place: a mesh of needles that is thicker in the mean goes on to the faces' own refusals.
fn thin(points: &[Point3], tris: &[[VertexId; 3]], zone: f64) -> bool {
    let from = tris.first().map_or(Point3::ORIGIN, |t| at(points, t[0]));
    let (mut six, mut twice) = (0.0_f64, 0.0_f64);
    for t in tris {
        let [a, b, c] = t.map(|v| at(points, v) - from);
        six += a.dot(b.cross(c));
        twice += (b - a).cross(c - a).length();
    }
    // 2 (six / 6) <= zone (twice / 2)
    six.abs() <= 1.5 * zone * twice
}

/// `t`'s corners from the one numbered `k`.
fn turned_from(t: &[VertexId; 3], k: usize) -> (VertexId, VertexId, VertexId) {
    let [a, b, c] = *t;
    match k {
        0 => (a, b, c),
        1 => (b, c, a),
        _ => (c, a, b),
    }
}

fn side(a: VertexId, b: VertexId) -> (VertexId, VertexId) {
    if a < b { (a, b) } else { (b, a) }
}

fn across(near: &[[u32; 3]], t: u32, k: usize) -> u32 {
    near.get(t as usize)
        .and_then(|n| n.get(k))
        .copied()
        .unwrap_or(NONE)
}

fn at(points: &[Point3], v: VertexId) -> Point3 {
    points.get(v.index()).copied().unwrap_or(Point3::ORIGIN)
}

fn length(points: &[Point3], a: VertexId, b: VertexId) -> f64 {
    (at(points, b) - at(points, a)).length()
}

/// How far `m` lies from the line through `a` and `b`, to rounding; 0 where they are one point.
fn off(points: &[Point3], m: VertexId, a: VertexId, b: VertexId) -> f64 {
    let (a, b, m) = (at(points, a), at(points, b), at(points, m));
    let d = b - a;
    let l = d.length();
    if l > 0.0 {
        d.cross(m - a).length() / l
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::*;

    const ZONE: f64 = 1e-5;

    /// A small linear congruential generator, for shapes that come back the same.
    struct Draw(u64);

    impl Draw {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((self.0 >> 33) % n as u64) as usize
        }

        fn unit(&mut self) -> f64 {
            self.below(1 << 20) as f64 / f64::from(1 << 20)
        }
    }

    /// How the strip between a side and the points along it is cut into needles.
    #[derive(Clone, Copy, Debug)]
    enum Cut {
        /// All from the side's first end.
        Fan,
        /// From each end in turn.
        Zigzag,
        /// Anywhere.
        Any,
    }

    /// The needles of the polygon `ring[i..=j]`, over its side from `ring[i]` to `ring[j]`.
    fn cut(ring: &[u32], i: usize, j: usize, how: Cut, d: &mut Draw, out: &mut Vec<[VertexId; 3]>) {
        if j < i + 2 {
            return;
        }
        let k = match how {
            Cut::Fan => j - 1,
            Cut::Zigzag if (j - i).is_multiple_of(2) => j - 1,
            Cut::Zigzag => i + 1,
            Cut::Any => i + 1 + d.below(j - i - 1),
        };
        out.push([ring[i], ring[j], ring[k]].map(VertexId));
        cut(ring, i, k, how, d, out);
        cut(ring, k, j, how, d, out);
    }

    /// A 10 mm cube whose top meets its front in `n` points along their side, each up to `high`
    /// from it either way in the top's plane and down the front; the front ends at the side and
    /// the top at the points, so the needles between the two close the mesh.
    fn cube(n: usize, high: f64, how: Cut, d: &mut Draw) -> TriMesh {
        let mut points: Vec<Point3> = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ]
        .map(Point3::from_array)
        .to_vec();
        let mut ring = vec![4_u32];
        for i in 1..=n {
            let x = 10.0 * (i as f64 + 0.3 * d.unit()) / (n + 1) as f64;
            let (y, z) = (high * (2.0 * d.unit() - 1.0), high * (d.unit() - 1.0));
            ring.push(points.len() as u32);
            points.push(Point3::new(x, y * 0.7, 10.0 + z * 0.7));
        }
        ring.push(5);
        let mut tris: Vec<[VertexId; 3]> = [
            [0, 2, 1],
            [0, 3, 2],
            [5, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [1, 2, 6],
            [1, 6, 5],
            [2, 3, 7],
            [2, 7, 6],
            [3, 0, 4],
            [3, 4, 7],
        ]
        .map(|t| t.map(VertexId))
        .to_vec();
        tris.extend(ring.windows(2).map(|w| [w[0], w[1], 7].map(VertexId)));
        cut(&ring, 0, n + 1, how, d, &mut tris);
        let mesh = TriMesh::checked(points, tris, Length::ZERO).unwrap();
        mesh.check_closed().unwrap();
        mesh
    }

    fn volume(m: &TriMesh) -> f64 {
        m.triangles()
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| at(m.positions(), v) - Point3::new(5.0, 5.0, 5.0));
                a.dot(b.cross(c)) / 6.0
            })
            .sum()
    }

    fn without(m: &TriMesh) -> Option<Threaded> {
        threaded(m, ZONE, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// Chains, fans and any other cut of up to 40 needles between one side and the points along
    /// it: all go, the mesh stays closed with every side run once each way (`checked`,
    /// `check_closed`), each vertex keeps a triangle, no triangle turns over, and the volume moves by
    /// no more than is stated.
    #[test]
    fn needles_in_chains_and_fans_all_go_and_the_mesh_stays_closed() {
        let mut d = Draw(7);
        for how in [Cut::Fan, Cut::Zigzag, Cut::Any] {
            for n in [1, 2, 3, 5, 8, 13, 40] {
                for high in [0.0, 3e-9, 3e-7, 4e-6] {
                    let what = format!("{how:?} of {n}, {high} high");
                    let given = cube(n, high, how, &mut d);
                    let made = without(&given).unwrap_or_else(|| panic!("{what}: none found"));
                    let m = &made.mesh;
                    m.check_closed().unwrap();
                    assert_eq!(m.positions(), given.positions(), "{what}");
                    assert_eq!(m.triangles().len(), given.triangles().len(), "{what}");
                    let left = m
                        .triangles()
                        .iter()
                        .filter(|t| needle(m.positions(), t, ZONE).is_some())
                        .count();
                    assert_eq!(left, 0, "{what}: needles left");
                    let used: BTreeSet<VertexId> =
                        m.triangles().iter().flatten().copied().collect();
                    assert_eq!(used.len(), m.positions().len(), "{what}");
                    for t in m.triangles() {
                        let [a, b, c] = t.map(|v| at(m.positions(), v));
                        let out = (b - a).cross(c - a).dot(a - Point3::new(5.0, 5.0, 5.0));
                        assert!(out > 0.0, "{what}: {t:?} faces in");
                    }
                    let change = (volume(m) - volume(&given)).abs();
                    assert!(
                        change <= made.moved + 1e-12,
                        "{what}: moved {change}, stated {}",
                        made.moved
                    );
                    assert!(
                        made.reach <= (n as f64 + 1.0) * 2.0 * ZONE,
                        "{what}: {}",
                        made.reach
                    );
                }
            }
        }
    }

    /// One needle, by its height against the resolution, whatever its long side: 1.01 of the
    /// resolution stays and 0.99 goes, on a cube of 0.1, 10 and 10 000 mm.
    #[test]
    fn a_needle_goes_by_its_height_and_not_by_its_share_of_the_side() {
        for scale in [0.01, 1.0, 1000.0] {
            for (share, goes) in [(0.99, true), (1.01, false)] {
                let mut points: Vec<Point3> = cube(1, 0.0, Cut::Fan, &mut Draw(1))
                    .positions()
                    .iter()
                    .map(|p| Point3::new(p.x * scale, p.y * scale, p.z * scale))
                    .collect();
                points[8].y = share * ZONE;
                let tris = cube(1, 0.0, Cut::Fan, &mut Draw(1)).triangles().to_vec();
                let m = TriMesh::checked(points, tris, Length::ZERO).unwrap();
                assert_eq!(without(&m).is_some(), goes, "scale {scale}, {share}");
            }
        }
    }

    /// A tetrahedron 3e-7 mm thick with every side over 1 mm: each triangle is a needle.
    #[test]
    fn a_mesh_of_needles_alone_is_refused_by_name() {
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(3.0, 3e-7, 0.0),
            Point3::new(6.0, 0.0, 3e-7),
        ];
        let tris = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]].map(|t| t.map(VertexId));
        let m = TriMesh::checked(points, tris.to_vec(), Length::ZERO).unwrap();
        let r = threaded(&m, ZONE, &mut Budget::unlimited(), &Stop::new());
        assert!(matches!(
            r,
            Err(MeshError::Refused(MeshRefusal::OnlyNeedles {
                triangles: 4
            }))
        ));
    }

    /// The two tetrahedra over `A B`, one down to `c` and one to `d`, as a closed mesh with the
    /// needle `A B M` against the triangle `B A C`: once `A B` is turned the volume has moved by
    /// the tetrahedron `A B C M`.
    fn halves([a, b, m, c, d]: [[f64; 3]; 5]) -> (Vec<Point3>, Vec<[u32; 3]>) {
        (
            [a, b, m, c, d].map(Point3::from_array).to_vec(),
            vec![
                [0, 1, 2],
                [1, 0, 3],
                [0, 2, 4],
                [2, 1, 4],
                [3, 0, 4],
                [1, 3, 4],
            ],
        )
    }

    fn joined(parts: &[(Vec<Point3>, Vec<[u32; 3]>)]) -> TriMesh {
        let (mut points, mut tris) = (Vec::new(), Vec::new());
        for (p, t) in parts {
            let from = points.len() as u32;
            points.extend(p);
            tris.extend(t.iter().map(|t| t.map(|v| VertexId(v + from))));
        }
        let mesh = TriMesh::checked(points, tris, Length::ZERO).unwrap();
        mesh.check_closed().unwrap();
        mesh
    }

    /// `stated` is no less than `truth`, itself a double or two from exact, and no looser than
    /// a few roundings.
    fn covers(stated: f64, truth: f64, what: &str) {
        assert!(
            stated >= truth * (1.0 - 4e-16) && stated <= truth * (1.0 + 1e-12),
            "{what}: stated {stated:e}, is {truth:e}"
        );
    }

    /// A needle 3e-7 high on a side of `size` along X at `x`, square to the front below it: area
    /// `size 3e-7 / 2`, and `size^2 3e-7 / 6` over the front's triangle.
    fn small(x: f64, size: f64) -> (Vec<Point3>, Vec<[u32; 3]>) {
        halves([
            [x, 0.0, size],
            [x + size, 0.0, size],
            [x + 0.5 * size, 3e-7, size],
            [x, 0.0, 0.0],
            [x + 0.5 * size, size, size],
        ])
    }

    /// The needle of the block (area 1.5e-6, tetrahedron 5e-6) says the same wherever it stands,
    /// and whatever stands elsewhere: 1e8 out along X, where a share of the largest coordinate
    /// passes its height, and at the origin with a part of the mesh 1e8 away.
    #[test]
    fn a_needle_far_out_or_beside_a_far_part_is_stated_in_full() {
        let far_part = halves([
            [1e8, 0.0, 10.0],
            [1e8 + 10.0, 0.0, 10.0],
            [1e8 + 5.0, 3.0, 10.0],
            [1e8, 0.0, 0.0],
            [1e8 + 5.0, 10.0, 10.0],
        ]);
        for (what, mesh) in [
            ("at the origin", joined(&[small(0.0, 10.0)])),
            ("far out", joined(&[small(1e8, 10.0)])),
            ("beside a far part", joined(&[small(0.0, 10.0), far_part])),
        ] {
            let made = without(&mesh).unwrap();
            covers(made.area, 1.5e-6, what);
            covers(made.moved, 5e-6, what);
            covers(made.reach, 3e-7, what);
        }
    }

    /// Two turns, one of them with a small lift at the end of a long arm: `C` is 100 mm down, so
    /// 3e-7 out of its plane is 5e-4 mm3, and the ordinary needle of 5e-6 on 10 mm is 250/3 e-6.
    /// The first needle leans 5e-6 down the front as well, so its height alone is no small one.
    #[test]
    fn a_small_lift_beside_an_ordinary_turn_is_counted() {
        let leaning = halves([
            [1e8, 0.0, 0.0],
            [1e8 + 100.0, 0.0, 0.0],
            [1e8 + 50.0, 3e-7, -5e-6],
            [1e8, 0.0, -100.0],
            [1e8 + 50.0, 100.0, 0.0],
        ]);
        let ordinary = halves([
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [5.0, 5e-6, 10.0],
            [0.0, 0.0, 0.0],
            [5.0, 10.0, 10.0],
        ]);
        let made = without(&joined(&[leaning, ordinary])).unwrap();
        assert_eq!(made.turned.len(), 4);
        covers(made.moved, 5e-4 + 250e-6 / 3.0, "volume");
        let height = scx_num::fmath::hypot(3e-7, 5e-6);
        covers(made.area, 50.0 * height + 25e-6, "area");
        covers(made.reach, height, "reach");
    }

    /// `M` exactly on a slanted `A B`, near and far: the needle goes and nothing is stated. One
    /// step of the last place off the line is a needle with a width, and stated.
    #[test]
    fn a_corner_exactly_on_its_side_states_nothing_and_one_step_off_does() {
        for x in [0.0, 1e8] {
            let at = |z: f64| {
                joined(&[halves([
                    [x, 0.0, 0.0],
                    [x + 8.0, 4.0, 2.0],
                    [x + 4.0, 2.0, z],
                    [x + 4.0, 2.0, -9.0],
                    [x + 4.0, 12.0, 5.0],
                ])])
            };
            let made = without(&at(1.0)).unwrap();
            assert_eq!((made.area, made.moved, made.reach), (0.0, 0.0, 0.0), "{x}");
            let made = without(&at(1.0_f64.next_up())).unwrap();
            // the step is in the plane of A B C, which stands along Z: no volume
            assert!(made.area > 0.0 && made.reach > 0.0, "{x}");
            assert_eq!(made.moved, 0.0, "{x}");
        }
    }

    /// On a side of 10 m the rounded cross product is out by more than the height's own last
    /// places. `M` at 252.5252625379982 is 1.000000001231361e-5 from the side and reads
    /// 9.99999999e-6: over the resolution, it stays. At 252.525262000274 it is
    /// 9.46296031531164e-6 and reads 9.46296029887e-6: it goes, and no less than its height is
    /// stated. (Both by rational arithmetic on the doubles given.)
    #[test]
    fn a_needle_on_a_side_of_ten_metres_is_read_from_above() {
        let at = |y: f64| {
            joined(&[halves([
                [0.0, 0.0, 0.0],
                [10_000.0, 505.050_505_050_505, 0.0],
                [5000.0, y, 0.0],
                [5000.0, 252.0, -5000.0],
                [5000.0, 6000.0, -5000.0],
            ])])
        };
        assert!(without(&at(252.525_262_537_998_2)).is_none());
        let made = without(&at(252.525_262_000_274)).unwrap();
        covers(made.reach, 9.462_960_315_311_642e-6, "height");
    }

    /// `A B` and `B M` both read 2^38 and `B M` is the longer: `M` stands 1.526e-5 past `A`, and
    /// 2^-21 or nothing off the line. The two triangles over `A B`, closed by `rest`.
    fn past_its_end(off: f64, rest: &[[u32; 3]]) -> Vec<(String, TriMesh)> {
        let far = 274_877_906_944.0; // 2^38
        let points = [
            [0.0, 0.0, 0.0],
            [far, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [-1.0 / 65_536.0, off, 0.0],
            [0.0, -1.0, -1.0],
            [0.0, 1.0, -1.0],
        ]
        .map(Point3::from_array);
        let mut out = Vec::new();
        for (turn, mirrored) in [0, 1, 2].into_iter().flat_map(|k| [(k, false), (k, true)]) {
            let tris: Vec<[VertexId; 3]> = [[0, 1, 3], [1, 0, 2]]
                .iter()
                .chain(rest)
                .map(|t| {
                    let mut t = t.map(VertexId);
                    if mirrored {
                        t.swap(0, 1);
                    }
                    t.rotate_left(turn);
                    t
                })
                .collect();
            let used = 1 + tris.iter().flatten().map(|v| v.index()).max().unwrap();
            let mesh = TriMesh::checked(points[..used].to_vec(), tris, Length::ZERO).unwrap();
            mesh.check_closed().unwrap();
            let l = |a, b| length(mesh.positions(), VertexId(a), VertexId(b));
            assert_eq!((l(0, 1), l(1, 3)), (far, far));
            out.push((format!("{off:e} off, turned {turn}, {mirrored}"), mesh));
        }
        out
    }

    /// The side that only rounds to the longest is not turned, in any order of the corners:
    /// `M C` would lie 1.14e-5 from every triangle given (at 0.75 M + 0.25 C) where a height of
    /// 4.77e-7, or none, is stated. The side that is the longest cannot turn here, since `A D` is
    /// a side already, so the needle stays.
    #[test]
    fn a_corner_past_the_end_of_a_side_that_reads_longest_is_no_needle_on_it() {
        let fan = [[3, 1, 4], [0, 3, 4], [2, 0, 4], [1, 2, 4]];
        for off in [1.0 / 2_097_152.0, 0.0] {
            for (what, mesh) in past_its_end(off, &fan) {
                assert!(without(&mesh).is_none(), "{what}");
            }
        }
    }

    /// The same needle with a triangle `M B E` whose `E` has no side to `A`: the longest side
    /// `B M` turns to `A E`, and the area 2^16, the height 2^-21 and the tetrahedron 2^16 / 3 are
    /// stated; nothing where `A` is exactly on it.
    #[test]
    fn the_longest_side_is_the_one_turned_where_two_read_the_same() {
        let rest = [
            [3, 1, 5],
            [0, 3, 4],
            [2, 0, 4],
            [1, 2, 4],
            [5, 1, 4],
            [3, 5, 4],
        ];
        for off in [1.0 / 2_097_152.0, 0.0] {
            for (what, mesh) in past_its_end(off, &rest) {
                let made = without(&mesh).unwrap_or_else(|| panic!("{what}: stayed"));
                made.mesh.check_closed().unwrap();
                let mut turned = made.turned.clone();
                turned.sort_unstable();
                assert_eq!(turned, [0, 2], "{what}");
                let has = |a, b| {
                    let runs = |t: &[VertexId; 3]| sides(t).contains(&(VertexId(a), VertexId(b)));
                    made.mesh.triangles().iter().any(runs)
                };
                assert!(has(0, 5) && has(0, 1) && !has(1, 3) && !has(3, 2), "{what}");
                if off == 0.0 {
                    assert_eq!(
                        (made.area, made.moved, made.reach),
                        (0.0, 0.0, 0.0),
                        "{what}"
                    );
                } else {
                    covers(made.area, 65_536.0, &what);
                    covers(made.moved, 65_536.0 / 3.0, &what);
                    covers(made.reach, off, &what);
                }
            }
        }
    }
}
