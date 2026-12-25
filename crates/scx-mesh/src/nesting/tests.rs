// Written for solidcorex. Apache-2.0.
//! The pin's `mesh_reduce::nesting` tests (#34327).

use super::*;
use crate::faceted::neighbours;
use scx_num::units::Length;

#[derive(Clone, Default)]
struct Solids {
    positions: Vec<Point3>,
    triangles: Vec<[u32; 3]>,
    shells: Vec<Vec<u32>>,
    cavities: Vec<usize>,
}

impl Solids {
    fn add(&mut self, points: &[[f64; 3]], facets: &[[u32; 3]], cavity: bool) {
        let base = self.positions.len() as u32;
        let first = self.triangles.len() as u32;
        self.positions
            .extend(points.iter().map(|&[x, y, z]| Point3 { x, y, z }));
        self.triangles.extend(facets.iter().map(|&[a, b, c]| {
            let [b, c] = if cavity { [c, b] } else { [b, c] };
            [a + base, b + base, c + base]
        }));
        if cavity {
            self.cavities.push(self.shells.len());
        }
        self.shells
            .push((first..self.triangles.len() as u32).collect());
    }

    /// The straight prism on a polygon of `ring`, capped by `caps`.
    fn prism(&mut self, ring: &[[f64; 2]], caps: &[[u32; 3]], z: [f64; 2], cavity: bool) {
        let n = ring.len() as u32;
        let points: Vec<_> = z
            .iter()
            .flat_map(|&z| ring.iter().map(move |&[x, y]| [x, y, z]))
            .collect();
        let mut facets = Vec::new();
        for &[a, b, c] in caps {
            facets.extend([[a, c, b], [a + n, b + n, c + n]]);
        }
        for i in 0..n {
            let j = (i + 1) % n;
            facets.extend([[i, j, j + n], [i, j + n, i + n]]);
        }
        self.add(&points, &facets, cavity);
    }

    fn cuboid(&mut self, lo: [f64; 3], hi: [f64; 3], cavity: bool) {
        let ring = [
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ];
        self.prism(&ring, &[[0, 1, 2], [0, 2, 3]], [lo[2], hi[2]], cavity);
    }

    /// The prism of 10 x 10 x 10 with a 6 x 6 notch.
    fn notched() -> Self {
        let ring = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ];
        let caps = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5]];
        let mut out = Self::default();
        out.prism(&ring, &caps, [0.0, 10.0], false);
        out
    }

    /// The shells each cavity crosses, of all but the cavities.
    fn crossed(&self, deep: f64) -> Vec<Vec<usize>> {
        let solids: Vec<_> = (0..self.shells.len())
            .filter(|shell| !self.cavities.contains(shell))
            .collect();
        let triangles = self.triangles.iter().map(|t| t.map(VertexId)).collect();
        let mesh = TriMesh::checked(self.positions.clone(), triangles, Length::from_mm(0.0));
        let mesh = mesh.unwrap();
        met_shells(
            &mesh,
            &neighbours(&mesh),
            &self.shells,
            [&self.cavities, &solids],
            Slack { touch: 1e-5, deep },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .into_iter()
        .map(|met| {
            let crossed = met.into_iter().filter(|(_, b)| b.crosses());
            crossed.map(|(other, _)| other).collect()
        })
        .collect()
    }

    fn cross(&self) -> bool {
        self.crossed(1e-5) == [[0]]
    }

    /// Sheared by whole numbers of determinant 1: every contact stays exact.
    fn sheared(&self) -> Self {
        let mut out = self.clone();
        for p in &mut out.positions {
            *p = Point3 {
                x: p.x + 2.0 * p.y - p.z,
                y: p.y + p.z,
                z: p.x + 2.0 * p.y,
            };
        }
        out
    }
}

/// The pin's `cuboids_on_a_grid_cross_exactly_when_they_are_partly_inside`: the prism is the
/// union of x <= 4 and y <= 4 in its box, so a cuboid is in it when it is in the box and in one
/// of the two, and clear of it past the box or in the notch; anything else crosses, but for one
/// round the whole prism. Most that do not cross touch it, on faces, along edges or at corners.
#[test]
fn cuboids_on_a_grid_cross_exactly_when_they_are_partly_inside() {
    let ends = [-2.0, 0.0, 2.0, 4.0, 6.0, 10.0, 12.0];
    let spans: Vec<[f64; 2]> = ends
        .iter()
        .flat_map(|&a| ends.iter().map(move |&b| [a, b]))
        .filter(|[a, b]| a < b)
        .collect();
    let held = |s: [f64; 2]| s[0] >= 0.0 && s[1] <= 10.0;
    let past = |s: [f64; 2]| s[1] <= 0.0 || s[0] >= 10.0;
    let round = |s: [f64; 2]| s[0] <= 0.0 && s[1] >= 10.0;
    let (mut crossing, mut not) = (0, 0);
    for &x in &spans {
        for &y in &spans {
            for &z in &spans {
                let all = [x, y, z];
                let inside = all.into_iter().all(held) && (x[1] <= 4.0 || y[1] <= 4.0);
                let clear = all.into_iter().any(past) || (x[0] >= 4.0 && y[0] >= 4.0);
                let crosses = !inside && !clear && !all.into_iter().all(round);
                let mut mesh = Solids::notched();
                mesh.cuboid(all.map(|s| s[0]), all.map(|s| s[1]), true);
                for mesh in [mesh.sheared(), mesh] {
                    assert_eq!(mesh.cross(), crosses, "{all:?}");
                }
                *(if crosses { &mut crossing } else { &mut not }) += 1;
            }
        }
    }
    assert!(crossing > 1000 && not > 1000, "{crossing} and {not}");
}

/// The pin's `shells_that_cross_along_whole_edges_only_do_cross`: a pyramid whose slanted faces
/// pass through the three base edges of another and nowhere else through its surface, and two
/// double pyramids on one rim. The first cut off at the base only touches, from inside.
#[test]
fn shells_that_cross_along_whole_edges_only_do_cross() {
    let facets = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
    let rim = [[0.0, 0.0, 0.0], [12.0, 0.0, 0.0], [0.0, 12.0, 0.0]];
    let mut outer = Solids::default();
    outer.add(&[&rim[..], &[[3.0, 3.0, 12.0]]].concat(), &facets, false);
    let mut wide = outer.clone();
    wide.add(
        &[
            [-3.0, -3.0, -3.0],
            [21.0, -3.0, -3.0],
            [-3.0, 21.0, -3.0],
            [3.0, 3.0, 3.0],
        ],
        &facets,
        true,
    );
    assert!(wide.cross());
    let double = [
        [0, 1, 3],
        [1, 2, 3],
        [2, 0, 3],
        [1, 0, 4],
        [2, 1, 4],
        [0, 2, 4],
    ];
    let mut both = outer.clone();
    let tips = [[3.0, 3.0, 3.0], [3.0, 3.0, -5.0]];
    both.add(&[&rim[..], &tips].concat(), &double, true);
    assert!(both.cross());
    outer.add(&[&rim[..], &[[3.0, 3.0, 3.0]]].concat(), &facets, true);
    assert!(!outer.cross());
}

/// The pin's `each_cavity_is_told_the_solids_it_crosses`: not the one that holds it, nor one
/// that stands on its floor, nor another cavity.
#[test]
fn each_cavity_is_told_the_solids_it_crosses() {
    let mut mesh = Solids::default();
    mesh.cuboid([0.0; 3], [20.0; 3], false);
    mesh.cuboid([1.0; 3], [9.0; 3], true);
    mesh.cuboid([8.0; 3], [19.0; 3], true);
    mesh.cuboid([2.0, 2.0, 1.0], [4.0; 3], false);
    mesh.cuboid([15.0, 15.0, 10.0], [30.0, 18.0, 12.0], false);
    mesh.cuboid([16.0, 8.5, 8.5], [18.0, 30.0, 11.0], false);
    assert_eq!(mesh.crossed(1e-5), [vec![], vec![4, 5]]);
}

/// The pin's `a_crossing_no_deeper_than_the_rounding_is_a_touch`, at a rounding of 5e-3 and at
/// the resolution alone: cavities that touch the prism
/// from inside, moved out through the contact: flush on its base, against the edge of its notch
/// with a face, and with an edge at one point.
#[test]
fn a_crossing_no_deeper_than_the_rounding_is_a_touch() {
    let facets = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
    for depth in [0.0, 1e-5, 1e-3, 1e-2] {
        let d = depth / 2f64.sqrt();
        let mut flush = Solids::notched();
        flush.cuboid([1.0, 1.0, -depth], [3.0, 3.0, 5.0], true);
        let mut face = Solids::notched();
        let ring = [
            [5.0 + d, 1.0 + d],
            [6.0 + d, 2.0 + d],
            [2.0 + d, 6.0 + d],
            [1.0 + d, 5.0 + d],
        ];
        face.prism(&ring, &[[0, 1, 2], [0, 2, 3]], [2.0, 8.0], true);
        let mut edge = Solids::notched();
        let points = [
            [6.0 + d, 2.0 + d, 4.0],
            [2.0 + d, 6.0 + d, 6.0],
            [1.0, 1.0, 3.0],
            [1.0, 1.0, 7.0],
        ];
        edge.add(&points, &facets, true);
        for (name, mesh) in [("flush", flush), ("face", face), ("edge", edge)] {
            for deep in [5e-3, 2e-5] {
                let crossed = mesh.crossed(deep) == [[0]];
                assert_eq!(crossed, depth > deep, "{name}, {depth}, {deep}");
            }
        }
    }
}
