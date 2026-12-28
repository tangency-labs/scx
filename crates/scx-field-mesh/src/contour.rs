// Written for solidcorex.
//! The crossings on the boundary of a mixed cube form one or more
//! cycles. Identify each cycle before fitting any dual vertices.
use super::{Aabb, BTreeMap, Builder, Grid, MeshError, Vec3, corner, mid};

type Key = (Grid, usize);

// Number edges by 8 * axis + low corner. The four unused bits per axis
// let a face use exactly the same basis in both adjacent cubes.
fn bit(axis: usize, low: usize) -> u32 {
    1 << (8 * axis + low)
}

#[derive(Default)]
pub(super) struct Cycles {
    // Disjoint bit sets. Each closed cycle uses at least three of 12 edges.
    groups: Vec<u32>,
}

impl Cycles {
    fn join(&mut self, mut pair: u32) {
        self.groups.retain(|&group| {
            if pair & group == 0 {
                true
            } else {
                pair |= group;
                false
            }
        });
        self.groups.push(pair);
    }

    pub(super) fn count(&self) -> usize {
        self.groups.len().max(1)
    }

    pub(super) fn index(&self, axis: usize, low: usize) -> Result<usize, MeshError> {
        if self.count() == 1 {
            return Ok(0);
        }
        self.groups
            .iter()
            .position(|g| g & bit(axis, low) != 0)
            .ok_or(MeshError::InvalidInput)
    }
}

// Each adjacent pair in keys[0..2] and keys[2..4] is a separate arc.
// Both arcs can belong to a *single* cycle on each side of the face.
pub(super) struct Saddle {
    keys: [Key; 4],
    center: Vec3,
    ends: [Vec3; 2],
    negative: bool,
    cell: Grid,
}

impl Builder<'_, '_> {
    pub(super) fn cycles(
        &mut self,
        b: Aabb,
        cell: Grid,
        signs: [bool; 8],
    ) -> Result<Cycles, MeshError> {
        let mut cycles = Cycles::default();
        let mask = signs
            .into_iter()
            .enumerate()
            .fold(0_u8, |m, (i, s)| m | (u8::from(s) << i));
        for axis in 0..3 {
            let u = (axis + 1) % 3;
            let v = (axis + 2) % 3;
            for side in 0..2 {
                let o = side << axis;
                let a = o | (1 << u);
                let z = o | (1 << v);
                let az = a | (1 << v);
                let edges = [(u, o), (v, a), (u, z), (v, o)];
                let mut crossings = 0;
                for (d, lo) in edges {
                    let pair = (1 << lo) | (1 << (lo | (1 << d)));
                    if mask & pair != 0 && mask & pair != pair {
                        crossings |= bit(d, lo);
                    }
                }
                match crossings.count_ones() {
                    0 => (),
                    2 => cycles.join(crossings),
                    4 => {
                        // Identical face center and zero convention in both cells.
                        self.work.step()?;
                        let center = mid(corner(o, b), corner(az, b));
                        let negative = self.inside(center)?;
                        let mut pairs = edges;
                        let ends = if (mask & (1 << o) != 0) == negative {
                            [a, z]
                        } else {
                            pairs.rotate_right(1);
                            [o, az]
                        };
                        let [p, q, r, s] = pairs.map(|(d, lo)| bit(d, lo));
                        cycles.join(p | q);
                        cycles.join(r | s);
                        if side == 1 {
                            let keys = pairs.map(|(d, lo)| {
                                let mut start = cell;
                                for (i, coord) in start.iter_mut().enumerate() {
                                    *coord += u32::from(lo & (1 << i) != 0);
                                }
                                (start, d)
                            });
                            self.saddles.push(Saddle {
                                keys,
                                center,
                                ends: ends.map(|i| corner(i, b)),
                                negative,
                                cell,
                            });
                        }
                    }
                    _ => return Err(MeshError::InvalidInput),
                }
            }
        }
        Ok(cycles)
    }

    // A direct edge between the same two dual vertices cannot represent
    // both arcs: four triangles would share it. Only in that case, insert a
    // distinct point on each arc and share it between its two edge rings.
    pub(super) fn separate_arcs(&mut self) -> Result<BTreeMap<Key, Vec<Split>>, MeshError> {
        let mut splits = BTreeMap::<Key, Vec<Split>>::new();
        for saddle in std::mem::take(&mut self.saddles) {
            self.work.step()?;
            let [a, b, c, d] = saddle.keys;
            let first = self.rings.get(&a).ok_or(MeshError::IncompleteEdge)?;
            let mut common = first.ids.iter().flatten().copied().filter(|id| {
                [b, c, d].iter().all(|key| {
                    self.rings
                        .get(key)
                        .is_some_and(|ring| ring.ids.contains(&Some(*id)))
                })
            });
            let (Some(u), Some(v)) = (common.next(), common.next()) else {
                continue;
            };
            for (end, pair) in saddle.ends.into_iter().zip([[a, b], [c, d]]) {
                let point = self.crossing(saddle.center, end, saddle.negative)?;
                let new =
                    u32::try_from(self.result.vertices.len()).map_err(|_| MeshError::Budget)?;
                self.result.vertices.push(point);
                if let Some(cells) = &mut self.cells {
                    cells.push(saddle.cell);
                }
                for key in pair {
                    splits.entry(key).or_default().push(Split { u, v, new });
                }
            }
        }
        Ok(splits)
    }
}

pub(super) struct Split {
    u: u32,
    v: u32,
    new: u32,
}

impl Split {
    pub(super) fn apply(
        &self,
        triangles: &mut Vec<[u32; 3]>,
        start: usize,
    ) -> Result<(), MeshError> {
        let Self { u, v, new } = *self;
        for tri in triangles.iter_mut().skip(start) {
            let [a, b, c] = *tri;
            for [x, y, z] in [[a, b, c], [b, c, a], [c, a, b]] {
                if (x == u && y == v) || (x == v && y == u) {
                    *tri = [x, new, z];
                    triangles.push([new, y, z]);
                    return Ok(());
                }
            }
        }
        Err(MeshError::InvalidInput)
    }
}
