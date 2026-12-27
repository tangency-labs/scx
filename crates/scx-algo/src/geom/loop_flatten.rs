// Written for solidcorex. Apache-2.0.
//! Nearly flat closed loops put onto their planes (PF5074, research 107 slice S8; SolidCraft's
//! `cad_geom::loop_flatten`, whole).
//!
//! A scanner's or a survey's corners are measured, never exactly in one plane, and a loop is a
//! planar profile only when its points lie on one to a tight tolerance. [`flatten_closed_loops`]
//! moves the corners of each loop that is flat within a tolerance onto the loop's plane and
//! leaves every other loop as measured.
//!
//! | SolidCraft (`cad_geom::loop_flatten`) | here |
//! |---|---|
//! | `flatten_closed_loops(..) -> (usize, usize)` | [`flatten_closed_loops`] ([`Flattened`]) |
//! | `within(a, b, tol)` | `a.distance(b) <= tol` ([`Point3::distance`]) |
//! | `newell_plane`, `signed_distance` | private |
//! | a corner known by the bits of its coordinates | by their values, so 0 and -0 are one place (`bug:loop-flatten-negative-zero`) |

use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_num::vector3d::{Point3, Vec3};

/// How far (mm) a flattened loop's corners may lie from its plane after the joint solve (the
/// pin's). A planar profile in space needs them within 1e-5, so the solve reaches well inside.
const PLANAR_RESIDUAL: f64 = 1e-6;
/// Most rounds of the joint projection before its residual is read (the pin's).
const ROUNDS: usize = 500;
/// The move (mm) under which the projection has settled (the pin's).
const SETTLED: f64 = 1e-12;
/// The least length of Newell's normal, twice the loop's area (the pin's).
const LEAST_NORMAL: f64 = 1e-9;

/// What [`flatten_closed_loops`] did with the closed loops it was given.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Flattened {
    /// How many were put onto their planes.
    pub flattened: usize,
    /// How many were left as measured: farther than the tolerance from their plane, without
    /// area, too large for the arithmetic of their plane, or not settling onto a plane together
    /// with the loops they share corners with.
    pub left: usize,
}

/// A plane through `at`, facing the unit `normal`.
#[derive(Clone, Copy)]
struct LoopPlane {
    at: Point3,
    normal: Vec3,
}

impl LoopPlane {
    /// The plane of `ring` (no repeated closing point): its centroid and the unit normal of
    /// Newell's method, taken about the centroid. `None` for fewer than three points, no area, or
    /// a normal whose length is not finite (a loop larger than about 1e77).
    fn of(ring: &[Point3]) -> Option<Self> {
        if ring.len() < 3 {
            return None;
        }
        #[allow(clippy::cast_precision_loss)] // a count of corners
        let n = ring.len() as f64;
        let sum = ring.iter().fold(Vec3::ZERO, |sum, p| sum + p.to_vec());
        let at = Point3::new(sum.x / n, sum.y / n, sum.z / n);
        let normal =
            ring.iter()
                .zip(ring.iter().cycle().skip(1))
                .fold(Vec3::ZERO, |sum, (&a, &b)| {
                    // term by term, as Newell's sum is written: `sum + a x b` rounds otherwise
                    let (a, b) = (a - at, b - at);
                    Vec3::new(
                        sum.x + a.y * b.z - a.z * b.y,
                        sum.y + a.z * b.x - a.x * b.z,
                        sum.z + a.x * b.y - a.y * b.x,
                    )
                });
        let len = normal.dot(normal).sqrt();
        if !len.is_finite() || len <= LEAST_NORMAL {
            return None;
        }
        Some(Self {
            at,
            normal: Vec3::new(normal.x / len, normal.y / len, normal.z / len),
        })
    }

    fn height(&self, p: Point3) -> f64 {
        p.distance_along(self.at, self.normal)
    }
}

/// A loop flat within the tolerance: its corners, as indices of the places, and its plane.
struct Flat {
    ring: Vec<usize>,
    plane: LoopPlane,
}

impl Flat {
    /// The farthest a corner lies from the plane, a NaN where one of the distances is a NaN.
    fn residual(&self, places: &[Point3]) -> f64 {
        self.ring
            .iter()
            .filter_map(|&i| places.get(i))
            .map(|&p| self.plane.height(p).abs())
            .fold(0.0, |most, h| if h.is_nan() || h > most { h } else { most })
    }
}

/// The corners of all loops, each distinct place once.
#[derive(Default)]
struct Places {
    index: HashMap<[u64; 3], usize, FixedState>,
    at: Vec<Point3>,
}

impl Places {
    /// Coordinates as values: adding 0 makes -0 the 0 it equals.
    fn key(p: Point3) -> [u64; 3] {
        [p.x, p.y, p.z].map(|v| (v + 0.0).to_bits())
    }

    fn add(&mut self, p: Point3) -> usize {
        *self.index.entry(Self::key(p)).or_insert_with(|| {
            self.at.push(p);
            self.at.len() - 1
        })
    }

    fn find(&self, p: Point3) -> Option<usize> {
        self.index.get(&Self::key(p)).copied()
    }
}

/// Every corner projected onto each plane it lies on and averaged, until nothing moves.
fn settle(loops: &[Flat], start: &[Point3]) -> Vec<Point3> {
    let mut places = start.to_vec();
    let mut sums = vec![(Vec3::ZERO, 0_u32); places.len()];
    for _ in 0..ROUNDS {
        sums.fill((Vec3::ZERO, 0));
        for l in loops {
            for &i in &l.ring {
                if let (Some(&p), Some((sum, count))) = (places.get(i), sums.get_mut(i)) {
                    *sum += (p - l.plane.normal * l.plane.height(p)).to_vec();
                    *count += 1;
                }
            }
        }
        let mut moved = 0.0_f64;
        for (p, &(sum, count)) in places.iter_mut().zip(&sums) {
            if count == 0 {
                continue;
            }
            let c = f64::from(count);
            let to = Point3::new(sum.x / c, sum.y / c, sum.z / c);
            moved = moved.max((to - *p).max_dimension());
            *p = to;
        }
        if moved < SETTLED {
            break;
        }
    }
    places
}

/// Puts each closed polyline (first point equal to the last, at least four points) that is flat
/// within `tol` onto its plane; open polylines are not counted. A `tol` that is not positive
/// changes nothing.
///
/// The loops are flattened together: a corner two loops share (equal coordinates) stays one
/// point and settles where the loops' planes meet, every corner projected onto each of its loops'
/// planes and averaged, in turn. Where the planes cannot all be met, the loop that stays farthest
/// from its plane is left as measured and the rest are solved again, until every loop kept lies
/// on its plane to 1e-6 mm. A settled corner is written to every polyline that has it, flattened
/// or not, so shared corners stay joined.
///
/// A loop is left as measured, whatever `tol` is, when its size (about 1e77 mm and more) makes
/// the arithmetic of its plane overflow.
pub fn flatten_closed_loops(polylines: &mut [&mut [Point3]], tol: f64) -> Flattened {
    let mut done = Flattened::default();
    if tol.is_nan() || tol <= 0.0 {
        return done;
    }
    let mut corners = Places::default();
    let mut loops: Vec<Flat> = Vec::new();
    for polyline in polylines.iter() {
        let Some((last, ring)) = polyline.split_last() else {
            continue;
        };
        if ring.len() < 3 || ring.first() != Some(last) {
            continue;
        }
        let flat =
            LoopPlane::of(ring).filter(|plane| ring.iter().all(|&p| plane.height(p).abs() <= tol));
        match flat {
            Some(plane) => loops.push(Flat {
                ring: ring.iter().map(|&p| corners.add(p)).collect(),
                plane,
            }),
            None => done.left += 1,
        }
    }
    let settled = loop {
        let settled = settle(&loops, &corners.at);
        let worst = loops
            .iter()
            .map(|l| l.residual(&settled))
            .enumerate()
            .filter(|&(_, r)| r.is_nan() || r > PLANAR_RESIDUAL)
            .max_by(|a, b| a.1.total_cmp(&b.1));
        let Some((worst, _)) = worst else {
            break settled;
        };
        loops.remove(worst);
        done.left += 1;
    };
    done.flattened = loops.len();
    // Corners of loops that were left stay as measured unless a kept loop shares them.
    let mut kept = vec![false; settled.len()];
    for &i in loops.iter().flat_map(|l| &l.ring) {
        if let Some(k) = kept.get_mut(i) {
            *k = true;
        }
    }
    for p in polylines
        .iter_mut()
        .flat_map(|polyline| polyline.iter_mut())
    {
        if let Some(i) = corners.find(*p)
            && kept.get(i) == Some(&true)
            && let Some(&to) = settled.get(i)
        {
            *p = to;
        }
    }
    done
}
