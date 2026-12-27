// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's `cad_geom::mass` at the pin 784a872481 (PF5078, research 107 S12): its two
// functions, one closed by index and one by position, are one here, closed by position.
//! [`mesh_mass`]: the volume, centre and inertia of a closed triangle mesh, measured from the
//! triangles as they are (a display mesh), with no body made of it.

use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_mass::{Mass, MassErrors, Sym3};
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{Corner, MeshError, MeshRefusal};
use crate::mesh::{TriangleId, VertexId};

/// What a closed triangle mesh encloses ([`mesh_mass`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshMass {
    /// Its mass properties at unit density, as if it faced outwards: the volume is never
    /// negative. They are about the first triangle's first corner, so they are on the scale of
    /// the part however far it lies from the origin. [`Mass::error`] bounds the rounding, from
    /// the corners as stored, and what is too small for a number to hold.
    pub mass: Mass,
    /// Whether the mesh faces inwards.
    pub inside_out: bool,
}

impl MeshMass {
    /// The volume, negative for a mesh that faces inwards.
    #[must_use]
    pub fn signed_volume(&self) -> f64 {
        if self.inside_out {
            -self.mass.volume
        } else {
            self.mass.volume
        }
    }

    /// The centre of the volume. `None` where the volume is not proved more than its rounding
    /// (a flat mesh): the centre would follow the rounding.
    #[must_use]
    pub fn centre(&self) -> Option<Point3> {
        self.has_volume().then(|| self.mass.centroid())?
    }

    /// The inertia tensor about [`MeshMass::centre`] at unit density, in the mesh's axes. `None`
    /// where that is.
    #[must_use]
    pub fn inertia(&self) -> Option<Sym3> {
        self.has_volume().then(|| self.mass.inertia())?
    }

    fn has_volume(&self) -> bool {
        self.mass.volume > self.mass.error.volume
    }
}

/// The mass properties of the closed mesh of `triangles`, corners by index into `points`.
///
/// Closed is by position: corners at the same coordinates are one, so a mesh whose triangles
/// share no corner measures as the welded one. Every edge must be run as often one way as the
/// other; more than two triangles may meet there (two blocks that touch along an edge). A region
/// enclosed twice counts twice, and the triangles are not looked at for crossings: that the volume
/// is one part's, enclosed once and facing one way, is the caller's to know.
///
/// # Errors
///
/// [`MeshRefusal::Empty`] for no triangles, [`MeshRefusal::IndexOutOfRange`],
/// [`MeshRefusal::NotFinite`] for a corner used, [`MeshRefusal::OpenEdge`] naming the first open
/// edge, [`MeshRefusal::MassOverflow`] and [`MeshRefusal::MassUnderflow`] for a mesh whose
/// moments no number holds (past about 1e61 or under 1e-58 across, or with a volume that is a
/// number and so thin that a moment is not), [`MeshRefusal::TooLarge`].
pub fn mesh_mass(points: &[Point3], triangles: &[[u32; 3]]) -> Result<MeshMass, MeshError> {
    let refused = |why| Err(MeshError::Refused(why));
    if triangles.len() > u32::MAX as usize / 3 {
        return refused(MeshRefusal::TooLarge {
            triangles: triangles.len(),
        });
    }
    let mut corners = Vec::with_capacity(triangles.len());
    for (t, tri) in (0_u32..).zip(triangles) {
        let mut at = [Point3::ORIGIN; 3];
        for ((slot, &i), corner) in at.iter_mut().zip(tri).zip(0_u8..) {
            let at = Corner {
                triangle: TriangleId(t),
                corner,
            };
            match points.get(i as usize) {
                None => return refused(MeshRefusal::IndexOutOfRange { at }),
                Some(p) if !p.is_finite() => return refused(MeshRefusal::NotFinite { at }),
                Some(p) => *slot = *p,
            }
        }
        corners.push(at);
    }
    let Some([origin, ..]) = corners.first().copied() else {
        return refused(MeshRefusal::Empty);
    };
    if let Some([a, b]) = open_edge(&corners, triangles) {
        return refused(MeshRefusal::OpenEdge { a, b });
    }
    let extent = corners
        .iter()
        .flatten()
        .map(|p| (*p - origin).max_dimension())
        .fold(0.0, f64::max);
    if !extent.is_finite() {
        return refused(MeshRefusal::MassOverflow);
    }
    let unit = if extent > 0.0 { binade(extent) } else { 1.0 };
    // The second moments go with the fifth power, whose rounding must be a number too.
    if powers(unit).2 * f64::EPSILON < f64::MIN_POSITIVE {
        return refused(MeshRefusal::MassUnderflow);
    }
    let sums = Sums::over(&corners, origin, unit);
    match sums.mass(origin, corners.len(), unit) {
        Some(mass) if mass.has_volume() && !sums.hold_moments(corners.len(), unit) => {
            refused(MeshRefusal::MassUnderflow)
        }
        Some(mass) => Ok(mass),
        None => refused(MeshRefusal::MassOverflow),
    }
}

/// The first edge, by its corners' order of first use, that is not run as often one way as the
/// other, as it is run more often; each end by the first index used for its position.
fn open_edge(corners: &[[Point3; 3]], triangles: &[[u32; 3]]) -> Option<[VertexId; 2]> {
    let mut places: HashMap<[u64; 3], u32, FixedState> = HashMap::default();
    let mut names = Vec::new();
    let mut runs: Vec<(u32, u32, i32)> = Vec::with_capacity(corners.len() * 3);
    for (at, tri) in corners.iter().zip(triangles) {
        let mut place = [0_u32; 3];
        for ((slot, p), &index) in place.iter_mut().zip(at).zip(tri) {
            // `+ 0.0` makes a -0 a 0: they are one coordinate.
            let key = p.to_array().map(|x| (x + 0.0).to_bits());
            let next = u32::try_from(places.len()).unwrap_or(u32::MAX);
            *slot = *places.entry(key).or_insert_with(|| {
                names.push(index);
                next
            });
        }
        let [a, b, c] = place;
        for (from, to) in [(a, b), (b, c), (c, a)] {
            if from != to {
                let way = if from < to { 1 } else { -1 };
                runs.push((from.min(to), from.max(to), way));
            }
        }
    }
    runs.sort_unstable();
    let (lo, hi, net) = runs
        .chunk_by(|x, y| (x.0, x.1) == (y.0, y.1))
        .find_map(|edge| {
            let net: i64 = edge.iter().map(|run| i64::from(run.2)).sum();
            edge.first()
                .filter(|_| net != 0)
                .map(|run| (run.0, run.1, net))
        })?;
    let name = |place: u32| names.get(place as usize).copied().map(VertexId);
    let (a, b) = (name(lo)?, name(hi)?);
    Some(if net > 0 { [a, b] } else { [b, a] })
}

/// The power of two at or under `x`, a normal number above 0 (0 for a smaller one).
const fn binade(x: f64) -> f64 {
    f64::from_bits(x.to_bits() & f64::INFINITY.to_bits())
}

/// The second, third and fifth powers of a power of two (the fourth is the third times it):
/// exact, or 0 or infinite where no number holds one.
fn powers(unit: f64) -> (f64, f64, f64) {
    let square = unit * unit;
    let cube = square * unit;
    (square, cube, cube * square)
}

/// The least number above 0: what one product too small to hold can lose, twice over.
const LEAST: f64 = f64::MIN_POSITIVE * f64::EPSILON;

/// The most that products too small for a number lose from one triangle's term in any of the sums:
/// 2^-1060. Each product loses at most half of [`LEAST`], 2^-1075. With every coordinate under 2
/// ([`Sums::over`]), the longest chain (a coordinate lost on scaling, or a product within the
/// determinant, carried through it and the squares) multiplies that by under 2^14.
const LOST: f64 = LEAST * 16384.0;

/// The length of `v`. The squares of a sliver's are too small to hold where the length is not.
fn long(v: Vec3) -> f64 {
    let square = v.length_squared();
    // perf: a square above this has lost nothing to its smallest parts; the answer is the same.
    if square > 1e-280 {
        return square.sqrt();
    }
    v.length_and_unit().map_or(0.0, |(length, _)| length)
}

/// The running sums over the triangles, each corner from one origin: of the tetrahedra to it and
/// of the triangles, and of the sizes of the same terms (the absolute values, for the rounding).
#[derive(Default)]
struct Sums {
    six_volume: f64,
    first: Vec3,
    second: Sym3,
    twice_area: f64,
    area_first: Vec3,
    sizes: Sizes,
}

#[derive(Default)]
struct Sizes {
    six_volume: f64,
    first: Vec3,
    second: Sym3,
    twice_area: f64,
    area_first: Vec3,
}

/// `Σ p pᵀ` over the three corners and their sum: 120 / det of the tetrahedron's `∫ x xᵀ dV`.
fn squares(p: [Vec3; 4]) -> Sym3 {
    let along = |axis: fn(Vec3) -> f64| p.map(axis);
    let (x, y, z) = (along(|v| v.x), along(|v| v.y), along(|v| v.z));
    let of = |a: [f64; 4], b: [f64; 4]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    Sym3 {
        xx: of(x, x),
        yy: of(y, y),
        zz: of(z, z),
        yz: of(y, z),
        zx: of(z, x),
        xy: of(x, y),
    }
}

/// `s + m k`, entry by entry.
fn grown(s: Sym3, m: Sym3, k: f64) -> Sym3 {
    Sym3 {
        xx: s.xx + m.xx * k,
        yy: s.yy + m.yy * k,
        zz: s.zz + m.zz * k,
        yz: s.yz + m.yz * k,
        zx: s.zx + m.zx * k,
        xy: s.xy + m.xy * k,
    }
}

impl Sums {
    /// The sums with lengths counted in `unit`, the power of two that brings every coordinate
    /// from `origin` under 2: exact but for what is too small to hold ([`LOST`]), and no product
    /// overflows.
    fn over(corners: &[[Point3; 3]], origin: Point3, unit: f64) -> Self {
        let mut s = Self::default();
        let per = 1.0 / unit;
        for at in corners {
            let [a, b, c] = at.map(|p| (p - origin) * per);
            let det = a.dot(b.cross(c));
            let sum = a + b + c;
            s.six_volume += det;
            s.first += sum * det;
            s.second = grown(s.second, squares([a, b, c, sum]), det);
            let twice = long((b - a).cross(c - a));
            s.twice_area += twice;
            s.area_first += sum * twice;

            let [a, b, c] = [a, b, c].map(|v| v.map(f64::abs));
            let sum = a + b + c;
            // The products of `u × v` with every sign +: a permanent for a determinant.
            let crossed = |u: Vec3, v: Vec3| {
                Vec3::new(
                    u.y * v.z + u.z * v.y,
                    u.z * v.x + u.x * v.z,
                    u.x * v.y + u.y * v.x,
                )
            };
            let det = a.dot(crossed(b, c));
            let twice = long(crossed(a + b, a + c));
            let sizes = &mut s.sizes;
            sizes.six_volume += det;
            sizes.first += sum * det;
            sizes.second = grown(sizes.second, squares([a, b, c, sum]), det);
            sizes.twice_area += twice;
            sizes.area_first += sum * twice;
        }
        s
    }

    /// Whether the first and second moments of `count` triangles, scaled back, are known to their
    /// rounding: what is too small to hold ([`LOST`], and [`LEAST`] on scaling back) is under it.
    /// If not, a centre or an inertia made of them can miss the whole length of a thin part. A
    /// product of inertia lies between its two squares, so it is held where they are.
    fn hold_moments(&self, count: usize, unit: f64) -> bool {
        let rounding = (count as f64 + 24.0) * f64::EPSILON;
        let lost = count as f64 * LOST;
        let (_, cube, fifth) = powers(unit);
        let held = |size: f64, share: f64, scale: f64| {
            size * rounding >= lost && size * rounding * share * scale >= 2.0 * LEAST
        };
        let z = &self.sizes;
        let first = z.first.to_array();
        let second = [z.second.xx, z.second.yy, z.second.zz];
        first.iter().all(|&s| held(s, 1.0 / 24.0, cube * unit))
            && second.iter().all(|&s| held(s, 1.0 / 120.0, fifth))
    }

    /// The mass of `count` triangles' sums, counted in `unit`. `None` where one is not finite.
    ///
    /// The errors are the rounding, relative to the sums of sizes, and what is too small to hold.
    /// In half epsilons, a term's rounding is at most (the longest, a second moment): 8
    /// in the determinant (its three differences from the origin, three products and sums, and two
    /// sums more), 11 in a sum of squares (3 in each of its two factors, 5 for their product and
    /// the sum of four), 1 for the product of the two; an area's, through the length of a cross
    /// product, is less.
    /// The running sum adds one a triangle, and the division here two: by 6, 24 or 120, as the
    /// rounded reciprocal and a product. That is under `count + 24`. A whole epsilon each is given,
    /// which covers the rounding of the sizes and of the errors themselves too. The products with
    /// a power of `unit` are exact, or lose [`LEAST`] at the most.
    fn mass(&self, about: Point3, count: usize, unit: f64) -> Option<MeshMass> {
        let rounding = (count as f64 + 24.0) * f64::EPSILON;
        let lost = count as f64 * LOST;
        let (square, cube, fifth) = powers(unit);
        let fourth = cube * unit;
        let inside_out = self.six_volume < 0.0;
        let sign = if inside_out { -1.0 } else { 1.0 };
        let none = Sym3::default();
        let error = |size: f64, share: f64, scale: f64| {
            (size * rounding + lost) * share * scale + 2.0 * LEAST
        };
        let z = &self.sizes;
        let mass = Mass {
            about,
            density: 1.0,
            volume: self.six_volume.abs() / 6.0 * cube,
            first: self.first * (sign / 24.0) * fourth,
            second: grown(none, grown(none, self.second, sign / 120.0), fifth),
            area: self.twice_area * 0.5 * square,
            // a mesh's faces meet in its own edges
            area_edges: 0.0,
            gaps_proved: true,
            // and share its corners, to the bit
            rounding_estimated: false,
            area_owed: None,
            area_first: self.area_first * (1.0 / 6.0) * cube,
            error: MassErrors {
                volume: error(z.six_volume, 1.0 / 6.0, cube),
                first: z.first.map(|size| error(size, 1.0 / 24.0, fourth)),
                second: Sym3 {
                    xx: error(z.second.xx, 1.0 / 120.0, fifth),
                    yy: error(z.second.yy, 1.0 / 120.0, fifth),
                    zz: error(z.second.zz, 1.0 / 120.0, fifth),
                    yz: error(z.second.yz, 1.0 / 120.0, fifth),
                    zx: error(z.second.zx, 1.0 / 120.0, fifth),
                    xy: error(z.second.xy, 1.0 / 120.0, fifth),
                },
                area: error(z.twice_area, 0.5, square),
                area_first: z.area_first.map(|size| error(size, 1.0 / 6.0, cube)),
            },
            // The sums keep no farthest corner.
            reach: f64::INFINITY,
            // No shell's reading to keep: a mesh's copy is summed itself.
            guard: 0.0,
            removed: 0.0,
            removed_owed: None,
            owed: None,
        };
        // The fifth power is the largest; the products of inertia are within the squares.
        let finite = |m: &Sym3| (m.xx + m.yy + m.zz).is_finite();
        let held = finite(&mass.second)
            && finite(&mass.error.second)
            && mass.volume.is_finite()
            && mass.first.is_finite()
            && mass.area.is_finite()
            && mass.area_first.is_finite();
        held.then_some(MeshMass { mass, inside_out })
    }
}
