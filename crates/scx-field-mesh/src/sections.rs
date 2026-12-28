// Written for solidcorex. Apache-2.0.
//! Radial previews along an open path with flat caps. The caller supplies
//! the path and its frames. The field supplies every radius.
//!
//! Assumes a single star-shaped disk at each station and material between
//! consecutive sections. Samples cannot establish those assumptions or
//! exclude hidden components, intervening folds or self-contact.

use crate::{Mesh, embedding::noncollinear_triangle};
use scx_field::{Error, Field, charge};
use scx_num::{
    budget::{Budget, Stop},
    fmath::sin_cos,
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};

/// Maximum number of non-centre vertices, across all sections.
pub const MAX_RIM_VERTICES: usize = 2_097_152;

/// One common angular grid and radial search for the whole guide.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Equally spaced directions per section, starting at local +X. At least three.
    pub spokes: u32,
    /// Positive search radius. Each ray must be strictly outside here.
    pub outer_radius: Length,
    /// Stop at this positive bracket width, smaller than the search radius.
    /// Controls only the bisection in radius, not triangle error.
    pub radial_tolerance: Length,
    /// Positive axial sampling offset for both end sections. The rims
    /// retain the sampled radii but sit on the supplied cap planes.
    pub cap_inset: Length,
}

struct Sampler<'a> {
    field: &'a dyn Field,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Sampler<'_> {
    fn sample(&mut self, p: Point3) -> Result<f64, Error> {
        charge(self.budget, self.stop, 1)?;
        if !p.is_finite() {
            return Err(Error::Invalid);
        }
        let result = self.field.sample_with(p.to_array(), self.budget, self.stop);
        charge(self.budget, self.stop, 0)?;
        let value = result?;
        if !value.is_finite() {
            return Err(Error::Unknown);
        }
        Ok(value)
    }

    fn radius(
        &mut self,
        origin: Point3,
        direction: Vec3,
        settings: Settings,
    ) -> Result<f64, Error> {
        let (mut low, mut high) = (0., settings.outer_radius.mm());
        if self.sample(origin + direction * high)? <= 0. {
            return Err(Error::Unknown);
        }
        // A bracket that still starts at the centre holds no radius yet,
        // however coarse the tolerance.
        while low == 0. || high - low > settings.radial_tolerance.mm() {
            let mid = low.midpoint(high);
            if mid <= low || mid >= high {
                return Err(Error::Unknown);
            }
            if self.sample(origin + direction * mid)? < 0. {
                low = mid;
            } else {
                high = mid;
            }
        }
        Ok(low.midpoint(high))
    }
}

fn point(mesh: &Mesh, id: u32) -> Result<Point3, Error> {
    mesh.vertices
        .get(id as usize)
        .copied()
        .map(Point3::from)
        .ok_or(Error::Defect)
}

// Each lateral triangle has a transverse edge. The opposite vertex
// must lie forward (or backward) of that edge's section, and the
// oriented facet must face out from the corresponding section centre.
fn face(
    mesh: &mut Mesh,
    ids: [u32; 3],
    outward: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Error> {
    charge(budget, stop, 1)?;
    let xyz = mesh.triangle(ids).map_err(|_| Error::Defect)?;
    let [a, b, c] = noncollinear_triangle(xyz).ok_or(Error::Unknown)?;
    positive((b - a).cross(c - a).dot(outward))?;
    mesh.triangles.push(ids);
    Ok(())
}

fn positive(x: f64) -> Result<(), Error> {
    if x.is_finite() && x > 0. {
        Ok(())
    } else {
        Err(Error::Unknown)
    }
}

fn connect(
    mesh: &mut Mesh,
    first: u32,
    spokes: u32,
    prior: Frame,
    next: Frame,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Error> {
    for j in 0..spokes {
        let a = first - spokes + j;
        let b = first - spokes + (j + 1) % spokes;
        let c = a + spokes;
        let d = b + spokes;
        let p = point(mesh, a)?;
        let q = point(mesh, c)?;
        let u = p - prior.origin();
        let v = q - next.origin();
        positive((q - prior.origin()).dot(prior.z().as_vec()))?;
        positive((next.origin() - p).dot(next.z().as_vec()))?;
        positive(u.dot(v))?;
        face(mesh, [a, b, c], u, budget, stop)?;
        face(mesh, [c, b, d], v, budget, stop)?;
    }
    Ok(())
}

/// Mesh a tube from at least two ordered cross sections.
///
/// Each frame origin lies on the guide, with local Z pointing along it.
/// Consecutive sections must advance past each other's rims, and matching
/// spokes must turn less than a right angle. Midpoints between sampled
/// centres must stay inside the field. The first and last frames
/// specify flat caps. Choose an inset small enough that the sampled inner
/// sections approximate the rims. Outside and inside signs are checked
/// across each cap at its centre and halfway along each spoke.
///
/// The field must be stable and continuous with exactly one zero
/// on each sampled ray. No bounds or gradient queries are required. The
/// result is an indexed preview. No octree cells are visited, and an
/// empty unresolved list supplies no evidence of coverage or embedding.
///
/// # Example
///
/// Eight spokes sample both corners and side centres of a square profile.
///
/// ```
/// use scx_field::{BoxField, Error};
/// use scx_field_mesh::sections::{Settings, preview};
/// use scx_num::{budget::{Budget, Stop}, frame::Frame, units::Length,
///               vector3d::{Point3, Vec3}};
///
/// # fn main() -> Result<(), Error> {
/// let bar = BoxField { center: [0., 0., 3.], half: [1., 1., 3.] };
/// let end = Frame::new(Point3::new(0., 0., 6.), Vec3::Z, Vec3::X)
///     .ok_or(Error::Invalid)?;
/// let settings = Settings {
///     spokes: 8,
///     outer_radius: Length::from_mm(2.),
///     radial_tolerance: Length::from_mm(1e-5),
///     cap_inset: Length::from_mm(1e-4),
/// };
/// let mut budget = Budget::new(2_000);
/// let mesh = preview(&bar, &[Frame::WORLD, end], settings, &mut budget, &Stop::new())?;
/// assert!(mesh.is_closed_preview());
/// # Ok(())
/// # }
/// ```
///
/// # Errors
///
/// - [`Error::Invalid`]: fewer than two frames or three spokes, or a
///   length that is not positive, finite and in order.
/// - [`Error::Limit`]: more than [`MAX_RIM_VERTICES`] rim vertices, or an
///   exhausted budget.
/// - [`Error::Unknown`]: the samples contradict the guide. A missing sign
///   bracket, a cap that is not there, a value that is not finite, a path
///   that bends tighter than its tube, a twist of a right angle or more,
///   a degenerate triangle, or a radius below the coordinates' resolution.
/// - [`Error::Cancelled`], and whatever [`Field::sample_with`] returns.
///
/// The operation discards all partial output on failure.
pub fn preview(
    field: &dyn Field,
    guide: &[Frame],
    settings: Settings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, Error> {
    charge(budget, stop, 0)?;
    let n = settings.spokes;
    let inset = settings.cap_inset.mm();
    let tol = settings.radial_tolerance.mm();
    let outer = settings.outer_radius.mm();
    if guide.len() < 2
        || n < 3
        || !(inset > 0. && inset.is_finite() && tol > 0. && tol < outer && outer.is_finite())
    {
        return Err(Error::Invalid);
    }
    let count = guide
        .len()
        .checked_mul(n as usize)
        .filter(|&len| len <= MAX_RIM_VERTICES)
        .ok_or(Error::Limit)?;
    // Charge output space before allocation. Two centres, one ring
    // per station, two triangles per spoke including both cap fans.
    charge(budget, stop, count as u64)?;
    let mut mesh = Mesh::default();
    mesh.vertices
        .try_reserve_exact(count + 2)
        .map_err(|_| Error::Limit)?;
    mesh.triangles
        .try_reserve_exact(count * 2)
        .map_err(|_| Error::Limit)?;
    let mut sampler = Sampler {
        field,
        budget,
        stop,
    };
    let mut previous: Option<(Frame, Point3)> = None;
    for (i, &frame) in guide.iter().enumerate() {
        charge(sampler.budget, stop, 1)?;
        let start = i == 0;
        let end = i + 1 == guide.len();
        let shift = if start {
            inset
        } else if end {
            -inset
        } else {
            0.
        };
        let axis = frame.z().as_vec();
        let origin = frame.origin() + axis * shift;
        let outside = frame.origin() - axis * shift;
        if let Some((prior, p)) = previous {
            positive((origin - p).dot(prior.z().as_vec()))?;
            positive((origin - p).dot(axis))?;
            // A chord already outside at its midpoint cannot support
            // this spacing. The caller can supply more stations.
            if sampler.sample(p.midpoint(origin))? >= 0. {
                return Err(Error::Unknown);
            }
        }
        if sampler.sample(origin)? >= 0. || (shift != 0. && sampler.sample(outside)? <= 0.) {
            return Err(Error::Unknown);
        }
        if start {
            mesh.vertices.push(frame.origin().to_array());
        }
        let first = mesh.vertices.len() as u32;
        for j in 0..n {
            let (s, c) = sin_cos(core::f64::consts::TAU * f64::from(j) / f64::from(n));
            let direction = frame.x() * c + frame.y() * s;
            let radius = sampler.radius(origin, direction, settings)?;
            let radial = direction * radius;
            if shift != 0.
                && (sampler.sample(origin + radial * 0.5)? >= 0.
                    || sampler.sample(outside + radial * 0.5)? <= 0.)
            {
                return Err(Error::Unknown);
            }
            let vertex = frame.origin() + radial;
            let rounding = (vertex - frame.origin()) - radial;
            if !rounding.is_finite() || rounding.length() > tol {
                return Err(Error::Unknown);
            }
            mesh.vertices.push(vertex.to_array());
        }
        if let Some((prior, _)) = previous {
            connect(&mut mesh, first, n, prior, frame, sampler.budget, stop)?;
        }
        if start || end {
            let center = if start {
                0
            } else {
                let id = mesh.vertices.len() as u32;
                mesh.vertices.push(frame.origin().to_array());
                id
            };
            for j in 0..n {
                let a = first + j;
                let b = first + (j + 1) % n;
                if start {
                    face(&mut mesh, [center, b, a], -axis, sampler.budget, stop)?;
                } else {
                    face(&mut mesh, [center, a, b], axis, sampler.budget, stop)?;
                }
            }
        }
        previous = Some((frame, origin));
    }
    charge(sampler.budget, stop, 0)?;
    Ok(mesh)
}

#[cfg(test)]
mod tests;
