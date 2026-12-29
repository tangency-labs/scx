// Written for solidcorex. Apache-2.0.
//! Standalone cubic triangles (ISO 10303-42, `geometric_model_schema`).
//! In the published EXPRESS [definition] the rows each hold ten indices, the normals
//! must be empty and there is no `pnindex`. It does not specify the pole order.
//!
//! [definition]: https://github.com/expresslang/smrlv11/blob/235d9ef42ed644f18d4da9b57d49139afcca23b3/schemas/resources/geometric_model_schema/geometric_model_schema.exp#L1962-L2000

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal, TriMesh, Weld, weld};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Length;
use scx_num::vector3d::{Axis, Point3};
use scx_p21::protocol::{self, Ap242Edition, Protocol};
use scx_p21::{Exchange, Param};

use super::{
    Counted, MAX_TRIANGLES, MAX_VERTICES, Malformed, TessellatedError, count, facets, index,
    unsupported,
};

/// The zero-based slots of the ten control indices in each STEP `ctriangles` row.
/// Give the slots in barycentric order 300, 210, 120, 030, 021, 012, 003, 102, 201, 111:
/// once around the boundary, starting at the first corner, then the interior pole.
/// The indices **in** the slots stay one-based.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CubicOrder([usize; 10]);

impl CubicOrder {
    /// A permutation of 0 through 9. Missing or repeated slots give no order.
    pub fn new(slots: [usize; 10]) -> Option<Self> {
        let mut sorted = slots;
        sorted.sort_unstable();
        (sorted == [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]).then_some(Self(slots))
    }

    /// The inverse of gathering poles in `cubic_mesh`. Each slot occurs exactly once.
    pub(crate) fn in_slots(self, poles: &[u32; 10]) -> [u32; 10] {
        let mut row = [0; 10];
        for (slot, &index) in self.0.into_iter().zip(poles) {
            if let Some(place) = row.get_mut(slot) {
                *place = index;
            }
        }
        row
    }
}

/// A piecewise linear approximation of one curved face.
#[derive(Clone, Debug, PartialEq)]
pub struct CubicMesh {
    /// Ordinary triangles, in millimetres. No exact body is inferred.
    pub mesh: TriMesh,
    /// Upper bound on the distance at corresponding parameters, including vertex rounding.
    /// This is separate from the storage accuracy of the mesh.
    pub deviation: Length,
}

/// Read a simple AP242 E2–4 `CUBIC_BEZIER_TRIANGULATED_FACE` by id, with `mm` millimetres
/// per file unit. As with [`super::mesh`], the limits are for this item alone. All its
/// patches use one subdivision count so a common boundary has the same vertices on both sides.
///
/// The bound is relative to the parsed coordinates scaled by `mm`. The caller supplies
/// the control order and a finite distance at least the document resolution. This does
/// not read a shell or a solid, or change how [`crate::import`] handles them.
///
/// # Errors
///
/// An unknown edition or unsupported item gives [`TessellatedError::Unsupported`].
/// Malformed control data, a grid over budget or a failed distance guarantee
/// returns an error without a partial mesh. So does a patch where two corners of one
/// grid triangle coincide, as one with an edge drawn together has. The budget counts each patch's grid by
/// itself, before any of it is made. An `mm` that is not finite and positive is
/// [`Malformed::Coordinate`], as no coordinate reads with it.
pub fn cubic_mesh(
    ex: &Exchange,
    id: u64,
    mm: f64,
    order: CubicOrder,
    distance: Length,
    doc: &Document,
) -> Result<CubicMesh, TessellatedError> {
    let bad = |what| TessellatedError::Malformed { entity: id, what };
    let failed = |cause| TessellatedError::Mesh { entity: id, cause };
    let e = ex.get(id).ok_or_else(|| bad(Malformed::Item))?;
    if e.is_complex()
        || e.name() != "CUBIC_BEZIER_TRIANGULATED_FACE"
        || !matches!(
            protocol::of_exchange(ex).protocol,
            Protocol::Ap242(Some(
                Ap242Edition::Second | Ap242Edition::Third | Ap242Edition::Fourth
            ))
        )
    {
        return Err(unsupported(id, e));
    }
    if !(mm > 0. && mm.is_finite()) {
        return Err(bad(Malformed::Coordinate));
    }
    if !(distance.mm().is_finite() && distance >= doc.resolution().zone()) {
        return Err(failed(MeshError::Refused(
            MeshRefusal::DeviationBelowResolution,
        )));
    }
    // As for the other faces, neither the name nor the geometric link takes part. A field too
    // many could be a list that says something else of the triangles.
    let p = e.params();
    if p.len() != 6 {
        return Err(bad(Malformed::List));
    }
    let list_at = |i: usize| {
        p.get(i)
            .and_then(Param::as_list)
            .ok_or_else(|| bad(Malformed::List))
    };
    let list = p
        .get(1)
        .and_then(Param::as_ref_id)
        .ok_or_else(|| bad(Malformed::Coordinates))?;
    let (normals, rows) = (list_at(3)?, list_at(5)?);
    if !normals.is_empty() {
        return Err(bad(Malformed::CubicFace));
    }
    if rows.is_empty() {
        return Err(bad(Malformed::TriangleCount));
    }
    let points = facets::coordinates(ex, list).ok_or_else(|| bad(Malformed::Coordinates))??;
    let count = count(p.get(2), points.len()).ok_or_else(|| bad(Malformed::Count))?;
    let limit = |what, count, left| {
        if count > left {
            Err(TessellatedError::TooMany {
                entity: id,
                what,
                count,
                left,
            })
        } else {
            Ok(())
        }
    };
    limit(Counted::Triangles, rows.len(), MAX_TRIANGLES)?;
    if !points.iter().all(|p| facets::point(p, mm).is_some()) {
        return Err(TessellatedError::Malformed {
            entity: list,
            what: Malformed::Coordinate,
        });
    }
    let net = |row: &Param| {
        let slots = row
            .as_list()
            .filter(|s| s.len() == 10)
            .ok_or_else(|| bad(Malformed::CubicFace))?;
        let mut controls = Net::default();
        for (pole, slot) in controls.iter_mut().zip(order.0) {
            let at = slots
                .get(slot)
                .filter(|p| matches!(p, Param::Int(_)))
                .and_then(|p| index(p, count))
                .ok_or_else(|| bad(Malformed::Index))?;
            let xyz = points
                .get(at)
                .and_then(facets::numbers)
                .ok_or_else(|| bad(Malformed::Coordinate))?;
            *pole = Point3::from_array(xyz.map(|x| Ivl::from(x).mul_ulp(Ivl::from(mm))));
        }
        Ok(controls)
    };
    // Size the entire grid before allocating triangles. One extra level quarters the error.
    let mut deviation = 0.0_f64;
    for row in rows {
        deviation = deviation.max(linear_error(&net(row)?));
    }
    let mut n = 1_usize;
    let (soup, total) = loop {
        let triangles = rows.len().saturating_mul(n * n);
        limit(Counted::Triangles, triangles, MAX_TRIANGLES)?;
        limit(
            Counted::Points,
            rows.len().saturating_mul((n + 1) * (n + 2) / 2),
            MAX_VERTICES,
        )?;
        if deviation <= distance.mm() {
            let mut soup = Vec::with_capacity(triangles);
            let mut rounding = 0.0_f64;
            for row in rows {
                rounding = rounding.max(grid(&net(row)?, n, &mut soup));
            }
            let total = Ivl::from(deviation).add_ulp(Ivl::from(rounding)).hi;
            if total <= distance.mm() {
                break (soup, total);
            }
            // Every one of these vertices will occur on the finer grids too.
            if rounding >= distance.mm() {
                return Err(TessellatedError::Approximation { entity: id });
            }
        }
        n *= 2;
        deviation = Ivl::from(deviation).mul_ulp(Ivl::from(0.25)).hi;
    };
    let mesh = weld(&soup, Weld::Exact, doc).map_err(failed)?;
    // An exact weld may still discard two back-to-back triangles, losing coverage.
    if !mesh.fins().is_empty() {
        return Err(TessellatedError::Approximation { entity: id });
    }
    Ok(CubicMesh {
        mesh,
        deviation: Length::from_mm(total),
    })
}

type Pole = Point3<Ivl>;
type Net = [Pole; 10];

/// Along each of the three barycentric edge directions the second derivative is
/// six times a convex combination of the three second differences in that direction.
/// For barycentrics (a,b,c), the direction to the first corner is b(A-B)+c(A-C).
/// By polarization its second derivative is a combination of the three edge ones
/// with coefficients b(b+c), c(b+c), -bc. Average the three corner Taylor
/// expansions with weights a,b,c. The linear terms cancel. The weighted sum of
/// absolute coefficients is ab+bc+ca+6abc <= 1/3+2/9. In a grid cell each edge
/// scales by ±1/n, so the error is at most (1/2) * 6 * (5/9) * `max_difference` / n².
fn linear_error([a, ab, ba, b, bc, cb, c, ca, ac, h]: &Net) -> f64 {
    let second = |p: &Pole, q: &Pole, r: &Pole| {
        norm3_upper(Axis::ALL.map(|i| p[i].sub_ulp(q[i]).add_ulp(r[i].sub_ulp(q[i])).mag()))
    };
    let largest = [
        second(a, ab, ba),
        second(ab, ba, b),
        second(ac, h, bc),
        second(b, bc, cb),
        second(bc, cb, c),
        second(ba, h, ca),
        second(c, ca, ac),
        second(ca, ac, a),
        second(cb, h, ab),
    ]
    .into_iter()
    .fold(0.0_f64, f64::max);
    Ivl::from(largest)
        .mul_ulp(Ivl::from(5.))
        .div_ulp(Ivl::from(3.))
        .hi
}

/// Bernstein weights on this dyadic grid are exact (n <= 1024). Group the corners
/// and each edge's pair separately so even a reversed shared edge rounds identically.
/// What has no weight is an exact 0 and widens nothing, so that holds whichever of its
/// three edges each patch has there.
fn vertex(net: &Net, [u, v, w]: [f64; 3], rounding: &mut f64) -> Point3 {
    let xyz = Axis::ALL.map(|axis| {
        let [a, ab, ba, b, bc, cb, c, ca, ac, h] = net.each_ref().map(|p| p[axis]);
        let pair = |p: Ivl, q: Ivl, x: f64, y: f64| {
            p.mul_ulp(Ivl::from(3. * x * x * y))
                .add_ulp(q.mul_ulp(Ivl::from(3. * y * y * x)))
        };
        a.mul_ulp(Ivl::from(u * u * u))
            .add_ulp(b.mul_ulp(Ivl::from(v * v * v)))
            .add_ulp(c.mul_ulp(Ivl::from(w * w * w)))
            .add_ulp(pair(ab, ba, u, v))
            .add_ulp(pair(bc, cb, v, w))
            .add_ulp(pair(ca, ac, w, u))
            .add_ulp(h.mul_ulp(Ivl::from(6. * u * v * w)))
    });
    let error = norm3_upper(xyz.map(|x| x.sub_ulp(Ivl::from(x.mid())).mag()));
    *rounding = rounding.max(error);
    Point3::from_array(xyz.map(Ivl::mid))
}

/// Two rows suffice. Return the largest distance from a grid vertex to its exact
/// value. Linear interpolation adds at most that much anywhere inside a cell.
fn grid(net: &Net, n: usize, soup: &mut Vec<[Point3; 3]>) -> f64 {
    let mut previous = Vec::with_capacity(n + 1);
    let mut row = Vec::with_capacity(n + 1);
    let mut rounding = 0.0_f64;
    for k in 0..=n {
        row.clear();
        for j in 0..=n - k {
            let uvw = [n - k - j, j, k].map(|s| s as f64 / n as f64);
            row.push(vertex(net, uvw, &mut rounding));
        }
        for (&[a, b], &c) in previous.array_windows().zip(&row) {
            soup.push([a, b, c]);
        }
        for (&a, &[b, c]) in previous.iter().skip(1).zip(row.array_windows()) {
            soup.push([a, c, b]);
        }
        core::mem::swap(&mut previous, &mut row);
    }
    rounding
}
