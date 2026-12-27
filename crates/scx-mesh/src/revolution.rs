// Written for solidcorex. Apache-2.0.
//! Revolution recognition (research 78 `ME6q`, R13, R14): a closed mesh that is a solid of
//! revolution, rebuilt as the revolve of its fitted profile (lines and arcs become planes,
//! cylinders, cones, spheres and tori), accepted only by the two-sided distance proof.
//!
//! - **The axis by the mesh's own moments.** The mesh's volume centroid lies on the axis of a
//!   solid of revolution, and its second moments about the centroid have the axis as the
//!   one eigenvector whose eigenvalue differs from the pair of the others. The three
//!   principal axes are tried, the most distinct first (ties by index); each ends at its
//!   first reason. No normal is voted and no cap is needed: a sphere or a torus has none.
//! - **Rings.** Each vertex has a radius and a height about the axis. Vertices within a
//!   hundredth of the fit (at least the resolution) of one another in the
//!   `(radius, height)` half-plane are one ring, joined by chains of neighbouring grid cells;
//!   a ring within that of the axis is on it. A tessellation's vertices lie on the surface,
//!   so every ring lies on the profile.
//! - **The profile by the minimum spanning tree.** The rings are chained into one path by
//!   their minimum spanning tree (Prim, deterministic), which for points sampling a curve is
//!   the curve's order whatever the triangulation joins (staggered rows, seam polylines and
//!   edge samples interleave on one meridian; the mesh's own edges skip rings). A ring of
//!   more than two neighbours is [`NotRevolution::Branches`]. The path's two ends close
//!   either to each other (when a mesh edge joins them: a torus's tube) or along the axis
//!   (a cap, a pole), the way a revolve's profile does.
//! - **The fit by [`crate::extrusion`]'s profile fit** (`fit_loop`): a whole circle, else
//!   collinear runs merged and circular runs as arcs.
//! - **The body by MK4's [`scx_make::revolve`]**, whose walls are the profile's segments'
//!   surfaces: a plane, a cylinder, a cone, a sphere or a torus (a ring torus; a horn
//!   torus where the circle touches the axis).
//! - **Acceptance by ME11** ([`prove_fit`], R13): [`Proof::Proven`] and [`Proof::Unproven`]
//!   are found; [`Proof::Exceeds`] is [`NotRevolution::Exceeds`]. A wrong guess (an
//!   axis that is not one, a path that is not the profile) is only ever declined, never
//!   accepted: the proof is the only judge.
//!
//! Units of work charged: one per triangle in the moments, per vertex in the rings, per
//! pair of rings in the tree, and the fit's and the proof's own.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_make::{Made, MakeError, Refusal, RevolveFaces, Turn, Unsupported, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::matrix::Matrix;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment};

use crate::distance::{Fit, Proof, prove_fit};
use crate::error::{MeshError, MeshRefusal};
use crate::extrusion::{Recognised, fit_loop, hint};
use crate::mesh::TriMesh;

/// The most rings a profile is chained from: the tree is quadratic in them. A tessellated
/// profile has tens; more is a mesh that is not a tessellated solid of revolution.
pub const MAX_RINGS: usize = 2048;

/// A recognised solid of revolution.
#[derive(Debug, Clone)]
pub struct Revolved {
    /// The body and the face of each segment of its profile.
    pub made: Made<RevolveFaces>,
    /// The profile's frame: the profile lies in its `x, y` plane, the axis is its y axis
    /// through its origin, and a point `(x, y)` of the profile is at radius `x` and height
    /// `y`.
    pub frame: Frame,
    /// The two-sided proof against the mesh: [`Proof::Proven`] within the fit, or
    /// [`Proof::Unproven`], stating no deviation.
    pub proof: Proof,
}

/// Why a mesh is not a solid of revolution, for the first axis tried (R14).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NotRevolution {
    /// The mesh encloses no volume (the moments have no centroid).
    NoVolume,
    /// More rings than [`MAX_RINGS`].
    TooManyRings {
        /// How many.
        rings: usize,
    },
    /// Fewer than two rings: a point, or a body whose every vertex is on the axis.
    NoProfile,
    /// A ring has more than two neighbours in the tree: the rings are not one curve.
    Branches,
    /// One end of the chain is a free ring (no pole, no cap) and the other is not: the
    /// profile neither closes on itself nor reaches the axis.
    OpenProfile,
    /// The fitted profile is not a region (`scx_planar`'s cause).
    Profile(PlanarError),
    /// The revolve refused the profile (MK4's cause).
    Refused(Refusal),
    /// The revolve does not take the profile yet (MK4's cause).
    Unsupported(Unsupported),
    /// The revolved body lies farther than the fit from the mesh (ME11).
    Exceeds {
        /// A certified lower bound above the deviation.
        at_least: Length,
    },
}

/// The mesh as the revolution of a profile, fitted within `fit` and accepted by the
/// two-sided proof (research 78 `ME6q`).
///
/// The principal axes are tried most distinct first; the first revolution found is returned,
/// else the cause for the first axis tried.
///
/// # Errors
///
/// - [`MeshRefusal::DeviationBelowResolution`] for a deviation below the resolution or not
///   finite; [`MeshRefusal::OpenEdge`] for a mesh that is not closed.
/// - [`MeshError::Exhausted`] when the budget runs out before the form is decided, and
///   [`MeshError::Stopped`] for a stop.
/// - [`MeshError::Make`] for a revolve MK4 does not finish other than by refusing the
///   profile; those of [`prove_fit`].
pub fn revolution(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
) -> Result<Recognised<Revolved, NotRevolution>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    if !(deviation.is_finite() && deviation >= zone) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    mesh.check_closed()?;
    let mut budget = cx.budget();
    revolution_on(mesh, fit, cx, &mut budget)
}

/// [`revolution`] of a closed mesh and a checked fit, charged to `budget`.
pub(crate) fn revolution_on(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Revolved, NotRevolution>, MeshError> {
    revolution_with(
        mesh,
        fit,
        cx,
        budget,
        &mut |turned: Turned, budget: &mut Budget| {
            let proof = prove_fit(mesh, &turned.made.body, fit, cx.doc, budget, cx.stop)?;
            if let Proof::Exceeds { at_least } = proof {
                return Ok(Err(NotRevolution::Exceeds { at_least }));
            }
            Ok(Ok(Revolved {
                made: turned.made,
                frame: turned.frame,
                proof,
            }))
        },
    )
}

/// The revolve of the first axis whose rings fit a profile MK4 turns, with no proof: for
/// the pieces of a mixed body, whose joined whole is proven against the mesh instead
/// (research 78 ME-mix).
pub(crate) fn revolution_unproven(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Turned, NotRevolution>, MeshError> {
    revolution_with(mesh, fit, cx, budget, &mut |turned, _| Ok(Ok(turned)))
}

/// A solid of revolution recognised about one axis, before any proof.
#[derive(Debug, Clone)]
pub(crate) struct Turned {
    pub(crate) made: Made<RevolveFaces>,
    pub(crate) frame: Frame,
}

/// What a revolve found is handed to: accepted as a `T`, or declined with a reason.
type Accept<'a, T> =
    dyn FnMut(Turned, &mut Budget) -> Result<Result<T, NotRevolution>, MeshError> + 'a;

/// The ball, then the principal axes, each revolve found handed to `accept`; the first it
/// accepts is returned, else the cause for the first tried.
fn revolution_with<T>(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    accept: &mut Accept<'_, T>,
) -> Result<Recognised<T, NotRevolution>, MeshError> {
    poll(cx.stop)?;
    let Some((centre, axes, isotropic)) = principal_axes(mesh, budget)? else {
        return Ok(Recognised::NotRecognised {
            why: NotRevolution::NoVolume,
        });
    };
    let mut first = None;
    if isotropic {
        match ball(mesh, fit, cx, budget, accept)? {
            Recognised::Found(r) => return Ok(Recognised::Found(r)),
            Recognised::NotRecognised { why } => {
                first.get_or_insert(why);
            }
        }
    }
    for axis in axes {
        match about(mesh, centre, axis, fit, cx, budget, accept)? {
            Recognised::Found(r) => return Ok(Recognised::Found(r)),
            Recognised::NotRecognised { why } => {
                first.get_or_insert(why);
            }
        }
    }
    Ok(Recognised::NotRecognised {
        why: first.unwrap_or(NotRevolution::NoVolume),
    })
}

fn charge(budget: &mut Budget, work: usize) -> Result<(), MeshError> {
    budget.charge(work as u64).map_err(MeshError::Exhausted)
}

fn poll(stop: &Stop) -> Result<(), MeshError> {
    stop.check().map_err(|_| MeshError::Stopped)
}

// ---- The axes ----------------------------------------------------------------------------

/// The volume centroid and the principal axes of the closed mesh, the most distinct first,
/// and whether the second moments are isotropic; `None` when it encloses no volume.
fn principal_axes(
    mesh: &TriMesh,
    budget: &mut Budget,
) -> Result<Option<(Point3, [Vec3; 3], bool)>, MeshError> {
    let positions = mesh.positions();
    let Some(&base) = positions.first() else {
        return Ok(None);
    };
    // Moments of the tetrahedra from `base` (the first vertex: rounding stays small).
    let (mut volume, mut first) = (0.0, Vec3::new(0.0, 0.0, 0.0));
    let mut second = [0.0_f64; 9];
    for t in mesh.triangles() {
        charge(budget, 1)?;
        let (Some(&a), Some(&b), Some(&c)) = (
            positions.get(t[0].index()),
            positions.get(t[1].index()),
            positions.get(t[2].index()),
        ) else {
            continue;
        };
        let (a, b, c) = (a - base, b - base, c - base);
        let v = a.dot(b.cross(c)) / 6.0;
        let s = a + b + c;
        volume += v;
        first += s * (v / 4.0);
        // `V/20 (sum of v v^T over the corners + s s^T)` for the tetrahedron with the origin.
        for (k, m) in second.iter_mut().enumerate() {
            let (i, j) = (k / 3, k % 3);
            *m += v / 20.0
                * (comp(a, i) * comp(a, j)
                    + comp(b, i) * comp(b, j)
                    + comp(c, i) * comp(c, j)
                    + comp(s, i) * comp(s, j));
        }
    }
    if !(volume.is_finite() && volume.abs() > 0.0) {
        return Ok(None);
    }
    let centre = first * (1.0 / volume);
    // About the centroid: the second moments less volume times the centre's square.
    for (k, m) in second.iter_mut().enumerate() {
        let (i, j) = (k / 3, k % 3);
        *m = (*m - volume * comp(centre, i) * comp(centre, j)) / volume;
    }
    let Ok(mut matrix) = Matrix::from_row_major(3, 3, second.to_vec()) else {
        return Ok(None);
    };
    let Ok(([l0, l1, l2], [v0, v1, v2])) = matrix.compute_3x3_eigen_vectors() else {
        return Ok(None);
    };
    // Most distinct first: an axis differs from the mean of the other two most (stable:
    // ties keep the solver's order).
    let mut axes = [
        (l0, (l1 + l2) / 2.0, v0),
        (l1, (l0 + l2) / 2.0, v1),
        (l2, (l0 + l1) / 2.0, v2),
    ];
    axes.sort_by(|a, b| (b.0 - b.1).abs().total_cmp(&(a.0 - a.1).abs()));
    let largest = l0.max(l1).max(l2);
    let isotropic = largest - l0.min(l1).min(l2) <= 1e-3 * largest;
    Ok(Some((base + centre, axes.map(|(_, _, v)| v), isotropic)))
}

fn comp(v: Vec3, i: usize) -> f64 {
    match i {
        0 => v.x,
        1 => v.y,
        _ => v.z,
    }
}

// ---- The profile -------------------------------------------------------------------------

/// A ring: the mean radius and height of the vertices in it.
#[derive(Clone, Copy)]
struct Ring {
    rho: f64,
    h: f64,
}

/// The mesh as a revolution about the axis through `centre` along `axis`.
fn about<T>(
    mesh: &TriMesh,
    centre: Point3,
    axis: Vec3,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    accept: &mut Accept<'_, T>,
) -> Result<Recognised<T, NotRevolution>, MeshError> {
    let not = |why| Ok(Recognised::NotRecognised { why });
    poll(cx.stop)?;
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    let tol = zone.max(0.01 * deviation);
    let Some(unit) = axis.normalized() else {
        return not(NotRevolution::NoVolume);
    };
    let (centre, a, exact) = refined(mesh, centre, unit.as_vec(), deviation, tol, budget)?;
    let Some(frame) = frame_of(centre, a) else {
        return not(NotRevolution::NoVolume);
    };
    let (rings, of_vertex) = rings(mesh, centre, a, tol, budget)?;
    if rings.len() > MAX_RINGS {
        return not(NotRevolution::TooManyRings { rings: rings.len() });
    }
    let Some(path) = chain(&rings, budget)? else {
        return not(if rings.len() < 2 {
            NotRevolution::NoProfile
        } else {
            NotRevolution::Branches
        });
    };
    // An end is a pole (on the axis), a cap (a triangle all of whose corners are in the end's
    // ring: a flat face square to the axis) or free. Poles and caps close along the axis; two
    // free ends close on each other (a torus's tube).
    let ring_at = |i: usize| rings.get(i).copied();
    let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
        return not(NotRevolution::NoProfile);
    };
    let (Some(r_first), Some(r_last)) = (ring_at(first), ring_at(last)) else {
        return not(NotRevolution::NoProfile);
    };
    charge(budget, mesh.triangles().len())?;
    let capped = |ring: usize| {
        mesh.triangles()
            .iter()
            .any(|t| t.iter().all(|v| of_vertex.get(v.index()) == Some(&ring)))
    };
    let on_axis = |r: Ring| r.rho <= tol;
    let free = |ring: usize, r: Ring| !on_axis(r) && !capped(ring);
    let (free_first, free_last) = (free(first, r_first), free(last, r_last));
    if free_first != free_last {
        return not(NotRevolution::OpenProfile);
    }
    let mut points: Vec<Point2> = Vec::with_capacity(path.len() + 2);
    if !free_first && !on_axis(r_first) {
        points.push(Point2::new(0.0, r_first.h));
    }
    points.extend(
        path.iter()
            .filter_map(|&i| ring_at(i))
            .map(|r| Point2::new(r.rho, r.h)),
    );
    if !free_last && !on_axis(r_last) {
        points.push(Point2::new(0.0, r_last.h));
    }
    // An axis made exact leaves the rings on the profile to the rounding: the fit is as fine as
    // the resolution. A moments' axis is off by a chord's worth, which the fit must absorb.
    let eps = if exact {
        zone
    } else {
        zone.max(0.05 * deviation)
    };
    let segments = fit_loop(&points, deviation, eps, budget)?;
    build(segments, &frame, cx, budget, accept)
}

/// The profile frame at `origin` with its y axis `axis`: the profile's x is a radial
/// direction.
fn frame_of(origin: Point3, axis: Vec3) -> Option<Frame> {
    let flat = Frame::new(origin, axis, hint(axis))?;
    Frame::from_axes(origin, *flat.x(), -*flat.y()).ok()
}

/// The revolve of `segments` in `frame`, handed to `accept`.
fn build<T>(
    segments: Vec<Segment>,
    frame: &Frame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    accept: &mut Accept<'_, T>,
) -> Result<Recognised<T, NotRevolution>, MeshError> {
    let not = |why| Ok(Recognised::NotRecognised { why });
    poll(cx.stop)?;
    let region = match Region::new(segments, Vec::new(), cx.doc.resolution()) {
        Ok(r) => r,
        Err(e) => return not(NotRevolution::Profile(e)),
    };
    let made = match revolve(&region, frame, Turn::Full, cx) {
        Ok(m) => m,
        Err(MakeError::Refused(r)) => return not(NotRevolution::Refused(r)),
        Err(MakeError::Unsupported(u)) => return not(NotRevolution::Unsupported(u)),
        Err(e) => return Err(MeshError::Make(Box::new(e))),
    };
    Ok(
        match accept(
            Turned {
                made,
                frame: *frame,
            },
            budget,
        )? {
            Ok(found) => Recognised::Found(found),
            Err(why) => Recognised::NotRecognised { why },
        },
    )
}

/// The solution of the symmetric `n x n` normal equations `ata x = atb` (row major), or
/// `None` for a singular or non-finite system.
fn solve(ata: Vec<f64>, n: usize, atb: &[f64]) -> Option<Vec<f64>> {
    let m = Matrix::from_row_major(n, n, ata).ok()?;
    let s = m.solve_linear_system(atb).ok()?;
    (!s.near_singular && s.x.iter().all(|v| v.is_finite())).then_some(s.x)
}

/// Adds `row row^T` to the row-major `ata` and `b row` to `atb`.
fn accumulate(ata: &mut [f64], atb: &mut [f64], row: &[f64], b: f64) {
    let n = row.len();
    for (k, m) in ata.iter_mut().enumerate() {
        let (i, j) = (k / n, k % n);
        *m += row.get(i).copied().unwrap_or(0.0) * row.get(j).copied().unwrap_or(0.0);
    }
    for (i, m) in atb.iter_mut().enumerate() {
        *m += row.get(i).copied().unwrap_or(0.0) * b;
    }
}

/// The mesh as a ball: the sphere through its vertices by least squares (Kåsa's, in 3D),
/// when every vertex lies within a twentieth of the fit of it, the profile one arc from pole
/// to pole. A ball is a revolution about every axis, so the moments pick none.
fn ball<T>(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    accept: &mut Accept<'_, T>,
) -> Result<Recognised<T, NotRevolution>, MeshError> {
    let not = |why| Ok(Recognised::NotRecognised { why });
    let positions = mesh.positions();
    charge(budget, positions.len())?;
    let Some(&base) = positions.first() else {
        return not(NotRevolution::NoVolume);
    };
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for &p in positions {
        sum += p - base;
    }
    let mean = sum * (1.0 / positions.len() as f64);
    // Rows `[2 x, 2 y, 2 z, 1] . (cx, cy, cz, d) = |p|²`, about the mean.
    let (mut ata, mut atb) = (vec![0.0; 16], vec![0.0; 4]);
    for &p in positions {
        let q = (p - base) - mean;
        accumulate(
            &mut ata,
            &mut atb,
            &[2.0 * q.x, 2.0 * q.y, 2.0 * q.z, 1.0],
            q.dot(q),
        );
    }
    let Some([cx_, cy_, cz_, d]) = solve(ata, 4, &atb).and_then(|s| <[f64; 4]>::try_from(s).ok())
    else {
        return not(NotRevolution::NoVolume);
    };
    let c = Vec3::new(cx_, cy_, cz_);
    let radius = (d + c.dot(c)).sqrt();
    if !(radius.is_finite() && radius > 0.0) {
        return not(NotRevolution::NoVolume);
    }
    let centre = base + mean + c;
    let worst = positions
        .iter()
        .map(|&p| (p.distance(centre) - radius).abs())
        .fold(0.0, f64::max);
    if worst > 0.05 * fit.deviation.mm() {
        return not(NotRevolution::NoProfile);
    }
    let Some(frame) = frame_of(centre, Vec3::Z) else {
        return not(NotRevolution::NoVolume);
    };
    let o = Point2::new(0.0, 0.0);
    let segments = vec![
        Segment::arc(
            o,
            Point2::new(0.0, -radius),
            Point2::new(0.0, radius),
            Sense::Forward,
        ),
        Segment::line(Point2::new(0.0, radius), Point2::new(0.0, -radius)),
    ];
    build(segments, &frame, cx, budget, accept)
}

/// The axis made exact from the mesh's own rings, when it has one: the moments' axis is
/// off by the tessellation's asymmetry (a chord's worth), which a fit tolerance finer than
/// that cannot absorb. Vertices within a fifth of the fit of one another in
/// `(radius, height)` about the moments' axis form coarse rings; the largest of at least
/// eight whose points lie on one circle in 3D (within a twentieth of the fit) gives the
/// axis: the circle's centre and the normal of its plane, the way up kept. Otherwise the
/// moments' axis stands. The flag says whether a circle gave the axis.
fn refined(
    mesh: &TriMesh,
    centre: Point3,
    axis: Vec3,
    deviation: f64,
    tol: f64,
    budget: &mut Budget,
) -> Result<(Point3, Vec3, bool), MeshError> {
    let (rings_c, of_vertex) = rings(mesh, centre, axis, (0.2 * deviation).max(tol), budget)?;
    let mut members: Vec<Vec<Point3>> = vec![Vec::new(); rings_c.len()];
    for (&r, &p) in of_vertex.iter().zip(mesh.positions()) {
        if let Some(m) = members.get_mut(r) {
            m.push(p);
        }
    }
    let mut best: Option<(usize, Point3, Vec3)> = None;
    for (ring, pts) in rings_c.iter().zip(&members) {
        if pts.len() < 8 || pts.len() <= best.map_or(0, |b| b.0) || ring.rho <= tol {
            continue;
        }
        charge(budget, pts.len())?;
        if let Some((c, n, residual)) = circle3(pts)
            && residual <= 0.05 * deviation
            && n.dot(axis).abs() >= 0.99
        {
            let n = if n.dot(axis) < 0.0 { -n } else { n };
            best = Some((pts.len(), c, n));
        }
    }
    Ok(best.map_or((centre, axis, false), |(_, c, n)| (c, n, true)))
}

/// The circle through `points` in 3D by least squares: its centre, the unit normal of its
/// plane, and the farthest a point is from it; `None` for points along a line.
fn circle3(points: &[Point3]) -> Option<(Point3, Vec3, f64)> {
    let base = *points.first()?;
    let mut mean = Vec3::new(0.0, 0.0, 0.0);
    for &p in points {
        mean += p - base;
    }
    let mean = mean * (1.0 / points.len() as f64);
    let mut cov = vec![0.0_f64; 9];
    for &p in points {
        let q = (p - base) - mean;
        for (k, m) in cov.iter_mut().enumerate() {
            *m += comp(q, k / 3) * comp(q, k % 3);
        }
    }
    let mut matrix = Matrix::from_row_major(3, 3, cov).ok()?;
    // Eigenvalues ascend: the plane's normal is the first vector.
    let (_, [normal, ..]) = matrix.compute_3x3_eigen_vectors().ok()?;
    let normal = normal.normalized()?.as_vec();
    // In-plane axes, then Kåsa's circle in them.
    let u = normal.any_perp().as_vec();
    let v = normal.cross(u);
    let flat: Vec<(f64, f64, f64)> = points
        .iter()
        .map(|&p| {
            let q = (p - base) - mean;
            (q.dot(u), q.dot(v), q.dot(normal))
        })
        .collect();
    let (mut ata, mut atb) = (vec![0.0; 9], vec![0.0; 3]);
    for &(x, y, _) in &flat {
        accumulate(&mut ata, &mut atb, &[2.0 * x, 2.0 * y, 1.0], x * x + y * y);
    }
    let [cx, cy, d] = <[f64; 3]>::try_from(solve(ata, 3, &atb)?).ok()?;
    let radius = (d + cx * cx + cy * cy).sqrt();
    if !(radius.is_finite() && radius > 0.0) {
        return None;
    }
    let residual = flat
        .iter()
        .map(|&(x, y, z)| hypot(hypot(x - cx, y - cy) - radius, z))
        .fold(0.0, f64::max);
    Some((base + mean + u * cx + v * cy, normal, residual))
}

/// Cells of the rings' grid, joined to the neighbours they touch: a union-find over the
/// occupied cells, the smaller index kept as each set's root, so a set is independent of the
/// order cells are visited in.
struct Sets(Vec<usize>);

impl Sets {
    fn find(&mut self, mut i: usize) -> usize {
        while let Some(&p) = self.0.get(i) {
            if p == i {
                break;
            }
            // Path halving.
            let up = self.0.get(p).copied().unwrap_or(p);
            if let Some(slot) = self.0.get_mut(i) {
                *slot = up;
            }
            i = up;
        }
        i
    }

    fn join(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb
            && let Some(slot) = self.0.get_mut(ra.max(rb))
        {
            *slot = ra.min(rb);
        }
    }
}

/// The rings of the mesh's vertices about the axis, numbered by their least vertex, and
/// each vertex's ring.
fn rings(
    mesh: &TriMesh,
    centre: Point3,
    axis: Vec3,
    tol: f64,
    budget: &mut Budget,
) -> Result<(Vec<Ring>, Vec<usize>), MeshError> {
    let positions = mesh.positions();
    charge(budget, positions.len())?;
    let at: Vec<(f64, f64)> = positions
        .iter()
        .map(|&p| {
            let d = p - centre;
            let h = d.dot(axis);
            ((d - axis * h).length(), h)
        })
        .collect();
    // Grid cells of one tolerance, merged with their neighbours.
    let key = |(rho, h): (f64, f64)| ((rho / tol).floor() as i64, (h / tol).floor() as i64);
    let mut cells: BTreeMap<(i64, i64), usize> = BTreeMap::new();
    for &p in &at {
        let n = cells.len();
        cells.entry(key(p)).or_insert(n);
    }
    let mut sets = Sets((0..cells.len()).collect());
    for (&(i, j), &c) in &cells {
        for (di, dj) in [(0, 1), (1, -1), (1, 0), (1, 1)] {
            if let Some(&d) = cells.get(&(i + di, j + dj)) {
                sets.join(c, d);
            }
        }
    }
    let mut number: BTreeMap<usize, usize> = BTreeMap::new();
    let mut of_vertex = Vec::with_capacity(at.len());
    let mut sums: Vec<(f64, f64, usize)> = Vec::new();
    for &p in &at {
        let cell = cells.get(&key(p)).copied().unwrap_or(0);
        let root = sets.find(cell);
        let n = number.len();
        let r = *number.entry(root).or_insert(n);
        if r == sums.len() {
            sums.push((0.0, 0.0, 0));
        }
        if let Some(s) = sums.get_mut(r) {
            s.0 += p.0;
            s.1 += p.1;
            s.2 += 1;
        }
        of_vertex.push(r);
    }
    let rings = sums
        .into_iter()
        .map(|(r, h, n)| {
            let n = n as f64;
            let rho = r / n;
            Ring {
                rho: if rho <= tol { 0.0 } else { rho },
                h: h / n,
            }
        })
        .collect();
    Ok((rings, of_vertex))
}

/// A ring in the minimum spanning tree's growth.
struct Node {
    ring: Ring,
    in_tree: bool,
    /// The squared distance to the nearest ring in the tree, and that ring.
    near: f64,
    from: usize,
    links: Vec<usize>,
}

fn gap(a: Ring, b: Ring) -> f64 {
    let (dr, dh) = (a.rho - b.rho, a.h - b.h);
    dr * dr + dh * dh
}

/// The rings as one path, by their minimum spanning tree grown from the lowest ring (Prim,
/// the nearest ring to the tree first, ties to the lesser index); `None` when there are
/// fewer than two or a ring has more than two neighbours in it. Each is a ring's index; the
/// path starts at the end with the lower (height, radius).
fn chain(rings: &[Ring], budget: &mut Budget) -> Result<Option<Vec<usize>>, MeshError> {
    let n = rings.len();
    charge(budget, n * n)?;
    let by_height = |a: &Ring, b: &Ring| a.h.total_cmp(&b.h).then(a.rho.total_cmp(&b.rho));
    let Some((low, &lowest)) = rings.iter().enumerate().min_by(|a, b| by_height(a.1, b.1)) else {
        return Ok(None);
    };
    let mut nodes: Vec<Node> = rings
        .iter()
        .map(|&ring| Node {
            ring,
            in_tree: false,
            near: gap(ring, lowest),
            from: low,
            links: Vec::new(),
        })
        .collect();
    if let Some(root) = nodes.get_mut(low) {
        root.in_tree = true;
    }
    for _ in 1..n {
        let next = nodes
            .iter()
            .enumerate()
            .filter(|(_, x)| !x.in_tree)
            .min_by(|(i, a), (j, b)| a.near.total_cmp(&b.near).then(i.cmp(j)))
            .map(|(i, _)| i);
        let Some(next) = next else { break };
        let Some((from, ring)) = nodes.get(next).map(|x| (x.from, x.ring)) else {
            break;
        };
        if let Some(x) = nodes.get_mut(next) {
            x.in_tree = true;
            x.links.push(from);
        }
        if let Some(x) = nodes.get_mut(from) {
            x.links.push(next);
        }
        if [next, from]
            .iter()
            .any(|&i| nodes.get(i).is_some_and(|x| x.links.len() > 2))
        {
            return Ok(None);
        }
        for x in &mut nodes {
            let d = gap(x.ring, ring);
            if !x.in_tree && d < x.near {
                x.near = d;
                x.from = next;
            }
        }
    }
    let ends: Vec<usize> = nodes
        .iter()
        .enumerate()
        .filter(|(_, x)| x.links.len() == 1)
        .map(|(i, _)| i)
        .collect();
    let [e0, e1] = ends.as_slice() else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (rings.get(*e0), rings.get(*e1)) else {
        return Ok(None);
    };
    let start = if by_height(a, b).is_le() { *e0 } else { *e1 };
    let mut path = vec![start];
    let (mut prev, mut at) = (usize::MAX, start);
    while let Some(&next) = nodes
        .get(at)
        .and_then(|x| x.links.iter().find(|&&k| k != prev))
    {
        path.push(next);
        prev = at;
        at = next;
    }
    Ok((path.len() == n).then_some(path))
}
