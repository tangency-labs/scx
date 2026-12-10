// Written for solidcorex. Apache-2.0.
//! The sampled display mesh ([`display_mesh`], row PF2598): a mesh for drawing on screen whose
//! chord error is measured at sample points, not proved, as the pin's display mesher measures
//! it (`solidcore-tess` `mesher`). It is opt-in and its own type, [`DisplayMesh`], which is
//! never a [`Mesh`]: export, mass and the checks take a `Mesh`, so they keep the proved one.
//!
//! **What is sampled.** Only the NURBS and procedural faces, which [`crate::grid`] otherwise
//! holds to bounds enclosed over cells of their nets (the costly part: the enclosures per cell
//! and per failing triangle, rows SD12 and SD146). Planes and the analytic curved faces keep
//! their closed-form bounds, which cost no more than a sample, and every edge keeps its proved
//! samples, so the mesh is closed as [`crate::plan`]'s is.
//!
//! **Size.** A NURBS face's lattice side is read from its bends at the pin's 9 by 9 sample
//! points over its box (cell centres, clear of the box's edges, where poles and seams are), the
//! largest of each ([`bends`]): one side per face, as the pin's one size per face
//! (`mesher::size::face_size`, `SAMPLES`). A face whose net lies in one plane gets none: any
//! triangulation of its boundary is exact (the pin's `planar`, which samples only 3 by 3 for
//! its speeds; scx reads the speeds from the face's scale).
//!
//! **Sag.** Each triangle is measured against the surface at its middle and at its sides'
//! middles, along the surface normal at the same parameters (the pin's `mesher::sag`
//! `triangle_sag`, [`sag`]); one farther than the chord fails, and the refinement puts a point
//! inside it as for a proved bound ([`crate::curved`]). The surface between those points is
//! not looked at: the error owed is [`Owed::SampledDisplayMesh`].

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath::hypot;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_tess_model::{EdgePolyline, FaceIndex};

use crate::curved::{Corners, middle};
use crate::error::TessError;
use crate::face::{Capture, plan_run};
use crate::{Mesh, PlanStats, TessSpec};

/// How a mesh's NURBS and procedural faces are held to the chord.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Quality {
    /// By bounds enclosed over the face's net ([`crate::grid`]).
    Proved,
    /// By the sag measured at sample points: a display mesh only ([`display_mesh`]).
    Sampled,
}

/// Curvature samples per parameter direction (the pin's `mesher::size::SAMPLES`).
const SAMPLES: u32 = 9;

/// How far from one plane, in parts of the net's size, a control point of a flat net may lie
/// (the pin's `mesher::size::planar`).
const FLAT: f64 = 1e-9;

/// A display mesh of a body: [`crate::plan`]'s, but its NURBS and procedural faces held to the
/// chord by the sag measured at sample points, not proved ([`Owed::SampledDisplayMesh`]).
///
/// Only for drawing on screen. It is not a [`Mesh`] and never becomes one, so it cannot reach
/// an export, a mass or a check: those take the proved mesh ([`crate::plan`],
/// [`crate::tessellate`]).
#[derive(Clone, Debug, PartialEq)]
pub struct DisplayMesh {
    mesh: Mesh,
}

impl DisplayMesh {
    /// What its sampled faces owe: their chord error is measured, not proved.
    pub const OWED: Owed = Owed::SampledDisplayMesh;

    /// The points, as [`Mesh::positions`].
    #[must_use]
    pub fn positions(&self) -> &[Point3] {
        &self.mesh.positions
    }

    /// The triangles, as [`Mesh::triangles`].
    #[must_use]
    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.mesh.triangles
    }

    /// Each triangle's corner normals, as [`Mesh::normals`].
    #[must_use]
    pub fn normals(&self) -> &[[Vec3; 3]] {
        &self.mesh.normals
    }

    /// Each triangle's face, as [`Mesh::face_of`].
    #[must_use]
    pub fn face_of(&self) -> &[FaceIndex] {
        &self.mesh.face_of
    }

    /// Each edge's polyline, as [`Mesh::edges`]: these are proved, as a mesh's.
    #[must_use]
    pub fn edges(&self) -> &[EdgePolyline] {
        &self.mesh.edges
    }

    /// Each meshed face's largest distance from its surface: proved for a plane and an
    /// analytic face, the largest measured at its triangles' sample points for a NURBS or
    /// procedural one.
    #[must_use]
    pub fn sag(&self) -> &[(FaceIndex, Length)] {
        &self.mesh.chord_bound
    }
}

/// The sampled display mesh of `body` under `spec` ([`DisplayMesh`]) and how each face was
/// meshed or why not: [`crate::plan`], with every NURBS or procedural face held to the chord
/// by the sag measured at its triangles' middles and sides' middles, and its lattice spaced by
/// its bends read at sample points, so no enclosure is read for it. Such a face that
/// [`crate::plan`] leaves out for want of a bound (second partials that cannot be enclosed) is
/// meshed here.
///
/// # Errors
///
/// As [`crate::plan`].
pub fn display_mesh(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(DisplayMesh, PlanStats), TessError> {
    let (mesh, stats, _) = plan_run(
        body,
        spec,
        &[],
        &[],
        Capture::default(),
        Quality::Sampled,
        budget,
        stop,
    )?;
    Ok((DisplayMesh { mesh }, stats))
}

/// A face's bends in its scaled `uv` read at sample points ([`bends`]): the largest of each,
/// as [`crate::grid`]'s bound them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Bends {
    /// The largest eigenvalue of `[[q_0, q_1], [q_1, q_2]]`: `|D²S[d, d]| / |d|²`.
    pub(crate) m: f64,
    /// `|dN| / |d|`.
    pub(crate) turn: f64,
    /// `|S_uu|`, `|S_uv|`, `|S_vv|`.
    pub(crate) q: [f64; 3],
    /// `|∂N/∂u|`, `|∂N/∂v|`.
    pub(crate) r: [f64; 2],
}

impl Bends {
    const ZERO: Self = Self {
        m: 0.0,
        turn: 0.0,
        q: [0.0; 3],
        r: [0.0; 2],
    };
}

/// The bends of `surface` over the box `[lo, hi]` in the `uv` scaled by `(su, sv)`, the
/// largest read at the centres of [`SAMPLES`] by [`SAMPLES`] cells of the box (the pin's
/// `face_size`, which reads the normal's turn by differences; here the partials' own). A
/// sample where the surface has no normal (a pole) is skipped. Zero for a surface whose net
/// lies in one plane ([`flat`]).
pub(crate) fn bends(surface: &Surface, lo: Point2, hi: Point2, (su, sv): (f64, f64)) -> Bends {
    if flat(surface) {
        return Bends::ZERO;
    }
    let mut out = Bends::ZERO;
    let n = f64::from(SAMPLES);
    for i in 0..SAMPLES {
        for j in 0..SAMPLES {
            let uv = Point2::new(
                lo.x + (hi.x - lo.x) * (f64::from(i) + 0.5) / n,
                lo.y + (hi.y - lo.y) * (f64::from(j) + 0.5) / n,
            );
            let jet = surface.jet::<2>(uv, [Approach::Above; 2]);
            let (Some(s_u), Some(s_v), Some(s_uu), Some(s_uv), Some(s_vv)) = (
                jet.get(1, 0),
                jet.get(0, 1),
                jet.get(2, 0),
                jet.get(1, 1),
                jet.get(0, 2),
            ) else {
                continue;
            };
            let (a, b) = (s_u / su, s_v / sv);
            let (aa, ab, bb) = (s_uu / (su * su), s_uv / (su * sv), s_vv / (sv * sv));
            let q = [aa.length(), ab.length(), bb.length()];
            if !q.iter().all(|x| x.is_finite()) {
                continue;
            }
            for (o, x) in out.q.iter_mut().zip(q) {
                *o = o.max(x);
            }
            // The unit normal's partials: the normal's, less their part along it, over its
            // length.
            let nn = a.cross(b);
            let len = nn.length();
            if !(len.is_finite() && len > 0.0) {
                continue;
            }
            let unit = nn / len;
            let across = |d: Vec3| (d - unit * unit.dot(d)).length() / len;
            let r = [
                across(aa.cross(b) + a.cross(ab)),
                across(ab.cross(b) + a.cross(bb)),
            ];
            if !r.iter().all(|x| x.is_finite()) {
                continue;
            }
            for (o, x) in out.r.iter_mut().zip(r) {
                *o = o.max(x);
            }
            out.turn = out.turn.max(hypot(r[0], r[1]));
        }
    }
    let [q0, q1, q2] = out.q;
    let half = 0.5 * (q0 - q2);
    out.m = 0.5 * (q0 + q2) + sqrt(half * half + q1 * q1);
    out
}

/// Whether `surface` is a NURBS surface whose control points lie in one plane, its weights
/// positive: it lies in that plane, inside their hull (the pin's `mesher::size::planar`).
pub(crate) fn flat(surface: &Surface) -> bool {
    let Surface::Nurbs(net) = surface else {
        return false;
    };
    if net
        .weights()
        .is_some_and(|w| !w.points().iter().all(|&x| x > 0.0))
    {
        return false;
    }
    let pts: Vec<Vec3> = net
        .points()
        .points()
        .iter()
        .map(|&p| Vec3::from(p))
        .collect();
    let Some(&a) = pts.first() else {
        return false;
    };
    let size = pts.iter().map(|p| (*p - a).length()).fold(0.0, f64::max);
    // The two points that span the widest triangle with the first give the plane.
    let Some(&b) = pts
        .iter()
        .max_by(|p, q| (**p - a).length().total_cmp(&(**q - a).length()))
    else {
        return false;
    };
    let Some(normal) = pts
        .iter()
        .map(|p| (b - a).cross(*p - a))
        .max_by(|x, y| x.length().total_cmp(&y.length()))
    else {
        return false;
    };
    let len = normal.length();
    if !(size > 0.0 && len > 0.0) {
        return false;
    }
    let unit = normal / len;
    pts.iter().all(|p| (*p - a).dot(unit).abs() <= FLAT * size)
}

/// The farthest the triangle `t` lies from `surface` at its middle and at its sides' middles,
/// each measured along the surface normal at the mean of its corners' `uv` (in `u` the mean of
/// those off a pole, as [`middle`]), the whole distance where there is no normal (the pin's
/// `mesher::sag::triangle_sag`). `None` where one does not evaluate.
pub(crate) fn sag(surface: &Surface, t: &Corners) -> Option<f64> {
    let [a, b, c] = t.at;
    let [qa, qb, qc] = t.uv;
    let [pa, pb, pc] = t.pole;
    let half = |x: Point3, y: Point3| x + (y - x) * 0.5;
    let at = [
        (middle(t.uv, t.pole), a + ((b - a) + (c - a)) / 3.0),
        (between(qa, qb, pa, pb), half(a, b)),
        (between(qb, qc, pb, pc), half(b, c)),
        (between(qc, qa, pc, pa), half(c, a)),
    ];
    at.into_iter()
        .try_fold(0.0_f64, |most, (q, x)| Some(most.max(off(surface, q, x)?)))
}

/// The middle of the side from `p` to `q`, in `u` the end's off a pole where one is on one.
fn between(p: Point2, q: Point2, on_p: bool, on_q: bool) -> Point2 {
    let y = 0.5 * (p.y + q.y);
    match (on_p, on_q) {
        (true, false) => Point2::new(q.x, y),
        (false, true) => Point2::new(p.x, y),
        _ => Point2::new(0.5 * (p.x + q.x), y),
    }
}

/// How far `x` lies from `surface`'s point at `q`, along its normal there, or the whole
/// distance where it has none.
fn off(surface: &Surface, q: Point2, x: Point3) -> Option<f64> {
    let jet = surface.jet::<1>(q, [Approach::Above; 2]);
    let d = jet.point() - x.to_vec();
    let along = match (jet.get(1, 0), jet.get(0, 1)) {
        (Some(su), Some(sv)) => {
            let n = su.cross(sv);
            let len = n.length();
            if len > 0.0 {
                d.dot(n).abs() / len
            } else {
                d.length()
            }
        }
        _ => d.length(),
    };
    along.is_finite().then_some(along)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The bilinear patch over the unit square with corners `(0, 0, 0)`, `(4, 0, 0)`,
    /// `(0, 3, 0)` and `(4, 3, z)`: `S(u, v) = (4u, 3v, z u v)`.
    fn patch(z: f64) -> Surface {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 3.0, 0.0],
                [4.0, 0.0, 0.0],
                [4.0, 3.0, z],
            ],
        )
        .unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
    }

    /// The pin's `a_flat_spline_is_planar_and_a_bent_one_is_not`: a flat patch has no bend;
    /// the twisted one (a hyperbolic paraboloid) has its closed form, `S_uv = (0, 0, z)` and no
    /// other second partial, so `m = |S_uv|` in `uv` scaled by 1.
    #[test]
    fn a_flat_spline_has_no_bend_and_a_twisted_one_its_own() {
        assert!(flat(&patch(0.0)));
        assert!(!flat(&patch(0.5)));
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        assert_eq!(bends(&patch(0.0), lo, hi, (1.0, 1.0)), Bends::ZERO);
        let b = bends(&patch(0.5), lo, hi, (1.0, 1.0));
        assert!(b.q[0] <= 1e-15 && b.q[2] <= 1e-15, "{b:?}");
        assert!((b.q[1] - 0.5).abs() <= 1e-15, "{b:?}");
        assert!((b.m - 0.5).abs() <= 1e-15, "{b:?}");
        // The normal turns: `n_u = S_u x S_uv = (0, -4z, 0)`, `n_v = S_uv x S_v = (-3z, 0, 0)`,
        // so `|N_u| <= 4z / |n|` and `|N_v| <= 3z / |n|`, `|n| >= 12`.
        assert!(b.r[0] > 0.0 && b.r[0] <= 0.5 * 4.0 / 12.0, "{b:?}");
        assert!(b.r[1] > 0.0 && b.r[1] <= 0.5 * 3.0 / 12.0, "{b:?}");
        // Scaled `uv`: each partial over its axes' scales.
        let s = bends(&patch(0.5), lo, hi, (2.0, 4.0));
        assert!((s.q[1] - 0.5 / 8.0).abs() <= 1e-15, "{s:?}");
    }

    /// A triangle of the twisted patch's points measures its sag at its middle and its sides'
    /// middles: on the diagonal side `(0, 0)`-`(1, 1)` the surface is `z/4` above the chord's
    /// middle, along a normal that leans from it.
    #[test]
    fn a_triangles_sag_is_read_at_its_middles() {
        let s = patch(0.5);
        let uv = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
        ];
        let t = Corners {
            uv,
            at: uv.map(|q| s.point(q)),
            pole: [false; 3],
        };
        // At the diagonal's middle `(1/2, 1/2)`: the surface point is `(2, 1.5, z/4)`, the
        // chord's `(2, 1.5, z/2)`, apart `z/4` in z, along the unit normal `n/|n|` with
        // `n = (-3z/2, -2z, 12)`.
        let z: f64 = 0.5;
        let n = Vec3::new(-1.5 * z, -2.0 * z, 12.0);
        let diag = 0.25 * z * 12.0 / n.length();
        // The middle `(2/3, 1/3)`: surface z `z * 2/9`, flat `z/3`.
        let g = Point2::new(2.0 / 3.0, 1.0 / 3.0);
        let ng = Vec3::new(-3.0 * z * g.y, -4.0 * z * g.x, 12.0);
        let centre = (z / 3.0 - z * 2.0 / 9.0) * 12.0 / ng.length();
        let got = sag(&s, &t).unwrap();
        assert!(
            (got - diag.max(centre)).abs() <= 1e-14,
            "{got} {diag} {centre}"
        );
    }
}
