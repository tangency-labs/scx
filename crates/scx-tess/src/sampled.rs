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
    /// The largest eigenvalue of `[[q_0, q_1], [q_1, q_2]]`: `|N · D²S[d, d]| / |d|²`.
    pub(crate) m: f64,
    /// `|dN| / |d|`.
    pub(crate) turn: f64,
    /// `|N · S_uu|`, `|N · S_uv|`, `|N · S_vv|`, `N` the unit normal: the parts of the second
    /// partials off the surface, the only parts a chord sags by to second order (a part along
    /// the surface moves the point along it, PF2902).
    pub(crate) q: [f64; 3],
    /// `|∂N/∂u|`, `|∂N/∂v|`.
    pub(crate) r: [f64; 2],
    /// The normal's turn per mm along `u` and along `v`, the larger: `|∂N/∂u| / |S_u|` and
    /// `|∂N/∂v| / |S_v|`, the same in any scale of `uv` (the pin's `k_max`, which it reads
    /// by differences a thousandth of the box apart; here the partials' own).
    pub(crate) k: f64,
}

impl Bends {
    pub(crate) const ZERO: Self = Self {
        m: 0.0,
        turn: 0.0,
        q: [0.0; 3],
        r: [0.0; 2],
        k: 0.0,
    };
}

/// The bends of `surface` over the box `[lo, hi]` in the `uv` scaled by `(su, sv)`, the
/// largest read at the centres of [`SAMPLES`] by [`SAMPLES`] cells of the box (the pin's
/// `face_size`, which reads the normal's turn by differences; here the partials' own). A
/// sample where the surface has no normal (a pole) is skipped. The caller asks [`flat`]
/// first: a flat net has none.
pub(crate) fn bends(surface: &Surface, lo: Point2, hi: Point2, (su, sv): (f64, f64)) -> Bends {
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
            let nn = a.cross(b);
            let len = nn.length();
            if !(len.is_finite() && len > 0.0) {
                continue;
            }
            let unit = nn / len;
            let q = [aa, ab, bb].map(|d| unit.dot(d).abs());
            if !q.iter().all(|x| x.is_finite()) {
                continue;
            }
            for (o, x) in out.q.iter_mut().zip(q) {
                *o = o.max(x);
            }
            // The unit normal's partials: the normal's, less their part along it, over its
            // length.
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
            let k = (r[0] / a.length()).max(r[1] / b.length());
            if k.is_finite() {
                out.k = out.k.max(k);
            }
        }
    }
    let [q0, q1, q2] = out.q;
    let half = 0.5 * (q0 - q2);
    out.m = 0.5 * (q0 + q2) + sqrt(half * half + q1 * q1);
    out
}

/// The longest side of a sampled face's lattice, as a part of the body's extent (the pin's
/// `mesher::size::MAX_LEN_FRACTION`).
const MAX_LEN_FRACTION: f64 = 1.0 / 5.0;

/// How many times longer than the side its bend asks across a sampled face's lattice side may
/// be along a direction the face hardly bends (the pin's `mesher::size::ASPECT`): cells close
/// to square without doubling the rows along every straight direction. A sampled lattice's side
/// is this many times the side its bend asks across, the measured sag refining it, as the pin's
/// (`face_size`; PF2912).
pub(crate) const ASPECT: f64 = 2.0;

/// The least share of a triangle's greatest sag that [`sag`]'s points read, where the surface
/// over the triangle is its second-order form (PF2912). There the gap between the triangle and
/// the surface at barycentric `w` is `e(x) = 1/2 Σ w_i Q(p_i - x)`. Along a side `a`→`b` this is
/// `t (1 - t) Q(b - a) / 2`, at its most (either sign) at the middle, which is read. `e` peaks
/// inside only where its Hessian `-Q` is definite and the peak, the triangle's circumcentre in
/// `Q`'s metric, lies inside. On a saddle or a cylinder (`Q` indefinite or semidefinite), every
/// extreme of `e` lies on a side and is read whole. Inside a definite form, the four points read
/// at least 15/16 of it. That figure was found by search over triangles (0.93750 the least) and
/// is not proved. What the third and higher derivatives add over a triangle is not looked at:
/// [`Owed::SampledDisplayMesh`], as the pin's `mesher::sag`, which reads the same points and
/// holds them to the whole chord. A side on the face's boundary is not read; its sag is the
/// edge's, held to the chord by the edge's own sampling.
pub(crate) const SEEN: f64 = 15.0 / 16.0;

/// The least [`ASPECT`] may cut the longest side to, as a part of the body's ([`longest`]),
/// so a tiny bend (a hem) does not tie the whole length of its straight sides to its radius
/// (the pin's `mesher::size::MIN_LEN_FRACTION`). The chord and the turn still divide across it.
const MIN_LEN_FRACTION: f64 = 1.0 / 4.0;

/// The longest side any sampled face's lattice takes in a body of extent `extent`
/// ([`crate::extent`]) at chord `chord`: [`MAX_LEN_FRACTION`] of it, no less than the chord,
/// none for an extent not finite and positive (the pin's `mesher::size::Rules::new`).
pub(crate) fn longest(extent: f64, chord: f64) -> f64 {
    let most = if extent.is_finite() && extent > 0.0 {
        extent * MAX_LEN_FRACTION
    } else {
        f64::INFINITY
    };
    most.max(chord)
}

/// The longest side a sampled face's lattice takes for its bends `b` ([`bends`]) under `spec`,
/// the body's [`longest`] being `most` (the pin's `mesher::size::Rules::for_curvature`): across
/// the bend, the chord that sags the chord tolerance at the radius `1 / b.k`, or the length
/// over which the normal turns the angle bound where that turn binds
/// ([`TessSpec::angle_at`]); [`ASPECT`] times that, kept between [`MIN_LEN_FRACTION`] of
/// `most` and `most`, and no less than the chord. `most` where the face has no bend.
pub(crate) fn side_cap(b: &Bends, spec: &TessSpec, most: f64) -> f64 {
    if !b.k.is_finite() {
        return most;
    }
    cap_at(b.k, spec.chord().mm(), |r| spec.angle_at(r), most)
}

/// [`side_cap`] of a face whose normal turns at most `k` per mm under the chord `chord` and
/// the turning bound `turn` at a radius ([`TessSpec::angle_at`]): `most` where it does not
/// turn, `most`'s [`MIN_LEN_FRACTION`] (at least the chord) where `k` is not finite (an apex).
pub(crate) fn cap_at(k: f64, chord: f64, turn: impl Fn(f64) -> Option<f64>, most: f64) -> f64 {
    if k.is_nan() || k <= 0.0 {
        return most;
    }
    let r = 1.0 / k;
    let mut across = sqrt(8.0 * r * chord);
    if let Some(a) = turn(r) {
        across = across.min(r * a);
    }
    most.min((ASPECT * across).max(most * MIN_LEN_FRACTION))
        .max(chord)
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
///
/// A side on the face's boundary ([`Corners::rim`]) is not measured: it is an edge's segment,
/// which the edge's own samples hold to the chord and the face beside shares, and no point put
/// inside the triangle moves it (the pin's `mesher::sag::refine` splits and measures only the
/// sides inside the face). The triangle's middle still is, as every inner side's.
pub(crate) fn sag(surface: &Surface, t: &Corners) -> Option<f64> {
    let [a, b, c] = t.at;
    let [qa, qb, qc] = t.uv;
    let [pa, pb, pc] = t.pole;
    let [ra, rb, rc] = t.rim;
    let mut most = off(surface, middle(t.uv, t.pole), a + ((b - a) + (c - a)) / 3.0)?;
    let sides = [
        (ra, qa, qb, a, b, pa, pb),
        (rb, qb, qc, b, c, pb, pc),
        (rc, qc, qa, c, a, pc, pa),
    ];
    for (rim, p, q, x, y, on_x, on_y) in sides {
        if rim {
            continue;
        }
        for f in SIDE_AT {
            most = most.max(off(surface, along(p, q, on_x, on_y, f), x + (y - x) * f)?);
        }
    }
    Some(most)
}

/// Where along each side [`sag`] reads, as parts of it: the middle, which sees the whole of a
/// side's sag where the surface is its second-order form along it, and the quarters, which see
/// most of it where the bend gathers toward one end (PF2912: on #813's face 84 a side whose
/// middle reads 0.095 rises to 0.129 at seven tenths of its length, 0.127 at three quarters).
const SIDE_AT: [f64; 3] = [0.25, 0.5, 0.75];

/// The point `f` of the way from `p` to `q`, in `u` the end's off a pole where one is on one.
fn along(p: Point2, q: Point2, on_p: bool, on_q: bool, f: f64) -> Point2 {
    let y = p.y + (q.y - p.y) * f;
    match (on_p, on_q) {
        (true, false) => Point2::new(q.x, y),
        (false, true) => Point2::new(p.x, y),
        _ => Point2::new(p.x + (q.x - p.x) * f, y),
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
    /// other second partial, so `m = |N · S_uv|` in `uv` scaled by 1: `z N_z`, `N_z = 12 /
    /// |n|` with `n = (-3zv, -4zu, 12)` at the sample `(u, v)`, largest at the sample nearest
    /// the origin.
    #[test]
    fn a_flat_spline_has_no_bend_and_a_twisted_one_its_own() {
        assert!(flat(&patch(0.0)));
        assert!(!flat(&patch(0.5)));
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        assert_eq!(bends(&patch(0.0), lo, hi, (1.0, 1.0)), Bends::ZERO);
        let b = bends(&patch(0.5), lo, hi, (1.0, 1.0));
        assert!(b.q[0] <= 1e-15 && b.q[2] <= 1e-15, "{b:?}");
        let near = 0.5 * 12.0 / hypot(hypot(1.5 * 0.5 / 9.0, 2.0 * 0.5 / 9.0), 12.0);
        assert!((b.q[1] - near).abs() <= 1e-14, "{b:?} {near}");
        assert!((b.m - near).abs() <= 1e-14, "{b:?}");
        // The normal turns: `n_u = S_u x S_uv = (0, -4z, 0)`, `n_v = S_uv x S_v = (-3z, 0, 0)`,
        // so `|N_u| <= 4z / |n|` and `|N_v| <= 3z / |n|`, `|n| >= 12`.
        assert!(b.r[0] > 0.0 && b.r[0] <= 0.5 * 4.0 / 12.0, "{b:?}");
        assert!(b.r[1] > 0.0 && b.r[1] <= 0.5 * 3.0 / 12.0, "{b:?}");
        // Scaled `uv`: each partial over its axes' scales.
        let s = bends(&patch(0.5), lo, hi, (2.0, 4.0));
        assert!((s.q[1] - near / 8.0).abs() <= 1e-14, "{s:?}");
    }

    /// A quarter of a cylinder of radius `r` and height 40 about z, the exact rational net:
    /// `u` round the quarter, `v` along the axis.
    fn quarter_cylinder(r: f64) -> Surface {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            3,
            2,
            vec![
                [r, 0.0, 0.0],
                [r, 0.0, 40.0],
                [r, r, 0.0],
                [r, r, 40.0],
                [0.0, r, 0.0],
                [0.0, r, 40.0],
            ],
        )
        .unwrap();
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, net, Some(weights)).unwrap(),
        ))
    }

    fn spec(chord: f64, angle: Option<f64>, floor: Option<f64>) -> TessSpec {
        let mut s = TessSpec::new(
            Length::from_mm(chord),
            scx_num::units::Resolution::default(),
        )
        .unwrap();
        if let Some(a) = angle {
            s = s.with_angle(a).unwrap();
        }
        if let Some(f) = floor {
            s = s.with_angle_floor(Length::from_mm(f)).unwrap();
        }
        s
    }

    /// The pin's `a_cylinder_is_sized_by_its_radius`: a cylinder's normal turns `1 / r` per mm
    /// round it and not at all along it, so its lattice side is [`ASPECT`] times the side its
    /// radius asks (the sag chord `sqrt(8 r tol)` or, where the angle binds, `r a`), kept
    /// between a quarter of the body's longest side and the longest side.
    #[test]
    fn a_cylinders_lattice_side_is_sized_by_its_radius() {
        let r = 3.0;
        let b = bends(
            &quarter_cylinder(r),
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            (1.0, 1.0),
        );
        assert!((b.k - 1.0 / r).abs() <= 1e-12, "{b:?}");
        let thirty = Some(core::f64::consts::PI / 6.0);
        // A 20 mm body: sides from 1 mm (a quarter of the longest) to 4 mm. The 0.01 mm sag
        // chord is sqrt(8 * 3 * 0.01) = 0.49 mm, twice that under the 1 mm floor.
        let most = longest(20.0, 0.01);
        assert_eq!(most, 4.0);
        let h = side_cap(&b, &spec(0.01, thirty, None), most);
        assert!((h - 1.0).abs() <= 1e-12, "{h}");
        // Coarser: 30 degrees of turn is 1.57 mm, under the 3.46 mm sag chord; twice that is
        // under a quarter of a 100 mm body's longest side, 5 mm.
        let most = longest(100.0, 0.5);
        let h = side_cap(&b, &spec(0.5, thirty, None), most);
        assert!((h - 5.0).abs() <= 1e-12, "{h}");
        // Without an angle the sag alone: twice sqrt(8 * 3 * 0.5) = 6.93 mm.
        let sag = 2.0 * sqrt(8.0 * r * 0.5);
        let h = side_cap(&b, &spec(0.5, None, None), most);
        assert!((h - sag).abs() <= 1e-9 * sag, "{h}");
        // A turn that sags below its floor (3 (1 - cos 15 deg) = 0.10 under 1) does not divide.
        let h = side_cap(&b, &spec(0.5, thirty, Some(1.0)), most);
        assert!((h - sag).abs() <= 1e-9 * sag, "{h}");
        // A body of no extent sets no longest side.
        assert_eq!(longest(0.0, 0.5), f64::INFINITY);
        assert_eq!(longest(1.0, 0.5), 0.5);
    }

    /// The pin's `a_tiny_radius_does_not_shrink_the_side_below_the_floor`: a 0.05 mm radius in
    /// a 100 mm body keeps a quarter of the longest side along its straight direction.
    #[test]
    fn a_tiny_radius_does_not_shrink_the_side_below_a_quarter_of_the_longest() {
        let b = bends(
            &quarter_cylinder(0.05),
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            (1.0, 1.0),
        );
        let most = longest(100.0, 0.1);
        let h = side_cap(
            &b,
            &spec(0.1, Some(core::f64::consts::PI / 6.0), None),
            most,
        );
        assert!((h - most * MIN_LEN_FRACTION).abs() <= 1e-12, "{h}");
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
            rim: [false; 3],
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
        // The diagonal on the face's boundary (an edge's segment) is not measured: the middle
        // is, and the other two sides lie on the surface.
        let rim = Corners {
            rim: [false, false, true],
            ..t
        };
        let got = sag(&s, &rim).unwrap();
        assert!((got - centre).abs() <= 1e-14, "{got} {centre}");
        assert!(centre < diag);
    }

    /// PF2912: on a paraboloid (a definite second form) the points [`sag`] reads see at least
    /// [`SEEN`] of each triangle's greatest sag, here read finely, over random triangles.
    #[test]
    fn the_points_read_see_fifteen_sixteenths_of_the_sag_on_a_bowl() {
        // `z = h (u² + v²)` over the unit square, `x = u`, `y = v`: the degree-2 net.
        let h = 0.01;
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let a = [0.0, 0.0, 1.0];
        let mut pts = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                pts.push([0.5 * i as f64, 0.5 * j as f64, h * (a[i] + a[j])]);
            }
        }
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        let mut rng = scx_num::hash::Rng::new(2912);
        let mut least = f64::INFINITY;
        for _ in 0..400 {
            let uv = [(); 3].map(|()| Point2::new(rng.next_f64(), rng.next_f64()));
            let at = uv.map(|q| s.point(q));
            let t = Corners {
                uv,
                at,
                pole: [false; 3],
                rim: [false; 3],
            };
            let read = sag(&s, &t).unwrap();
            let n = 48;
            let mut most: f64 = 0.0;
            for i in 0..=n {
                for j in 0..=n - i {
                    let (wb, wc) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
                    let q = uv[0] + (uv[1] - uv[0]) * wb + (uv[2] - uv[0]) * wc;
                    let x = at[0] + (at[1] - at[0]) * wb + (at[2] - at[0]) * wc;
                    most = most.max(off(&s, q, x).unwrap());
                }
            }
            if most > 1e-9 {
                least = least.min(read / most);
            }
        }
        assert!(least >= SEEN * (1.0 - 1e-3), "{least}");
        assert!(least < 0.99, "{least}");
    }

    /// PF2912: on a saddle `z = h (u² - v²)` every extreme of a triangle's gap to the surface
    /// lies on a side, so the points [`sag`] reads see all of it (to the fine reading's step),
    /// over random triangles.
    #[test]
    fn the_points_read_see_all_of_the_sag_on_a_saddle() {
        let h = 0.01;
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let a = [0.0, 0.0, 1.0];
        let mut pts = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                pts.push([0.5 * i as f64, 0.5 * j as f64, h * (a[i] - a[j])]);
            }
        }
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        let mut rng = scx_num::hash::Rng::new(2912);
        let mut least = f64::INFINITY;
        for _ in 0..400 {
            let uv = [(); 3].map(|()| Point2::new(rng.next_f64(), rng.next_f64()));
            let at = uv.map(|q| s.point(q));
            let t = Corners {
                uv,
                at,
                pole: [false; 3],
                rim: [false; 3],
            };
            let read = sag(&s, &t).unwrap();
            let n = 48;
            let mut most: f64 = 0.0;
            for i in 0..=n {
                for j in 0..=n - i {
                    let (wb, wc) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
                    let q = uv[0] + (uv[1] - uv[0]) * wb + (uv[2] - uv[0]) * wc;
                    let x = at[0] + (at[1] - at[0]) * wb + (at[2] - at[0]) * wc;
                    most = most.max(off(&s, q, x).unwrap());
                }
            }
            if most > 1e-9 {
                least = least.min(read / most);
            }
        }
        assert!(least >= 1.0 - 1e-3, "{least}");
    }
}
