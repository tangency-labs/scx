// Written for solidcorex. Apache-2.0.
//! The G1 fill of a setback corner between planes, a graph over the corner's axis (the pin's
//! `blend_setback/graph.rs`, `graph_gk` at order 1; the fork's `sm_SbGraphG1`).
//!
//! **Layout.** The order-2 fill's ([`super::planar_fill`]): a setback patch per round, degree
//! 3 from its end section (`u = 0`) to the interior (`u = 1`), and an interior part per face,
//! the pieces of one map `F` of a polygon into space; [`super::sheet`] makes them one sheet.
//!
//! **A graph.** Every patch is a graph over the plane square to the corner's axis `e` (into
//! the material at a convex corner, out of it at a concave one): `F = xi_1 a_1 + xi_2 a_2 +
//! h(xi) e` over the polygon of the base points, `h` a polynomial of degree `d`, and each
//! setback patch's projection along `e` is fixed by its round's rows, its speed off the round
//! and `F`'s projection. Only heights along `e` are free ([`super::affine`]), so each patch's
//! `l`, `m`, `n` are affine in `h`'s coefficients and the side its normal faces is fixed:
//! certified of one sign, or the fill folds ([`PlanarFillRefusal::MayFold`]).
//!
//! **G1 by construction.** A setback patch's rows 0 and 1 are its round's end section and
//! that section moved along the round's edge, at the speed `lambda` off it (linear across, from
//! each rail's distance to its rails' crossing); rows 2 and 3 are `F` along the polygon's side
//! and its derivative along a field running from the next side's line to the one before's.
//! So rounds, setback patches and interior meet tangent whatever `h` is. Each setback patch's
//! first and last two columns lie on its faces' planes: linear conditions on `h`
//! ([`affine_solutions`]). On a face the fill's boundary is the hole's spring, the parabola
//! of its rails' ends and crossing, cubic.
//!
//! **A sharp edge between two rounds (row `PF8521`)** is a round of radius 0: its section is
//! the point `C*` where the edge ends ([`FillSide::section`] of one point), its rails both the
//! edge. Its setback patch's rows 0 and 1 lie on the edge, row 0 at `C*`, so the fill rounds
//! the edge off with a radius that falls to 0 there: both faces' tangent planes meet in the
//! edge at `C*`, and everywhere past it the fill is tangent to each.
//!
//! **No deeper than the ball (row `PF8521`).** A corner of two rounds and a sharp edge is asked
//! to hold a point, the one nearest the corner on the ball that would round all three edges
//! (`holds`): the fill passes it on the corner's side. That is one more row of the programme,
//! linear in the heights as the point's place in the axis plane is fixed.
//!
//! **Shaped.** Of the heights that meet the conditions the fill takes the one of least bending
//! energy that meets the sector conditions ([`super::sector`]), by the dual method
//! ([`dual_qp`]), and certifies it ([`super::certify::certified_convex`]) before it is
//! taken. The degree: 9 first (proven infeasible there, at every lower degree: no fill), then
//! up from 3; the least certified, else 9's. The degree raise is the certificate's, inside
//! this one construction.

use scx_algo::bernstein::Bernstein2;
use scx_num::dense::{AffineSolutions, affine_solutions};
use scx_num::fmath;
use scx_num::matrix::Matrix;
use scx_num::qp::{QpOutcome, dual_qp};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs_surface::NurbsSurface;

use super::affine::AffinePatch;
use super::sector::{SectorRows, curvatures};
use super::{
    FacePlane, FillSide, GAUSS, HomNet, Jets, PlanarFillRefusal, Work, algebra, basis, certify,
    line, monomials, powers, product, raised,
};
use crate::fill::{FillError, defect};

/// The certificate's halvings (the pin's `GRAPH_DEPTH`).
pub(crate) const DEPTH: usize = 6;
/// The setback patches' degree across, `2 k + 1` at order 1.
const ACROSS: usize = 3;
/// The degree tried first, and the greatest.
const TOP: usize = 9;
/// The programme's tolerance (the pin's).
pub(super) const QP_TOL: f64 = 1.0e-13;

/// The G1 fill ([`graph_fill`]): the setback patches in the sides' order, then the interior
/// parts, part `m` at face `m`.
#[derive(Debug, Clone)]
pub(crate) struct GraphFill {
    #[cfg_attr(not(test), allow(dead_code))] // read by the tests
    pub nets: Vec<HomNet>,
    pub surfaces: Vec<NurbsSurface<3>>,
    /// `h`'s degree.
    pub degree: usize,
}

/// A 2D point of the axis plane.
type P2 = [f64; 2];

fn refuse(why: PlanarFillRefusal) -> FillError {
    FillError::Planar(why)
}

/// The faces' planes' common point, least squares by Cramer's rule; `None` where the normal
/// matrix's determinant is at most `1e-12` (the pin's `faces_common_point`).
pub(crate) fn common_point(faces: &[FacePlane]) -> Option<Point3> {
    let mut a = [[0.0; 3]; 3];
    let mut b = [0.0; 3];
    for face in faces {
        let c = face.normal.to_array();
        let d = face.normal.dot(face.point - Point3::ORIGIN);
        for ((ai, bi), &ci) in a.iter_mut().zip(b.iter_mut()).zip(&c) {
            for (aij, &cj) in ai.iter_mut().zip(&c) {
                *aij += ci * cj;
            }
            *bi += ci * d;
        }
    }
    let det3 = |m: &[[f64; 3]; 3]| {
        let [[a, b, c], [d, e, f], [g, h, i]] = *m;
        a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    };
    let det = det3(&a);
    let regular = det.abs() > 1.0e-12;
    if !regular {
        return None;
    }
    let mut x = [0.0; 3];
    for (k, xk) in x.iter_mut().enumerate() {
        let mut m = a;
        for (row, &bi) in m.iter_mut().zip(&b) {
            if let Some(slot) = row.get_mut(k) {
                *slot = bi;
            }
        }
        *xk = det3(&m) / det;
    }
    Some(Point3::new(x[0], x[1], x[2]))
}

/// The offset of the homogeneous point `h` from the face's plane.
fn offset(h: &[f64; 4], face: &FacePlane) -> f64 {
    let n = face.normal;
    n.x * h[0] + n.y * h[1] + n.z * h[2] - n.dot(face.point - Point3::ORIGIN) * h[3]
}

/// `h` moved onto the face's plane along its normal, and a coordinate set exactly where the
/// normal is an axis (the pin's `snap`).
fn snap(h: &mut [f64; 4], face: &FacePlane) {
    let n = face.normal;
    let off = offset(h, face);
    h[0] -= off * n.x;
    h[1] -= off * n.y;
    h[2] -= off * n.z;
    let p = face.point - Point3::ORIGIN;
    let w = h[3];
    for (hc, (nc, pc)) in h
        .iter_mut()
        .take(3)
        .zip(n.to_array().into_iter().zip(p.to_array()))
    {
        if nc.abs() == 1.0 {
            *hc = pc * w;
        }
    }
}

/// A round's end at the corner, about the corner's vertex.
struct Rail {
    /// The end section and its derivative along the edge toward the corner.
    h0: Vec<[f64; 4]>,
    h1: Vec<[f64; 4]>,
    /// At `v = 0` and `v = 1`: the rail's end, its unit direction toward the corner and its
    /// speed.
    ends: [Point3; 2],
    dirs: [Vec3; 2],
    speeds: [f64; 2],
}

/// The polygon of the base points.
struct Domain {
    /// The base points in the axis plane.
    xi: Vec<P2>,
    /// At each, the field across the polygon's corner.
    sigma: Vec<P2>,
    /// Each setback patch's distance to its rails' crossings over its speed, at `v = 0` and 1.
    to_x: Vec<[f64; 2]>,
    centre: P2,
    rho: f64,
    /// The base points scaled: `(xi - centre) / rho`.
    scaled: Vec<P2>,
}

/// The corner's frame: the axis and two directions square to it.
pub(crate) struct Frame {
    pub e: Vec3,
    pub a1: Vec3,
    pub a2: Vec3,
}

/// The G1 fill of the rounds and planes of `sides`, in their cycle (module docs), within
/// `tolerance`, passing `holds` on the corner's side where it is given and lies over the base
/// points' polygon. Each degree tried is one unit of `work`, and each net certified one more.
///
/// # Errors
///
/// [`FillError::Planar`] where the corner has no such fill: its faces meet in no point, its
/// rounds are of both convexities, its rails run parallel or cross behind their ends, its base
/// points coincide, the fill folds, or no degree up to 9 is certified; [`FillError::Patch`]
/// for the limits; [`PlanarFillRefusal::RoundOffFaces`] for a round off its faces; a defect for fewer
/// than three sides.
pub(crate) fn graph_fill(
    sides: &[FillSide],
    tolerance: f64,
    holds: Option<Point3>,
    work: &mut Work<'_>,
) -> Result<GraphFill, FillError> {
    let n = sides.len();
    if n < 3 {
        return Err(defect("a fill of fewer than three rounds"));
    }
    // built and certified about the faces' common point: rounded to the corner's size, and a
    // face through it an axis plane exactly where it is one in the world
    let faces: Vec<FacePlane> = sides.iter().map(|s| s.face).collect();
    let o = common_point(&faces).ok_or_else(|| refuse(PlanarFillRefusal::NoCommonPoint))?;
    let local: Vec<FillSide> = sides
        .iter()
        .map(|s| FillSide {
            section: s
                .section
                .iter()
                .map(|&[x, y, z, w]| [x - w * o.x, y - w * o.y, z - w * o.z, w])
                .collect(),
            toward: s.toward,
            face: FacePlane {
                point: Point3::ORIGIN + (s.face.point - o),
                normal: s.face.normal,
            },
        })
        .collect();
    let face = |m: usize| -> Result<&FacePlane, FillError> {
        local
            .get(m % n)
            .map(|s| &s.face)
            .ok_or(defect("a fill's face"))
    };
    let rails = local
        .iter()
        .enumerate()
        .map(|(m, side)| rail(side, [face(m)?, face(m + 1)?], tolerance))
        .collect::<Result<Vec<_>, _>>()?;
    let e = certify::axis(&local).ok_or_else(|| refuse(PlanarFillRefusal::MixedConvexity))?;
    let frame = frame(e)?;
    let domain = domain(&rails, &frame, tolerance)?;
    let kernel = kernels(&domain)?;

    let held = holds.and_then(|p| domain.over(&frame, p - o));
    let points: Vec<bool> = local.iter().map(|s| s.section.len() == 1).collect();

    let mut top: Option<Vec<HomNet>> = None;
    for d in core::iter::once(TOP).chain(ACROSS..TOP) {
        work.unit()?;
        let patches = patches(&rails, &domain, &frame, d)?;
        let unknowns = monomials(d).count();
        let Some(AffineSolutions { origin, directions }) =
            on_faces(&patches, &local, &frame, unknowns)?
        else {
            continue;
        };
        if directions.is_empty() {
            continue;
        }
        let Ok(mut curv) = curvatures(&patches, e, DEPTH)? else {
            return Err(refuse(PlanarFillRefusal::MayFold));
        };
        // a patch at a sharp edge's end is bent as its quotients are (`certify`, module docs)
        for (c, _) in curv.iter_mut().zip(&points).filter(|(_, point)| **point) {
            let f = &mut c.fundamentals;
            for ((zero, per), k) in f
                .at_zero
                .iter_mut()
                .zip(&mut f.per_unknown)
                .zip(certify::POINT_ORDERS)
            {
                for t in core::iter::once(zero).chain(per) {
                    *t = certify::off_point(t, k)?.0;
                }
            }
        }
        let (gm, g) = energy(&patches, e, unknowns, &origin, &directions)?;
        let mut rows = SectorRows::new(&patches, &curv, &kernel, &origin, &directions, 1.0)?;
        if let Some((at, height)) = held {
            // the fill's height there, h, is linear in the unknowns: -h >= -height
            let powers: Vec<f64> = monomials(d)
                .map(|(a, b)| powi(at[0], a) * powi(at[1], b))
                .collect();
            let of = |y: &[f64]| powers.iter().zip(y).map(|(p, y)| p * y).sum::<f64>();
            rows.hold(
                directions.iter().map(|z| -of(z)).collect(),
                of(&origin) - height,
            );
        }
        // dual_qp fails only on dimensions or a table read past its end, both fixed by the
        // construction above; an infeasible or stalled programme is an outcome
        let solve = dual_qp(&gm, &g, &rows, QP_TOL).map_err(|_| defect("the fill's programme"))?;
        let t = match solve.outcome {
            QpOutcome::Solved(t) => t,
            QpOutcome::Infeasible { proven: true } if d == TOP => break,
            _ => continue,
        };
        let mut y = origin.clone();
        for (dir, &tf) in directions.iter().zip(&t) {
            for (yu, z) in y.iter_mut().zip(dir) {
                *yu += z * tf;
            }
        }
        // a face point the solve left off its face: this degree is not certified
        let Some(nets) = nets_at(&patches, &y, &local, &frame, tolerance)? else {
            continue;
        };
        let marks = certify::sides_on_planes(&local, &nets);
        if !certify::certified_convex_ending(&nets, &marks, &points, e, work)? {
            continue;
        }
        if d == TOP {
            top = Some(nets);
            continue;
        }
        return finish(nets, sides, o, d);
    }
    match top {
        Some(nets) => finish(nets, sides, o, TOP),
        None => Err(refuse(PlanarFillRefusal::NotCertified)),
    }
}

/// A side's round at its end (module docs): its section and that section moved along the
/// edge, their end columns on the faces within `tolerance` and snapped onto them.
fn rail(side: &FillSide, faces: [&FacePlane; 2], tolerance: f64) -> Result<Rail, FillError> {
    let mut h0 = side.section.clone();
    let t = side.toward;
    let mut h1: Vec<[f64; 4]> = h0
        .iter()
        .map(|&[.., w]| [w * t.x, w * t.y, w * t.z, 0.0])
        .collect();
    let q = h0.len().checked_sub(1).ok_or(defect("an empty section"))?;
    let mut ends = [Point3::ORIGIN; 2];
    let mut dirs = [Vec3::ZERO; 2];
    let mut speeds = [0.0; 2];
    for (k, face) in faces.into_iter().enumerate() {
        let col = if k == 0 { 0 } else { q };
        let w0 = h0.get(col).ok_or(defect("a section's end"))?[3];
        for h in [&mut h0, &mut h1] {
            let h = h.get_mut(col).ok_or(defect("a section's end"))?;
            if offset(h, face).abs() > tolerance * w0.abs().max(1.0) {
                return Err(refuse(PlanarFillRefusal::RoundOffFaces));
            }
            snap(h, face);
        }
        let (&a, &b) = (
            h0.get(col).ok_or(defect("a section's end"))?,
            h1.get(col).ok_or(defect("a section's end"))?,
        );
        let p = Point3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3]);
        let d = Vec3::new(
            (b[0] - p.x * b[3]) / a[3],
            (b[1] - p.y * b[3]) / a[3],
            (b[2] - p.z * b[3]) / a[3],
        );
        let speed = d.length();
        let (Some(end), Some(dir), Some(sp)) =
            (ends.get_mut(k), dirs.get_mut(k), speeds.get_mut(k))
        else {
            return Err(defect("a rail's end"));
        };
        *end = p;
        *dir = d.normalized().ok_or(defect("a rail's direction"))?.as_vec();
        *sp = speed;
    }
    Ok(Rail {
        h0,
        h1,
        ends,
        dirs,
        speeds,
    })
}

/// The frame of the axis `e` (the pin's choice of `a1`: the axis least along `e`).
pub(crate) fn frame(e: Vec3) -> Result<Frame, FillError> {
    let mut a1 = Vec3::new(1.0, 0.0, 0.0);
    if e.y.abs() < e.x.abs() && e.y.abs() <= e.z.abs() {
        a1 = Vec3::new(0.0, 1.0, 0.0);
    } else if e.z.abs() < e.x.abs() && e.z.abs() < e.y.abs() {
        a1 = Vec3::new(0.0, 0.0, 1.0);
    }
    let a1 = (a1 - e * a1.dot(e))
        .normalized()
        .ok_or(defect("the fill's frame"))?
        .as_vec();
    let a2 = e.cross(a1);
    Ok(Frame { e, a1, a2 })
}

impl Frame {
    pub(crate) fn in_plane(&self, v: Vec3) -> P2 {
        [v.dot(self.a1), v.dot(self.a2)]
    }
}

/// Where the rails `Pa + s Ta` and `Pb + t Tb` cross, least squares: `(s, t, X)`, `X` the
/// middle of the two nearest points. Refuses rails that run parallel or cross behind their
/// ends.
pub(super) fn rails_cross(
    pa: Point3,
    ta: Vec3,
    pb: Point3,
    tb: Vec3,
) -> Result<(f64, f64, Vec3), FillError> {
    let a11 = ta.dot(ta);
    let a12 = -ta.dot(tb);
    let a22 = tb.dot(tb);
    let d = pb - pa;
    let b1 = ta.dot(d);
    let b2 = -tb.dot(d);
    let det = a11 * a22 - a12 * a12;
    let crossing = det.abs() > 1.0e-12;
    if !crossing {
        return Err(refuse(PlanarFillRefusal::RailsParallel));
    }
    let s = (b1 * a22 - a12 * b2) / det;
    let t = (a11 * b2 - a12 * b1) / det;
    let ahead = s > 0.0 && t > 0.0;
    if !ahead {
        return Err(refuse(PlanarFillRefusal::RailsCrossBehind));
    }
    Ok((
        s,
        t,
        ((pa - Point3::ORIGIN) + ta * s + (pb - Point3::ORIGIN) + tb * t) * 0.5,
    ))
}

/// The base points, the fields across them and the rails' distances to their crossings
/// (module docs; the pin's spring curve on face `m`: the parabola of patch `m`'s rail end
/// `Pa`, patch `m - 1`'s `Pb` and their crossing `X`, its middle the base point).
fn domain(rails: &[Rail], frame: &Frame, tolerance: f64) -> Result<Domain, FillError> {
    let n = rails.len();
    let mut xi = vec![[0.0; 2]; n];
    let mut sigma = vec![[0.0; 2]; n];
    let mut to_x = vec![[0.0; 2]; n];
    for m in 0..n {
        let mp = (m + n - 1) % n;
        let (Some(ra), Some(rb)) = (rails.get(m), rails.get(mp)) else {
            return Err(defect("a fill's rails"));
        };
        let (pa, pb) = (ra.ends[0], rb.ends[1]);
        let (ta, tb) = (ra.dirs[0], rb.dirs[1]);
        let (s, t, x) = rails_cross(pa, ta, pb, tb)?;
        let mid = ((pa - Point3::ORIGIN) + (pb - Point3::ORIGIN)) * 0.5;
        let base = mid + (x - mid) * 0.5;
        let between = frame.in_plane(pa - pb);
        let (Some(xm), Some(sm), Some(tm), Some(tp)) = (
            xi.get_mut(m),
            sigma.get_mut(m),
            to_x.get_mut(m).map(|v| &mut v[0]),
            Some(s / ra.speeds[0]),
        ) else {
            return Err(defect("a base point"));
        };
        *xm = frame.in_plane(base);
        *sm = [between[0] * 0.5, between[1] * 0.5];
        *tm = tp;
        let before = to_x.get_mut(mp).ok_or(defect("a base point"))?;
        before[1] = t / rb.speeds[1];
    }
    // on a sharp edge the distances are only the speed the fill leaves its end with, along
    // the edge: two within the tolerance are one place
    for (x, _) in to_x.iter_mut().zip(rails).filter(|(_, r)| r.h0.len() == 1) {
        if (x[0] - x[1]).abs() <= tolerance {
            *x = [(x[0] + x[1]) * 0.5; 2];
        }
    }
    #[allow(clippy::cast_precision_loss)] // the count of a corner's rounds
    let nf = n as f64;
    let centre = xi
        .iter()
        .fold([0.0, 0.0], |c, p| [c[0] + p[0] / nf, c[1] + p[1] / nf]);
    let rho = xi.iter().fold(0.0_f64, |r, p| {
        r.max(fmath::hypot(p[0] - centre[0], p[1] - centre[1]))
    });
    let spread = rho > 0.0;
    if !spread {
        return Err(refuse(PlanarFillRefusal::BasePointsCoincide));
    }
    let scaled = xi
        .iter()
        .map(|p| [(p[0] - centre[0]) / rho, (p[1] - centre[1]) / rho])
        .collect();
    Ok(Domain {
        xi,
        sigma,
        to_x,
        centre,
        rho,
        scaled,
    })
}

/// `x` to the power `n`.
fn powi(x: f64, n: usize) -> f64 {
    (0..n).fold(1.0, |p, _| p * x)
}

impl Domain {
    /// The point `p` (about the faces' common point) in the scaled axis plane and its height
    /// along the axis, where it lies over the polygon of the base points.
    fn over(&self, frame: &Frame, p: Vec3) -> Option<(P2, f64)> {
        let [x, y] = frame.in_plane(p);
        let at = [
            (x - self.centre[0]) / self.rho,
            (y - self.centre[1]) / self.rho,
        ];
        let next = self.scaled.iter().cycle().skip(1);
        let mut turns = self
            .scaled
            .iter()
            .zip(next)
            .map(|(a, b)| (b[0] - a[0]) * (at[1] - a[1]) - (b[1] - a[1]) * (at[0] - a[0]));
        let first = turns.next()?;
        let inside = first != 0.0 && turns.all(|t| t * first > 0.0);
        inside.then(|| (at, p.dot(frame.e)))
    }
}

/// Each patch's singular direction: none for a setback patch; for interior part `q` the
/// direction, in its own `(s, t)`, of the field `sigma` at its base point (its `(1, 1)`),
/// where `F`'s Hessian is forced singular by the faces' conditions.
fn kernels(domain: &Domain) -> Result<Vec<Option<f64>>, FillError> {
    let n = domain.scaled.len();
    let mut out = vec![None; n];
    for q in 0..n {
        let at = |k: usize| {
            domain
                .scaled
                .get(k % n)
                .copied()
                .ok_or(defect("a base point"))
        };
        let (bq, bprev, bnext) = (at(q)?, at(q + n - 1)?, at(q + 1)?);
        let ds = [(bq[0] - bprev[0]) * 0.5, (bq[1] - bprev[1]) * 0.5];
        let dt = [(bq[0] - bnext[0]) * 0.5, (bq[1] - bnext[1]) * 0.5];
        let det = ds[0] * dt[1] - ds[1] * dt[0];
        let crossing = det.abs() > 0.0;
        if !crossing {
            return Err(refuse(PlanarFillRefusal::BaseSidesParallel));
        }
        let sq = *domain.sigma.get(q).ok_or(defect("a base field"))?;
        let a = (sq[0] * dt[1] - sq[1] * dt[0]) / det;
        let b = (ds[0] * sq[1] - ds[1] * sq[0]) / det;
        let pi = core::f64::consts::PI;
        let mut th = fmath::atan2(b, a);
        if th < 0.0 {
            th += pi;
        }
        if th >= pi {
            th -= pi;
        }
        out.push(Some(th));
    }
    Ok(out)
}

/// The fill's patches at degree `d` (module docs): the setback patches, then the interior
/// parts, each with every monomial's share of its heights.
#[allow(clippy::too_many_lines)] // the pin's one construction
fn patches(
    rails: &[Rail],
    domain: &Domain,
    frame: &Frame,
    d: usize,
) -> Result<Vec<AffinePatch>, FillError> {
    let n = rails.len();
    let mono: Vec<(usize, usize)> = monomials(d).collect();
    let mut out = Vec::with_capacity(2 * n);
    let at = |v: &[P2], k: usize| v.get(k % n).copied().ok_or(defect("a base point"));
    #[allow(clippy::cast_precision_loss)] // 3
    let across = ACROSS as f64;
    for (m, rail) in rails.iter().enumerate() {
        let q = rail.h0.len().saturating_sub(1);
        let qv = (q + 1).max(d);
        let to_x = *domain.to_x.get(m).ok_or(defect("a rail's crossing"))?;
        // rows 0 and 1: the round's, at the speed lambda (linear across) off it
        let lam =
            Bernstein2::new(0, 1, vec![to_x[0] / across, to_x[1] / across]).map_err(algebra)?;
        let row0 = raised(&rail.h0, qv)?;
        // a sharp edge's rails are the edge itself: where they are met at one place the row is
        // one point too, exactly
        let one_crossing = rail.h0.len() == 1 && to_x[0] == to_x[1];
        let mut moved = vec![[0.0; 4]; qv + 1];
        for c in 0..4 {
            let part: Vec<f64> = rail
                .h1
                .iter()
                .map(|h| h.get(c).copied().unwrap_or(0.0))
                .collect();
            let s1 = Bernstein2::new(0, q, part)
                .and_then(|s| s.mul(&lam))
                .and_then(|s| s.elevate(0, qv))
                .map_err(algebra)?;
            for (slot, &x) in moved.iter_mut().zip(s1.coefficients()) {
                if let Some(slot) = slot.get_mut(c) {
                    *slot = x;
                }
            }
        }
        if one_crossing && let Some(&first) = moved.first() {
            moved.fill(first);
        }
        let row1: Vec<[f64; 4]> = row0
            .iter()
            .zip(&moved)
            .map(|(a, b)| [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]])
            .collect();
        // rows 2 and 3: F's projection along side m and its derivative along the field
        let (x0, x1) = (at(&domain.xi, m)?, at(&domain.xi, m + 1)?);
        let d0 = at(&domain.sigma, m)?;
        let s1n = at(&domain.sigma, m + 1)?;
        let d1 = [-s1n[0], -s1n[1]];
        let mut row2 = vec![[0.0, 0.0, 0.0, 1.0]; qv + 1];
        let mut row3 = vec![[0.0, 0.0, 0.0, 1.0]; qv + 1];
        for (c, (da1, da2)) in frame
            .a1
            .to_array()
            .into_iter()
            .zip(frame.a2.to_array())
            .enumerate()
        {
            let sp = line([x0[0] * da1 + x0[1] * da2, x1[0] * da1 + x1[1] * da2])?;
            let sdp = line([d0[0] * da1 + d0[1] * da2, d1[0] * da1 + d1[1] * da2])?;
            let s3 = sp.elevate(0, qv).map_err(algebra)?;
            let sde = sdp.elevate(0, qv).map_err(algebra)?;
            for ((r2, r3), (&v, &dv)) in row2
                .iter_mut()
                .zip(row3.iter_mut())
                .zip(s3.coefficients().iter().zip(sde.coefficients()))
            {
                if let (Some(a), Some(b)) = (r2.get_mut(c), r3.get_mut(c)) {
                    *b = v;
                    *a = v + dv / across;
                }
            }
        }
        let mut pts = Vec::with_capacity((ACROSS + 1) * (qv + 1));
        for row in [row0, row1, row2, row3] {
            pts.extend(row);
        }
        // h's monomials along the side (scaled) and along the field (over rho)
        let (bm, bn) = (at(&domain.scaled, m)?, at(&domain.scaled, m + 1)?);
        let rho = domain.rho;
        let (px, py) = (
            powers(&line([bm[0], bn[0]])?, d)?,
            powers(&line([bm[1], bn[1]])?, d)?,
        );
        let (sdx, sdy) = (
            line([d0[0] / rho, d1[0] / rho])?,
            line([d0[1] / rho, d1[1] / rho])?,
        );
        let mut shares = Vec::with_capacity(mono.len());
        for (j, &(a, b)) in mono.iter().enumerate() {
            let v0 = product(&px, &py, a, b)?.elevate(0, qv).map_err(algebra)?;
            let mut v1 = Bernstein2::constant(0.0);
            #[allow(clippy::cast_precision_loss)] // a monomial's exponents, at most 9
            for (k, field, (ka, kb)) in [(a, &sdx, (1, 0)), (b, &sdy, (0, 1))] {
                if k == 0 {
                    continue;
                }
                let t = product(&px, &py, a - ka, b - kb)?
                    .mul(field)
                    .map_err(algebra)?;
                v1 = v1.add_scaled(&t, k as f64).map_err(algebra)?;
            }
            let v1 = v1.elevate(0, qv).map_err(algebra)?;
            let mut z = vec![0.0; (ACROSS + 1) * (qv + 1)];
            for (jj, (&v, &dv)) in v0.coefficients().iter().zip(v1.coefficients()).enumerate() {
                if let Some(slot) = z.get_mut((ACROSS - 1) * (qv + 1) + jj) {
                    *slot = v + dv / across;
                }
                if let Some(slot) = z.get_mut(ACROSS * (qv + 1) + jj) {
                    *slot = v;
                }
            }
            shares.push((j, Bernstein2::new(ACROSS, qv, z).map_err(algebra)?));
        }
        out.push(AffinePatch {
            base: HomNet {
                p: ACROSS,
                q: qv,
                pts,
            },
            shares,
        });
    }
    for q in 0..n {
        // interior part q: (0, 0) the centre, (0, 1) the middle of side q - 1, (1, 0) the
        // middle of side q, (1, 1) the base point q
        let (bq, bnext, bprev) = (
            at(&domain.scaled, q)?,
            at(&domain.scaled, q + 1)?,
            at(&domain.scaled, q + n - 1)?,
        );
        let mq = [(bq[0] + bnext[0]) * 0.5, (bq[1] + bnext[1]) * 0.5];
        let mp = [(bq[0] + bprev[0]) * 0.5, (bq[1] + bprev[1]) * 0.5];
        let bilinear = |c: [f64; 4]| Bernstein2::new(1, 1, c.to_vec()).map_err(algebra);
        let sx = bilinear([0.0, mp[0], mq[0], bq[0]])?;
        let sy = bilinear([0.0, mp[1], mq[1], bq[1]])?;
        let (sxd, syd) = (
            sx.elevate(d, d).map_err(algebra)?,
            sy.elevate(d, d).map_err(algebra)?,
        );
        let pts = sxd
            .coefficients()
            .iter()
            .zip(syd.coefficients())
            .map(|(&x, &y)| {
                let xi1 = domain.centre[0] + domain.rho * x;
                let xi2 = domain.centre[1] + domain.rho * y;
                let p = frame.a1 * xi1 + frame.a2 * xi2;
                [p.x, p.y, p.z, 1.0]
            })
            .collect();
        let (px, py) = (powers(&sx, d)?, powers(&sy, d)?);
        let shares = mono
            .iter()
            .enumerate()
            .map(|(j, &(a, b))| {
                let z = product(&px, &py, a, b)?.elevate(d, d).map_err(algebra)?;
                Ok((j, z))
            })
            .collect::<Result<_, FillError>>()?;
        out.push(AffinePatch {
            base: HomNet { p: d, q: d, pts },
            shares,
        });
    }
    Ok(out)
}

/// The places of a setback patch's net, of degree `q` along its side, that lie on a face: in
/// its rows 2 and 3, the first two columns on the first face (`false`), the last two on the
/// second.
fn face_places(q: usize) -> impl Iterator<Item = (usize, bool)> {
    (ACROSS - 1..=ACROSS).flat_map(move |i| {
        (0..2).flat_map(move |c| {
            let row = i * (q + 1);
            [(row + c, false), (row + q - c, true)]
        })
    })
}

/// The heights that put every setback patch's face columns on their planes: every solution
/// (`None` where none is, within `1e-9` of the conditions' size).
fn on_faces(
    patches: &[AffinePatch],
    local: &[FillSide],
    frame: &Frame,
    unknowns: usize,
) -> Result<Option<AffineSolutions>, FillError> {
    let n = local.len();
    let (mut a, mut b) = (Vec::new(), Vec::new());
    for (m, patch) in patches.iter().take(n).enumerate() {
        for (idx, high) in face_places(patch.base.q) {
            let side = local
                .get((m + usize::from(high)) % n)
                .ok_or(defect("a fill's face"))?;
            let h = patch.base.pts.get(idx).ok_or(defect("a face place"))?;
            let ne = side.face.normal.dot(frame.e);
            let mut row = vec![0.0; unknowns];
            for (u, z) in &patch.shares {
                let zc = z.coefficients().get(idx).copied().unwrap_or(0.0);
                if let Some(slot) = row.get_mut(*u) {
                    *slot += zc * ne;
                }
            }
            a.extend(row);
            b.push(-offset(h, &side.face));
        }
    }
    let size = b.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let a = Matrix::from_row_major(b.len(), unknowns, a)
        .map_err(|_| defect("the fill's conditions"))?;
    Ok(affine_solutions(&a, &b, 1.0e-9 * (1.0 + size)))
}

/// The bending energy as a programme in the free unknowns: `G = 2 B'B` (with a least nudge
/// where it leaves a direction free: the energy only chooses) and `g = 2 B'c`, for the energy
/// `|B t + c|^2` of the heights `origin + sum_f t_f directions[f]` (the pin's eight Gauss
/// points each way, `R_uu^2 + 2 R_uv^2 + R_vv^2`).
fn energy(
    patches: &[AffinePatch],
    e: Vec3,
    unknowns: usize,
    origin: &[f64],
    directions: &[Vec<f64>],
) -> Result<(Matrix, Vec<f64>), FillError> {
    let free = directions.len();
    let mut gm = vec![0.0; free * free];
    let mut g = vec![0.0; free];
    let ec = e.to_array();
    let mut ae = vec![0.0; unknowns];
    for patch in patches {
        let column = |c: usize| -> Vec<f64> {
            patch
                .base
                .pts
                .iter()
                .map(|h| h.get(c).copied().unwrap_or(0.0))
                .collect()
        };
        let weights = column(3);
        let fixed = [column(0), column(1), column(2)];
        for (u, wu) in GAUSS {
            let bu = basis(patch.base.p, u);
            for (v, wv) in GAUSS {
                let bv = basis(patch.base.q, v);
                let jets = Jets::new(&bu, &bv, &weights);
                let s = sqrt(wu * wv);
                let base: Vec<[f64; 3]> = fixed.iter().map(|c| jets.second(c)).collect();
                let shares: Vec<(usize, [f64; 3])> = patch
                    .shares
                    .iter()
                    .map(|(k, z)| (*k, jets.second(z.coefficients())))
                    .collect();
                for (&e_c, b) in ec.iter().zip(&base) {
                    for (k, f) in [s, core::f64::consts::SQRT_2 * s, s]
                        .into_iter()
                        .enumerate()
                    {
                        // a row of the energy: e0 + ae . y
                        let e0 = f * b.get(k).copied().unwrap_or(0.0);
                        ae.fill(0.0);
                        for (u, z) in &shares {
                            if let Some(slot) = ae.get_mut(*u) {
                                *slot += f * e_c * z.get(k).copied().unwrap_or(0.0);
                            }
                        }
                        // over the free unknowns: B row and c
                        let dot = |x: &[f64]| ae.iter().zip(x).map(|(a, b)| a * b).sum::<f64>();
                        let cv = e0 + dot(origin);
                        let brow: Vec<f64> = directions.iter().map(|d| dot(d)).collect();
                        for (a, &ba) in brow.iter().enumerate() {
                            if let Some(slot) = g.get_mut(a) {
                                *slot += 2.0 * ba * cv;
                            }
                            for (bb_i, &bb) in brow.iter().enumerate().skip(a) {
                                if let Some(slot) = gm.get_mut(a * free + bb_i) {
                                    *slot += 2.0 * ba * bb;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    let mut trace = 0.0;
    for a in 0..free {
        for b in a + 1..free {
            let x = gm.get(a * free + b).copied().unwrap_or(0.0);
            if let Some(slot) = gm.get_mut(b * free + a) {
                *slot = x;
            }
        }
        trace += gm.get(a * free + a).copied().unwrap_or(0.0);
    }
    #[allow(clippy::cast_precision_loss)] // the count of free unknowns
    let nudge = 1.0e-12 * trace / free as f64;
    for a in 0..free {
        if let Some(slot) = gm.get_mut(a * free + a) {
            *slot += nudge;
        }
    }
    let gm = Matrix::from_row_major(free, free, gm).map_err(|_| defect("the fill's energy"))?;
    Ok((gm, g))
}

/// The nets at the heights `y`, each setback patch's face points snapped exactly onto their
/// planes; `None` where one stands off by more than the tolerance (that degree is not
/// certified).
fn nets_at(
    patches: &[AffinePatch],
    y: &[f64],
    local: &[FillSide],
    frame: &Frame,
    tolerance: f64,
) -> Result<Option<Vec<HomNet>>, FillError> {
    let n = local.len();
    let mut nets = patches
        .iter()
        .map(|p| p.net(y, frame.e))
        .collect::<Result<Vec<_>, _>>()?;
    for (m, net) in nets.iter_mut().take(n).enumerate() {
        for (idx, high) in face_places(net.q) {
            let side = local
                .get((m + usize::from(high)) % n)
                .ok_or(defect("a fill's face"))?;
            let h = net.pts.get_mut(idx).ok_or(defect("a face place"))?;
            if offset(h, &side.face).abs() > tolerance * h[3] {
                return Ok(None);
            }
            snap(h, &side.face);
        }
    }
    Ok(Some(nets))
}

/// The fill moved back to the world, its face points snapped onto the world's planes.
fn finish(
    mut nets: Vec<HomNet>,
    sides: &[FillSide],
    o: Point3,
    degree: usize,
) -> Result<GraphFill, FillError> {
    let n = sides.len();
    for net in &mut nets {
        for h in &mut net.pts {
            h[0] += h[3] * o.x;
            h[1] += h[3] * o.y;
            h[2] += h[3] * o.z;
        }
    }
    for (m, net) in nets.iter_mut().take(n).enumerate() {
        for (idx, high) in face_places(net.q) {
            let side = sides
                .get((m + usize::from(high)) % n)
                .ok_or(defect("a fill's face"))?;
            let h = net.pts.get_mut(idx).ok_or(defect("a face place"))?;
            snap(h, &side.face);
        }
    }
    let surfaces = nets.iter().map(HomNet::surface).collect::<Result<_, _>>()?;
    Ok(GraphFill {
        nets,
        surfaces,
        degree,
    })
}

#[cfg(test)]
mod tests;
