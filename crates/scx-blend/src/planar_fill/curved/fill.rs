// Written for solidcorex. Apache-2.0.
//! The G1 fill of a setback corner beside curved faces (#2343; the pin's `curved.rs`
//! `graph_g1_curved`, the fork's `sm_SbGraphG1Curved`, tangency-labs/smlib 37c9e1d): the
//! planar graph fill ([`super::super::graph`]) with its springs on the faces, its convexity
//! the owner's ruling (a) and its certificate exact along the faces (module docs of
//! [`super`]).
//!
//! **Layout.** As between planes: a setback patch per round, its rows 0 and 1 the round's end
//! section and that section moved along the round at its speed off it, its last two rows the
//! interior map `F` along the polygon's side and its field there; `n` interior parts, the
//! pieces of `F`. A setback patch is of degree `Nc = max(spring halves' degrees) + 3` across
//! and `qv = max(q + 1, d, 5)` along its side, `d` the degree of `F`'s height.
//!
//! **The columns on the faces.** Column 0 (and `qv`) is the spring's half from the round's
//! rail end to the base point, matched to the round there ([`match_side`]); column 1 (and
//! `qv - 1`) is G1 to the face along it by construction: it differs from the half by
//! `alpha T1 + beta T2 + gamma H` (Hahn's connecting functions, `T1`, `T2` the face's partials
//! along the half), the unknowns `alpha`, `beta`, `gamma` the solutions of its end rows' (the
//! round's rows and the interior map's projection and weight), the rest of the column as
//! near its interpolated rows as they allow (least squares, nudged `1e-9`). Their heights at
//! the last two rows are the interior map's: linear conditions on its heights. The middle
//! rows' heights (rows `2 ..= Nc - 2` of columns `2 ..= qv - 2`) are free.
//!
//! **Shaped and certified.** The energy is the planar fill's at its Gauss points and the
//! net's own thin-plate energy ([`fairness_rows`]); the sector rows are ruling (a)'s
//! `w^3 (l, m, n) + |k| o J` (`J` the projection's first form, `k` the least of its faces'
//! and its round's normal curvatures on the fill's side, [`round_row_k`]), held `1e-12`
//! times the corner's `Strict` factor of their scale inside. Each patch of the solved nets is
//! certified: `o` one-signed (`s`); beside a face where `k < 0` a setback patch by the faces'
//! normal field ([`no_more_concave`]); else `s C11`, `s C22` and `C11 C22 - C12^2` not
//! negative, `C = w^3 (l, m, n) + |k| o J` where `k < 0` and `(l, m, n)` where not. Every sign
//! is decided outside its own rounding ([`certified_sign`]). Then each net never turns back
//! and each patch is proved inside every face (exactly, as `containment_curved`; the pin's
//! control point test `net_contained` is weaker). The degree is 9 at every corner, as
//! between planes; not certified there: [`PlanarFillRefusal::NotCertified`].
//!
//! **The rounds' jets** come in closed form from the round itself (`curved_rounds` in
//! [`crate::fill`]), not from its NURBS as the pin's `round_jets` takes them.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_algo::bernstein::{Bernstein2, Bounded, Nonneg};
use scx_num::dense::{AffineSolutions, affine_solutions, least_squares};
use scx_num::fmath;
use scx_num::matrix::Matrix;
use scx_num::qp::{QpOutcome, add, dot, dual_qp_from};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::net_turns_back;

use super::super::affine::{AffineFundamentals, AffinePatch, multiplying};
use super::super::graph::{DEPTH, Frame, GraphFill, frame};
use super::super::sector::{Curvatures, SectorRows};
use super::super::{
    GAUSS, HomNet, Jets, PlanarFillRefusal, Work, algebra, basis, bilinear_quad, central_quads,
    combine, count_of, line, monomials, powers, product, programme, solving,
};
use super::rows::hom_at;
use super::{
    Side, Strict, certified_sign, fairness_rows, first_form, geometric_rows, line_spine,
    match_side, no_more_concave, round_row_k, why,
};
use crate::corner::curved::certify::{CurvedFillWhy, inside};
use crate::corner::curved::distance;
use crate::corner::quadric_ball::Quadric;
use crate::fill::{FillError, defect};
use crate::planar_fill::certify::fundamentals;
use crate::setback::spring_on::{CurvedFace, SpringFace, spring_halves};

/// The degree of `F`'s height, at every corner (module docs).
// perf: beside a cylinder a corner builds 4 to 5 times slower than at the least certified degree
// (83 to 120 ms before, 417 to 602 now, PF8801): the programme's rows and the certificate's halvings
// grow with the degree. The jump between degrees is what that buys off.
const DEGREE: usize = 9;
/// The programme's tolerance (the pin's).
const QP_TOL: f64 = 1.0e-13;
/// The least degree of a setback patch along its side (the pin's).
const LEAST_ALONG: usize = 5;

/// A 2D point of the axis plane.
type P2 = [f64; 2];

/// A face at the corner: its surface, the normal out of the material, and that normal at the
/// corner's vertex.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FillFace {
    pub form: Quadric,
    pub normal: Vec3,
}

impl FillFace {
    /// The face moved by `-by`: its point `x` is `x - by`.
    fn shifted(self, by: Vec3) -> Self {
        Self {
            form: self.form.moved(by * -1.0),
            normal: self.normal,
        }
    }

    /// The signed distance of `p`, positive out of the material (the pin's `Face::distance`).
    fn distance(&self, p: Point3) -> f64 {
        distance(&self.form, p - Point3::ORIGIN)
    }

    fn is_plane(&self) -> bool {
        matches!(self.form, Quadric::Plane { .. })
    }

    /// The face as its springs are made on it.
    fn spring(&self) -> SpringFace {
        match self.form {
            Quadric::Plane { o, n } => SpringFace::Plane {
                point: Point3::ORIGIN + o,
                normal: n,
            },
            Quadric::Round { o, z, r, k, .. } => SpringFace::Curved(CurvedFace::Round {
                origin: Point3::ORIGIN + o,
                axis: z,
                radius: r,
                slope: k,
            }),
            Quadric::Sphere { o, r, .. } => SpringFace::Curved(CurvedFace::Sphere {
                centre: Point3::ORIGIN + o,
                radius: r,
            }),
        }
    }

    /// `1` where the material is inside the quadric, `-1` outside (the pin's `side`).
    fn side(&self) -> f64 {
        match self.form {
            Quadric::Plane { .. } => 1.0,
            Quadric::Round { sign, .. } | Quadric::Sphere { sign, .. } => sign,
        }
    }
}

/// What the curved fill is built from (the pin's `CurvedInput`), in the corner's cycle.
pub(crate) struct CurvedInput<'a> {
    /// Face `m`: the face round `m`'s end section starts on, round `m - 1`'s ends on.
    pub faces: &'a [FillFace],
    /// Round `m`'s jets at its end, to order 2 (`j0` its end section from face `m` to face
    /// `m + 1`, `j1`, `j2` its homogeneous derivatives along by its rails' mean arc length,
    /// toward the corner), world coordinates.
    pub jets: &'a [[Vec<[f64; 4]>; 3]],
    /// The tolerance a rail end is on its face within.
    pub tol: f64,
    /// Whether the certificate must hold by more than its rounding (the growth's trial).
    pub margin: bool,
}

/// A homogeneous point's Euclidean point.
fn pt(h: [f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// `a + s b`, componentwise.
fn axpy(a: [f64; 4], s: f64, b: [f64; 4]) -> [f64; 4] {
    [
        a[0] + s * b[0],
        a[1] + s * b[1],
        a[2] + s * b[2],
        a[3] + s * b[3],
    ]
}

fn dot4(a: [f64; 4], b: [f64; 4]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

/// Component `c` of a homogeneous Bezier curve as a polynomial along `v`.
fn comp(row: &[[f64; 4]], c: usize) -> Result<Bernstein2, FillError> {
    let n = row.len().checked_sub(1).ok_or(defect("an empty row"))?;
    let coefficients = row
        .iter()
        .map(|h| h.get(c).copied().ok_or(defect("a homogeneous point")))
        .collect::<Result<Vec<f64>, FillError>>()?;
    Bernstein2::new(0, n, coefficients).map_err(algebra)
}

/// A homogeneous Bezier curve raised to degree `to`.
fn raise(row: &[[f64; 4]], to: usize) -> Result<Vec<[f64; 4]>, FillError> {
    let mut out = vec![[0.0; 4]; to + 1];
    for c in 0..4 {
        let up = comp(row, c)?.elevate(0, to).map_err(algebra)?;
        for (slot, &x) in out.iter_mut().zip(up.coefficients()) {
            if let Some(s) = slot.get_mut(c) {
                *s = x;
            }
        }
    }
    Ok(out)
}

fn get<T: Copy>(v: &[T], i: usize) -> Result<T, FillError> {
    v.get(i).copied().ok_or(defect("a curved fill's table"))
}

/// A round's end at the corner in the fill's frame.
struct RoundEnd {
    /// Its end section and derivative across it from its geometry ([`geometric_rows`]).
    h0: Vec<[f64; 4]>,
    h1: Vec<[f64; 4]>,
    /// At columns 0 and `q`: the rail's end and its unit direction toward the corner.
    ends: [Point3; 2],
    dirs: [Vec3; 2],
}

/// The fill's polygon and its setback patches' fixed columns.
struct Ring {
    rounds: Vec<RoundEnd>,
    /// Per setback patch, the spring half at its column 0 and at its column `qv`.
    sides: Vec<[Side; 2]>,
    /// The base points in the axis plane, the fields there.
    xi: Vec<P2>,
    fields: Vec<[P2; 2]>,
    centre: P2,
    rho: f64,
    scaled: Vec<P2>,
}

/// The curved fill of `input` (module docs). The fill is one unit of `work`, and its programme
/// what that charges ([`dual_qp_from`]).
///
/// `like`: the rows that held the fills of this corner at other setbacks, empty at the first. Their
/// programmes have the same rows at the same slots and nearly the same coefficients, so a solve
/// from them takes a part of the steps. This fill's join them.
///
/// # Errors
///
/// [`FillError::Planar`] where the corner has no such fill (its rounds of both convexities,
/// a round off its faces, its base points together, a fold, or it is not certified);
/// [`FillError::Curved`] for a round or a spring the fill cannot take; a defect for fewer
/// than three rounds or tables that do not match.
pub(crate) fn curved_fill(
    input: &CurvedInput<'_>,
    like: &mut Vec<usize>,
    work: &mut Work<'_>,
) -> Result<GraphFill, FillError> {
    let n = input.jets.len();
    if n < 3 || input.faces.len() != n {
        return Err(defect("a curved fill of fewer than three rounds"));
    }
    let tol = input.tol;
    // the frame about the rails' ends' centre (rounding of the corner's size, not its place)
    let mut o = Vec3::ZERO;
    let mut count = 0.0;
    for [j0, ..] in input.jets {
        for h in [j0.first(), j0.last()] {
            o += pt(*h.ok_or(defect("an empty row"))?) - Point3::ORIGIN;
            count += 1.0;
        }
    }
    o *= 1.0 / count;
    let mut size = 0.0_f64;
    for [j0, ..] in input.jets {
        for h in [j0.first(), j0.last()] {
            let p = pt(*h.ok_or(defect("an empty row"))?) - Point3::ORIGIN;
            size = size.max((p - o).length());
        }
    }
    if !(size > 0.0) {
        return Err(why(CurvedFillWhy::RailEndsCoincide));
    }
    let strict = Strict {
        factor: 1.0 + o.length() / size,
        world: o.length(),
        margin: input.margin,
    };
    let shift = |h: [f64; 4]| {
        [
            h[0] - h[3] * o.x,
            h[1] - h[3] * o.y,
            h[2] - h[3] * o.z,
            h[3],
        ]
    };
    // jets' derivatives move with no weight change: the shift of a derivative row is its
    // weight's derivative times o
    let raw: Vec<[Vec<[f64; 4]>; 3]> = input
        .jets
        .iter()
        .map(|j| j.clone().map(|row| row.into_iter().map(shift).collect()))
        .collect();
    let faces: Vec<FillFace> = input.faces.iter().map(|f| f.shifted(o)).collect();
    let face = |m: usize| -> Result<&FillFace, FillError> {
        faces.get(m % n).ok_or(defect("a curved fill's face"))
    };

    // each round's end section and its derivative across it from its geometry
    let mut rounds = Vec::with_capacity(n);
    for (m, [j0, j1, _]) in raw.iter().enumerate() {
        let [h0, h1] = geometric_rows(j0, j1, m)?;
        let q = h0.len().checked_sub(1).ok_or(defect("an empty row"))?;
        let mut ends = [Point3::ORIGIN; 2];
        let mut dirs = [Vec3::ZERO; 2];
        for e in 0..2 {
            let col = if e == 0 { 0 } else { q };
            let (a, b) = (get(&h0, col)?, get(&h1, col)?);
            let p = pt(a);
            if face(m + e)?.distance(p).abs() > tol {
                return Err(FillError::Planar(PlanarFillRefusal::RoundOffFaces));
            }
            let t = Vec3::new(
                (b[0] - p.x * b[3]) / a[3],
                (b[1] - p.y * b[3]) / a[3],
                (b[2] - p.z * b[3]) / a[3],
            );
            let (Some(end), Some(dir)) = (ends.get_mut(e), dirs.get_mut(e)) else {
                return Err(defect("a rail's end"));
            };
            *end = p;
            *dir = t
                .normalized()
                .ok_or_else(|| why(CurvedFillWhy::RailTurnsBack { round: m }))?
                .as_vec();
        }
        rounds.push(RoundEnd { h0, h1, ends, dirs });
    }
    // convex or concave, and the axis e into the convex side
    let mut sum = Vec3::ZERO;
    let mut convex = 0;
    for (m, round) in rounds.iter().enumerate() {
        let f = face(m)?;
        sum += f.normal;
        let side = if f.distance(pt(hom_at(&round.h0, 0.5)?)) < 0.0 {
            1
        } else {
            -1
        };
        if convex != 0 && side != convex {
            return Err(FillError::Planar(PlanarFillRefusal::MixedConvexity));
        }
        convex = side;
    }
    let e = (sum * if convex > 0 { -1.0 } else { 1.0 })
        .normalized()
        .ok_or_else(|| why(CurvedFillWhy::NoAxis))?
        .as_vec();
    let frame = frame(e)?;

    // each round's least normal curvature along its end row (the rounds' part of k)
    let mut round_k = vec![0.0; n];
    for (r, (rk, jets)) in round_k.iter_mut().zip(&raw).enumerate() {
        let [j0, j1, j2] = jets;
        let mut plane_end = [false, false];
        let mut ends = [Point3::ORIGIN; 2];
        let mut at = [None; 2];
        for (k, (end, (plane, slot))) in ends
            .iter_mut()
            .zip(plane_end.iter_mut().zip(at.iter_mut()))
            .enumerate()
        {
            let h = if k == 0 { j0.first() } else { j0.last() };
            *end = pt(*h.ok_or(defect("an empty row"))?);
            for f in &faces {
                if f.distance(*end).abs() <= tol {
                    *slot = Some(*f);
                    *plane = f.is_plane();
                }
            }
        }
        let line = match at {
            [Some(a), Some(b)] => line_spine([a.spring(), b.spring()], ends, j0, tol)?,
            _ => false,
        };
        *rk = round_row_k([j0, j1, j2], e, plane_end, line, r)?;
    }

    // the spring curves per face m: patch m's half (its column 0) and patch m - 1's (its
    // column qv), matched to their rounds and to the interior map; the faces' curvature
    // bounds on the fill's convex side (ruling (a))
    let mut face_k = vec![0.0; n];
    let mut halves: Vec<[Option<Side>; 2]> = vec![[None, None]; n];
    let mut xi = vec![[0.0; 2]; n];
    for m in 0..n {
        let mp = (m + n - 1) % n;
        let f = *face(m)?;
        let (ra, rb) = (
            rounds.get(m).ok_or(defect("a round"))?,
            rounds.get(mp).ok_or(defect("a round"))?,
        );
        let spring = spring_halves(f.spring(), ra.ends[0], ra.dirs[0], rb.ends[1], -rb.dirs[1])
            .map_err(|w| why(CurvedFillWhy::NoSpring { face: m, why: w }))?;
        if !f.is_plane() && ((f.side() < 0.0) == (convex > 0)) {
            let fk = face_k.get_mut(m).ok_or(defect("a face's bound"))?;
            *fk = match f.form {
                Quadric::Round { o, z, r, k, .. } if k != 0.0 => {
                    let mut hmin = f64::INFINITY;
                    for half in &spring {
                        for &h in &half.curve {
                            hmin = hmin.min((pt(h) - (Point3::ORIGIN + o)).dot(z));
                        }
                    }
                    let rho = r + k * hmin;
                    if !(rho > 0.0) {
                        return Err(why(CurvedFillWhy::ConeApex { face: m }));
                    }
                    -1.0 / (rho * sqrt(1.0 + k * k))
                }
                Quadric::Round { r, .. } | Quadric::Sphere { r, .. } => -1.0 / r,
                Quadric::Plane { .. } => 0.0,
            };
        }
        let [from_p, from_q] = &spring;
        let q = |r: &RoundEnd| r.h0.len() - 1;
        let s0 = match_side(from_p, get(&ra.h0, 0)?, get(&ra.h1, 0)?, 2 * m)?;
        let s1 = match_side(from_q, get(&rb.h0, q(rb))?, get(&rb.h1, q(rb))?, 2 * m + 1)?;
        *xi.get_mut(m).ok_or(defect("a base point"))? = frame.in_plane(s0.base - Point3::ORIGIN);
        halves.get_mut(m).ok_or(defect("a side"))?[0] = Some(s0);
        halves.get_mut(mp).ok_or(defect("a side"))?[1] = Some(s1);
    }
    let sides: Vec<[Side; 2]> = halves
        .into_iter()
        .map(|[a, b]| Some([a?, b?]))
        .collect::<Option<_>>()
        .ok_or(defect("a patch's sides"))?;
    #[allow(clippy::cast_precision_loss)] // the count of a corner's rounds
    let nf = n as f64;
    let centre = xi
        .iter()
        .fold([0.0, 0.0], |c, p| [c[0] + p[0] / nf, c[1] + p[1] / nf]);
    let rho = xi.iter().fold(0.0_f64, |r, p| {
        r.max(sqrt(
            (p[0] - centre[0]) * (p[0] - centre[0]) + (p[1] - centre[1]) * (p[1] - centre[1]),
        ))
    });
    if !(rho > 0.0) {
        return Err(FillError::Planar(PlanarFillRefusal::BasePointsCoincide));
    }
    let scaled = xi
        .iter()
        .map(|p| [(p[0] - centre[0]) / rho, (p[1] - centre[1]) / rho])
        .collect();
    let fields = sides
        .iter()
        .map(|[a, b]| [frame.in_plane(a.d), frame.in_plane(b.d)])
        .collect();
    let ring = Ring {
        rounds,
        sides,
        xi,
        fields,
        centre,
        rho,
        scaled,
    };
    let kernel = kernels(&ring)?;
    // each patch's k: a setback patch's its faces' and its round's least; an interior
    // part's its face's and its neighbours'
    let mut ks = vec![0.0; 2 * n];
    for m in 0..n {
        let km = get(&face_k, m)?
            .min(get(&face_k, (m + 1) % n)?)
            .min(get(&round_k, m)?);
        *ks.get_mut(m).ok_or(defect("a k"))? = km;
    }
    for m in 0..n {
        let kq = get(&face_k, m)?.min(get(&ks, m)?.min(get(&ks, (m + n - 1) % n)?));
        *ks.get_mut(n + m).ok_or(defect("a k"))? = kq;
    }

    let not_certified = || Err(FillError::Planar(PlanarFillRefusal::NotCertified));
    work.unit()?;
    let Some((patches, unknowns, eq)) = patches(&ring, &frame, DEGREE)? else {
        return not_certified();
    };
    let (a, b) = eq;
    let size = b.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    work.products(solving(b.len(), unknowns))?;
    let a = Matrix::from_row_major(b.len(), unknowns, a)
        .map_err(|_| defect("the fill's conditions"))?;
    let Some(AffineSolutions { origin, directions }) =
        affine_solutions(&a, &b, 1.0e-9 * (1.0 + size))
    else {
        return not_certified();
    };
    if directions.is_empty() {
        return not_certified();
    }
    let (gm, g) = energy(&patches, e, &origin, &directions, work)?;
    let mut curv = Vec::with_capacity(patches.len());
    for (patch, &kp) in patches.iter().zip(&ks) {
        curv.push(ruled(patch, e, kp, strict, work)?);
    }
    let rows = SectorRows::new(
        &patches,
        &curv,
        &kernel,
        &origin,
        &directions,
        strict.factor,
        work,
    )?;
    let solve = dual_qp_from(&gm, &g, &rows, QP_TOL, like, work.budget, work.stop);
    let solve = solve.map_err(programme)?;
    // each once, in the order of their slots
    work.products(count_of(&[like.len() + solve.held_by.len(), 16]))?;
    like.extend(&solve.held_by);
    like.sort_unstable();
    like.dedup();
    let QpOutcome::Solved(t) = solve.outcome else {
        return not_certified();
    };
    let y = combine(origin, &directions, &t);
    let nets = patches
        .iter()
        .map(|p| p.net(&y, e))
        .collect::<Result<Vec<_>, _>>()?;
    if !certified(&nets, &faces, &ks, e, convex > 0, strict, work)? {
        return not_certified();
    }
    finish(nets, o, DEGREE)
}

/// Each patch's singular direction: none for a setback patch; for interior part `q` the
/// direction, in its own `(s, t)`, of the field at its base point (the spring's), where
/// `F`'s Hessian is forced singular.
fn kernels(ring: &Ring) -> Result<Vec<Option<f64>>, FillError> {
    let n = ring.scaled.len();
    let mut out = vec![None; n];
    for q in 0..n {
        let (bq, bprev, bnext) = (
            get(&ring.scaled, q)?,
            get(&ring.scaled, (q + n - 1) % n)?,
            get(&ring.scaled, (q + 1) % n)?,
        );
        let ds = [(bq[0] - bprev[0]) * 0.5, (bq[1] - bprev[1]) * 0.5];
        let dt = [(bq[0] - bnext[0]) * 0.5, (bq[1] - bnext[1]) * 0.5];
        let det = ds[0] * dt[1] - ds[1] * dt[0];
        if !(det.abs() > 0.0) {
            return Err(FillError::Planar(PlanarFillRefusal::BaseSidesParallel));
        }
        let sig = ring.fields.get(q).ok_or(defect("a base field"))?[0];
        let a = (sig[0] * dt[1] - sig[1] * dt[0]) / det;
        let b = (ds[0] * sig[1] - ds[1] * sig[0]) / det;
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

/// The linear conditions on the unknowns: rows of `A` (row major) and `b`.
type Conditions = (Vec<f64>, Vec<f64>);

/// The fill's patches at degree `d` (module docs), the count of unknowns and the conditions
/// that put the fixed columns' heights on the interior map; `None` where a column's
/// connecting functions have no solution at this degree.
fn patches(
    ring: &Ring,
    frame: &Frame,
    d: usize,
) -> Result<Option<(Vec<AffinePatch>, usize, Conditions)>, FillError> {
    let n = ring.rounds.len();
    let mono: Vec<(usize, usize)> = monomials(d).collect();
    let mut unknowns = mono.len();
    let mut shapes = Vec::with_capacity(n);
    for ([s0, s1], round) in ring.sides.iter().zip(&ring.rounds) {
        let nc = s0.deg.max(s1.deg) + 3;
        let qv = round.h0.len().max(d).max(LEAST_ALONG);
        shapes.push((nc, qv, unknowns));
        unknowns += (nc - 3) * (qv - 3);
    }
    let height = |h: [f64; 4]| h[0] * frame.e.x + h[1] * frame.e.y + h[2] * frame.e.z;
    let (a1, a2) = (frame.a1, frame.a2);
    let mut out = Vec::with_capacity(2 * n);
    let (mut aeq, mut beq) = (Vec::new(), Vec::new());
    for (m, (([s0, s1], round), &(nc, qv, first_free))) in
        ring.sides.iter().zip(&ring.rounds).zip(&shapes).enumerate()
    {
        #[allow(clippy::cast_precision_loss)] // degrees
        let (ncf, qvf) = (nc as f64, qv as f64);
        let mut rows = vec![vec![[0.0; 4]; qv + 1]; nc + 1];
        // rows 0, 1: the round's, at its speeds off its end (linear across)
        let lam = line([s0.lambda / ncf, s1.lambda / ncf])?;
        for c in 0..4 {
            let r0 = comp(&round.h0, c)?.elevate(0, qv).map_err(algebra)?;
            let r1 = lam
                .mul(&comp(&round.h1, c)?)
                .and_then(|s| s.elevate(0, qv))
                .map_err(algebra)?;
            for (j, (&x0, &x1)) in r0.coefficients().iter().zip(r1.coefficients()).enumerate() {
                set(&mut rows, 0, j, c, x0)?;
                set(&mut rows, 1, j, c, x0 + x1)?;
            }
        }
        // rows Nc - 1, Nc: the interior map's projection along side m and its field there
        let x0 = get(&ring.xi, m)?;
        let x1 = get(&ring.xi, (m + 1) % n)?;
        let [d0, d1] = *ring.fields.get(m).ok_or(defect("a side's fields"))?;
        for (c, (da1, da2)) in a1.to_array().into_iter().zip(a2.to_array()).enumerate() {
            let sp = line([x0[0] * da1 + x0[1] * da2, x1[0] * da1 + x1[1] * da2])?;
            let sdp = line([d0[0] * da1 + d0[1] * da2, d1[0] * da1 + d1[1] * da2])?;
            let s3 = sp.elevate(0, qv).map_err(algebra)?;
            let sde = sdp.elevate(0, qv).map_err(algebra)?;
            for (j, (&v, &dv)) in s3.coefficients().iter().zip(sde.coefficients()).enumerate() {
                set(&mut rows, nc, j, c, v)?;
                set(&mut rows, nc - 1, j, c, v + dv / ncf)?;
            }
        }
        for j in 0..=qv {
            set(&mut rows, nc - 1, j, 3, 1.0)?;
            set(&mut rows, nc, j, 3, 1.0)?;
        }
        // rows 2 ..= Nc - 2: the cubic with the same end rows and derivatives, raised to Nc
        for j in 0..=qv {
            for c in 0..4 {
                let dk = ncf / 3.0;
                let at = |i: usize| -> Result<f64, FillError> {
                    rows.get(i)
                        .and_then(|r| r.get(j))
                        .and_then(|h| h.get(c))
                        .copied()
                        .ok_or(defect("a row"))
                };
                let (r0, r1, rn, rn1) = (at(0)?, at(1)?, at(nc)?, at(nc - 1)?);
                let cubic = Bernstein2::new(
                    0,
                    3,
                    vec![r0, r0 + dk * (r1 - r0), rn + dk * (rn1 - rn), rn],
                )
                .and_then(|b| b.elevate(0, nc))
                .map_err(algebra)?;
                for i in 2..=nc - 2 {
                    set(&mut rows, i, j, c, get(cubic.coefficients(), i)?)?;
                }
            }
        }
        // the fixed columns: the spring halves (0 and qv) and the columns G1 to the faces by
        // construction (1 and qv - 1)
        let mut fixed = Vec::with_capacity(2);
        for (ee, side) in [s0, s1].into_iter().enumerate() {
            let (j_edge, j_next) = if ee == 0 { (0, 1) } else { (qv, qv - 1) };
            let col_low = raise(&side.col, nc - 3)?;
            let mut col = raise(&side.col, nc)?;
            let row_at = |rows: &[Vec<[f64; 4]>], i: usize, j: usize| {
                rows.get(i)
                    .and_then(|r| r.get(j))
                    .copied()
                    .ok_or(defect("a row"))
            };
            *col.get_mut(0).ok_or(defect("a column"))? = row_at(&rows, 0, j_edge)?;
            *col.get_mut(1).ok_or(defect("a column"))? = row_at(&rows, 1, j_edge)?;
            for (i, &h) in col.iter().enumerate().take(nc - 1) {
                put(&mut rows, i, j_edge, h)?;
            }
            let edge_rows = [get(&col, nc - 1)?, get(&col, nc)?];
            // the constructive column: unknowns alpha (Nc - k1 + 1), beta (Nc - k2 + 1),
            // gamma (4)
            let [t1, t2] = &side.t;
            let (Some(k1), Some(k2)) = (t1.len().checked_sub(1), t2.len().checked_sub(1)) else {
                return Err(defect("a face's partials"));
            };
            if k1 > nc || k2 > nc {
                return Ok(None);
            }
            let (la, lb) = (nc - k1 + 1, nc - k2 + 1);
            let lu = la + lb + 4;
            let mut basis_cols = vec![vec![[0.0; 4]; nc + 1]; lu];
            for (u, bu) in basis_cols.iter_mut().enumerate() {
                let (len, at, other) = if u < la {
                    (la, u, t1)
                } else if u < la + lb {
                    (lb, u - la, t2)
                } else {
                    (4, u - la - lb, &col_low)
                };
                let mut unit = vec![0.0; len];
                *unit.get_mut(at).ok_or(defect("a unit"))? = 1.0;
                let unit = Bernstein2::new(0, len - 1, unit).map_err(algebra)?;
                for c in 0..4 {
                    let prod = unit
                        .mul(&comp(other, c)?)
                        .and_then(|p| p.elevate(0, nc))
                        .map_err(algebra)?;
                    for (bi, &x) in bu.iter_mut().zip(prod.coefficients()) {
                        if let Some(s) = bi.get_mut(c) {
                            *s = x / qvf;
                        }
                    }
                }
            }
            // the conditions: rows 0, 1 the round's (4 each); rows Nc - 1, Nc the interior
            // map's projection and weight (3 each)
            let (mut sa, mut sb) = (Vec::new(), Vec::new());
            let add_row = |sa: &mut Vec<f64>,
                           sb: &mut Vec<f64>,
                           i: usize,
                           w: [f64; 4],
                           target: f64|
             -> Result<(), FillError> {
                for bu in &basis_cols {
                    sa.push(dot4(w, get(bu, i)?));
                }
                sb.push(target - dot4(w, get(&col, i)?));
                Ok(())
            };
            for i in 0..2 {
                let rn = row_at(&rows, i, j_next)?;
                for c in 0..4 {
                    let mut w = [0.0; 4];
                    *w.get_mut(c).ok_or(defect("a weight"))? = 1.0;
                    add_row(&mut sa, &mut sb, i, w, get(&rn, c)?)?;
                }
            }
            let wp1 = [a1.x, a1.y, a1.z, 0.0];
            let wp2 = [a2.x, a2.y, a2.z, 0.0];
            let ww = [0.0, 0.0, 0.0, 1.0];
            for i in nc - 1..=nc {
                let rn = row_at(&rows, i, j_next)?;
                add_row(&mut sa, &mut sb, i, wp1, dot4(wp1, rn))?;
                add_row(&mut sa, &mut sb, i, wp2, dot4(wp2, rn))?;
                add_row(&mut sa, &mut sb, i, ww, 1.0)?;
            }
            let sz = sb.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let nrows = sb.len();
            let sa = Matrix::from_row_major(nrows, lu, sa)
                .map_err(|_| defect("a column's conditions"))?;
            let Some(AffineSolutions {
                origin: mut y0,
                directions: z0,
            }) = affine_solutions(&sa, &sb, 1.0e-9 * (1.0 + sz))
            else {
                return Ok(None);
            };
            // the rest: column 1's middle rows as near as they can be to the interpolated
            // rows the free columns start from (their projections and weights)
            if !z0.is_empty() {
                let lf = z0.len();
                let (mut mrow, mut crow) = (Vec::new(), Vec::new());
                for i in 2..=nc - 2 {
                    let rn = row_at(&rows, i, j_next)?;
                    let ci = get(&col, i)?;
                    for w in [wp1, wp2, ww] {
                        let target = dot4(w, rn);
                        let mut at_y0 = dot4(w, ci);
                        let mut coef = Vec::with_capacity(lu);
                        for bu in &basis_cols {
                            coef.push(dot4(w, get(bu, i)?));
                        }
                        for (cu, yu) in coef.iter().zip(&y0) {
                            at_y0 += cu * yu;
                        }
                        for zf in &z0 {
                            mrow.push(coef.iter().zip(zf).map(|(c, z)| c * z).sum::<f64>());
                        }
                        crow.push(target - at_y0);
                    }
                }
                // and a least nudge in every free direction (the rows may leave some free)
                for g in 0..lf {
                    for f in 0..lf {
                        mrow.push(if f == g { 1.0e-9 } else { 0.0 });
                    }
                    crow.push(0.0);
                }
                let nr = crow.len();
                let mrow =
                    Matrix::from_row_major(nr, lf, mrow).map_err(|_| defect("a column's nudge"))?;
                let Some(tt) = least_squares(&mrow, &crow, 1.0e-14) else {
                    return Ok(None);
                };
                y0 = combine(y0, &z0, &tt);
            }
            let mut next = Vec::with_capacity(nc + 1);
            for i in 0..=nc {
                let mut ni = get(&col, i)?;
                for (bu, &yu) in basis_cols.iter().zip(&y0) {
                    ni = axpy(ni, yu, get(bu, i)?);
                }
                next.push(ni);
            }
            *next.get_mut(0).ok_or(defect("a column"))? = row_at(&rows, 0, j_next)?;
            *next.get_mut(1).ok_or(defect("a column"))? = row_at(&rows, 1, j_next)?;
            for (i, &h) in next.iter().enumerate().take(nc - 1) {
                put(&mut rows, i, j_next, h)?;
            }
            fixed.push([edge_rows, [get(&next, nc - 1)?, get(&next, nc)?]]);
        }
        // h's monomials along the side (scaled) and along the field (over rho)
        let (bm, bn) = (get(&ring.scaled, m)?, get(&ring.scaled, (m + 1) % n)?);
        let rho = ring.rho;
        let (px, py) = (
            powers(&line([bm[0], bn[0]])?, d)?,
            powers(&line([bm[1], bn[1]])?, d)?,
        );
        let (sdx, sdy) = (
            line([d0[0] / rho, d1[0] / rho])?,
            line([d0[1] / rho, d1[1] / rho])?,
        );
        let mut pts = Vec::with_capacity((nc + 1) * (qv + 1));
        for row in &rows {
            pts.extend_from_slice(row);
        }
        let mut shares = Vec::with_capacity(mono.len() + (nc - 3) * (qv - 3));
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
            let mut z = vec![0.0; (nc + 1) * (qv + 1)];
            for (jj, (&v, &dv)) in v0.coefficients().iter().zip(v1.coefficients()).enumerate() {
                if let Some(slot) = z.get_mut((nc - 1) * (qv + 1) + jj) {
                    *slot = v + dv / ncf;
                }
                if let Some(slot) = z.get_mut(nc * (qv + 1) + jj) {
                    *slot = v;
                }
            }
            shares.push((j, Bernstein2::new(nc, qv, z).map_err(algebra)?));
        }
        // the free middle heights
        let mut at = first_free;
        for i in 2..=nc - 2 {
            for j in 2..=qv - 2 {
                let mut z = vec![0.0; (nc + 1) * (qv + 1)];
                *z.get_mut(i * (qv + 1) + j).ok_or(defect("a free height"))? = 1.0;
                shares.push((at, Bernstein2::new(nc, qv, z).map_err(algebra)?));
                at += 1;
            }
        }
        let patch = AffinePatch {
            base: HomNet { p: nc, q: qv, pts },
            shares,
        };
        // the conditions: the interior map's heights at rows Nc - 1, Nc of the fixed columns
        for (ee, fh) in fixed.iter().enumerate() {
            for (jj, fhj) in fh.iter().enumerate() {
                let col = if ee == 0 { jj } else { qv - jj };
                for (k, &target) in fhj.iter().enumerate() {
                    let idx = (nc - 1 + k) * (qv + 1) + col;
                    let mut row = vec![0.0; unknowns];
                    for (u, z) in &patch.shares {
                        if let Some(slot) = row.get_mut(*u) {
                            *slot += get(z.coefficients(), idx)?;
                        }
                    }
                    aeq.extend(row);
                    beq.push(height(target) - height(get(&patch.base.pts, idx)?));
                }
            }
        }
        out.push(patch);
    }
    // the interior parts, as the planar fill's
    for (bq, mq, mp) in central_quads(&ring.scaled)? {
        let (sx, sy) = bilinear_quad(mp, mq, bq)?;
        let (sxd, syd) = (
            sx.elevate(d, d).map_err(algebra)?,
            sy.elevate(d, d).map_err(algebra)?,
        );
        let pts = sxd
            .coefficients()
            .iter()
            .zip(syd.coefficients())
            .map(|(&x, &y)| {
                let xi1 = ring.centre[0] + ring.rho * x;
                let xi2 = ring.centre[1] + ring.rho * y;
                let p = a1 * xi1 + a2 * xi2;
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
    Ok(Some((out, unknowns, (aeq, beq))))
}

/// Sets component `c` of `rows[i][j]`.
fn set(rows: &mut [Vec<[f64; 4]>], i: usize, j: usize, c: usize, x: f64) -> Result<(), FillError> {
    let slot = rows
        .get_mut(i)
        .and_then(|r| r.get_mut(j))
        .and_then(|h| h.get_mut(c))
        .ok_or(defect("a row"))?;
    *slot = x;
    Ok(())
}

/// Sets `rows[i][j]`.
fn put(rows: &mut [Vec<[f64; 4]>], i: usize, j: usize, h: [f64; 4]) -> Result<(), FillError> {
    *rows
        .get_mut(i)
        .and_then(|r| r.get_mut(j))
        .ok_or(defect("a row"))? = h;
    Ok(())
}

/// The energy of one coordinate of a net of fixed weights, as rows whose squares sum to it: the
/// planar fill's at its Gauss points (`R_uu^2 + 2 R_uv^2 + R_vv^2`, eight points each way) and
/// its own thin-plate energy ([`fairness_rows`]). The rows are linear in the coordinate.
struct EnergyRows {
    net: HomNet,
    jets: Vec<(f64, Jets)>,
}

impl EnergyRows {
    fn new(net: &HomNet) -> Self {
        let weights: Vec<f64> = net.pts.iter().map(|[.., w]| *w).collect();
        let along = GAUSS.map(|(v, w)| (basis(net.q, v), w));
        let mut jets = Vec::with_capacity(GAUSS.len() * GAUSS.len());
        for (u, wu) in GAUSS {
            let bu = basis(net.p, u);
            for (bv, wv) in &along {
                jets.push((sqrt(wu * wv), Jets::new(&bu, bv, &weights)));
            }
        }
        Self {
            net: net.clone(),
            jets,
        }
    }

    /// The rows of the coordinate whose homogeneous values are `h`.
    fn of(&mut self, h: &[f64]) -> Result<Vec<f64>, FillError> {
        let mut rows = Vec::with_capacity(3 * (self.jets.len() + self.net.pts.len()));
        for (w, jets) in &self.jets {
            let [uu, uv, vv] = jets.second(h);
            rows.extend([w * uu, w * core::f64::consts::SQRT_2 * uv, w * vv]);
        }
        for (pt, &h) in self.net.pts.iter_mut().zip(h) {
            let [.., w] = *pt;
            *pt = [h, 0.0, 0.0, w];
        }
        rows.extend(fairness_rows(&self.net)?.iter().step_by(3));
        Ok(rows)
    }
}

/// The energy as a programme in the free unknowns (the planar fill's, with the net's own
/// thin-plate rows): `G = 2 B'B` with a least nudge, `g = 2 B'c`, each patch's rows affine in
/// its own unknowns.
fn energy(
    patches: &[AffinePatch],
    e: Vec3,
    origin: &[f64],
    directions: &[Vec<f64>],
    work: &mut Work<'_>,
) -> Result<(Matrix, Vec<f64>), FillError> {
    let free = directions.len();
    let mut gm = vec![0.0; free * free];
    let mut g = vec![0.0; free];
    for patch in patches {
        // the heights move the net along `e` alone, so its energy changes with its heights along
        // `e`: their rows over the patch's own unknowns, and the rows at the particular solution.
        // For each, and for the net's weights, six sums over the net at each place, and the net's
        // own differences
        let points = patch.base.pts.len();
        let heights = patch.shares.len();
        let places = GAUSS.len() * GAUSS.len();
        work.products(count_of(&[heights + 4, points, 6 * places + 32]))?;
        let mut energy = EnergyRows::new(&patch.base);
        let height = |&[x, y, z, _]: &[f64; 4]| x * e.x + y * e.y + z * e.z;
        let mut cv = energy.of(&patch.base.pts.iter().map(height).collect::<Vec<_>>())?;
        let mut rows = Vec::with_capacity(heights);
        let mut ways = Vec::with_capacity(heights);
        for (u, z) in &patch.shares {
            if z.coefficients().len() != points {
                return Err(defect("an affine patch's share"));
            }
            work.products(free as u64)?;
            let row = energy.of(z.coefficients())?;
            add(&mut cv, get(origin, *u)?, &row);
            rows.push(row);
            let way = directions.iter().map(|z| z.get(*u).copied());
            ways.push(way.map(|z| z.unwrap_or(0.0)).collect::<Vec<f64>>());
        }
        // 2 B'B and 2 B'c of these, then of the free unknowns
        let mut over = vec![vec![0.0; free]; heights];
        for (a, row) in rows.iter().enumerate() {
            work.products(count_of(&[heights + 1, cv.len() + free]))?;
            let along = 2.0 * dot(row, &cv);
            add(&mut g, along, ways.get(a).ok_or(defect("energy"))?);
            let to = over.get_mut(a).ok_or(defect("energy"))?;
            for (other, way) in rows.iter().zip(&ways) {
                add(to, 2.0 * dot(row, other), way);
            }
        }
        for (way, to) in ways.iter().zip(&over) {
            work.products(count_of(&[free, free]))?;
            for (a, &z) in way.iter().enumerate() {
                let row = gm.get_mut(a * free + a..(a + 1) * free);
                let rest = to.get(a..).ok_or(defect("energy"))?;
                add(row.ok_or(defect("energy"))?, z, rest);
            }
        }
    }
    let mut trace = 0.0;
    for a in 0..free {
        for b in a + 1..free {
            let x = get(&gm, a * free + b)?;
            *gm.get_mut(b * free + a).ok_or(defect("energy"))? = x;
        }
        trace += get(&gm, a * free + a)?;
    }
    #[allow(clippy::cast_precision_loss)] // the count of free unknowns
    let nudge = 1.0e-12 * trace / free as f64;
    for a in 0..free {
        *gm.get_mut(a * free + a).ok_or(defect("energy"))? += nudge;
    }
    let gm = Matrix::from_row_major(free, free, gm).map_err(|_| defect("the fill's energy"))?;
    Ok((gm, g))
}

/// The homogeneous net's components with its heights along `e` taken out (its projection on
/// the axis plane, and its weight), exact.
fn projection(net: &HomNet, e: Vec3) -> Result<[Bounded; 4], FillError> {
    let ec = e.to_array();
    let mut out = Vec::with_capacity(4);
    for c in 0..4 {
        let coefficients = net
            .pts
            .iter()
            .map(|h| {
                let x = *h.get(c).ok_or(defect("a homogeneous point"))?;
                let up = h[0] * e.x + h[1] * e.y + h[2] * e.z;
                Ok(match ec.get(c) {
                    Some(&ek) => x - up * ek,
                    None => x,
                })
            })
            .collect::<Result<Vec<f64>, FillError>>()?;
        out.push(Bounded::exact(
            Bernstein2::new(net.p, net.q, coefficients).map_err(algebra)?,
        ));
    }
    <[Bounded; 4]>::try_from(out).map_err(|_| defect("a projection"))
}

/// Ruling (a)'s matrix of a patch, affine in the unknowns (`w^3 (l, m, n) + |k| o J` where
/// `k < 0`, `J` the projection's first form; `(l, m, n)` where not), with `o`'s sign
/// certified; [`PlanarFillRefusal::MayFold`] where it is not.
fn ruled(
    patch: &AffinePatch,
    e: Vec3,
    k: f64,
    strict: Strict,
    work: &mut Work<'_>,
) -> Result<Curvatures, FillError> {
    let af = patch.fundamentals(e, work)?;
    let side = certified_sign(
        &Bounded::exact(af.o.clone()),
        Strict {
            margin: false,
            ..strict
        },
    );
    if side == 0.0 {
        return Err(FillError::Planar(PlanarFillRefusal::MayFold));
    }
    if !(k < 0.0) {
        return Ok(Curvatures {
            fundamentals: af,
            side,
        });
    }
    let h = projection(&patch.base, e)?;
    let [.., w] = &h;
    let w3 =
        w.f.mul_wide(&w.f)
            .and_then(|w2| w2.mul_wide(&w.f))
            .map_err(algebra)?;
    let jp = first_form(&h)?;
    let mut at_zero = Vec::with_capacity(3);
    let mut per_unknown: [Vec<Bernstein2>; 3] = Default::default();
    for ((zero, shares), (j, out)) in af
        .at_zero
        .iter()
        .zip(&af.per_unknown)
        .zip(jp.iter().zip(&mut per_unknown))
    {
        let oj = af.o.mul_wide(&j.f).map_err(algebra)?;
        at_zero.push(
            w3.mul_wide(zero)
                .and_then(|q| q.add_scaled(&oj, -k))
                .map_err(algebra)?,
        );
        for qt in shares {
            work.products(multiplying(&w3, qt))?;
            out.push(w3.mul_wide(qt).map_err(algebra)?);
        }
    }
    let at_zero = <[Bernstein2; 3]>::try_from(at_zero).map_err(|_| defect("ruling (a)"))?;
    Ok(Curvatures {
        fundamentals: AffineFundamentals {
            at_zero,
            per_unknown,
            o: af.o,
        },
        side,
    })
}

/// Whether the solved nets are certified (module docs): each patch bent as ruling (a) asks,
/// each net never turning back, each patch inside every face. Each patch is one unit of
/// `work`.
fn certified(
    nets: &[HomNet],
    faces: &[FillFace],
    ks: &[f64],
    e: Vec3,
    convex: bool,
    strict: Strict,
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    let n = faces.len();
    let face = |m: usize| faces.get(m % n).ok_or(defect("a curved fill's face"));
    for (p, net) in nets.iter().enumerate() {
        work.unit()?;
        let f = fundamentals(net, e)?;
        let [l, m, nn, o] = &f;
        let s = certified_sign(o, strict);
        if s == 0.0 {
            return Ok(false);
        }
        let kp = get(ks, p)?;
        // beside a face where k < 0: exact along the faces' columns
        if p < n && kp < 0.0 {
            let (fa, fb) = (face(p)?, face(p + 1)?);
            if no_more_concave(net, fa.spring(), fb.spring(), e, kp, strict)? != Nonneg::Proved {
                return Ok(false);
            }
            continue;
        }
        let c = if kp < 0.0 {
            let h = projection(net, e)?;
            let [.., w] = &h;
            let w3 = w
                .mul_wide(w)
                .and_then(|w2| w2.mul_wide(w))
                .map_err(algebra)?;
            let jn = first_form(&h)?;
            let mut c = Vec::with_capacity(3);
            for (fk, j) in [l, m, nn].into_iter().zip(&jn) {
                let oj = o.mul_wide(j).map_err(algebra)?;
                c.push(
                    w3.mul_wide(fk)
                        .and_then(|x| x.add_scaled(&oj, -kp))
                        .map_err(algebra)?,
                );
            }
            <[Bounded; 3]>::try_from(c).map_err(|_| defect("ruling (a)"))?
        } else {
            [l.clone(), m.clone(), nn.clone()]
        };
        let [c11, c12, c22] = &c;
        let disc = c11
            .mul_wide(c22)
            .and_then(|a| a.add_scaled(&c12.mul_wide(c12)?, -1.0))
            .map_err(algebra)?;
        for check in [c11.scale(s), c22.scale(s), disc] {
            let eps = strict.eps(check.f.max_abs_coefficient());
            if check.nonneg(eps, DEPTH) != Nonneg::Proved {
                return Ok(false);
            }
        }
    }
    let side = if convex { 1.0 } else { -1.0 };
    for net in nets {
        if !monotone(net, strict)? {
            return Ok(false);
        }
        let (x, w) = net.polynomials()?;
        let h = [x.x, x.y, x.z, w];
        for f in faces {
            if !inside(&h, &f.form, side, |scale| strict.eps(scale)) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether a net's rows and columns never turn back (the pin's `net_monotone`: `check_brep`'s
/// test #5, [`net_turns_back`]); with `strict.margin`, also every turn below 170 degrees by
/// more than its rounding bound, `4 eps (|P| / |a| + |P| / |b|)` radians for steps `a` and `b`
/// between points of size up to `|P|` (in world coordinates).
fn monotone(net: &HomNet, strict: Strict) -> Result<bool, FillError> {
    if net_turns_back(&net.surface()?) {
        return Ok(false);
    }
    if !strict.margin {
        return Ok(true);
    }
    let points: Vec<Vec3> = net.pts.iter().map(|&h| pt(h) - Point3::ORIGIN).collect();
    let (p, q) = (net.p, net.q);
    let at = |i: usize, j: usize| get(&points, i * (q + 1) + j);
    let limit = 170.0 * core::f64::consts::PI / 180.0;
    for (outer, inner, along_rows) in [(p + 1, q + 1, true), (q + 1, p + 1, false)] {
        for o in 0..outer {
            let point = |t: usize| if along_rows { at(o, t) } else { at(t, o) };
            let mut size = strict.world;
            for t in 0..inner {
                size = size.max(point(t)?.length() + strict.world);
            }
            for t in 2..inner {
                let a = point(t - 1)? - point(t - 2)?;
                let b = point(t)? - point(t - 1)?;
                let (la, lb) = (a.length(), b.length());
                if !(la > 0.0 && lb > 0.0) {
                    continue;
                }
                let cos = (a.dot(b) / (la * lb)).clamp(-1.0, 1.0);
                let turn = fmath::acos(cos);
                let bound = 4.0 * f64::EPSILON * (size / la + size / lb);
                if turn + bound > limit {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// The fill moved back to the world.
fn finish(mut nets: Vec<HomNet>, o: Vec3, degree: usize) -> Result<GraphFill, FillError> {
    for net in &mut nets {
        net.shift(o);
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
