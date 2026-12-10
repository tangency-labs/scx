// Written for solidcorex. Apache-2.0.
//! The station's system and its certified solve (the parent module's docs).

use core::convert::Infallible;
use std::sync::OnceLock;

use scx_algo::krawczyk::{
    Invert, contraction, krawczyk_region, newton, plus_c_times, scaled_contraction, start_minus_y,
};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::CurveJet;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;

use super::breaks;
use super::rail::{KnotCrossing, KnotLine};
use super::{Blend, FeetNear, Measure, Size, Station, StationError};
use crate::Surface;
use crate::patch::{Jet, Patch};
use crate::procedural::dual::D1;

/// Both directions' pieces from above: a foot on a knot line takes the piece above it, as
/// [`Patch::at`] picks its home.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One support's foot: its point, its partials, the unit normal towards the ball and that
/// normal's partials.
struct Foot<T> {
    p: Vec3<T>,
    su: Vec3<T>,
    sv: Vec3<T>,
    m: Vec3<T>,
    mu: Vec3<T>,
    mv: Vec3<T>,
}

/// The foot of the jet `j`, the ball on the side `sign` of it: `m = sign n / |n|` with
/// `n = S_u x S_v`, and `m_u = sign (n_u - n (n . n_u) / (n . n)) / |n|`, likewise in `v`.
fn foot<T: Trig>(j: &Jet<T>, sign: f64) -> Foot<T> {
    let n = j.su.cross(j.sv);
    let nu = j.suu.cross(j.sv) + j.su.cross(j.suv);
    let nv = j.suv.cross(j.sv) + j.su.cross(j.svv);
    let nn = n.dot(n);
    let k = T::lift(sign) / nn.sqrt();
    Foot {
        p: j.p,
        su: j.su,
        sv: j.sv,
        m: n * k,
        mu: (nu - n * (n.dot(nu) / nn)) * k,
        mv: (nv - n * (n.dot(nv) / nn)) * k,
    }
}

/// The system's value, its Jacobian by columns (in `u1, v1, u2, v2`), and the two offset
/// points (each the centre at a root) with the radius.
struct Value<T> {
    f: [T; 4],
    columns: [[T; 4]; 4],
    centres: [Vec3<T>; 2],
    radii: [T; 2],
}

/// A size at one spine parameter (or over a run of them), in the system's scalar: the two
/// offsets, or a chord width the radius follows from.
#[derive(Clone, Copy)]
pub(super) enum SizeAt<T> {
    /// How far the centre stands off each support.
    Radii(T, T),
    /// The distance between the feet.
    Width(T),
    /// A chamfer's setbacks along each support, the offsets following the feet's normals
    /// ([`Size::Setbacks`]).
    Setbacks(T, T),
}

/// `size` at `t`: a law evaluated in `t`'s ring (a point, an interval of spine parameters,
/// or a series over one), every other size lifted.
pub(super) fn size_at<T: Ring>(size: Size, t: T) -> SizeAt<T> {
    match size {
        Size::Constant(l) => SizeAt::Radii(T::lift(l.mm()), T::lift(l.mm())),
        Size::ChordWidth(w) => SizeAt::Width(T::lift(w.mm())),
        Size::Offsets([l1, l2]) => SizeAt::Radii(T::lift(l1.mm()), T::lift(l2.mm())),
        Size::Setbacks([d1, d2]) => SizeAt::Setbacks(T::lift(d1.mm()), T::lift(d2.mm())),
        Size::Law(law) => {
            let v = law.at(t);
            match law.measure() {
                Measure::Radius => SizeAt::Radii(v, v),
                Measure::ChordWidth => SizeAt::Width(v),
            }
        }
    }
}

/// The station's system (the parent module's docs) at the feet `a` and `b`, the size
/// `size` there, the spine's point `c` and derivative `d`.
fn system<T: Trig>(a: &Foot<T>, b: &Foot<T>, size: SizeAt<T>, c: Vec3<T>, d: Vec3<T>) -> Value<T> {
    let zero = T::lift(0.0);
    let o = Vec3::new(zero, zero, zero);
    // the change of m_1 - m_2 along each unknown
    let dm = [a.mu, a.mv, -b.mu, -b.mv];
    // each support's offset and their changes along each unknown
    let (r1, r2, dr1, dr2) = match size {
        SizeAt::Radii(r1, r2) => (r1, r2, [zero; 4], [zero; 4]),
        SizeAt::Width(w) => {
            // r = w / |m_1 - m_2|, r_k = -r (dm . dm_k) / (dm . dm)
            let gap = a.m - b.m;
            let q = gap.dot(gap);
            let r = w / q.sqrt();
            let dr = dm.map(|k| -(r * gap.dot(k)) / q);
            (r, r, dr, dr)
        }
        SizeAt::Setbacks(d1, d2) => {
            // q = m_1 . m_2, s^2 = 1 - q^2: r_1 = (d_2 + d_1 q) / s, r_2 = (d_1 + d_2 q) / s,
            // and r_1' = q' r_2 / s^2, r_2' = q' r_1 / s^2
            let q = a.m.dot(b.m);
            let s2 = T::lift(1.0) - q * q;
            let s = s2.sqrt();
            let (r1, r2) = ((d2 + d1 * q) / s, (d1 + d2 * q) / s);
            let dq = [a.mu.dot(b.m), a.mv.dot(b.m), a.m.dot(b.mu), a.m.dot(b.mv)];
            (r1, r2, dq.map(|k| k * r2 / s2), dq.map(|k| k * r1 / s2))
        }
    };
    let v1 = a.p + a.m * r1;
    let v2 = b.p + b.m * r2;
    let own1 = [a.su + a.mu * r1, a.sv + a.mv * r1, o, o];
    let own2 = [o, o, b.su + b.mu * r2, b.sv + b.mv * r2];
    let columns = core::array::from_fn(|k| {
        let (o1, o2) = (pick(&own1, k, o), pick(&own2, k, o));
        let d1 = o1 + a.m * pick(&dr1, k, zero);
        let d2 = o2 + b.m * pick(&dr2, k, zero);
        let g = d1 - d2;
        [g.x, g.y, g.z, d1.dot(d)]
    });
    let g = v1 - v2;
    Value {
        f: [g.x, g.y, g.z, (v1 - c).dot(d)],
        columns,
        centres: [v1, v2],
        radii: [r1, r2],
    }
}

/// `xs[k]`, or `or` past the end (never, for the four unknowns).
fn pick<T: Copy>(xs: &[T; 4], k: usize, or: T) -> T {
    xs.get(k).copied().unwrap_or(or)
}

fn finite<T: Ranged>(x: T) -> bool {
    let (lo, hi) = x.ends();
    lo.is_finite() && hi.is_finite()
}

fn vec_finite<T: Ranged>(v: Vec3<T>) -> bool {
    finite(v.x) && finite(v.y) && finite(v.z)
}

fn value_finite<T: Ranged>(v: &Value<T>) -> bool {
    v.f.iter().all(|&x| finite(x)) && v.columns.iter().flatten().all(|&x| finite(x))
}

/// A surface's jet at `uv` in `f64`, `None` where a partial is missing.
fn jet_at(s: &Surface, uv: Point2) -> Option<Jet<f64>> {
    let j = s.jet::<2>(uv, ABOVE);
    Some(Jet {
        p: j.get(0, 0)?,
        su: j.get(1, 0)?,
        sv: j.get(0, 1)?,
        suu: j.get(2, 0)?,
        suv: j.get(1, 1)?,
        svv: j.get(0, 2)?,
    })
}

/// The pair of points of `x = [u1, v1, u2, v2]`.
fn uvs(x: [f64; 4]) -> [Point2; 2] {
    let [u1, v1, u2, v2] = x;
    [Point2::new(u1, v1), Point2::new(u2, v2)]
}

/// The feet at the parameters `uv` (no solve, so off the station's root too): each
/// support's point, its unit normal towards the ball, and its offset point and offset at
/// `t` (research 80, `BL52d`: the sections of a closing piece). `None` where a jet or the
/// spine's derivative is missing or a value is not finite.
pub(super) fn feet_at(blend: &Blend, t: f64, uv: [Point2; 2]) -> Option<Placed> {
    let [s1, s2] = blend.supports();
    let [u1, u2] = uv;
    let a = foot(&jet_at(s1.surface(), u1)?, s1.side().sign());
    let b = foot(&jet_at(s2.surface(), u2)?, s2.side().sign());
    let (c, d) = heading(blend, t);
    let v = system(&a, &b, size_at(blend.size(), t), c, d);
    let [c1, c2] = v.centres;
    let all = [a.p, b.p, a.m, b.m, c1, c2];
    (all.iter().all(|&x| vec_finite(x)) && v.radii.iter().all(|&r| finite(r))).then_some(Placed {
        p: [a.p, b.p],
        m: [a.m, b.m],
        centres: v.centres,
        radii: v.radii,
    })
}

/// The feet [`feet_at`] reads.
pub(super) struct Placed {
    /// The points.
    pub(super) p: [Vec3; 2],
    /// The unit normals towards the ball.
    pub(super) m: [Vec3; 2],
    /// The offset points.
    pub(super) centres: [Vec3; 2],
    /// The offsets.
    pub(super) radii: [f64; 2],
}

/// The station of `blend` at `t` (the parent module's docs), seeded at the rails.
pub(super) fn solve(blend: &Blend, t: f64) -> Result<Station, StationError> {
    let [s1, s2] = blend.supports();
    let [r1, r2] = [s1.rail().point(t), s2.rail().point(t)];
    solve_from(blend, t, [r1.x, r1.y, r2.x, r2.y])
}

/// Newton's root of the station's system at `t`, started at the feet's parameters `start`;
/// `c` and `d` are the spine's point and derivative there.
fn root_near(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    c: Vec3,
    d: Vec3,
) -> Result<[f64; 4], StationError> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    let mut no_foot = None;
    let Ok(root) = newton(start, |x| {
        let mut feet = [None, None];
        let each = surfaces.iter().zip(signs).zip(uvs(x));
        for (k, (out, ((s, sign), uv))) in feet.iter_mut().zip(each).enumerate() {
            let f = jet_at(s, uv).map(|j| foot(&j, sign));
            match f {
                Some(f) if vec_finite(f.m) && vec_finite(f.mu) && vec_finite(f.mv) => {
                    *out = Some(f);
                }
                _ => {
                    no_foot = Some(k);
                    return Ok::<_, Infallible>(None);
                }
            }
        }
        let [Some(a), Some(b)] = feet else {
            return Ok(None);
        };
        let v = system(&a, &b, size_at(size, t), c, d);
        Ok(value_finite(&v).then_some((v.f, v.columns)))
    });
    if let Some(support) = no_foot {
        return Err(StationError::NoFoot { t, support });
    }
    root.ok_or(StationError::Undecided { t, residual: None })
}

/// The feet, the ball's centre and the system's value at the feet's parameters `x`.
fn value_at(
    blend: &Blend,
    t: f64,
    x: [f64; 4],
    c: Vec3,
    d: Vec3,
) -> Option<([Point3; 2], Point3, Value<f64>)> {
    let [s1, s2] = blend.supports();
    let [h1, h2] = uvs(x);
    let a = foot(&jet_at(s1.surface(), h1)?, s1.side().sign());
    let b = foot(&jet_at(s2.surface(), h2)?, s2.side().sign());
    let v = system(&a, &b, size_at(blend.size(), t), c, d);
    let [v1, v2] = v.centres;
    let centre = Point3::ORIGIN + (v1 + v2) * 0.5;
    Some(([Point3::ORIGIN + a.p, Point3::ORIGIN + b.p], centre, v))
}

/// [`solve_from`] without its proof: the same root's feet and centre, and what is left of
/// the system there.
pub(super) fn feet_from(blend: &Blend, t: f64, start: [f64; 4]) -> Result<FeetNear, StationError> {
    if !t.is_finite() {
        return Err(StationError::ParamNotFinite { t });
    }
    let (c, d) = heading(blend, t);
    let x = root_near(blend, t, start, c, d)?;
    let undecided = StationError::Undecided { t, residual: None };
    let (feet, centre, v) = value_at(blend, t, x, c, d).ok_or(undecided)?;
    if !value_finite(&v) {
        return Err(undecided);
    }
    Ok(FeetNear {
        t,
        uv: uvs(x),
        feet,
        centre,
        offsets: v.radii,
        residual: v.f.iter().fold(0.0_f64, |m, f| m.max(f.abs())),
    })
}

/// The station of `blend` at `t`, Newton started at the feet's parameters `start`
/// (`u1, v1, u2, v2`) in place of the rails' points: the trace seeds each station from the
/// rail it is building (row BL6).
pub(super) fn solve_from(blend: &Blend, t: f64, start: [f64; 4]) -> Result<Station, StationError> {
    proved_from(blend, t, start, false).map(|(st, _)| st)
}

/// [`solve_from`], with what [`over_met`] at the station's own parameter, the spine read from
/// above, about the station's feet answers: the station's proof is that test, run on the
/// same boxes in the same order, so its box, region and Jacobian at the root are the ones
/// [`over_met`] would find, bit for bit; it refuses [`Miss::KnotLine`] where one of those
/// boxes met a NURBS support's interior knot line and [`Miss::NoBox`] where the system at the
/// root is not finite, as [`over_met`] does (row SD3, a rail knot read at a station the march
/// has just proved does not prove it again).
pub(super) fn solve_over(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
) -> Result<(Station, Result<Over, Miss>), StationError> {
    proved_from(blend, t, start, true).map(|(st, over)| (st, over.unwrap_or(Err(Miss::NoBox))))
}

/// [`solve_from`]; where `read_over`, with [`solve_over`]'s answer.
fn proved_from(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    read_over: bool,
) -> Result<(Station, Option<Result<Over, Miss>>), StationError> {
    if !t.is_finite() {
        return Err(StationError::ParamNotFinite { t });
    }
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();

    // the spine at t: in f64 for Newton, enclosed for the proof
    let (c, d) = heading(blend, t);
    let (ci, di) = heading_over(blend, Ivl::from(t), Approach::Above);

    let x = root_near(blend, t, start, c, d)?;

    // the proof: each support's patch homed at Newton's foot, enclosed over boxes
    let [h1, h2] = uvs(x);
    let (Some(p1), Some(p2)) = (Patch::at(surfaces[0], h1), Patch::at(surfaces[1], h2)) else {
        return Err(StationError::Undecided { t, residual: None });
    };
    // where `read_over`, whether every box the proof read lies in its supports' home pieces,
    // as [`over_met`]'s system asks of each box before it reads it
    let out_of_piece = OnceLock::new();
    let over = |y: [Ivl; 4]| -> Option<Value<Ivl>> {
        let [u1, v1, u2, v2] = y;
        if read_over && !(in_piece(surfaces[0], h1, u1, v1) && in_piece(surfaces[1], h2, u2, v2)) {
            let _ = out_of_piece.set(());
        }
        let a = foot(&p1.jet(u1, v1)?, signs[0]);
        let b = foot(&p2.jet(u2, v2)?, signs[1]);
        let v = system(&a, &b, size_at(size, Ivl::from(t)), ci, di);
        value_finite(&v).then_some(v)
    };
    let at_x = over(x.map(Ivl::from));
    if at_x.is_none() {
        // a support not enclosed at its foot is refused by its name, not as a root Newton
        // missed (read only on this refusal, so a proved station pays nothing for it)
        for (support, (patch, h)) in [(p1, h1), (p2, h2)].into_iter().enumerate() {
            if patch.jet(Ivl::from(h.x), Ivl::from(h.y)).is_none() {
                return Err(StationError::NotEnclosed { t, support });
            }
        }
    }
    let residual = at_x
        .as_ref()
        .map(|v| v.f.iter().fold(0.0_f64, |m, f| m.max(f.mag())));
    let undecided = StationError::Undecided { t, residual };
    let Some(c_inv) = point_columns(at_x.as_ref()).and_then(|j| j.inverse_of_columns()) else {
        return Err(undecided);
    };
    let Ok(proof) = krawczyk_region(
        x,
        c_inv,
        |y| Ok::<_, Infallible>(over(y).map(|v| v.f)),
        |y| Ok(over(y).map(|v| v.columns)),
    );
    let Some(proof) = proof else {
        return Err(undecided);
    };

    // the value at Newton's root, and the bound over the proved box
    let Some((feet, centre, v)) = value_at(blend, t, x, c, d) else {
        return Err(undecided);
    };
    let at_t = size_at(size, Ivl::from(t));
    let Some((boxed, at_root)) = proved_points(&p1, &p2, signs, at_t, ci, di, proof.root) else {
        return Err(undecided);
    };
    let bound = [
        reach(boxed[0], centre),
        reach(boxed[1], centre),
        reach(boxed[2], feet[0]),
        reach(boxed[3], feet[1]),
    ]
    .into_iter()
    .fold(0.0_f64, f64::max);
    let [r1, r2] = v.radii;
    if !(bound.is_finite() && r1.is_finite() && r2.is_finite()) {
        return Err(undecided);
    }
    let station = Station {
        t,
        uv: [h1, h2],
        feet,
        centre,
        radius: r1,
        offsets: [r1, r2],
        proved: proof.root,
        bound,
        residual: v.f.iter().fold(0.0_f64, |m, f| m.max(f.abs())),
    };
    // [`over_met`]'s ending: the system read once more at the root, in piece and finite
    let read = read_over.then(|| {
        let [u1, v1, u2, v2] = proof.root;
        if out_of_piece.get().is_some()
            || !in_piece(surfaces[0], h1, u1, v1)
            || !in_piece(surfaces[1], h2, u2, v2)
        {
            return Err(Miss::KnotLine);
        }
        if !value_finite(&at_root) {
            return Err(Miss::NoBox);
        }
        Ok(Over {
            root: proof.root,
            region: proof.region,
            columns: at_root.columns,
        })
    });
    Ok((station, read))
}

/// The spine's point at `t` and the direction its station's plane is square to there: `C'`,
/// or on a still end's span `D = C' / |t - t0|` ([`Blend::lead_at`], row `PF1246`), the same
/// plane read without the rounding `C'`'s direction carries near `t0`.
fn heading(blend: &Blend, t: f64) -> (Vec3, Vec3) {
    let sj = blend.spine().jet::<1>(t, Approach::Above);
    let d = match blend.lead_at(t) {
        Some(l) => l.jet::<1>(t).point - Point3::ORIGIN,
        None => pick1(&sj.d),
    };
    (sj.point - Point3::ORIGIN, d)
}

/// [`heading`] enclosed over `ts` ([`spine_over`]), `D` where a still end's span holds all
/// of `ts`.
fn heading_over(blend: &Blend, ts: Ivl, side: Approach) -> (Vec3<Ivl>, Vec3<Ivl>) {
    let si = spine_over::<1>(blend, ts, side);
    let ci = Vec3::new(si.point.x, si.point.y, si.point.z);
    let di = match blend.lead_over(ts) {
        Some(l) => {
            let p = l.over::<1>(ts, side).point;
            Vec3::new(p.x, p.y, p.z)
        }
        None => pick1(&si.d),
    };
    (ci, di)
}

/// The derivative of a first-order jet.
fn pick1<T: Copy>(d: &[Vec3<T>; 1]) -> Vec3<T> {
    let [d] = *d;
    d
}

/// The middles of the Jacobian enclosed at a point, the preconditioner's matrix.
fn point_columns(v: Option<&Value<Ivl>>) -> Option<[[f64; 4]; 4]> {
    v.map(|v| v.columns.map(|c| c.map(Ivl::mid)))
}

/// The two offset points and the two feet over the proved box `root`, each an enclosure
/// holding the exact one, and the system's value there.
fn proved_points(
    p1: &Patch<'_>,
    p2: &Patch<'_>,
    signs: [f64; 2],
    size: SizeAt<Ivl>,
    c: Vec3<Ivl>,
    d: Vec3<Ivl>,
    root: [Ivl; 4],
) -> Option<([Vec3<Ivl>; 4], Value<Ivl>)> {
    let [u1, v1, u2, v2] = root;
    let a = foot(&p1.jet(u1, v1)?, signs[0]);
    let b = foot(&p2.jet(u2, v2)?, signs[1]);
    let v = system(&a, &b, size, c, d);
    let [c1, c2] = v.centres;
    let out = [c1, c2, a.p, b.p];
    out.iter().all(|&x| vec_finite(x)).then_some((out, v))
}

/// Whether the station's system at the spine parameter `t` reads the spine the same from
/// below as from above: everywhere but at a knot of the spine where it turns, so a rail
/// knot read from below there may take [`solve_over`]'s answer, which reads it from above.
pub(super) fn reads_alike(blend: &Blend, t: f64) -> bool {
    let ts = Ivl::from(t);
    heading_over(blend, ts, Approach::Below) == heading_over(blend, ts, Approach::Above)
}

/// The feet's parameters over a run of spine parameters: a box proved to hold, for every
/// `t` in `ts`, the only root of the station's system in the box Krawczyk's test ran on,
/// and the system's Jacobian (columns) enclosed over that box and `ts`.
pub(super) struct Over {
    pub(super) root: [Ivl; 4],
    /// The box the test ran on: `root`'s system has no other root in it, for any `t` of the
    /// run, so a station proved inside it is on the run's branch.
    pub(super) region: [Ivl; 4],
    pub(super) columns: [[Ivl; 4]; 4],
}

/// The station's system over `ts` (an interval of spine parameters) about `x`, the feet's
/// parameters at a point of `ts` (a station's): Krawczyk's test with the spine enclosed
/// over `ts`, at a point that of the piece on `side` ([`spine_over`]), each support's patch
/// homed at `x`. `None` where the test fails, or where a NURBS support's knot line meets the
/// box (the home piece's polynomial would be read past its end).
pub(super) fn over(blend: &Blend, ts: Ivl, side: Approach, x: [f64; 4]) -> Option<Over> {
    over_met(blend, ts, side, x).ok()
}

/// Why [`over_met`] or [`over_box_met`] found no box: the cause a refusal names (research
/// 80, `BL8n` decision 5).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Miss {
    /// A box the test tried met a NURBS support's interior knot line.
    KnotLine,
    /// The test failed for another reason.
    NoBox,
}

/// [`over`], naming why it failed: [`Miss::KnotLine`] where a box the test tried met a
/// NURBS support's interior knot line (the test ends there, as on any box its system has
/// no enclosure for).
pub(super) fn over_met(blend: &Blend, ts: Ivl, side: Approach, x: [f64; 4]) -> Result<Over, Miss> {
    let value = system_over(blend, ts, side, x).ok_or(Miss::NoBox)?;
    let c_inv = point_columns(value(x.map(Ivl::from))?.as_ref())
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let proof = krawczyk_region(
        x,
        c_inv,
        |y| Ok(value(y)?.map(|v| v.f)),
        |y| Ok(value(y)?.map(|v| v.columns)),
    )?
    .ok_or(Miss::NoBox)?;
    let columns = value(proof.root)?.ok_or(Miss::NoBox)?.columns;
    Ok(Over {
        root: proof.root,
        region: proof.region,
        columns,
    })
}

/// Whether the box `u x v` lies in the piece of `s` that holds `home`: always for an
/// analytic kind (its home formula is a parametrisation of the whole surface, and the
/// station's system is geometric), within the home knot span for a NURBS surface. Past the
/// domain's end the end span's polynomial is the surface (research 80, `BL8n` decision 1, as
/// `BL7n`'s decision 2 reads a face across): a support continues there as an analytic
/// formula does, so a rail can be traced past a face that fills its patch and be seen to
/// leave it. Only an interior knot bounds a piece.
pub(super) fn in_piece(s: &Surface, home: Point2, u: Ivl, v: Ivl) -> bool {
    !breaks::leaves_piece(s, home, Point2::new(u.lo, v.lo))
        && !breaks::leaves_piece(s, home, Point2::new(u.hi, v.hi))
}

/// The farthest any point of the enclosure `b` lies from `p`, rounded up.
fn reach(b: Vec3<Ivl>, p: Point3) -> f64 {
    let e = |i: Ivl, x: f64| {
        let d = i - Ivl::from(x);
        Ivl::from(d.mag())
    };
    Vec3::new(e(b.x, p.x), e(b.y, p.y), e(b.z, p.z)).norm().hi
}

/// The system's value on a box: `Ok(None)` where it has no enclosure there, `Err` where the
/// box left a support's home piece.
type Tried = Result<Option<Value<Ivl>>, Miss>;

/// The spine's point and first `N` derivatives over `ts`: over an interval, those of every
/// piece it meets; at a point, the piece's on `side` (a NURBS spine's derivatives may jump at
/// a knot). The trace reads the spine past its ends where the round runs out past a vertex,
/// and its stations there are on the end piece continued, so an interval wholly past an end
/// takes the end piece continued too ([`scx_curve::Curve::enclose_derivs_continued`]). The
/// interval evaluator there is many times the continued piece's variation: row `PF1756`, a
/// twisted sweep's rational helical rim read up to 0.031 past an end of its 0.524 range,
/// where it is the whole line; row `PF1906`, a slot wall's fitted cubic edge on a spindle
/// read 0.02 past its end, where the second derivative's box was 34 wide (the third's 0.007)
/// and the rail's series there was unenclosed at every step size.
pub(super) fn spine_over<const N: usize>(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
) -> CurveJet<N, Ivl> {
    let spine = blend.spine();
    if ts.lo == ts.hi {
        spine.jet_over::<N>(ts, side)
    } else {
        spine.enclose_derivs_continued::<N>(ts)
    }
}

/// The station's system over `ts` about `x`, each support's patch homed at `x`: the
/// function [`over`] proves on, for [`over_box`] and [`contraction_over`].
fn system_over(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    x: [f64; 4],
) -> Option<impl Fn([Ivl; 4]) -> Tried + '_> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    let (ci, di) = heading_over(blend, ts, side);
    let [h1, h2] = uvs(x);
    let (p1, p2) = (Patch::at(surfaces[0], h1)?, Patch::at(surfaces[1], h2)?);
    Some(move |y: [Ivl; 4]| -> Tried {
        let [u1, v1, u2, v2] = y;
        if !(in_piece(surfaces[0], h1, u1, v1) && in_piece(surfaces[1], h2, u2, v2)) {
            return Err(Miss::KnotLine);
        }
        let (Some(a), Some(b)) = (p1.jet(u1, v1), p2.jet(u2, v2)) else {
            return Ok(None);
        };
        let v = system(
            &foot(&a, signs[0]),
            &foot(&b, signs[1]),
            size_at(size, ts),
            ci,
            di,
        );
        Ok(value_finite(&v).then_some(v))
    })
}

/// A bound on the two offset points' distance `|v1 - v2|` along a straight run of feet
/// (research 80, `BL52c`): the feet's parameters `mid + s d` for every `s` in `steps`, over
/// the spine run `ts`, each support's patch homed at `home`. `mid` encloses the run's middle
/// and `y` the whole run. The centred form along the run, `g(mid) + (J(y) d) steps` with
/// `g = v1 - v2`, keeps that every unknown moves with the same `s`: a box's own enclosure
/// would let each foot move apart and bound only by the box's width. The distance is zero
/// where the run holds a station, and bounds how far each of its pairs of feet stands from
/// a ball tangent to both supports. [`Miss::KnotLine`] where `y` leaves a home piece,
/// [`Miss::NoBox`] where the system has no enclosure there.
pub(super) fn gap_along(
    blend: &Blend,
    ts: Ivl,
    home: [f64; 4],
    mid: [Ivl; 4],
    y: [Ivl; 4],
    d: [Ivl; 4],
    steps: Ivl,
) -> Result<f64, Miss> {
    let value = system_over(blend, ts, Approach::Above, home).ok_or(Miss::NoBox)?;
    let [c1, c2] = value(mid)?.ok_or(Miss::NoBox)?.centres;
    // past a home arc's end the surface's own parameter is not the arc's: the run is read on
    // the arc where its points are, and what they moved by is owed
    let mut read = y;
    let mut moved = [0.0_f64; 4];
    for ((r, m), h) in read
        .iter_mut()
        .zip(&mut moved)
        .zip(breaks::homes(blend, home))
    {
        if let Some(h) = h {
            let (x, _) = h.read(*r).ok_or(Miss::NoBox)?;
            *m = (Ivl::from(x.hi) - Ivl::from(r.hi))
                .hi
                .max((Ivl::from(r.lo) - Ivl::from(x.lo)).hi)
                .max(0.0);
            if x == *r {
                *m = 0.0;
            }
            *r = x;
        }
    }
    let columns = value(read)?.ok_or(Miss::NoBox)?.columns;
    let zero = Ivl::from(0.0);
    let mut slope = Vec3::new(zero, zero, zero);
    for (col, dk) in columns.iter().zip(d) {
        let [x, y, z, _] = *col;
        slope = slope + Vec3::new(x, y, z) * dk;
    }
    let mut gap = reach(c1 - c2 + slope * steps, Point3::ORIGIN);
    for (col, m) in columns.iter().zip(moved) {
        if m > 0.0 {
            let [x, y, z, _] = *col;
            gap = (Ivl::from(gap) + Vec3::new(x, y, z).norm() * Ivl::from(m)).hi;
        }
    }
    if gap.is_finite() {
        Ok(gap)
    } else {
        Err(Miss::NoBox)
    }
}

/// The box about `x` of radii `radius`.
fn boxed(x: [f64; 4], radius: [f64; 4]) -> [Ivl; 4] {
    core::array::from_fn(|i| {
        let (m, r) = (at(x, i), at(radius, i));
        Ivl::new(m - r, m + r)
    })
}

fn at(v: [f64; 4], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(f64::NAN)
}

/// The Jacobian's rows from its columns.
fn rows_of(columns: &[[Ivl; 4]; 4]) -> [[Ivl; 4]; 4] {
    core::array::from_fn(|r| {
        core::array::from_fn(|c| {
            columns
                .get(c)
                .and_then(|col| col.get(r))
                .copied()
                .unwrap_or_else(Ivl::whole)
        })
    })
}

/// [`over`] with the first box given: Krawczyk's test over `ts` on the box about `x` of
/// radii `radius`, widened (only the components where `K` pokes out, by the rule of
/// `krawczyk_region`'s second widening) for at most [`BOX_STEPS`] steps. A span knows the
/// box its feet sweep (its end stations' proved boxes), where Newton's step at its middle
/// does not: the step there is the Hermite middle's error, far smaller than the sweep, and
/// a search grown from it by 1.5 a step does not reach the sweep in its steps.
pub(super) fn over_box(blend: &Blend, ts: Ivl, x: [f64; 4], radius: [f64; 4]) -> Option<Over> {
    over_box_met(blend, ts, x, radius).ok()
}

/// Row `PF2590` (c): the ball's centre (the first support's offset point) enclosed at every
/// `t` of `ts` on the branch through `x`, with the box Krawczyk's test ran on (the system has
/// one root in it at each `t`); `None` where [`over_box`] does not prove the box.
pub(super) fn centre_over(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
) -> Option<(Vec3<Ivl>, [Ivl; 4])> {
    let ov = over_box(blend, ts, x, radius)?;
    let value = system_over(blend, ts, Approach::Above, x)?;
    let v = value(ov.root).ok()??;
    let [c, _] = v.centres;
    Some((c, ov.region))
}

/// [`over_box`], naming why it failed as [`over_met`] does.
pub(super) fn over_box_met(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
) -> Result<Over, Miss> {
    let value = system_over(blend, ts, Approach::Above, x).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?.ok_or(Miss::NoBox)?;
    let c_inv = point_columns(Some(&at_x))
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let start = centred_start(blend, ts, x, &c_inv, at_x.f).ok_or(Miss::NoBox)?;
    let mut radius = radius;
    for _ in 0..BOX_STEPS {
        if !radius.iter().all(|r| r.is_finite()) {
            return Err(Miss::NoBox);
        }
        let y = boxed(x, radius);
        let rows = rows_of(&value(y)?.ok_or(Miss::NoBox)?.columns);
        let (cm, _) = contraction(&c_inv, &rows);
        let delta: [Ivl; 4] = core::array::from_fn(|i| {
            y.get(i).copied().unwrap_or_else(Ivl::whole) - Ivl::from(at(x, i))
        });
        let k = plus_c_times(start, &cm, &delta);
        let out: [bool; 4] = core::array::from_fn(|i| match (k.get(i), y.get(i)) {
            (Some(a), Some(b)) => !(a.lo > b.lo && a.hi < b.hi),
            _ => true,
        });
        if !out.contains(&true) {
            let root: [Ivl; 4] = core::array::from_fn(|i| match (k.get(i), y.get(i)) {
                (Some(a), Some(b)) => Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi)),
                _ => Ivl::whole(),
            });
            let columns = value(root)?.ok_or(Miss::NoBox)?.columns;
            return Ok(Over {
                root,
                region: y,
                columns,
            });
        }
        for (i, r) in radius.iter_mut().enumerate() {
            if out.get(i) == Some(&true) {
                let (ki, m) = (k.get(i).copied().unwrap_or_else(Ivl::whole), at(x, i));
                let reach = (ki.lo - m).abs().max((ki.hi - m).abs());
                *r = 1.5 * reach.max(*r) + 1e-12 * (1.0 + m.abs());
            }
        }
    }
    Err(Miss::NoBox)
}

/// Krawczyk's first sum `x - C F(x, ts)` over the run `ts`, the tighter of two enclosures:
/// `F` with the spine enclosed over `ts` (`wide`), and the centred form
/// `F(x, t_m) + (C F_t(x, ts)) (ts - t_m)`, `t_m` the middle. The centred form multiplies
/// by the preconditioner before the run's width, so the feet's motion along the spine,
/// `-C F_t`, about the true rate, enters once; enclosing the spine's point and tangent over
/// the run apart loses that the two move together, and where the system is ill-conditioned
/// (a ball nearly as wide as the rim it rounds) `C` magnifies the loss many times.
fn centred_start(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    c_inv: &[[f64; 4]; 4],
    wide: [Ivl; 4],
) -> Option<[Ivl; 4]> {
    let mid = x.map(Ivl::from);
    let wide = start_minus_y(mid, c_inv, &wide);
    let tm = ts.mid();
    let at_mid = system_over(blend, Ivl::from(tm), Approach::Above, x)?(mid)
        .ok()??
        .f;
    let slope = super::net::system_slope(blend, ts, x)?;
    let dt = ts - Ivl::from(tm);
    let rate = start_minus_y([Ivl::from(0.0); 4], c_inv, &slope);
    let centred = start_minus_y(mid, c_inv, &at_mid);
    Some(core::array::from_fn(|i| {
        let get = |v: &[Ivl; 4]| v.get(i).copied().unwrap_or_else(Ivl::whole);
        let (w, c, r) = (get(&wide), get(&centred), get(&rate));
        let c = c + r * dt;
        let (lo, hi) = (w.lo.max(c.lo), w.hi.min(c.hi));
        if lo <= hi { Ivl::new(lo, hi) } else { c }
    }))
}

/// Krawczyk's contraction `||I - C F'||` for the system over `ts` on the box about `x` of
/// radii `radius`, `C` the inverse of `F'` at `x`: below 1 where the test on that box can
/// pass. Two norms of it: the lesser of the rows' sums and the rows' sums with each unknown
/// measured as the distance it moves its foot ([`foot_scales`]), which does not depend on
/// the units the supports' parameters are in and whose growth sizes the trace's steps; and
/// the rows' sums alone.
/// [`Miss::KnotLine`] where the box met a NURBS support's interior knot line (research 80,
/// `BL45`).
pub(super) fn contraction_over(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
) -> Result<[f64; 2], Miss> {
    let value = system_over(blend, ts, Approach::Above, x).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?;
    let scales = at_x.as_ref().and_then(|v| foot_scales(&v.columns));
    let c_inv = point_columns(at_x.as_ref())
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let rows = rows_of(&value(boxed(x, radius))?.ok_or(Miss::NoBox)?.columns);
    let (cm, plain) = contraction(&c_inv, &rows);
    let q = scales.map_or(plain, |d| plain.min(scaled_contraction(&cm, &d)));
    if q.is_finite() {
        Ok([q, plain])
    } else {
        Err(Miss::NoBox)
    }
}

/// The weights of a norm that does not depend on the supports' parameters' units, as
/// [`scaled_contraction`] and [`scx_algo::krawczyk::radii_in`] take them (`|x|_d = max_i
/// |x_i| / d_i`): `d_i` is the reciprocal of how far unknown `i` moves its support's offset
/// point per unit, from the system's Jacobian by columns (its first three rows are the two
/// offset points' difference). `None` where one is not positive and finite.
pub(super) fn foot_scales(columns: &[[Ivl; 4]; 4]) -> Option<[f64; 4]> {
    let d = columns.map(|[x, y, z, _]| {
        let [x, y, z] = [x.mid(), y.mid(), z.mid()];
        1.0 / Vec3::new(x, y, z).length()
    });
    d.iter().all(|&v| v > 0.0 && v.is_finite()).then_some(d)
}

/// The steps [`over_box`] widens for, as `krawczyk_region`'s.
const BOX_STEPS: usize = 8;

// ------------------------------------------------------------------- across a knot line

impl KnotLine {
    /// The feet's unknown the line pins, of `u1, v1, u2, v2`.
    pub(super) fn index(self) -> usize {
        let d = match self.axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        2 * self.support + d
    }

    /// The feet's parameters from the pinned system's unknowns `y = [t, the other three]`:
    /// `t`, and the four with the knot put back in its place.
    fn feet<T: Copy>(self, y: [T; 4], knot: T) -> (T, [T; 4]) {
        let [t, a, b, c] = y;
        let x = match self.index() {
            0 => [knot, a, b, c],
            1 => [a, knot, b, c],
            2 => [a, b, knot, c],
            _ => [a, b, c, knot],
        };
        (t, x)
    }

    /// The pinned system's unknowns from `t` and the feet's parameters.
    fn unknowns<T: Copy>(self, t: T, x: [T; 4]) -> [T; 4] {
        let [a, b, c, d] = x;
        match self.index() {
            0 => [t, b, c, d],
            1 => [t, a, c, d],
            2 => [t, a, b, d],
            _ => [t, a, b, c],
        }
    }
}

/// A foot in the dual numbers over `t`, held fixed (its partials along `t` zero).
fn fixed(f: &Foot<Ivl>) -> Foot<D1<Ivl>> {
    let c = |v: Ivl| D1 {
        v,
        du: Ivl::from(0.0),
        dv: Ivl::from(0.0),
    };
    let l = |v: Vec3<Ivl>| Vec3::new(c(v.x), c(v.y), c(v.z));
    Foot {
        p: l(f.p),
        su: l(f.su),
        sv: l(f.sv),
        m: l(f.m),
        mu: l(f.mu),
        mv: l(f.mv),
    }
}

/// The unit normal of every surface between two pieces on their common knot line, `lo` and
/// `hi` the pieces' feet there and `hull` the normal of their jets' hull's foot: `hull`
/// narrowed to the arc between the pieces' normals. On the line the pieces share their
/// point and their partials along it, so the blend `S_θ` of the two has the normal
/// `(1 - θ) n_lo + θ n_hi`, whose unit vector lies on the arc from `m_lo` to `m_hi`: within
/// `1 - cos(δ / 2)` of the chord between them, `δ` the angle between, and so within the
/// componentwise hull of the two widened by that much. The hull of the jets alone loses
/// that the normal only turns: the cross-boundary partial's length differs between the
/// pieces (a `C0` knot line), and normalising its hull spreads the normal by the relative
/// difference.
fn crease_normal(lo: &Foot<Ivl>, hi: &Foot<Ivl>, hull: Vec3<Ivl>) -> Vec3<Ivl> {
    let cos = lo.m.dot(hi.m).lo.min(1.0);
    // 1 - cos(δ/2) = 1 - sqrt((1 + cos δ) / 2), rounded up
    let half = (Ivl::from(1.0) + Ivl::from(cos)) / Ivl::from(2.0);
    let bulge = (Ivl::from(1.0) - half.sqrt()).hi.max(0.0);
    let arc = |a: Ivl, b: Ivl, h: Ivl| {
        let w = a.hull(b);
        let (lo, hi) = (
            round_down(w.lo - bulge).max(h.lo),
            round_up(w.hi + bulge).min(h.hi),
        );
        if lo <= hi { Ivl::new(lo, hi) } else { h }
    };
    Vec3::new(
        arc(lo.m.x, hi.m.x, hull.x),
        arc(lo.m.y, hi.m.y, hull.y),
        arc(lo.m.z, hi.m.z, hull.z),
    )
}

/// The pinned system's value and Jacobian (by columns: `t`, then the three free feet's
/// parameters) on the box `y`, the line's support enclosed by the hull of its two pieces'
/// jets there: `Ok(None)` where it has no enclosure, `Err` where the box leaves a piece
/// along another line.
type PinnedTried = Result<Option<([Ivl; 4], [[Ivl; 4]; 4])>, Miss>;

/// The pinned system of `blend` across `line`, each support's patch homed at `x` (the
/// pinned support's at both pieces): the function [`pinned_over`] proves on.
fn pinned_system(
    blend: &Blend,
    line: KnotLine,
    x: [f64; 4],
) -> Option<impl Fn([Ivl; 4]) -> PinnedTried + '_> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    let homes = uvs(x);
    let below = |s: usize| -> [Approach; 2] {
        match (s == line.support, line.axis) {
            (false, _) => ABOVE,
            (true, ParamAxis::U) => [Approach::Below, Approach::Above],
            (true, ParamAxis::V) => [Approach::Above, Approach::Below],
        }
    };
    let patch = |s: usize, sides| Patch::at_from(*surfaces.get(s)?, *homes.get(s)?, sides);
    let lo = [patch(0, below(0))?, patch(1, below(1))?];
    let hi = [patch(0, ABOVE)?, patch(1, ABOVE)?];
    let free: [usize; 3] = match line.index() {
        0 => [1, 2, 3],
        1 => [0, 2, 3],
        2 => [0, 1, 3],
        _ => [0, 1, 2],
    };
    Some(move |y: [Ivl; 4]| -> PinnedTried {
        let (t, xs) = line.feet(y, Ivl::from(line.knot));
        let [h1, h2] = homes;
        let [u1, v1, u2, v2] = xs;
        if !(in_piece(surfaces[0], h1, u1, v1) && in_piece(surfaces[1], h2, u2, v2)) {
            return Err(Miss::KnotLine);
        }
        let foot_of = |s: usize, u, v| -> Option<Foot<Ivl>> {
            let sign = *signs.get(s)?;
            let h = hi.get(s)?.jet(u, v)?;
            if s != line.support {
                return Some(foot(&h, sign));
            }
            let l = lo.get(s)?.jet(u, v)?;
            let mut f = foot(&l.hull(&h), sign);
            f.m = crease_normal(&foot(&l, sign), &foot(&h, sign), f.m);
            Some(f)
        };
        let (Some(a), Some(b)) = (foot_of(0, u1, v1), foot_of(1, u2, v2)) else {
            return Ok(None);
        };
        let sj = blend.spine().enclose_derivs_over::<2>(t);
        // the plane's direction and its rate: C' and C'', or D and D' on a still end's span
        let [d0, d1] = match blend.lead_over(t) {
            Some(l) => {
                let lj = l.over::<1>(t, Approach::Above);
                let [d1] = lj.d;
                [Vec3::new(lj.point.x, lj.point.y, lj.point.z), d1]
            }
            None => sj.d,
        };
        let c0 = sj.d[0];
        let dual = |v: Ivl, d: Ivl| D1 {
            v,
            du: d,
            dv: Ivl::from(0.0),
        };
        let c = Vec3::new(
            dual(sj.point.x, c0.x),
            dual(sj.point.y, c0.y),
            dual(sj.point.z, c0.z),
        );
        let d = Vec3::new(dual(d0.x, d1.x), dual(d0.y, d1.y), dual(d0.z, d1.z));
        let v = system(&fixed(&a), &fixed(&b), size_at(size, D1::u(t)), c, d);
        let f = v.f.map(|x| x.v);
        let tcol = v.f.map(|x| x.du);
        let col = |k: usize| -> [Ivl; 4] {
            v.columns
                .get(k)
                .map_or([Ivl::whole(); 4], |c| c.map(|x| x.v))
        };
        let [i, j, k] = free;
        let columns = [tcol, col(i), col(j), col(k)];
        let ok = f
            .iter()
            .chain(columns.iter().flatten())
            .all(|x| x.is_finite());
        Ok(ok.then_some((f, columns)))
    })
}

/// Every station of every surface between `line`'s two pieces (each continued past the
/// line, and the crease between them) at a `t` of `ts` whose feet's parameters lie in `x`:
/// the feet, their unit normals towards the ball, the centre and the first radius, as the
/// net's sections read them, enclosed (the centre and radius whole for setbacks, whose
/// chord reads only the feet). The line's support is read through the hull of its
/// pieces' jets with [`crease_normal`]'s normal, as [`pinned_system`] reads it on the line.
/// `None` where an enclosure is not finite or the box leaves a piece along another line.
pub(super) fn crossing_feet(
    blend: &Blend,
    line: KnotLine,
    ts: Ivl,
    x: [Ivl; 4],
) -> Option<CrossingFeet> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let homes = uvs(x.map(Ivl::mid));
    let mut boxes = [[Ivl::from(0.0); 2]; 2];
    let mut feet = Vec::with_capacity(2);
    for (s, ((surface, sign), home)) in surfaces.iter().zip(signs).zip(homes).enumerate() {
        let (u, v) = (*x.get(2 * s)?, *x.get(2 * s + 1)?);
        *boxes.get_mut(s)? = [u, v];
        if s != line.support {
            if !in_piece(surface, home, u, v) {
                return None;
            }
            let h = Patch::at(surface, home)?.jet(u, v)?;
            feet.push((h.p, foot(&h, sign).m));
            continue;
        }
        // the box straddles the line: each side of it within its own piece
        let k = line.knot;
        let (across, sides) = match line.axis {
            ParamAxis::U => (u, [Approach::Below, Approach::Above]),
            ParamAxis::V => (v, [Approach::Above, Approach::Below]),
        };
        let at = match line.axis {
            ParamAxis::U => Point2::new(k, home.y),
            ParamAxis::V => Point2::new(home.x, k),
        };
        let part = |lo: f64, hi: f64| -> bool {
            let side = Ivl::new(lo, hi);
            let h = 0.5 * (lo + hi);
            match line.axis {
                ParamAxis::U => in_piece(surface, Point2::new(h, home.y), side, v),
                ParamAxis::V => in_piece(surface, Point2::new(home.x, h), u, side),
            }
        };
        let below_ok = across.lo >= k || part(across.lo, k);
        let above_ok = part(k, across.hi.max(k));
        if !(below_ok && above_ok) {
            return None;
        }
        let l = Patch::at_from(surface, at, sides)?.jet(u, v)?;
        let h = Patch::at(surface, at)?.jet(u, v)?;
        let both = l.hull(&h);
        let m = crease_normal(&foot(&l, sign), &foot(&h, sign), foot(&both, sign).m);
        feet.push((both.p, m));
    }
    let [(p1, m1), (p2, m2)] = <[(Vec3<Ivl>, Vec3<Ivl>); 2]>::try_from(feet).ok()?;
    // the centre off the first foot (a chamfer's chord reads only the feet)
    let r = match size_at(blend.size(), ts) {
        SizeAt::Radii(r1, _) => r1,
        SizeAt::Width(w) => {
            let g = m1 - m2;
            w / g.dot(g).sqrt()
        }
        SizeAt::Setbacks(..) => Ivl::whole(),
    };
    let c = p1 + m1 * r;
    let out = CrossingFeet {
        f: [p1, p2],
        m: [m1, m2],
        c,
        r,
    };
    let fin = |v: Vec3<Ivl>| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    out.f.iter().chain(&out.m).all(|v| fin(*v)).then_some(out)
}

/// [`crossing_feet`]'s enclosures.
pub(super) struct CrossingFeet {
    pub(super) f: [Vec3<Ivl>; 2],
    pub(super) m: [Vec3<Ivl>; 2],
    pub(super) c: Vec3<Ivl>,
    pub(super) r: Ivl,
}

/// The crossing of `line` by the rails, from the station at `t` with feet's parameters `x`
/// near it: Newton's root of the pinned system's middles, then Krawczyk's test about it on
/// the hull system ([`KnotCrossing`]). [`Miss::KnotLine`] where a box met another knot line.
pub(super) fn pinned_over(
    blend: &Blend,
    line: KnotLine,
    t: f64,
    x: [f64; 4],
) -> Result<KnotCrossing, Miss> {
    let (_, mut xk) = line.feet(line.unknowns(t, x), line.knot);
    let value = pinned_system(blend, line, xk).ok_or(Miss::NoBox)?;
    let mids = |y: [f64; 4]| -> Result<Linearised4, Miss> {
        Ok(value(y.map(Ivl::from))?.map(|(f, c)| (f.map(Ivl::mid), c.map(|k| k.map(Ivl::mid)))))
    };
    let mid = newton(line.unknowns(t, xk), mids)?.ok_or(Miss::NoBox)?;
    let (_, x_mid) = line.feet(mid, line.knot);
    xk = x_mid;
    let value = pinned_system(blend, line, xk).ok_or(Miss::NoBox)?;
    let (_, cols) = value(mid.map(Ivl::from))?.ok_or(Miss::NoBox)?;
    let c_inv = cols
        .map(|k| k.map(Ivl::mid))
        .inverse_of_columns()
        .ok_or(Miss::NoBox)?;
    let proof = krawczyk_region(
        mid,
        c_inv,
        |y| Ok(value(y)?.map(|(f, _)| f)),
        |y| Ok(value(y)?.map(|(_, c)| c)),
    )?
    .ok_or(Miss::NoBox)?;
    let (t, x) = line.feet(proof.root, Ivl::from(line.knot));
    Ok(KnotCrossing { t, x })
}

type Linearised4 = Option<([f64; 4], [[f64; 4]; 4])>;

#[cfg(test)]
mod tests;
