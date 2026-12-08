// Written for solidcorex. Apache-2.0.
//! The rounded Mixed corner's edges and faces (row `BL65b`; research 80 "`BL65b` as
//! built"): the pin's round path of `calc_mixed_edge_geom` (`blend::blend_corner::mixed`,
//! `chamfer == false`), ported Sampled ([`Owed::MixedCorner`](scx_num::cert::Owed)).
//!
//! **What the pin does.** Each round `B_i` is cut by the other round's rail on `T` swept
//! along `T`'s normal (the trimline, a traced intersection: a parameter curve `pc` on the
//! round's B-spline). `pc` is cut where it crosses the round's knots, the round is composed
//! with it (`c = S(pc)`) and with its cross partial (`ct = S_v(pc)`, the ribbon's field), and
//! the three are made C1 in R^4 together. The wall rail pieces `A–P` and `B–Q`, the seam's
//! lines `V–P` and `V–Q`, and the conic `X–V` in `T` (leaving `X` along the corner's
//! asymptotic direction) close the two faces `L` (`X–A–P–V`) and `U` (`X–V–Q–B`). Each face
//! is the bicubically blended Coons patch in R^4 of its sides' ribbons, the ribbons made
//! first-order and twist compatible across the corners, the field along `X–V` shared by both
//! faces up to its rate `k`.
//!
//! **What scx does.** The same construction on the same algebra (`algebra`, the pin's
//! `mixed/algebra.rs`), with one change of source: the rounds are analytic (a cylinder along
//! a line, a torus about `T`'s normal), so each is written as one exact rational Bezier patch
//! (`u` along the rail, `v` the quarter arc from the rail on `T` to the rail on the wall,
//! end weights 1), and the trimline is traced on it as the pin traces it (row `BL65c`,
//! [`trace_pin`]: the two-point intersection's step choice and its chord-length parameter,
//! cubic Hermite pieces in the round's parameters), against the swept rail as a signed
//! distance (a plane or a cylinder along `T`'s normal). Every later step is the pin's.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::PatchSide;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Surface, SurfaceError};

use super::algebra::{self, Crv, MixedStep, Side, Srf, TwistTerm, V4};
use super::{MixedEdges, MixedError, MixedVertices, chain_into, mixed_vertices, piece, segment};
use crate::Plan;
use crate::plan::Bend;

/// The rounded Mixed corner: its edges (the trimlines as rational B-splines, `A` and `B`
/// moved to their ends), its faces `L` and `U`, and the largest gap of a traced trimline
/// from the true section.
pub(crate) struct Rounded {
    pub(crate) edges: MixedEdges,
    pub(crate) lower: Surface,
    pub(crate) upper: Surface,
    pub(crate) gap: f64,
}

const fn step(s: MixedStep) -> MixedError {
    MixedError::Round { step: s }
}

/// The round of `e` as one rational Bezier patch: `u` along its rail over `around` the
/// rail parameters of `from` and `to` (both on it), `v` its arc from the rail through `from`
/// (`v = 0`) to the rail through `to` (`v = 1`).
pub(super) fn round_patch(
    plan: &Plan,
    e: EdgeId,
    from: Point3,
    to: Point3,
) -> Result<Srf, MixedError> {
    let refuse = MixedError::NotClosedForm { edge: e };
    let (run, _) = crate::runout::run_of(plan, e).ok_or(refuse)?;
    patch_of(&run.exact().ok_or(refuse)?.surface(), e, from, to)
}

/// [`round_patch`] of the round surface `surface` of `e` (a cylinder or a torus), read off
/// a face where no plan holds its run (a round an earlier pass built, row `PF2005`).
pub(crate) fn patch_of(
    surface: &Surface,
    e: EdgeId,
    from: Point3,
    to: Point3,
) -> Result<Srf, MixedError> {
    let refuse = MixedError::NotClosedForm { edge: e };
    // the arc's middle control point and weight in its own plane: centre c, unit ends
    let arc = |c: Point3, ea: Vec3, eb: Vec3, r: f64| -> Result<[V4; 3], MixedError> {
        // one rational quadratic holds any arc short of a half turn (its middle weight
        // `cos(sweep / 2)` positive, its middle point finite)
        let cos = ea.dot(eb);
        if cos.is_nan() || 1.0 + cos <= 0.0 {
            return Err(refuse);
        }
        let w = fmath::cos(0.5 * fmath::acos(cos.clamp(-1.0, 1.0)));
        let mid = c + (ea + eb) * (r / (1.0 + cos));
        Ok([
            algebra::point(c + ea * r, 1.0),
            algebra::point(mid, w),
            algebra::point(c + eb * r, 1.0),
        ])
    };
    match surface {
        Surface::Cylinder(cyl) => {
            let f = cyl.frame();
            let (o, z, r) = (f.origin(), f.z().as_vec(), cyl.radius().mm());
            let h = |p: Point3| (p - o).dot(z);
            let radial = |p: Point3| {
                let d = p - o;
                (d - z * d.dot(z)).normalized().map(UnitVec3::as_vec)
            };
            let (ea, eb) = (radial(from).ok_or(refuse)?, radial(to).ok_or(refuse)?);
            let (h0, h1) = (h(from).min(h(to)), h(from).max(h(to)));
            let pad = 0.5 * (h1 - h0) + r;
            let (h0, h1) = (h0 - pad, h1 + pad);
            let mut p = Vec::with_capacity(6);
            for hh in [h0, h1] {
                p.extend(arc(o + z * hh, ea, eb, r)?);
            }
            Ok(Srf {
                du: 1,
                dv: 2,
                ub: vec![h0, h1],
                vb: vec![0.0, 1.0],
                p: vec![p],
            })
        }
        Surface::Torus(t) => {
            let f = t.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let (x, y) = (f.x().as_vec(), f.y().as_vec());
            let (big, r) = (t.major().mm(), t.minor().mm());
            // a point's angle about the axis, its distance from it and its height
            let polar = |p: Point3| {
                let d = p - o;
                let (a, b) = (d.dot(x), d.dot(y));
                (fmath::atan2(b, a), (a * a + b * b).sqrt(), d.dot(z))
            };
            let (pa, ra, za) = polar(from);
            let (mut pb, rb, zb) = polar(to);
            let turn = 2.0 * core::f64::consts::PI;
            pb += turn * ((pa - pb) / turn).round();
            // the profile's arc in (distance, height): tube centre (R, 0)
            let ea = Vec3::new((ra - big) / r, (za) / r, 0.0);
            let eb = Vec3::new((rb - big) / r, (zb) / r, 0.0);
            let prof = arc(Point3::new(big, 0.0, 0.0), ea, eb, r)?;
            let (p0, p1) = (pa.min(pb), pa.max(pb));
            let pad = 0.5 * (p1 - p0) + 0.05;
            let (p0, p1) = (p0 - pad, p1 + pad);
            let half = 0.5 * (p1 - p0);
            if !(half > 0.0 && half < 0.25 * turn) {
                return Err(refuse);
            }
            let ch = fmath::cos(half);
            let dir = |ang: f64| x * fmath::cos(ang) + y * fmath::sin(ang);
            let mut p = Vec::with_capacity(9);
            for (ang, scale) in [(p0, 1.0), (p0 + half, ch), (p1, 1.0)] {
                for q in prof {
                    let w = q[3];
                    let (rho, zeta) = (q[0] / w, q[1] / w);
                    let pt = o + dir(ang) * (rho / scale) + z * zeta;
                    p.push(algebra::point(pt, w * scale));
                }
            }
            Ok(Srf {
                du: 2,
                dv: 2,
                ub: vec![p0, p1],
                vb: vec![0.0, 1.0],
                p: vec![p],
            })
        }
        _ => Err(refuse),
    }
}

/// The `u` of [`round_patch`]'s patch `srf` of `e` at the point `p` on the round: a
/// cylinder's height along its axis; a torus's angle about its axis carried to the
/// rational arc's parameter (the arc over `[u0, u1]` about its middle `m`, half sweep `h`,
/// has `tan((angle - m) / 2) = tan(h / 2) (2 s - 1)` at `s = (u - u0) / (u1 - u0)`).
pub(super) fn u_of(plan: &Plan, e: EdgeId, srf: &Srf, p: Point3) -> Result<f64, MixedError> {
    let refuse = MixedError::NotClosedForm { edge: e };
    let (run, _) = crate::runout::run_of(plan, e).ok_or(refuse)?;
    u_on(&run.exact().ok_or(refuse)?.surface(), e, srf, p)
}

/// [`u_of`] on the round surface `surface` of `e` ([`patch_of`]).
pub(super) fn u_on(surface: &Surface, e: EdgeId, srf: &Srf, p: Point3) -> Result<f64, MixedError> {
    let refuse = MixedError::NotClosedForm { edge: e };
    let (u0, u1) = (
        *srf.ub.first().ok_or(refuse)?,
        *srf.ub.last().ok_or(refuse)?,
    );
    match surface {
        Surface::Cylinder(cyl) => {
            let f = cyl.frame();
            Ok((p - f.origin()).dot(f.z().as_vec()))
        }
        Surface::Torus(t) => {
            let f = t.frame();
            let d = p - f.origin();
            let turn = 2.0 * core::f64::consts::PI;
            let mid = 0.5 * (u0 + u1);
            let half = 0.5 * (u1 - u0);
            let mut a = fmath::atan2(d.dot(f.y().as_vec()), d.dot(f.x().as_vec()));
            a += turn * ((mid - a) / turn).round();
            let s = 0.5 + 0.5 * fmath::tan(0.5 * (a - mid)) / fmath::tan(0.5 * half);
            Ok(u0 + s * (u1 - u0))
        }
        _ => Err(refuse),
    }
}

/// The patch's point at `(u, v)` (one patch).
fn at(s: &Srf, u: f64, v: f64) -> Result<Point3, MixedError> {
    let pts = s.p.first().ok_or(step(MixedStep::Table))?;
    let mut col = Vec::with_capacity(s.du + 1);
    for a in 0..=s.du {
        let row = pts
            .get(a * (s.dv + 1)..(a + 1) * (s.dv + 1))
            .ok_or(step(MixedStep::Table))?;
        let c = Crv {
            brk: s.vb.clone(),
            seg: vec![row.to_vec()],
        };
        col.push(algebra::eval(&c, v).map_err(step)?);
    }
    let c = Crv {
        brk: s.ub.clone(),
        seg: vec![col],
    };
    Ok(algebra::project(algebra::eval(&c, u).map_err(step)?))
}

/// The other blend's rail on `T` swept along `n`, as a signed distance: a line's plane or a
/// circle's cylinder.
fn swept(rail: &Curve, n: Vec3, edge: EdgeId) -> Result<impl Fn(Point3) -> f64, MixedError> {
    let refuse = MixedError::RailNotFlat { edge };
    match rail {
        Curve::Line(l) => {
            let m = l.direction().cross(n).normalized().ok_or(refuse)?.as_vec();
            let o = l.origin();
            Ok(Box::new(move |p: Point3| (p - o).dot(m)) as Box<dyn Fn(Point3) -> f64>)
        }
        Curve::Circle(k) => {
            let (c, r) = (k.frame().origin(), k.radius().mm());
            if k.frame().z().as_vec().cross(n).length() > 1e-9 {
                return Err(refuse);
            }
            Ok(Box::new(move |p: Point3| {
                let d = p - c;
                (d - n * d.dot(n)).length() - r
            }) as Box<dyn Fn(Point3) -> f64>)
        }
        _ => Err(refuse),
    }
}

/// The root in `u` of `g(S(u, v))` on the patch's `u` span: the one sign change among 64
/// samples, refined by the Illinois rule.
fn root_u(s: &Srf, g: &dyn Fn(Point3) -> f64, v: f64) -> Result<f64, MixedError> {
    const N: usize = 64;
    let miss = step(MixedStep::Trimline);
    let (lo, hi) = (*s.ub.first().ok_or(miss)?, *s.ub.last().ok_or(miss)?);
    let f = |u: f64| at(s, u, v).map(g);
    let mut found = None;
    let mut prev = (lo, f(lo)?);
    for i in 1..=N {
        let u = lo + (hi - lo) * (i as f64) / (N as f64);
        let cur = (u, f(u)?);
        if prev.1 == 0.0 {
            if found.is_some() {
                return Err(miss);
            }
            found = Some((prev.0, prev.0, 0.0, 0.0));
        } else if prev.1 * cur.1 < 0.0 {
            if found.is_some() {
                return Err(miss);
            }
            found = Some((prev.0, cur.0, prev.1, cur.1));
        }
        prev = cur;
    }
    let (mut a, mut b, mut fa, mut fb) = found.ok_or(miss)?;
    if fa == 0.0 {
        return Ok(a);
    }
    let mut side = 0;
    for _ in 0..200 {
        let c = (a * fb - b * fa) / (fb - fa);
        let fc = f(c)?;
        if fc == 0.0 || (b - a).abs() <= 1e-15 * (1.0 + a.abs().max(b.abs())) {
            return Ok(c);
        }
        if fc * fb < 0.0 {
            a = b;
            fa = fb;
            side = 0;
        } else {
            if side == 1 {
                fa *= 0.5;
            }
            side = 1;
        }
        b = c;
        fb = fc;
    }
    Ok(b)
}

/// The largest turn of the tangent over one traced span: the pin's two-point
/// intersection's angle tolerance, 30 degrees.
const TURN: f64 = core::f64::consts::PI / 6.0;

/// One step's outcome: the point, whether its span holds, the span's distance and turn,
/// and whether the step was clipped at the far rail.
type Tried = Option<(Tp, bool, f64, f64, bool)>;

/// One traced point of the trimline: its parameters on the round, its place, its unit
/// tangent, the rates of the parameters along it, and its chord-length parameter.
#[derive(Debug, Clone, Copy)]
struct Tp {
    uv: [f64; 2],
    p: Point3,
    t: Vec3,
    rate: [f64; 2],
    s: f64,
}

/// The round's point and first partials at `(u, v)`, by central differences.
fn partials(s: &Srf, u: f64, v: f64) -> Result<(Point3, Vec3, Vec3), MixedError> {
    let miss = step(MixedStep::Trimline);
    let span = s.ub.last().ok_or(miss)? - s.ub.first().ok_or(miss)?;
    let vspan = s.vb.last().ok_or(miss)? - s.vb.first().ok_or(miss)?;
    let (hu, hv) = (1e-6 * span, 1e-6 * vspan);
    let su = (at(s, u + hu, v)? - at(s, u - hu, v)?) * (0.5 / hu);
    let sv = (at(s, u, v + hv)? - at(s, u, v - hv)?) * (0.5 / hv);
    Ok((at(s, u, v)?, su, sv))
}

/// The wall's distance gradient at `p`, by central differences.
fn grad(g: &dyn Fn(Point3) -> f64, p: Point3) -> Vec3 {
    let h = 1e-6 * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()));
    let d = |e: Vec3| (g(p + e * h) - g(p - e * h)) / (2.0 * h);
    Vec3::new(
        d(Vec3::new(1.0, 0.0, 0.0)),
        d(Vec3::new(0.0, 1.0, 0.0)),
        d(Vec3::new(0.0, 0.0, 1.0)),
    )
}

/// The traced point at `uv` with its tangent along `along` and its rates (least squares
/// on the round's partials); `s` is left to the caller.
fn traced_at(
    s: &Srf,
    g: &dyn Fn(Point3) -> f64,
    uv: [f64; 2],
    along: Vec3,
) -> Result<Tp, MixedError> {
    let miss = step(MixedStep::Trimline);
    let (p, su, sv) = partials(s, uv[0], uv[1])?;
    let t = su
        .cross(sv)
        .cross(grad(g, p))
        .normalized()
        .ok_or(miss)?
        .as_vec();
    let t = if t.dot(along) < 0.0 { t * -1.0 } else { t };
    let (g11, g12, g22) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = g11 * g22 - g12 * g12;
    if det.is_nan() || det <= 0.0 {
        return Err(miss);
    }
    let (r1, r2) = (su.dot(t), sv.dot(t));
    Ok(Tp {
        uv,
        p,
        t,
        rate: [(g22 * r1 - g12 * r2) / det, (g11 * r2 - g12 * r1) / det],
        s: 0.0,
    })
}

/// The point of the round on the wall nearest `guess` in the plane through `q` across `t`
/// (the pin's local intersection in its trace), by Newton's method.
fn refine(
    s: &Srf,
    g: &dyn Fn(Point3) -> f64,
    guess: [f64; 2],
    q: Point3,
    t: Vec3,
    tol: f64,
) -> Result<Option<[f64; 2]>, MixedError> {
    let [mut u, mut v] = guess;
    for _ in 0..32 {
        let (p, su, sv) = partials(s, u, v)?;
        let n = grad(g, p);
        let f = [g(p), (p - q).dot(t)];
        let j = [[n.dot(su), n.dot(sv)], [t.dot(su), t.dot(sv)]];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det.is_nan() || det == 0.0 {
            return Ok(None);
        }
        let du = (f[0] * j[1][1] - f[1] * j[0][1]) / det;
        let dv = (f[1] * j[0][0] - f[0] * j[1][0]) / det;
        u -= du;
        v -= dv;
        if (su * du + sv * dv).length() <= 1e-6 * tol {
            let ok = g(at(s, u, v)?).abs() <= tol;
            return Ok(ok.then_some([u, v]));
        }
    }
    Ok(None)
}

/// The cubic Hermite blend of `a`, `da`, `b`, `db` at `w` in `[0, 1]`: weights of the four.
fn hermite(w: f64) -> [f64; 4] {
    let (w2, w3) = (w * w, w * w * w);
    [
        2.0 * w3 - 3.0 * w2 + 1.0,
        w3 - 2.0 * w2 + w,
        -2.0 * w3 + 3.0 * w2,
        w3 - w2,
    ]
}

/// The pin's span test (`TestSpanAccuracy`): the tangent's turn within [`TURN`], and at
/// five inner stations the round's point of the span's Hermite in its parameters within
/// `tol` of the span's 3D Hermite (and that within `tol` of the wall). Returns whether
/// the span holds, the largest distance and the turn.
fn span(
    s: &Srf,
    g: &dyn Fn(Point3) -> f64,
    a: &Tp,
    b: &Tp,
    tol: f64,
) -> Result<(bool, f64, f64), MixedError> {
    let h = b.s - a.s;
    let turn = fmath::acos(a.t.dot(b.t).clamp(-1.0, 1.0));
    if turn > TURN && h > 1e-14 {
        return Ok((false, 0.0, turn));
    }
    let mut dev: f64 = 0.0;
    for i in 1..=5 {
        let [h0, h1, h2, h3] = hermite(f64::from(i) / 6.0);
        let (au, bu) = (a.uv, b.uv);
        let (ar, br) = (a.rate, b.rate);
        let uv = [
            au[0] * h0 + ar[0] * h * h1 + bu[0] * h2 + br[0] * h * h3,
            au[1] * h0 + ar[1] * h * h1 + bu[1] * h2 + br[1] * h * h3,
        ];
        let c = a.p + ((b.p - a.p) * h2 + a.t * (h * h1) + b.t * (h * h3));
        let d = at(s, uv[0], uv[1])?.distance(c).max(g(c).abs());
        dev = dev.max(d);
        if d > tol && h > 1e-14 {
            return Ok((false, dev, turn));
        }
    }
    Ok((true, dev, turn))
}

/// The trimline from `from` (on the round's `v = 0` rail) to its end on the `v = 1` rail,
/// traced as the pin traces it (its two-point surface intersection's `TraceCurve`): steps
/// from `100 tol`, shortened by 1.5 until the span holds ([`span`]), lengthened by 1.5 while
/// the span is easy (under an eighth of `tol`, a quarter of [`TURN`]), the last step
/// clipped to the `v = 1` rail; each point's parameter is the previous one's plus the
/// chord to it, and a last span under a tenth of the one before is merged into it where
/// the merged span holds. The pieces are cubic Hermite in the round's parameters on that
/// parameter, normalised to `[0, 1]`; also the largest span distance.
///
/// Each step tried (a refined point and its span's seven samples) charges one unit of
/// `budget` and polls `stop` (PF1442): up to 5000 points, each after up to about 70
/// shortenings.
fn trace_pin(
    s: &Srf,
    g: &dyn Fn(Point3) -> f64,
    ends: [[f64; 2]; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Crv, f64), Halted> {
    let miss = step(MixedStep::Trimline);
    let top = *s.vb.last().ok_or(miss)?;
    let [a, b] = ends;
    let along = at(s, b[0], b[1])? - at(s, a[0], a[1])?;
    let start = traced_at(s, g, a, along)?;
    let mut pts = vec![start];
    let mut gap: f64 = 0.0;
    let mut h = 100.0 * tol;
    // one step of length `h` from `prev`: the point, whether its span holds, its
    // distance and turn, and whether the step was clipped at the far rail
    let step_of = |prev: &Tp, h: f64| -> Result<Tried, MixedError> {
        let mut h = h;
        let mut clipped = false;
        if prev.rate[1] > 0.0 && prev.uv[1] + prev.rate[1] * h > top {
            h = (top - prev.uv[1]) / prev.rate[1];
            clipped = true;
        }
        if h.is_nan() || h <= 0.0 {
            return Ok(None);
        }
        let guess = [prev.uv[0] + prev.rate[0] * h, prev.uv[1] + prev.rate[1] * h];
        let next = if clipped {
            Some([root_u(s, g, top)?, top])
        } else {
            let q = at(s, guess[0], guess[1])?.midpoint(prev.p + prev.t * h);
            refine(s, g, guess, q, prev.t, tol)?
        };
        let Some(uv) = next else {
            return Ok(None);
        };
        let mut n = traced_at(s, g, uv, prev.t)?;
        n.s = prev.s + n.p.distance(prev.p);
        let (ok, dev, turn) = span(s, g, prev, &n, tol)?;
        Ok(Some((n, ok, dev, turn, clipped)))
    };
    let mut attempt = |prev: &Tp, h: f64| -> Result<Tried, Halted> {
        stop.check().map_err(|_| Halted::Stopped)?;
        budget.charge(1).map_err(Halted::Exhausted)?;
        Ok(step_of(prev, h)?)
    };
    let mut done = false;
    while !done {
        if pts.len() > 5000 {
            return Err(miss.into());
        }
        let prev = *pts.last().ok_or(miss)?;
        let mut got = attempt(&prev, h)?;
        let mut decreased = false;
        while !matches!(got, Some((_, true, ..))) {
            h /= 1.5;
            if h < 1e-13 {
                return Err(miss.into());
            }
            decreased = true;
            got = attempt(&prev, h)?;
        }
        let Some((mut next, _, mut dev, turn, mut clipped)) = got else {
            return Err(miss.into());
        };
        if !clipped && !decreased && dev < tol / 8.0 && turn < TURN / 4.0 {
            let mut last = next.s;
            let mut good = true;
            loop {
                h *= 1.5;
                match attempt(&prev, h)? {
                    Some((n, true, d, _, c)) if n.s > last + 1e-13 => {
                        last = n.s;
                        (next, dev, clipped) = (n, d, c);
                        if c {
                            break;
                        }
                    }
                    _ => {
                        good = false;
                        break;
                    }
                }
            }
            if !good {
                h /= 1.5;
                match attempt(&prev, h)? {
                    Some((n, true, d, _, c)) => (next, dev, clipped) = (n, d, c),
                    _ => return Err(miss.into()),
                }
            }
        }
        gap = gap.max(dev);
        done = clipped;
        pts.push(next);
    }
    // a last span under a tenth of the one before merges into it where the merged span
    // holds (flush)
    if let [.., p0, p1, p2] = pts.as_slice() {
        let (d, df) = (p1.s - p0.s, p2.s - p1.s);
        if df / d < 0.1 {
            let mut fin = *p2;
            fin.s = p2.s;
            if span(s, g, p0, &fin, tol)?.0 {
                let k = pts.len() - 2;
                pts.remove(k);
            }
        }
    }
    let total = pts.last().ok_or(miss)?.s;
    if total.is_nan() || total <= 0.0 {
        return Err(miss.into());
    }
    let mut c = Crv::default();
    for w in pts.windows(2) {
        let [p0, p1] = w else {
            return Err(miss.into());
        };
        let h = p1.s - p0.s;
        let seg = vec![
            [p0.uv[0], p0.uv[1], 0.0, 1.0],
            [
                p0.uv[0] + p0.rate[0] * h / 3.0,
                p0.uv[1] + p0.rate[1] * h / 3.0,
                0.0,
                1.0,
            ],
            [
                p1.uv[0] - p1.rate[0] * h / 3.0,
                p1.uv[1] - p1.rate[1] * h / 3.0,
                0.0,
                1.0,
            ],
            [p1.uv[0], p1.uv[1], 0.0, 1.0],
        ];
        if c.brk.is_empty() {
            c.brk.push(p0.s / total);
        }
        c.brk.push(p1.s / total);
        c.seg.push(seg);
    }
    Ok((c, gap))
}

/// A line or a circle's arc of less than half a turn, over `[t0, t1]` from `t0`, as a
/// piecewise Bezier on `[0, 1]`.
fn crv_of(curve: &Curve, t0: f64, t1: f64, edge: EdgeId) -> Result<Crv, MixedError> {
    let refuse = MixedError::NotClosedForm { edge };
    let (p0, p2) = (curve.point(t0), curve.point(t1));
    let seg = match curve {
        Curve::Line(_) => vec![algebra::point(p0, 1.0), algebra::point(p2, 1.0)],
        Curve::Circle(k) => {
            let (c, r) = (k.frame().origin(), k.radius().mm());
            let (ea, eb) = ((p0 - c) * (1.0 / r), (p2 - c) * (1.0 / r));
            let cos = ea.dot(eb);
            if cos.is_nan() || cos <= -0.5 {
                return Err(refuse);
            }
            let w = fmath::cos(0.5 * fmath::acos(cos.clamp(-1.0, 1.0)));
            let mid = c + (ea + eb) * (r / (1.0 + cos));
            // the short arc must be the piece's
            let m = curve.point(0.5 * (t0 + t1));
            let arc_mid = c + (ea + eb).normalized().ok_or(refuse)?.as_vec() * r;
            if m.distance(arc_mid) > 1e-6 * r {
                return Err(refuse);
            }
            vec![
                algebra::point(p0, 1.0),
                algebra::point(mid, w),
                algebra::point(p2, 1.0),
            ]
        }
        _ => return Err(refuse),
    };
    Ok(Crv {
        brk: vec![0.0, 1.0],
        seg: vec![seg],
    })
}

/// A piecewise Bezier as a rational B-spline curve on its breaks.
pub(crate) fn to_curve(c: &Crv) -> Result<NurbsCurve<3>, MixedError> {
    let bad = step(MixedStep::Table);
    let p = c.deg().ok_or(bad)?;
    let mut pts = Vec::new();
    let mut w = Vec::new();
    for (s, seg) in c.seg.iter().enumerate() {
        for q in seg.iter().skip(usize::from(s != 0)) {
            if q[3].is_nan() || q[3] <= 0.0 {
                return Err(step(MixedStep::FaceWeightNotPositive));
            }
            pts.push([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
            w.push(q[3]);
        }
    }
    let mut k = Vec::new();
    for (i, &b) in c.brk.iter().enumerate() {
        let m = if i == 0 || i + 1 == c.brk.len() {
            p + 1
        } else {
            p
        };
        k.extend(std::iter::repeat_n(b, m));
    }
    let kv = KnotVector::new(p, k).map_err(|_| bad)?;
    let rational = w.iter().any(|&x| x != 1.0);
    NurbsCurve::new(kv, pts, rational.then_some(w)).map_err(|_| bad)
}

fn v3(q: V4) -> Vec3 {
    Vec3::new(q[0], q[1], q[2])
}

/// The unit direction a curve leaves its start in.
fn start_dir(c: &Crv) -> Result<Vec3, MixedError> {
    let p = algebra::eval(c, 0.0).map_err(step)?;
    let d = algebra::crv_deriv_at(c, 0.0, 1).map_err(step)?;
    let x = algebra::project(p);
    let t = Vec3::new(
        (d[0] - x.x * d[3]) / p[3],
        (d[1] - x.y * d[3]) / p[3],
        (d[2] - x.z * d[3]) / p[3],
    );
    t.normalized()
        .map(UnitVec3::as_vec)
        .ok_or(step(MixedStep::TrimlineStalls))
}

/// The unit normal of face `f` (the wall of `edge`'s blend) at its point nearest `p`.
///
/// # Errors
///
/// [`Halted::Exhausted`] and [`Halted::Stopped`] where `budget` runs out or `stop` is set
/// (PF1489); any other refusal of the foot is [`MixedError::NotClosedForm`].
fn normal_at(
    body: &Brep,
    f: FaceId,
    p: Point3,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, Halted> {
    let wall = body
        .face(f)
        .ok_or(MixedError::NotClosedForm { edge })?
        .surface();
    normal_on(wall, p, edge, budget, stop)
}

/// The unit normal of `s` at its foot of `p`.
fn normal_on(
    s: &Surface,
    p: Point3,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, Halted> {
    let refuse = MixedError::NotClosedForm { edge };
    let foot = s.invert(p, None, None, budget, stop).map_err(|e| match e {
        SurfaceError::Exhausted(x) => Halted::Exhausted(x),
        SurfaceError::Stopped => Halted::Stopped,
        _ => Halted::Refused(refuse),
    })?;
    let at = foot.foot().at;
    s.normal(at, [scx_nurbs::Approach::Above; 2])
        .map(UnitVec3::as_vec)
        .ok_or_else(|| refuse.into())
}

/// The concave blend's edge, a circle about `T`'s normal: its centre.
fn concave_centre(body: &Brep, plan: &Plan, m: &MixedVertices) -> Result<Point3, MixedError> {
    let bend = |e: EdgeId| {
        plan.chains()
            .iter()
            .find(|c| c.chain().links().iter().any(|l| l.edge() == e))
            .map(crate::plan::Planned::bend)
    };
    let concave = m
        .blends
        .into_iter()
        .find(|&e| bend(e) == Some(Bend::Concave))
        .ok_or(MixedError::NotMixed { vertex: m.vertex })?;
    let e = body
        .edge(concave)
        .ok_or(MixedError::NotMixed { vertex: m.vertex })?;
    match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(k),
            ..
        } => Ok(k.frame().origin()),
        _ => Err(step(MixedStep::ConcaveEdgeStraight)),
    }
}

/// Why [`rounded`] stops: a cause of the corner's, or the budget or the stop (PF1442).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Halted {
    /// The corner is not made: its cause.
    Refused(MixedError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
}

impl From<MixedError> for Halted {
    fn from(e: MixedError) -> Self {
        Self::Refused(e)
    }
}

/// The rounded Mixed corner at `vertex` (module docs), within `tolerance`; the trimlines'
/// traces charge `budget` and poll `stop`.
#[allow(clippy::too_many_lines)]
pub(crate) fn rounded(
    body: &Brep,
    plan: &Plan,
    vertex: scx_brep::VertexId,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rounded, Halted> {
    let mut m = mixed_vertices(body, plan, vertex, tolerance)?;
    let tol = tolerance.mm();
    let Some(Surface::Plane(plane)) = super::surface(body, m.top) else {
        return Err(MixedError::NoPlaneTop.into());
    };
    let normal = plane.frame().z().as_vec();
    let [e1, e2] = m.blends;
    let rails = [
        super::rails(plan, e1, m.top, tol)?,
        super::rails(plan, e2, m.top, tol)?,
    ];
    let (sx, sv) = (m.x, m.v);
    let size = 1.0 + sx.x.abs().max(sx.y.abs()).max(sx.z.abs()) + sv.distance(sx);
    let chain = chain_into(body, plan, &m)?;
    let seam_dir = super::seam_direction(body, m.seam, m.vertex, normal, tol)?;
    let convex_dir = chain;
    let omega = normal;
    let o = concave_centre(body, plan, &m)?;

    // the trimlines
    let mut one =
        |edge: EdgeId, other: &super::Rails, to: Point3| -> Result<(Crv, Crv, f64), Halted> {
            let srf = round_patch(plan, edge, sx, to)?;
            let g = swept(&other.top.0, normal, other.edge)?;
            let top = *srf.vb.last().ok_or(step(MixedStep::Table))?;
            let ends = [[root_u(&srf, &g, 0.0)?, 0.0], [root_u(&srf, &g, top)?, top]];
            let (mut pc, gap) = trace_pin(&srf, &g, ends, tol, budget, stop)?;
            let cut = algebra::compose(&srf, &pc).map_err(step)?;
            pc = algebra::refine(&pc, &cut.brk).map_err(step)?;
            let mut c = algebra::compose(&srf, &pc).map_err(step)?;
            let mut ct =
                algebra::compose(&algebra::srf_deriv_v(&srf).map_err(step)?, &pc).map_err(step)?;
            ct = algebra::elevate(&ct, c.deg().ok_or(step(MixedStep::Table))?).map_err(step)?;
            algebra::c1(&mut c, &mut [&mut pc, &mut ct]).map_err(step)?;
            Ok((algebra::unit_weights(&c).map_err(step)?, ct, gap))
        };
    let (trim0, trim_t0, gap0) = one(m.blends[0], &rails[1], m.a)?;
    let (trim1, trim_t1, gap1) = one(m.blends[1], &rails[0], m.b)?;
    let gap = gap0.max(gap1);
    let mid = algebra::eval(&trim0, 0.5).map_err(step)?;
    let out_sign = if (algebra::project(mid) - sx).dot(normal) < 0.0 {
        1.0
    } else {
        -1.0
    };
    let trim = [trim0, trim1];
    let trim_t = [trim_t0, trim_t1];
    let s_out = normal * out_sign;
    m.a = algebra::project(algebra::eval(&trim[0], 1.0).map_err(step)?);
    m.b = algebra::project(algebra::eval(&trim[1], 1.0).map_err(step)?);
    let (sa, sb, sp, sq) = (m.a, m.b, m.p, m.q);

    // the wall rail pieces A–P and B–Q, closed form
    let walls = [
        piece(&rails[0].on_wall, e1, [sa, sp], tol)?,
        piece(&rails[1].on_wall, e2, [sb, sq], tol)?,
    ];
    let [w0, w1] = &walls;
    let wall_crv = |w: &PatchSide, edge: EdgeId, from: Point3| -> Result<Crv, MixedError> {
        let (lo, hi) = (w.interval.min(), w.interval.max());
        let (t0, t1) = if w.curve.point(lo).distance(from) <= w.curve.point(hi).distance(from) {
            (lo, hi)
        } else {
            (hi, lo)
        };
        let mut c = crv_of(&w.curve, t0, t1, edge)?;
        algebra::c1(&mut c, &mut []).map_err(step)?;
        let mut c = algebra::unit_weights(&c).map_err(step)?;
        if let Some(q) = c.seg.first_mut().and_then(|s| s.first_mut()) {
            *q = algebra::point(from, 1.0);
        }
        Ok(c)
    };
    let ap = wall_crv(w0, m.blends[0], sa)?;
    let bq = wall_crv(w1, m.blends[1], sb)?;
    let line = |from: Point3, to: Point3| Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(from, 1.0), algebra::point(to, 1.0)]],
    };
    let vp = line(sv, sp);
    let vq = line(sv, sq);

    // X–V: leaves X along an asymptotic direction of the corner's shape at X
    let (xv, xvq) = {
        let at_x = |t: &Crv| -> Result<(f64, Vec3), MixedError> {
            let c = algebra::eval(t, 0.0).map_err(step)?;
            let c1 = algebra::crv_deriv_at(t, 0.0, 1).map_err(step)?;
            let c2 = algebra::crv_deriv_at(t, 0.0, 2).map_err(step)?;
            let pp = Vec3::new(c[0] / c[3], c[1] / c[3], c[2] / c[3]);
            let p1 = Vec3::new(
                (c1[0] - pp.x * c1[3]) / c[3],
                (c1[1] - pp.y * c1[3]) / c[3],
                (c1[2] - pp.z * c1[3]) / c[3],
            );
            let p2 = Vec3::new(
                (c2[0] - 2.0 * p1.x * c1[3] - pp.x * c2[3]) / c[3],
                (c2[1] - 2.0 * p1.y * c1[3] - pp.y * c2[3]) / c[3],
                (c2[2] - 2.0 * p1.z * c1[3] - pp.z * c2[3]) / c[3],
            );
            let speed2 = p1.dot(p1);
            if speed2.is_nan() || speed2 <= f64::EPSILON {
                return Err(step(MixedStep::TrimlineStalls));
            }
            let e = (p1 - s_out * p1.dot(s_out))
                .normalized()
                .ok_or(step(MixedStep::TrimlineStalls))?
                .as_vec();
            Ok((p2.dot(s_out) / speed2, e))
        };
        let [(k0, e0), (k1, e1)] = [at_x(&trim[0])?, at_x(&trim[1])?];
        let (ks, es) = ([k0, k1], [e0, e1]);
        let d = (convex_dir - s_out * convex_dir.dot(s_out))
            .normalized()
            .ok_or(step(MixedStep::TrimlineAlongConvexEdge))?
            .as_vec();
        let d12 = es[0].dot(d);
        let r1 = es[1].dot(es[0]);
        let r2 = es[1].dot(d);
        let det = 1.0 - d12 * d12;
        if det.is_nan() || det.abs() <= f64::EPSILON {
            return Err(step(MixedStep::TrimlineAlongConvexEdge).into());
        }
        let lambda = (r1 - r2 * d12) / det;
        let (ii11, ii22, ii12) = (ks[0], ks[1], lambda * ks[0]);
        let disc = ii12 * ii12 - ii11 * ii22;
        let mut k_best = -1.0;
        if disc >= 0.0 && ii22.abs() > f64::EPSILON {
            for sgn in [-1.0, 1.0] {
                let kk = (-ii12 + sgn * disc.sqrt()) / ii22;
                if kk > 0.0 && (k_best < 0.0 || kk < k_best) {
                    k_best = kk;
                }
            }
        }
        if k_best <= 0.0 {
            return Err(step(MixedStep::NoAsymptoticDirection).into());
        }
        let miss = MixedError::InflectionTangentsMiss;
        let dir_x = (es[0] + es[1] * k_best).normalized().ok_or(miss)?.as_vec();
        let dir_v = (chain - s_out * chain.dot(s_out))
            .normalized()
            .ok_or(miss)?
            .as_vec();
        let dd = sv - sx;
        let a12 = dir_x.dot(dir_v);
        let det = 1.0 - a12 * a12;
        if det.is_nan() || det.abs() <= f64::EPSILON {
            return Err(step(MixedStep::InflectionTangentsParallel).into());
        }
        let (b1, b2) = (dir_x.dot(dd), dir_v.dot(dd));
        let s = (b1 - b2 * a12) / det;
        let t = (b2 - a12 * b1) / det;
        if s.is_nan() || s <= 0.0 || t.is_nan() || t <= 0.0 {
            return Err(miss.into());
        }
        let si = sx + dir_x * s;
        let w = fmath::cos(0.5 * fmath::acos(a12.clamp(-1.0, 1.0)));
        let xvq = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                algebra::point(sx, 1.0),
                algebra::point(si, w),
                algebra::point(sv, 1.0),
            ]],
        };
        (algebra::unit_weights(&xvq).map_err(step)?, xvq)
    };

    // the transversal fields
    let circumferential = move |c: V4| {
        let r = Vec3::new(c[0] - c[3] * o.x, c[1] - c[3] * o.y, c[2] - c[3] * o.z);
        algebra::dir(omega.cross(r))
    };
    let (ma, mb, rho) = {
        let rad = (sq - o) - omega * (sq - o).dot(omega);
        let rho = rad.length();
        let rad = rad
            .normalized()
            .ok_or(step(MixedStep::ConcaveEdgeStraight))?
            .as_vec();
        let n = normal_at(body, m.walls[1], sq, m.blends[1], budget, stop)?;
        let meridian = n
            .cross(omega.cross(rad))
            .normalized()
            .ok_or(step(MixedStep::SideLeavesTangentPlane))?
            .as_vec();
        (meridian.dot(omega), meridian.dot(rad), rho)
    };
    let meridian = move |c: V4| {
        let mut r = Vec3::new(c[0] - c[3] * o.x, c[1] - c[3] * o.y, c[2] - c[3] * o.z);
        r = r - omega * r.dot(omega);
        algebra::dir(omega * (ma * c[3]) + r * (mb / rho))
    };
    let f1n = normal_at(body, m.walls[0], sa, m.blends[0], budget, stop)?;

    let mut sides: [Side; 8] = Default::default();
    let set = |sides: &mut [Side; 8], i: usize, c: Crv, dir: Option<Crv>| {
        if let Some(s) = sides.get_mut(i) {
            s.c = c;
            if let Some(d) = dir {
                s.dir = d;
            } else {
                s.shared = true;
            }
        }
    };
    set(
        &mut sides,
        0,
        trim[0].clone(),
        Some(algebra::constant(algebra::dir(convex_dir))),
    );
    set(
        &mut sides,
        1,
        vp,
        Some(algebra::constant(algebra::dir(chain))),
    );
    set(&mut sides, 2, xv.clone(), None);
    set(&mut sides, 3, ap.clone(), Some(Crv::default()));
    set(&mut sides, 4, xv, None);
    set(&mut sides, 5, bq.clone(), Some(algebra::map(&bq, meridian)));
    set(
        &mut sides,
        6,
        trim[1].clone(),
        Some(algebra::map(&trim[1], circumferential)),
    );
    set(
        &mut sides,
        7,
        vq,
        Some(algebra::constant(algebra::dir(chain))),
    );
    for (i, t) in [
        (0, trim_t[0].clone()),
        (6, trim_t[1].clone()),
        (5, algebra::map(&bq, circumferential)),
    ] {
        if let Some(s) = sides.get_mut(i) {
            s.t = t;
            s.has_t = true;
        }
    }
    {
        let d = start_dir(&ap)?;
        sides[3].dir = algebra::constant(algebra::dir(f1n.cross(d)));
    }
    let (m_a, m_b) = {
        let mut nw = normal.cross(chain);
        if nw.dot(sx - sv) < 0.0 {
            nw = -nw;
        }
        let nw = nw
            .normalized()
            .ok_or(step(MixedStep::TrimlineAlongConvexEdge))?
            .as_vec();
        let qc = &xvq;
        let dist = algebra::map(qc, |q| {
            [
                nw.x * (q[0] - q[3] * sv.x)
                    + nw.y * (q[1] - q[3] * sv.y)
                    + nw.z * (q[2] - q[3] * sv.z),
                0.0,
                0.0,
                0.0,
            ]
        });
        let w = algebra::map(qc, |q| [q[3], 0.0, 0.0, 0.0]);
        let dq = algebra::deriv(qc).map_err(step)?;
        let dw = algebra::map(&dq, |q| [q[3], 0.0, 0.0, 0.0]);
        let tt = algebra::sum(
            &algebra::times(&w, &dq).map_err(step)?,
            &algebra::times(&dw, qc).map_err(step)?,
            1.0,
            -1.0,
        )
        .map_err(step)?;
        let nt = algebra::map(&tt, |q| {
            let v = normal.cross(Vec3::new(q[0], q[1], q[2]));
            [v.x, v.y, v.z, 0.0]
        });
        let mut m_a = algebra::times(&dist, &nt).map_err(step)?;
        let lin = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[0.0, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0]]],
        };
        let sc = algebra::times(&lin, &algebra::times(&w, &w).map_err(step)?).map_err(step)?;
        let up = seam_dir * if seam_dir.dot(s_out) < 0.0 { -1.0 } else { 1.0 };
        let m_b = algebra::map(&sc, |q| [q[0] * up.x, q[0] * up.y, q[0] * up.z, 0.0]);
        let e2 = start_dir(&trim[1])?;
        let a0 = algebra::eval(&m_a, 0.0).map_err(step)?;
        if v3(a0).dot(e2) < 0.0 {
            m_a = algebra::map(&m_a, |q| algebra::mul(q, -1.0));
        }
        for i in [2, 4] {
            let s = sides.get_mut(i).ok_or(step(MixedStep::Table))?;
            s.dir_val[0] = algebra::eval(&m_a, 0.0).map_err(step)?;
            s.dir_der[0] = algebra::crv_deriv_at(&m_a, 0.0, 1).map_err(step)?;
            s.dir_k[0] = algebra::crv_deriv_at(&m_b, 0.0, 1).map_err(step)?;
            s.dir_val[1] = algebra::eval(&m_b, 1.0).map_err(step)?;
            s.dir_der[1] = algebra::crv_deriv_at(&m_b, 1.0, 1).map_err(step)?;
            s.dir_k[1] = V4::default();
        }
        (m_a, m_b)
    };
    for s in &mut sides {
        if !s.shared {
            algebra::side_ends(s).map_err(step)?;
        }
    }
    // first order: each ribbon's end = the adjacent side's tangent there
    for f in 0..2 {
        let o = 4 * f;
        for (s, e, from, at) in [
            (0, 0, 2, 0.0),
            (0, 1, 3, 0.0),
            (1, 0, 2, 1.0),
            (1, 1, 3, 1.0),
            (2, 0, 0, 0.0),
            (2, 1, 1, 0.0),
            (3, 0, 0, 1.0),
            (3, 1, 1, 1.0),
        ] {
            let table = step(MixedStep::Table);
            let target =
                algebra::crv_deriv_at(&sides.get(o + from).ok_or(table)?.c, at, 1).map_err(step)?;
            algebra::first_order(sides.get_mut(o + s).ok_or(table)?, e, target, size)
                .map_err(step)?;
        }
    }
    let term = |side: usize, e: usize, sign: f64| TwistTerm { side, e, sign };
    let k_rate = algebra::twists(
        &mut sides,
        &[
            [term(0, 0, 1.0), term(2, 0, -1.0)],
            [term(4, 0, 1.0), term(6, 0, -1.0)],
            [term(1, 0, 1.0), term(2, 1, -1.0)],
            [term(4, 1, 1.0), term(7, 0, -1.0)],
        ],
        size,
        true,
    )
    .map_err(step)?;
    for eq in [
        [term(0, 1, 1.0), term(3, 0, -1.0)],
        [term(1, 1, 1.0), term(3, 1, -1.0)],
        [term(5, 0, 1.0), term(6, 1, -1.0)],
        [term(5, 1, 1.0), term(7, 1, -1.0)],
    ] {
        algebra::twists(&mut sides, &[eq], size, false).map_err(step)?;
    }
    if k_rate.is_nan() || k_rate <= 0.0 {
        return Err(step(MixedStep::TangentPlaneTurns).into());
    }
    for i in [2, 4] {
        let s = sides.get_mut(i).ok_or(step(MixedStep::Table))?;
        s.val[1][2] /= k_rate;
        s.der[1][2] /= k_rate;
    }
    let shared_dir = algebra::sum(&m_a, &m_b, 1.0, k_rate).map_err(step)?;
    for i in [2, 4] {
        sides.get_mut(i).ok_or(step(MixedStep::Table))?.dir = shared_dir.clone();
    }

    // the faces, each turned so its normal leaves the material (out of T at X)
    let mut faces = Vec::with_capacity(2);
    for f in 0..2 {
        let o = 4 * f;
        let Some([s0, s1, s2, s3]) = sides.get(o..o + 4) else {
            return Err(step(MixedStep::Table).into());
        };
        let mut srf = algebra::coons(s0, s1, s2, s3).map_err(step)?;
        let p0 = algebra::project(algebra::eval(&s0.c, 0.0).map_err(step)?);
        let dir_of = |c: &Crv| -> Result<Vec3, MixedError> {
            let t = algebra::crv_deriv_at(c, 0.0, 1).map_err(step)?;
            let pp = algebra::eval(c, 0.0).map_err(step)?;
            Ok(Vec3::new(
                (t[0] - p0.x * t[3]) / pp[3],
                (t[1] - p0.y * t[3]) / pp[3],
                (t[2] - p0.z * t[3]) / pp[3],
            ))
        };
        if dir_of(&s0.c)?.cross(dir_of(&s2.c)?).dot(s_out) < 0.0 {
            srf = algebra::srf_transpose(&srf).map_err(step)?;
        }
        let patch = algebra::srf_to_bspline(&srf).map_err(step)?;
        faces.push(Surface::Nurbs(Arc::new(patch)));
    }
    let [lower, upper]: [Surface; 2] = faces.try_into().map_err(|_| step(MixedStep::Table))?;

    let unit = Extent1d::new(0.0, 1.0).ok_or(step(MixedStep::Table))?;
    let side = |c: &Crv| -> Result<PatchSide, MixedError> {
        Ok(PatchSide::new(Curve::Nurbs(Arc::new(to_curve(c)?)), unit))
    };
    let edges = MixedEdges {
        corner: m,
        trims: [side(&trim[0])?, side(&trim[1])?],
        walls,
        seam: [segment(sp, sv, m.seam)?, segment(sv, sq, m.seam)?],
        inflection: side(&xvq)?,
    };
    Ok(Rounded {
        edges,
        lower,
        upper,
        gap,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The unit square in `z = 0` as one bilinear patch, `(u, v) -> (u, v, 0)`.
    fn square() -> Srf {
        let q = |x: f64, y: f64| [x, y, 0.0, 1.0];
        Srf {
            du: 1,
            dv: 1,
            ub: vec![0.0, 1.0],
            vb: vec![0.0, 1.0],
            p: vec![vec![q(0.0, 0.0), q(0.0, 1.0), q(1.0, 0.0), q(1.0, 1.0)]],
        }
    }

    /// The trace charges a unit a step tried and polls the stop (PF1442): across the square
    /// along `x = 0.5` it spends some units, a limit below them ends it `Exhausted`, and a
    /// set stop ends it `Stopped` before any step.
    #[test]
    fn the_trimline_trace_charges_and_stops() {
        let s = square();
        let g = |p: Point3| p.x - 0.5;
        let ends = [[0.5, 0.0], [0.5, 1.0]];
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let got = trace_pin(&s, &g, ends, 1e-6, &mut all, &stop);
        assert!(got.is_ok(), "{got:?}");
        assert!(all.used() >= 2, "{}", all.used());
        let mut short = Budget::new(all.used() - 1);
        let got = trace_pin(&s, &g, ends, 1e-6, &mut short, &stop);
        assert!(matches!(got, Err(Halted::Exhausted(_))), "{got:?}");
        stop.set();
        let mut fresh = Budget::unlimited();
        let got = trace_pin(&s, &g, ends, 1e-6, &mut fresh, &stop);
        assert!(matches!(got, Err(Halted::Stopped)), "{got:?}");
        assert_eq!(fresh.used(), 0);
    }

    /// The plane `z = 0` as one bilinear NURBS patch over `[-50, 50]^2`: a surface whose foot
    /// is a certified search, charged to a budget and polled against a stop.
    fn net_plane() -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let knots = || KnotVector::new(1, vec![-50.0, -50.0, 50.0, 50.0]).unwrap();
        let points = vec![
            [-50.0, -50.0, 0.0],
            [-50.0, 50.0, 0.0],
            [50.0, -50.0, 0.0],
            [50.0, 50.0, 0.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// PF1489: a wall's normal at the foot of a point is read under the caller's budget and
    /// stop, not an unlimited one of its own.
    #[test]
    fn a_walls_normal_is_read_under_the_callers_budget_and_stop() {
        let (s, p) = (net_plane(), Point3::new(1.0, 2.0, 0.5));
        let edge = EdgeId::from_raw(0);
        let ok = normal_on(&s, p, edge, &mut Budget::unlimited(), &Stop::new());
        assert!(ok.is_ok(), "{ok:?}");
        let spent = normal_on(&s, p, edge, &mut Budget::new(0), &Stop::new());
        assert!(matches!(spent, Err(Halted::Exhausted(_))), "{spent:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = normal_on(&s, p, edge, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(Halted::Stopped)), "{stopped:?}");
    }
}
