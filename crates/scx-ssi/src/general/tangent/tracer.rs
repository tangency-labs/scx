// Written for solidcorex. Apache-2.0.
//! The pin's tracer of tangent curves (`tangent_tracer`, the SolidCraft fork's `TcTracer`):
//! points where two surfaces meet with parallel normals solved by Levenberg-Marquardt,
//! marched along a curve of them, and probed for the directions a contact goes on in.
//!
//! | the pin | here |
//! |---|---|
//! | `TcSrfEval`, `TangentTracer::eval` | [`Eval`], [`Tracer::eval`] |
//! | `TcPt` | [`Contact`] |
//! | `SolveMode` and the `m_iFix2` cell | [`Hold`], passed to each solve |
//! | `TangentTracer::{clamp, residual, solve}` | [`Tracer::solve`] |
//! | `TangentTracer::solve4` | the march's `solve4` |
//! | `TangentTracer::{drop_dir, exit_fraction, step, march, probe, regular_at, solve_node, meets}` | the same names |
//! | `m_bTangent` | [`Tracer::crossing`] |
//! | `plane_point_rounding`, the `point_rounding` `meets` reads | the surfaces' point enclosures ([`Tracer::meets`]) |
//! | `tc_uv_der`, `tc_poly_dist`, `tc_near_poly`, `tc_tangents` | [`uv_velocity`], [`poly_distance`], [`near_poly`], [`tangents`] |
//!
//! Both modes are here: the tangent mode (the normals parallel too) and the crossing mode
//! ([`Tracer::crossing`], the pin's `m_bTangent` false), whose march runs on through the contacts
//! where crossing branches meet ([`Tracer::solve_node`]) and whose probe keeps only directions
//! where the surfaces meet ([`Tracer::meets`]).
//!
//! Every constant below is the pin's, named where it is used. A surface that cannot be
//! evaluated at a point (a value not finite) is `None` there, as the pin's failed evaluation
//! is. One unit of the caller's budget is charged per march step, and the stop polled after
//! it. The pin's evaluation puts a tangent in for a partial that vanishes (at a pole); scx's
//! jet does not, so there the direction a step is dropped along is `None`, and the step
//! fails, where the pin's may go on.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::super::march::solve4;
use super::super::patch::Patch;
use crate::error::SsiError;

/// The directions `probe` tries on its circle (the pin's `PROBE_DIRS`).
const PROBE_DIRS: usize = 24;

/// The least damping of [`Tracer::solve`] (row PF1072). The pin's is `1e-12`, which a solve
/// reaches after fifteen successful steps, past those a regular contact takes. Across a curve of
/// contacts of order 4 the residual is cubic, its curvature `(12 l w^2)^2` at a distance `w`
/// from the curve, and a damping of `1e-12` stalls each solve about `1e-3` from it (200
/// iterations later): the next step's solve then moves back by more than its own length and
/// the march stops halfway along. Down to `1e-30` the steps stay Gauss-Newton's, which
/// converge there by a third each.
const LAMBDA_FLOOR: f64 = 1e-30;

/// One surface at a parameter, with what the solver reads (the pin's `TcSrfEval`).
#[derive(Clone, Copy, Debug)]
pub(in crate::general) struct Eval {
    pub(in crate::general) p: Point3,
    su: Vec3,
    sv: Vec3,
    /// The unit normal: the limit normal at a point where the partials do not span the
    /// tangent plane.
    pub(in crate::general) n: Vec3,
    /// The unit normal's partials (zero at such a point).
    nu: Vec3,
    nv: Vec3,
}

/// A point of a tangent curve (the pin's `TcPt`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(in crate::general) struct Contact {
    /// `u_a, v_a, u_b, v_b`.
    pub(in crate::general) x: [f64; 4],
    /// The middle of the two surfaces' points.
    pub(in crate::general) p: Point3,
    /// The unit normals of the two surfaces.
    pub(in crate::general) n: [Vec3; 2],
    /// The distance between the two surfaces' points.
    pub(in crate::general) gap: f64,
}

impl Contact {
    /// Its uv on each surface.
    pub(in crate::general) const fn uv(&self) -> [Point2; 2] {
        let [u, v, s, t] = self.x;
        [Point2::new(u, v), Point2::new(s, t)]
    }

    /// The angle between the tangent planes (the pin's `TcPt::ang`).
    pub(in crate::general) fn ang(&self) -> f64 {
        let [a, b] = self.n;
        fmath::asin(a.cross(b).length().min(1.0))
    }
}

/// What a solve holds besides the contact rows (the pin's `TC_PLANE`, `TC_FIX`,
/// `TC_PLANEFIX`, and its second held parameter `m_iFix2`, a member set around a step there).
#[derive(Clone, Copy, Debug, Default)]
struct Hold {
    /// Both surface points on the plane through the point normal to the vector.
    plane: Option<(Point3, Vec3)>,
    /// One parameter (0 to 3) held at a value.
    fix: Option<(usize, f64)>,
    /// A second one, on the domain boundary a step runs along.
    fix2: Option<(usize, f64)>,
}

/// What one step found (the pin's `Step` codes 1, 2, 3 and 0).
enum Step {
    /// A point of the curve.
    Point(Contact),
    /// The curve's end on a domain boundary.
    End(Contact),
    /// On the boundary, heading out.
    Out,
    /// No point.
    Failed,
}

/// What a crossing march meets on a step (the node block of the pin's `march`).
enum Ahead {
    /// No node.
    Clear,
    /// A node, pushed onto the points.
    Node(Contact),
    /// The march ends.
    End,
}

/// The residual rows, their Jacobian and the two evaluations they come from.
struct Residual {
    r: Vec<f64>,
    j: Vec<[f64; 4]>,
    e: [Eval; 2],
}

/// The tracer over two surfaces and their extents (the pin's `TcTracer`).
#[derive(Clone, Debug)]
pub(in crate::general) struct Tracer<'a> {
    s: [&'a Surface; 2],
    e: [Extent2d; 2],
    /// The coincidence, in mm (the pin's `m_dTol`).
    tol: f64,
    /// The model size (the pin's `m_dSize`).
    size: f64,
    /// The weight of the normal rows, a length: `0.05` model sizes (the pin's `m_dL`).
    l: f64,
    /// The second normal's orientation relative to the first on the curve (`m_dSign`).
    pub(in crate::general) sign: f64,
    /// Crossing curves: points where the surfaces meet, their normals free (the pin's
    /// `m_bTangent` false). Else tangent curves.
    crossing: bool,
}

fn unit(v: Vec3) -> Vec3 {
    let l = v.length();
    if l > 0.0 { v * (1.0 / l) } else { v }
}

/// Two unit vectors spanning the plane normal to the unit `n`.
fn plane_axes(n: Vec3) -> (Vec3, Vec3) {
    let a = if n.x.abs() < 0.6 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let e1 = unit(a - n * n.dot(a));
    (e1, n.cross(e1))
}

/// `x + f dx`, component by component.
fn ahead(x: &[f64; 4], dx: &[f64; 4], f: f64) -> [f64; 4] {
    let [a, b, c, d] = *x;
    let [da, db, dc, dd] = *dx;
    [a + f * da, b + f * db, c + f * dc, d + f * dd]
}

impl<'a> Tracer<'a> {
    /// The tracer of `s` over `e`, at the coincidence `tol` and model size `size`.
    pub(in crate::general) fn new(
        s: [&'a Surface; 2],
        e: [Extent2d; 2],
        tol: f64,
        size: f64,
    ) -> Self {
        Self {
            s,
            e,
            tol,
            size,
            l: 0.05 * size,
            sign: 1.0,
            crossing: false,
        }
    }

    /// This tracer in the crossing mode: its solves leave the normals free, its march runs on
    /// through the contacts it meets, and its probe keeps the directions where the surfaces
    /// meet.
    pub(in crate::general) fn crossing(&self) -> Self {
        Self {
            crossing: true,
            ..self.clone()
        }
    }

    /// The coincidence, in mm.
    pub(in crate::general) const fn tol(&self) -> f64 {
        self.tol
    }

    /// Surface `k` at `uv` with its second partials, unit normal and the normal's partials;
    /// at a point where the partials do not span the tangent plane (a pole, a collapsed or
    /// folded side), the limit normal with zero partials (the pin's `Eval`).
    pub(in crate::general) fn eval(&self, k: usize, uv: Point2) -> Option<Eval> {
        let s = *self.s.get(k)?;
        let side = [Approach::Below; 2];
        let j = s.jet::<2>(uv, side);
        let p = j.get(0, 0)?.to_point();
        let su = j.get(1, 0)?;
        let sv = j.get(0, 1)?;
        let suu = j.get(2, 0)?;
        let suv = j.get(1, 1)?;
        let svv = j.get(0, 2)?;
        let cross = su.cross(sv);
        let d = cross.length();
        // The pin's regularity test.
        let regular = d > 1e-12 * (su.dot(su) + sv.dot(sv)) && d > 1e-300;
        if !regular {
            let n = s.normal(uv, side)?.as_vec();
            return n.length().is_finite().then_some(Eval {
                p,
                su,
                sv,
                n,
                nu: Vec3::new(0.0, 0.0, 0.0),
                nv: Vec3::new(0.0, 0.0, 0.0),
            });
        }
        let n = cross * (1.0 / d);
        let n_u = suu.cross(sv) + su.cross(suv);
        let n_v = suv.cross(sv) + su.cross(svv);
        // d(N / |N|) = (I - n n^T) dN / |N|
        let nu = (n_u - n * n.dot(n_u)) * (1.0 / d);
        let nv = (n_v - n * n.dot(n_v)) * (1.0 / d);
        let ok = [p.to_vec(), su, sv, nu, nv]
            .iter()
            .all(|v| v.length().is_finite());
        ok.then_some(Eval {
            p,
            su,
            sv,
            n,
            nu,
            nv,
        })
    }

    /// Whether surface `k`'s parametrization is regular at `uv`, by [`Tracer::eval`]'s test
    /// (the pin's `regular_at`).
    fn regular_at(&self, k: usize, uv: Point2) -> bool {
        let Some(s) = self.s.get(k) else {
            return false;
        };
        let j = s.jet::<1>(uv, [Approach::Below; 2]);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            return false;
        };
        let d = su.cross(sv).length();
        d > 1e-12 * (su.dot(su) + sv.dot(sv)) && d > 1e-300
    }

    fn evals(&self, x: &[f64; 4]) -> Option<[Eval; 2]> {
        Some([
            self.eval(0, Point2::new(x[0], x[1]))?,
            self.eval(1, Point2::new(x[2], x[3]))?,
        ])
    }

    /// Both parameter pairs clamped to their extents (the pin's `clamp`).
    fn clamp(&self, x: [f64; 4]) -> [f64; 4] {
        let a = self.e[0].clamp_point(Point2::new(x[0], x[1]));
        let b = self.e[1].clamp_point(Point2::new(x[2], x[3]));
        [a.x, a.y, b.x, b.y]
    }

    /// The residual rows and Jacobian at `x` (the pin's `residual`): the gap, in the tangent
    /// mode the normals' difference weighted by `l`, and the rows `hold` adds, a held parameter weighted to a
    /// length by its partial. `None` where a surface cannot be evaluated.
    fn residual(&self, x: &[f64; 4], hold: &Hold) -> Option<Residual> {
        let e = self.evals(x)?;
        let [e0, e1] = e;
        let mut r = Vec::with_capacity(10);
        let mut j = Vec::with_capacity(10);
        // Three rows per vector: `f` (the residual) and the four partials, by component.
        let mut rows = |f: Vec3, d: [Vec3; 4], w: [f64; 4]| {
            let [a, b, c, e] = d.map(Vec3::to_array);
            let it = f.to_array().into_iter().zip(a).zip(b).zip(c).zip(e);
            for ((((fk, ak), bk), ck), ek) in it {
                r.push(fk);
                j.push([w[0] * ak, w[1] * bk, w[2] * ck, w[3] * ek]);
            }
        };
        rows(
            e0.p - e1.p,
            [e0.su, e0.sv, e1.su, e1.sv],
            [1.0, 1.0, -1.0, -1.0],
        );
        if !self.crossing {
            let (l, ls) = (self.l, -self.sign * self.l);
            rows(
                (e0.n - e1.n * self.sign) * l,
                [e0.nu, e0.nv, e1.nu, e1.nv],
                [l, l, ls, ls],
            );
        }
        if let Some((q, t)) = hold.plane {
            r.push((e0.p - q).dot(t));
            j.push([e0.su.dot(t), e0.sv.dot(t), 0.0, 0.0]);
            r.push((e1.p - q).dot(t));
            j.push([0.0, 0.0, e1.su.dot(t), e1.sv.dot(t)]);
        }
        for (i, value) in [hold.fix, hold.fix2].into_iter().flatten() {
            let partial = match i {
                0 => e0.su,
                1 => e0.sv,
                2 => e1.su,
                _ => e1.sv,
            };
            let w = partial.length().max(1e-12);
            r.push(w * (x.get(i)? - value));
            let mut row = [0.0; 4];
            *row.get_mut(i)? = w;
            j.push(row);
        }
        Some(Residual { r, j, e })
    }

    /// Levenberg-Marquardt on the residual from `x` (damping down to [`LAMBDA_FLOOR`]), then the
    /// pin's acceptance: a gap of at most a tenth of the tolerance, in the tangent mode normals
    /// within `1e-8`, the plane and the held parameters kept (the pin's `solve`). `None` where
    /// it is not accepted.
    fn solve(&self, x: [f64; 4], hold: &Hold) -> Option<Contact> {
        let mut x = self.clamp(x);
        let mut cur = self.residual(&x, hold)?;
        let cost_of = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();
        let mut cost = cost_of(&cur.r);
        let mut lambda = 1e-3;
        // The pin's bounds: 200 iterations of 12 tries, until the cost is below `1e-34`.
        let mut it = 0;
        while it < 200 && cost > 1e-34 {
            let mut a = [[0.0_f64; 4]; 4];
            let mut g = [0.0_f64; 4];
            for (ji, &ri) in cur.j.iter().zip(&cur.r) {
                for ((gp, ap), &jp) in g.iter_mut().zip(a.iter_mut()).zip(ji) {
                    *gp += jp * ri;
                    for (apq, &jq) in ap.iter_mut().zip(ji) {
                        *apq += jp * jq;
                    }
                }
            }
            let diag = |a: &[[f64; 4]; 4]| [a[0][0], a[1][1], a[2][2], a[3][3]];
            let diag_max = diag(&a).into_iter().fold(0.0_f64, f64::max);
            let mut stepped = false;
            let mut converged = false;
            for _ in 0..12 {
                let mut m = [[0.0_f64; 5]; 4];
                let rows = m.iter_mut().zip(&a).zip(&g).zip(diag(&a)).enumerate();
                for (i, (((mi, ai), gi), aii)) in rows {
                    for (d, s) in mi.iter_mut().zip(ai) {
                        *d = *s;
                    }
                    if let Some(d) = mi.get_mut(i) {
                        *d += lambda * (aii + 1e-12 * diag_max) + 1e-30;
                    }
                    mi[4] = -gi;
                }
                let Some(z) = solve4(m) else {
                    lambda *= 10.0;
                    continue;
                };
                let xt = self.clamp(ahead(&x, &z, 1.0));
                let Some(trial) = self.residual(&xt, hold) else {
                    lambda *= 10.0;
                    continue;
                };
                let cost_t = cost_of(&trial.r);
                if cost_t < cost {
                    let step: f64 = xt.iter().zip(&x).map(|(a, b)| (a - b).abs()).sum();
                    x = xt;
                    cur = trial;
                    cost = cost_t;
                    lambda = (lambda / 4.0).max(LAMBDA_FLOOR);
                    stepped = true;
                    converged = step < 1e-15;
                    break;
                }
                lambda *= 8.0;
            }
            if !stepped || converged {
                break;
            }
            it += 1;
        }
        let [e0, e1] = cur.e;
        let gap = (e0.p - e1.p).length();
        let dn = e0.n - e1.n * self.sign;
        let kept = |h: Option<(usize, f64)>| {
            h.is_none_or(|(i, v)| {
                x.get(i)
                    .is_some_and(|xi| (xi - v).abs() <= 1e-9 * (1.0 + v.abs()))
            })
        };
        let on_plane = hold
            .plane
            .is_none_or(|(q, t)| (e0.p - q).dot(t).abs() <= 0.1 * self.tol);
        let accepted = gap <= 0.1 * self.tol
            && (self.crossing || dn.length() <= 1e-8)
            && on_plane
            && kept(hold.fix)
            && kept(hold.fix2);
        accepted.then(|| Contact {
            x,
            p: e0.p + (e1.p - e0.p) * 0.5,
            n: [e0.n, e1.n],
            gap,
        })
    }

    /// The contact point the solve finds from `x` with no other condition.
    pub(in crate::general) fn solve_free(&self, x: [f64; 4]) -> Option<Contact> {
        self.solve(x, &Hold::default())
    }

    /// The contact point from `x` on the plane through `q` across `t`.
    pub(in crate::general) fn solve_on_plane(
        &self,
        x: [f64; 4],
        q: Point3,
        t: Vec3,
    ) -> Option<Contact> {
        self.solve(
            x,
            &Hold {
                plane: Some((q, t)),
                ..Hold::default()
            },
        )
    }

    /// The contact the solve in the tangent mode finds from a point of a crossing curve, its
    /// orientation that of the point's normals (the pin's `solve_node`).
    pub(in crate::general) fn solve_node(&self, from: &Contact) -> Option<Contact> {
        let [a, b] = from.n;
        let tangent = Self {
            crossing: false,
            sign: if a.dot(b) < 0.0 { -1.0 } else { 1.0 },
            ..self.clone()
        };
        tangent.solve_free(from.x)
    }

    /// Whether the two surfaces may meet at `x` (the pin's `meets`): the enclosures of their
    /// points over the parameters within one ulp of `x` overlap. Points apart by more than the
    /// rounding of their evaluation and a parameter step read as not meeting, as the pin's
    /// counted bound reads them; here the bound is the enclosure's, for every kind a patch
    /// encloses (the pin has none for a cone), and on a knot line through the pieces either side: past
    /// the cut of a net with a period the line rounds, and the point may be on the span below it
    /// (row `PF8464`). `None` where a point cannot be enclosed.
    pub(in crate::general) fn meets(&self, x: &[f64; 4]) -> Option<bool> {
        let [ua, ub] = [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])];
        let point = |k: usize, uv: Point2| {
            let ulp = |t: f64| Ivl::outward_ulp(t, t);
            let (u, v) = (ulp(uv.x), ulp(uv.y));
            Patch::jet1_over_pieces(self.s.get(k)?, u, v, &mut Budget::unlimited())
                .ok()?
                .map(|j| j.p)
        };
        let (a, b) = (point(0, ua)?, point(1, ub)?);
        let apart = |p: Ivl, q: Ivl| p.hi < q.lo || q.hi < p.lo;
        Some(!(apart(a.x, b.x) || apart(a.y, b.y) || apart(a.z, b.z)))
    }

    /// A vector in space dropped into both parameter planes (the pin's `drop_dir`): `None`
    /// where a surface cannot be evaluated or its first fundamental form is singular.
    pub(in crate::general) fn drop_dir(&self, x: &[f64; 4], t: Vec3) -> Option<[f64; 4]> {
        let one = |e: Eval| {
            let (a, b, c) = (e.su.dot(e.su), e.su.dot(e.sv), e.sv.dot(e.sv));
            let (p, q) = (e.su.dot(t), e.sv.dot(t));
            let det = a * c - b * b;
            (det.abs() > 1e-300).then(|| [(c * p - b * q) / det, (-b * p + a * q) / det])
        };
        let [ea, eb] = self.evals(x)?;
        let ([a, b], [c, d]) = (one(ea)?, one(eb)?);
        Some([a, b, c, d])
    }

    /// The bounds of parameter `i` (0 to 3) on its extent.
    fn bounds(&self, i: usize) -> (f64, f64) {
        let e = if i < 2 { &self.e[0] } else { &self.e[1] };
        if i % 2 == 1 {
            (e.y_min(), e.y_max())
        } else {
            (e.x_min(), e.x_max())
        }
    }

    /// The largest `f` in `[0, 1]` with `x + f dx` inside both extents, and the parameter
    /// and bound that limit it (the pin's `exit_fraction`).
    fn exit_fraction(&self, x: &[f64; 4], dx: &[f64; 4]) -> (f64, Option<(usize, f64)>) {
        let mut f = 1.0;
        let mut fix = None;
        for (i, (&xi, &di)) in x.iter().zip(dx).enumerate() {
            let (lo, hi) = self.bounds(i);
            if xi + di > hi && di > 0.0 {
                let g = (hi - xi) / di;
                if g < f {
                    f = g.max(0.0);
                    fix = Some((i, hi));
                }
            }
            if xi + di < lo && di < 0.0 {
                let g = (lo - xi) / di;
                if g < f {
                    f = g.max(0.0);
                    fix = Some((i, lo));
                }
            }
        }
        (f, fix)
    }

    /// One predictor and corrector step from `from` along `t` of length `h` (the pin's
    /// `step`). A curve running along an extent's side (a side of one surface lying on the
    /// other) keeps that parameter on the side.
    fn step(&self, from: &Contact, t: Vec3, h: f64) -> Step {
        let Some(duv) = self.drop_dir(&from.x, t) else {
            return Step::Failed;
        };
        let mut dx = duv.map(|d| h * d);
        let mut along: Option<(usize, f64)> = None;
        let mut along2: Option<(usize, f64)> = None;
        for (i, &xi) in from.x.iter().enumerate() {
            let (lo, hi) = self.bounds(i);
            // The pin's: within `1e-10` of the extent's size of a bound.
            let eps = 1e-10 * (1.0 + hi - lo);
            let k = i & !1;
            let (Some(&di), Some(&dk), Some(&dk1)) = (dx.get(i), dx.get(k), dx.get(k + 1)) else {
                return Step::Failed;
            };
            let out = (xi >= hi - eps && di > 0.0) || (xi <= lo + eps && di < 0.0);
            if !out {
                continue;
            }
            let dl = fmath::hypot(dk, dk1);
            if di.abs() > 0.2 * dl || along2.is_some() {
                return Step::Out;
            }
            let bound = if di > 0.0 { hi } else { lo };
            if along.is_some() {
                along2 = Some((i, bound));
            } else {
                along = Some((i, bound));
            }
            if let Some(d) = dx.get_mut(i) {
                *d = 0.0;
            }
        }
        let (f, fix) = self.exit_fraction(&from.x, &dx);
        if let Some((i, bound)) = fix {
            if f * h < 1e-3 * self.tol {
                return Step::Out;
            }
            let mut xg = ahead(&from.x, &dx, f);
            if let Some(x) = xg.get_mut(i) {
                *x = bound;
            }
            let fix2 = if along.is_some() && along2.is_none() {
                along
            } else {
                along2
            };
            let hold = Hold {
                plane: None,
                fix: Some((i, bound)),
                fix2,
            };
            if let Some(end) = self.solve(xg, &hold) {
                let dp = end.p - from.p;
                let d = dp.length();
                if d < 1e-3 * self.tol {
                    return Step::Out;
                }
                if dp.dot(t) > 0.7 * d && d < 2.0 * f * h + 10.0 * self.tol {
                    return Step::End(end);
                }
            }
            return Step::Failed;
        }
        let xg = ahead(&from.x, &dx, 1.0);
        let q = from.p + t * h;
        let hold = Hold {
            plane: Some((q, t)),
            fix: along,
            fix2: along2,
        };
        let Some(next) = self.solve(xg, &hold) else {
            return Step::Failed;
        };
        let dp = next.p - from.p;
        if (next.p - q).length() > 0.3 * h || dp.dot(t) < 0.9 * dp.length() {
            return Step::Failed;
        }
        Step::Point(next)
    }

    /// Marches from `p0` along `t0` (the pin's `march`): the points after `p0`, and whether
    /// the curve closed back onto `start`. Steps start at `2e-3` model sizes, grow by half
    /// where the curve turns less than 1.5 degrees to `0.05` sizes, and halve where a step
    /// fails or turns more than 6 degrees, down to `1e-7` sizes or ten tolerances (the
    /// pin's); at most 20000 steps and 5000 points.
    ///
    /// In the crossing mode with `nodes` (the pin's `m_pNodes`) the curve runs on through the
    /// contacts where it meets other branches: a node of `nodes` ahead within the step, or a
    /// least angle between the tangent planes under 3 degrees where the contact solved
    /// ([`Tracer::solve_node`]) is within two steps and the surfaces meet there (added to
    /// `nodes` unless one is within a hundred tolerances). The node is a point of the curve,
    /// which goes on along the direction its probe finds within 45 degrees of the arrival, and
    /// ends there where none is; it closes through `start` when it arrives there along `t0`
    /// (the pin's; at most 20 nodes passed).
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per step tried.
    pub(in crate::general) fn march(
        &self,
        p0: &Contact,
        t0: Vec3,
        start: &Contact,
        mut nodes: Option<&mut Vec<Contact>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Contact>, bool), SsiError> {
        let h0 = 2e-3 * self.size;
        let h_max = 0.05 * self.size;
        let h_min = (1e-7 * self.size).max(10.0 * self.tol);
        let (cos6, cos1_5) = (fmath::cosd(6.0), fmath::cosd(1.5));
        let mut pts: Vec<Contact> = Vec::new();
        let mut h = h0;
        let mut cur = *p0;
        let mut t = t0;
        let mut travel = 0.0;
        let mut node_passes = 0;
        // The pin's: a contact whose planes are within a hundredth of a degree is a node.
        let mut cur_is_node = p0.ang() < 0.01_f64.to_radians();
        let mut iter = 0;
        while iter < 20000 && pts.len() < 5000 {
            budget.charge(1)?;
            stop.check()?;
            iter += 1;
            let (next, end) = match self.step(&cur, t, h) {
                Step::Out => return Ok((pts, false)),
                Step::Failed => {
                    h *= 0.5;
                    if h < h_min {
                        return Ok((pts, false));
                    }
                    continue;
                }
                Step::Point(c) => (c, false),
                Step::End(c) => (c, true),
            };
            let dp = next.p - cur.p;
            let d = dp.length();
            if d < 1e-3 * self.tol {
                return Ok((pts, false));
            }
            let c = dp * (1.0 / d);
            // The chord's direction is about the mean of the ends' tangents.
            let tn = c * 2.0 - t;
            let tn = unit(tn - next.n[0] * next.n[0].dot(tn));
            let d_cos = tn.dot(t);
            if d_cos < cos6 && h > h_min {
                h *= 0.5;
                continue;
            }
            if self.crossing
                && let Some(nodes) = nodes.as_deref_mut()
            {
                let at_node = self.node_ahead(&mut pts, nodes, &cur, &next, t, d, cur_is_node);
                if matches!(at_node, Ahead::End) {
                    return Ok((pts, false));
                }
                if let Ahead::Node(m) = at_node {
                    let back = pts.len().checked_sub(2).and_then(|i| pts.get(i));
                    let t_in = back.map_or(t, |b| unit(m.p - b.p));
                    // The pin's: through the start within a hundred tolerances, along `t0`.
                    if (m.p - start.p).length() < 100.0 * self.tol && t_in.dot(t0) > 0.5 {
                        if let Some(last) = pts.last_mut() {
                            *last = *start;
                        }
                        return Ok((pts, true));
                    }
                    node_passes += 1;
                    if node_passes > 20 {
                        return Ok((pts, false));
                    }
                    let cos45 = fmath::cosd(45.0);
                    let on = self.probe(&m).and_then(|out| {
                        out.into_iter()
                            .filter(|o| o.dot(t_in) > cos45)
                            .max_by(|a, b| a.dot(t_in).total_cmp(&b.dot(t_in)))
                    });
                    let Some(on) = on else {
                        return Ok((pts, false));
                    };
                    t = on;
                    travel += (m.p - cur.p).length();
                    cur = m;
                    h = h0;
                    cur_is_node = true;
                    continue;
                }
            }
            // Closing back onto the start.
            if !end && pts.len() >= 3 && travel > 4.0 * h {
                let ds = start.p - cur.p;
                let dist = ds.length();
                if dist < 1.5 * h && ds.dot(t) > 0.5 * dist {
                    pts.push(*start);
                    return Ok((pts, true));
                }
            }
            pts.push(next);
            travel += d;
            if end {
                return Ok((pts, false));
            }
            cur = next;
            cur_is_node = false;
            t = tn;
            if d_cos > cos1_5 {
                h = (h * 1.5).min(h_max);
            }
        }
        Ok((pts, false))
    }

    /// The node a crossing march meets on its step from `cur` to `next` (of length `d` along
    /// `t`), pushed onto `pts` (the node block of the pin's `march`). The march ends at a known
    /// node ahead whose contact cannot be solved, or is solved more than a hundred tolerances
    /// from it.
    #[allow(clippy::too_many_arguments)] // the march's state at the step
    fn node_ahead(
        &self,
        pts: &mut Vec<Contact>,
        nodes: &mut Vec<Contact>,
        cur: &Contact,
        next: &Contact,
        t: Vec3,
        d: f64,
        cur_is_node: bool,
    ) -> Ahead {
        // The pin's: a node ahead within the step, not the one just left (ten tolerances).
        let ahead = nodes.iter().find(|n| {
            let dm = n.p - cur.p;
            let dd = dm.length();
            dd >= 10.0 * self.tol && dd <= 1.05 * d + 10.0 * self.tol && dm.dot(t) > 0.5 * dd
        });
        if let Some(known) = ahead {
            // The node in this curve's parameters (a periodic seam can part them).
            let Some(m) = self
                .solve_node(cur)
                .filter(|m| (m.p - known.p).length() <= 100.0 * self.tol)
            else {
                return Ahead::End;
            };
            pts.push(m);
            return Ahead::Node(m);
        }
        let before = pts.len().checked_sub(2).and_then(|i| pts.get(i));
        let Some(before) = before.filter(|_| !cur_is_node) else {
            return Ahead::Clear;
        };
        // The pin's: a least angle under 3 degrees between the planes.
        let (a, b, c) = (before.ang(), cur.ang(), next.ang());
        if !(b < a && b <= c && b < 3.0_f64.to_radians()) {
            return Ahead::Clear;
        }
        let m = self
            .solve_node(cur)
            .filter(|m| (m.p - cur.p).length() < 2.0 * d && self.meets(&m.x) != Some(false));
        let Some(m) = m else {
            return Ahead::Clear;
        };
        if (m.p - cur.p).dot(t) > 0.0 {
            pts.push(m);
        } else if let Some(last) = pts.last_mut() {
            *last = m;
        }
        if !nodes
            .iter()
            .any(|n| (n.p - m.p).length() < 100.0 * self.tol)
        {
            nodes.push(m);
        }
        Ahead::Node(m)
    }

    /// The tangent-plane directions in which the contact goes on from `p` (the pin's
    /// `probe`): 24 directions on a circle of radius `2e-3` model sizes, a contact solved on
    /// the plane across each, those within `0.35` of the radius of their aim kept and
    /// clustered within 30 degrees. `None` where the surfaces coincide about `p` (three
    /// neighbouring directions each find the contact along themselves, within half the angle
    /// between two directions); no direction at a point where either parametrization is not
    /// regular. In the crossing mode a direction counts only where the surfaces meet
    /// ([`Tracer::meets`]), not where they are only within the tolerance of each other.
    pub(in crate::general) fn probe(&self, p: &Contact) -> Option<Vec<Vec3>> {
        self.probe_at(p, 2e-3 * self.size)
    }

    /// [`Tracer::probe`] on a circle whose radius is chosen once, before probing, from the
    /// gap on the pin's circle (row PF1072): the largest height between the surfaces at the
    /// 24 points a first-order step of the pin's radius `r0` reaches. A gap of `tol` or more
    /// there leaves the pin's circle. Below it the circle lies inside the band where the
    /// surfaces are within `tol` of each other, and a contact of order `k` leaves the band at
    /// `r0 (tol / g)^(1/k)`; this takes `k = 4`, the least order of a contact whose relative
    /// form vanishes (a valley's height is even past its form), and probes on twice that. At
    /// a contact of order 2 whose gap there is below `tol / 16`, and where the surfaces show
    /// no gap at all, the circle is still inside the band and the probe finds them
    /// coinciding, as the pin's does.
    pub(in crate::general) fn probe_wide(&self, p: &Contact) -> Option<Vec<Vec3>> {
        let r0 = 2e-3 * self.size;
        let g = self.gap_around(p, r0);
        let r = if g >= self.tol || g <= 0.0 {
            r0
        } else {
            2.0 * r0 * (self.tol / g).sqrt().sqrt()
        };
        self.probe_at(p, r)
    }

    /// The largest height between the surfaces, along `p`'s normal, at the points a
    /// first-order step of length `r` in each of the probe's directions reaches in both
    /// parameter planes.
    fn gap_around(&self, p: &Contact, r: f64) -> f64 {
        let n = p.n[0];
        let (e1, e2) = plane_axes(n);
        let step = core::f64::consts::TAU / PROBE_DIRS as f64;
        let mut g = 0.0_f64;
        for jj in 0..PROBE_DIRS {
            let (sin, cos) = fmath::sin_cos(step * jj as f64);
            let d = e1 * cos + e2 * sin;
            let Some(duv) = self.drop_dir(&p.x, d) else {
                continue;
            };
            if let Some([ea, eb]) = self.evals(&ahead(&p.x, &duv, r)) {
                g = g.max(n.dot(eb.p - ea.p).abs());
            }
        }
        g
    }

    /// [`Tracer::probe`] on a circle of radius `r`.
    fn probe_at(&self, p: &Contact, r: f64) -> Option<Vec<Vec3>> {
        let [ua, ub] = p.uv();
        if !self.regular_at(0, ua) || !self.regular_at(1, ub) {
            return Some(Vec::new());
        }
        let n = p.n[0];
        let (e1, e2) = plane_axes(n);
        let mut hits: Vec<Vec3> = Vec::new();
        let mut along = [false; PROBE_DIRS];
        let step = core::f64::consts::TAU / PROBE_DIRS as f64;
        let cos_half_step = fmath::cos(0.5 * step);
        for (jj, along_jj) in along.iter_mut().enumerate() {
            let (sin, cos) = fmath::sin_cos(step * jj as f64);
            let d = e1 * cos + e2 * sin;
            let Some(duv) = self.drop_dir(&p.x, d) else {
                continue;
            };
            let q_pt = p.p + d * r;
            let Some(q) = self.solve_on_plane(ahead(&p.x, &duv, r), q_pt, d) else {
                continue;
            };
            if (q.p - q_pt).length() > 0.35 * r
                || (self.crossing && self.meets(&q.x) == Some(false))
            {
                continue;
            }
            let hv = q.p - p.p;
            let h_t = hv - n * n.dot(hv);
            *along_jj = h_t.dot(d) > cos_half_step * h_t.length();
            hits.push(unit(hv));
        }
        let three = along
            .iter()
            .zip(along.iter().cycle().skip(1))
            .zip(along.iter().cycle().skip(2))
            .any(|((&a, &b), &c)| a && b && c);
        if three {
            return None;
        }
        let cos30 = fmath::cosd(30.0);
        let mut dirs: Vec<Vec3> = Vec::new();
        for hit in hits {
            if !dirs.iter().any(|d| d.dot(hit) > cos30) {
                dirs.push(hit);
            }
        }
        Some(dirs)
    }
}

/// The uv velocities (per unit length in space) at point `i` of a traced curve (the pin's
/// `tc_uv_der`): the tangent `tan[i]` dropped into both parameter planes, or the finite
/// difference `fd[i]` where that is unreliable (more than twice the difference, as at a
/// pole or a corner).
pub(in crate::general) fn uv_velocity(
    tr: &Tracer<'_>,
    c: &[Contact],
    tan: &[Vec3],
    fd: &[[f64; 4]],
    i: usize,
) -> Option<[Vec2; 2]> {
    let (p, t, f) = (c.get(i)?, *tan.get(i)?, *fd.get(i)?);
    let pairs = |d: [f64; 4]| {
        let [a, b, c, e] = d;
        [Vec2::new(a, b), Vec2::new(c, e)]
    };
    let fd = pairs(f);
    let fine = tr.drop_dir(&p.x, t).map(pairs).filter(|d| {
        d.iter()
            .zip(&fd)
            .all(|(de, df)| de.length() <= 2.0 * df.length() + 1e-12)
    });
    Some(fine.unwrap_or(fd))
}

/// The distance from `x` to the polyline of `poly`, with the segment it is nearest and the
/// parameter on that segment (the pin's `tc_poly_dist`). `None` for no points.
pub(in crate::general) fn poly_distance(x: Point3, poly: &[Contact]) -> Option<(f64, usize, f64)> {
    if let [only] = poly {
        return Some(((x - only.p).length(), 0, 0.0));
    }
    poly.windows(2)
        .enumerate()
        .filter_map(|(i, w)| {
            let [p0, p1] = w else { return None };
            let d = p1.p - p0.p;
            let dd = d.dot(d);
            let t = if dd > 0.0 {
                (x - p0.p).dot(d) / dd
            } else {
                0.0
            };
            let t = t.clamp(0.0, 1.0);
            Some(((x - (p0.p + d * t)).length(), i, t))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
}

/// Whether `x` is on a traced curve: within `tol` of its polyline, or of a span's chord
/// error, two hundredths of its length (the pin's `tc_near_poly`).
pub(in crate::general) fn near_poly(x: Point3, poly: &[Contact], tol: f64) -> bool {
    if let [only] = poly {
        return (x - only.p).length() < tol;
    }
    poly.windows(2).any(|w| {
        let [p0, p1] = w else { return false };
        let d = p1.p - p0.p;
        let dd = d.dot(d);
        let t = if dd > 0.0 {
            (x - p0.p).dot(d) / dd
        } else {
            0.0
        };
        let t = t.clamp(0.0, 1.0);
        (x - (p0.p + d * t)).length() < tol.max(0.02 * dd.sqrt())
    })
}

/// The unit tangents of the polyline of `c`, each from the parabola through three
/// neighbours (across the closure for a closed curve), and the parameters' derivatives by
/// length the same way (the pin's `tc_tangents`). `None` for fewer than two points.
pub(in crate::general) fn tangents(
    c: &[Contact],
    closed: bool,
) -> Option<(Vec<Vec3>, Vec<[f64; 4]>)> {
    let n = c.len();
    // The length along the polyline at each point.
    let s: Vec<f64> = core::iter::once(0.0)
        .chain(c.windows(2).scan(0.0, |run, w| {
            *run += w
                .first()
                .zip(w.last())
                .map_or(0.0, |(a, b)| (b.p - a.p).length());
            Some(*run)
        }))
        .collect();
    let get = |i: usize| Some((*c.get(i)?, *s.get(i)?));
    if n == 2 {
        let ((a, _), (b, sb)) = (get(0)?, get(1)?);
        let t = unit(b.p - a.p);
        let fd = if sb > 0.0 {
            let ([a0, a1, a2, a3], [b0, b1, b2, b3]) = (a.x, b.x);
            [
                (b0 - a0) / sb,
                (b1 - a1) / sb,
                (b2 - a2) / sb,
                (b3 - a3) / sb,
            ]
        } else {
            [0.0; 4]
        };
        return Some((vec![t; 2], vec![fd; 2]));
    }
    let mut tan = Vec::with_capacity(n);
    let mut fd = Vec::with_capacity(n);
    for i in 0..n {
        let (at, t) = if closed && n > 3 && (i == 0 || i == n - 1) {
            let ((pa, sa), (_, sz)) = (get(n - 2)?, get(n - 1)?);
            let ((pb, _), (pc, sc)) = (get(0)?, get(1)?);
            ([(pa, -(sz - sa)), (pb, 0.0), (pc, sc)], 0.0)
        } else {
            let i0 = if i == 0 {
                0
            } else if i == n - 1 {
                n.checked_sub(3)?
            } else {
                i - 1
            };
            ([get(i0)?, get(i0 + 1)?, get(i0 + 2)?], *s.get(i)?)
        };
        let [(pa, ta), (pb, tb), (pc, tc)] = at;
        let w = [
            ((t - tb) + (t - tc)) / ((ta - tb) * (ta - tc)),
            ((t - ta) + (t - tc)) / ((tb - ta) * (tb - tc)),
            ((t - ta) + (t - tb)) / ((tc - ta) * (tc - tb)),
        ];
        let o = Point3::new(0.0, 0.0, 0.0);
        let [wa, wb, wc] = w;
        tan.push(unit((pa.p - o) * wa + (pb.p - o) * wb + (pc.p - o) * wc));
        let ([a0, a1, a2, a3], [b0, b1, b2, b3], [c0, c1, c2, c3]) = (pa.x, pb.x, pc.x);
        fd.push([
            a0 * wa + b0 * wb + c0 * wc,
            a1 * wa + b1 * wb + c1 * wc,
            a2 * wa + b2 * wb + c2 * wc,
            a3 * wa + b3 * wb + c3 * wc,
        ]);
    }
    Some((tan, fd))
}
