// Written for solidcorex. Apache-2.0.
//! A canal net moved to another radius about its spine (the pin's
//! `surface::implicit::canal_of_radius`, #2487 at repin1): the offset of a round whose net
//! lies on the canal surface of radius `r` about its centre line, exactly, as a net.
//!
//! A canal surface's normal at a point `S` lies along its radius `S - c`, `c` the spine's
//! point at the same parameter along it. So the offset of the canal surface by `r' - r` away
//! from the spine is `c + (r' / r) (S - c)` at every parameter. With the net's homogeneous
//! `(X, W)` and the spine's `(Y, V)` over one span, both about the spine's first point, it is
//! `(lambda X V + (1 - lambda) W Y, W V)`, `lambda = r' / r`: products of Bernstein
//! polynomials and no division, of the net's degree plus the spine's along the spine and the
//! net's own across it. Nothing is fitted, so the moved net has no bound of its own: it is
//! the exact offset of the net, to the rounding of its control data.
//!
//! The net keeps its breakpoints along the spine, each interior one at the raised degree's
//! multiplicity (the net's lines and the spine's pieces join there), and its knots across.

use core::fmt;

use scx_num::binomial::{bernstein_product, binomial};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_nurbs::bezier::{bezier_spans, bezier_spans_paid, part};
use scx_nurbs::{Approach, KnotVector, MAX_DEGREE, NurbsCurve};

use crate::bezier::{patch_at, spans_meeting};
use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// A net's proof that it lies on the canal surface of radius `radius` about `spine`, its
/// parameter along the spine read through `map` ([`NurbsSurface::with_proved_canal`]): the
/// pin's exact round's leader, kept on a net opened from a pin record so that its offset is
/// the moved canal ([`NurbsSurface::canal_moved`]), exactly, rather than a fit (row PF4452).
///
/// Only [`NurbsSurface::with_proved_canal`] makes one, after the proof; every operation that
/// builds a new surface (a transform, a reversal, a refit, an edit) builds it without one, so
/// a canal never outlives the net it was proved on. Equality and printing pass it over: it
/// is a fact about the same net, not a part of it.
#[derive(Debug, Clone, PartialEq)]
pub struct Canal {
    spine: NurbsCurve<3>,
    map: SpineMap,
    radius: f64,
    bound: f64,
}

impl Canal {
    /// The spine (the canal's centre line).
    #[must_use]
    pub const fn spine(&self) -> &NurbsCurve<3> {
        &self.spine
    }

    /// How the net's parameter runs along the spine.
    #[must_use]
    pub const fn map(&self) -> SpineMap {
        self.map
    }

    /// The canal's radius.
    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// The proof's bound: no point of the net is further than this from the canal surface
    /// (in its radius), from the residual the proof accepted ([`NurbsSurface::with_proved_canal`]).
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// The spine's point at the net's parameter `w` along it.
    #[must_use]
    pub fn centre(&self, w: f64) -> Option<[f64; 3]> {
        self.spine
            .point(self.map.a + self.map.b * w, Approach::Above)
            .ok()
    }
}

/// How a canal net's parameter runs along its spine (the pin's `LeaderMap`): the spine's
/// parameter is `a + b w`, `w` the net's `u`, or its `v` where `along_v`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpineMap {
    /// The offset `a`.
    pub a: f64,
    /// The scale `b`.
    pub b: f64,
    /// Whether the spine runs along the net's `v`.
    pub along_v: bool,
}

/// Why a net has no moved canal or is not proved on one (the pin's `None` and `false`, where
/// the caller offsets the net as any other surface).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CanalError {
    /// A span of the net does not lie over one piece of the spine (it runs over a joint of
    /// the spine's pieces, or off the spine), or the net's lines are not cut as the spine is.
    NotPaired,
    /// The raised degree (the net's along the spine plus the spine's) passes
    /// [`scx_nurbs::MAX_DEGREE`], or the spine's pieces differ in degree.
    Degree,
    /// A radius is not finite and above zero.
    Radius,
    /// The moved net could not be built from its control data.
    Surface(NurbsSurfaceError),
    /// A Bernstein coefficient of the net's residual from the canal is past the rounding of
    /// computing it: the net is off the canal surface.
    Off,
}

impl CanalError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotPaired | Self::Degree | Self::Radius | Self::Off => ErrorKind::Refused,
            Self::Surface(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotPaired => "canal_not_paired",
            Self::Degree => "canal_degree",
            Self::Radius => "canal_radius",
            Self::Surface(_) => "canal_surface",
            Self::Off => "canal_off",
        }
    }
}

impl fmt::Display for CanalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPaired => f.write_str("the net is not paired with its spine span by span"),
            Self::Degree => f.write_str("the moved net's degree is past the limit"),
            Self::Radius => f.write_str("a canal radius is not finite and above zero"),
            Self::Surface(_) => f.write_str("the moved net could not be built"),
            Self::Off => f.write_str("the net is off the canal surface"),
        }
    }
}

impl std::error::Error for CanalError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

/// A homogeneous Bernstein polynomial of one variable: `[x, y, z, w]` coefficients.
type Bez = Vec<[f64; 4]>;

/// The distinct values of a knot vector, in order (the pin's `breaks`).
fn breaks(knots: &[f64]) -> Vec<f64> {
    let mut b: Vec<f64> = Vec::new();
    for &x in knots {
        if b.last().is_none_or(|l| *l < x) {
            b.push(x);
        }
    }
    b
}

/// The homogeneous Bezier piece `seg` cut to `[lo, hi]` of its `[0, 1]` ([`part`]), reversed
/// when `lo > hi` (the pin's `sub_segment`).
fn sub_segment(seg: &[[f64; 4]], lo: f64, hi: f64) -> Option<Bez> {
    if lo <= hi {
        return part(seg, [lo, hi]).ok();
    }
    let mut cut = part(seg, [hi, lo]).ok()?;
    cut.reverse();
    Some(cut)
}

/// The spine's piece over the net's span `[w0, w1]` (through `map`), cut from the one of the
/// spine's pieces `segs` (between its breakpoints `spine_breaks`) that holds it and oriented
/// as the net runs; `None` for a span that runs over a joint of the spine's pieces, or off
/// the spine (the pin's `spine_piece`).
fn spine_piece(segs: &[Bez], spine_breaks: &[f64], map: SpineMap, w0: f64, w1: f64) -> Option<Bez> {
    // the rounding of placing a span on the spine: of a + b w and of the spine's knots (the
    // pin's own allowance)
    let span_tol = |s: f64| 8.0 * f64::EPSILON * (map.a.abs() + (map.b * s).abs() + s.abs());
    let (s0, s1) = (map.a + map.b * w0, map.a + map.b * w1);
    let mid = 0.5 * (s0 + s1);
    // the first of the pieces that holds `mid`: the breakpoints rise
    let m = spine_breaks.partition_point(|k| *k < mid).saturating_sub(1);
    let (&ka, &kb, seg) = (spine_breaks.get(m)?, spine_breaks.get(m + 1)?, segs.get(m)?);
    if !(ka <= mid && mid <= kb) {
        return None;
    }
    let local = |s: f64| -> Option<f64> {
        let t = (s - ka) / (kb - ka);
        let slack = span_tol(s) / (kb - ka);
        (t >= -slack && t <= 1.0 + slack).then(|| t.clamp(0.0, 1.0))
    };
    sub_segment(seg, local(s0)?, local(s1)?)
}

/// A curve's Bezier pieces, homogeneous and moved by `-o w` (about `o`).
fn pieces_about(spans: Vec<Vec<([f64; 3], f64)>>, o: [f64; 3]) -> Vec<Bez> {
    spans
        .into_iter()
        .map(|span| {
            span.into_iter()
                .map(|(p, w)| [p[0] - o[0] * w, p[1] - o[1] * w, p[2] - o[2] * w, w])
                .collect()
        })
        .collect()
}

/// A Bernstein polynomial of degrees `(p, q)`, coefficient `i (q + 1) + j` (the pin's
/// `BPoly`).
#[derive(Clone)]
struct Poly2 {
    p: usize,
    q: usize,
    c: Vec<f64>,
}

impl Poly2 {
    /// The pin's `BPoly::mul`.
    fn mul(&self, o: &Self) -> Self {
        let (p, q) = (self.p + o.p, self.q + o.q);
        let mut c = vec![0.0; (p + 1) * (q + 1)];
        for i in 0..=self.p {
            for j in 0..=self.q {
                let a = self.c.get(i * (self.q + 1) + j).copied().unwrap_or(0.0);
                for k in 0..=o.p {
                    for l in 0..=o.q {
                        let b = o.c.get(k * (o.q + 1) + l).copied().unwrap_or(0.0);
                        let f = binomial(self.p, i) * binomial(o.p, k) / binomial(p, i + k)
                            * binomial(self.q, j)
                            * binomial(o.q, l)
                            / binomial(q, j + l);
                        if let Some(slot) = c.get_mut((i + k) * (q + 1) + j + l) {
                            *slot += f * a * b;
                        }
                    }
                }
            }
        }
        Self { p, q, c }
    }

    /// `a self + b o`, of the same degrees (the pin's `BPoly::combine`).
    fn combine(&self, a: f64, o: &Self, b: f64) -> Self {
        Self {
            p: self.p,
            q: self.q,
            c: self
                .c
                .iter()
                .zip(&o.c)
                .map(|(x, y)| a * x + b * y)
                .collect(),
        }
    }

    fn max_abs(&self) -> f64 {
        self.c.iter().fold(0.0_f64, |m, x| m.max(x.abs()))
    }
}

/// Whether `net` lies on the canal surface of `spine` of radius `radius` (the pin's
/// `lies_on_canal`): on each Bezier patch, the spine's piece over the patch's span gives
/// `(Y, V)`, and every Bernstein coefficient of `|X V - W Y|^2 - r^2 W^2 V^2` (`(X, W)` the
/// net's homogeneous points, both about the spine's first point) is within the rounding of
/// computing it, `gamma_K` times the size of its terms in the absolute points. A patch whose
/// span runs over a joint of the spine's pieces, or off the spine, is not on it. On the
/// canal, the bound in radius the accepted residual gives: `|f| <= m` with `W V >= n` makes
/// `|d^2 - r^2| <= m / n^2`, so `|d - r| <= m / (n^2 r)`. `pay` is asked before the spine is cut
/// into its pieces ([`bezier_spans_paid`]), for its numbers again before these are moved, for the
/// net's knots each way before its spans are listed, and before each patch is cut and its residual
/// made, a unit a coefficient. Its error ends the proof.
fn lies_on_canal(
    net: &NurbsSurface<3>,
    spine: &NurbsCurve<3>,
    map: SpineMap,
    radius: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), CanalError>,
) -> Result<f64, CanalError> {
    let o = *spine.points().first().ok_or(CanalError::NotPaired)?;
    let segs = bezier_spans_paid(spine, pay)?.ok_or(CanalError::NotPaired)?;
    pay(spine.knots().len() + spine.points().len())?;
    let segs = pieces_about(segs, o);
    let spine_breaks = breaks(spine.knot_vector().knots());
    let mut spans = |axis| {
        pay(net.knots(axis).len())?;
        let spans = spans_meeting(net, axis, f64::NEG_INFINITY, f64::INFINITY);
        if spans.len() != breaks(net.knots(axis)).len().saturating_sub(1) {
            return Err(CanalError::NotPaired);
        }
        Ok(spans)
    };
    let (us, vs) = (spans(ParamAxis::U)?, spans(ParamAxis::V)?);
    let (p, q) = (net.degree(ParamAxis::U), net.degree(ParamAxis::V));
    let along = if map.along_v {
        ParamAxis::V
    } else {
        ParamAxis::U
    };
    let mut bound = 0.0_f64;
    // each patch is cut from the net when its turn comes: a net of high degree has many times its
    // own points in its patches
    for (su, sv) in us.iter().flat_map(|&a| vs.iter().map(move |&b| (a, b))) {
        let at = if map.along_v { sv } else { su };
        let &[w0, w1] = net
            .knots(along)
            .get(at..at + 2)
            .ok_or(CanalError::NotPaired)?
        else {
            return Err(CanalError::NotPaired);
        };
        // (each of the spine's pieces has the spine's degree)
        let sd = spine.degree();
        let (rp, rq) = if map.along_v {
            (p, q + sd)
        } else {
            (p + sd, q)
        };
        pay((2 * rp + 1) * (2 * rq + 1))?;
        let piece = spine_piece(&segs, &spine_breaks, map, w0, w1).ok_or(CanalError::NotPaired)?;
        let turn = |k: usize| -> Poly2 {
            let c = piece
                .iter()
                .map(|h| h.get(k).copied().unwrap_or(0.0))
                .collect();
            if map.along_v {
                Poly2 { p: 0, q: sd, c }
            } else {
                Poly2 { p: sd, q: 0, c }
            }
        };
        let (y, v) = ([turn(0), turn(1), turn(2)], turn(3));
        let patch = patch_at(net, su, sv).ok_or(CanalError::NotPaired)?;
        let comp = |k: usize| -> Poly2 {
            let c = patch
                .net
                .iter()
                .map(|(h, _)| {
                    let ok = o.get(k).copied().unwrap_or(0.0);
                    h.get(k).copied().unwrap_or(0.0) - ok * h[3]
                })
                .collect();
            Poly2 { p, q, c }
        };
        let xs = [comp(0), comp(1), comp(2)];
        let ws = Poly2 {
            p,
            q,
            c: patch.net.iter().map(|(h, _)| h[3]).collect(),
        };
        let mut f: Option<Poly2> = None;
        for (xi, yi) in xs.iter().zip(&y) {
            let d = xi.mul(&v).combine(1.0, &ws.mul(yi), -1.0);
            let d2 = d.mul(&d);
            f = Some(match f {
                None => d2,
                Some(g) => g.combine(1.0, &d2, 1.0),
            });
        }
        let wv = ws.mul(&v);
        let f = f
            .ok_or(CanalError::NotPaired)?
            .combine(1.0, &wv.mul(&wv), -radius * radius);
        let om = o[0].abs().max(o[1].abs()).max(o[2].abs());
        let (wm, vm) = (ws.max_abs(), v.max_abs());
        let xa = xs.iter().map(Poly2::max_abs).fold(0.0_f64, f64::max) + om * wm;
        let ya = y.iter().map(Poly2::max_abs).fold(0.0_f64, f64::max) + om * vm;
        let size = xa * vm + wm * ya + radius * wm * vm;
        let tol = gamma(8 * (p + sd + 1) * (q + sd + 1) + 16) * size * size;
        let worst = f.max_abs();
        if worst.is_nan() || worst > tol {
            return Err(CanalError::Off);
        }
        // W V's least Bernstein coefficient bounds it below (its hull); weights are positive
        let least = wv.c.iter().fold(f64::INFINITY, |m, x| m.min(*x));
        if least.is_nan() || least <= 0.0 {
            return Err(CanalError::Off);
        }
        bound = bound.max(worst / (least * least * radius));
    }
    Ok(bound)
}

impl NurbsSurface<3> {
    /// This net with its proof that it lies on the canal surface of radius `radius` about
    /// `spine` (its parameter along the spine read through `map`): the pin's `lies_on_canal`,
    /// each Bernstein coefficient of the net's residual from the canal within the rounding
    /// of computing it. The proof's bound is kept ([`Canal::bound`]).
    ///
    /// # Errors
    ///
    /// [`CanalError::Radius`] for a radius not finite and above zero;
    /// [`CanalError::NotPaired`] where a patch of the net is not over one piece of the spine;
    /// [`CanalError::Off`] where the net is off the canal.
    pub fn with_proved_canal(
        self,
        spine: NurbsCurve<3>,
        map: SpineMap,
        radius: f64,
    ) -> Result<Self, CanalError> {
        self.proved_on_canal(spine, map, radius, &mut |_| Ok(()))
    }

    /// [`Self::with_proved_canal`] within `budget`, a unit a coefficient of the residual of each
    /// patch, for each number the spine is cut into its pieces with and then moved by, and for each
    /// of the net's knots; ended by `stop`, which is asked first whatever the spine and the radius:
    /// the same net where both suffice.
    ///
    /// # Errors
    ///
    /// As [`Self::with_proved_canal`], and [`CanalError::Surface`] with
    /// [`NurbsSurfaceError::Exhausted`] when `budget` runs out and
    /// [`NurbsSurfaceError::Stopped`] when `stop` is set: whether the net lies on the canal is
    /// then not told.
    pub fn with_proved_canal_within(
        self,
        spine: NurbsCurve<3>,
        map: SpineMap,
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, CanalError> {
        let mut pay = |n: usize| {
            stop.check()
                .map_err(NurbsSurfaceError::Stopped)
                .and_then(|()| {
                    budget
                        .charge(n as u64)
                        .map_err(NurbsSurfaceError::Exhausted)
                })
                .map_err(CanalError::Surface)
        };
        pay(0)?;
        let proved = self.proved_on_canal(spine, map, radius, &mut pay);
        // a stop set in the last patch's work is no success either
        pay(0)?;
        proved
    }

    fn proved_on_canal(
        mut self,
        spine: NurbsCurve<3>,
        map: SpineMap,
        radius: f64,
        pay: &mut dyn FnMut(usize) -> Result<(), CanalError>,
    ) -> Result<Self, CanalError> {
        if !(radius.is_finite() && radius > 0.0) {
            return Err(CanalError::Radius);
        }
        let bound = lies_on_canal(&self, &spine, map, radius, pay)?;
        self.set_canal(Canal {
            spine,
            map,
            radius,
            bound,
        });
        Ok(self)
    }

    /// The canal this net was proved on, if any ([`NurbsSurface::with_proved_canal`]).
    #[must_use]
    pub fn canal(&self) -> Option<&Canal> {
        self.canal_cell()
    }

    /// This net moved to the canal of radius `moved` about its proved canal's spine
    /// ([`NurbsSurface::canal_moved`] on [`NurbsSurface::canal`]); `None` without one.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::canal_moved`].
    pub fn moved_on_canal(&self, moved: f64) -> Option<Result<Self, CanalError>> {
        let c = self.canal()?;
        Some(self.canal_moved(&c.spine, c.map, c.radius, moved))
    }

    /// This net, which lies on the canal surface of radius `radius` about `spine` (its
    /// parameter along the spine read through `map`), moved to the canal surface of radius
    /// `moved` about it: each point `c + (moved / radius) (S - c)` (module docs). The offset
    /// of the canal surface by `moved - radius` away from the spine, exactly, at every
    /// parameter.
    ///
    /// # Errors
    ///
    /// - [`CanalError::Radius`] for a radius not finite and above zero;
    /// - [`CanalError::NotPaired`] where a span of the net is not over one piece of the
    ///   spine, the net's lines do not cut as its knots, or the spine is not clamped;
    /// - [`CanalError::Degree`] where the raised degree passes the limit;
    /// - [`CanalError::Surface`] where the moved control data builds no surface.
    pub fn canal_moved(
        &self,
        spine: &NurbsCurve<3>,
        map: SpineMap,
        radius: f64,
        moved: f64,
    ) -> Result<Self, CanalError> {
        if !(radius.is_finite() && radius > 0.0 && moved.is_finite() && moved > 0.0) {
            return Err(CanalError::Radius);
        }
        let o = *spine.points().first().ok_or(CanalError::NotPaired)?;
        let segs = pieces_about(bezier_spans(spine).ok_or(CanalError::NotPaired)?, o);
        let spine_breaks = breaks(spine.knot_vector().knots());
        let along_axis = if map.along_v {
            ParamAxis::V
        } else {
            ParamAxis::U
        };
        let degree = self.degree(along_axis);
        let knots = self.knots(along_axis);
        let along = breaks(knots);
        let pieces: Vec<Bez> = along
            .windows(2)
            .map(|span| match span {
                [w0, w1] => spine_piece(&segs, &spine_breaks, map, *w0, *w1),
                _ => None,
            })
            .collect::<Option<_>>()
            .ok_or(CanalError::NotPaired)?;
        let spine_degree = pieces
            .first()
            .map(|p| p.len().saturating_sub(1))
            .ok_or(CanalError::NotPaired)?;
        let raised = degree + spine_degree;
        if raised > MAX_DEGREE || pieces.iter().any(|p| p.len() != spine_degree + 1) {
            return Err(CanalError::Degree);
        }
        let lambda = moved / radius;
        let homogeneous = |i: usize, j: usize| -> Option<[f64; 4]> {
            if let (Some(x), Some(w)) = (self.weighted_points(), self.weights()) {
                let (p, w) = (x.get(i, j)?, *w.get(i, j)?);
                Some([p[0], p[1], p[2], w])
            } else {
                let p = self.points().get(i, j)?;
                Some([p[0], p[1], p[2], 1.0])
            }
        };
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let (lines, points) = if map.along_v {
            (rows, cols)
        } else {
            (cols, rows)
        };
        let line_kv = self.knot_vector(along_axis).clone();
        let mut moved_lines: Vec<Vec<[f64; 4]>> = Vec::with_capacity(lines);
        for line in 0..lines {
            let mut cpts = Vec::with_capacity(points);
            for at in 0..points {
                let c = if map.along_v {
                    homogeneous(line, at)
                } else {
                    homogeneous(at, line)
                };
                cpts.push(c.ok_or(CanalError::NotPaired)?);
            }
            let (weighted, weights): (Vec<[f64; 3]>, Vec<f64>) =
                cpts.iter().map(|c| ([c[0], c[1], c[2]], c[3])).unzip();
            let unweighted: Vec<[f64; 3]> = weighted
                .iter()
                .zip(&weights)
                .map(|(p, w)| [p[0] / w, p[1] / w, p[2] / w])
                .collect();
            let curve = NurbsCurve::new(line_kv.clone(), unweighted, Some(weights))
                .map_err(|_| CanalError::NotPaired)?;
            let beziers = bezier_spans(&curve).ok_or(CanalError::NotPaired)?;
            if beziers.len() != pieces.len() {
                return Err(CanalError::NotPaired);
            }
            let mut moved_line: Vec<[f64; 4]> = Vec::new();
            for (bezier, y) in beziers.iter().zip(&pieces) {
                let ws: Vec<f64> = bezier.iter().map(|c| c.1).collect();
                let v: Vec<f64> = y.iter().map(|c| c[3]).collect();
                let wv = bernstein_product(&ws, &v);
                let mut xs: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
                for (k, x) in xs.iter_mut().enumerate() {
                    let xk: Vec<f64> = bezier
                        .iter()
                        .map(|(p, w)| {
                            p.get(k).copied().unwrap_or(0.0) - o.get(k).copied().unwrap_or(0.0) * w
                        })
                        .collect();
                    let yk: Vec<f64> = y.iter().map(|c| c.get(k).copied().unwrap_or(0.0)).collect();
                    let xv = bernstein_product(&xk, &v);
                    let wy = bernstein_product(&ws, &yk);
                    *x = xv
                        .iter()
                        .zip(&wy)
                        .map(|(a, b)| lambda * a + (1.0 - lambda) * b)
                        .collect();
                }
                // a piece's first point is the last of the piece before it
                let first = usize::from(!moved_line.is_empty());
                for i in first..=raised {
                    let wi = wv.get(i).copied().ok_or(CanalError::Degree)?;
                    let at = |k: usize| xs.get(k).and_then(|x| x.get(i)).copied().unwrap_or(0.0);
                    moved_line.push([at(0) + o[0] * wi, at(1) + o[1] * wi, at(2) + o[2] * wi, wi]);
                }
            }
            moved_lines.push(moved_line);
        }
        let mut raised_knots: Vec<f64> = Vec::new();
        for (i, &b) in along.iter().enumerate() {
            let ends = i == 0 || i + 1 == along.len();
            raised_knots.extend(core::iter::repeat_n(b, raised + usize::from(ends)));
        }
        let raised_kv = KnotVector::new(raised, raised_knots).map_err(|cause| {
            CanalError::Surface(NurbsSurfaceError::BadKnots {
                axis: along_axis,
                cause,
            })
        })?;
        let across_axis = if map.along_v {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let across_kv = self.knot_vector(across_axis).clone();
        let per_line = moved_lines.first().map_or(0, Vec::len);
        // the net's rows run along u: along v the lines are its rows, else its columns
        let (nrows, ncols) = if map.along_v {
            (lines, per_line)
        } else {
            (per_line, lines)
        };
        let mut weighted = Vec::with_capacity(nrows * ncols);
        let mut weights = Vec::with_capacity(nrows * ncols);
        for i in 0..nrows {
            for j in 0..ncols {
                let c = if map.along_v {
                    moved_lines.get(i).and_then(|l| l.get(j))
                } else {
                    moved_lines.get(j).and_then(|l| l.get(i))
                };
                let c = c.ok_or(CanalError::NotPaired)?;
                weighted.push([c[0], c[1], c[2]]);
                weights.push(c[3]);
            }
        }
        let (u, v) = if map.along_v {
            (across_kv, raised_kv)
        } else {
            (raised_kv, across_kv)
        };
        let weighted = Net::new(nrows, ncols, weighted).map_err(CanalError::Surface)?;
        let weights = Net::new(nrows, ncols, weights).map_err(CanalError::Surface)?;
        Self::from_homogeneous(u, v, weighted, weights).map_err(CanalError::Surface)
    }
}
