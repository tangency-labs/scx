// Written for solidcorex. Apache-2.0.
//! A first pass for an exact pcurve on its own analytic surface (research 74 §109).
//!
//! An [`OnChart`](scx_curve::OnChart) pcurve is `p(t) = chart⁻¹(C(t))`, the chart's closed-form
//! inverse of a 3-D curve. When `C` is the edge's own curve, at the edge's parameter, and the
//! chart is the surface's own, `S(p(t))` is the surface's foot of `C(t)`: on a plane the
//! projection along the normal, on a cylinder or a sphere the radial projection; on a cone it
//! is the point of the same height and angle. So the gap `|S(p(t)) - C(t)|` is `|z|`,
//! `|rho - r|`, `||q| - r|` or `|rho - (r + k z)|` in the surface's frame, with `rho` the
//! distance from the axis and `|q|` from the centre (a torus's is in [`torus_bound`]). Each is a polynomial in `t` over a span
//! of a polynomial B-spline `C` (or a square root of one), so each span's Bernstein
//! coefficients bound it with no search: `z` is linear in `C`'s Bézier points, `rho²` is the
//! degree-`2p` product of them.
//!
//! A rational `C = C̃ / w` (positive weights) is read in its homogeneous points: `z = z̃ / w`
//! and `rho² - r² = (rhõ² - r² w²) / w²`, a degree-`p` and a degree-`2p` polynomial over
//! one, and `|rho - r| = |rho² - r²| / (rho + r)`. The numerator is taken coefficient by
//! coefficient before its hull, so a span that is an exact arc of radius `r` (a screw
//! wall's row, `PF34`) bounds to rounding, where the hull of `rho²` alone would not cancel.
//! A cone (`rho² - (r + k z)²`, over a span that stays off the apex) and a sphere
//! (`|q|² - r²`) are read this way for every `C`, a polynomial one's weights being one.
//!
//! The Bézier points come from the B-spline by blossoming (Ramshaw; de Boor's recurrence with
//! one argument per level, Piegl-Tiller §5.4 for the knot-insertion view), all in [`Ivl`], so
//! every value is enclosed. A span whose bound misses the target is halved (de Casteljau, in
//! [`Ivl`]) a few times: the Bernstein bound's excess shrinks with the square of the length.
//!
//! The pass gives an upper bound only. The caller returns it when it meets the aim and runs
//! [`self_gap_search`] otherwise: the same spans' Bézier pieces, bounded the same way, with
//! the gap's values at their ends for the lower end, the piece of the largest bound halved
//! until the bracket meets the aim (row PF3790). It replaces, for these shapes, the field
//! search's interval jets of the chart pcurve, which took thousands of points to narrow a
//! many-span edge's bracket to a sixty-fourth of the zone (a hole's or a pattern's imprint,
//! and every such edge a document's import writes).

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_curve::{ChartKind, Curve, Curve2, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_nurbs::NurbsCurve;

use super::compose::{MOST, Scaled};
use super::{Aim, Bracket, Short};
use crate::surface::Surface;

/// Halvings of a span whose bound misses the target, at most.
const DEPTH: u32 = 3;

/// Relative pad for the frame's axes being unit and square only to rounding: the surface the
/// chart evaluates and the ideal plane or cylinder differ by a few units in the last place of
/// the coordinates' size.
const AXES: f64 = 64.0 * f64::EPSILON;

/// What the pass reports: the bound and the number of curve spans it read.
pub(super) struct SelfGap {
    pub(super) upper: f64,
    pub(super) spans: u64,
}

/// The spans of `curve` meeting `[lo, hi]`, at most: what [`self_gap`] reads.
pub(super) fn spans_in(curve: &Curve, (lo, hi): (f64, f64)) -> u64 {
    let Curve::Nurbs(c) = curve else {
        return 0;
    };
    let k = c.knots();
    k.windows(2)
        .filter(|w| matches!(w, [a, b] if a < b && *b > lo && *a < hi))
        .count() as u64
}

/// `sup |S(p(t)) - C(t)|` over `[lo, hi]` when `pcurve` is `curve` through `surface`'s own
/// plane, cylinder, cone, sphere or torus chart at the same parameter and `curve` is a B-spline,
/// polynomial or with positive weights; each span halved while its bound is above `target`, [`DEPTH`] times at most. `None` where
/// the shapes differ (the search decides those) or a value is not finite.
pub(super) fn self_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    target: f64,
) -> Option<SelfGap> {
    let on = OnOwnChart::of(surface, pcurve, curve, (lo, hi))?;
    bound_spans(&on, (lo, hi), target, || Some(()))
}

fn bound_spans(
    on: &OnOwnChart<'_>,
    (lo, hi): (f64, f64),
    target: f64,
    mut step: impl FnMut() -> Option<()>,
) -> Option<SelfGap> {
    let (knots, p) = (on.c.knots(), on.c.degree());
    let mut upper = 0.0_f64;
    let mut spans = 0_u64;
    let mut scale = 0.0_f64;
    let last = knots.len().saturating_sub(p + 1);
    for (k, w) in knots.windows(2).enumerate().take(last).skip(p) {
        let &[a, b] = w else {
            continue;
        };
        if !(a < b && b > lo && a < hi) {
            continue;
        }
        step()?;
        spans += 1;
        let bez = bezier(knots, &on.pts, p, k, (a, b))?;
        scale = on.scale(scale, &bez);
        upper = upper.max(on.ctx.piece(&bez, target, DEPTH)?);
    }
    let upper = round_up(upper + AXES * on.pad(scale));
    // a range that meets no span in more than an end (a parameter at a knot) is not bounded here
    (spans > 0 && upper.is_finite()).then_some(SelfGap { upper, spans })
}

/// A chart pcurve read through its curve's spans ([`self_gap`]'s shapes): the curve, its
/// homogeneous points and the shape's frame.
struct OnOwnChart<'a> {
    c: &'a NurbsCurve<3>,
    ctx: Ctx,
    /// Homogeneous points `(w P, w)`; a polynomial curve's weight is exactly one.
    pts: Vec<[f64; 4]>,
    /// The largest coordinate of the control points (a rational span lies in their hull).
    hull_scale: f64,
}

impl<'a> OnOwnChart<'a> {
    fn of(
        surface: &Surface,
        pcurve: &Curve2,
        curve: &'a Curve,
        (lo, hi): (f64, f64),
    ) -> Option<Self> {
        let (Curve2::OnChart(on), Curve::Nurbs(c)) = (pcurve, curve) else {
            return None;
        };
        let chart = surface.chart()?;
        if *on.chart() != chart || on.shift() != ParamShift::NONE {
            return None;
        }
        let same = match on.curve() {
            Curve::Nurbs(d) => std::sync::Arc::ptr_eq(c, d) || **c == **d,
            _ => false,
        };
        if !same {
            return None;
        }
        let covers = |a: f64, b: f64| a <= lo && hi <= b;
        let dom = c.domain();
        if !covers(dom.min(), dom.max()) {
            return None;
        }
        match pcurve.domain() {
            ParamDomain::Bounded(e) if covers(e.min(), e.max()) => {}
            _ => return None,
        }
        let shape = match chart.kind() {
            ChartKind::Plane => Shape::Plane,
            ChartKind::Cylinder { radius } => Shape::Cylinder(radius.mm()),
            ChartKind::Cone => {
                let Surface::Cone(c) = surface else {
                    return None;
                };
                // `z` below is the frame's own; the cone's height runs along it by its sense.
                Shape::Cone(c.radius().mm(), c.slope() * c.sense().sign())
            }
            ChartKind::Sphere => {
                let Surface::Sphere(s) = surface else {
                    return None;
                };
                Shape::Sphere(s.radius().mm())
            }
            ChartKind::Torus { major } => {
                let Surface::Torus(t) = surface else {
                    return None;
                };
                // `torus_bound` composes forms of degree `4p`: above [`MOST`] no piece is ever
                // bounded, however it is halved, so such an edge is the field search's.
                if 4 * c.degree() > MOST {
                    return None;
                }
                Shape::Torus(major.mm(), t.minor().mm())
            }
            _ => return None,
        };
        let frame = chart.frame();
        let o = frame.origin();
        let z = frame.z().as_vec();
        let lift = |v: [f64; 3]| v.map(Ivl::from);
        let o = lift([o.x, o.y, o.z]);
        let z = lift([z.x, z.y, z.z]);
        let zz = dot(z, z);
        if !zz.is_positive() {
            return None;
        }
        let ctx = Ctx {
            shape,
            o,
            z,
            zn: zz.sqrt(),
            weights: weights(c.degree()),
            rational: c.weights().is_some(),
        };
        let pts: Vec<[f64; 4]> = match (c.weighted_points(), c.weights()) {
            (Some(wp), Some(w)) => {
                if !w.iter().all(|x| *x > 0.0) {
                    return None;
                }
                wp.iter()
                    .zip(w)
                    .map(|(q, w)| [q[0], q[1], q[2], *w])
                    .collect()
            }
            _ => c.points().iter().map(|q| [q[0], q[1], q[2], 1.0]).collect(),
        };
        let hull_scale = c
            .points()
            .iter()
            .flat_map(|q| q.iter().map(|x| x.abs()))
            .fold(0.0, f64::max);
        Some(Self {
            c,
            ctx,
            pts,
            hull_scale,
        })
    }

    /// `scale` widened to the coordinates of a piece's points.
    fn scale(&self, scale: f64, bez: &[[Ivl; 4]]) -> f64 {
        if self.ctx.rational {
            return self.hull_scale;
        }
        bez.iter().fold(scale, |s, q| {
            s.max(q[..3].iter().map(|x| x.mag()).fold(0.0, f64::max))
        })
    }

    /// The size the frame's [`AXES`] pad is taken of, for points of coordinates up to `scale`.
    fn pad(&self, scale: f64) -> f64 {
        (match self.ctx.shape {
            Shape::Plane => 0.0,
            Shape::Cylinder(r) | Shape::Sphere(r) => r,
            Shape::Cone(r, k) => r + k.abs() * scale,
            Shape::Torus(major, minor) => major + minor,
        }) + scale
            + self.ctx.o.iter().map(|x| x.mag()).fold(0.0, f64::max)
    }
}

/// [`self_gap`]'s spans searched to `aim` (row PF3790): the gap is bounded over Bézier pieces
/// by [`Ctx::bound`] and at their ends by [`Ctx::at`], and the piece of the largest bound is
/// halved (de Casteljau) until the bracket meets the aim, one budget unit per piece bounded.
/// The pieces are cut in the same order whatever the aim, which only says when to stop
/// ([`GapRoute::Analytic`](super::GapRoute::Analytic)). Each piece is clipped to `[lo, hi]`,
/// so the ends' values are points of the range. `None` where [`self_gap`] has no shape for
/// the inputs (decided by the inputs alone, before any piece is bounded), else the bracket
/// or [`Short`] with the bracket reached.
pub(super) fn self_gap_search(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Result<Bracket, (Bracket, Short)>> {
    let on = OnOwnChart::of(surface, pcurve, curve, (lo, hi))?;
    // one parameter has no Bézier piece to search
    (lo < hi).then(|| on.search((lo, hi), aim, budget, stop))
}

/// A Bézier piece of [`self_gap_search`] over `[a, b]`, by its bound.
struct BezPiece {
    upper: f64,
    a: f64,
    b: f64,
    bez: Vec<[Ivl; 4]>,
}

impl PartialEq for BezPiece {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for BezPiece {}
impl PartialOrd for BezPiece {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for BezPiece {
    /// The larger bound first, then the earlier piece: deterministic.
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.a.total_cmp(&self.a))
    }
}

impl OnOwnChart<'_> {
    fn search(
        &self,
        (lo, hi): (f64, f64),
        aim: Aim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Bracket, (Bracket, Short)> {
        let (knots, p) = (self.c.knots(), self.c.degree());
        let open = |lower: f64| Bracket {
            lower,
            upper: f64::INFINITY,
        };
        // Every piece and every end in [lo, hi]: the pad is taken of the widest.
        let mut first = Vec::new();
        let mut scale = 0.0_f64;
        let last = knots.len().saturating_sub(p + 1);
        for (k, w) in knots.windows(2).enumerate().take(last).skip(p) {
            let &[a, b] = w else {
                continue;
            };
            let (a, b) = (a.max(lo), b.min(hi));
            if a >= b {
                continue;
            }
            let Some(bez) = bezier(knots, &self.pts, p, k, (a, b)) else {
                return Err((open(0.0), Short::Precision));
            };
            scale = self.scale(scale, &bez);
            first.push((a, b, bez));
        }
        let pad = AXES * self.pad(scale);
        // The gap at an end, from the ideal shape's to the surface's: within `pad`.
        let at = |q: [Ivl; 4]| {
            self.ctx
                .at(q)
                .map(|g| (round_down(g.lo - pad).max(0.0), g.hi))
        };
        let mut lower = 0.0_f64;
        let mut upper_pts = 0.0_f64;
        let mut heap = BinaryHeap::new();
        let mut stuck = f64::NEG_INFINITY;
        for (a, b, bez) in first {
            budget
                .charge(1)
                .map_err(|e| (open(lower), Short::Exhausted(e)))?;
            // An end without an enclosed value raises neither end of the bracket: the piece's
            // bound covers it.
            for (l, u) in [bez.first(), bez.last()]
                .into_iter()
                .flatten()
                .filter_map(|q| at(*q))
            {
                lower = lower.max(l);
                upper_pts = upper_pts.max(u);
            }
            // A piece its Bernstein form does not bound yet (a long piece whose hull reaches
            // the axis) is unbounded: the largest, so cut first.
            let upper = self.ctx.bound(&bez).unwrap_or(f64::INFINITY);
            heap.push(BezPiece { upper, a, b, bez });
        }
        loop {
            let top = heap
                .peek()
                .map_or(f64::NEG_INFINITY, |q| q.upper)
                .max(upper_pts)
                .max(stuck);
            let up = round_up(top + pad);
            let now = Bracket {
                lower,
                upper: if up.is_finite() {
                    up.max(lower)
                } else {
                    f64::INFINITY
                },
            };
            if aim.met(now) {
                return Ok(now);
            }
            let Some(q) = heap.pop() else {
                return Err((now, Short::Precision));
            };
            let m = q.a + (q.b - q.a) / 2.0;
            if !(m > q.a && m < q.b) {
                stuck = stuck.max(q.upper);
                continue;
            }
            stop.check().map_err(|_| (now, Short::Stopped))?;
            budget.charge(2).map_err(|e| (now, Short::Exhausted(e)))?;
            let (l, r) = halves(&q.bez);
            if let Some((gl, gu)) = l.last().and_then(|x| at(*x)) {
                lower = lower.max(gl);
                upper_pts = upper_pts.max(gu);
            }
            for (a, b, bez) in [(q.a, m, l), (m, q.b, r)] {
                let upper = self.ctx.bound(&bez).unwrap_or(f64::INFINITY);
                // A piece within the largest value seen raises neither end.
                if upper > lower {
                    heap.push(BezPiece { upper, a, b, bez });
                }
            }
        }
    }
}

/// `sup |S(p(t)) - C(t)|` over `[lo, hi]` when `surface` is a plane and `pcurve` a B-spline in
/// its coordinates with `curve`'s knots, degree and weights (a NURBS edge's projection,
/// `pcurve::on_plane`, which keeps the curve's knots). The plane is affine, so `S(p(t)) - C(t)`
/// is itself the B-spline whose control points are `o + u_i x + v_i y - P_i`; over a span it
/// lies in the hull of that span's `p + 1` of them (the weights positive), so the longest of
/// those bounds it, enclosed in [`Ivl`]. No search; `None` where the shapes differ or a value
/// is not finite.
pub(super) fn plane_spline_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
) -> Option<SelfGap> {
    let (Surface::Plane(s), Curve2::Nurbs(q), Curve::Nurbs(c)) = (surface, pcurve, curve) else {
        return None;
    };
    if q.degree() != c.degree() || q.knots() != c.knots() {
        return None;
    }
    match (q.weights(), c.weights()) {
        (None, None) => {}
        (Some(a), Some(b)) if a == b && a.iter().all(|w| *w > 0.0) => {}
        _ => return None,
    }
    let dom = c.domain();
    if !(dom.min() <= lo && hi <= dom.max()) {
        return None;
    }
    let f = s.frame();
    let lift = |v: [f64; 3]| v.map(Ivl::from);
    let o = f.origin();
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    let (o, x, y) = (
        lift([o.x, o.y, o.z]),
        lift([x.x, x.y, x.z]),
        lift([y.x, y.y, y.z]),
    );
    let (knots, p) = (c.knots(), c.degree());
    let (uv, pts) = (q.points(), c.points());
    let mut upper = 0.0_f64;
    let mut spans = 0_u64;
    let last = knots.len().saturating_sub(p + 1);
    for (k, w) in knots.windows(2).enumerate().take(last).skip(p) {
        let &[a, b] = w else {
            continue;
        };
        if !(a < b && b > lo && a < hi) {
            continue;
        }
        spans += 1;
        for i in k.checked_sub(p)?..=k {
            let ([u, v], pt) = (*uv.get(i)?, lift(*pts.get(i)?));
            let (u, v) = (Ivl::from(u), Ivl::from(v));
            let on = [
                o[0] + x[0] * u + y[0] * v,
                o[1] + x[1] * u + y[1] * v,
                o[2] + x[2] * u + y[2] * v,
            ];
            let d = sub(on, pt);
            upper = upper.max(dot(d, d).sqrt().hi);
        }
    }
    (spans > 0 && upper.is_finite()).then_some(SelfGap { upper, spans })
}

#[derive(Clone, Copy)]
enum Shape {
    Plane,
    Cylinder(f64),
    /// `rho = r + k z`.
    Cone(f64, f64),
    Sphere(f64),
    /// The major radius, then the minor.
    Torus(f64, f64),
}

struct Ctx {
    shape: Shape,
    o: [Ivl; 3],
    z: [Ivl; 3],
    zn: Ivl,
    /// `C(p, i) C(p, j) / C(2p, i + j)`, row `i`.
    weights: Vec<Vec<Ivl>>,
    /// Whether the curve has weights: its Bézier points are then homogeneous.
    rational: bool,
}

impl Ctx {
    /// The bound over one Bézier piece, halved while above `target` and `depth` allows.
    fn piece(&self, bez: &[[Ivl; 4]], target: f64, depth: u32) -> Option<f64> {
        let g = self.bound(bez)?;
        if g <= target || depth == 0 {
            return Some(g);
        }
        let (l, r) = halves(bez);
        let gl = self.piece(&l, target, depth - 1)?;
        let gr = self.piece(&r, target, depth - 1)?;
        Some(g.min(gl.max(gr)))
    }

    /// The gap at one homogeneous point `(w P, w)`, from the ideal shape, enclosed: `|z|`,
    /// `|rho - r|`, `|rho - (r + k z)|`, `||q| - r|`, or on a torus `|d - r|` with `d` the
    /// distance from the tube's centre circle. `None` where the weight is not positive.
    fn at(&self, b: [Ivl; 4]) -> Option<Ivl> {
        if !b[3].is_positive() {
            return None;
        }
        let q = sub([b[0] / b[3], b[1] / b[3], b[2] / b[3]], self.o);
        let h = dot(q, self.z) / self.zn;
        let rho = || (dot(q, q) - h * h).sqrt();
        let g = match self.shape {
            Shape::Plane => h,
            Shape::Cylinder(r) => rho() - Ivl::from(r),
            Shape::Cone(r, k) => rho() - (Ivl::from(r) + Ivl::from(k) * h),
            Shape::Sphere(r) => dot(q, q).sqrt() - Ivl::from(r),
            Shape::Torus(major, minor) => {
                let off = rho() - Ivl::from(major);
                (off * off + h * h).sqrt() - Ivl::from(minor)
            }
        };
        let g = Ivl::new(g.mig(), g.mag());
        g.is_finite().then_some(g)
    }

    /// The Bernstein bound of the gap over a Bézier piece.
    fn bound(&self, bez: &[[Ivl; 4]]) -> Option<f64> {
        let q: Vec<[Ivl; 3]> = bez
            .iter()
            .map(|b| sub([b[0], b[1], b[2]], self.o))
            .collect();
        // The coordinate along the axis or normal, per Bézier point.
        let h: Vec<Ivl> = q.iter().map(|x| dot(*x, self.z) / self.zn).collect();
        let g = match self.shape {
            _ if self.rational => return self.homogeneous_bound(bez),
            Shape::Cone(..) | Shape::Sphere(_) | Shape::Torus(..) => {
                return self.homogeneous_bound(bez);
            }
            Shape::Plane => h.iter().map(|x| x.mag()).fold(0.0, f64::max),
            Shape::Cylinder(r) => {
                // rho² = |q|² - h², a degree-2p polynomial: its Bernstein coefficients are the
                // weighted sums of the pairwise products.
                // `C(p, i) C(p, j) / C(2p, i + j)` times the product, summed by `i + j`.
                let mut c = vec![Ivl::from(0.0); 2 * q.len() - 1];
                for (i, ((qi, hi), row)) in q.iter().zip(&h).zip(&self.weights).enumerate() {
                    for (j, ((qj, hj), w)) in q.iter().zip(&h).zip(row).enumerate() {
                        let slot = c.get_mut(i + j)?;
                        *slot = *slot + *w * (dot(*qi, *qj) - *hi * *hj);
                    }
                }
                let hull = c.iter().copied().reduce(Ivl::hull);
                let rho2 = hull?;
                if !rho2.is_positive() {
                    return None;
                }
                (rho2.sqrt() - Ivl::from(r)).mag()
            }
        };
        g.is_finite().then_some(g)
    }

    /// [`Ctx::bound`] from the homogeneous Bézier points `(w P, w)` (module docs): `|z̃| / w`
    /// on a plane; on the round shapes `|N| / w² / (d + R)` with `N = d̃² - R̃²` summed per
    /// coefficient, `d` the distance from the axis (a sphere's centre) and `R` the shape's
    /// radius there. `d` is bounded below by `sqrt(min R² + min N / w²)`.
    fn homogeneous_bound(&self, bez: &[[Ivl; 4]]) -> Option<f64> {
        let w: Vec<Ivl> = bez.iter().map(|b| b[3]).collect();
        let q: Vec<[Ivl; 3]> = bez
            .iter()
            .map(|b| sub([b[0], b[1], b[2]], self.o.map(|x| x * b[3])))
            .collect();
        let h: Vec<Ivl> = q.iter().map(|x| dot(*x, self.z) / self.zn).collect();
        // `R̃` per point, and whether the distance is from the axis.
        let (big, axial): (Vec<Ivl>, bool) = match self.shape {
            Shape::Plane => {
                let g = ratio_hull(&h, &w)?.mag();
                return g.is_finite().then_some(g);
            }
            Shape::Cylinder(r) => (w.iter().map(|w| Ivl::from(r) * *w).collect(), true),
            Shape::Sphere(r) => (w.iter().map(|w| Ivl::from(r) * *w).collect(), false),
            Shape::Cone(r, k) => (
                w.iter()
                    .zip(&h)
                    .map(|(w, h)| Ivl::from(r) * *w + Ivl::from(k) * *h)
                    .collect(),
                true,
            ),
            Shape::Torus(major, minor) => return torus_bound(&q, &h, &w, major, minor),
        };
        let mut n = vec![Ivl::from(0.0); 2 * q.len() - 1];
        let mut d = vec![Ivl::from(0.0); 2 * q.len() - 1];
        for (i, ((((qi, hi), wi), ri), row)) in q
            .iter()
            .zip(&h)
            .zip(&w)
            .zip(&big)
            .zip(&self.weights)
            .enumerate()
        {
            for (j, ((((qj, hj), wj), rj), c)) in
                q.iter().zip(&h).zip(&w).zip(&big).zip(row).enumerate()
            {
                let mut x = dot(*qi, *qj) - *ri * *rj;
                if axial {
                    x = x - *hi * *hj;
                }
                let slot = n.get_mut(i + j)?;
                *slot = *slot + *c * x;
                let slot = d.get_mut(i + j)?;
                *slot = *slot + *c * (*wi * *wj);
            }
        }
        // `d² - R²`, and `d + R` from below.
        let x = ratio_hull(&n, &d)?;
        let least = Ivl::from(ratio_hull(&big, &w)?.lo);
        if !least.is_positive() {
            return None;
        }
        let d2 = least * least + Ivl::from(x.lo);
        let sum = least + Ivl::from(d2.lo.max(0.0)).sqrt();
        let g = (Ivl::from(x.mag()) / sum).hi;
        g.is_finite().then_some(g)
    }
}

/// [`Ctx::bound`] on a torus, from the homogeneous offsets `q` from its centre, their heights
/// `h` and the weights `w`. With `A = |q|² + R² - r²` and `d` the distance from the tube's
/// centre circle, `F = A² - 4 R² rho²` is `(d² - r²)(A + 2 R rho)`: a polynomial of degree
/// `4p` over `w⁴` with no root taken, so it cancels where the curve lies on the torus. Then
/// `|d - r| = |F| / (A + 2 R rho) / (d + r)`, the two factors bounded below.
fn torus_bound(q: &[[Ivl; 3]], h: &[Ivl], w: &[Ivl], major: f64, minor: f64) -> Option<f64> {
    let (major, minor) = (Ivl::from(major), Ivl::from(minor));
    let w = Scaled::of(w)?;
    let h = Scaled::of(h)?;
    let w2 = w.times(&w)?;
    // `|q|²`, then `rho²` and `A`.
    let square = |k: usize| {
        let x: Option<Vec<Ivl>> = q.iter().map(|q| q.get(k).copied()).collect();
        let x = Scaled::of(&x?)?;
        x.times(&x)
    };
    let mut a = square(0)?;
    a.add_times(&square(1)?, Ivl::from(1.0))?;
    a.add_times(&square(2)?, Ivl::from(1.0))?;
    let mut rho2 = a;
    rho2.add_times(&h.times(&h)?, Ivl::from(-1.0))?;
    a.add_times(&w2, (major - minor) * (major + minor))?;
    let mut f = a.times(&a)?;
    f.add_times(&rho2.times(&w2)?, Ivl::from(-4.0) * major * major)?;
    // The scaled forms' ratio is the Bernstein forms': the binomial cancels.
    let f = ratio_hull(f.coeffs(), w2.times(&w2)?.coeffs())?;
    let rho = Ivl::from(ratio_hull(rho2.coeffs(), w2.coeffs())?.lo.max(0.0)).sqrt();
    let far = Ivl::from(ratio_hull(a.coeffs(), w2.coeffs())?.lo) + Ivl::from(2.0) * major * rho;
    if !far.is_positive() {
        return None;
    }
    // `|d² - r²|` from above, so `d + r` from below.
    let x = Ivl::from(f.mag()) / far;
    let d2 = minor * minor - x;
    let sum = minor + Ivl::from(d2.lo.max(0.0)).sqrt();
    let g = (x / sum).hi;
    g.is_finite().then_some(g)
}

/// `sum B_k a_k / sum B_k d_k` over a span, Bernstein `B_k` and every `d_k` positive: it lies
/// in the hull of the ratios `a_k / d_k` (a weighted mean of them), which is tighter than the
/// hull of `a` over the hull of `d`. `None` where a `d_k` is not positive.
fn ratio_hull(a: &[Ivl], d: &[Ivl]) -> Option<Ivl> {
    a.iter()
        .zip(d)
        .map(|(a, d)| d.is_positive().then(|| *a / *d))
        .reduce(|x, y| Some(x?.hull(y?)))?
}

/// `C(p, i) C(p, j) / C(2p, i + j)` for `i, j <= p`, enclosed.
fn weights(p: usize) -> Vec<Vec<Ivl>> {
    let binom = |n: usize, k: usize| -> f64 {
        // Exact in f64 for the small degrees B-spline curves have.
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    (0..=p)
        .map(|i| {
            (0..=p)
                .map(|j| Ivl::from(binom(p, i) * binom(p, j)) / Ivl::from(binom(2 * p, i + j)))
                .collect()
        })
        .collect()
}

/// The Bézier points of span `k` (`knots[k] < knots[k + 1]`) of a degree-`p` B-spline over
/// `[a, b]` inside it, as blossoms `B(a^(p-j) b^j)`, enclosed; the points are homogeneous,
/// `(w P, w)`.
fn bezier(
    knots: &[f64],
    pts: &[[f64; 4]],
    p: usize,
    k: usize,
    (a, b): (f64, f64),
) -> Option<Vec<[Ivl; 4]>> {
    let first = k.checked_sub(p)?;
    let local = pts.get(first..=k)?;
    let mut out = Vec::with_capacity(p + 1);
    let mut d: Vec<[Ivl; 4]> = Vec::with_capacity(p + 1);
    for j in 0..=p {
        d.clear();
        d.extend(local.iter().map(|x| x.map(Ivl::from)));
        for r in 1..=p {
            let t = Ivl::from(if r <= p - j { a } else { b });
            for i in (first + r..=k).rev() {
                let (ui, uj) = (*knots.get(i)?, *knots.get(i + p + 1 - r)?);
                if uj <= ui {
                    return None;
                }
                let al = (t - Ivl::from(ui)) / (Ivl::from(uj) - Ivl::from(ui));
                let one = Ivl::from(1.0) - al;
                let x = *d.get(i - first - 1)?;
                let y = d.get_mut(i - first)?;
                *y = [
                    one * x[0] + al * y[0],
                    one * x[1] + al * y[1],
                    one * x[2] + al * y[2],
                    one * x[3] + al * y[3],
                ];
            }
        }
        out.push(*d.get(p)?);
    }
    Some(out)
}

/// A Bézier piece halved at its middle (de Casteljau), enclosed.
fn halves(bez: &[[Ivl; 4]]) -> (Vec<[Ivl; 4]>, Vec<[Ivl; 4]>) {
    let half = Ivl::from(0.5);
    let mut row = bez.to_vec();
    let mut left = Vec::with_capacity(bez.len());
    let mut right = Vec::with_capacity(bez.len());
    while let (Some(first), Some(last)) = (row.first(), row.last()) {
        left.push(*first);
        right.push(*last);
        row = row
            .windows(2)
            .filter_map(|w| match w {
                [x, y] => {
                    Some([x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3]].map(|v| half * v))
                }
                _ => None,
            })
            .collect();
    }
    right.reverse();
    (left, right)
}

fn sub(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A curve can move with its cylinder while its pcurve stays in the original
/// chart. Write `A = B_new B_old^-1`, with each B the frame's signed columns.
/// At any common parameter (u,v) the two cylinders have the same local
/// coordinates, including the same angular period. Thus their points relative
/// to their origins are related by A. Bound the new gap by the old chart
/// gap times ||A||, plus the error of this map on the two space curves.
/// No incidence or rigid motion is inferred from sampled points.
pub(super) fn placed_cylinder(
    surface: &Surface,
    pc: &Curve2,
    edge: &Curve,
    range: (f64, f64),
    spans: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    let (Surface::Cylinder(c), Curve2::OnChart(on), Curve::Nurbs(to)) = (surface, pc, edge) else {
        return None;
    };
    let old = on.chart();
    let ChartKind::Cylinder { radius } = old.kind() else {
        return None;
    };
    let Curve::Nurbs(from) = on.curve() else {
        return None;
    };
    if on.shift() != ParamShift::NONE
        || c.radius() != radius
        || (c.frame() == old.frame() && c.sense() == old.sense())
        || from.degree() != to.degree()
        || from.points().len() != to.points().len()
    {
        return None;
    }
    stop.check().ok()?;
    // Allow one unit per control for the comparison, plus one per
    // span for the original chart proof. A failed scan still pays.
    let controls = u64::try_from(from.points().len()).ok()?;
    if controls.checked_add(spans)? > budget.remaining() {
        return None;
    }
    budget.charge(controls).ok()?;
    if from.knots() != to.knots() || from.weights() != to.weights() {
        return None;
    }
    let columns = |f: &Frame, sign: f64| {
        [f.x().as_vec(), f.y().as_vec(), f.z().as_vec() * sign].map(|v| v.map(Ivl::from))
    };
    let [u, v, w] = columns(old.frame(), old.sense().sign());
    let [a, b, d] = [v.cross(w), w.cross(u), u.cross(v)];
    let det = u.dot(a);
    if !det.is_finite() || (det.lo <= 0. && det.hi >= 0.) {
        return None;
    }
    let [x, y, z] = columns(c.frame(), c.sense().sign());
    let apply = |r: Vec3<Ivl>| (x * a.dot(r) + y * b.dot(r) + z * d.dot(r)) * (Ivl::from(1.) / det);
    // ||A||^2 is at most the maximum absolute row sum of A^T A.
    let basis = [Vec3::X, Vec3::Y, Vec3::Z].map(|v| apply(v.map(Ivl::from)));
    let mut norm = 0f64;
    for a in basis {
        let mut row = Ivl::from(0.);
        for b in basis {
            let g = a.dot(b);
            if !g.is_finite() {
                return None;
            }
            row = row + Ivl::from(g.lo.abs().max(g.hi.abs()));
        }
        norm = norm.max(row.sqrt().hi);
    }
    let origin = |f: &Frame| (f.origin() - Point3::ORIGIN).map(Ivl::from);
    let (p, q) = (origin(old.frame()), origin(c.frame()));
    // Equal knots, degree and positive weights make the residual a
    // convex combination of control residuals. Use the actual stored
    // homogeneous coordinates for rational curves.
    let a = from.weighted_points().unwrap_or_else(|| from.points());
    let b = to.weighted_points().unwrap_or_else(|| to.points());
    let mut err = 0f64;
    for (i, (a, b)) in a.iter().zip(b).enumerate() {
        stop.check().ok()?;
        let wt = match from.weights() {
            Some(ws) => *ws.get(i)?,
            None => 1.,
        };
        if wt <= 0. {
            return None;
        }
        let read = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z).map(|d| Ivl::from(d) / Ivl::from(wt));
        let delta = (read(*b) - q - apply(read(*a) - p)).norm();
        if !delta.is_finite() {
            return None;
        }
        err = err.max(delta.hi);
    }
    let source = Surface::Cylinder(c.placed(*old.frame(), old.sense()));
    let own = OnOwnChart::of(&source, pc, on.curve(), range)?;
    // Use the original Bernstein pieces without refinement. An aim
    // tests only the final bracket, so a tighter and a wider aim pay
    // the same for this pass even on the way to the field search.
    let gap = bound_spans(&own, range, f64::INFINITY, || {
        stop.check().ok()?;
        budget.charge(1).ok()
    })?;
    stop.check().ok()?;
    let upper = (Ivl::from(norm) * Ivl::from(gap.upper) + Ivl::from(err)).hi;
    upper.is_finite().then_some(upper)
}
