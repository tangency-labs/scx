// Written for solidcorex. Apache-2.0.
//! Cubic pcurves on cylinders and spheres. The edge can be a cubic on
//! the same stations or a rational quartic with knots of its own.
//! Bounding each separately loses their common motion. Keep one parameter
//! through the rational chart and subtract before taking ranges.
use super::{
    Aim,
    chart::SelfGap,
    compose::{one_span, span_piece},
};
use crate::{Cylinder, Surface};
use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    interval::{Ivl, norm3_upper},
    taylor_model::TmN,
    vector2d::Point2,
};
use scx_nurbs::{Approach, NurbsCurve};

type Model = TmN<6>;

// At an arc boundary enclose both continuations, each over the
// entire interval. The selected chart at any t is one of them.
fn representatives(arcs: Arcs, range: Ivl) -> Option<Vec<f64>> {
    // Restrict the shortcut to nearby parameter turns, where the arc
    // index and both adjacent break indices are exactly representable.
    if !range.is_finite() || range.mag() > arcs.length() * 1024. {
        return None;
    }
    let mut near = arcs.breaks(range.lo, range.hi)?;
    if near.len() > 1 {
        return None;
    }
    near.insert(0, range.lo);
    near.push(range.hi);
    near.dedup_by_key(|t| arcs.piece(*t, Approach::Above));
    Some(near)
}

fn bound(s: &Cylinder, pts: &[[Ivl; 5]], target: f64, depth: u32) -> Option<f64> {
    let &[a, b, c, d] = pts else { return None };
    let coord = |k: usize| {
        Some(Model::from_cubic_bernstein([
            *a.get(k)?,
            *b.get(k)?,
            *c.get(k)?,
            *d.get(k)?,
        ]))
    };
    let [u, v, x, y, z] = [coord(0)?, coord(1)?, coord(2)?, coord(3)?, coord(4)?];
    let mut upper = 0_f64;
    for at in representatives(s.arcs(), u.range())? {
        let p = s.eval(u, v, Point2::new(at, 0.));
        let diff = [p.x - x, p.y - y, p.z - z].map(|a| a.range());
        if !diff.iter().all(|d| d.is_finite()) {
            return None;
        }
        let g = norm3_upper(diff.map(Ivl::mag));
        if !g.is_finite() {
            return None;
        }
        upper = upper.max(g);
    }
    if upper <= target {
        return Some(upper);
    }
    if depth == 0 {
        return None;
    }
    // De Casteljau on all five coordinates, so both halves
    // retain the same parameter in the chart and in space.
    let avg = |mut x: [Ivl; 5], y: [Ivl; 5]| {
        for (a, b) in x.iter_mut().zip(y) {
            *a = (*a + b) * Ivl::from(0.5);
        }
        x
    };
    let (l, m, r) = (avg(a, b), avg(b, c), avg(c, d));
    let (i, j) = (avg(l, m), avg(m, r));
    let h = avg(i, j);
    Some(bound(s, &[a, l, i, h], target, depth - 1)?.max(bound(
        s,
        &[h, j, r, d],
        target,
        depth - 1,
    )?))
}

/// The bound over `[lo, hi]`, where every span's is at or under `target`; else `None`.
// perf: a pass that ends in `None` is not charged. It stops at the first piece that fails, so
// it takes at most 63 pieces for each of the edge's spans, all of them where the last piece or the
// width at the end fails. The stop is read before each span.
pub(super) fn gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    target: f64,
    stop: &Stop,
) -> Option<SelfGap> {
    let (Surface::Cylinder(s), Curve2::Nurbs(q), Curve::Nurbs(c)) = (surface, pcurve, curve) else {
        return None;
    };
    if c.degree() != 3
        || q.degree() != 3
        || c.weights().is_some()
        || q.weights().is_some()
        || c.knots() != q.knots()
        || lo < c.domain().min()
        || hi > c.domain().max()
        || lo >= hi
    {
        return None;
    }
    let mut upper = 0_f64;
    let mut spans = 0;
    let knots = c.knots();
    for (k, w) in knots.windows(2).enumerate().take(c.points().len()).skip(3) {
        let &[a, b] = w else {
            return None;
        };
        if a >= b || b <= lo || a >= hi {
            continue;
        }
        if stop.is_set() {
            return None;
        }
        let pts = span_piece(
            knots,
            3,
            k,
            |i| {
                let &[u, v] = q.points().get(i)?;
                let &[x, y, z] = c.points().get(i)?;
                Some([u, v, x, y, z])
            },
            (Ivl::from(a.max(lo)), Ivl::from(b.min(hi))),
        )?;
        upper = upper.max(bound(s, &pts, target, 5)?);
        spans += 1;
    }
    (spans > 0).then_some(SelfGap { upper, spans })
}

/// A nodal section is a rational quartic. Its cubic pcurve usually has
/// many more knots. Search their common pieces in the edge parameter.
pub(super) struct Quartic<'a> {
    field: &'a super::PcurveField<'a>,
    q: &'a NurbsCurve<2>,
    c: &'a NurbsCurve<3>,
    /// A piece bounded at or under this needs no tighter bound.
    enough: f64,
}

impl<'a> Quartic<'a> {
    pub(super) fn new(field: &'a super::PcurveField<'a>, aim: Aim) -> Option<Self> {
        let (Surface::Cylinder(_) | Surface::Sphere(_), Curve2::Nurbs(q), Curve::Nurbs(c)) =
            (field.surface, field.pcurve, field.curve)
        else {
            return None;
        };
        (q.degree() == 3 && !q.is_rational() && c.degree() == 4 && c.is_rational()).then_some(
            Self {
                field,
                q,
                c,
                enough: match aim {
                    Aim::Against(a) => a,
                    Aim::Decide { .. } | Aim::Width(_) | Aim::Bound { .. } => f64::NEG_INFINITY,
                },
            },
        )
    }

    pub(super) fn cuts(&self, lo: f64, hi: f64) -> Vec<f64> {
        // A fit asks about one span at a time. Avoid copying and scanning
        // all the other knots on each call.
        let mut breaks = Vec::new();
        for knots in [self.q.knots(), self.c.knots()] {
            let from = knots.partition_point(|&k| k <= lo);
            let to = knots.partition_point(|&k| k < hi);
            if let Some(inside) = knots.get(from..to) {
                breaks.extend_from_slice(inside);
            }
        }
        super::cuts_in(lo, hi, &breaks, |_, _| 1)
    }

    // Write C = X/W using the stored numerators. Enclose W S(q) - X
    // before dividing by the positive weight hull. Both blossoms use
    // [a,b], so their Taylor variable is the same even on unequal spans.
    fn upper(&self, a: f64, b: f64) -> Option<f64> {
        let (q, c) = (self.q, self.c);
        let ab = (Ivl::from(a), Ivl::from(b));
        let j = one_span(q.knots(), 3, a, b)?;
        let uv = span_piece(q.knots(), 3, j, |i| q.points().get(i).copied(), ab)?;
        let uv: [[Ivl; 2]; 4] = uv.try_into().ok()?;
        let u = Model::from_cubic_bernstein(uv.map(|[u, _]| u));
        let v = Model::from_cubic_bernstein(uv.map(|[_, v]| v));
        let k = one_span(c.knots(), 4, a, b)?;
        let (h, weights) = (c.weighted_points()?, c.weights()?);
        let xyzw = span_piece(
            c.knots(),
            4,
            k,
            |i| {
                let &[x, y, z] = h.get(i)?;
                Some([x, y, z, *weights.get(i)?])
            },
            ab,
        )?;
        let xyzw: [[Ivl; 4]; 5] = xyzw.try_into().ok()?;
        let weight = xyzw.map(|[_, _, _, w]| w);
        let w = weight.into_iter().reduce(Ivl::hull)?;
        if !w.is_finite() || w.lo <= 0. {
            return None;
        }
        // One de Casteljau step on two cubics, s = (1+t)/2.
        let quartic = |[a, b, c, d, e]: [Ivl; 5]| {
            let s = Model::from_points(&[0.5, 0.5]);
            let left = Model::from_cubic_bernstein([a, b, c, d]);
            left + s * (Model::from_cubic_bernstein([b, c, d, e]) - left)
        };
        let [x, y, z, weight] = [
            xyzw.map(|[x, ..]| x),
            xyzw.map(|[_, y, ..]| y),
            xyzw.map(|[_, _, z, _]| z),
            weight,
        ]
        .map(quartic);
        let us = representatives(self.field.arcs.0?, u.range())?;
        let vs = match self.field.arcs.1 {
            Some(arcs) => representatives(arcs, v.range())?,
            None => vec![0.],
        };
        let mut upper = 0_f64;
        for at in us {
            for &other in &vs {
                let near = Point2::new(at, other);
                let p = match self.field.surface {
                    Surface::Cylinder(s) => s.eval(u, v, near),
                    Surface::Sphere(s) => s.eval(u, v, near),
                    _ => return None,
                };
                let gap =
                    [weight * p.x - x, weight * p.y - y, weight * p.z - z].map(|r| r.range() / w);
                if !gap.iter().all(|d| d.is_finite()) {
                    return None;
                }
                upper = upper.max(norm3_upper(gap.map(Ivl::mag)));
            }
        }
        upper.is_finite().then_some(upper)
    }
}

impl super::Field for Quartic<'_> {
    type Mark = Ivl;

    fn at(
        &self,
        t: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(super::Bracket, Ivl), super::Short> {
        self.field.at(t, budget, stop)
    }

    fn over(
        &self,
        a: (f64, Ivl),
        b: (f64, Ivl),
        _: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, super::Short> {
        stop.check().map_err(|_| super::Short::Stopped)?;
        // The chord bound can still be tighter near rounding. Both
        // bounds have fixed work per piece, with the same charged ends.
        // perf: the chord bound costs about as much again, so a piece already
        // within the allowance goes without it.
        let upper = self.upper(a.0, b.0).unwrap_or(f64::INFINITY);
        if upper <= self.enough {
            return Ok(upper);
        }
        Ok(upper.min(self.field.piece(a, b)))
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::TAU;
    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::ring::Ring;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_testkit::dd::Dd;

    use super::*;

    /// A double-double in the cylinder's own formula: the reference at about 104 bits.
    #[derive(Clone, Copy)]
    struct Wide(Dd);

    macro_rules! wide {
        ($($op:ident $f:ident),*) => {$(
            impl core::ops::$op for Wide {
                type Output = Self;
                fn $f(self, o: Self) -> Self {
                    Self(core::ops::$op::$f(self.0, o.0))
                }
            }
        )*};
    }
    wide!(Add add, Sub sub, Mul mul, Div div);

    impl Ring for Wide {
        fn lift(d: f64) -> Self {
            Self(Dd::new(d))
        }
    }

    /// Numbers in `[0, 1)`, the same on every run.
    fn rng(mut s: u64) -> impl FnMut() -> f64 {
        move || {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let x = s ^ (s >> 31);
            (x >> 11) as f64 / (1_u64 << 53) as f64
        }
    }

    /// The value on span `k` of a cubic at `t`.
    fn value<const K: usize>(knots: &[f64], pts: &[[f64; K]], k: usize, t: Dd) -> [Dd; K] {
        value_of(3, knots, pts, k, t)
    }

    /// The value on span `k` of a curve of degree `p` at `t`, by de Boor's algorithm.
    fn value_of<const K: usize>(
        p: usize,
        knots: &[f64],
        pts: &[[f64; K]],
        k: usize,
        t: Dd,
    ) -> [Dd; K] {
        let mut d: Vec<[Dd; K]> = pts[k - p..=k].iter().map(|x| x.map(Dd::new)).collect();
        for r in 1..=p {
            for i in (r..=p).rev() {
                let (u0, u1) = (knots[k - p + i], knots[k + i + 1 - r]);
                let al = (t - Dd::new(u0)) / Dd::diff(u1, u0);
                let be = Dd::new(1.0) - al;
                d[i] = std::array::from_fn(|c| be * d[i - 1][c] + al * d[i][c]);
            }
        }
        d[p]
    }

    /// The gap at `t` of span `k`, on the arc `u` is on there.
    fn gap_at(s: &Cylinder, q: &NurbsCurve<2>, c: &NurbsCurve<3>, k: usize, t: Dd) -> Dd {
        let [u, v] = value(q.knots(), q.points(), k, t);
        let [x, y, z] = value(c.knots(), c.points(), k, t);
        let p = s.eval(Wide(u), Wide(v), Point2::new(u.hi, 0.0));
        let d = [p.x.0 - x, p.y.0 - y, p.z.0 - z];
        // scaled by a power of two, so that no square runs out of range
        let m = d.iter().fold(0.0_f64, |m, x| m.max(x.hi.abs()));
        if m == 0.0 {
            return Dd::new(0.0);
        }
        let e = scx_testkit::dd::exponent(m);
        let d = d.map(|x| x.scale(-e));
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().scale(e)
    }

    /// The largest gap found over `[a, b]` of span `k`: an even walk, then twice finer about
    /// its worst place.
    fn dense(
        s: &Cylinder,
        q: &NurbsCurve<2>,
        c: &NurbsCurve<3>,
        k: usize,
        (a, b): (f64, f64),
        n: u32,
    ) -> Dd {
        let (mut lo, mut hi, mut worst) = (Dd::new(a), Dd::new(b), Dd::new(0.0));
        for _ in 0..3 {
            let (step, mut at) = ((hi - lo) / f64::from(n), lo);
            for i in 0..=n {
                let t = if i == n { hi } else { lo + step * f64::from(i) };
                let g = gap_at(s, q, c, k, t);
                if (g - worst).hi > 0.0 {
                    (worst, at) = (g, t);
                }
            }
            let (l, h) = (at - step, at + step);
            if (l - lo).hi > 0.0 {
                lo = l;
            }
            if (hi - h).hi > 0.0 {
                hi = h;
            }
        }
        worst
    }

    /// One random case: radii 1e-3 to 1e6, frames to 1e9 from the origin, knots of any
    /// multiplicity, up to 500 turns from the first arc, on and beside a break, errors from none to
    /// the size of the span.
    fn case(r: &mut impl FnMut() -> f64) -> (Cylinder, NurbsCurve<2>, NurbsCurve<3>) {
        let mut pick = |n: f64| (r() * n) as usize;
        let (far, turn, place, spread) = (pick(4.0), pick(6.0), pick(5.0), pick(6.0));
        let noise = pick(8.0);
        let mut sym = || 2.0 * r() - 1.0;
        let radius = scx_num::fmath::powf(10.0, 1.5 + 4.5 * sym());
        let away = [0.0, 1e3, 1e6, 1e9][far];
        let frame = Frame::new(
            Point3::new(away * sym(), away * sym(), away * sym()),
            Vec3::new(sym(), sym(), 1.1),
            Vec3::new(1.1, sym(), 0.0),
        )
        .unwrap();
        let sense = if sym() < 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let s = Cylinder::new(frame, Length::from_mm(radius), sense).unwrap();
        let quarter = s.arcs().span();
        let start = 1e3 * sym() * f64::from(far != 0);
        let mut knots = vec![start; 4];
        let mut at = start;
        for _ in 0..3 {
            at += scx_num::fmath::powf(10.0, 3.0 * sym() - 2.0) + 1e-9;
            // one to three copies, the most a knot inside may have
            for _ in 0..=(1.5 * (sym() + 1.0)) as usize {
                knots.push(at);
            }
        }
        at += 0.1 + 0.05 * sym();
        knots.extend([at; 4]);
        let n = knots.len() - 4;
        let k = KnotVector::new(3, knots).unwrap();
        let arc = [0.0, 1.0, -7.0, 4.0, 2000.0, -1999.0][turn];
        let size = quarter * [1e-7, 1e-4, 1e-2, 0.1, 0.4, 0.9][spread];
        let mid = arc * quarter
            + match place {
                0 => 0.0,
                1 => size * sym(),
                2 => quarter * f64::EPSILON * 1e3 * sym(),
                _ => quarter * sym(),
            };
        let uv: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let x = 2.0 * i as f64 / (n - 1) as f64 - 1.0;
                [
                    mid + size * (x + 0.1 * sym()),
                    size * (x * 0.7 + 0.1 * sym()),
                ]
            })
            .collect();
        let err = size * [0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.1, 1.0][noise];
        let xyz = uv
            .iter()
            .map(|&[u, v]| {
                let p = s.point(Point2::new(u, v)).to_array();
                p.map(|x| x + err * sym())
            })
            .collect();
        (
            s,
            NurbsCurve::new(k.clone(), uv, None).unwrap(),
            NurbsCurve::new(k, xyz, None).unwrap(),
        )
    }

    /// The bound is never under the gap measured at about 104 bits, on whole spans and parts of
    /// them, however hard the aim presses.
    fn never_below(cases: u32, n: u32, seed: u64) {
        let mut r = rng(seed);
        let (mut told, mut breaks) = (0_u32, 0_u32);
        for i in 0..cases {
            let (s, q, c) = case(&mut r);
            let spans: Vec<usize> = (3..c.points().len())
                .filter(|&k| c.knots()[k] < c.knots()[k + 1])
                .collect();
            let k = spans[(r() * spans.len() as f64) as usize];
            let (a, b) = (c.knots()[k], c.knots()[k + 1]);
            let (a, b) = if r() < 0.5 {
                (a, b)
            } else {
                let (x, y) = (r(), r());
                (a + (b - a) * x.min(y), (a + (b - a) * x.max(y)).min(b))
            };
            if a >= b {
                continue;
            }
            let true_gap = dense(&s, &q, &c, k, (a, b), n);
            let (us, ue) = (
                value(q.knots(), q.points(), k, Dd::new(a)),
                value(q.knots(), q.points(), k, Dd::new(b)),
            );
            let piece = |u: Dd| s.arcs().piece(u.hi, Approach::Above);
            breaks += u32::from(piece(us[0]) != piece(ue[0]));
            let (sf, qf, cf) = (
                Surface::Cylinder(s),
                Curve2::Nurbs(Arc::new(q)),
                Curve::Nurbs(Arc::new(c)),
            );
            for by in [f64::INFINITY, 100.0, 2.0, 1.01, 1.000_001] {
                let target = true_gap.hi * by;
                let got = gap(&sf, &qf, &cf, (a, b), target, &Stop::new());
                let Some(got) = got else { continue };
                told += 1;
                assert_eq!(got.spans, 1, "case {i}");
                assert!(got.upper <= target, "case {i}: {} {target}", got.upper);
                let over = Dd::new(got.upper) - true_gap;
                assert!(
                    over.hi >= 0.0,
                    "case {i}, {by}: {} under {:?}",
                    got.upper,
                    true_gap
                );
            }
        }
        assert!(told > 2 * cases, "{told}");
        assert!(breaks > cases / 50, "{breaks}");
    }

    #[test]
    fn the_bound_is_never_under_the_measured_gap() {
        never_below(1_500, 16, 7);
    }

    /// A short equatorial arc, drawn as a line in each chart. In the
    /// first quarter turn, tau ranges from -d to d about pi/4. Elevate
    /// 1, tau and tau^2 to degree four independently of the gap code.
    #[test]
    fn quartic_and_cubic_with_distinct_knots_need_only_their_common_cuts() {
        use crate::{Sphere, pcurve_edge_gap};
        use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
        use scx_num::extent1d::Extent1d;

        let radius = 100_000.;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = Length::from_mm(radius);
        let cylinder = Cylinder::new(frame, size, Sense::Forward).unwrap();
        let sphere = Sphere::new(frame, size, Sense::Forward).unwrap();
        let du = 1. / 4096.;
        let d = 8. * (SQRT_2 - 1.) * du;
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..=4 {
            let k = f64::from(i);
            let linear = (0.5 * k - 1.) * d;
            let square = (1. - k + k * (k - 1.) / 3.) * d * d;
            let w = 1. + square;
            let r = radius * FRAC_1_SQRT_2 / w;
            points.push([
                r * (1. - square - 2. * linear),
                r * (1. - square + 2. * linear),
                0.,
            ]);
            weights.push(w);
        }
        let knots = |degree| {
            let mut k = vec![0.; degree + 1];
            k.extend(vec![1.; degree + 1]);
            KnotVector::new(degree, k).unwrap()
        };
        let over = Extent1d::new(0., 1.).unwrap();
        for (surface, period, v) in [
            (Surface::Cylinder(cylinder), cylinder.arcs().length(), 0.),
            (Surface::Sphere(sphere), 1., 0.5),
        ] {
            let uv = (0..=3)
                .map(|i| [(0.125 + (2. * f64::from(i) / 3. - 1.) * du) * period, v])
                .collect();
            let q = NurbsCurve::new(knots(3), uv, None)
                .unwrap()
                .insert_knot(0.25, 1)
                .unwrap();
            let pc = Curve2::Nurbs(Arc::new(q));
            for bump in [0., 1e-3] {
                let mut pts = points.clone();
                pts[2][2] = bump;
                let c = NurbsCurve::new(knots(4), pts, Some(weights.clone()))
                    .unwrap()
                    .insert_knot(0.75, 2)
                    .unwrap();
                let curve = Curve::Nurbs(Arc::new(c));
                let gap = pcurve_edge_gap(
                    &surface,
                    &pc,
                    &curve,
                    &over,
                    Aim::Against(1e-5),
                    &mut Budget::new(4),
                    &Stop::new(),
                )
                .unwrap();
                // Both endpoints still agree when only the middle control moves.
                assert_eq!(gap.exceeds(1e-5), Some(bump > 0.), "{gap:?}");
                for i in 0..=128 {
                    let t = f64::from(i) / 128.;
                    let dist = (surface.point(pc.point(t)) - curve.point(t)).length();
                    assert!(dist <= gap.upper() + 32. * f64::EPSILON * radius);
                }
            }
        }
    }

    /// A cylinder or a sphere, a cubic pcurve about a break, a pole or the seam, and a rational
    /// quartic along its lift with knots of its own, some a rounding from the pcurve's.
    fn quartic_case(r: &mut impl FnMut() -> f64) -> (Surface, NurbsCurve<2>, NurbsCurve<4>) {
        use crate::Sphere;
        let mut pick = |n: f64| (r() * n) as usize;
        let (ball, far, place, spread) = (pick(2.0) == 0, pick(4.0), pick(6.0), pick(5.0));
        let (heavy, noise, beside) = (pick(4.0), pick(4.0), pick(4.0));
        let mut sym = || 2.0 * r() - 1.0;
        let radius = scx_num::fmath::powf(10.0, 1.5 + 3.5 * sym());
        let away = [0.0, 1e3, 1e6, 1e9][far];
        let frame = Frame::new(
            Point3::new(away * sym(), away * sym(), away * sym()),
            Vec3::new(sym(), sym(), 1.1),
            Vec3::new(1.1, sym(), 0.0),
        )
        .unwrap();
        let mm = Length::from_mm(radius);
        let (s, turn, tall) = if ball {
            let s = Sphere::new(frame, mm, Sense::Forward).unwrap();
            (Surface::Sphere(s), 1.0, 1.0)
        } else {
            let s = Cylinder::new(frame, mm, Sense::Forward).unwrap();
            (Surface::Cylinder(s), s.arcs().length(), radius)
        };
        let size = [1e-6, 1e-4, 1e-3, 1e-2, 0.1][spread];
        // the seam, two breaks, one turn on, and both poles
        let u = [0.0, 0.25, -0.5, 1.0, 0.1, 0.8][place] + size * sym();
        let v = [1.0, 0.0, 1.0, 0.5, 1.0, 0.3][place] + size * sym();
        let inner = 0.5 + 0.4 * sym();
        let k = KnotVector::new(3, vec![0., 0., 0., 0., inner, 1., 1., 1., 1.]).unwrap();
        let uv = (0..5)
            .map(|i| {
                let x = 0.5 * f64::from(i) - 1.0;
                [
                    turn * (u + size * (x + 0.3 * sym())),
                    tall * (v + size * (0.6 * x + 0.3 * sym())),
                ]
            })
            .collect();
        let q = NurbsCurve::new(k, uv, None).unwrap();
        let own = [inner, inner.next_up(), inner - 1e-15, 0.5 + 0.4 * sym()][beside];
        let mut knots = vec![0.0; 5];
        knots.extend([own; 4]);
        knots.extend([1.0; 5]);
        let err = radius * size * [0.0, 1e-9, 1e-4, 1e-1][noise];
        let lg = [0.0, 0.01, 0.5, 3.0][heavy];
        let xyzw = (0..9)
            .map(|i| {
                let t = if i <= 4 {
                    own * f64::from(i) / 4.0
                } else {
                    own + (1.0 - own) * f64::from(i - 4) / 4.0
                };
                let at = Curve2::Nurbs(Arc::new(q.clone())).point(t.min(1.0));
                let w = scx_num::fmath::powf(10.0, lg * sym());
                let [x, y, z] = s.point(at).to_array().map(|x| w * (x + err * sym()));
                [x, y, z, w]
            })
            .collect();
        let c = NurbsCurve::new(KnotVector::new(4, knots).unwrap(), xyzw, None).unwrap();
        (s, q, c)
    }

    /// The quartic's bound alone, without the chord bound beside it, is never under the gap
    /// measured at about 104 bits: at the poles, the seam and the breaks, knots a rounding
    /// apart, uneven weights, parts of a piece, far from the origin.
    #[test]
    fn the_quartic_bound_is_never_under_the_measured_gap() {
        let mut r = rng(11);
        let (mut told, mut breaks, mut slivers) = (0_u32, 0_u32, 0_u32);
        for i in 0..1_500 {
            let (surface, q, h) = quartic_case(&mut r);
            let weights: Vec<f64> = h.points().iter().map(|p| p[3]).collect();
            let points = h.points().iter().map(|&[x, y, z, w]| [x / w, y / w, z / w]);
            let knots = KnotVector::new(4, h.knots().to_vec()).unwrap();
            let c = NurbsCurve::new(knots, points.collect(), Some(weights)).unwrap();
            let (pcurve, curve) = (
                Curve2::Nurbs(Arc::new(q.clone())),
                Curve::Nurbs(Arc::new(c.clone())),
            );
            let field = crate::gap::PcurveField {
                surface: &surface,
                pcurve: &pcurve,
                curve: &curve,
                arcs: crate::gap::arcs_of(&surface),
                lift: None,
            };
            let quartic = Quartic::new(&field, Aim::Against(0.0)).unwrap();
            let (lo, hi) = if r() < 0.5 {
                (0.0, 1.0)
            } else {
                let (x, y) = (r(), r());
                (x.min(y), x.max(y))
            };
            // the stored numerators and weights, which are the curve
            let stored: Vec<[f64; 4]> = c
                .weighted_points()
                .unwrap()
                .iter()
                .zip(c.weights().unwrap())
                .map(|(&[x, y, z], &w)| [x, y, z, w])
                .collect();
            for ab in quartic.cuts(lo, hi).windows(2) {
                let (a, b) = (ab[0], ab[1]);
                let Some(upper) = quartic.upper(a, b) else {
                    continue;
                };
                told += 1;
                slivers += u32::from(b - a < 1e-14);
                let j = one_span(q.knots(), 3, a, b).unwrap();
                let k = one_span(c.knots(), 4, a, b).unwrap();
                let mut arcs = Vec::new();
                for n in 0..=24 {
                    let t = Dd::new(a) + Dd::diff(b, a) * (f64::from(n) / 24.0);
                    let [u, v] = value(q.knots(), q.points(), j, t);
                    let [x, y, z, w] = value_of(4, c.knots(), &stored, k, t);
                    let near = Point2::new(u.hi, v.hi);
                    let p = match &surface {
                        Surface::Cylinder(s) => s.eval(Wide(u), Wide(v), near),
                        Surface::Sphere(s) => s.eval(Wide(u), Wide(v), near),
                        _ => unreachable!(),
                    };
                    arcs.push(field.arcs.0.unwrap().piece(u.hi, Approach::Above));
                    let d = [p.x.0 - x / w, p.y.0 - y / w, p.z.0 - z / w];
                    let gap = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                    let over = Dd::new(upper) - gap;
                    assert!(
                        over.hi >= 0.0,
                        "case {i}, [{a}, {b}] at {n}: {upper} under {gap:?}"
                    );
                }
                arcs.dedup();
                breaks += u32::from(arcs.len() > 1);
            }
        }
        assert!(told > 1_500, "{told}");
        assert!(breaks > 100, "{breaks}");
        assert!(slivers > 100, "{slivers}");
    }

    /// Sizes at the ends of the floating-point range give a bound that holds, or none.
    #[test]
    fn extreme_sizes_give_a_bound_that_holds_or_none() {
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let mut told = 0;
        for radius in [1e-9, 1e-3, 1.0, 1e30, 1e150, 1e300] {
            let Ok(s) = Cylinder::new(
                Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(radius),
                Sense::Forward,
            ) else {
                continue;
            };
            for du in [
                0.0,
                f64::from_bits(1),
                1e-320,
                1e-300,
                0.1 * radius,
                TAU * radius,
            ] {
                for shift in [0.0, f64::from_bits(1), 1e-310, 1e-160, 1e160, 1e308] {
                    let uv: Vec<_> = (0..4).map(|i| [du * f64::from(i), du]).collect();
                    let xyz: Vec<_> = uv
                        .iter()
                        .map(|&[u, v]| {
                            let mut p = s.point(Point2::new(u, v)).to_array();
                            p[1] += shift;
                            p
                        })
                        .collect();
                    let q = NurbsCurve::new(k.clone(), uv, None);
                    let c = NurbsCurve::new(k.clone(), xyz, None);
                    let (Ok(q), Ok(c)) = (q, c) else { continue };
                    let (pq, pc) = (Curve2::Nurbs(Arc::new(q)), Curve::Nurbs(Arc::new(c)));
                    let sf = Surface::Cylinder(s);
                    let ask = |target| gap(&sf, &pq, &pc, (0., 1.), target, &Stop::new());
                    assert!(ask(f64::NAN).is_none());
                    let Some(g) = ask(f64::INFINITY) else {
                        continue;
                    };
                    told += 1;
                    assert!(g.upper.is_finite());
                    for i in 0..=64 {
                        let t = f64::from(i) / 64.;
                        let d = sf.point(pq.point(t)) - pc.point(t);
                        // the measure's own rounding, in ulps of the numbers it subtracts
                        let size = pc
                            .point(t)
                            .to_array()
                            .iter()
                            .fold(radius, |m, x| m.max(x.abs()));
                        let slack = 32.0 * f64::EPSILON * size + 1e-320;
                        for x in [d.x, d.y, d.z] {
                            assert!(
                                x.abs() <= g.upper + slack,
                                "{radius} {du} {shift} {t}: {x} {}",
                                g.upper
                            );
                        }
                    }
                }
            }
        }
        assert!(told > 60, "{told}");
    }
}
