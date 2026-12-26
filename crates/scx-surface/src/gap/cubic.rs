// Written for solidcorex. Apache-2.0.
//! A 3D cubic and its cylindrical pcurve fitted on the same stations.
//! Bounding each separately loses their common motion. Keep one parameter
//! through the cylinder's rational chart and subtract before taking ranges.
use super::{chart::SelfGap, compose::span_piece};
use crate::{Cylinder, Surface};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::Stop,
    interval::{Ivl, norm3_upper},
    taylor_model::TmN,
    vector2d::Point2,
};

type Model = TmN<6>;

// Cubic Bernstein basis at (1+t)/2, in powers of t on [-1,1].
// These are interval coefficients. There is no truncation until
// the chart is evaluated, where Model encloses the remainder.
fn model([a, b, c, d]: [Ivl; 4]) -> Model {
    let three = Ivl::from(3.);
    let eighth = Ivl::from(0.125);
    Model::from_poly(
        &[
            (a + d + (b + c) * three) * eighth,
            (d - a + c - b) * three * eighth,
            (a - b + d - c) * three * eighth,
            (d - a + (b - c) * three) * eighth,
        ],
        Ivl::from(0.),
    )
}

// At an arc boundary enclose both continuations, each over the
// entire interval. The selected chart at any t is one of them.
fn bound(s: &Cylinder, pts: &[[Ivl; 5]], target: f64, depth: u32) -> Option<f64> {
    let &[a, b, c, d] = pts else { return None };
    let coord = |k: usize| Some(model([*a.get(k)?, *b.get(k)?, *c.get(k)?, *d.get(k)?]));
    let [u, v, x, y, z] = [coord(0)?, coord(1)?, coord(2)?, coord(3)?, coord(4)?];
    let range = u.range();
    let arcs = s.arcs();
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
    let mut upper = 0_f64;
    let mut previous = None;
    for at in near {
        let piece = arcs.piece(at, scx_nurbs::Approach::Above);
        if previous == Some(piece) {
            continue;
        }
        previous = Some(piece);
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

    /// The value on span `k` at `t`, by de Boor's algorithm.
    fn value<const K: usize>(knots: &[f64], pts: &[[f64; K]], k: usize, t: Dd) -> [Dd; K] {
        let mut d: Vec<[Dd; K]> = pts[k - 3..=k].iter().map(|p| p.map(Dd::new)).collect();
        for r in 1..=3 {
            for i in (r..=3).rev() {
                let (u0, u1) = (knots[k - 3 + i], knots[k + i + 1 - r]);
                let al = (t - Dd::new(u0)) / Dd::diff(u1, u0);
                let be = Dd::new(1.0) - al;
                d[i] = std::array::from_fn(|c| be * d[i - 1][c] + al * d[i][c]);
            }
        }
        d[3]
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
