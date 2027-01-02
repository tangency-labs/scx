// Written for solidcorex. Apache-2.0.

//! The crossings of two curves over a pair of ranges where they run nearly along each other
//! ([`Curve::pair_crossings`](crate::Curve::pair_crossings)): none, one, two, or a touch.
//!
//! Halving finds a crossing at a small angle only once the pair is so small that the tangents
//! no longer swing past each other, and a touch never: the length the two run together within
//! a tolerance `tol` is `2 √(2 r tol)` (`r` the radius of the gap), searched in pieces of `tol`.
//! Here the two are read as graphs over one line of the picture, `τ` the direction of the first
//! curve's tangent at the middle and `ν` square to it. Where both run one way along `τ` over
//! their ranges, each is a graph `y(x)`, with slope `σ = X′·ν / X′·τ` and bend
//! `κ = (X″·ν X′·τ − X′·ν X″·τ) / (X′·τ)³`, and they cross where `ψ = y_A − y_B` is nought.
//!
//! - `ψ′ = σ_A − σ_B` of one sign: the signs of `ψ` at the ends say whether there is one.
//! - `ψ″ = κ_A − κ_B` of one sign, at least `c` (the case of `≤ −c` is its mirror): `ψ` at a
//!   point `m` near its least. Below nought there, each side holds a crossing where `ψ` is above
//!   nought at that side's end, and only one. Otherwise `ψ(x) ≥ ψ(m) + ψ′(m)(x − m) + ½c(x − m)²`
//!   bounds how far from `m` a crossing can lie: nowhere, or in one place about `m`, a touch as
//!   far as the rounding tells, some `√(ε/c)` long.
//!
//! Every sign and bound is enclosed. A crossing is bracketed between two points where `ψ` is
//! proved of opposite signs. The point of one curve at the other's `x` is found in a bracket
//! ([`Graphs::inverse`]) and is off by no more than the gap along `τ` left there, which the
//! ranges of an answer are widened by.

use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::{PairZero, dot, extents, holds_zero, ivl3, meet, pt, sub, vc};
use crate::Curve;

/// The halvings of a bracket at most: a double has 53 bits, and the bracket starts at no more
/// than the range.
const HALVINGS: usize = 60;

/// Two curves as graphs over one line of the picture (module docs).
struct Graphs<'a> {
    curves: [&'a Curve; 2],
    ranges: [[f64; 2]; 2],
    tau: [Ivl; 3],
    nu: [Ivl; 3],
    /// `X′·τ` over each range: the first above nought, the second of one sign.
    run: [Ivl; 2],
    slope: [Ivl; 2],
    bend: [Ivl; 2],
    /// Whether `ψ` is read with its sign turned, so that it bends upwards.
    turned: bool,
}

/// A point of each curve at one `x`, as near as the floats place it.
#[derive(Clone, Copy)]
struct At {
    s: f64,
    t: f64,
}

/// Every crossing of `curves` seen along `view` over `ranges`: proved ones, or places one is
/// neither proved nor ruled out. `None` where the two are not graphs parting one way there.
pub(super) fn crossings(
    curves: [&Curve; 2],
    view: Vec3,
    ranges: [[f64; 2]; 2],
) -> Option<Vec<PairZero>> {
    let g = Graphs::new(curves, view, ranges)?;
    if g.apart_along() {
        return Some(Vec::new());
    }
    let [lo, hi] = g.span()?;
    let part = g.part(g.slope);
    let mut out = Vec::new();
    if !holds_zero(part) {
        let ends = [g.gap(lo), g.gap(hi)];
        match ends.map(sign) {
            [Some(p), Some(q)] if p == q => {}
            // `ψ` runs one way: below nought at one end only
            [Some(p), _] => out.push(g.between(if p { -1.0 } else { 1.0 }, lo, hi)?),
            [None, Some(q)] => out.push(g.between(if q { -1.0 } else { 1.0 }, hi, lo)?),
            // no longer than the rounding of `ψ`
            [None, None] => return None,
        }
        return Some(out);
    }
    let bend = g.part(g.bend);
    if bend.lo.is_nan() || bend.lo <= 0.0 {
        return None;
    }
    let m = g.least(lo, hi);
    let least = g.gap(m);
    if least.hi < 0.0 {
        for end in [lo, hi] {
            if g.gap(end).hi >= 0.0 {
                out.push(g.between(1.0, m, end)?);
            }
        }
        // two of them stand on either side of `m`, where `ψ` is below nought: two crossings,
        // though the ranges they are known within may meet there
        return Some(out);
    }
    // nowhere, or in one place about `m`
    let rate = g.rate(m);
    // no farther than both graphs run
    let up = beyond(least, rate, bend, g.along(m, hi));
    let down = beyond(least, rate.times_point(-1.0), bend, g.along(lo, m));
    if up.is_none() && down.is_none() {
        return Some(out);
    }
    let dx = Ivl::new(-down.unwrap_or(0.0), up.unwrap_or(0.0));
    let place = g.place(m, m, dx, false)?;
    // the bend is known better over the place alone, which holds every crossing: read there,
    // for as long as that at least halves it
    let own = place.within.map(|w| [w.min(), w.max()]);
    let shorter = own
        .iter()
        .zip(ranges)
        .all(|([a, b], [lo, hi])| a < b && 2.0 * (b - a) < hi - lo);
    if shorter && let Some(found) = crossings(curves, view, own) {
        return Some(found);
    }
    out.push(place);
    Some(out)
}

/// Whether two answers' ranges meet on both curves.
pub(super) fn overlap(a: &PairZero, b: &PairZero) -> bool {
    a.within
        .iter()
        .zip(&b.within)
        .all(|(p, q)| p.min() <= q.max() && q.min() <= p.max())
}

/// Which side of nought `x` is proved: `true` above.
fn sign(x: Ivl) -> Option<bool> {
    (!holds_zero(x)).then_some(x.lo > 0.0)
}

fn middle([a, b]: [f64; 2]) -> f64 {
    a + (b - a) / 2.0
}

/// How far a crossing can lie, no farther than `most`, on the side of a point where `ψ` is `value`
/// and grows at `rate`, bending by at least `bend`'s low end; `None` where none can.
fn beyond(value: Ivl, rate: Ivl, bend: Ivl, most: f64) -> Option<f64> {
    let (v, d, c) = (Ivl::from(value.lo), Ivl::from(rate.lo), Ivl::from(bend.lo));
    // `v + d h + ½ c h² ≤ 0` for some `h` from 0 to `most`
    if value.lo > 0.0 && rate.lo >= 0.0 {
        return None;
    }
    let under = d.square_ulp().sub_ulp(c.mul_ulp(v).times_point(2.0));
    if under.hi < 0.0 {
        return None;
    }
    let root = Ivl::from(under.sqrt_ulp().hi);
    if value.lo > 0.0 {
        // above nought, falling: not before the first root
        let first = v.times_point(2.0).div_ulp(root.sub_ulp(d));
        if first.lo > most {
            return None;
        }
    }
    let far = if rate.lo > 0.0 {
        v.times_point(-2.0).div_ulp(d.add_ulp(root))
    } else {
        root.sub_ulp(d).div_ulp(c)
    };
    Some(far.hi.max(0.0).min(most))
}

impl<'a> Graphs<'a> {
    fn new(curves: [&'a Curve; 2], view: Vec3, ranges: [[f64; 2]; 2]) -> Option<Self> {
        let n = view.normalized()?;
        let [a, b] = curves;
        let [ra, rb] = ranges;
        let along = a
            .jet_over::<Ivl, 1>(Ivl::from(middle(ra)), Approach::Above)
            .d[0];
        let along = Vec3::new(along.x.mid(), along.y.mid(), along.z.mid());
        let tau = n.cross(along).cross(*n).normalized()?;
        let nu = n.cross(*tau);
        let (tau, nu) = (ivl3(*tau), ivl3(nu));
        let ja = a.enclose_derivs_over::<2>(Ivl::new(ra[0], ra[1]));
        let jb = b.enclose_derivs_over::<2>(Ivl::new(rb[0], rb[1]));
        let run = [dot(vc(ja.d[0]), tau), dot(vc(jb.d[0]), tau)];
        if run[0].lo.is_nan() || run[0].lo <= 0.0 || holds_zero(run[1]) {
            return None;
        }
        let mut g = Self {
            curves,
            ranges,
            tau,
            nu,
            run,
            slope: [slope(&ja, tau, nu), slope(&jb, tau, nu)],
            bend: [bend(&ja, tau, nu), bend(&jb, tau, nu)],
            turned: false,
        };
        g.turned = g.part(g.bend).hi < 0.0;
        Some(g)
    }

    /// The first's less the second's, with `ψ`'s sign.
    fn part(&self, [a, b]: [Ivl; 2]) -> Ivl {
        let d = a.sub_ulp(b);
        if self.turned { d.times_point(-1.0) } else { d }
    }

    /// Whether one graph ends before the other begins, proved.
    fn apart_along(&self) -> bool {
        let [[s0, s1], [t0, t1]] = self.ranges;
        let (first, last) = if self.run[1].lo > 0.0 {
            (t0, t1)
        } else {
            (t1, t0)
        };
        self.apart(At { s: s0, t: last })[0].lo > 0.0
            || self.apart(At { s: s1, t: first })[0].hi < 0.0
    }

    /// How far along `τ` it is from `a` up to `b`, at most, by either curve's points.
    fn along(&self, a: At, b: At) -> f64 {
        let [p, q] = self.curves;
        let run = |c: &Curve, from: f64, to: f64| {
            let at = |u: f64| pt(c.jet_over::<Ivl, 0>(Ivl::from(u), Approach::Above).point);
            dot(sub(at(to), at(from)), self.tau).hi
        };
        run(p, a.s, b.s).max(run(q, a.t, b.t)).max(0.0)
    }

    /// Where both graphs run, its ends in the order of `x`; `None` where they do not share more
    /// than a point.
    fn span(&self) -> Option<[At; 2]> {
        let [[s0, s1], [t0, t1]] = self.ranges;
        let (first, last) = if self.run[1].lo > 0.0 {
            (t0, t1)
        } else {
            (t1, t0)
        };
        let lo = if self.off(s0, first) >= 0.0 {
            self.at_s(s0)
        } else {
            self.at_t(first)
        };
        let hi = if self.off(s1, last) <= 0.0 {
            self.at_s(s1)
        } else {
            self.at_t(last)
        };
        (lo.s < hi.s).then_some([lo, hi])
    }

    /// `x` of the first curve at `s` less that of the second at `t`, in floats.
    fn off(&self, s: f64, t: f64) -> f64 {
        self.apart(At { s, t })[0].mid()
    }

    /// The gap at `at`, along `τ` and along `ν`.
    fn apart(&self, at: At) -> [Ivl; 2] {
        let [a, b] = self.curves;
        let p = |c: &Curve, u: f64| pt(c.jet_over::<Ivl, 0>(Ivl::from(u), Approach::Above).point);
        let w = sub(p(a, at.s), p(b, at.t));
        [dot(w, self.tau), dot(w, self.nu)]
    }

    /// How fast curve `i` runs along `τ` at `u`, in floats.
    fn pace(&self, i: usize, u: f64) -> f64 {
        self.curves.get(i).map_or(f64::NAN, |c| {
            let d = c.jet_over::<Ivl, 1>(Ivl::from(u), Approach::Above).d[0];
            dot(vc(d), self.tau).mid()
        })
    }

    /// The second curve's point over the first's at `s`, the nearer end where it has none.
    fn at_s(&self, s: f64) -> At {
        let t = self.inverse(1, &|t| -self.off(s, t));
        At { s, t }
    }

    /// The first curve's point over the second's at `t`, the nearer end where it has none.
    fn at_t(&self, t: f64) -> At {
        let s = self.inverse(0, &|s| self.off(s, t));
        At { s, t }
    }

    /// Where curve `i`, which runs one way along `τ` over its range, is at the `x` that `off` is
    /// measured from: a bracket of the sign of `off`, closed by Newton's step while that stays
    /// inside it and at least halves, else halved. So it ends within the rounding of the
    /// place wherever it starts; Newton's alone may leap from end to end for ever.
    fn inverse(&self, i: usize, off: &dyn Fn(f64) -> f64) -> f64 {
        let (Some(&[lo, hi]), Some(run)) = (self.ranges.get(i), self.run.get(i)) else {
            return f64::NAN;
        };
        let way = if run.lo > 0.0 { 1.0 } else { -1.0 };
        let (mut a, mut b) = (lo, hi);
        // whether the place is known not to lie past either end
        let mut inside = [false; 2];
        let mut last = hi - lo;
        let mut u = middle([lo, hi]);
        for _ in 0..2 * HALVINGS {
            let v = way * off(u);
            if v == 0.0 {
                break;
            }
            if v < 0.0 {
                a = u;
            } else {
                b = u;
            }
            let newton = u - v / (way * self.pace(i, u));
            let step = (newton - u).abs();
            if step <= f64::EPSILON * u.abs().max(hi - lo) {
                break;
            }
            let [low, high] = &mut inside;
            if newton <= lo && a == lo && !*low {
                if way * off(lo) >= 0.0 {
                    return lo;
                }
                *low = true;
            }
            if newton >= hi && b == hi && !*high {
                if way * off(hi) <= 0.0 {
                    return hi;
                }
                *high = true;
            }
            let next = if a < newton && newton < b && step <= 0.5 * last {
                newton
            } else {
                middle([a, b])
            };
            if next == a || next == b {
                break;
            }
            last = (next - u).abs();
            u = next;
        }
        u
    }

    /// `ψ` over the `x` of both points: they are one but for the rounding, and each graph is
    /// carried from its own point to the other's by its slope.
    fn gap(&self, at: At) -> Ivl {
        let [along, across] = self.apart(at);
        let [sa, sb] = self.slope;
        let v = across
            .sub_ulp(along.mul_ulp(sb))
            .hull(across.sub_ulp(along.mul_ulp(sa)));
        if self.turned { v.times_point(-1.0) } else { v }
    }

    /// `ψ′` at the first curve's point of `at`.
    fn rate(&self, at: At) -> Ivl {
        let [along, _] = self.apart(at);
        let of = |i: usize, u: f64| -> Option<Ivl> {
            let j = self
                .curves
                .get(i)?
                .jet_over::<Ivl, 1>(Ivl::from(u), Approach::Above);
            let d = vc(j.d[0]);
            Some(dot(d, self.nu).div_ulp(dot(d, self.tau)))
        };
        let (Some(a), Some(b)) = (of(0, at.s), of(1, at.t)) else {
            return Ivl::whole();
        };
        let b = b.add_ulp(along.mul_ulp(self.bend[1]));
        self.part([a, b])
    }

    /// Where `ψ`, bending upwards, is least between `lo` and `hi`, as near as the floats say.
    fn least(&self, lo: At, hi: At) -> At {
        let (mut a, mut b) = (lo, hi);
        for _ in 0..HALVINGS {
            let s = middle([a.s, b.s]);
            if !(a.s < s && s < b.s) {
                break;
            }
            let m = self.at_s(s);
            if self.rate(m).mid() < 0.0 {
                a = m;
            } else {
                b = m;
            }
        }
        // at an end where `ψ` runs one way to it
        [a, b, lo, hi]
            .into_iter()
            .min_by(|p, q| self.gap(*p).mid().total_cmp(&self.gap(*q).mid()))
            .unwrap_or(a)
    }

    /// The crossing between `under`, where `way·ψ` is proved below nought, and `end`, past which
    /// it does not come back: proved where `way·ψ` is proved above nought at `end`.
    fn between(&self, way: f64, under: At, end: At) -> Option<PairZero> {
        let gap = |at: At| self.gap(at).times_point(way);
        let halve = |mut keep: At, mut drop: At, holds: &dyn Fn(Ivl) -> bool| {
            for _ in 0..HALVINGS {
                let s = middle([keep.s, drop.s]);
                if s == keep.s || s == drop.s {
                    break;
                }
                let m = self.at_s(s);
                if holds(gap(m)) {
                    keep = m;
                } else {
                    drop = m;
                }
            }
            keep
        };
        let proved = gap(end).lo > 0.0;
        let a = halve(under, end, &|v| v.hi < 0.0);
        let b = if proved {
            halve(end, a, &|v| v.lo > 0.0)
        } else {
            end
        };
        self.place(a, b, Ivl::from(0.0), proved)
    }

    /// The answer in the ranges from `a` to `b`, widened by `dx` along `x`.
    fn place(&self, a: At, b: At, dx: Ivl, proved: bool) -> Option<PairZero> {
        // each point stands within its own rounding of the other's `x`
        let slack = self.apart(a)[0].hull(self.apart(b)[0]).mag();
        let dx = dx.add_ulp(Ivl::new(-slack, slack));
        let over = |i: usize, p: f64, q: f64| -> Option<[f64; 2]> {
            let [lo, hi] = *self.ranges.get(i)?;
            let x = Ivl::new(p.min(q), p.max(q)).add_ulp(dx.div_ulp(*self.run.get(i)?));
            let x = meet(x, Ivl::new(lo, hi));
            Some([x.lo, x.hi])
        };
        let ranges = [over(0, a.s, b.s)?, over(1, a.t, b.t)?];
        let [_, [t0, t1]] = ranges;
        let at = self.at_s(middle([a.s, b.s]));
        Some(PairZero {
            at: [at.s, at.t.max(t0).min(t1)],
            within: extents(ranges)?,
            proved,
            to: None,
            sure: [None; 2],
        })
    }
}

/// `X′·ν / X′·τ`.
fn slope(j: &CurveJet<2, Ivl>, tau: [Ivl; 3], nu: [Ivl; 3]) -> Ivl {
    let d = vc(j.d[0]);
    dot(d, nu).div_ulp(dot(d, tau))
}

/// `(X″·ν X′·τ − X′·ν X″·τ) / (X′·τ)³`.
fn bend(j: &CurveJet<2, Ivl>, tau: [Ivl; 3], nu: [Ivl; 3]) -> Ivl {
    let [d, dd] = j.d.map(vc);
    let run = dot(d, tau);
    dot(dd, nu)
        .mul_ulp(run)
        .sub_ulp(dot(d, nu).mul_ulp(dot(dd, tau)))
        .div_ulp(run.mul_ulp(run.square_ulp()))
}
