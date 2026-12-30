// Written for solidcorex. Apache-2.0.
//! The distance of a circle's points from a line, told exactly from the stored numbers: whether it
//! is anywhere under a length, and at which angles it is least.
//!
//! With `w` from the circle's centre to a point of the line, `d` along the line, `x` and `y` the
//! circle's axes and `R` its radius, the point at the angle `u` stands off the line by
//! `|A - B cos u - C sin u| / |d|`, `A = w x d`, `B = R x x d`, `C = R y x d`. Its square less a
//! length's is a trigonometric polynomial of degree two, a quartic in `t = tan(u / 2)` once
//! multiplied by `(1 + t^2)^2`, and so is its derivative. Their coefficients are rationals of the
//! stored doubles, so a Sturm sequence counts their roots with no rounding: neither how far out the
//! circle and the line lie nor how nearly two roots are one takes anything from the answer.

use core::cmp::Ordering;
use core::f64::consts::FRAC_PI_2;

use scx_num::fmath;
use scx_num::rational::{Rational, Refusal};
use scx_num::vector3d::{Point3, Vec3};

type Told<T> = Result<T, Refusal>;

/// A polynomial, its coefficients from the constant up, the last not nought; empty is nought.
#[derive(Clone, Debug)]
struct Poly(Vec<Rational>);

impl Poly {
    fn new(mut c: Vec<Rational>) -> Self {
        while c.last().is_some_and(Rational::is_zero) {
            c.pop();
        }
        Self(c)
    }

    fn at(&self, t: &Rational) -> Told<Rational> {
        let mut out = Rational::zero();
        for c in self.0.iter().rev() {
            out = out.try_mul(t)?.try_add(c)?;
        }
        Ok(out)
    }

    fn derivative(&self) -> Told<Self> {
        let mut out = Vec::new();
        for (k, c) in (0u128..).zip(&self.0).skip(1) {
            out.push(c.try_mul(&Rational::from_u128(k))?);
        }
        Ok(Self::new(out))
    }

    /// What `self` leaves over `by`, its sign turned and its size brought to one.
    fn sturm_next(&self, by: &Self) -> Told<Self> {
        let mut rest = self.0.clone();
        let Some(lead) = by.0.last() else {
            return Ok(Self(Vec::new()));
        };
        while rest.len() >= by.0.len() {
            let Some(top) = rest.pop() else { break };
            let q = top.try_div(lead)?;
            let shift = rest.len() + 1 - by.0.len();
            for (r, c) in rest.iter_mut().skip(shift).zip(&by.0) {
                *r = r.try_sub(&q.try_mul(c)?)?;
            }
        }
        let rest = Self::new(rest);
        let Some(lead) = rest.0.last() else {
            return Ok(rest);
        };
        let size = lead.abs().negated();
        let turned: Told<Vec<Rational>> = rest.0.iter().map(|c| c.try_div(&size)).collect();
        Ok(Self(turned?))
    }

    /// A power of two past the size of every root (Cauchy's bound).
    fn reach(&self) -> Told<Rational> {
        let two = Rational::from_u128(2);
        let mut out = Rational::one();
        let Some((lead, rest)) = self.0.split_last() else {
            return Ok(out);
        };
        let lead = lead.abs();
        for c in rest {
            while c.abs().try_cmp(&out.try_mul(&lead)?)? != Ordering::Less {
                out = out.try_mul(&two)?;
            }
        }
        out.try_mul(&two)
    }
}

/// A place where a polynomial comes through nought, within an interval that holds no other root.
struct Through {
    /// The interval's ends.
    within: [Rational; 2],
    /// Whether it comes up through nought.
    up: bool,
}

/// Where `p` changes sign, ascending: its roots of odd multiplicity.
fn sign_changes(p: &Poly) -> Told<Vec<Through>> {
    let mut chain = vec![p.clone(), p.derivative()?];
    while let [.., a, b] = chain.as_slice()
        && !b.0.is_empty()
    {
        let next = a.sturm_next(b)?;
        chain.push(next);
    }
    // How often the sequence changes sign at `t`, no root of `p`.
    let turns = |t: &Rational| -> Told<usize> {
        let (mut last, mut n) = (0, 0);
        for q in &chain {
            let s = q.at(t)?.signum();
            if s != 0 {
                n += usize::from(last != 0 && s != last);
                last = s;
            }
        }
        Ok(n)
    };
    let half = Rational::from_f64(0.5)?;
    let reach = p.reach()?;
    let low = reach.negated();
    let ends = [turns(&low)?, turns(&reach)?];
    let mut todo = vec![([low, reach], ends)];
    let mut out = Vec::new();
    while let Some(([lo, hi], [a, b])) = todo.pop() {
        if a <= b {
            continue;
        }
        if a - b == 1 {
            let [s, e] = [p.at(&lo)?.signum(), p.at(&hi)?.signum()];
            if s != e {
                out.push(Through {
                    within: [lo, hi],
                    up: e > 0,
                });
            }
            continue;
        }
        // A place between the two that is no root itself: the middle, or nearer the lower end.
        let mut m = lo.try_add(&hi)?.try_mul(&half)?;
        while p.at(&m)?.is_zero() {
            m = lo.try_add(&m)?.try_mul(&half)?;
        }
        let c = turns(&m)?;
        // The lower part last, so that it is read first.
        todo.push(([m.clone(), hi], [c, b]));
        todo.push(([lo, m], [a, c]));
    }
    Ok(out)
}

/// The double next to where `p` comes through nought within `at`.
fn nearest(p: &Poly, at: &Through) -> Told<f64> {
    let half = Rational::from_f64(0.5)?;
    let [mut lo, mut hi] = at.within.clone();
    loop {
        let (a, b) = (lo.to_f64_approx(), hi.to_f64_approx());
        // As near as the angle needs it: a root at nought itself is only ever halved toward.
        if (b - a).abs() <= f64::EPSILON * f64::EPSILON.max(a.abs().min(b.abs())) {
            return Ok(0.5 * (a + b));
        }
        let m = lo.try_add(&hi)?.try_mul(&half)?;
        match p.at(&m)?.signum() {
            0 => return Ok(m.to_f64_approx()),
            s if (s > 0) == at.up => hi = m,
            _ => lo = m,
        }
    }
}

/// A place where the distance is least among the places beside it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Least {
    pub(super) angle: f64,
    /// The angles beside it, below and above, where the distance stops rising, or the angle the
    /// circle was cut at where that comes first.
    pub(super) beside: [f64; 2],
}

/// A circle and a line (module docs), the angle counted from a quarter turn of the circle's own.
pub(super) struct Apart {
    from: f64,
    /// `A.A`, `A.B`, `A.C`, `B.B`, `B.C`, `C.C` and `|d|^2`.
    aa: Rational,
    ab: Rational,
    ac: Rational,
    bb: Rational,
    bc: Rational,
    cc: Rational,
    dd: Rational,
}

/// A vector of exact numbers.
pub(super) type Exact3 = [Rational; 3];

pub(super) fn exactly(v: Vec3) -> Told<[Rational; 3]> {
    Ok([
        Rational::from_f64(v.x)?,
        Rational::from_f64(v.y)?,
        Rational::from_f64(v.z)?,
    ])
}

fn dot(a: &[Rational; 3], b: &[Rational; 3]) -> Told<Rational> {
    let [x, y, z] = a;
    let [u, v, w] = b;
    x.try_mul(u)?
        .try_add(&y.try_mul(v)?)?
        .try_add(&z.try_mul(w)?)
}

pub(super) fn cross(a: &[Rational; 3], b: &[Rational; 3]) -> Told<[Rational; 3]> {
    let [x, y, z] = a;
    let [u, v, w] = b;
    let less = |p: &Rational, q: &Rational, r: &Rational, s: &Rational| {
        p.try_mul(q)?.try_sub(&r.try_mul(s)?)
    };
    Ok([less(y, w, z, v)?, less(z, u, x, w)?, less(x, v, y, u)?])
}

/// `n p`.
fn times(n: i32, p: &Rational) -> Told<Rational> {
    p.try_mul(&Rational::from_f64(f64::from(n))?)
}

impl Apart {
    /// The circle of `radius` about `centre` on the axes `x` and `y` and the line through `on` along
    /// `d`, cut at the quarter turn that lies farthest from all of `near`.
    pub(super) fn new(
        (centre, [x, y], radius): (Point3, [Vec3; 2], f64),
        (on, d): (Point3, Vec3),
        near: &[f64],
    ) -> Told<Self> {
        let circle = (
            exactly(centre.to_vec())?,
            [exactly(x)?, exactly(y)?],
            Rational::from_f64(radius)?,
        );
        Self::of(circle, (exactly(on.to_vec())?, exactly(d)?), near)
    }

    /// [`Self::new`], of exact numbers.
    pub(super) fn of(
        (c, [x, y], radius): (Exact3, [Exact3; 2], Rational),
        (o, d): (Exact3, Exact3),
        near: &[f64],
    ) -> Told<Self> {
        let [cx, cy, cz] = &c;
        let [ox, oy, oz] = &o;
        let w = [ox.try_sub(cx)?, oy.try_sub(cy)?, oz.try_sub(cz)?];
        let arm = |v: &Exact3| -> Told<Exact3> {
            let [a, b, c] = cross(v, &d)?;
            Ok([
                a.try_mul(&radius)?,
                b.try_mul(&radius)?,
                c.try_mul(&radius)?,
            ])
        };
        let (a, mut b, mut c) = (cross(&w, &d)?, arm(&x)?, arm(&y)?);
        // How far the cut of the circle begun at `from`, half a turn on, lies from the nearest place.
        let clear = |from: f64| {
            near.iter()
                .map(|u| fmath::cos(u - from))
                .fold(f64::INFINITY, f64::min)
        };
        let mut from = 0.0;
        let mut best = (0, clear(0.0));
        for (k, turned) in [(1, FRAC_PI_2), (2, 2.0 * FRAC_PI_2), (3, 3.0 * FRAC_PI_2)] {
            if clear(turned) > best.1 {
                best = (k, clear(turned));
                from = turned;
            }
        }
        for _ in 0..best.0 {
            let [x, y, z] = &b;
            let back = [x.negated(), y.negated(), z.negated()];
            (b, c) = (c, back);
        }
        Ok(Self {
            from,
            aa: dot(&a, &a)?,
            ab: dot(&a, &b)?,
            ac: dot(&a, &c)?,
            bb: dot(&b, &b)?,
            bc: dot(&b, &c)?,
            cc: dot(&c, &c)?,
            dd: dot(&d, &d)?,
        })
    }

    /// Whether no point of the circle stands nearer to the line than the sum of `lengths`, none
    /// where that is under nought.
    pub(super) fn all_beyond(&self, lengths: &[f64]) -> Told<bool> {
        let lengths: Told<Vec<Rational>> = lengths.iter().map(|l| Rational::from_f64(*l)).collect();
        self.all_past(&lengths?)
    }

    /// [`Self::all_beyond`], of exact lengths.
    pub(super) fn all_past(&self, lengths: &[Rational]) -> Told<bool> {
        let mut rho = Rational::zero();
        for l in lengths {
            rho = rho.try_add(l)?;
        }
        if rho.signum() <= 0 {
            return Ok(true);
        }
        let Self {
            ab, ac, bb, bc, cc, ..
        } = self;
        let a0 = (self.aa).try_sub(&rho.try_mul(&rho)?.try_mul(&self.dd)?)?;
        let ends = a0.try_add(bb)?;
        let p = Poly::new(vec![
            ends.try_sub(&times(2, ab)?)?,
            times(4, bc)?.try_sub(&times(4, ac)?)?,
            times(2, &a0)?
                .try_sub(&times(2, bb)?)?
                .try_add(&times(4, cc)?)?,
            times(-4, bc)?.try_sub(&times(4, ac)?)?,
            ends.try_add(&times(2, ab)?)?,
        ]);
        let Some(lead) = p.0.last() else {
            return Ok(true);
        };
        // An odd degree is a sign change where the circle is cut.
        Ok(p.0.len() % 2 == 1 && lead.signum() > 0 && sign_changes(&p)?.is_empty())
    }

    /// Where the distance is least, ascending, but for a place where the circle is cut.
    pub(super) fn least(&self) -> Told<Vec<Least>> {
        let Self {
            ab, ac, bb, bc, cc, ..
        } = self;
        let e = cc.try_sub(bb)?;
        let p = Poly::new(vec![
            bc.try_sub(ac)?,
            times(2, &ab.try_add(&e)?)?,
            times(-6, bc)?,
            times(2, &ab.try_sub(&e)?)?,
            ac.try_add(bc)?,
        ]);
        let mut turns = Vec::new();
        for t in sign_changes(&p)? {
            let angle = 2.0 * fmath::atan2(nearest(&p, &t)?, 1.0);
            turns.push((self.from + angle, t.up));
        }
        let cut = [-1.0, 1.0].map(|s| self.from + s * 2.0 * FRAC_PI_2);
        let mut out = Vec::new();
        for (i, &(angle, up)) in turns.iter().enumerate() {
            // The places where it stops rising stand between those where it is least.
            if up {
                let below = i.checked_sub(1).and_then(|i| turns.get(i));
                let above = turns.get(i + 1);
                let [lo, hi] = cut;
                out.push(Least {
                    angle,
                    beside: [below.map_or(lo, |x| x.0), above.map_or(hi, |x| x.0)],
                });
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests;
