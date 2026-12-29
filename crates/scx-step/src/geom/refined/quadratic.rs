// Written for solidcorex. Apache-2.0.
//! Exact knot insertion for one quadratic basis function at a time.

use super::{Fault, Instance, MAX_NODES, Q, Result, list};

/// The file numbers distinct knots from one. A quadratic has four knots
/// counting repeats. Only a domain end can occur three times.
fn support(e: &Instance, n: usize) -> Result<[usize; 4]> {
    let Some([_, degree, ids, mult]) = e.record("LOCAL_B_SPLINE") else {
        return Err(Fault::Support);
    };
    if degree.as_i64() != Some(2) {
        return Err(Fault::Unsupported);
    }
    let (ids, mult) = (list(ids)?, list(mult)?);
    if !(2..=4).contains(&ids.len()) || mult.len() != ids.len() {
        return Err(Fault::Support);
    }
    let mut out = [0; 4];
    let mut rest = out.as_mut_slice();
    let mut previous = 0;
    for (id, m) in ids.iter().zip(mult) {
        let i = usize::try_from(id.as_i64().ok_or(Fault::Support)?).map_err(|_| Fault::Support)?;
        let m = usize::try_from(m.as_i64().ok_or(Fault::Support)?).map_err(|_| Fault::Support)?;
        let limit = if i == 1 || i == n { 3 } else { 2 };
        if i <= previous || i > n || !(1..=limit).contains(&m) {
            return Err(Fault::Support);
        }
        let (copies, tail) = rest.split_at_mut_checked(m).ok_or(Fault::Support)?;
        copies.fill(i - 1);
        previous = i;
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(Fault::Support);
    }
    Ok(out)
}

/// A common axis takes the largest multiplicity at each interior knot.
/// Before any allocation, the distinct grid already fits `MAX_NODES` and
/// the other axis has at least two knots.
pub(super) struct Plan {
    doubled: [bool; MAX_NODES / 2],
    pub(super) count: usize,
}

impl Plan {
    pub(super) fn new(distinct: usize) -> Self {
        // With simple interior knots, two clamped ends give n + 4 knots
        // with repetition and hence n + 1 quadratic coefficients.
        Self {
            doubled: [false; MAX_NODES / 2],
            count: distinct + 1,
        }
    }

    pub(super) fn include(&mut self, e: &Instance, n: usize) -> Result<()> {
        for &[a, b] in support(e, n)?.array_windows() {
            if a == b && a != 0 && a + 1 != n {
                let twice = self.doubled.get_mut(a).ok_or(Fault::Size)?;
                if !*twice {
                    *twice = true;
                    self.count += 1;
                }
            }
        }
        Ok(())
    }

    pub(super) fn axis(&self, knots: &[f64]) -> Axis {
        let mut mult = Vec::with_capacity(knots.len());
        let mut inner = Vec::with_capacity(self.count + 1);
        for (i, (&x, &twice)) in knots.iter().zip(&self.doubled).enumerate() {
            let end = i == 0 || i + 1 == knots.len();
            let m = if end { 3 } else { 1 + usize::from(twice) };
            mult.push(m);
            // Omit just the outermost knot at either end. Adjacent pairs
            // now give the two insertion arguments of each coefficient.
            inner.extend(core::iter::repeat_n(x, m - usize::from(end)));
        }
        Axis { mult, inner }
    }
}

pub(super) struct Axis {
    pub(super) mult: Vec<usize>,
    inner: Vec<f64>,
}

impl Axis {
    pub(super) fn coefficients(&self, e: &Instance, knots: &[f64]) -> Result<Vec<Q>> {
        let [a, b, c, d] = support(e, knots.len())?;
        let knot = |i| knots.get(i).copied().ok_or(Fault::Support);
        let local = [knot(a)?, knot(b)?, knot(c)?, knot(d)?];
        self.inner
            .array_windows()
            .map(|&pair| insert(local, pair))
            .collect()
    }
}

/// The Boehm insertion factor (x - a)/(b - a), also used with reversed ends.
fn fraction(x: f64, a: f64, b: f64) -> Result<Q> {
    let start = Q::from_f64(a)?;
    let span = Q::from_f64(b)?.try_sub(&start)?;
    Ok(Q::from_f64(x)?.try_sub(&start)?.try_div(&span)?)
}

/// Oslo knot insertion, specialized to degree two. For the target basis
/// with inner knots x,y, apply the two de Boor steps to a single unit
/// coefficient. No local knot lies strictly between x and y. On the first
/// and last span only one path survives, on the middle span both do.
/// Empty spans are skipped, including at a clamped end or a double knot.
fn insert([a, b, c, d]: [f64; 4], [x, y]: [f64; 2]) -> Result<Q> {
    if x < a || y > d {
        return Ok(Q::zero());
    }
    if y <= b && a < b {
        return Ok(fraction(x, a, b)?.try_mul(&fraction(y, a, c)?)?);
    }
    if x >= c && c < d {
        return Ok(fraction(x, d, c)?.try_mul(&fraction(y, d, b)?)?);
    }
    if b < c && b <= x && y <= c {
        let left = fraction(x, c, b)?.try_mul(&fraction(y, a, c)?)?;
        let right = fraction(x, b, c)?.try_mul(&fraction(y, d, b)?)?;
        return Ok(left.try_add(&right)?);
    }
    Err(Fault::Support)
}
