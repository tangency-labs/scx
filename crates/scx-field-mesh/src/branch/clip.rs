// Written for solidcorex. Apache-2.0.
use super::{Build, Error, Grid, MeshError, Vec3, evaluate, sub};
use scx_num::{predicates::orient2d, vector2d::Point2};

// A vertex is the intersection of zero planes on a primal simplex (corner,
// edge, triangle or tetrahedron). Share it by incidence, never by rounding
// nearby points to the same spatial bucket.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Key {
    corners: [Grid; 4],
    pub(super) zeros: u64,
}

#[derive(Clone)]
pub(super) struct Point {
    p: Vec3,
    values: Vec<f64>,
    negative: u64,
    zeros: u64,
    support: u8,
}

impl Point {
    pub(super) fn new(p: Vec3, values: Vec<f64>, support: u8) -> Result<Self, MeshError> {
        let mut negative = 0;
        let mut zeros = 0;
        for (i, &f) in values.iter().enumerate() {
            if !f.is_finite() {
                return Err(MeshError::InvalidInput);
            }
            if f < 0. {
                negative |= 1 << i;
            }
            if f == 0. {
                zeros |= 1 << i;
            }
        }
        Ok(Self {
            p,
            values,
            negative,
            zeros,
            support,
        })
    }
    fn key(&self, grid: Grid) -> Key {
        let corners = (0..8).filter(|i| self.support & (1 << i) != 0);
        let mut ids = [[u32::MAX; 3]; 4];
        for (dst, i) in ids.iter_mut().zip(corners) {
            *dst = grid;
            for (k, q) in dst.iter_mut().enumerate() {
                *q += u32::from(i & (1 << k) != 0);
            }
        }
        Key {
            corners: ids,
            zeros: self.zeros,
        }
    }

    // The sign-changing endpoints can be reused exactly at a zero.
    fn cross(&self, other: &Self, i: usize) -> Result<Self, MeshError> {
        let a = *self.values.get(i).ok_or(MeshError::InvalidInput)?;
        let b = *other.values.get(i).ok_or(MeshError::InvalidInput)?;
        if a == 0. {
            return Ok(self.clone());
        }
        if b == 0. {
            return Ok(other.clone());
        }
        if a.is_sign_negative() == b.is_sign_negative() {
            return Err(MeshError::InvalidInput);
        }
        let t = a / (a - b);
        if !(t > 0. && t < 1.) {
            return Err(MeshError::Precision);
        }
        let lerp = |u: f64, v: f64| u + (v - u) * t;
        let [x, y, z] = self.p;
        let [u, v, w] = other.p;
        let p = [lerp(x, u), lerp(y, v), lerp(z, w)];
        if !p.into_iter().all(f64::is_finite) || p == self.p || p == other.p {
            return Err(MeshError::Precision);
        }
        let mut values = Vec::with_capacity(self.values.len());
        for (j, (&c, &d)) in self.values.iter().zip(&other.values).enumerate() {
            let mut f = lerp(c, d);
            if i == j {
                f = 0.;
            } else if (c < 0. && d > 0.) || (c > 0. && d < 0.) {
                // The exact sign on this segment is the sign of (a*d-b*c)/(a-b).
                // In particular, preserve simultaneous hits on the same edge.
                let sign = orient2d(Point2::new(a, c), Point2::new(b, d), Point2::new(0., 0.));
                if sign.is_eq() {
                    f = 0.;
                } else if f == 0. || (f < 0.) != (sign.is_lt() == (a > 0.)) {
                    return Err(MeshError::Precision);
                }
            }
            if !f.is_finite() {
                return Err(MeshError::Precision);
            }
            values.push(f);
        }
        Self::new(p, values, self.support | other.support)
    }
}

fn split(poly: &[Point], i: usize) -> Result<[Vec<Point>; 2], MeshError> {
    let bit = 1 << i;
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut a = poly.last().ok_or(MeshError::InvalidInput)?;
    for b in poly {
        if (a.zeros | b.zeros) & bit == 0 && (a.negative ^ b.negative) & bit != 0 {
            let p = a.cross(b, i)?;
            left.push(p.clone());
            right.push(p);
        }
        if (b.negative | b.zeros) & bit != 0 {
            left.push(b.clone());
        }
        if b.negative & bit == 0 {
            right.push(b.clone());
        }
        a = b;
    }
    Ok([left, right])
}

// Equal corner samples determine equal affine functions throughout a
// tetrahedron. Only combine exact copies (including sign reversal).
// Matching just the sign masks would also erase narrow gaps.
struct Sides {
    same: u64,
    opposite: u64,
}

impl Sides {
    fn coincident(tet: [&Point; 4], i: usize, mut rest: u64) -> Result<Self, MeshError> {
        let mut sides = Self {
            same: 1 << i,
            opposite: 0,
        };
        while rest != 0 {
            let j = rest.trailing_zeros() as usize;
            rest &= rest - 1;
            let mut same = true;
            let mut opposite = true;
            for p in tet {
                let a = p.values.get(i).ok_or(MeshError::InvalidInput)?;
                let b = p.values.get(j).ok_or(MeshError::InvalidInput)?;
                same &= a == b;
                opposite &= *a == -*b;
            }
            if same {
                sides.same |= 1 << j;
            }
            if opposite {
                sides.opposite |= 1 << j;
            }
        }
        Ok(sides)
    }
}

impl Build<'_, '_> {
    pub(super) fn tetrahedron(&mut self, tet: [&Point; 4], grid: Grid) -> Result<(), MeshError> {
        self.work.step()?;
        let [first, ..] = tet;
        let active = tet.iter().fold(0, |m, p| m | (first.negative ^ p.negative));
        let mut todo = active;
        while todo != 0 {
            self.work.step()?;
            let i = todo.trailing_zeros() as usize;
            todo &= todo - 1;
            let bit = 1 << i;
            let (negative, positive): (Vec<_>, Vec<_>) =
                tet.iter().copied().partition(|p| p.negative & bit != 0);
            let from = negative.first().ok_or(MeshError::InvalidInput)?;
            let to = positive.first().ok_or(MeshError::InvalidInput)?;
            let direction = sub(to.p, from.p);
            // In a two-against-two cut, traverse the second pair in reverse
            // so that successive vertices lie on a common tetrahedron face.
            let mut poly = Vec::<Point>::with_capacity(4);
            for (k, a) in negative.iter().enumerate() {
                for j in 0..positive.len() {
                    let n = if k % 2 == 0 {
                        j
                    } else {
                        positive.len() - 1 - j
                    };
                    let b = positive.get(n).ok_or(MeshError::InvalidInput)?;
                    let p = a.cross(b, i)?;
                    if !poly.iter().any(|q| q.support == p.support) {
                        poly.push(p);
                    }
                }
            }
            if poly.len() >= 3 {
                let sides = Sides::coincident(tet, i, todo)?;
                let others = active & !(sides.same | sides.opposite);
                todo &= others;
                self.clip(poly, &sides, others, grid, direction)?;
            }
        }
        Ok(())
    }

    fn clip(
        &mut self,
        poly: Vec<Point>,
        sides: &Sides,
        others: u64,
        grid: Grid,
        direction: Vec3,
    ) -> Result<(), MeshError> {
        let mut stack = vec![(poly, others)];
        while let Some((poly, mut todo)) = stack.pop() {
            let mut negative = 0;
            let mut positive = 0;
            for p in &poly {
                self.work.step()?;
                negative |= p.negative;
                positive |= !(p.negative | p.zeros);
            }
            // A support which is identically zero on this patch has no
            // well-defined side here, even when no corner was negative.
            let fields = u64::MAX >> (64 - self.fields.len());
            if fields & !(sides.same | sides.opposite | negative | positive) != 0 {
                return Err(MeshError::Field(Error::Unsupported));
            }
            if let Some(i) = (todo & negative & positive).checked_ilog2() {
                let mask = 1u64 << i;
                todo &= !mask;
                for part in split(&poly, i as usize)? {
                    if part.len() < 3 {
                        return Err(MeshError::Precision);
                    }
                    stack.push((part, todo));
                }
                continue;
            }
            // No other plane crosses this patch. A negative vertex and any
            // number of exact zeros mean a negative relative interior.
            let neg = evaluate(self.program, negative | sides.same, 0)?.certain;
            let pos = evaluate(self.program, negative | sides.opposite, 0)?.certain;
            if neg != pos {
                self.emit(&poly, grid, direction, neg)?;
            }
        }
        Ok(())
    }

    fn vertex(&mut self, p: &Point, grid: Grid) -> Result<u32, MeshError> {
        self.work.step()?;
        let key = p.key(grid);
        if let Some(&id) = self.index.get(&key) {
            return Ok(id);
        }
        if p.p
            .into_iter()
            .zip(self.domain.min)
            .zip(self.domain.max)
            .any(|((x, a), b)| x <= a || x >= b)
        {
            return Err(MeshError::IncompleteEdge);
        }
        let id = u32::try_from(self.mesh.vertices.len()).map_err(|_| MeshError::Budget)?;
        self.mesh.vertices.push(p.p);
        self.index.insert(key, id);
        Ok(id)
    }

    fn emit(
        &mut self,
        poly: &[Point],
        grid: Grid,
        direction: Vec3,
        neg: bool,
    ) -> Result<(), MeshError> {
        let [a, b, tail @ ..] = poly else {
            return Err(MeshError::Precision);
        };
        let ia = self.vertex(a, grid)?;
        let mut ib = self.vertex(b, grid)?;
        for p in tail {
            let ic = self.vertex(p, grid)?;
            let [a, b, c] = self.mesh.triangle([ia, ib, ic])?;
            let [x, y, z] = sub(b, a);
            let [u, v, w] = sub(c, a);
            let [i, j, k] = direction;
            let orient = (y * w - z * v) * i + (z * u - x * w) * j + (x * v - y * u) * k;
            if orient == 0. || !orient.is_finite() {
                return Err(MeshError::Precision);
            }
            self.mesh.triangles.push(if (orient > 0.) == neg {
                [ia, ib, ic]
            } else {
                [ia, ic, ib]
            });
            ib = ic;
        }
        Ok(())
    }
}
