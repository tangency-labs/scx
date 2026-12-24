// Written for solidcorex. Apache-2.0.
//! A piece of a surface: its place, and its homogeneous net about a point of its own
//! ([`Cell`], rows `PF6936`, `PF7027`).
//!
//! A cell's place in its patch is a whole number of `2^-52` of the span ([`Part`]), so its
//! halves are those of its forms and cells side by side share their ends exactly.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::certified::gamma;
use scx_num::eft::{less_product, two_prod, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::local::LocalPatch;
use super::planar::Segment;
use crate::ParamAxis;

/// The parts a span is counted in.
pub(super) const ONE: u64 = 1 << 52;

/// The parts of the narrowest piece: each reading of [`COLUMN_HALVINGS`] halves it exactly.
pub(super) const LEAST: u64 = 1 << 6;

/// A stretch of one parameter: the parts `lo` to `hi` of [`ONE`] of the span numbered `span`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Part {
    span: usize,
    lo: u64,
    hi: u64,
}

/// `parts` of a span, exact: at most 53 bits.
#[allow(clippy::cast_precision_loss)]
pub(super) fn share(parts: u64) -> f64 {
    parts as f64 / ONE as f64
}

impl Part {
    /// The halves, `None` for a piece at [`LEAST`].
    fn halves(self) -> Option<[Self; 2]> {
        let Self { span, lo, hi } = self;
        let m = lo + (hi - lo) / 2;
        (hi - lo > LEAST).then_some([Self { span, lo, hi: m }, Self { span, lo: m, hi }])
    }

    /// The ends counted from the first span's start: pieces side by side share them, across a
    /// knot too.
    pub(super) fn ends(self) -> (u128, u128) {
        let from = self.span as u128 * u128::from(ONE);
        (from + u128::from(self.lo), from + u128::from(self.hi))
    }

    /// An interval that holds the stretch, of the span from `a` to `b`.
    fn outward(self, a: f64, b: f64) -> (f64, f64) {
        let at = |parts: u64| {
            if parts == 0 {
                return (a, a);
            }
            if parts == ONE {
                return (b, b);
            }
            let (t, e1) = two_sum(b, -a);
            let (m, e2) = two_prod(t, share(parts));
            let (x, e3) = two_sum(a, m);
            let slack = (e1.abs() + e2.abs() + e3.abs()) * (1.0 + gamma(4));
            if slack == 0.0 {
                (x, x)
            } else {
                ((x - slack).next_down().max(a), (x + slack).next_up().min(b))
            }
        };
        (at(self.lo).0, at(self.hi).1)
    }
}

pub(super) fn components(v: &Bounded3) -> [&Bounded; 3] {
    [&v.x, &v.y, &v.z]
}

/// Both halves of `f` along `axis`.
pub(super) fn halves(f: &Bounded, axis: ParamAxis) -> [Bounded; 2] {
    match axis {
        ParamAxis::U => f.halves_u(),
        ParamAxis::V => f.transpose_uv().halves_u().map(|h| h.transpose_uv()),
    }
}

pub(super) fn halves3(f: &Bounded3, axis: ParamAxis) -> [Bounded3; 2] {
    let ([x0, x1], [y0, y1], [z0, z1]) =
        (halves(&f.x, axis), halves(&f.y, axis), halves(&f.z, axis));
    [Poly3::new(x0, y0, z0), Poly3::new(x1, y1, z1)]
}

/// The other parameter.
pub(super) const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// The least and the greatest of an image along two directions.
pub(super) type Shadow = [(f64, f64); 2];

/// A piece of a surface and its net.
#[derive(Clone)]
pub(super) struct Cell {
    /// Its place in the patch along u and v, and the patch's box.
    pub(super) at: [Part; 2],
    pub(super) patch: Extent2d,
    /// The homogeneous net about `base`, and the weight.
    pub(super) p: Bounded3,
    pub(super) base: Point3,
    pub(super) w: Option<Bounded>,
}

impl Cell {
    /// The cell of all of `patch`.
    pub(super) fn new(patch: LocalPatch) -> Self {
        let LocalPatch {
            uv,
            span,
            base,
            p,
            w,
            ..
        } = patch;
        Self {
            at: span.map(|span| Part {
                span,
                lo: 0,
                hi: ONE,
            }),
            patch: uv,
            p,
            base,
            w,
        }
    }

    pub(super) fn halves(&self, axis: ParamAxis) -> Option<[Self; 2]> {
        let [e0, e1] = self.half_places(axis)?;
        let [p0, p1] = halves3(&self.p, axis);
        let [w0, w1] = match &self.w {
            None => [None, None],
            Some(w) => halves(w, axis).map(Some),
        };
        let part = |at, p, w| Self {
            at,
            patch: self.patch,
            p,
            base: self.base,
            w,
        };
        Some([part(e0, p0, w0).centred()?, part(e1, p1, w1).centred()?])
    }

    /// The share of the patch along each parameter, a power of 2.
    pub(super) fn sizes(&self) -> [f64; 2] {
        self.at.map(|p| share(p.hi - p.lo))
    }

    /// About how wide the cell is in the surface's parameters.
    pub(super) fn extent(&self) -> [f64; 2] {
        let [u, v] = self.sizes();
        let e = &self.patch;
        [u * (e.x_max() - e.x_min()), v * (e.y_max() - e.y_min())]
    }

    /// About how long the image is along each parameter, through its middle.
    pub(super) fn lengths(&self) -> [f64; 2] {
        let at = |s: f64, t: f64| self.image(s, t, self.base).0;
        [
            (at(1.0, 0.5) - at(0.5, 0.5)).length() + (at(0.5, 0.5) - at(0.0, 0.5)).length(),
            (at(0.5, 1.0) - at(0.5, 0.5)).length() + (at(0.5, 0.5) - at(0.5, 0.0)).length(),
        ]
    }

    /// A box of parameters that holds the piece at `at` of this one's patch.
    pub(super) fn around(&self, at: [Part; 2]) -> Option<Extent2d> {
        let e = &self.patch;
        let [u, v] = at;
        let (u0, u1) = u.outward(e.x_min(), e.x_max());
        let (v0, v1) = v.outward(e.y_min(), e.y_max());
        Extent2d::from_bounds(u0, v0, u1, v1)
    }

    pub(super) fn part(&self, axis: ParamAxis) -> Part {
        let [u, v] = self.at;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    /// The places of the halves along `axis`.
    pub(super) fn half_places(&self, axis: ParamAxis) -> Option<[[Part; 2]; 2]> {
        let [u, v] = self.at;
        Some(match axis {
            ParamAxis::U => u.halves()?.map(|u| [u, v]),
            ParamAxis::V => v.halves()?.map(|v| [u, v]),
        })
    }

    /// The parameters about at the shares `s` and `t` of the piece, rounded: not a place the
    /// piece's own forms prove anything of.
    pub(super) fn parameters(&self, s: f64, t: f64) -> Point2 {
        let at = |p: Part, lo: f64, hi: f64, s: f64| {
            let x = share(p.lo) + s * share(p.hi - p.lo);
            (lo + x * (hi - lo)).clamp(lo, hi)
        };
        let [u, v] = self.at;
        let e = &self.patch;
        Point2::new(
            at(u, e.x_min(), e.x_max(), s),
            at(v, e.y_min(), e.y_max(), t),
        )
    }

    /// The least weight over the piece, a lower bound.
    pub(super) fn least_weight(&self) -> f64 {
        self.w
            .as_ref()
            .map_or(1.0, |w| w.f.min_coefficient() - w.err)
    }

    /// The image at the shares `s` and `t` of the piece, from `from`, and how far it may be off.
    pub(super) fn image(&self, s: f64, t: f64, from: Point3) -> (Vec3, f64) {
        let w = self.w.as_ref().map_or(1.0, |w| w.f.eval(s, t));
        let [x, y, z] = components(&self.p).map(|c| c.f.eval(s, t) / w);
        let (du, dv) = self.p.x.f.degrees();
        self.placed(Vec3::new(x, y, z), 6 * (du + dv) + 8, from)
    }

    /// The point `v` from the piece's base, computed from its forms in `roundings`, as one from
    /// `from`, and how far it may be off. The two are far apart where the piece is long and `v`
    /// is not, so the step from one to the other is taken without loss.
    pub(super) fn placed(&self, v: Vec3, roundings: usize, from: Point3) -> (Vec3, f64) {
        let mut lost = 0.0_f64;
        let mut along = |v: f64, base: f64, from: f64| {
            let (step, below) = two_sum(base, -from);
            let (x, more) = two_sum(step, v);
            let rest = more + below;
            lost += f64::EPSILON * (rest.abs() + x.abs());
            x + rest
        };
        let v = Vec3::new(
            along(v.x, self.base.x, from.x),
            along(v.y, self.base.y, from.y),
            along(v.z, self.base.z, from.z),
        );
        (v, (self.form_error(roundings) + lost) * (1.0 + gamma(8)))
    }

    /// The bound of a point of the piece's image, from its base, computed from the forms in
    /// `roundings`: the forms' own bounds over the weight, and those.
    pub(super) fn form_error(&self, roundings: usize) -> f64 {
        let w = self.least_weight();
        let we = self.w.as_ref().map_or(0.0, |w| w.err);
        let largest = |f: fn(&Bounded) -> f64| {
            components(&self.p)
                .into_iter()
                .map(f)
                .fold(0.0_f64, f64::max)
        };
        let err = largest(|c| c.err);
        let size = largest(|c| c.f.max_abs_coefficient()) / w;
        let most = self.w.as_ref().map_or(1.0, |w| w.f.max_coefficient()) / w;
        // of three coordinates
        2.0 * ((err + we * size) / w + gamma(roundings) * size * (1.0 + most))
    }

    /// The least and the greatest of each coordinate of the control points, from the base.
    pub(super) fn ends_about_base(&self) -> [(f64, f64); 3] {
        components(&self.p).map(|c| {
            let c = c.f.coefficients();
            let none = (f64::INFINITY, f64::NEG_INFINITY);
            let widen = |(lo, hi): (f64, f64), x: f64| (lo.min(x), hi.max(x));
            match &self.w {
                None => c.iter().copied().fold(none, widen),
                Some(w) => c
                    .iter()
                    .zip(w.f.coefficients())
                    .map(|(c, w)| c / w)
                    .fold(none, widen),
            }
        })
    }

    /// What the piece's image, seen from `from`, covers along each of two directions, rounding
    /// counted.
    pub(super) fn shadow(&self, frame: [Vec3; 2], from: Point3) -> Shadow {
        let [x, y, z] = components(&self.p).map(|c| c.f.coefficients());
        let w = self.w.as_ref().map(|w| w.f.coefficients());
        let by = self.base - from;
        let mut out = [(f64::INFINITY, f64::NEG_INFINITY); 2];
        let mut size = 0.0_f64;
        for (i, ((x, y), z)) in x.iter().zip(y).zip(z).enumerate() {
            let w = w.and_then(|w| w.get(i)).copied().unwrap_or(1.0);
            let p = by + Vec3::new(x / w, y / w, z / w);
            size = size.max(p.length());
            for ((lo, hi), d) in out.iter_mut().zip(frame) {
                let at = p.dot(d);
                (*lo, *hi) = (lo.min(at), hi.max(at));
            }
        }
        let slack = self.form_error(2) + gamma(16) * (size + 2.0 * by.length());
        out.map(|(lo, hi)| (lo - slack, hi + slack))
    }

    /// About the box that holds the piece's image.
    pub(super) fn extents(&self) -> [(f64, f64); 3] {
        let [x, y, z] = self.ends_about_base();
        [(x, self.base.x), (y, self.base.y), (z, self.base.z)]
            .map(|((lo, hi), base)| (lo + base, hi + base))
    }

    /// The piece with its forms about the middle of its own image, where they stand off their
    /// base by more than they are wide: a halving rounds by the size of the forms, which then is
    /// that of the piece and not of the patch it is cut from.
    pub(super) fn centred(mut self) -> Option<Self> {
        let w: Option<Vec<f64>> = self.w.as_ref().map(|w| w.f.coefficients().to_vec());
        let (we, heaviest) = self
            .w
            .as_ref()
            .map_or((0.0, 1.0), |w| (w.err, w.f.max_coefficient() + w.err));
        let weight = |i: usize| w.as_ref().map_or(Some(1.0), |w| w.get(i).copied());
        let ends = self.ends_about_base();
        let wide = ends.iter().map(|(lo, hi)| hi - lo).fold(0.0, f64::max);
        let off = ends.iter().map(|(lo, hi)| 0.5 * (lo + hi)).map(f64::abs);
        if off.fold(0.0, f64::max) <= wide {
            return Some(self);
        }
        let moved = |c: &Bounded, base: f64, (lo, hi): (f64, f64)| {
            let to = base + 0.5 * (lo + hi);
            let (by, below) = two_sum(to, -base);
            let mut err = c.err + we * by.abs() + heaviest * below.abs();
            let mut largest = 0.0_f64;
            let mut out = Vec::with_capacity(c.f.coefficients().len());
            for (i, &x) in c.f.coefficients().iter().enumerate() {
                let (x, e) = less_product(x, by, weight(i)?);
                largest = largest.max(e);
                out.push(x);
            }
            err = (err + largest) * (1.0 + gamma(8));
            let (du, dv) = c.f.degrees();
            let f = Bernstein2::new(du, dv, out).ok()?;
            Some((Bounded { f, err }, to))
        };
        let [ex, ey, ez] = ends;
        let (x, bx) = moved(&self.p.x, self.base.x, ex)?;
        let (y, by) = moved(&self.p.y, self.base.y, ey)?;
        let (z, bz) = moved(&self.p.z, self.base.z, ez)?;
        self.p = Poly3::new(x, y, z);
        self.base = Point3::new(bx, by, bz);
        Some(self)
    }

    /// The image, from `from`, of the piece's side `axis = low or high end`, between `lo` and `hi`
    /// of the other parameter (`Part::ends`).
    pub(super) fn side(
        &self,
        axis: ParamAxis,
        high: bool,
        lo: u128,
        hi: u128,
        from: Point3,
    ) -> Option<Segment> {
        let (a, b) = self.part(other(axis)).ends();
        // exact: the widths are at most 53 bits, the piece's a power of 2
        #[allow(clippy::cast_precision_loss)]
        let share = |x: u128| (x.clamp(a, b) - a) as f64 / (b - a) as f64;
        let (s, t) = (share(lo), share(hi));
        let line = |f: &Bernstein2| -> Option<Vec<f64>> {
            let (du, dv) = f.degrees();
            let c = f.coefficients();
            let (degree, row): (usize, Option<Vec<f64>>) = match axis {
                ParamAxis::U => {
                    let i = if high { du } else { 0 };
                    (
                        dv,
                        c.get(i * (dv + 1)..(i + 1) * (dv + 1)).map(<[f64]>::to_vec),
                    )
                }
                ParamAxis::V => {
                    let k = if high { dv } else { 0 };
                    (
                        du,
                        (0..=du).map(|i| c.get(i * (dv + 1) + k).copied()).collect(),
                    )
                }
            };
            let f = Bernstein2::new(0, degree, row?).ok()?;
            Some(if s == 0.0 && t == 1.0 {
                f.coefficients().to_vec()
            } else {
                f.restrict(0.0, 1.0, s, t).coefficients().to_vec()
            })
        };
        let w = match &self.w {
            None => None,
            Some(w) => Some(line(&w.f)?),
        };
        let (x, y, z) = (line(&self.p.x.f)?, line(&self.p.y.f)?, line(&self.p.z.f)?);
        // all of a side is read off the net, and one with no weights as it stands
        let (du, dv) = self.p.x.f.degrees();
        let roundings = match (s == 0.0 && t == 1.0, &w) {
            (true, None) => 0,
            (true, Some(_)) => 2,
            _ => 6 * (du + dv) + 8,
        };
        let mut err = 0.0_f64;
        let mut points = Vec::with_capacity(x.len());
        for (i, ((x, y), z)) in x.iter().zip(&y).zip(&z).enumerate() {
            let w = match &w {
                None => 1.0,
                Some(w) => *w.get(i)?,
            };
            let (point, off) = self.placed(Vec3::new(x / w, y / w, z / w), roundings, from);
            err = err.max(off);
            points.push(point);
        }
        Some(Segment { points, err })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Pieces of a span whose middles are no doubles: each box shown to the trims holds its
    /// piece, and side by side they leave no gap.
    #[test]
    fn a_part_of_a_span_lies_in_its_box() {
        let (a, b) = (0.1, 0.1 + 6.0 * f64::EPSILON);
        let mut open = vec![Part {
            span: 0,
            lo: 0,
            hi: ONE,
        }];
        for _ in 0..6 {
            let mut end = a;
            for p in &open {
                let (lo, hi) = p.outward(a, b);
                assert!(a <= lo && lo <= end && end <= hi && hi <= b);
                end = hi;
            }
            assert_eq!(end.to_bits(), b.to_bits());
            open = open.into_iter().flat_map(|p| p.halves().unwrap()).collect();
        }
    }
}
