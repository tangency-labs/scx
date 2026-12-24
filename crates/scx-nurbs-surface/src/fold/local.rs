// Written for solidcorex. Apache-2.0.
//! The Bezier patches of a surface, each about a point of its own, with the rounding of the
//! extraction counted ([`NurbsSurface::local_patches`], row `PF6936`).
//!
//! The patch on a span is a function of its `(p + 1)(q + 1)` active control points alone, so it
//! is formed from those: moved by the middle of their box first, then blossomed at the span's
//! ends, along V and then along U. Each of the `p` (`q`) levels of a blossom is a convex combination `a x + (1 - a) y`, `a` in `[0, 1]`,
//! that grows no magnitude, and `a = (t - t_i) / (t_k - t_i)` is within three roundings of its
//! own value, so a level adds at most six roundings of the largest moved input. The bound is
//! `gamma(8 (p + q))` of that input: of the largest coefficient that goes **in**, never of what
//! comes out, which is far smaller where signed coordinates cancel. A level at one of its own knots
//! copies, so a net that is its own Bezier net comes out exact.
//!
//! **The net it is of.** A rational surface is evaluated from its stored `w P`, each a double of
//! its own ([`NurbsSurface::new`] rounds the product, [`NurbsSurface::from_homogeneous`] is given
//! it): the point it stands for is within a rounding of `P` and not `P`, which far from the origin
//! is past the zone. What is moved is therefore the stored value, `(w P) - c w`
//! ([`less_product`]), so nothing of it is lost however much cancels.
//! [`LocalPatch::gap`] is how far it stands off the product of `P` and `w`, for a proof that is
//! asked of the control points too.
//!
//! About its own point a patch's rounding follows its size and not the net's: a panel `1e-5`
//! wide beside one `1e9` wide is read as closely as if it stood alone.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::certified::gamma;
use scx_num::eft::less_product;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};

use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// A Bezier patch about `base`.
#[derive(Clone)]
pub(super) struct LocalPatch {
    /// The span's box.
    pub(super) uv: Extent2d,
    /// The number of the span along each direction.
    pub(super) span: [usize; 2],
    /// The point the numerators are taken about, exact.
    pub(super) base: Point3,
    /// `w (S - base)`, over the unit square.
    pub(super) p: Bounded3,
    /// `w`, for a rational surface.
    pub(super) w: Option<Bounded>,
    /// How far the stored `w P` stand off the products of the control points and the weights,
    /// along an axis, at most: 0 for a surface with no weights.
    pub(super) gap: f64,
}

/// A span of each direction: its number, the number of the knot it starts at, and its ends.
pub(super) type Place = [(usize, (usize, f64, f64)); 2];

const FORM: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "a span has no active control points",
};

/// The Bezier net of the span from `knots[at]` to `knots[at + 1]` of a line of degree `p`, from
/// its `p + 1` active values, and whether every combination was a copy.
pub(super) fn blossomed(
    knots: &[f64],
    p: usize,
    at: usize,
    active: &[f64],
) -> Option<(Vec<f64>, bool)> {
    let first = at.checked_sub(p)?;
    let (lo, hi) = (*knots.get(at)?, *knots.get(at + 1)?);
    let mut exact = true;
    let mut out = Vec::with_capacity(p + 1);
    for highs in 0..=p {
        let mut d = active.to_vec();
        for level in 1..=p {
            let t = if level <= highs { hi } else { lo };
            for k in (level..=p).rev() {
                let (a, b) = (
                    *knots.get(first + k)?,
                    *knots.get(first + k + p + 1 - level)?,
                );
                let (x, y) = (*d.get(k)?, *d.get(k - 1)?);
                *d.get_mut(k)? = if t == b {
                    x
                } else if t == a {
                    y
                } else {
                    exact = false;
                    let share = (t - a) / (b - a);
                    share * x + (1.0 - share) * y
                };
            }
        }
        out.push(*d.get(p)?);
    }
    Some((out, exact))
}

impl NurbsSurface<3> {
    /// The thickness of the slab across `n` (unit) that holds the net the surface is evaluated
    /// from, `(w P) / w` of the stored `w P`, rounding counted.
    pub(super) fn thickness(&self, n: Vec3) -> f64 {
        let points = self.points().points();
        let Some(&base) = points.first() else {
            return 0.0;
        };
        let (mut lo, mut hi, mut size, mut off) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64, 0.0);
        let mut hold = |stored: &[f64; 3], w: f64| {
            let mut err = 0.0;
            let [x, y, z] = [0, 1, 2].map(|k: usize| {
                let of = |p: &[f64; 3]| p.get(k).copied().unwrap_or(f64::NAN);
                let (x, e) = less_product(of(stored), of(&base), w);
                err += e;
                x / w
            });
            let d = Vec3::new(x, y, z);
            let s = d.dot(n);
            (lo, hi, size) = (lo.min(s), hi.max(s), size.max(d.length()));
            off = f64::max(off, err / w);
        };
        match (self.weighted_points(), self.weights()) {
            (Some(stored), Some(weights)) => stored
                .points()
                .iter()
                .zip(weights.points())
                .for_each(|(h, &w)| hold(h, w)),
            _ => points.iter().for_each(|p| hold(p, 1.0)),
        }
        (hi - lo + 2.0 * (gamma(8) * size + off)) * (1.0 + gamma(8))
    }

    /// The spans' places, U-major as [`Self::bernstein_patches`] orders them.
    pub(super) fn places(&self) -> impl Iterator<Item = Place> + use<> {
        let spans = |axis: ParamAxis| -> Vec<(usize, f64, f64)> {
            let p = self.degree(axis);
            let knots = self.knots(axis);
            (p..knots.len().saturating_sub(p + 1))
                .filter_map(|i| match (knots.get(i), knots.get(i + 1)) {
                    (Some(&a), Some(&b)) if a < b => Some((i, a, b)),
                    _ => None,
                })
                .collect()
        };
        let (us, vs) = (spans(ParamAxis::U), spans(ParamAxis::V));
        us.into_iter().enumerate().flat_map(move |(iu, u)| {
            let row: Vec<Place> = vs
                .iter()
                .enumerate()
                .map(|(iv, &v)| [(iu, u), (iv, v)])
                .collect();
            row
        })
    }

    /// The patch at `place`.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Defect`] for a net that does not fit its knots.
    pub(super) fn local_patch_at(&self, place: Place) -> Result<LocalPatch> {
        let [(iu, (ku, u0, u1)), (iv, (kv, v0, v1))] = place;
        let uv = Extent2d::from_bounds(u0, v0, u1, v1).ok_or(FORM)?;
        self.local_patch(uv, [iu, iv], [ku, kv]).ok_or(FORM)
    }

    /// The patches, U-major as [`Self::bernstein_patches`] orders them (module docs).
    ///
    /// # Errors
    ///
    /// As [`Self::local_patch_at`].
    pub(super) fn local_patches(&self) -> Result<Vec<LocalPatch>> {
        self.places().map(|p| self.local_patch_at(p)).collect()
    }

    /// The patch over `b`, a box within one span of each direction: the span's, restricted.
    ///
    /// # Errors
    ///
    /// As [`Self::local_patches`]; [`NurbsSurfaceError::Defect`] for a box in no one span.
    pub(super) fn local_patch_over(&self, b: &Extent2d) -> Result<LocalPatch> {
        let find = |axis: ParamAxis, lo: f64, hi: f64| {
            let (p, knots) = (self.degree(axis), self.knots(axis));
            (p..knots.len().saturating_sub(p + 1)).find_map(|i| {
                match (knots.get(i), knots.get(i + 1)) {
                    (Some(&a), Some(&z)) if a <= lo && hi <= z && a < z => Some((i, a, z)),
                    _ => None,
                }
            })
        };
        let (ku, u0, u1) = find(ParamAxis::U, b.x_min(), b.x_max()).ok_or(FORM)?;
        let (kv, v0, v1) = find(ParamAxis::V, b.y_min(), b.y_max()).ok_or(FORM)?;
        let uv = Extent2d::from_bounds(u0, v0, u1, v1).ok_or(FORM)?;
        let whole = self.local_patch(uv, [0, 0], [ku, kv]).ok_or(FORM)?;
        if uv == *b {
            return Ok(whole);
        }
        let share = |x: f64, lo: f64, hi: f64| (x - lo) / (hi - lo);
        let (s0, s1) = (share(b.x_min(), u0, u1), share(b.x_max(), u0, u1));
        let (t0, t1) = (share(b.y_min(), v0, v1), share(b.y_max(), v0, v1));
        // two splits along each direction, each of `p` (`q`) levels of six roundings at most,
        // as an insertion's
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        let cut = |f: &Bounded| Bounded {
            f: f.f.restrict(s0, s1, t0, t1),
            err: (f.err + gamma(16 * (p + q)) * f.f.max_abs_coefficient()) * (1.0 + gamma(4))
                + f64::MIN_POSITIVE,
        };
        Ok(LocalPatch {
            uv: *b,
            p: whole.p.map(cut),
            w: whole.w.as_ref().map(cut),
            ..whole
        })
    }

    /// The patch on the span from the knots numbered `at`.
    fn local_patch(&self, uv: Extent2d, span: [usize; 2], at: [usize; 2]) -> Option<LocalPatch> {
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        let [ku, kv] = at;
        let (i0, j0) = (ku.checked_sub(p)?, kv.checked_sub(q)?);
        let mut points = Vec::with_capacity((p + 1) * (q + 1));
        for i in i0..=ku {
            for j in j0..=kv {
                let at = *self.points().get(i, j)?;
                let of = match (self.weights(), self.weighted_points()) {
                    (Some(w), Some(stored)) => Some((*stored.get(i, j)?, *w.get(i, j)?)),
                    _ => None,
                };
                points.push((at, of));
            }
        }
        let middle = |k: usize| {
            let of = |x: &([f64; 3], _)| x.0.get(k).copied().unwrap_or(f64::NAN);
            let lo = points.iter().map(of).fold(f64::INFINITY, f64::min);
            let hi = points.iter().map(of).fold(f64::NEG_INFINITY, f64::max);
            0.5 * lo + 0.5 * hi
        };
        let base = Point3::new(middle(0), middle(1), middle(2));
        // each of the values going in within `off`
        let form = |values: Vec<f64>, off: f64| -> Option<Bounded> {
            let size = values.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let mut exact = true;
            let mut along_v = Vec::with_capacity(values.len());
            for row in values.chunks(q + 1) {
                let (b, copied) = blossomed(self.knots(ParamAxis::V), q, kv, row)?;
                exact &= copied;
                along_v.extend(b);
            }
            let mut out = vec![0.0; values.len()];
            for j in 0..=q {
                let column: Vec<f64> = along_v.iter().skip(j).step_by(q + 1).copied().collect();
                let (b, copied) = blossomed(self.knots(ParamAxis::U), p, ku, &column)?;
                exact &= copied;
                for (i, x) in b.into_iter().enumerate() {
                    *out.get_mut(i * (q + 1) + j)? = x;
                }
            }
            Some(Bounded {
                f: Bernstein2::new(p, q, out).ok()?,
                err: if exact {
                    off
                } else {
                    (gamma(8 * (p + q)) * size + off) * (1.0 + gamma(4)) + f64::MIN_POSITIVE
                },
            })
        };
        let mut gap = 0.0_f64;
        let mut coordinate = |k: usize, c: f64| {
            let mut off = 0.0_f64;
            let mut moved = Vec::with_capacity(points.len());
            for (x, of) in &points {
                let x = *x.get(k)?;
                let (h, w) = match of {
                    None => (x, 1.0),
                    Some((stored, w)) => (*stored.get(k)?, *w),
                };
                if of.is_some() {
                    let (apart, err) = less_product(h, x, w);
                    gap = gap.max((apart.abs() + err) * (1.0 + gamma(2)));
                }
                let (from, err) = less_product(h, c, w);
                off = off.max(err);
                moved.push(from);
            }
            form(moved, off)
        };
        let p = Poly3::new(
            coordinate(0, base.x)?,
            coordinate(1, base.y)?,
            coordinate(2, base.z)?,
        );
        Some(LocalPatch {
            uv,
            span,
            base,
            p,
            w: if self.weights().is_none() {
                None
            } else {
                let w = points.iter().map(|x| x.1.map(|of| of.1));
                Some(form(w.collect::<Option<_>>()?, 0.0)?)
            },
            gap,
        })
    }
}

#[cfg(test)]
mod tests {
    use scx_nurbs::{Approach, KnotVector};

    use super::*;
    use crate::Net;

    /// A rational net with single, double and full knots, each patch against the surface's own
    /// points: `(base w + p) / w` at the patch's corners and inside.
    #[test]
    fn each_patch_is_the_surface_over_its_span() {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.3, 0.6, 0.6, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(3, vec![2.0, 2.0, 2.0, 2.0, 2.1, 2.7, 3.0, 3.0, 3.0, 3.0]).unwrap();
        let at = |i: usize, j: usize| {
            let (i, j) = (
                f64::from(u32::try_from(i).unwrap()),
                f64::from(u32::try_from(j).unwrap()),
            );
            (
                [i + 0.1 * j * j, 2.0 * j - 0.3 * i * i, i * j],
                1.0 + 0.1 * i + 0.05 * j,
            )
        };
        let all: Vec<_> = (0..6).flat_map(|i| (0..6).map(move |j| at(i, j))).collect();
        let s = NurbsSurface::new(
            u,
            v,
            Net::new(6, 6, all.iter().map(|x| x.0).collect()).unwrap(),
            Some(Net::new(6, 6, all.iter().map(|x| x.1).collect()).unwrap()),
        )
        .unwrap();
        let patches = s.local_patches().unwrap();
        assert_eq!(patches.len(), 9);
        for (patch, (uv, _)) in patches.iter().zip(s.bernstein_patches().unwrap()) {
            assert_eq!(patch.uv, uv);
            for (a, b) in [(0.0, 0.0), (0.25, 0.5), (0.5, 0.875), (1.0, 1.0)] {
                let at = [
                    uv.x_min() + a * (uv.x_max() - uv.x_min()),
                    uv.y_min() + b * (uv.y_max() - uv.y_min()),
                ];
                let want = Point3::from_array(s.point(at, [Approach::Below; 2]).unwrap());
                let w = patch.w.as_ref().unwrap().f.eval(a, b);
                let got = patch.base + patch.p.clone().unbounded().eval(a, b) / w;
                assert!(
                    (got - want).length() < 1e-13,
                    "{uv:?} {a} {b}: {got:?} {want:?}"
                );
            }
        }
    }
}
