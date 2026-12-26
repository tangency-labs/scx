// Written for solidcorex. Apache-2.0.
//! A curve past a stretch of it in a plane: how far past the knot it is still in the plane by
//! the rounding of the points, and whether it stands on one side from there on (row `PF7486`).
//!
//! The height over a plane is a polynomial per span (over positive weights), read by its Bézier
//! coefficients. Where the curve leaves the plane slowly, the coefficients next to the knot are
//! 0 but for rounding, and the polynomial of the rounded ones may cross 0 there any number of
//! times. A small coefficient proves nothing of the span past it: heights `0, 0, -d, 3 d` dip
//! to `-d / 9` and cross the plane halfway along. So both readings here are of the height itself:
//!
//! - [`Heights::within`] encloses it over the whole stretch from the knot to a parameter, by the
//!   coefficients of the polynomial cut to that stretch: all of it is within the rounding, or
//!   nothing is said;
//! - [`parts`] takes the longest such stretch and proves the height of one strict sign over all
//!   that follows, so no return is left out.
//!
//! The rounding ([`rounding`]) is of the geometry's own width and of the coordinates the normal
//! reads: a slide along a plane square to an axis changes no height, however far it goes.

use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::bezier::{Hb, up};

const EPS: f64 = f64::EPSILON;
/// The halvings that may prove the sign of a height over a stretch.
const SIGN_DEPTH: u32 = 6;
/// The halvings that may find the stretch within the rounding: a parameter's own precision.
const REACH_DEPTH: u32 = 60;

/// How far the heights of `points` over a plane of normal `n` through `origin` may stand from the
/// true ones by the rounding of two copies of the geometry ([`rounding_of_copies`]). The size
/// is a sum over the coordinates: the width of the points in each, which a turn mixes into the
/// others, and where the normal reads a coordinate, the largest value of it and the origin's.
/// So a slide along a plane square to an axis adds nothing.
#[must_use]
pub fn rounding<'a>(
    n: Vec3,
    origin: Point3,
    points: impl IntoIterator<Item = &'a [f64; 3]>,
) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for q in points {
        for ((lo, hi), &x) in lo.iter_mut().zip(&mut hi).zip(q) {
            (*lo, *hi) = (lo.min(x), hi.max(x));
        }
    }
    let read = [(n.x, origin.x), (n.y, origin.y), (n.z, origin.z)];
    let size = read
        .into_iter()
        .zip(lo.into_iter().zip(hi))
        .map(|((n, o), (lo, hi))| {
            let read = if n == 0.0 {
                0.0
            } else {
                lo.abs().max(hi.abs()) + o.abs()
            };
            hi - lo + read
        })
        .sum();
    rounding_of_copies(size).mm()
}

/// The height of a homogeneous point over the plane through `o` of normal `z`, times its weight
/// `w`: an enclosure of the exact `z . (q - w o)`, `q` the weighted point as stored (the point
/// itself, `w = 1`, where there are no weights). `w P` rounded is not `w` times the stored `P`,
/// and the curve is the one of the stored `q`. `None` where a coordinate or the weight is not
/// finite or the weight is not positive.
#[must_use]
pub fn height((o, z): (Point3, Vec3), q: &[f64; 3], w: f64) -> Option<Ivl> {
    if !q.iter().all(|x| x.is_finite()) || !w.is_finite() || w <= 0.0 {
        return None;
    }
    let mut h = Ivl::from(0.0);
    for ((&q, o), z) in q.iter().zip([o.x, o.y, o.z]).zip([z.x, z.y, z.z]) {
        h = h + (Ivl::from(q) - Ivl::from(w) * Ivl::from(o)) * Ivl::from(z);
    }
    Some(h)
}

/// A height enclosed by `h` ([`height`]) and its weight `w`, as the homogeneous point
/// [`Heights::new`] reads.
#[must_use]
pub fn point(h: Ivl, w: f64) -> Hb {
    let mid = 0.5 * (h.lo + h.hi);
    let err = up((h.hi - mid).max(mid - h.lo));
    ([0.0, 0.0, mid, w], [0.0, 0.0, err, 0.0])
}

/// The heights of one span over a plane, times the weights: Bézier coefficients and their
/// errors, from the end where the span before it lies in the plane.
#[derive(Debug, Clone)]
pub struct Heights {
    net: Vec<[f64; 2]>,
    /// A bound below every weight.
    least: f64,
}

impl Heights {
    /// The heights of the span `net`, homogeneous points `(x, y, height, weight)`, from its low
    /// end, or its high one for `back`. `None` for a weight not proved positive.
    #[must_use]
    pub fn new(net: &[Hb], back: bool) -> Option<Self> {
        let mut least = f64::INFINITY;
        let mut out = Vec::with_capacity(net.len());
        for ([_, _, z, w], [_, _, ez, ew]) in net {
            // rounded down: a weight is no less
            let low = (w - ew).next_down();
            if !(low > 0.0 && z.is_finite() && ez.is_finite()) {
                return None;
            }
            least = least.min(low);
            out.push([*z, *ez]);
        }
        if back {
            out.reverse();
        }
        (!out.is_empty()).then_some(Self { net: out, least })
    }

    /// Whether every height from the span's start to `u` of it (in `[0, 1]`) is within `off`:
    /// each side of the comparison rounded against it.
    #[must_use]
    pub fn within(&self, u: f64, off: f64) -> bool {
        let most = (off * self.least).next_down();
        self.over(0.0, u)
            .iter()
            .all(|&[z, e]| (z.abs() + e).next_up() <= most)
    }

    /// The coefficients over `[a, b]` inside `[0, 1]`: the blossoms at `a` and `b`. A step
    /// `(1 - x) p + x q` mixes the errors as the values and rounds each product twice (`1 - x`
    /// and itself) and the sum once, so a coefficient near 0 keeps an error of its own size
    /// beside a large one far from it.
    fn over(&self, a: f64, b: f64) -> Vec<[f64; 2]> {
        let p = self.net.len().saturating_sub(1);
        if a == 0.0 && b == 1.0 {
            return self.net.clone();
        }
        let mut level = Vec::with_capacity(p + 1);
        (0..=p)
            .filter_map(|k| {
                level.clear();
                level.extend_from_slice(&self.net);
                for r in 1..=p {
                    let x = if r <= p - k { a } else { b };
                    for i in 0..=p - r {
                        let (&[v, ev], &[w, ew]) = (level.get(i)?, level.get(i + 1)?);
                        let (l, r) = ((1.0 - x) * v, x * w);
                        let mixed = (1.0 - x) * ev + x * ew;
                        *level.get_mut(i)? = [l + r, up(mixed + 3.0 * EPS * (l.abs() + r.abs()))];
                    }
                }
                level.first().copied()
            })
            .collect()
    }

    /// The end of a stretch from the start within `off`, the longest to a sixteenth of it; 0
    /// where none is found.
    #[must_use]
    pub fn reach(&self, off: f64) -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..REACH_DEPTH {
            if hi - lo <= hi / 16.0 {
                break;
            }
            let m = 0.5 * (lo + hi);
            if self.within(m, off) {
                lo = m;
            } else {
                hi = m;
            }
        }
        lo
    }

    /// The strict sign of the height all over `[a, b]` (whether above), where it is proved.
    fn sign(&self, a: f64, b: f64, depth: u32) -> Option<bool> {
        let over = self.over(a, b);
        if over.iter().all(|&[z, e]| z > e) {
            return Some(true);
        }
        if over.iter().all(|&[z, e]| z < -e) {
            return Some(false);
        }
        let m = 0.5 * (a + b);
        if depth == 0 || !(a < m && m < b) {
            return None;
        }
        let near = self.sign(a, m, depth - 1)?;
        (self.sign(m, b, depth - 1)? == near).then_some(near)
    }
}

/// The side of the plane (whether above it) on which a curve stands over `spans`, in order from
/// the knot where the span before them, in the plane, ends: from the knot on it is within `off`
/// of the plane over one stretch, and past that all of it is proved on that side. `None` where
/// it returns to the plane, never leaves it, or neither is proved.
#[must_use]
pub fn parts(spans: &[Heights], off: f64) -> Option<bool> {
    let mut side = None;
    for span in spans {
        let from = match side {
            Some(_) => 0.0,
            None if span.within(1.0, off) => continue,
            None => span.reach(off),
        };
        let here = span.sign(from, 1.0, SIGN_DEPTH)?;
        if *side.get_or_insert(here) != here {
            return None;
        }
    }
    side
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::eft::two_prod;

    fn heights(z: &[f64]) -> Heights {
        let net: Vec<Hb> = z.iter().map(|&z| ([0.0, 0.0, z, 1.0], [0.0; 4])).collect();
        Heights::new(&net, false).unwrap()
    }

    /// Rounding next to the knot, of either sign, hides no departure, slow or steep, near or
    /// large; a return past it, in the span or in the next, is no departure; nor is a curve
    /// that stays within the rounding.
    #[test]
    fn a_departure_is_the_last_meeting_with_the_plane() {
        let off = 1e-13;
        for h in [1e-3, 1.0, 1e3] {
            for n in [0.0, 2e-15, -2e-15] {
                let leaves = heights(&[n, -n, n, h]);
                assert_eq!(
                    parts(std::slice::from_ref(&leaves), off),
                    Some(true),
                    "{h:e} {n:e}"
                );
                assert_eq!(parts(&[heights(&[n, n, -n, -n, -h])], off), Some(false));
                let short = heights(&[n, -n, n, -n]);
                assert_eq!(parts(&[short.clone(), leaves.clone()], off), Some(true));
                assert_eq!(parts(&[short], off), None);
                assert_eq!(parts(&[leaves, heights(&[h, h, -4.0 * h, h])], off), None);
            }
            assert_eq!(
                parts(&[heights(&[0.0, 0.0, -h / 3.0, h])], off),
                None,
                "{h:e}"
            );
        }
    }

    /// The stretch next to the knot is enclosed whole: a height that is small at its end, or
    /// whose coefficients are, is not within the rounding where it stands off between.
    #[test]
    fn a_stretch_is_within_the_rounding_all_over() {
        let dips = heights(&[0.0, 0.0, -8e-4, 2.4e-3]);
        assert!(dips.within(1e-6, 1e-13));
        assert!(!dips.within(0.5, 1e-13));
        assert!(!dips.within(0.5, 8e-5));
    }

    /// A height that reaches past `off` by less than the sums round by is not within it: by its
    /// error, by its weight's, or by the product of `off` and the weight.
    #[test]
    fn a_height_past_the_rounding_by_a_part_of_an_ulp_is_not_within_it() {
        let one = |z: f64, e: f64, w: f64, ew: f64| {
            Heights::new(&[([0.0, 0.0, z, w], [0.0, 0.0, e, ew])], false).unwrap()
        };
        let off = 1e-13_f64;
        let ulp = off.next_up() - off;
        assert!(!one(off, 0.25 * ulp, 1.0, 0.0).within(1.0, off));
        assert!(!one(-off, 0.25 * ulp, 1.0, 0.0).within(1.0, off));
        assert!(!one(off, 0.0, 1.0, 0.25 * f64::EPSILON).within(1.0, off));
        let mut past = 0;
        for k in 1..64 {
            let w = f64::from(k) / 63.7;
            let (z, rest) = two_prod(off, w);
            // `z` is above `off w` as it is
            if rest < 0.0 {
                past += 1;
                assert!(!one(z, 0.0, w, 0.0).within(1.0, off), "{w}");
            }
        }
        assert!(past > 0);
        assert!(one(0.999 * off, 1e-4 * off, 1.0, 0.0).within(1.0, off));
    }

    /// At height 3 with weight 0.1 the stored `w z` is above `3 w` by its rounding, though
    /// `z - 3` is 0: the height of the stored point is enclosed, not that of `z`.
    #[test]
    fn a_weighted_height_is_of_the_point_as_stored() {
        let (z, w) = (3.0_f64, 0.1_f64);
        let (stored, rest) = two_prod(z, w);
        let exact = -rest;
        assert!(exact > 0.0);
        let h = height((Point3::new(0.0, 0.0, z), Vec3::Z), &[0.0, 0.0, stored], w).unwrap();
        assert!(h.lo <= exact && exact <= h.hi, "{h:?} {exact:e}");
        let ([_, _, mid, _], [_, _, err, _]) = point(h, w);
        assert!((exact - mid).abs() <= err, "{mid:e} {err:e} {exact:e}");
    }

    /// The coordinates along a plane square to an axis are not in its heights.
    #[test]
    fn a_slide_along_the_plane_adds_no_rounding() {
        let of = |n: Vec3, x: f64, o: f64| {
            rounding(
                n,
                Point3::new(o, 0.0, 0.0),
                &[[x, 1.0, 0.0], [x + 2.0, 1.0, 1.0]],
            )
        };
        let near = of(Vec3::Z, 0.0, 0.0);
        for (x, o) in [(1e9, 1e9), (1e9, 0.0), (0.0, 1e9)] {
            assert_eq!(of(Vec3::Z, x, o).to_bits(), near.to_bits());
            assert!(of(Vec3::new(0.6, 0.0, 0.8), x, o) > near);
        }
    }
}
