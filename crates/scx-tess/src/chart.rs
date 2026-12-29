// Written for solidcorex. Apache-2.0.
//! The plane a face is triangulated in ([`Chart`]): its `uv` scaled per axis, about isometric
//! at one point, or, for a sampled lattice laid on lines divided on their own
//! ([`crate::sampled::Reads::divide`]), each axis mapped piecewise linearly through its lines
//! so each interval between two lines is as long as its iso-lines' chords across it are on average
//! ([`Warp`], PF3816). A face whose speed along one parameter varies along it tenfold (a
//! round running into a flat band a fifth of a millimetre wide) is then about isometric
//! throughout, so its Delaunay triangles join neighbouring lines, not points far apart in
//! space that one scale puts near.
//!
//! The map is one to one and increasing along each axis. Scaled, a triangulation in the chart
//! is one in `uv`. Warped it need not be: a side straight in the chart bends in `uv` at each line
//! it crosses, so three points nearly in line can run one way round in the chart and the other in
//! `uv` ([`crate::curved::refine`] joins those triangles the other way). Nothing is held to the
//! chord in the chart (every bound reads `uv` and space).

use scx_num::vector2d::Point2;

/// The plane a face is triangulated in.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Chart {
    /// `uv` scaled by `(su, sv)`.
    Scaled(f64, f64),
    /// Each axis through its own [`Warp`].
    Warped(Box<[Warp; 2]>),
}

impl Chart {
    /// Where `uv` lies in the frame.
    #[must_use]
    pub(crate) fn xy(&self, uv: Point2) -> Point2 {
        match self {
            Self::Scaled(su, sv) => Point2::new(uv.x * su, uv.y * sv),
            Self::Warped(w) => {
                let [u, v] = &**w;
                Point2::new(u.to(uv.x), v.to(uv.y))
            }
        }
    }

    /// The `uv` of `xy` in the frame: [`Chart::xy`]'s inverse.
    #[must_use]
    pub(crate) fn uv(&self, xy: Point2) -> Point2 {
        match self {
            Self::Scaled(su, sv) => Point2::new(xy.x / su, xy.y / sv),
            Self::Warped(w) => {
                let [u, v] = &**w;
                Point2::new(u.back(xy.x), v.back(xy.y))
            }
        }
    }
}

/// An increasing piecewise linear map of one parameter: `at` to `to`, each strictly
/// increasing, of one length, two at least; past either end the end piece's slope.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Warp {
    at: Vec<f64>,
    to: Vec<f64>,
}

impl Warp {
    /// The map taking each of the lines `at` (increasing) to the sum of `lengths` before it,
    /// `lengths` the length of each interval between them. An interval whose length is not
    /// finite and positive takes `scale` times its width, the face's even scale there. `None`
    /// where `at` is not strictly increasing, holds fewer than two lines, or `lengths` is not
    /// one shorter.
    pub(crate) fn of(at: Vec<f64>, lengths: &[f64], scale: f64) -> Option<Self> {
        if at.len() < 2 || lengths.len() + 1 != at.len() {
            return None;
        }
        let mut to = Vec::with_capacity(at.len());
        let mut sum = 0.0;
        to.push(sum);
        for (w, &len) in at.windows(2).zip(lengths) {
            let [a, b] = *w else { return None };
            if b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater) {
                return None;
            }
            let even = (b - a) * scale;
            sum += if len.is_finite() && len > 0.0 {
                len
            } else {
                even
            };
            to.push(sum);
        }
        let rises = to
            .windows(2)
            .all(|w| matches!(*w, [a, b] if b > a && b.is_finite()));
        rises.then_some(Self { at, to })
    }

    /// `x` mapped.
    fn to(&self, x: f64) -> f64 {
        Self::through(&self.at, &self.to, x)
    }

    /// The parameter mapped to `y`.
    fn back(&self, y: f64) -> f64 {
        Self::through(&self.to, &self.at, y)
    }

    /// `x` through the piecewise linear map from `from` to `onto`: on the piece holding it,
    /// past the ends on the end piece.
    fn through(from: &[f64], onto: &[f64], x: f64) -> f64 {
        let n = from.len();
        let i = from
            .partition_point(|&a| a <= x)
            .clamp(1, n.saturating_sub(1));
        match (from.get(i - 1), from.get(i), onto.get(i - 1), onto.get(i)) {
            (Some(&a), Some(&b), Some(&p), Some(&q)) => {
                // The lines themselves exactly, so a point on one is where its line is.
                if x == a {
                    p
                } else if x == b {
                    q
                } else {
                    p + (x - a) * (q - p) / (b - a)
                }
            }
            _ => x,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// A warp takes each line to the lengths summed before it, inverts to the bit at the lines
    /// and within rounding between them, carries on past the ends at the end slopes, and takes
    /// the even scale for an interval of no length.
    #[test]
    fn a_warp_maps_its_lines_to_their_lengths_and_back() {
        let w = Warp::of(vec![0.0, 1.0, 2.0, 3.0], &[1.26, 0.2, f64::NAN], 0.5).unwrap();
        assert_eq!(w.to(1.0), 1.26);
        assert_eq!(w.to(2.0), 1.46);
        assert_eq!(w.to(3.0), 1.96);
        assert!((w.to(1.5) - 1.36).abs() <= 1e-15);
        assert!((w.to(-1.0) + 1.26).abs() <= 1e-15);
        assert!((w.to(4.0) - 2.46).abs() <= 1e-15);
        for x in [-0.5, 0.0, 0.3, 1.0, 1.7, 2.9, 3.5] {
            assert!((w.back(w.to(x)) - x).abs() <= 1e-15, "{x}");
        }
        assert!(Warp::of(vec![0.0, 0.0], &[1.0], 1.0).is_none());
        assert!(Warp::of(vec![0.0, 1.0], &[], 1.0).is_none());
        let f = Chart::Warped(Box::new([w.clone(), w]));
        let q = Point2::new(1.5, 2.5);
        let back = f.uv(f.xy(q));
        assert!((back.x - q.x).abs() <= 1e-15 && (back.y - q.y).abs() <= 1e-15);
        let s = Chart::Scaled(2.0, 4.0);
        assert_eq!(s.xy(q), Point2::new(3.0, 10.0));
        assert_eq!(s.uv(s.xy(q)), q);
    }
}
