// Written for solidcorex. Apache-2.0.
//! An arc of a conic as rational quadratic spans, every pole and every weight an interval that
//! holds the exact one.
//!
//! The rounded NURBS form of a conic is another curve: its weights carry the rounding of the
//! parameters, which grows with them (far along a turn an angle less its quarter keeps only the
//! digits the angle had), and no allowance on the poles makes up for a weight. Here nothing is
//! read off that form. A span over `[s, t]` of the conic's own parameter, `h = (t - s) / 2`, has
//! its two ends on the curve with weight 1, and between them the point where the end tangents
//! meet:
//!
//! - an ellipse (a circle): the mean of its ends over `cos^2 h`, with weight `cos h`
//!   (`cos s + cos t = 2 cos m cos h` for the middle `m`, and the sines likewise);
//! - a hyperbola's branch: the same with `cosh h`;
//! - a parabola `(a t^2, b t)`: `(a s t, b (s + t) / 2)`, with weight 1.
//!
//! `s` and `t` are the numbers themselves, their sines and cosines enclosed at any size
//! ([`scx_num::trig`]) and `t - s` enclosed with its last digit, so neither the sweep nor the
//! ends lose anything far along a turn. An ellipse is cut into spans of nominally a quarter turn or less, at
//! numbers between the edge's ends. A break is a point of the curve whatever number it is: it
//! needn't be the quarter's own.

use core::f64::consts::FRAC_PI_2;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::Point3;

use super::one_way::Triple;

/// The arc's spans.
pub(super) struct ConicSpans {
    /// The conic's centre, a parabola's vertex: the poles are given about it.
    pub(super) from: Point3,
    /// Each pole, and its weight.
    pub(super) poles: Vec<(Triple, Ivl)>,
    /// The knots of degree 2, the breaks double.
    pub(super) knots: Vec<f64>,
}

#[derive(Clone, Copy)]
enum Kind {
    Ellipse,
    Parabola,
    Hyperbola,
}

impl ConicSpans {
    /// `None` for a curve that is no conic, and for an ellipse's range of more than a few turns
    /// or so far along that its numbers don't part the quarters.
    pub(super) fn new(curve: &Curve, over: Extent1d) -> Option<Self> {
        let (kind, frame, [a, b], sense) = match curve {
            Curve::Circle(c) => {
                let r = c.radius().mm();
                (Kind::Ellipse, c.frame(), [r, r], c.sense())
            }
            Curve::Ellipse(c) => {
                let sizes = [c.semi_x().mm(), c.semi_y().mm()];
                (Kind::Ellipse, c.frame(), sizes, c.sense())
            }
            Curve::Parabola(c) => {
                let f = c.focal().mm();
                (Kind::Parabola, c.frame(), [f, 2.0 * f], c.sense())
            }
            Curve::Hyperbola(c) => {
                let sizes = [c.semi_x().mm(), c.semi_y().mm()];
                (Kind::Hyperbola, c.frame(), sizes, c.sense())
            }
            _ => return None,
        };
        let sizes = [a, b * sense.sign()];
        let breaks = match kind {
            Kind::Ellipse => quarters(over.min(), over.max())?,
            Kind::Parabola | Kind::Hyperbola => vec![over.min(), over.max()],
        };
        let first = *breaks.first()?;
        let one = Ivl::from(1.0);
        let mut knots = vec![first; 3];
        let mut poles = vec![(placed(frame, on_curve(kind, sizes, first)), one)];
        for (&s, &t) in breaks.iter().zip(breaks.iter().skip(1)) {
            let (corner, w) = corner(kind, sizes, s, t);
            poles.push((placed(frame, corner), w));
            poles.push((placed(frame, on_curve(kind, sizes, t)), one));
            knots.extend([t, t]);
        }
        knots.push(over.max());
        Some(Self {
            from: frame.origin(),
            poles,
            knots,
        })
    }
}

/// `lo`, `hi` and numbers between them that part the range into as few spans of about a quarter
/// turn or less as it takes; none past two turns.
fn quarters(lo: f64, hi: f64) -> Option<Vec<f64>> {
    let count = (1..=8_u8).find(|&n| hi - lo <= f64::from(n) * FRAC_PI_2)?;
    let mut out = vec![lo];
    out.extend((1..count).map(|k| lo + (hi - lo) * (f64::from(k) / f64::from(count))));
    out.push(hi);
    out.iter()
        .zip(out.iter().skip(1))
        .all(|(s, t)| s < t)
        .then_some(out)
}

/// The conic's point at `t`, in its axes.
fn on_curve(kind: Kind, [a, b]: [f64; 2], t: f64) -> [Ivl; 2] {
    let t = Ivl::from(t);
    let [x, y] = match kind {
        Kind::Ellipse => {
            let (s, c) = t.sin_cos();
            [c, s]
        }
        Kind::Parabola => [t.square(), t],
        Kind::Hyperbola => {
            let (s, c) = t.sinh_cosh();
            [c, s]
        }
    };
    [x.times_point(a), y.times_point(b)]
}

/// The pole between the ends of the span over `[s, t]`, in the conic's axes, and its weight.
fn corner(kind: Kind, sizes: [f64; 2], s: f64, t: f64) -> ([Ivl; 2], Ivl) {
    let half = Ivl::difference(t, s).times_point(0.5);
    let w = match kind {
        Kind::Ellipse => half.sin_cos().1,
        Kind::Hyperbola => half.sinh_cosh().1,
        Kind::Parabola => {
            let [a, b] = sizes;
            let middle = Ivl::from(s).times_point(0.5) + Ivl::from(t).times_point(0.5);
            let x = Ivl::from(s).times_point(t).times_point(a);
            return ([x, middle.times_point(b)], Ivl::from(1.0));
        }
    };
    let [[x0, y0], [x1, y1]] = [s, t].map(|t| on_curve(kind, sizes, t));
    let mean = |p: Ivl, q: Ivl| (p.times_point(0.5) + q.times_point(0.5)) / w / w;
    ([mean(x0, x1), mean(y0, y1)], w)
}

/// A point of the frame's plane, about the frame's origin.
fn placed(f: &Frame, [cx, cy]: [Ivl; 2]) -> Triple {
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    [(x.x, y.x), (x.y, y.y), (x.z, y.z)].map(|(x, y)| cx.times_point(x) + cy.times_point(y))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::{Ellipse, Hyperbola, Parabola};
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    fn spans(curve: impl Into<Curve>, lo: f64, hi: f64) -> Option<ConicSpans> {
        ConicSpans::new(&curve.into(), Extent1d::new(lo, hi).unwrap())
    }

    fn frame() -> Frame {
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// `x` holds the number whose nearest double is `near`, and is no wider than `wide`.
    #[track_caller]
    fn holds(x: Ivl, near: f64, wide: f64) {
        assert!(
            x.lo <= near.next_down() && near.next_up() <= x.hi,
            "{x:?} {near:e}"
        );
        assert!(x.hi - x.lo <= wide, "{x:?} {wide:e}");
    }

    /// One span each, against numbers taken to 150 digits. The rounded form has the first
    /// ellipse's middle weight 1.8e-13 too great for its ends', and the first hyperbola's
    /// 2.8e-14 too small, since its half-width is no double.
    #[test]
    fn a_conics_poles_and_weights_hold_the_exact_ones() {
        let ellipse = || Ellipse::new(frame(), mm(2.0), mm(1.0), Sense::Forward).unwrap();
        let hyperbola = || Hyperbola::new(frame(), mm(1.0), mm(1.0), Sense::Forward).unwrap();
        let e = spans(ellipse(), 4097.0, 4097.875).unwrap();
        let near = spans(ellipse(), 0.0, 0.875).unwrap();
        let h = spans(hyperbola(), -256.0 - 5.684_341_886_080_802e-14, 256.0).unwrap();
        let even = spans(hyperbola(), -128.0, 128.0).unwrap();
        // how wide the middle weight may be as a part of itself (a hyperbola's takes the rounding
        // of `h` times `h`), the weight, and the poles' `x` and `y` in turn
        for (got, part, w, poles) in [
            (
                e,
                1e-14,
                0.905_813_683_425_936_4,
                [
                    [1.869_543_922_567_107_8, 0.355_248_336_235_510_1],
                    [1.537_223_295_868_397_8, 0.792_469_249_478_849],
                    [0.653_034_676_248_404_6, 0.945_191_212_350_329_3],
                ],
            ),
            (
                near,
                1e-14,
                0.905_813_683_425_936_4,
                [
                    [2.0, 0.0],
                    [2.0, 0.467_730_025_452_391_8],
                    [1.281_993_716_326_650_2, 0.767_543_502_236_027_1],
                ],
            ),
            (
                h,
                5e-13,
                7.557_138_325_020_733e110,
                [
                    [7.557_138_325_020_948e110, -7.557_138_325_020_948e110],
                    [1.323_252_211_341_859_4e-111, -3.760_908_985_389_788e-125],
                    [7.557_138_325_020_518e110, 7.557_138_325_020_518e110],
                ],
            ),
            (
                even,
                5e-13,
                1.943_854_202_997_297_4e55,
                [
                    [1.943_854_202_997_297_4e55, -1.943_854_202_997_297_4e55],
                    [5.144_418_745_284_83e-56, 0.0],
                    [1.943_854_202_997_297_4e55, 1.943_854_202_997_297_4e55],
                ],
            ),
        ] {
            assert_eq!(got.poles.len(), 3);
            let weights: Vec<Ivl> = got.poles.iter().map(|(_, w)| *w).collect();
            assert_eq!([weights[0], weights[2]], [Ivl::from(1.0); 2]);
            holds(weights[1], w, part * w);
            for (([x, y, _], _), [p, q]) in got.poles.iter().zip(poles) {
                let wide = 2.0 * part * f64::abs(p).max(f64::abs(q));
                holds(*x, p, wide);
                holds(*y, q, wide);
            }
        }
    }

    /// At the bottom of the range the middle pole's `y`, three times the least double times
    /// 1e150, is apart from the first's, twice that; the rounded form has them the same.
    #[test]
    fn a_parabola_at_the_bottom_of_the_range_is_enclosed() {
        let least = f64::from_bits(1);
        let p = Parabola::new(frame(), mm(1e150), Sense::Forward).unwrap();
        let got = spans(p, least, 2.0 * least).unwrap();
        assert_eq!(got.poles.len(), 3);
        for (([x, y, _], w), y_at) in got.poles.iter().zip([2.0, 3.0, 4.0]) {
            holds(*y, y_at * (1e150 * least), 1e-148);
            // `1e150 least^2` and more, whose nearest double is 0
            assert!(x.lo <= 0.0 && 0.0 < x.hi, "{x:?}");
            assert_eq!(*w, Ivl::from(1.0));
        }
    }

    /// Quarters or less, from the edge's one end to the other; a range of many turns, and one
    /// whose numbers are too coarse to part it, have no spans.
    #[test]
    fn an_ellipse_is_cut_into_quarters_wherever_its_range_lies() {
        let e = || Ellipse::new(frame(), mm(2.0), mm(1.0), Sense::Reversed).unwrap();
        for (lo, hi, count) in [
            (0.0, FRAC_PI_2, 1),
            (1.0, 1.0 + 1e-6, 1),
            (1.0, 3.0, 2),
            (4097.0, 4103.0, 4),
        ] {
            let s = spans(e(), lo, hi).unwrap();
            assert_eq!(s.poles.len(), 2 * count + 1, "{lo} {hi}");
            assert_eq!(s.knots.len(), 2 * count + 4, "{lo} {hi}");
            assert_eq!([s.knots[0], s.knots[2 * count + 3]], [lo, hi]);
            assert!(s.poles.iter().all(|(_, w)| w.lo > 0.7), "{lo} {hi}");
        }
        assert!(spans(e(), 0.0, 13.0).is_none());
        let far = 9_007_199_254_740_992.0;
        assert!(spans(e(), far, far + 4.0).is_none());
    }
}
