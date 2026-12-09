// Written for solidcorex. Apache-2.0.
//! A segment's points and first derivatives in plain floating point, prepared once
//! (PF1618): for hot loops that read many points of one segment and need a point, not an
//! enclosure of one.
//!
//! [`Segment::point_at`] and [`Segment::derivative_at`] build the segment's interval
//! parameter on every call (an arc's two `atan2`s, interval sines and cosines) and give the
//! middle of the enclosure. [`SegmentPoints`] reads the same parameter once and evaluates it
//! by plain arithmetic, as the pin's `Seg2::point_at` does (a line `a + (b - a) t`, an arc
//! `c + r u(φ0 + sweep t)`, a curve by de Casteljau on its homogeneous points). The two agree
//! within a few units in the last place of the segment's size; nothing proved reads the
//! plain point's last bits, so a decision that needs an enclosure keeps the interval form.
//!
//! | pin (`prism/profile.rs`) | here |
//! |---|---|
//! | `Seg2::point_at` | [`SegmentPoints::point`] (its ends exact at 0 and 1) |
//! | `Seg2::start_tangent`-style derivatives by differencing | [`SegmentPoints::derivative`], each kind's exact rule |

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::MAX_BEZIER_CTRL;

use crate::Segment;
use crate::general::{ellipse_phi, sweep};

/// A segment's parameter `s` in `[0, 1]` (the one of [`Segment::point_at`]), prepared for
/// plain evaluation: [`Segment::points`].
#[derive(Debug, Clone, Copy)]
pub struct SegmentPoints {
    start: Point2,
    end: Point2,
    form: Form,
}

#[derive(Debug, Clone, Copy)]
enum Form {
    /// `a + d s`.
    Line { a: Point2, d: Vec2 },
    /// `c + ax cos φ + bx sin φ`, `φ = phi0 + sweep s`: an arc, a circle (`ax`, `bx` the radius
    /// along the axes) or an ellipse arc.
    Turn {
        c: Point2,
        ax: Vec2,
        bx: Vec2,
        phi0: f64,
        sweep: f64,
    },
    /// The Bézier of degree `n` of homogeneous points `(w_i p_i, w_i)`: a cubic, a held conic
    /// (weights `1, w, 1`) or a Bézier past degree 3 (every weight 1).
    Bezier {
        n: usize,
        h: [(Vec2, f64); MAX_BEZIER_CTRL],
    },
}

impl Segment {
    /// Its parameter prepared for plain evaluation ([`SegmentPoints`]): read once, then any
    /// number of points and derivatives at the cost of a few operations each.
    #[must_use]
    pub fn points(&self) -> SegmentPoints {
        let form = match *self {
            Self::Line { start, end } => Form::Line {
                a: start,
                d: end - start,
            },
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                // the two ends' mean radius: the middle of the interval parameter's hull of both
                let r = 0.5 * ((start - centre).length() + (end - centre).length());
                let p0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
                let p1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
                Form::Turn {
                    c: centre,
                    ax: Vec2::new(r, 0.0),
                    bx: Vec2::new(0.0, r),
                    phi0: p0,
                    sweep: sweep(p0, p1, sense),
                }
            }
            Self::Circle {
                centre,
                radius,
                seam,
                sense,
            } => Form::Turn {
                c: centre,
                ax: Vec2::new(radius, 0.0),
                bx: Vec2::new(0.0, radius),
                // the turn starts at the seam: angle 0 exactly for the seam at angle 0
                phi0: if seam == UnitVec2::X {
                    0.0
                } else {
                    fmath::atan2(seam.y, seam.x)
                },
                sweep: match sense {
                    Sense::Forward => core::f64::consts::TAU,
                    Sense::Reversed => -core::f64::consts::TAU,
                },
            },
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                let p0 = ellipse_phi(centre, major, ratio, start);
                let p1 = ellipse_phi(centre, major, ratio, end);
                Form::Turn {
                    c: centre,
                    ax: major,
                    bx: Vec2::new(-major.y * ratio, major.x * ratio),
                    phi0: p0,
                    sweep: sweep(p0, p1, sense),
                }
            }
            Self::Cubic { start, c1, c2, end } => bezier(&[start, c1, c2, end], 1.0),
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => bezier(&[start, apex, end], weight),
            Self::Bezier(b) => bezier(b.controls(), 1.0),
        };
        SegmentPoints {
            start: self.start(),
            end: self.end(),
            form,
        }
    }
}

/// The homogeneous points of the Bézier of `controls`, the second weighted `mid` (a held
/// conic's weight; 1 for a polynomial curve).
fn bezier(controls: &[Point2], mid: f64) -> Form {
    let mut h = [(Vec2::ZERO, 1.0); MAX_BEZIER_CTRL];
    for (i, (slot, q)) in h.iter_mut().zip(controls).enumerate() {
        let w = if i == 1 { mid } else { 1.0 };
        *slot = (q.to_vec() * w, w);
    }
    Form::Bezier {
        n: controls.len().saturating_sub(1).min(MAX_BEZIER_CTRL - 1),
        h,
    }
}

/// One step of de Casteljau's algorithm on homogeneous points, `a + (b - a) s` (the pin's
/// `casteljau`).
fn lerp((a, wa): (Vec2, f64), (b, wb): (Vec2, f64), s: f64) -> (Vec2, f64) {
    (a + (b - a) * s, wa + (wb - wa) * s)
}

/// De Casteljau's levels on the homogeneous points at `s` down to the last two, `(q0, q1)`:
/// the point is their step at `s`, the derivative of the homogeneous curve `n (q1 - q0)`.
fn last_two(n: usize, h: &[(Vec2, f64); MAX_BEZIER_CTRL], s: f64) -> ((Vec2, f64), (Vec2, f64)) {
    let mut q = *h;
    for level in (2..=n).rev() {
        for i in 0..level {
            if let Some(&b) = q.get(i + 1)
                && let Some(a) = q.get_mut(i)
            {
                *a = lerp(*a, b, s);
            }
        }
    }
    (q[0], q[1])
}

impl SegmentPoints {
    /// The point at `s` in `[0, 1]`: exactly the segment's start at 0 and its end at 1,
    /// elsewhere by plain arithmetic on the prepared parameter.
    #[must_use]
    pub fn point(&self, s: f64) -> Point2 {
        if s == 0.0 {
            return self.start;
        }
        if s == 1.0 {
            return self.end;
        }
        match self.form {
            Form::Line { a, d } => a + d * s,
            Form::Turn {
                c,
                ax,
                bx,
                phi0,
                sweep,
            } => {
                let (sn, cs) = fmath::sin_cos(phi0 + sweep * s);
                c + ax * cs + bx * sn
            }
            Form::Bezier { n, ref h } => {
                let (q0, q1) = last_two(n, h, s);
                let (xy, w) = lerp(q0, q1, s);
                Point2::new(xy.x / w, xy.y / w)
            }
        }
    }

    /// The derivative along it at `s` by the parameter of [`SegmentPoints::point`]: a line's
    /// direction; a turn's `sweep (bx cos φ - ax sin φ)`; a curve's by the quotient rule on
    /// its homogeneous form, `(N' - P D') / D`.
    #[must_use]
    pub fn derivative(&self, s: f64) -> Vec2 {
        match self.form {
            Form::Line { d, .. } => d,
            Form::Turn {
                ax,
                bx,
                phi0,
                sweep,
                ..
            } => {
                let (sn, cs) = fmath::sin_cos(phi0 + sweep * s);
                (bx * cs - ax * sn) * sweep
            }
            Form::Bezier { n, ref h } => {
                let (q0, q1) = last_two(n, h, s);
                let ((a, wa), (b, wb)) = (q0, q1);
                let (xy, w) = lerp(q0, q1, s);
                #[allow(clippy::cast_precision_loss, reason = "n is at most 9")]
                let k = n as f64;
                let p = Vec2::new(xy.x / w, xy.y / w);
                let v = (b - a) * k - p * ((wb - wa) * k);
                Vec2::new(v.x / w, v.y / w)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cert::Iv;
    use crate::general::Param;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn segments() -> Vec<Segment> {
        let mut out = vec![
            Segment::line(p(1.5, -2.0), p(7.25, 3.125)),
            Segment::Arc {
                centre: p(3.0, 4.0),
                start: p(8.0, 4.0),
                end: p(3.0, 9.0),
                sense: Sense::Forward,
            },
            Segment::Arc {
                centre: p(-120.0, 40.0),
                start: p(-117.0, 44.0),
                end: p(-125.0, 40.0),
                sense: Sense::Reversed,
            },
            Segment::Cubic {
                start: p(0.0, 0.0),
                c1: p(1.0, 3.0),
                c2: p(4.0, -1.0),
                end: p(6.0, 2.0),
            },
        ];
        out.push(Segment::circle(p(2.0, -1.0), 3.5, Sense::Forward));
        out.extend(Segment::circle_seamed_at(
            p(2.0, -1.0),
            3.5,
            p(0.0, 1.0),
            Sense::Reversed,
        ));
        out.extend(Segment::rational(
            p(0.0, 0.0),
            p(2.0, 5.0),
            p(4.0, 0.0),
            2.5,
        ));
        out.extend(Segment::rational(
            p(10.0, 1.0),
            p(12.0, 4.0),
            p(15.0, 1.0),
            0.4,
        ));
        out.push(Segment::ellipse(
            p(1.0, 2.0),
            Vec2::new(4.0, 3.0),
            0.5,
            [p(5.0, 5.0), p(-0.5, 4.0)],
            Sense::Forward,
        ));
        out.extend(Segment::conic(
            p(10.0, 1.0),
            p(12.0, 4.0),
            p(15.0, 1.0),
            0.4,
        ));
        out.extend(Segment::bezier(&[
            p(0.0, 0.0),
            p(1.0, 2.0),
            p(3.0, 3.0),
            p(5.0, 1.0),
            p(6.0, -2.0),
            p(8.0, 0.5),
        ]));
        out
    }

    /// The largest coordinate magnitude the segment's points and parameter are made of.
    fn size(seg: &Segment) -> f64 {
        let b = seg.bounds().expect("a box");
        [b.x_min(), b.x_max(), b.y_min(), b.y_max()]
            .iter()
            .fold(0.0_f64, |m, v| m.max(v.abs()))
    }

    #[test]
    fn plain_points_lie_on_the_interval_enclosure_within_rounding() {
        for seg in segments() {
            let par = Param::of(&seg);
            let pts = seg.points();
            let tol = 64.0 * f64::EPSILON * size(&seg);
            for k in 0..=64 {
                let s = f64::from(k) / 64.0;
                let q = pts.point(s);
                let e = par.point(Iv::exact(s));
                let off = |v: f64, iv: Iv| (iv.0.lo - v).max(v - iv.0.hi).max(0.0);
                assert!(off(q.x, e.x) <= tol, "{seg:?} {s}: {q:?} {e:?}");
                assert!(off(q.y, e.y) <= tol, "{seg:?} {s}: {q:?} {e:?}");
                let d = pts.derivative(s);
                let de = par.deriv(Iv::exact(s));
                let dt = 64.0 * f64::EPSILON * (de.x.0.hi.abs().max(de.y.0.hi.abs()) + size(&seg));
                assert!(off(d.x, de.x) <= dt, "{seg:?} {s}: {d:?} {de:?}");
                assert!(off(d.y, de.y) <= dt, "{seg:?} {s}: {d:?} {de:?}");
            }
        }
    }

    #[test]
    fn plain_ends_are_the_segments_own() {
        for seg in segments() {
            let pts = seg.points();
            assert_eq!(pts.point(0.0), seg.start(), "{seg:?}");
            assert_eq!(pts.point(1.0), seg.end(), "{seg:?}");
        }
    }
}
