// Written for solidcorex. Apache-2.0.
//! The way from a point of the curve into a stated end's proved disc, along which there is no
//! other curve (row PF7109).
//!
//! A curve that passes a stated end by ([`super::stated_node`]) is joined to it from outside the
//! disc where the two surfaces are proved within the resolution of each other
//! ([`TouchEnd::held`]). That they are near each other along the join does not say which curve it
//! joins: here one curve alone is proved to run from the point to the disc.
//!
//! Over `a`'s tangent plane at the point, `r` along the chord to a point of the curve in the disc
//! and `s` across it, the heights differ by `f(r, s)`, whose gradient at the point is that of `b`'s
//! tangent plane and whose Hessian is the surfaces' relative second form, enclosed over everything
//! about the point that the strip `0 <= r <= long`, `|s| <= wide` holds. Where `f` has opposite
//! signs along the strip's two sides, and `df/ds` none but one over all of it, each `r` has one
//! zero of `f`: one curve, a graph over `r`, from the point to the strip's far end, and none
//! beside it. Along the chord the curve stands off by a quarter of what it leaves its tangent by.

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::super::sampled::turn;
use super::{TouchEnd, ball_box, chart_box, hessian_in_pieces, in_charts, pieces};

/// A strip over the tangent plane at a point of the curve, its far end inside a stated end's disc,
/// that one curve alone runs along (module docs).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Strip {
    /// The point it starts at.
    from: Point3,
    /// Along the chord, and across it in the tangent plane.
    dirs: [Vec3; 2],
    long: f64,
    pub(crate) wide: f64,
    /// The uv boxes the proof was made over: they hold every point over the strip of the two sheets
    /// it is proved on, and no other sheet that comes back over it.
    charts: [Extent2d; 2],
}

/// How many parts of the strip's length its sides are read over, so that `f`'s slope along it and
/// its bend, which take back each other's part along a chord, are read at nearly one place.
const PARTS: u32 = 16;

/// The rounding of points of the size of `p`, the march's own allowance.
fn rounding(p: Point3) -> f64 {
    1024.0 * f64::EPSILON * p.max_dimension()
}

/// The largest size a unit vector's `w^T h w` may have.
fn most([m11, m12, m22]: [Ivl; 3]) -> f64 {
    let [m11, m12, m22] = [m11, m12, m22].map(|m| Ivl::from(m.mag()));
    (m11 + m12).hi.max((m12 + m22).hi)
}

impl Strip {
    /// The strip from the curve's point at `uv` on the two surfaces towards `inside`, a point of the
    /// curve in the disc of the end `t`, as far as into the disc; `None` where none is proved.
    pub(crate) fn into_disc(
        [a, b]: [&Surface; 2],
        t: &TouchEnd,
        uv: [Point2; 2],
        inside: Point3,
    ) -> Option<Self> {
        let (ta, tb) = (turn(a, uv[0])?, turn(b, uv[1])?);
        let n = ta.n;
        let chord = inside - ta.p;
        let w = Vec3::from((chord - n * chord.dot(n)).normalized()?);
        let q = n.cross(w);
        let round = rounding(ta.p);
        let to = t.point - ta.p;
        let (ahead, aside) = (to.dot(w), to.dot(q));
        // where the chord comes within `r` of the end
        let entry = |r: f64| {
            let x = r * r - aside * aside;
            (r > 0.0 && x > 0.0)
                .then(|| ahead - x.sqrt())
                .filter(|x| *x > 0.0)
        };
        // f's gradient at the point: b's tangent plane over a's, its height's slope with the sign
        // turned; each within the rounding of the unit normals
        let up = Ivl::from(tb.n.dot(n));
        if up.lo <= 0.0 && up.hi >= 0.0 {
            return None;
        }
        let eps = Ivl {
            lo: -16.0 * f64::EPSILON,
            hi: 16.0 * f64::EPSILON,
        };
        let slope = |e: Vec3| (Ivl::from(tb.n.dot(e)) + eps) / (up + eps);
        let (gw, gq) = (slope(w), slope(q));
        let off = (ta.p - tb.p).length() + round;
        let frame = [w, q, n];
        let g = gq.mid().abs();
        // the forms and their difference within `d` of the point, in pieces
        // over boxes proved to hold all of either surface there
        let forms = |d: f64| {
            let (ca, cb) = (
                chart_box(a, uv[0], d, frame)?,
                chart_box(b, uv[1], d, frame)?,
            );
            let (ba, bb) = (ca.over, cb.over);
            let at = |s: &Surface, uv: Point2| {
                hessian_in_pieces(s, ball_box(s, uv, round)?, [1; 2], frame).map(most)
            };
            // the form's own part across the arm, as the slope at the point shows it
            let least = g / ahead;
            // perf: up to `super::PIECES` enclosures a parameter of each surface.
            let na = pieces(&ta, ba, at(a, uv[0])?, least);
            let nb = pieces(&tb, bb, at(b, uv[1])?, least);
            let ha = hessian_in_pieces(a, ba, na, frame)?;
            let hb = hessian_in_pieces(b, bb, nb, frame)?;
            let h = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
            Some((ha, hb, h, [ca.holds, cb.holds]))
        };
        let half = Ivl::from(0.5);
        let part = |long: f64, i: u32| Ivl {
            lo: long * (f64::from(i) / f64::from(PARTS)),
            hi: long * (f64::from(i + 1) / f64::from(PARTS)),
        };
        // How wide: twice what the curve stands off the chord by, and enough to hold the way from
        // the point to the end, which lies `aside` of the chord; a guess that the enclosures over
        // the strip then prove or do not.
        let long = entry(t.held)?;
        let (_, _, [ww, wq, _], _) = forms(1.25 * long)?;
        let least = g - long * wq.mag();
        if least <= 0.0 {
            return None;
        }
        let bend = (0..PARTS).fold(0.0_f64, |m, i| {
            let r = part(long, i);
            m.max((r * (gw + half * r * ww)).mag())
        });
        let stands = (bend + 2.0 * off) / least;
        let wide = (2.0 * stands).max(aside.abs() * long / ahead + stands);
        let long = entry(t.held - wide)?;
        let d = (long * long + wide * wide).sqrt();
        let (ha, hb, [ww, wq, qq], charts) = forms(1.25 * d)?;
        // the points over the strip are within the reach the forms hold over
        let tall = 0.5 * most(ha).max(most(hb)) * d * d + (gw.mag() + gq.mag()) * d + 2.0 * off;
        // and b's foot, `off` aside of the point at most, leaves its box over the strip
        if tall > 0.75 * d || off > 0.25 * d {
            return None;
        }
        // b's foot stands `off` from a's: what that moves its height and slope at the point by
        let shift = most(hb) * off;
        let shift = Ivl {
            lo: -shift,
            hi: shift,
        };
        let gap = Ivl {
            lo: -2.0 * off,
            hi: 2.0 * off,
        };
        let (gw, gq) = (gw + shift, gq + shift);
        let s = Ivl {
            lo: -wide,
            hi: wide,
        };
        let side = |r: Ivl, s: f64| {
            let s = Ivl::from(s);
            gap + r * (gw + half * r * ww) + s * (gq + r * wq) + half * s * s * qq
        };
        let one = |sign: f64| {
            (0..PARTS).all(|i| {
                let r = part(long, i);
                let sign = Ivl::from(sign);
                (sign * (gq + r * wq + s * qq)).lo > 0.0
                    && (sign * side(r, wide)).lo > 0.0
                    && (sign * side(r, -wide)).hi < 0.0
            })
        };
        // the far end, whatever its height, inside the disc
        let far = [wide, -wide].map(|s| (w * long + q * s - to).length());
        let far = far[0].max(far[1]) + tall + round;
        (far <= t.held && (one(1.0) || one(-1.0))).then_some(Self {
            from: ta.p,
            dirs: [w, q],
            long,
            wide,
            charts,
        })
    }

    /// The point of the curve it starts at.
    pub(crate) const fn start(&self) -> Point3 {
        self.from
    }

    /// Whether `p`, the point of both surfaces at `uv`, is on the one curve there: over the strip by
    /// more than the rounding, and at both surfaces on the sheet the strip is proved on.
    pub(crate) fn holds(&self, surfaces: [&Surface; 2], uv: [Point2; 2], p: Point3) -> bool {
        let round = rounding(self.from);
        let [w, q] = self.dirs;
        let d = p - self.from;
        (round..=self.long - round).contains(&d.dot(w))
            && d.dot(q).abs() <= self.wide - round
            && in_charts(surfaces, &self.charts, uv)
    }

    /// Whether the cubic of control points `c` lies, all of it, over this strip or inside the disc
    /// of `t`: halved until each part's control points, whose hull holds it, are in one of the two.
    /// The two overlap by as little as the strip is wide (3e-7 mm at d 49.9 round 7, row PF7109),
    /// so a part across the disc's rim is halved down to the points' rounding before it is given up.
    // perf: only the part across the rim is halved on, once a level: 30 levels at most.
    pub(crate) fn covers(&self, t: &TouchEnd, c: [Point3; 4]) -> bool {
        let round = rounding(self.from);
        let [w, q] = self.dirs;
        let over = |p: &Point3| {
            let d = *p - self.from;
            (-round..=self.long).contains(&d.dot(w)) && d.dot(q).abs() <= self.wide
        };
        let held = |p: &Point3| (*p - t.point).length() + round <= t.held;
        let mut left = vec![c];
        while let Some(c) = left.pop() {
            if c.iter().all(over) || c.iter().all(held) {
                continue;
            }
            let [p0, p1, p2, p3] = c;
            if (p3 - p0).length() <= 4.0 * round {
                return false;
            }
            let mid = |p: Point3, q: Point3| p + (q - p) * 0.5;
            let (a, m, z) = (mid(p0, p1), mid(p1, p2), mid(p2, p3));
            let (b, y) = (mid(a, m), mid(m, z));
            let x = mid(b, y);
            left.extend([[p0, a, b, x], [x, y, z, p3]]);
        }
        true
    }
}
