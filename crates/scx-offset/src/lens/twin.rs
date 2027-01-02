// Written for solidcorex. Apache-2.0.
//! The meet of two round neighbours, moved (ledger-offset-42 slice 2): a cylinder or cone `S1`
//! and a cylinder, cone or sphere `S2`, whose meet is no plane curve (a cylinder's rim cut by
//! another cylinder across it). There is no closed form for its distance from a point, so it is
//! enclosed: round `S1`'s axis, an arc of angle `Θ` holds the points `p(θ, w) = o + z w +
//! (a + k w) u(θ)` (`u` the unit direction at angle `θ` square to the axis), and `S2`'s
//! equation along each such line is a quadratic `α w² + β w + γ = 0` whose coefficients are
//! read in rounded interval arithmetic ([`Ivl`]) over the arc. Its two roots, enclosed the same
//! way, give a box holding every point of the meet over the arc, on either root. The meet's
//! distance from a box is at least the least distance from it of those boxes, the arcs halved,
//! branch and bound, until each arc's box keeps the asked distance, or one that does not is
//! small beside the box asked ([`Twin::clear`]). Near a turn of the meet (the quadratic's
//! discriminant through zero, or `α` through zero) the boxes do not shrink and nothing is
//! shown; the lens then takes the face-by-face offset.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::Round;

/// A vector of intervals.
#[derive(Clone, Copy, Debug)]
struct V3 {
    x: Ivl,
    y: Ivl,
    z: Ivl,
}

impl V3 {
    fn of(v: Vec3) -> Self {
        Self {
            x: Ivl::from(v.x),
            y: Ivl::from(v.y),
            z: Ivl::from(v.z),
        }
    }

    fn add(self, b: Self) -> Self {
        Self {
            x: self.x + b.x,
            y: self.y + b.y,
            z: self.z + b.z,
        }
    }

    fn scale(self, s: Ivl) -> Self {
        Self {
            x: self.x * s,
            y: self.y * s,
            z: self.z * s,
        }
    }

    fn dot(self, b: Self) -> Ivl {
        self.x * b.x + self.y * b.y + self.z * b.z
    }

    /// `|self|²`, each square at least 0.
    fn norm2(self) -> Ivl {
        self.x.square() + self.y.square() + self.z.square()
    }
}

/// `cos` and `sin` over the angles `[lo, hi]` (`hi - lo` at most a turn): their values at the
/// ends, with ±1 where a turning point lies inside, widened past the rounding of
/// [`scx_num::fmath::sin_cos`] (within an ulp of the value, so `4e-16` holds it).
fn cos_sin(lo: f64, hi: f64) -> (Ivl, Ivl) {
    use core::f64::consts::{FRAC_PI_2, PI, TAU};
    let (s0, c0) = scx_num::fmath::sin_cos(lo);
    let (s1, c1) = scx_num::fmath::sin_cos(hi);
    let has = |at: f64| {
        // a turning point `at + n τ` in the arc, read with a margin (wider is safe)
        let n = ((lo - at) / TAU).ceil() - 1.0;
        (0..3).any(|i| {
            let t = at + (n + f64::from(i)) * TAU;
            t >= lo - 1e-12 && t <= hi + 1e-12
        })
    };
    let span = |a: f64, b: f64, top: bool, bottom: bool| {
        let mut l = a.min(b) - 4e-16;
        let mut h = a.max(b) + 4e-16;
        if top {
            h = 1.0;
        }
        if bottom {
            l = -1.0;
        }
        Ivl::new(l.max(-1.0), h.min(1.0))
    };
    (
        span(c0, c1, has(0.0), has(PI)),
        span(s0, s1, has(FRAC_PI_2), has(-FRAC_PI_2)),
    )
}

/// The moved meet of a cylinder or cone (about the axis `z` through `o`, radius `a + k w` at
/// height `w`; `e1`, `e2` unit, square to `z` and each other) and a second round neighbour.
#[derive(Clone, Copy, Debug)]
pub(super) struct Twin {
    o: Point3,
    z: Vec3,
    e1: Vec3,
    e2: Vec3,
    a: f64,
    k: f64,
    other: Round,
}

impl Twin {
    /// The meet of `first` (a cylinder or cone) and `other`; `None` where `first` is a sphere
    /// or its axis has no square.
    pub(super) fn new(first: Round, other: Round) -> Option<Self> {
        let Round::Axial { o, z, a, k } = first else {
            return None;
        };
        let (x, y, w) = (z.x.abs(), z.y.abs(), z.z.abs());
        let least = if x <= y && x <= w {
            Vec3::X
        } else if y <= w {
            Vec3::Y
        } else {
            Vec3::Z
        };
        let e1 = z.cross(least).normalized()?.as_vec();
        let e2 = z.cross(e1).normalized()?.as_vec();
        Some(Self {
            o,
            z,
            e1,
            e2,
            a,
            k,
            other,
        })
    }

    /// A box holding every point of the meet over the angles `[lo, hi]` round the first
    /// surface's axis, as its least and greatest corners (unbounded where the arc nears a turn
    /// of the meet); one box for each root of the quadratic in `w`.
    fn boxes(self, lo: f64, hi: f64) -> [(Point3, Point3); 2] {
        let (c, s) = cos_sin(lo, hi);
        let u = V3::of(self.e1).scale(c).add(V3::of(self.e2).scale(s));
        // p(w) = A + B w
        let base = V3::of(self.o.to_vec()).add(u.scale(Ivl::from(self.a)));
        let dir = V3::of(self.z).add(u.scale(Ivl::from(self.k)));
        let (alpha, beta, gamma) = match self.other {
            Round::Ball { o, big } => {
                let v0 = base.add(V3::of(-o.to_vec()));
                (
                    dir.norm2(),
                    v0.dot(dir).times_point(2.0),
                    v0.norm2() - Ivl::from(big * big),
                )
            }
            Round::Axial { o, z, a, k } => {
                let v0 = base.add(V3::of(-o.to_vec()));
                let zz = V3::of(z);
                let (t0, tb) = (v0.dot(zz), dir.dot(zz));
                let r0 = Ivl::from(a) + t0.times_point(k);
                (
                    dir.norm2() - tb.square() - tb.square().times_point(k * k),
                    (v0.dot(dir) - t0 * tb - tb.times_point(k) * r0).times_point(2.0),
                    v0.norm2() - t0.square() - r0.square(),
                )
            }
        };
        let root = (beta.square() - (alpha * gamma).times_point(4.0)).sqrt();
        let twice = alpha.times_point(2.0);
        let minus = Ivl::from(0.0) - beta;
        [minus + root, minus - root].map(|top| {
            let w = top / twice;
            let p = base.add(dir.scale(w));
            (
                Point3::new(p.x.lo, p.y.lo, p.z.lo),
                Point3::new(p.x.hi, p.y.hi, p.z.hi),
            )
        })
    }

    /// Whether the meet is shown at least `least` from the box `[lo, hi]`: every arc's boxes
    /// keep that far (arcs halved while not), and none fails to once its boxes are within
    /// `small` (or a quarter of the box's own diagonal) across, or once it halves no further.
    /// `true` only where shown; `false` leaves the box to be halved by the caller.
    pub(super) fn clear(self, (lo, hi): (Point3, Point3), least: f64, small: f64) -> bool {
        let across = small.max(0.25 * (hi - lo).length());
        // NaN (an unbounded box) is not shown
        let shown = |bx| {
            use core::cmp::Ordering::{Equal, Greater};
            matches!(
                super::box_gap((lo, hi), bx).partial_cmp(&least),
                Some(Greater | Equal)
            )
        };
        let step = core::f64::consts::TAU / 16.0;
        let mut arcs: Vec<(f64, f64)> = (0..16)
            .map(|i| (f64::from(i) * step, f64::from(i + 1) * step))
            .collect();
        while let Some((a, b)) = arcs.pop() {
            // the widest of the arc's boxes not shown clear
            let wide = self
                .boxes(a, b)
                .into_iter()
                .filter(|&bx| !shown(bx))
                .map(|bx| (bx.1 - bx.0).length())
                .fold(None, |acc: Option<f64>, w| {
                    Some(acc.map_or(w, |m| m.max(w)))
                });
            let Some(wide) = wide else {
                continue;
            };
            let mid = 0.5 * (a + b);
            if wide <= across || !(a < mid && mid < b) {
                return false;
            }
            arcs.push((a, mid));
            arcs.push((mid, b));
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The meet of the vertical cylinder of radius 10 about the origin and the cylinder of
    /// radius 30 along `y` about `(0, ·, -8)`: `z = -8 ± √(900 - x²)` over the circle. Against
    /// a brute force (20 000 points of each branch, within 1.3e-6 of the curve): from a point,
    /// shown clear of `truth - 1e-3` and never of `truth + 2e-6`; a box about a point of the
    /// meet never clear; and the interval cosine and sine hold every sampled value.
    #[test]
    fn two_cylinders_meet_is_kept_off_soundly() {
        let first = Round::Axial {
            o: Point3::ORIGIN,
            z: Vec3::Z,
            a: 10.0,
            k: 0.0,
        };
        let other = Round::Axial {
            o: Point3::new(0.0, 0.0, -8.0),
            z: Vec3::Y,
            a: 30.0,
            k: 0.0,
        };
        let twin = Twin::new(first, other).unwrap();
        let curve = |t: f64, up: f64| {
            let (s, c) = scx_num::fmath::sin_cos(t);
            let (x, y) = (10.0 * c, 10.0 * s);
            Point3::new(x, y, -8.0 + up * (900.0 - x * x).sqrt())
        };
        let brute = |p: Point3| {
            (0..20_000)
                .flat_map(|i| {
                    let t = f64::from(i) * core::f64::consts::TAU / 20_000.0;
                    [curve(t, 1.0), curve(t, -1.0)]
                })
                .map(|q| (q - p).length())
                .fold(f64::INFINITY, f64::min)
        };
        for p in [
            Point3::new(12.0, 1.0, 21.0),
            Point3::new(-7.0, 2.0, 24.0),
            Point3::new(0.0, 0.0, 22.0),
            Point3::new(3.0, -9.0, 15.0),
        ] {
            let truth = brute(p);
            assert!(twin.clear((p, p), truth - 1e-3, 1e-6), "{p:?} {truth}");
            assert!(!twin.clear((p, p), truth + 2e-6, 1e-6), "{p:?} {truth}");
        }
        let on = curve(0.7, 1.0);
        let d = Vec3::new(0.01, 0.01, 0.01);
        assert!(!twin.clear((on - d, on + d), 1e-9, 1e-6));
        for (lo, hi) in [(0.3, 1.9), (-0.5, 0.5), (2.0, 5.0), (6.0, 6.5)] {
            let (c, s) = cos_sin(lo, hi);
            for i in 0..=100 {
                let t = lo + (hi - lo) * f64::from(i) / 100.0;
                let (sn, co) = scx_num::fmath::sin_cos(t);
                assert!(c.lo <= co && co <= c.hi && s.lo <= sn && sn <= s.hi, "{t}");
            }
        }
    }
}
