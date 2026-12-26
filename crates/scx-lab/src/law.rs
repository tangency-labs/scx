// Written for solidcorex. Apache-2.0.
//! Variable-radius rounds (PF6354): a round's radius law, as SolidCraft's `type: variable`
//! fillet asks for it, and the closed-form gate on the rails it gives.
//!
//! **The law.** A case writes `round(body, edges, r0, #{ law: [[t, r], ..], smooth, start })`:
//! the radius `r0` at `t = 0`, the end of the picked edge (or open tangent chain of edges)
//! nearest the point `start`, and a station `[t, r]` for each further position, `t` rising to
//! the last at `t = 1` (SolidCraft's `radius` at 0, `mid` stations, `radius2` at 1). `t` is the
//! share of the run from that end. The radius is straight between the stations, or with
//! `smooth: true` a cubic through them with Catmull-Rom slopes (C1 at every station); two
//! stations are always straight. Both kernels are handed the same clamped B-spline
//! ([`Law::spline`], SolidCraft's `RadiusSpline::through`): scx as its blend's law from the
//! vertex nearest `start` (one ask, the chain's edges in order from that vertex), the pin
//! through its variable-fillet calls (`fillet_variable_ordered` for one edge,
//! `fillet_variable_chain_from` for a chain).
//!
//! **The rails gate** (`expect(round, #{ rails: #{ path, angle, tol } })`). On an edge where
//! two faces meet at the angle `phi` the round sits in, the ball of radius `r(s)` touches each
//! face at the foot of its centre, so each rail lies `r(s) / tan(phi / 2)` from the edge, square
//! to it at the same `s`, for any law: the feet of a varying ball are still where it touches
//! (the case-lab proposal for user cases 40 and 41). On a circular edge between a cylinder and
//! its end plane, `phi` = 90 degrees, the rails lie `r` in from the rim on the plane and `r`
//! down the wall, at the same polar angle. The case writes the edge as a [`Path`] of lines and
//! arcs from the law's start, and the angle; the gate takes each edge between a face the round
//! made and a face it did not, samples it, and for each sample measures its distance `d` to the
//! path and the share `s` of the path's length at its nearest point, wanting
//! `|d - r(s) / tan(phi / 2)|` within `tol` and the rail's own recorded accuracy. Samples whose
//! nearest point is an end of the path (the round's end caps) are not rail samples.
//!
//! What it proves: the rail edges found hold the law at 32 samples inside each edge, the ends
//! left out, to `tol` plus that edge's own accuracy (never `tol` alone). It does not certify
//! that the rails cover the whole path on both faces. A case asks for it only where every ball
//! of the law fits on both faces ([`Law::most`]), and says so where it does not
//! (`expect` reduced).

use core::f64::consts::PI;

use scx_num::fmath;

/// The most stations a law takes: SolidCraft's 2 to 100 points.
pub const MOST_STATIONS: usize = 100;

/// A round's radius law (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Law {
    /// The stations `[t, r]`, the first at `t = 0`, `t` rising to the last at `t = 1`.
    pub stations: Vec<[f64; 2]>,
    /// A cubic through the stations with Catmull-Rom slopes, else straight between them.
    pub smooth: bool,
    /// The law starts at the end of the run nearest this point.
    pub start: [f64; 3],
    /// The law runs once along the picked edges joined end to end, sharp corners and a closed
    /// loop included, each edge taking its part ([`Law::part`]) in one blend (SolidCraft's
    /// decision 103). Else several edges are one tangent chain.
    pub along: bool,
    /// Each tangent chain of the picked edges (a lone edge is one) takes the whole law by
    /// itself, from its own end nearest its law's start, all in one blend (PF7169, PF8126).
    pub each: bool,
    /// With `each`, the law of each selection's chains, one per selection the round was given
    /// (PF8126); empty: every chain takes this law.
    pub laws: Vec<Law>,
}

/// A clamped B-spline of the radius over `t` in `[0, 1]`: its degree, knots and control radii.
#[derive(Debug, Clone, PartialEq)]
pub struct Spline {
    /// 1 (straight) or 3 (smooth).
    pub degree: usize,
    /// The knots, `degree + 1` zeros first and as many ones last.
    pub knots: Vec<f64>,
    /// The control radii.
    pub radii: Vec<f64>,
}

impl Law {
    /// The law of radius `r0` at `t = 0` and the further stations `rest`.
    ///
    /// # Errors
    ///
    /// A message for a radius not finite or below zero, a position not rising strictly from
    /// above 0 to a last of 1, more than [`MOST_STATIONS`] stations, or a start point not
    /// finite.
    pub fn new(r0: f64, rest: &[[f64; 2]], smooth: bool, start: [f64; 3]) -> Result<Self, String> {
        if rest.is_empty() || rest.len() + 1 > MOST_STATIONS {
            return Err(format!(
                "round law: 1 to {} stations after t 0, not {}",
                MOST_STATIONS - 1,
                rest.len()
            ));
        }
        let mut stations = vec![[0.0, r0]];
        for &[t, r] in rest {
            let last = stations.last().map_or(0.0, |s| s[0]);
            if !(t.is_finite() && t > last && t <= 1.0) {
                return Err(format!(
                    "round law: the station at t {t} does not rise from {last} within (0, 1]"
                ));
            }
            stations.push([t, r]);
        }
        if stations.last().map(|s| s[0]) != Some(1.0) {
            return Err("round law: the last station is not at t 1".to_string());
        }
        if let Some([t, r]) = stations.iter().find(|s| !(s[1].is_finite() && s[1] >= 0.0)) {
            return Err(format!(
                "round law: the radius {r} at t {t} is not finite and at least 0"
            ));
        }
        if !start.iter().all(|x| x.is_finite()) {
            return Err("round law: the start point is not finite".to_string());
        }
        Ok(Self {
            stations,
            smooth,
            start,
            along: false,
            each: false,
            laws: Vec::new(),
        })
    }

    /// Whether the law is a cubic: smooth and through three stations or more.
    #[must_use]
    pub fn cubic(&self) -> bool {
        self.smooth && self.stations.len() >= 3
    }

    /// The B-spline both kernels are handed: SolidCraft's `RadiusSpline::through`. Straight:
    /// degree 1, a knot at each station. Smooth: degree 3, each span the Bezier
    /// `r0, r0 + m0 h / 3, r1 - m1 h / 3, r1` (`h` its width, `m` the Catmull-Rom slopes),
    /// the inner knots triple.
    #[must_use]
    pub fn spline(&self) -> Spline {
        let s = &self.stations;
        if !self.cubic() {
            let mut knots = vec![0.0];
            knots.extend(s.iter().map(|p| p[0]));
            knots.push(1.0);
            return Spline {
                degree: 1,
                knots,
                radii: s.iter().map(|p| p[1]).collect(),
            };
        }
        let n = s.len();
        let mut knots = vec![0.0; 4];
        let mut radii = vec![s.first().map_or(0.0, |p| p[1])];
        for (i, w) in s.windows(2).enumerate() {
            let &[[t0, r0], [t1, r1]] = w else { continue };
            let h = t1 - t0;
            radii.extend([
                r0 + self.slope(i) * h / 3.0,
                r1 - self.slope(i + 1) * h / 3.0,
                r1,
            ]);
            if i + 2 == n {
                knots.extend([1.0; 4]);
            } else {
                knots.extend([t1; 3]);
            }
        }
        Spline {
            degree: 3,
            knots,
            radii,
        }
    }

    /// The law's part over the shares `a` to `b` of the run, as a B-spline over `[0, 1]`: the
    /// same radii there, exactly (each span's Bezier cut by its blossom), so the parts of two
    /// edges that meet agree at their corner. A share within 1e-9 of a station is that
    /// station. None unless `0 <= a < b <= 1`.
    #[must_use]
    pub fn part(&self, a: f64, b: f64) -> Option<Spline> {
        let at = |x: f64| {
            self.stations
                .iter()
                .map(|s| s[0])
                .find(|t| (t - x).abs() <= 1e-9)
                .unwrap_or(x)
        };
        let (a, b) = (at(a), at(b));
        if !(0.0 <= a && a < b && b <= 1.0) {
            return None;
        }
        let whole = self.spline();
        let p = whole.degree;
        let mut knots = vec![0.0; p + 1];
        let mut radii: Vec<f64> = Vec::new();
        for (i, w) in self.stations.windows(2).enumerate() {
            let &[[t0, _], [t1, _]] = w else { continue };
            let (lo, hi) = (a.max(t0), b.min(t1));
            if hi <= lo {
                continue;
            }
            let control = whole.radii.get(i * p..=i * p + p)?;
            let (u0, u1) = ((lo - t0) / (t1 - t0), (hi - t0) / (t1 - t0));
            // the first control radius of a later span is the last one's end
            for j in usize::from(!radii.is_empty())..=p {
                let mut c = control.to_vec();
                for level in 0..p {
                    let u = if level < p - j { u0 } else { u1 };
                    c = c
                        .windows(2)
                        .map(|w| match w {
                            [x, y] => (1.0 - u) * x + u * y,
                            _ => f64::NAN,
                        })
                        .collect();
                }
                radii.push(*c.first()?);
            }
            if hi < b {
                knots.extend(vec![(hi - a) / (b - a); p]);
            }
        }
        knots.extend(vec![1.0; p + 1]);
        Some(Spline {
            degree: p,
            knots,
            radii,
        })
    }

    /// The Catmull-Rom slope at station `i`: across its neighbours, one-sided at an end.
    fn slope(&self, i: usize) -> f64 {
        let s = &self.stations;
        let at = |j: usize| s.get(j).copied().unwrap_or_default();
        let (a, b) = (
            at(i.saturating_sub(1)),
            at((i + 1).min(s.len().saturating_sub(1))),
        );
        (b[1] - a[1]) / (b[0] - a[0])
    }

    /// The largest radius of the law over the whole run: at a station, or inside a span of a
    /// smooth law, whose cubic can rise past both its stations.
    #[must_use]
    pub fn most(&self) -> f64 {
        let s = &self.stations;
        let mut most = s.iter().fold(0.0_f64, |m, p| m.max(p[1]));
        if !self.cubic() {
            return most;
        }
        for (i, w) in s.windows(2).enumerate() {
            let &[[t0, r0], [t1, r1]] = w else { continue };
            let h = t1 - t0;
            let (m0, m1) = (self.slope(i) * h, self.slope(i + 1) * h);
            // dr/du = 3 a u^2 + 2 b u + m0 on the span, u in [0, 1]
            let a = 2.0 * (r0 - r1) + m0 + m1;
            let b = 3.0 * (r1 - r0) - 2.0 * m0 - m1;
            let disc = b * b - 3.0 * a * m0;
            if disc < 0.0 {
                continue;
            }
            let q = -(b + disc.sqrt().copysign(b));
            // a root that is not a number (a flat or a straight span) is in no range
            for u in [q / (3.0 * a), m0 / q] {
                if u > 0.0 && u < 1.0 {
                    most = most.max(self.radius(t0 + u * h));
                }
            }
        }
        most
    }

    /// The radius at share `t` of the run (clamped to `[0, 1]`), in closed form: straight
    /// between the stations, or the cubic Hermite span with the Catmull-Rom slopes.
    #[must_use]
    pub fn radius(&self, t: f64) -> f64 {
        let t = t.clamp(0.0, 1.0);
        let s = &self.stations;
        let i = s
            .windows(2)
            .position(|w| w.get(1).is_some_and(|b| t <= b[0]))
            .unwrap_or_else(|| s.len().saturating_sub(2));
        let Some(&[[t0, r0], [t1, r1]]) = s.get(i..i + 2) else {
            return f64::NAN;
        };
        let h = t1 - t0;
        let u = (t - t0) / h;
        if !self.cubic() {
            return r0 + u * (r1 - r0);
        }
        let (m0, m1) = (self.slope(i) * h, self.slope(i + 1) * h);
        let (u2, u3) = (u * u, u * u * u);
        (2.0 * u3 - 3.0 * u2 + 1.0) * r0
            + (u3 - 2.0 * u2 + u) * m0
            + (-2.0 * u3 + 3.0 * u2) * r1
            + (u3 - u2) * m1
    }
}

/// One piece of an edge's path, in order from the law's start.
#[derive(Debug, Clone, PartialEq)]
pub enum Piece {
    /// The straight line from the first point to the second.
    Line([f64; 3], [f64; 3]),
    /// The arc about the axis through `centre` along `axis` (right-handed), from the point
    /// `from` through `sweep` degrees.
    Arc {
        /// The circle's centre.
        centre: [f64; 3],
        /// Its axis.
        axis: [f64; 3],
        /// The arc's first point.
        from: [f64; 3],
        /// Its sweep, degrees, above 0 and at most 360.
        sweep: f64,
    },
}

/// The edge a round runs along, as lines and arcs from the law's start (module docs).
pub type Path = Vec<Piece>;

/// The rails gate of a variable round (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Rails {
    /// The edge, from the law's start.
    pub path: Path,
    /// The angle between the faces the round sits in, degrees.
    pub angle: f64,
    /// The allowance (mm) beyond the rail's recorded accuracy.
    pub tol: f64,
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn scaled(a: [f64; 3], k: f64) -> [f64; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// The nearest point of a piece to `p`: its distance, the share of the piece's length at it,
/// and whether it was held at the piece's start or end.
struct Near {
    distance: f64,
    share: f64,
    at_start: bool,
    at_end: bool,
}

impl Piece {
    /// Its length.
    #[must_use]
    pub fn length(&self) -> f64 {
        match self {
            Self::Line(a, b) => norm(sub(*b, *a)),
            Self::Arc {
                centre,
                from,
                sweep,
                ..
            } => norm(sub(*from, *centre)) * sweep.to_radians(),
        }
    }

    /// Checks the piece: a line of some length, an arc with an axis, a radius, its first
    /// point square to the axis from the centre and a sweep in `(0, 360]`.
    ///
    /// # Errors
    ///
    /// A message naming what is wrong.
    pub fn check(&self) -> Result<(), String> {
        let ok = |x: &[f64; 3]| x.iter().all(|c| c.is_finite());
        match self {
            Self::Line(a, b) => {
                if !(ok(a) && ok(b) && norm(sub(*b, *a)) > 0.0) {
                    return Err("rails line: not finite, or of no length".to_string());
                }
            }
            Self::Arc {
                centre,
                axis,
                from,
                sweep,
            } => {
                let (r, n) = (sub(*from, *centre), norm(*axis));
                if !(ok(centre) && ok(axis) && ok(from) && n > 0.0 && norm(r) > 0.0) {
                    return Err("rails arc: not finite, no axis or no radius".to_string());
                }
                if dot(r, *axis).abs() > 1e-9 * norm(r) * n {
                    return Err("rails arc: its first point is not square to the axis".to_string());
                }
                if !(*sweep > 0.0 && *sweep <= 360.0) {
                    return Err(format!("rails arc: the sweep {sweep} is not in (0, 360]"));
                }
            }
        }
        Ok(())
    }

    fn near(&self, p: [f64; 3]) -> Near {
        match self {
            Self::Line(a, b) => {
                let d = sub(*b, *a);
                let u = dot(sub(p, *a), d) / dot(d, d);
                let share = u.clamp(0.0, 1.0);
                let q = [
                    a[0] + share * d[0],
                    a[1] + share * d[1],
                    a[2] + share * d[2],
                ];
                Near {
                    distance: norm(sub(p, q)),
                    share,
                    at_start: u <= 0.0,
                    at_end: u >= 1.0,
                }
            }
            Self::Arc {
                centre,
                axis,
                from,
                sweep,
            } => {
                let z = scaled(*axis, 1.0 / norm(*axis));
                let e1 = sub(*from, *centre);
                let r = norm(e1);
                let e1 = scaled(e1, 1.0 / r);
                let e2 = cross(z, e1);
                let w = sub(p, *centre);
                let mut a = fmath::atan2(dot(w, e2), dot(w, e1));
                if a < 0.0 {
                    a += 2.0 * PI;
                }
                let sw = sweep.to_radians();
                // past the sweep: the nearer end, by the angle round the far side
                let (a, at_start, at_end) = if a <= sw {
                    (a, false, false)
                } else if a - sw <= 2.0 * PI - a {
                    (sw, false, true)
                } else {
                    (0.0, true, false)
                };
                let (c, s) = (fmath::cos(a), fmath::sin(a));
                let q = [
                    centre[0] + r * (c * e1[0] + s * e2[0]),
                    centre[1] + r * (c * e1[1] + s * e2[1]),
                    centre[2] + r * (c * e1[2] + s * e2[2]),
                ];
                Near {
                    distance: norm(sub(p, q)),
                    share: a / sw,
                    at_start: at_start || a == 0.0,
                    at_end: at_end || a == sw,
                }
            }
        }
    }
}

/// How near an end of the path, along it in mm, a point still counts as the end: an end cap's
/// boundary lies in the cap's plane only to the edge's accuracy.
const PATH_END: f64 = 1e-4;

impl Rails {
    /// The path's length.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.path.iter().map(Piece::length).sum()
    }

    /// The nearest point of the path to `p`: its distance and the share of the path's length
    /// at it; none where it is an end of the path (an end cap's point, not a rail's).
    #[must_use]
    pub fn foot(&self, p: [f64; 3]) -> Option<(f64, f64)> {
        let total = self.length();
        let last = self.path.len().checked_sub(1)?;
        let mut best: Option<(f64, f64, bool)> = None;
        let mut before = 0.0;
        for (i, piece) in self.path.iter().enumerate() {
            let n = piece.near(p);
            let len = piece.length();
            let along = before + n.share * len;
            let end = (i == 0 && (n.at_start || along <= PATH_END))
                || (i == last && (n.at_end || along >= total - PATH_END));
            let s = along / total;
            before += len;
            // the nearer piece; at a joint between pieces (a tie) the one not held there
            let better = match best {
                None => true,
                Some((d, _, was_end)) => {
                    n.distance < d - 1e-12 || (n.distance <= d + 1e-12 && was_end && !end)
                }
            };
            if better {
                best = Some((n.distance, s, end));
            }
        }
        best.and_then(|(d, s, end)| (!end).then_some((d, s)))
    }

    /// How far the rail point `p` lies from where `law` puts it: `d - r(s) / tan(angle / 2)`;
    /// none where `p` is not a rail point ([`Rails::foot`]). Also the share `s`.
    #[must_use]
    pub fn miss(&self, law: &Law, p: [f64; 3]) -> Option<(f64, f64)> {
        let (d, s) = self.foot(p)?;
        let setback = law.radius(s) / fmath::tan(self.angle.to_radians() / 2.0);
        Some((d - setback, s))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn law(rest: &[[f64; 2]], smooth: bool) -> Law {
        Law::new(2.0, rest, smooth, [0.0; 3]).unwrap_or_else(|e| unreachable!("{e}"))
    }

    /// The B-spline is SolidCraft's: straight, a knot per station; smooth, triple inner knots
    /// and the Catmull-Rom Bezier points.
    #[test]
    fn splines_are_solidcrafts() {
        let s = law(&[[0.5, 3.0], [1.0, 2.0]], false).spline();
        assert_eq!(s.degree, 1);
        assert_eq!(s.knots, vec![0.0, 0.0, 0.5, 1.0, 1.0]);
        assert_eq!(s.radii, vec![2.0, 3.0, 2.0]);
        let s = law(&[[0.5, 3.0], [1.0, 2.0]], true).spline();
        assert_eq!(s.degree, 3);
        assert_eq!(
            s.knots,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0]
        );
        // slopes: 2 at 0 (one-sided), 0 at 0.5 (across), -2 at 1; h = 0.5
        let want = [2.0, 2.0 + 1.0 / 3.0, 3.0, 3.0, 3.0, 2.0 + 1.0 / 3.0, 2.0];
        assert_eq!(s.radii.len(), want.len());
        for (a, b) in s.radii.iter().zip(want) {
            assert!((a - b).abs() < 1e-15, "{a} {b}");
        }
        // two stations are straight however asked
        assert_eq!(law(&[[1.0, 3.0]], true).spline().degree, 1);
    }

    /// The closed form meets every station, is straight between them when straight, and the
    /// smooth one has the same slope on both sides of an inner station.
    #[test]
    fn radius_meets_the_stations() {
        for smooth in [false, true] {
            let l = law(&[[0.25, 4.0], [0.7, 3.0], [1.0, 2.0]], smooth);
            for [t, r] in &l.stations {
                assert!((l.radius(*t) - r).abs() < 1e-15);
            }
            let h = 1e-6;
            let (left, right) = (
                (l.radius(0.25) - l.radius(0.25 - h)) / h,
                (l.radius(0.25 + h) - l.radius(0.25)) / h,
            );
            if smooth {
                assert!((left - right).abs() < 1e-4, "{left} {right}");
            } else {
                assert!((left - 8.0).abs() < 1e-6 && (right + 1.0 / 0.45).abs() < 1e-6);
            }
        }
        assert!((law(&[[1.0, 4.0]], false).radius(0.25) - 2.5).abs() < 1e-15);
    }

    /// The largest radius: a station's when straight; inside a span when smooth, against a
    /// fine sampling of the closed form.
    #[test]
    fn the_most_is_over_every_span() {
        let four = [[0.5, 9.9], [0.75, 9.9], [1.0, 2.0]];
        assert!((law(&four, false).most() - 9.9).abs() < 1e-15);
        // a peak at the last inner station of four
        assert!((law(&[[0.5, 3.0], [0.75, 20.0], [1.0, 2.0]], false).most() - 20.0).abs() < 1e-15);
        for rest in [
            &four[..],
            &[[0.5, 3.0], [0.75, 20.0], [1.0, 2.0]],
            &[[0.25, 3.0], [1.0, 3.0]],
            &[[0.5, 3.0], [1.0, 2.0]],
            &[[0.5, 2.0], [1.0, 2.0]],
            &[[0.5, 4.0], [1.0, 6.0]],
        ] {
            let l = law(rest, true);
            let n = 100_000;
            let seen = (0..=n).fold(0.0_f64, |m, k| m.max(l.radius(f64::from(k) / f64::from(n))));
            assert!(
                l.most() >= seen - 1e-12 && l.most() - seen < 1e-6,
                "{rest:?}: {} {seen}",
                l.most()
            );
        }
        assert!(law(&four, true).most() > 10.0, "past both its stations");
    }

    /// Parts laid end to end are the law: at each span's shares, and at the corners between.
    #[test]
    fn parts_are_the_law() {
        // a spline's radius at u, by de Boor's recurrence
        let eval = |s: &Spline, u: f64| {
            let p = s.degree;
            let k = (p..s.radii.len())
                .rev()
                .find(|&i| s.knots[i] <= u && s.knots[i] < s.knots[i + 1])
                .unwrap_or(p);
            let mut d: Vec<f64> = s.radii[k - p..=k].to_vec();
            for r in 1..=p {
                for j in (r..=p).rev() {
                    let (lo, hi) = (s.knots[j + k - p], s.knots[j + 1 + k - r]);
                    let w = (u - lo) / (hi - lo);
                    d[j] = (1.0 - w) * d[j - 1] + w * d[j];
                }
            }
            d[p]
        };
        for smooth in [false, true] {
            let l = law(&[[0.25, 6.0], [0.7, 3.0], [1.0, 4.0]], smooth);
            for cuts in [
                [0.0, 0.25, 0.5, 0.75, 1.0],
                [0.0, 0.1, 0.25 + 1e-13, 0.8, 1.0],
            ] {
                for w in cuts.windows(2) {
                    let (a, b) = (w[0], w[1]);
                    let part = l.part(a, b).unwrap_or_else(|| unreachable!("{a} {b}"));
                    assert_eq!(part.knots.len(), part.radii.len() + part.degree + 1);
                    for k in 0..=40 {
                        let u = f64::from(k) / 40.0;
                        let want = l.radius(a + u * (b - a));
                        let got = eval(&part, u);
                        assert!(
                            (got - want).abs() < 1e-11,
                            "{smooth} {a} {b} {u}: {got} {want}"
                        );
                    }
                }
            }
            assert_eq!(l.part(0.0, 1.0), Some(l.spline()), "the whole law");
            assert!(l.part(0.5, 0.5).is_none() && l.part(0.2, 1.1).is_none());
        }
    }

    #[test]
    fn bad_laws_are_refused() {
        let new = |rest: &[[f64; 2]]| Law::new(2.0, rest, false, [0.0; 3]);
        assert!(new(&[]).is_err());
        assert!(new(&[[0.5, 3.0]]).is_err(), "no station at 1");
        assert!(
            new(&[[0.5, 3.0], [0.5, 2.0], [1.0, 2.0]]).is_err(),
            "not rising"
        );
        assert!(new(&[[1.0, -1.0]]).is_err());
        assert!(Law::new(f64::NAN, &[[1.0, 1.0]], false, [0.0; 3]).is_err());
        assert!(new(&[[1.0, 0.0]]).is_ok(), "a zero end closes the round");
    }

    /// Feet on a line and on an arc, a joint between them, and the ends.
    #[test]
    fn feet_on_a_path() {
        let rails = Rails {
            path: vec![
                Piece::Line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0]),
                Piece::Arc {
                    centre: [10.0, 10.0, 0.0],
                    axis: [0.0, 0.0, 1.0],
                    from: [10.0, 0.0, 0.0],
                    sweep: 90.0,
                },
            ],
            angle: 90.0,
            tol: 1e-9,
        };
        let total = 10.0 + 5.0 * PI;
        assert!((rails.length() - total).abs() < 1e-12);
        let (d, s) = rails.foot([5.0, 1.0, -2.0]).unwrap_or_default();
        assert!((d - 5.0_f64.sqrt()).abs() < 1e-12 && (s - 5.0 / total).abs() < 1e-12);
        // 45 degrees round the arc, 1 inside it
        let a = PI / 4.0;
        let p = [10.0 + 9.0 * fmath::sin(a), 10.0 - 9.0 * fmath::cos(a), 0.0];
        let (d, s) = rails.foot(p).unwrap_or_default();
        assert!((d - 1.0).abs() < 1e-12, "{d}");
        assert!((s - (10.0 + 10.0 * a) / total).abs() < 1e-12, "{s}");
        // the joint is not an end; the path's ends are
        assert!(rails.foot([10.0, 1.0, 0.0]).is_some());
        assert!(rails.foot([-1.0, 0.0, 0.0]).is_none());
        assert!(rails.foot([0.0, 0.5, 0.0]).is_none());
        assert!(rails.foot([21.0, 10.0, 0.0]).is_none());
        // a law: 2 at the start, 4 at the end, rails at r on a square edge
        let l = law(&[[1.0, 4.0]], false);
        let (m, _) = rails
            .miss(&l, [5.0, 0.0, -(2.0 + 2.0 * 5.0 / total)])
            .unwrap_or_default();
        assert!(m.abs() < 1e-12, "{m}");
    }
}
