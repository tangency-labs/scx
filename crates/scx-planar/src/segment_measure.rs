// Written for solidcorex. Apache-2.0.
//! A segment's box, its parts and its length (research 95 B15, B17, B22): what SolidCraft's
//! `Seg2Geom::bounds`, sheet metal's `Seg::split_at` and `Seg::length` give, read on the checked
//! [`Segment`].
//!
//! | pin | scx | difference |
//! |---|---|---|
//! | `Seg2Geom::bounds` (a curve's 1e-3 polyline) | [`Segment::bounds`] | a box proved to hold the curve: a conic's own extremes, a curve's control points |
//! | `Seg::split_at(t)` (sheet metal) | [`Segment::split_at`], [`Segment::part`] | same kind; a circle's part is an arc |
//! | `Seg2Geom::length` (16 x 5 Gauss-Legendre), `Seg::length(tol) -> Measure` | [`Segment::length`] | an enclosure, not a bare number |

use core::convert::Infallible;
use core::f64::consts::{FRAC_PI_2, TAU};

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};

use crate::Segment;
use crate::cert::{IP, Iv};
use crate::ellipse_arc::EllipseArc2;
use crate::region::{Loop, Place, Polycurve, Region};

/// The most pieces [`Segment::length`] halves a curve into (sheet metal's `MAX_LENGTH_PIECES`).
const MAX_LENGTH_PIECES: usize = 1 << 12;

impl Segment {
    /// A box that holds it, ends included: a line's ends; an arc's, a circle's or an
    /// ellipse arc's ends and the extremes its turn passes ([`EllipseArc2::bounding_box`],
    /// widened outward); a cubic's, a hyperbola's and a Bezier's control points (each lies in
    /// its control polygon's convex hull; a hyperbola's weights are positive). `None` where a
    /// number is not finite. The pin's `Seg2Geom::bounds` boxes a 1e-3 polyline of a curve,
    /// which can cut a bulge short; this one is never smaller than the curve.
    #[must_use]
    pub fn bounds(&self) -> Option<Extent2d> {
        let mut hull = Hull2d::EMPTY;
        let mut add = |p: Point2| {
            hull.add(p);
            p.is_finite()
        };
        let finite = add(self.start()) & add(self.end());
        let rest = match *self {
            Self::Line { .. } => true,
            Self::Arc { .. } | Self::Circle { .. } | Self::Ellipse { .. } => {
                let (centre, major, ratio, phi0, sweep) = self.conic_turn()?;
                let (from, turn) = if sweep < 0.0 {
                    (phi0 + sweep, -sweep)
                } else {
                    (phi0, sweep)
                };
                let arc =
                    EllipseArc2::from_sweep(centre, major, ratio, from, turn.min(TAU)).ok()?;
                hull.add_extent(arc.bounding_box()?);
                true
            }
            Self::Cubic { c1, c2, .. } => add(c1) & add(c2),
            Self::Conic { apex, .. } => add(apex),
            Self::Bezier(b) => b.controls().iter().fold(true, |ok, &p| ok & add(p)),
        };
        if finite && rest { hull.finish() } else { None }
    }

    /// Boxes that hold its points and its derivatives at every parameter of `[a, b]`, within
    /// `[0, 1]`, by the parameter of [`Segment::point_at`]. Rounded outward: a proof may rest on
    /// them. A turn's are of the one circle or ellipse [`Segment::point_at`] reads.
    #[must_use]
    pub fn enclose_over(&self, a: f64, b: f64) -> (Point2<Ivl>, Vec2<Ivl>) {
        let param = crate::general::Param::of(self);
        let p = param.enclose(a, b);
        let d = param.deriv(Iv(Ivl::new(a, b)));
        (Point2::new(p.x.0, p.y.0), Vec2::new(d.x.0, d.y.0))
    }

    /// It cut at `s`, strictly inside `(0, 1)`, into the piece before and the piece after,
    /// meeting at the one point [`crate::SegmentPoints::point`] gives for `s`; each piece is of
    /// its kind (a circle's are arcs). `None` for an `s` outside, or where a piece cannot be made
    /// (a number not finite). Sheet metal's `Seg::split_at`.
    #[must_use]
    pub fn split_at(&self, s: f64) -> Option<(Self, Self)> {
        if !(s > 0.0 && s < 1.0) {
            return None;
        }
        Some((self.part(0.0, s)?, self.part(s, 1.0)?))
    }

    /// The piece over `[s0, s1]` of [`Segment::point_at`]'s parameter, `0 <= s0 < s1 <= 1`,
    /// of the same kind (a circle's proper part is an arc), its ends the plain points
    /// [`crate::SegmentPoints::point`] gives (the given ends at 0 and 1; within a few units in
    /// the last place of the segment's size of `point_at`'s interval middle): a line's
    /// sub-line; an arc's or an ellipse arc's sub-arc on the same carrier; a cubic's and a
    /// Bezier's de Casteljau sub-curve; a held conic's by [`crate::profiles::part`] (its
    /// homogeneous controls put back in standard form; a part whose weight rounds to 1 is its
    /// parabola's cubic). The whole range is the segment itself. `None` for a range outside or
    /// empty, or a conic piece so short its ends round to one point.
    /// SolidCraft's `Seg2Geom::part` and `split_at` (which clamp a cut to 1e-9 from an end).
    #[must_use]
    pub fn part(&self, s0: f64, s1: f64) -> Option<Self> {
        if !(0.0 <= s0 && s0 < s1 && s1 <= 1.0) {
            return None;
        }
        if s0 == 0.0 && s1 == 1.0 {
            return Some(*self);
        }
        // the plain points (exact at 0 and 1), as the pin's `Seg2::point_at` gives them, the
        // parameter read once for both ends (PF2583): no proof reads a piece end's last bits
        let pts = self.points();
        let (a, b) = (pts.point(s0), pts.point(s1));
        if !(a.is_finite() && b.is_finite()) {
            return None;
        }
        let piece = match *self {
            Self::Line { .. } => Self::line(a, b),
            Self::Arc { centre, sense, .. } | Self::Circle { centre, sense, .. } => {
                Self::arc(centre, a, b, sense)
            }
            Self::Ellipse {
                centre,
                major,
                ratio,
                sense,
                ..
            } => Self::ellipse(centre, major, ratio, [a, b], sense),
            Self::Cubic { start, c1, c2, end } => {
                match scx_profile::sub_bezier(&[start, c1, c2, end], s0, s1)[..] {
                    [_, q1, q2, _] => Self::cubic(a, q1, q2, b),
                    _ => return None,
                }
            }
            // the one subdivision of a held conic ([`crate::profiles::part`]), its ends put at
            // the plain points: a part whose weight rounds to 1 is its parabola
            Self::Conic { .. } => match crate::profiles::part(self, s0, s1) {
                Self::Conic { apex, weight, .. } => Self::Conic {
                    start: a,
                    apex,
                    end: b,
                    weight,
                },
                Self::Cubic { c1, c2, .. } => Self::cubic(a, c1, c2, b),
                _ => return None,
            },
            Self::Bezier(bz) => {
                let mut q = scx_profile::sub_bezier(bz.controls(), s0, s1);
                if let Some(f) = q.first_mut() {
                    *f = a;
                }
                if let Some(l) = q.last_mut() {
                    *l = b;
                }
                Self::bezier(&q)?
            }
        };
        // A conic piece is read back from its ends: one so short that they round together
        // (or past each other) would read as a whole turn. Its turn must be the share of the
        // segment's it stands for (the pin clamps a cut to `MIN_SPLIT` from an end instead,
        // whose ends can still round together).
        if let (Some(whole), Some(got)) = (self.conic_turn(), piece.conic_turn()) {
            let want = whole.4 * (s1 - s0);
            let close = (got.4 - want).abs() < core::f64::consts::PI;
            if !close {
                return None;
            }
        }
        Some(piece)
    }

    /// An enclosure of its length, as narrow as `tol` where the work allows: a line's, an
    /// arc's and a circle's in closed form (rounding and the arc's two radii included); a
    /// cubic's, a hyperbola's and a Bezier's between the sums of its pieces' chords and of
    /// their control polygons (a convex hull holds each piece, so its length lies between),
    /// an ellipse arc's the same over its quarter-turn pieces read as rational quadratics;
    /// the pieces halved evenly until the sums meet within `tol` or there are
    /// `MAX_LENGTH_PIECES` of them. `None` where a number is not finite. Sheet metal's
    /// `Seg::length` (the same bounds); the pin's `Seg2Geom::length` gives a Gauss-Legendre
    /// number with no bound.
    #[must_use]
    pub fn length(&self, tol: f64) -> Option<Extent1d> {
        let around = |l: f64, within: f64| Extent1d::new(l - within, l + within);
        match *self {
            Self::Line { start, end } => {
                let l = start.distance(end);
                around(l, gamma(4) * l)
            }
            Self::Arc {
                centre, start, end, ..
            } => {
                let (_, _, _, _, sweep) = self.conic_turn()?;
                let (ru, rv) = (start.distance(centre), end.distance(centre));
                let l = 0.5 * (ru + rv) * sweep.abs();
                around(l, gamma(16) * l + 0.5 * (ru - rv).abs() * sweep.abs())
            }
            Self::Circle { radius, .. } => {
                let l = TAU * radius;
                around(l, gamma(8) * l)
            }
            Self::Ellipse { .. } => {
                let (_, _, _, _, sweep) = self.conic_turn()?;
                // quarter turns or less, so each piece's control triangle is proper
                let n = (sweep.abs() / FRAC_PI_2).ceil().max(1.0);
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let k = n as usize;
                let mut pieces = Vec::with_capacity(k);
                for i in 0..k {
                    #[allow(clippy::cast_precision_loss, reason = "k is at most 5")]
                    let (s0, s1) = (i as f64 / n, (i + 1) as f64 / n);
                    pieces.push(self.part(s0, s1.min(1.0))?);
                }
                length_by_halving(pieces, tol, 2)
            }
            Self::Cubic { .. } => length_by_halving(vec![*self], tol, 3),
            Self::Conic { .. } => length_by_halving(vec![*self], tol, 2),
            Self::Bezier(b) => length_by_halving(vec![*self], tol, b.degree()),
        }
    }

    /// An arc's, a circle's or an ellipse arc's carrier and turn: centre, major semi-axis,
    /// minor over major (at most 1), the angle at its start and its signed sweep, by the
    /// parameter `c + M cos phi + ratio M_perp sin phi`. `None` for any other kind, or an
    /// ellipse whose axes do not make one.
    pub(crate) fn conic_turn(&self) -> Option<(Point2, Vec2, f64, f64, f64)> {
        match *self {
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = start.distance(centre).max(end.distance(centre));
                let p0 = scx_num::fmath::atan2(start.y - centre.y, start.x - centre.x);
                let p1 = scx_num::fmath::atan2(end.y - centre.y, end.x - centre.x);
                Some((
                    centre,
                    Vec2::new(r, 0.0),
                    1.0,
                    p0,
                    crate::general::sweep(p0, p1, sense),
                ))
            }
            Self::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let r = radius.max(self.start().distance(centre));
                let from = if seam == UnitVec2::X {
                    0.0
                } else {
                    scx_num::fmath::atan2(seam.y, seam.x)
                };
                Some((centre, Vec2::new(r, 0.0), 1.0, from, sense.sign() * TAU))
            }
            Self::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let (p0, sweep) = self.ellipse_angles()?;
                if ratio <= 1.0 {
                    Some((centre, major, ratio, p0, sweep))
                } else {
                    // the longer axis is the minor one: M' = ratio M_perp at phi - pi / 2
                    Some((
                        centre,
                        major.perp() * ratio,
                        1.0 / ratio,
                        p0 - FRAC_PI_2,
                        sweep,
                    ))
                }
            }
            _ => None,
        }
    }

    /// Its chord and its control polygon's length, for [`Segment::length`]'s halving: an
    /// ellipse piece of a quarter turn or less by its rational quadratic's control triangle.
    fn chord_and_polygon(&self) -> Option<(f64, f64)> {
        let chord = self.start().distance(self.end());
        let polygon = |q: &[Point2]| -> f64 {
            q.iter()
                .zip(q.iter().skip(1))
                .map(|(a, b)| a.distance(*b))
                .sum()
        };
        let poly = match *self {
            Self::Cubic { start, c1, c2, end } => polygon(&[start, c1, c2, end]),
            Self::Conic {
                start, apex, end, ..
            } => polygon(&[start, apex, end]),
            Self::Bezier(b) => polygon(b.controls()),
            Self::Ellipse { .. } => {
                let (c, major, ratio, p0, sweep) = self.conic_turn()?;
                let h = 0.5 * sweep;
                let (sm, cm) = scx_num::fmath::sin_cos(p0 + h);
                let k = 1.0 / scx_num::fmath::sin_cos(h).1;
                let apex = c + major * (cm * k) + major.perp() * (ratio * sm * k);
                polygon(&[self.start(), apex, self.end()])
            }
            _ => chord,
        };
        Some((chord, poly))
    }
}

/// The length enclosure of `pieces` (each a curve of degree `degree`), halving each until
/// the sums of chords and control polygons meet within `tol`.
fn length_by_halving(mut pieces: Vec<Segment>, tol: f64, degree: usize) -> Option<Extent1d> {
    let far = pieces
        .iter()
        .filter_map(Segment::bounds)
        .map(|b| {
            b.min()
                .to_vec()
                .max_dimension()
                .max(b.max().to_vec().max_dimension())
        })
        .fold(0.0_f64, f64::max);
    let mut depth = 0usize;
    loop {
        let (mut lo, mut hi) = (0.0, 0.0);
        for p in &pieces {
            let (a, b) = p.chord_and_polygon()?;
            lo += a;
            hi += b;
        }
        // Every level of halving rounds each control point within a few units of the
        // furthest coordinate; every edge of every piece's polygon moves by twice that
        // (sheet metal's bound).
        let level = gamma(4 * (depth + 1) * (degree + 2));
        #[allow(clippy::cast_precision_loss, reason = "counts below 2^13")]
        let rounding =
            gamma(2 * degree + 8) * hi + pieces.len() as f64 * 2.0 * degree as f64 * level * far;
        if !(hi - lo).is_finite() {
            return None;
        }
        if hi - lo <= tol || pieces.len() >= MAX_LENGTH_PIECES {
            return Extent1d::new((lo - rounding).max(0.0), hi + rounding);
        }
        let mut next = Vec::with_capacity(2 * pieces.len());
        for p in &pieces {
            match p.split_at(0.5) {
                Some((a, b)) => {
                    next.push(a);
                    next.push(b);
                }
                None => next.push(*p),
            }
        }
        pieces = next;
        depth += 1;
    }
}

/// The most pieces [`Segment::polyline`] cuts a segment into (SolidCraft's 4096).
pub const MAX_POLYLINE_PIECES: usize = 4096;

impl Segment {
    /// How many equal steps of its parameter keep every chord within `tol` of it, unrounded,
    /// with no floor or cap (SolidCraft's `Seg2Geom::chords`): a line's 1; an arc's and a
    /// circle's by the chord's bulge (`sweep / (2 acos(1 - tol / r))`); the others by
    /// `sqrt(D2 / (8 tol))`, a chord over a step `h` straying at most `h^2 D2 / 8` where `D2`
    /// bounds the second derivative: a cubic's and a Bezier's from their controls' second
    /// differences (Wang's bound, the pin's), an ellipse arc's `|major| sweep^2`, a
    /// hyperbola's from the enclosures of its second derivative over 16 pieces (the pin's
    /// conic rule is not a bound for a rational curve). `None` for a `tol` not above 0 or a
    /// count not finite.
    #[must_use]
    pub fn chord_count(&self, tol: f64) -> Option<f64> {
        if !(tol > 0.0 && tol.is_finite()) {
            return None;
        }
        let bound = |d2: f64| (d2 / (8.0 * tol)).sqrt();
        let second = |q: &[Point2]| -> f64 {
            q.iter()
                .zip(q.iter().skip(1))
                .zip(q.iter().skip(2))
                .map(|((a, b), c)| ((*a - *b) - (*b - *c)).length())
                .fold(0.0, f64::max)
        };
        let n = match *self {
            Self::Line { .. } => 1.0,
            Self::Arc { .. } | Self::Circle { .. } => {
                let (_, major, _, _, sweep) = self.conic_turn()?;
                let r = major.length();
                let step = if tol < r {
                    2.0 * scx_num::fmath::acos((1.0 - tol / r).clamp(-1.0, 1.0))
                } else {
                    TAU / 8.0
                };
                sweep.abs() / step
            }
            Self::Ellipse { .. } => {
                let (_, major, _, _, sweep) = self.conic_turn()?;
                bound(major.length() * sweep * sweep)
            }
            Self::Cubic { start, c1, c2, end } => bound(6.0 * second(&[start, c1, c2, end])),
            Self::Bezier(b) => {
                #[allow(clippy::cast_precision_loss, reason = "the degree is at most 9")]
                let nn = (b.degree() * (b.degree() - 1)) as f64;
                bound(nn * second(b.controls()))
            }
            Self::Conic { .. } => {
                let par = crate::general::Param::of(self);
                let mut d2 = 0.0_f64;
                for i in 0..16_u32 {
                    let s = Iv(Ivl::new(f64::from(i) / 16.0, f64::from(i + 1) / 16.0));
                    let [_, q, ..] = par.derivs(s);
                    let ax = q.x.0.lo.abs().max(q.x.0.hi.abs());
                    let ay = q.y.0.lo.abs().max(q.y.0.hi.abs());
                    d2 = d2.max(scx_num::fmath::hypot(ax, ay));
                }
                bound(d2)
            }
        };
        n.is_finite().then_some(n)
    }

    /// Points along it, both ends included, whose chords keep within `tol` of it
    /// ([`Segment::chord_count`] equal steps of its parameter), as SolidCraft's
    /// `Seg2Geom::polyline` takes them: a line's two ends; otherwise 2 to
    /// [`MAX_POLYLINE_PIECES`] steps, `tol` at least 1e-9 and an arc's at least a millionth of
    /// its radius. Past the cap the chords may stray more than `tol` (the pin's cap, kept: the
    /// polyline is for display and picking, not for decisions). `None` for a `tol` not above 0
    /// or a count not finite.
    #[must_use]
    pub fn polyline(&self, tol: f64) -> Option<Vec<Point2>> {
        let n = self.polyline_steps(tol)?;
        let mut out = Vec::with_capacity(n + 1);
        out.push(self.start());
        #[allow(clippy::cast_precision_loss, reason = "n and i are at most 4096")]
        out.extend((1..n).map(|i| self.point_at(i as f64 / n as f64)));
        out.push(self.end());
        Some(out)
    }

    /// How many equal steps [`Segment::polyline`] takes at `tol`: a line's 1, otherwise
    /// [`Segment::chord_count`] at `tol` raised to its floors, rounded up, 2 to
    /// [`MAX_POLYLINE_PIECES`].
    fn polyline_steps(&self, tol: f64) -> Option<usize> {
        if let Self::Line { .. } = *self {
            return (tol > 0.0).then_some(1);
        }
        if tol.is_nan() || tol <= 0.0 {
            return None;
        }
        let floor = match self {
            Self::Arc { .. } | Self::Circle { .. } => {
                self.conic_turn().map_or(0.0, |t| t.1.length() * 1e-6)
            }
            _ => 0.0,
        };
        let n = self.chord_count(tol.max(floor).max(1e-9))?;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        Some((n.ceil() as usize).clamp(2, MAX_POLYLINE_PIECES))
    }

    /// Its [`Segment::polyline`] at `tol` without its last point, and an upper bound on how
    /// far that polyline, closed onto `next` in place of its end (the next segment's start
    /// in a loop), and the segment stray from each other: each chord against the arc it
    /// spans, every point paired with the point at the same parameter. The sum of
    /// - the chords' bulge, `D2 h^2 / 8` for a step `h` (at most `1 / n` plus the rounding of
    ///   the parameters) where `D2` bounds the second derivative's length (a line's 0; an
    ///   arc's, a circle's and an ellipse arc's the longer semi-axis times the sweep squared;
    ///   a cubic's and a Bezier's from their controls' second differences; a held conic's
    ///   from enclosures over 16 pieces), each rounded outward, whatever the step count (the
    ///   4096-step cap and the floors included);
    /// - the farthest any point of the polyline lies from the enclosure of the segment's
    ///   point at its parameter: the rounding of the points between, and the ends, which are
    ///   the stored ones and may lie off the carrier (an ellipse arc's end within the
    ///   resolution of its ellipse, an arc whose ends are at unequal radii) or, for the end,
    ///   the next segment's start in its place.
    ///
    /// `None` where [`Segment::polyline`] is, or for a bound not finite.
    pub(crate) fn traced(&self, tol: f64, next: Point2) -> Option<(Vec<Point2>, f64)> {
        let n = self.polyline_steps(tol)?;
        let par = crate::general::Param::of(self);
        #[allow(clippy::cast_precision_loss, reason = "n is at most 4096")]
        let nf = n as f64;
        // the farthest `v` lies from the enclosure `e`, upwards
        let off = |v: Point2, e: IP| IP::exact(v).sub(e).norm2().sqrt().hi();
        let mut dev =
            off(self.start(), par.point(Iv::exact(0.0))).max(off(next, par.point(Iv::exact(1.0))));
        let mut out = Vec::with_capacity(n);
        out.push(self.start());
        for i in 1..n {
            #[allow(clippy::cast_precision_loss, reason = "i is at most 4096")]
            let e = par.point(Iv::exact(i as f64 / nf));
            let v = Point2::new(e.x.0.mid(), e.y.0.mid());
            let d = off(v, e);
            if !d.is_finite() {
                return None;
            }
            dev = dev.max(d);
            out.push(v);
        }
        // a step is 1 / n to within the rounding of the two parameters, each in [0, 1]
        let h = Iv::exact(1.0).div(Iv::exact(nf)) + Iv::exact(f64::EPSILON);
        let bulge = (Iv::exact(self.second_bound()?) * h.sq()).div(Iv::exact(8.0));
        let stray = (Iv::exact(dev) + bulge).hi();
        (dev.is_finite() && stray.is_finite()).then_some((out, stray))
    }

    /// An upper bound on the length of its second derivative by the parameter of
    /// [`Segment::point_at`], rounded outward (see [`Segment::traced`]).
    fn second_bound(&self) -> Option<f64> {
        let len = |v: IP| v.norm2().sqrt().hi();
        let most = |q: &[Point2]| {
            q.windows(3)
                .map(|w| match *w {
                    [a, b, c] => len(IP::exact(a)
                        .sub(IP::exact(b))
                        .sub(IP::exact(b).sub(IP::exact(c)))),
                    _ => 0.0,
                })
                .fold(0.0, f64::max)
        };
        // the sweep as the parameter reads it, widened as there for an arc and a circle
        let turned = |sweep: f64| {
            let s = sweep.abs();
            (Iv::exact(s) + Iv::exact(4.0 * f64::EPSILON * (1.0 + s))).hi()
        };
        let d2 = match *self {
            Self::Line { .. } => Iv::exact(0.0),
            Self::Arc {
                centre, start, end, ..
            } => {
                let (.., sweep) = self.conic_turn()?;
                let c = IP::exact(centre);
                let r = len(IP::exact(start).sub(c)).max(len(IP::exact(end).sub(c)));
                Iv::exact(r) * Iv::exact(turned(sweep)).sq()
            }
            Self::Circle { centre, radius, .. } => {
                let r = radius.max(len(IP::exact(self.start()).sub(IP::exact(centre))));
                Iv::exact(r) * Iv::exact(turned(TAU)).sq()
            }
            Self::Ellipse { major, ratio, .. } => {
                let (_, sweep) = self.ellipse_angles()?;
                let a = Iv::exact(len(IP::exact(Point2::new(major.x, major.y))));
                let axis = a.hi().max((a * Iv::exact(ratio.abs())).hi());
                Iv::exact(axis) * Iv::exact(sweep.abs()).sq()
            }
            Self::Cubic { start, c1, c2, end } => {
                Iv::exact(6.0) * Iv::exact(most(&[start, c1, c2, end]))
            }
            Self::Bezier(b) => {
                #[allow(clippy::cast_precision_loss, reason = "the degree is at most 9")]
                let nn = (b.degree() * (b.degree() - 1)) as f64;
                Iv::exact(nn) * Iv::exact(most(b.controls()))
            }
            Self::Conic { .. } => {
                let par = crate::general::Param::of(self);
                let mut d2 = 0.0_f64;
                for i in 0..16_u32 {
                    let s = Iv(Ivl::new(f64::from(i) / 16.0, f64::from(i + 1) / 16.0));
                    let [_, q, ..] = par.derivs(s);
                    let l = len(q);
                    if !l.is_finite() {
                        return None;
                    }
                    d2 = d2.max(l);
                }
                Iv::exact(d2)
            }
        };
        let d2 = d2.hi();
        d2.is_finite().then_some(d2)
    }

    /// The signed area and first moment, about `o`, of the region bounded by the rays from `o`
    /// to its ends and by it (positive counter-clockwise): the triangle `o, start, end` and
    /// the region between its chord and it, each in closed form for a line, an arc, a circle
    /// (the affine image of a circular segment), an ellipse arc (likewise) and a
    /// conic arc (the affine image of a standard one, [`crate::general::conic_share_lift`]); a cubic's and a
    /// Bezier's by Green's theorem with a Gauss-Legendre rule exact for their degree.
    fn sector_moment(&self, o: Point2) -> Option<(f64, Vec2)> {
        let (a, b) = (self.start() - o, self.end() - o);
        let t_area = 0.5 * a.cross(b);
        let t_moment = (a + b) * (t_area / 3.0);
        let (s_area, s_moment) = match *self {
            Self::Line { .. } => (0.0, Vec2::ZERO),
            Self::Arc { .. } | Self::Circle { .. } | Self::Ellipse { .. } => {
                let (c, major, ratio, p0, d) = self.conic_turn()?;
                let ad = d.abs();
                let (dms, half) = (minus_sin(ad), scx_num::fmath::sin_cos(0.5 * ad).0);
                let area = 0.5 * ratio * major.length_squared() * dms * d.signum();
                // the unit circle's segment has its centroid on its bisector at
                // 4 sin^3(d / 2) / (3 (d - sin d)) from the centre
                let f = if dms > 0.0 {
                    4.0 * half * half * half / (3.0 * dms)
                } else {
                    1.0
                };
                let (sm, cm) = scx_num::fmath::sin_cos(p0 + 0.5 * d);
                let g = (c - o) + major * (cm * f) + major.perp() * (ratio * sm * f);
                (area, g * area)
            }
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let (share, lambda) = crate::general::conic_share_lift(weight);
                let area = 0.5 * (apex - start).cross(end - start) * share;
                let mid = start.lerp(end, 0.5);
                let g = (mid - o) + (apex - mid) * lambda;
                (area, g * area)
            }
            Self::Cubic { .. } | Self::Bezier(_) => {
                let degree = match self {
                    Self::Bezier(bz) => bz.degree(),
                    _ => 3,
                };
                // x^2 y' is of degree 3n - 1: a rule of k points is exact to 2k - 1
                let rule = gauss_legendre((3 * degree).div_ceil(2) + 1);
                let (mut area, mut mx, mut my) = (0.0, 0.0, 0.0);
                for (s, w) in rule {
                    let q = self.point_at(s) - o;
                    let d = self.derivative_at(s);
                    area += w * 0.5 * q.cross(d);
                    mx += w * 0.5 * q.x * q.x * d.y;
                    my -= w * 0.5 * q.y * q.y * d.x;
                }
                // Green over the rays o -> start and end -> o, then less the triangle (the
                // curve's integral already holds the whole sector)
                mx += (a.x * a.x * a.y - b.x * b.x * b.y) / 6.0;
                my += (b.y * b.y * b.x - a.y * a.y * a.x) / 6.0;
                (area - t_area, Vec2::new(mx, my) - t_moment)
            }
        };
        let m = t_moment + s_moment;
        (t_area + s_area)
            .is_finite()
            .then_some((t_area + s_area, m))
    }
}

/// `d - sin d` for `d >= 0`, by its series where the difference cancels.
fn minus_sin(d: f64) -> f64 {
    if d < 0.1 {
        let d2 = d * d;
        d * d2 / 6.0 * (1.0 - d2 / 20.0 * (1.0 - d2 / 42.0 * (1.0 - d2 / 72.0)))
    } else {
        d - scx_num::fmath::sin_cos(d).0
    }
}

/// The `n`-point Gauss-Legendre rule on `[0, 1]`: nodes and weights, each node a root of
/// the Legendre polynomial by Newton's method from its asymptotic guess.
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(n);
    #[allow(clippy::cast_precision_loss, reason = "n is at most 20")]
    let nf = n as f64;
    for i in 1..=n {
        #[allow(clippy::cast_precision_loss, reason = "i is at most 20")]
        let mut x =
            scx_num::fmath::sin_cos(core::f64::consts::PI * (i as f64 - 0.25) / (nf + 0.5)).1;
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for j in 2..=n {
                #[allow(clippy::cast_precision_loss, reason = "j is at most 20")]
                let jf = j as f64;
                (p0, p1) = (p1, ((2.0 * jf - 1.0) * x * p1 - (jf - 1.0) * p0) / jf);
            }
            dp = nf * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push((0.5 * (1.0 - x), 1.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

/// The signed area and first moment about `o` of `segments` ([`Segment::sector_moment`] summed).
fn moment_of(segments: &[Segment], o: Point2) -> Option<(f64, Vec2)> {
    let mut area = 0.0;
    let mut m = Vec2::ZERO;
    for s in segments {
        let (a, v) = s.sector_moment(o)?;
        area += a;
        m += v;
    }
    Some((area, m))
}

/// The centroid of the area `segments` enclose; `None` for none.
fn centroid_of(segments: &[Segment]) -> Option<Point2> {
    let o = segments.first()?.start();
    let (area, m) = moment_of(segments, o)?;
    let c = o + m * (1.0 / area);
    (area != 0.0 && c.is_finite()).then_some(c)
}

impl Polycurve {
    /// The centroid of the area it encloses, as [`Loop::centroid`], and an allowance for its
    /// rounding (mm); for an open one, of the area between it and the chord back from its end to
    /// its start ([`Polycurve::signed_area`]). `None` for one that encloses no area.
    ///
    /// The allowance grows with the number of terms: with `reach` the chain's length, no point of
    /// it is farther from its first, so no term of the area is more than `reach` squared and none
    /// of the moment more than `reach` cubed, and each is let be off by 256 units of rounding of
    /// that, a curve's by that for each pair of its control points. It is an estimate made to be
    /// too large, not a proof.
    #[must_use]
    pub fn centroid_within(&self) -> Option<(Point2, f64)> {
        let o = self.segments().first()?.start();
        let c = centroid_of(self.segments())?;
        let (area, _) = moment_of(self.segments(), o)?;
        let reach: f64 = self.segments().iter().map(Segment::length_bound).sum();
        let terms: f64 = (self.segments().iter())
            .map(|s| match s {
                Segment::Cubic { .. } => 16.0,
                #[allow(clippy::cast_precision_loss, reason = "a count of control points")]
                Segment::Bezier(b) => (b.controls().len() as f64) * (b.controls().len() as f64),
                _ => 1.0,
            })
            .sum();
        let off = gamma(256) * terms * reach * reach;
        let left = area.abs() - off;
        let by = off * (reach + (c - o).length()) / left;
        Some((c, if left > 0.0 { by } else { f64::INFINITY }))
    }
}

impl Loop {
    /// The loop as points within `tol` ([`Segment::polyline`]): each segment's points but its
    /// last, which the next segment starts on (SolidCraft's `Loop2Geom::polyline`). `None`
    /// where a segment's is.
    #[must_use]
    pub fn polyline(&self, tol: f64) -> Option<Vec<Point2>> {
        let mut out = Vec::new();
        for s in self.segments() {
            let p = s.polyline(tol)?;
            let n = p.len().saturating_sub(1);
            out.extend(p.into_iter().take(n));
        }
        Some(out)
    }

    /// Its signed area and first moment about `o` ([`Segment::sector_moment`] summed).
    fn moment(&self, o: Point2) -> Option<(f64, Vec2)> {
        moment_of(self.segments(), o)
    }

    /// The centroid of the area it encloses, from the exact area moments of its segments
    /// (SolidCraft's `Loop2Geom::centroid` reads a 1e-3 polyline). `None` for a loop that
    /// encloses no area.
    #[must_use]
    pub fn centroid(&self) -> Option<Point2> {
        centroid_of(self.segments())
    }
}

impl Region {
    /// The centroid of its area, holes taken out, from the exact area moments of its
    /// segments (SolidCraft's `Region2Geom::centroid` weighs polyline centroids). `None` for
    /// no area.
    #[must_use]
    pub fn centroid(&self) -> Option<Point2> {
        let o = self.outer().segments().first()?.start();
        let (mut area, mut m) = self.outer().moment(o)?;
        for h in self.holes() {
            let (a, v) = h.moment(o)?;
            area += a;
            m += v;
        }
        let c = o + m * (1.0 / area);
        (area != 0.0 && c.is_finite()).then_some(c)
    }

    /// A point strictly inside it, for picking and labels, proved by [`Region::classify`]
    /// ([`Place::Inside`]): the centroid when it is inside; else the middle of an inside span
    /// of one of 15 lines across its height, from the loops' polylines at a thousandth of its
    /// size (SolidCraft's `Region2Geom::interior_point`, whose candidates are taken on trust
    /// and which falls back to the centroid). `None` when no candidate is proved inside.
    #[must_use]
    pub fn interior_point(&self) -> Option<Point2> {
        let Ok(found) = self.interior_point_until(|| Ok::<_, Infallible>(()));
        found
    }

    /// [`Region::interior_point`] for a caller that pays for its work: `go_on` is asked for each segment, chord
    /// and candidate's segment before it is read.
    ///
    /// # Errors
    ///
    /// The one `go_on` gives, which ends the search.
    pub fn interior_point_until<E>(
        &self,
        mut go_on: impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Point2>, E> {
        let mut pay = |n: usize| (0..n).try_for_each(|_| go_on());
        let loops = || core::iter::once(self.outer()).chain(self.holes());
        let sides: usize = loops().map(|l| l.segments().len()).sum();
        let inside = |p: Point2| matches!(self.classify(p), Ok(Place::Inside));
        // the centroid's moments, and its place
        pay(2 * sides)?;
        if let Some(c) = self.centroid().filter(|c| inside(*c)) {
            return Ok(Some(c));
        }
        pay(2 * sides)?;
        let mut hull = Hull2d::EMPTY;
        for s in self.outer().segments() {
            let Some(b) = s.bounds() else {
                return Ok(None);
            };
            hull.add_extent(b);
        }
        let Some(b) = hull.finish() else {
            return Ok(None);
        };
        let tol = 1e-3 * (b.max() - b.min()).length();
        for s in loops().flat_map(Loop::segments) {
            let Some(chords) = s.chord_count(tol) else {
                return Ok(None);
            };
            pay(chords as usize)?;
        }
        let lines: Option<Vec<Vec<Point2>>> = loops().map(|l| l.polyline(tol)).collect();
        let Some(lines) = lines else {
            return Ok(None);
        };
        let points: usize = lines.iter().map(Vec::len).sum();
        let (y0, y1) = (b.y_min(), b.y_max());
        for k in 1..16_u32 {
            let y = y0 + (y1 - y0) * f64::from(k) / 16.0;
            pay(points)?;
            let mut xs = Vec::new();
            for pl in &lines {
                let next = pl.iter().skip(1).chain(pl.first());
                for (a, c) in pl.iter().zip(next) {
                    if (a.y > y) != (c.y > y) {
                        xs.push(a.x + (y - a.y) / (c.y - a.y) * (c.x - a.x));
                    }
                }
            }
            xs.sort_by(f64::total_cmp);
            for w in xs.chunks(2) {
                if let [a, c] = *w {
                    let p = Point2::new(0.5 * (a + c), y);
                    pay(sides)?;
                    if inside(p) {
                        return Ok(Some(p));
                    }
                }
            }
        }
        Ok(None)
    }
}
