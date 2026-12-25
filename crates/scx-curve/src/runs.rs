// Written for solidcorex. Apache-2.0.
//! Whether a curve comes near another in one run at most (research 88, curve port slice
//! 19): the pin's WR-647 certificates that a contact of two curves is their only one, for
//! the places [`Curve::proved_places`] cannot settle (a touch, a crossing at a small angle).
//!
//! What is asked is the near set itself: the parameters of the other curve whose points are
//! within the reach of this one *over its range*, and whether they are one interval. So the
//! squared distance to the line's segment or to the conic's arc is read, ends and all, and
//! nothing that only bounds it from one side: a function that every near point keeps small
//! gives a set *holding* the near set, and one interval of it can hold two near runs (row
//! PF8438).
//!
//! The other curve's range is halved until each piece is proved to do one thing ([`Goes`]):
//! keep past the reach, keep within it, come nearer all along or go farther all along. Read
//! in order the pieces give one run where the curve never comes nearer again once it may have
//! left ([`Runs::then`]). A piece that is none of them is halved, up to [`MAX_READS`] pieces
//! read; then nothing is proved.
//!
//! **A line's segment**, the points `q + τ d`, `τ` in its range: with `w = x − q` the squared
//! distance is `|w × d|² / d² + e² d²`, `e` how far `τ = w·d / d²` is past the range. The three
//! coordinates of `w × d` and `w·d` are linear in `x`, by numbers that are `d`'s own, so each is
//! enclosed by its value at the middle of the piece and its slope. `d` is a line's own; a NURBS
//! line's is enclosed from its two ends, and it is read within its knots only. The distance to a segment has
//! a slope everywhere but on it.
//!
//! **A conic's arc.** In the conic's frame a point near it has a foot at `e` with the outward
//! normal `N`, the signed offset `δ = N·(x − e)` and the height `z`; the squared distance to
//! the whole conic is `δ² + z²`, half its slope along the curve `δ N·x′ + z z′`. The foot at
//! the middle of the piece is solved for in floats and then checked: the point `e + δ N` has
//! its foot at `e` exactly, for any `e`, where `δ` is above `−ρ`, `ρ` the conic's least radius
//! of curvature, and what it lies off `x` bounds the error of both. Along the piece `N` turns by
//! at most the way gone over `ρ + δ`.
//!
//! Where the foot is off the arc, a point of the arc within the reach is no nearer than an end:
//! inside the arc the nearest point would be a second foot of `x`, and a point nearer the conic
//! than `ρ` has one. So for a reach below `ρ` the squared distances to the ends are read too, and
//! each reading that may be within the reach must go the same way, whichever of them is the
//! distance at a place. As deep as `ρ` inside the conic, about its centre and its axis, no foot
//! is read: a piece there is past the reach, or it is not known. An arc of a whole turn has no ends; no other is taken for closed.
//!
//! A corner of the other curve needs no care: the distance is continuous, and the enclosure of
//! the slope over a piece holds the slopes on both sides of it.
//!
//! | pin (`curve/curve/p8.rs`) | here |
//! |---|---|
//! | `curves_meet_at_most_once`'s cone test and `subdivision_parts` | [`Curve::proved_places`]: the tangent cones of the pieces left part |
//! | `conic_parts` (an ellipse, or its parallel projection, against a B-spline): the Bezier coefficients of `w² G` along the other strictly increase or decrease in turn | a circle's or ellipse's arc against any curve: the distance to it |
//! | `touch_is_alone` (a line or degree 1 span against a B-spline or Hermite cubic): the second derivative coefficients of the offset at least `κ > 0`, the offset never below `−ε` | a line's segment (or a curve that is one) against any curve: the distance to it |
//! | `touch_is_alone`'s run within the meeting zero no longer than the tolerance | not needed: [`Curve::meetings`] gives a place's contact as one point, and an overlap shorter than a place is one point |
//! | none: the pin's search finds a touch of two conics (its `global_curve_intersect`), unproved | [`Curve::one_run`] |
//! | `StretchSpline`, the rounding sums | interval enclosures of the curve (`Curve::enclose_derivs_over`) |

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;

use crate::Curve;

/// The most pieces of a curve read before nothing is proved. A touch asked over a range a
/// thousand times as long as its run takes about eighty.
const MAX_READS: u32 = 256;

/// The most steps to a foot on an ellipse. A foot not reached proves nothing.
const FOOT_STEPS: u32 = 12;

impl Curve {
    /// Whether the points of `other` over `other_over` within `reach` of this curve over
    /// `over`, a line, a circle or an ellipse, are proved to lie in one run of `other`'s
    /// parameter, or to be none (module docs). `false` proves nothing, as for a curve of
    /// another kind, a NURBS line past its knots, a `reach` not above zero, or one as great as the conic's least radius of
    /// curvature.
    #[must_use]
    pub fn one_run(&self, over: Extent1d, other: &Self, other_over: Extent1d, reach: f64) -> bool {
        let (a, b) = (other_over.min(), other_over.max());
        if !(a.is_finite() && b.is_finite() && a < b && reach > 0.0 && reach.is_finite()) {
            return false;
        }
        if let Some(segment) = Segment::new(self, over) {
            return in_one_run([a, b], &|t| {
                goes(&segment.read(&Piece::new(other, t)), reach)
            });
        }
        let Some(arc) = Arc::new(self, over, reach) else {
            return false;
        };
        in_one_run([a, b], &|t| goes(&arc.read(&Piece::new(other, t)), reach))
    }
}

/// What the distance does over a piece of a curve.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Goes {
    /// It is past the reach all along.
    Past,
    /// It is within the reach all along.
    Within,
    /// It strictly falls wherever it is within the reach.
    Nearer,
    /// It strictly grows wherever it is within the reach.
    Farther,
}

/// The near set of the pieces read so far, in order: one interval in every state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Runs {
    /// Nothing was near.
    Clear,
    /// What was near, if anything, runs on to the end of the last piece.
    Joined,
    /// What was near may have ended.
    Left,
}

impl Runs {
    /// With the next piece. `still` says whether the curve is proved within the reach where
    /// the two meet. `None`: a second run may start.
    fn then(self, goes: Goes, still: &dyn Fn() -> bool) -> Option<Self> {
        Some(match (self, goes) {
            // past where the pieces meet, so a run that would reach there is none
            (Self::Clear | Self::Joined, Goes::Past) => Self::Clear,
            // within where they meet, so what was near ran on to there
            (_, Goes::Within) | (Self::Clear | Self::Joined, Goes::Nearer) => Self::Joined,
            (Self::Left, Goes::Past) | (_, Goes::Farther) => Self::Left,
            (Self::Left, Goes::Nearer) => {
                if !still() {
                    return None;
                }
                Self::Joined
            }
        })
    }
}

/// Whether the parameters of `[a, b]` at which a curve is within the reach are proved one
/// interval at most, by what `read` proves of its pieces.
fn in_one_run([a, b]: [f64; 2], read: &dyn Fn(Ivl) -> Option<Goes>) -> bool {
    let mut runs = Runs::Clear;
    // the pieces left to read, the next last
    let mut left = vec![Ivl::new(a, b)];
    let mut reads = 0;
    while let Some(t) = left.pop() {
        reads += 1;
        if reads > MAX_READS {
            return false;
        }
        if let Some(goes) = read(t) {
            let still = || read(Ivl::from(t.lo)) == Some(Goes::Within);
            match runs.then(goes, &still) {
                Some(next) => runs = next,
                None => return false,
            }
            continue;
        }
        let mid = t.lo + (t.hi - t.lo) / 2.0;
        if !(t.lo < mid && mid < t.hi) {
            return false;
        }
        left.push(Ivl::new(mid, t.hi));
        left.push(Ivl::new(t.lo, mid));
    }
    true
}

/// A curve over a piece of its range: its point at the middle, its slope over the piece and
/// the parameter from the middle.
struct Piece {
    at: Point3<Ivl>,
    slope: Vec3<Ivl>,
    along: Ivl,
}

impl Piece {
    fn new(curve: &Curve, t: Ivl) -> Self {
        let mid = Ivl::from(t.lo + (t.hi - t.lo) / 2.0);
        let [slope] = curve.enclose_derivs_over::<1>(t).d;
        Self {
            at: curve.jet_over::<Ivl, 0>(mid, Approach::Above).point,
            slope,
            along: t.sub_ulp(mid),
        }
    }

    /// `(x − q)·m` over the piece and its slope.
    fn read(&self, q: Point3<Ivl>, m: Vec3<Ivl>) -> [Ivl; 2] {
        let slope = dot(self.slope, m);
        let mid = dot(less(self.at, q), m);
        [mid.add_ulp(slope.mul_ulp(self.along)), slope]
    }
}

/// The squared distance over a piece to the nearest point of one kind (an arc's foot, an end
/// of it) and half its slope.
#[derive(Clone, Copy)]
struct Gap {
    squared: Ivl,
    half_slope: Ivl,
    /// The point is on the segment or arc all along, so that is no farther.
    attained: bool,
}

impl Gap {
    /// Nothing known.
    const UNKNOWN: Self = Self {
        squared: Ivl::whole(),
        half_slope: Ivl::whole(),
        attained: false,
    };

    /// Past every reach, how it goes not known.
    const PAST: Self = Self {
        squared: Ivl::new(f64::INFINITY, f64::INFINITY),
        half_slope: Ivl::whole(),
        attained: false,
    };

    /// Whether it is proved greater than the reach all along.
    fn past(&self, reach: f64) -> bool {
        self.squared.lo > square(Ivl::from(reach)).hi
    }

    /// To a point on the segment or arc, from coordinates square to one another and their
    /// slopes.
    fn of(parts: &[[Ivl; 2]]) -> Self {
        let zero = Ivl::from(0.0);
        let (squared, half_slope) = parts.iter().fold((zero, zero), |(s, h), &[x, dx]| {
            (s.add_ulp(square(x)), h.add_ulp(x.mul_ulp(dx)))
        });
        Self {
            squared,
            half_slope,
            attained: true,
        }
    }
}

/// What the distance does over a piece, where at each of its points it is one of `gaps` if it
/// is within the reach.
fn goes(gaps: &[Gap], reach: f64) -> Option<Goes> {
    let r2 = square(Ivl::from(reach));
    let near = || gaps.iter().filter(|g| !g.past(reach));
    if near().next().is_none() {
        Some(Goes::Past)
    } else if gaps.iter().any(|g| g.attained && g.squared.hi <= r2.lo) {
        Some(Goes::Within)
    } else if near().all(|g| g.half_slope.hi < 0.0) {
        Some(Goes::Nearer)
    } else if near().all(|g| g.half_slope.lo > 0.0) {
        Some(Goes::Farther)
    } else {
        None
    }
}

/// A line over its range: the points `origin + d τ`, `τ` over `over`.
struct Segment {
    origin: Point3<Ivl>,
    d: Vec3<Ivl>,
    /// `w × d` is `w` along each of these.
    across: [Vec3<Ivl>; 3],
    d2: Ivl,
    over: [Ivl; 2],
}

impl Segment {
    /// Of a line, or of a NURBS curve that is one ([`Curve::as_line`]) asked within its knots,
    /// read there from its two ends as enclosed. `None` for another curve. Past its knots a
    /// NURBS line is none either: far from them what its ends are known to moves it by any
    /// distance.
    fn new(curve: &Curve, over: Extent1d) -> Option<Self> {
        let [first, last] = [over.min(), over.max()].map(Ivl::from);
        let (origin, d, over) = match curve {
            Curve::Line(l) => (
                l.origin().map(Ivl::from),
                l.direction().map(Ivl::from),
                [first, last],
            ),
            Curve::Nurbs(n) => {
                curve.as_line()?;
                let knots = n.domain();
                if !(knots.min() <= over.min() && over.max() <= knots.max()) {
                    return None;
                }
                let end = |t: Ivl, side| curve.jet_over::<Ivl, 0>(t, side).point;
                let [from, to] = [knots.min(), knots.max()].map(Ivl::from);
                let origin = end(from, Approach::Above);
                let long = to.sub_ulp(from);
                (
                    origin,
                    less(end(to, Approach::Below), origin),
                    [first, last].map(|t| t.sub_ulp(from).div_ulp(long)),
                )
            }
            _ => return None,
        };
        let zero = Ivl::from(0.0);
        Some(Self {
            origin,
            d,
            across: [
                Vec3::new(zero, d.z, -d.y),
                Vec3::new(-d.z, zero, d.x),
                Vec3::new(d.y, -d.x, zero),
            ],
            d2: square(d.x).add_ulp(square(d.y)).add_ulp(square(d.z)),
            over,
        })
    }

    fn read(&self, piece: &Piece) -> [Gap; 1] {
        let across = Gap::of(&self.across.map(|m| piece.read(self.origin, m)));
        let [along, slope] = piece.read(self.origin, self.d);
        let at = along.div_ulp(self.d2);
        let [first, last] = self.over;
        let after = at.sub_ulp(last);
        let before = at.sub_ulp(first);
        let past = Ivl::new(after.lo.max(0.0), after.hi.max(0.0))
            .add_ulp(Ivl::new(before.lo.min(0.0), before.hi.min(0.0)));
        [Gap {
            squared: across
                .squared
                .div_ulp(self.d2)
                .add_ulp(square(past).mul_ulp(self.d2)),
            half_slope: across
                .half_slope
                .div_ulp(self.d2)
                .add_ulp(past.mul_ulp(slope)),
            attained: true,
        }]
    }
}

/// A circle or an ellipse over its range.
struct Arc {
    centre: Point3<Ivl>,
    /// Its unit axes and the plane's normal.
    axes: [Vec3<Ivl>; 3],
    semi: [f64; 2],
    /// The way its parameter runs about the normal.
    sign: f64,
    /// Its least radius of curvature, rounded down.
    radius: f64,
    reach: f64,
    /// Its range and the ends of it, `None` where it is a whole turn.
    ends: Option<(Extent1d, [Point3<Ivl>; 2])>,
}

/// Whether the foot of a piece's points is on an arc.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Foot {
    On,
    Off,
    Unsure,
}

impl Arc {
    fn new(curve: &Curve, over: Extent1d, reach: f64) -> Option<Self> {
        let (frame, semi, sense) = match curve {
            Curve::Circle(c) => (c.frame(), [c.radius().mm(); 2], c.sense()),
            Curve::Ellipse(e) => (e.frame(), [e.semi_x().mm(), e.semi_y().mm()], e.sense()),
            _ => return None,
        };
        let [a, b] = semi;
        let (less, more) = (a.min(b), a.max(b));
        let radius = square(Ivl::from(less)).div_ulp(Ivl::from(more)).lo;
        if !(less > 0.0 && reach < radius) {
            return None;
        }
        let end = |t: f64| {
            curve
                .jet_over::<Ivl, 0>(Ivl::from(t), Approach::Above)
                .point
        };
        let whole = over.length() >= core::f64::consts::TAU;
        Some(Self {
            centre: frame.origin().map(Ivl::from),
            axes: [*frame.x(), *frame.y(), frame.x().cross(*frame.y())].map(|m| m.map(Ivl::from)),
            semi,
            sign: sense.sign(),
            radius,
            reach,
            ends: (!whole).then(|| (over, [end(over.min()), end(over.max())])),
        })
    }

    fn read(&self, piece: &Piece) -> Vec<Gap> {
        let (whole, foot) = self.whole(piece);
        let mut gaps = Vec::with_capacity(3);
        if foot != Foot::Off {
            gaps.push(Gap {
                attained: foot == Foot::On,
                ..whole
            });
        }
        // the arc is no nearer than the conic it is of
        if let Some((_, ends)) = &self.ends
            && foot != Foot::On
            && !whole.past(self.reach)
        {
            gaps.extend(ends.iter().map(|&q| {
                Gap::of(&[Vec3::X, Vec3::Y, Vec3::Z].map(|m| piece.read(q, m.map(Ivl::from))))
            }));
        }
        gaps
    }

    /// The gap to the whole conic over a piece, and whether its foot is on the arc.
    fn whole(&self, piece: &Piece) -> (Gap, Foot) {
        let [a, b] = self.semi;
        let [x, y, z] = self.axes.map(|m| dot(less(piece.at, self.centre), m));
        let [dx, dy, dz] = self.axes.map(|m| dot(piece.slope, m));
        let (px, py) = (x.mid(), y.mid());
        // the axes are square and of unit length to their rounding
        let rounding = gamma(32) * (px.abs() + py.abs() + z.mag() + a + b);
        let spread = Ivl::new(-rounding, rounding);
        let height = z.add_ulp(dz.mul_ulp(piece.along)).add_ulp(spread);
        let speed = length(dx.mag(), dy.mag());
        let way = piece.along.mag() * speed * (1.0 + gamma(4));

        let [cos, sin] = self.foot(px, py);
        let (nx, ny) = (b * cos, a * sin);
        let size = sqrt(nx * nx + ny * ny);
        let (nx, ny) = (nx / size, ny / size);
        let offset = nx * (px - a * cos) + ny * (py - b * sin);
        let astray = length(px - (a * cos + offset * nx), py - (b * sin + offset * ny))
            + (x.hi - x.lo)
            + (y.hi - y.lo)
            + rounding;
        // the curve stays where the conic has one foot
        let room = self.radius + offset - astray - way - rounding;
        let unsure = if self.ends.is_none() {
            Foot::On
        } else {
            Foot::Unsure
        };
        let known = room > 0.0;
        if !known {
            let far = self.far([x, y, z], way + piece.along.mag() * dz.mag());
            return (if far { Gap::PAST } else { Gap::UNKNOWN }, unsure);
        }
        let turn = ((astray + way) / room + gamma(32)) * speed * (1.0 + gamma(8));
        let slope = dx
            .mul_ulp(Ivl::from(nx))
            .add_ulp(dy.mul_ulp(Ivl::from(ny)))
            .add_ulp(Ivl::new(-turn, turn));
        let out = Ivl::from(offset)
            .add_ulp(Ivl::new(-astray, astray))
            .add_ulp(slope.mul_ulp(piece.along));
        let gap = Gap::of(&[[out, slope], [height, dz]]);
        let Some((over, _)) = &self.ends else {
            return (gap, Foot::On);
        };
        // the foot goes at most `radius / room` times as far, or as far outside the conic; the
        // angle by that over the lesser axis
        let angle = fmath::atan2(sin, cos) * self.sign;
        let off = (astray + way) * (self.radius / room).max(1.0) / a.min(b) * (1.0 + gamma(8))
            + gamma(32) * (over.min().abs() + over.max().abs() + core::f64::consts::TAU);
        let from = (angle - over.min()).rem_euclid(core::f64::consts::TAU);
        let foot = if from > off && from < over.length() - off {
            Foot::On
        } else if from > over.length() + off && from < core::f64::consts::TAU - off {
            Foot::Off
        } else {
            Foot::Unsure
        };
        (gap, foot)
    }

    /// The cosine and sine of the angle of the foot of `(px, py)` on the conic, solved for in
    /// floats: checked by its use.
    fn foot(&self, px: f64, py: f64) -> [f64; 2] {
        let [a, b] = self.semi;
        let unit = |x: f64, y: f64| {
            let s = sqrt(x * x + y * y);
            [x / s, y / s]
        };
        let [mut cos, mut sin] = unit(px / a, py / b);
        let focal = a * a - b * b;
        if focal == 0.0 {
            return [cos, sin];
        }
        for _ in 0..FOOT_STEPS {
            // half the squared distance's first and second derivative by the angle
            let first = px * a * sin - py * b * cos - focal * sin * cos;
            let second = px * a * cos + py * b * sin - focal * (cos * cos - sin * sin);
            let step = (-first / second.abs()).clamp(-0.5, 0.5);
            [cos, sin] = unit(cos - sin * step, sin + cos * step);
            // a NaN stops it too
            let more = step.abs() > 1e-15;
            if !more {
                break;
            }
        }
        [cos, sin]
    }

    /// Whether a point is farther from the conic than the reach and `way`: a point within `d`
    /// of it has `|(x / a)² + (y / b)² − 1| ≤ 2ρ + ρ²`, `ρ = d / min(a, b)`, and `|z| ≤ d`.
    fn far(&self, [x, y, z]: [Ivl; 3], way: f64) -> bool {
        let [a, b] = self.semi;
        let d = Ivl::from(self.reach).add_ulp(Ivl::from(way * (1.0 + gamma(8))));
        let rho = d
            .add_ulp(Ivl::from(gamma(32) * (x.mag() + y.mag() + z.mag() + a + b)))
            .div_ulp(Ivl::from(a.min(b)));
        let bound = Ivl::from(2.0).mul_ulp(rho).add_ulp(square(rho)).hi;
        let g = square(x.div_ulp(Ivl::from(a)))
            .add_ulp(square(y.div_ulp(Ivl::from(b))))
            .sub_ulp(Ivl::from(1.0));
        g.mig() > bound || z.mig() * (1.0 - gamma(32)) > d.hi
    }
}

/// An upper bound on the length of a vector in a plane.
fn length(x: f64, y: f64) -> f64 {
    sqrt(x * x + y * y) * (1.0 + gamma(4)) + f64::MIN_POSITIVE
}

/// The squares of an interval's numbers, rounded one ulp outward and none below 0.
fn square(x: Ivl) -> Ivl {
    let (least, most) = (Ivl::from(x.mig()), Ivl::from(x.mag()));
    Ivl::new(least.mul_ulp(least).lo.max(0.0), most.mul_ulp(most).hi)
}

/// `v·n`, enclosed.
fn dot(v: Vec3<Ivl>, n: Vec3<Ivl>) -> Ivl {
    v.x.mul_ulp(n.x)
        .add_ulp(v.y.mul_ulp(n.y))
        .add_ulp(v.z.mul_ulp(n.z))
}

/// `p − q`, enclosed.
fn less(p: Point3<Ivl>, q: Point3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(p.x.sub_ulp(q.x), p.y.sub_ulp(q.y), p.z.sub_ulp(q.z))
}
