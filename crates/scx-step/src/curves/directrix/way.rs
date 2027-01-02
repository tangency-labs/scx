// Written for solidcorex. Apache-2.0.
//! The path of a disc along curves that it is not all swept along exactly: parts of an ellipse or a
//! parabola and splines of degree 2 or 3, with weights or without, and the lines and arcs between them.
//!
//! It is one or more runs, one after another, and each is smooth to its second derivative in the
//! parameter of its own curve. It is evaluated in plain numbers to make a wall, and as a range or a
//! Taylor model to prove things of a whole piece of it. What a number of the file is multiplied by is a
//! range that holds the exact one, so all are of the same curve.

use std::f64::consts::TAU;

use scx_curve::{Circle, Curve, Ellipse, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::taylor_model::Tm;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::NurbsCurve;

use crate::geom::bounded::CurvePiece;

/// What a path is evaluated in.
pub(crate) trait Scalar: Ring {
    /// A number in `x`: all of them, or for a plain number the middle one.
    fn of(x: Ivl) -> Self;
    /// Its sine and cosine.
    fn sin_cos(self) -> (Self, Self);
}

impl Scalar for f64 {
    fn of(x: Ivl) -> Self {
        x.mid()
    }
    fn sin_cos(self) -> (Self, Self) {
        fmath::sin_cos(self)
    }
}

impl Scalar for Ivl {
    fn of(x: Ivl) -> Self {
        x
    }
    fn sin_cos(self) -> (Self, Self) {
        Trig::sin_cos(self)
    }
}

impl Scalar for Tm {
    fn of(x: Ivl) -> Self {
        Self::constant(x)
    }
    /// By the sums for the angle about its middle one `m`: `y` is what it is more than that. The
    /// series of its sine and cosine end at y⁹ and y¹⁰, and the next term bounds what they leave.
    fn sin_cos(self) -> (Self, Self) {
        let m = self.at(0.0).mid();
        let y = self.add_ivl(Ivl::from(-m));
        let far = Ivl::from(y.range().mag());
        let square = y * y;
        let one = Self::lift(1.0);
        let series = |over: &[f64]| {
            let step = |sum, by: &f64| one - square.scale(Ivl::from(1.0) / Ivl::from(*by)) * sum;
            over.iter().fold(one, step)
        };
        // far^n / n!
        let left = |n: u8| {
            let most = (1..=n).fold(Ivl::from(1.0), |p, k| p * far / Ivl::from(f64::from(k)));
            Ivl::new(-most.hi, most.hi)
        };
        let sin = y * series(&[72.0, 42.0, 20.0, 6.0]);
        let cos = series(&[90.0, 56.0, 30.0, 12.0, 2.0]);
        let (sin, cos) = (sin.with_rem(left(11)), cos.with_rem(left(12)));
        let (s, c) = Trig::sin_cos(Ivl::from(m));
        (sin.scale(c) + cos.scale(s), cos.scale(c) - sin.scale(s))
    }
}

/// `centre + x cos t + y sin t`.
#[derive(Clone)]
struct Turn {
    centre: Vec3<Ivl>,
    x: Vec3<Ivl>,
    y: Vec3<Ivl>,
    /// The two semi-axes.
    axes: [f64; 2],
}

/// `about` and a polynomial of the parameter from `from` on, times `rate`: its factors for each power.
/// Where there are `weights`, the polynomial is over that of these.
#[derive(Clone)]
struct Powers {
    from: Ivl,
    rate: Ivl,
    about: Vec3<Ivl>,
    factors: Vec<Vec3<Ivl>>,
    weights: Vec<Ivl>,
}

/// What a piece of a path is a part of.
#[derive(Clone)]
enum Of {
    Turn(Turn),
    Powers(Powers),
}

/// A piece of a run, between two parameters of its curve.
#[derive(Clone)]
pub(crate) struct Piece {
    of: Of,
    pub(crate) span: [f64; 2],
}

/// Pieces of one curve that follow one another in its parameter, smooth to the second derivative.
#[derive(Clone)]
pub(crate) struct Run {
    /// The curve (entity id).
    pub(crate) entity: u64,
    /// Which of the parts that the path was made of it is a run of.
    pub(crate) part: usize,
    /// One at least.
    pub(crate) pieces: Vec<Piece>,
}

/// The path.
pub(crate) struct Way {
    pub(crate) runs: Vec<Run>,
    /// Whether it ends where it starts, and goes on there as it starts.
    pub(crate) closed: bool,
}

/// A piece that takes a disc no farther (mm) than this is left out: a cut next to a knot leaves such.
const TINY: f64 = 1e-8;

impl Way {
    /// The path along `parts`, each a piece of a curve, that curve's entity id and a number that its runs
    /// keep ([`Run::part`]), one after another:
    /// of a line, a circle, an ellipse, a parabola, or a spline of degree 1, 2 or 3; one of degree 1 is
    /// the line between its ends. Else the first that is of another kind.
    ///
    /// What takes the disc of `radius` no farther than [`TINY`] is left out, and those beside it go on
    /// over it. How far (mm) the disc is off for that at most is the second result.
    pub(crate) fn along<'a>(
        parts: impl IntoIterator<Item = (&'a CurvePiece, u64, usize)>,
        radius: f64,
    ) -> Result<(Self, f64), u64> {
        let (mut runs, mut lost) = (Vec::new(), 0.0);
        let mut closed = false;
        for (part, entity, at) in parts {
            let made = Run::of(part, entity, at).ok_or(entity)?;
            closed = whole(part);
            for mut run in made {
                lost += run.without_tiny(radius);
                if !run.pieces.is_empty() {
                    runs.push(run);
                }
            }
        }
        // Another before it or after it is no way round.
        closed &= runs.len() == 1;
        Ok((Self { runs, closed }, lost))
    }

    /// Where it has a joint: at the start of each run but the first, and where it is closed of that too.
    /// How far (mm) the two ends are apart there, and the two ways. All of them, or else which run starts
    /// at one where that is not known.
    pub(crate) fn joints(&self) -> Result<Vec<Joint>, usize> {
        let round = if self.closed { self.runs.last() } else { None };
        let first = round.into_iter().zip(self.runs.first());
        let all = first.chain(self.runs.iter().zip(self.runs.iter().skip(1)));
        let from = usize::from(!self.closed);
        let joint = |(k, (before, after)): (usize, (&Run, &Run))| {
            Joint::between(before, after, k + from).ok_or(k + from)
        };
        all.enumerate().map(joint).collect()
    }

    /// It with each run moved to where the one before ends, and turned to go on that way: by what rounded
    /// numbers leave between two of them. How far (mm) that moves the disc of `radius` at most is the
    /// second result. `None` where that is more than `most`; and where the end of a path that comes back
    /// to its start is moved from there by more than two runs were apart.
    pub(crate) fn aligned(&self, radius: f64, most: f64) -> Option<(Self, f64)> {
        let mut runs: Vec<Run> = Vec::with_capacity(self.runs.len());
        let (mut by, mut apart) = (0.0_f64, TINY);
        for run in &self.runs {
            let moved = match runs.last() {
                None => run.clone(),
                Some(before) => {
                    let joint = Joint::between(before, run, runs.len())?;
                    let (moved, far) = run.onto(before, &joint, radius)?;
                    by = by.max(far);
                    moved
                }
            };
            runs.push(moved);
        }
        for joint in self.joints().ok()? {
            apart = apart.max(joint.gap);
        }
        let closed = self.closed;
        let out = Self { runs, closed };
        let ends = !closed || out.opening().is_some_and(|gap| gap <= apart);
        (by <= most && ends).then_some((out, by))
    }

    /// How far (mm) its end is from its start, whichever way it goes there.
    pub(crate) fn opening(&self) -> Option<f64> {
        let (last, first) = (self.runs.last()?, self.runs.first()?);
        let [end, ..] = last.jet(last.span()[1])?;
        let [start, ..] = first.jet(first.span()[0])?;
        Some((start - end).length())
    }
}

/// What a run is that has an exact wall.
#[derive(Clone, Copy)]
pub(crate) enum Exact {
    Line,
    /// About `axis` by `turn`, in radians: its own parameter runs as that does.
    Arc {
        centre: Vec3,
        axis: Vec3,
        radius: f64,
        turn: f64,
    },
}

/// Where a run meets the one before.
pub(crate) struct Joint {
    /// Which run starts there.
    pub(crate) at: usize,
    pub(crate) gap: f64,
    /// The way before and after.
    pub(crate) ways: [UnitVec3; 2],
    /// The most that the gap is, and the two ways are apart, each as long as one: these are proved.
    pub(crate) most: [f64; 2],
}

/// The way that a path with the derivative `v` goes: also where it hardly moves for one of its parameter, as
/// a curve over a very long span does. `None` where it stands still.
pub(crate) fn direction(v: Vec3) -> Option<UnitVec3> {
    let scaled = || v.length_and_unit().map(|(_, unit)| unit);
    v.normalized().or_else(scaled)
}

impl Joint {
    /// `None` where either stands still.
    fn between(before: &Run, after: &Run, at: usize) -> Option<Self> {
        let (end, start) = (before.span()[1], after.span()[0]);
        let [p, v, _] = before.jet(end)?;
        let [q, w, _] = after.jet(start)?;
        let [a, x, _] = before.on(end)?.jet(Ivl::from(end));
        let [b, y, _] = after.on(start)?.jet(Ivl::from(start));
        let one = |v: Vec3<Ivl>| {
            let length = v.norm();
            v.map(|c| c / length)
        };
        Some(Self {
            at,
            gap: (q - p).length(),
            ways: [direction(v)?, direction(w)?],
            most: [(b - a).norm().hi, (one(y) - one(x)).norm().hi],
        })
    }
}

/// Whether `part` is all of an ellipse.
fn whole(part: &CurvePiece) -> bool {
    matches!(part.curve, Curve::Ellipse(_))
        && (part.range.length() - TAU).abs() <= 4.0 * f64::EPSILON * TAU
}

/// Whether the spline `n` is smooth to its second derivative at `t`, a knot of it.
fn is_smooth(n: &NurbsCurve<3>, t: f64) -> bool {
    n.knot_vector().multiplicity(t) + 2 <= n.degree()
}

/// `part` cut wherever it is a spline that is not smooth to its second derivative: in between it may be a
/// line or an arc.
pub(crate) fn smooth_parts(part: &CurvePiece) -> Vec<CurvePiece> {
    let CurvePiece { curve, range } = part;
    let Curve::Nurbs(n) = curve else {
        return vec![part.clone()];
    };
    let inside = |t: &f64| range.min() < *t && *t < range.max() && !is_smooth(n, *t);
    let cuts = n.knot_vector().breakpoints().map(|(t, _)| t).filter(inside);
    let ends: Vec<f64> = std::iter::once(range.min())
        .chain(cuts)
        .chain([range.max()])
        .collect();
    let piece = |ends: &[f64]| {
        let &[lo, hi] = ends else { return None };
        let curve = curve.clone();
        Extent1d::new(lo, hi).map(|range| CurvePiece { curve, range })
    };
    ends.windows(2).filter_map(piece).collect()
}

/// How far (mm) any point of the disc of `radius` that faces along the spline `n` goes at most from
/// where it is at the parameter `at`, over no more than `of` of it either way, where there is so much.
/// `None` where that is not known: where the spline is no path of a [`Way`], or may stand still.
pub(crate) fn reach(n: &NurbsCurve<3>, at: f64, of: f64, radius: f64) -> Option<f64> {
    const PARTS: u32 = 16;
    let over = n.domain();
    let (lo, hi) = (
        (at - of).next_down().max(over.min()),
        (at + of).next_up().min(over.max()),
    );
    let (mut most, mut jumps) = (0.0_f64, 0.0);
    let mut before: Option<Vec3> = None;
    for piece in spans(n, [lo, hi])? {
        let [from, to] = piece.span.map(Ivl::from);
        let part =
            |k: u32| from + (to - from) * (Ivl::from(f64::from(k)) / Ivl::from(f64::from(PARTS)));
        for k in 0..PARTS {
            most = most.max(piece.rate(part(k).hull(part(k + 1)), radius)?);
        }
        let [start, end] = piece
            .span
            .map(|t| direction(piece.jet(t)[1]).map(UnitVec3::as_vec));
        if let Some(before) = before {
            jumps += (start? - before).length() * radius;
        }
        before = end;
    }
    Some((most * of + jumps).next_up())
}

/// The pieces of `n` between two of its parameters, one for each span. `None` where they are of no kind
/// that a [`Way`] is made of.
fn spans(n: &NurbsCurve<3>, [lo, hi]: [f64; 2]) -> Option<Vec<Piece>> {
    if !matches!(n.degree(), 2 | 3) {
        return None;
    }
    let knots = n.knots();
    let mut out = Vec::new();
    // From the span that `lo` is on up to the one that ends at `hi`: a long spline is asked for part by
    // part.
    let first = knots.partition_point(|k| *k <= lo).saturating_sub(1);
    for at in first.max(n.degree())..n.points().len() {
        let (Some(&from), Some(&to)) = (knots.get(at), knots.get(at + 1)) else {
            continue;
        };
        if from >= hi {
            break;
        }
        if from >= to {
            continue;
        }
        let span = [from.max(lo), to.min(hi)];
        if span[0] < span[1] {
            let of = Of::Powers(Powers::of_span(n, at)?);
            out.push(Piece { of, span });
        }
    }
    Some(out)
}

impl Run {
    /// The runs that `part`, a piece of the curve `#entity`, is: one but for a spline, where one ends at
    /// each knot that it is not smooth to its second derivative at.
    fn of(part: &CurvePiece, entity: u64, at: usize) -> Option<Vec<Self>> {
        let CurvePiece { curve, range } = part;
        let span = [range.min(), range.max()];
        let of = match curve {
            Curve::Line(_) => Of::Powers(Powers::between(part.ends(), span)),
            Curve::Nurbs(n) if n.degree() == 1 => Of::Powers(Powers::between(part.ends(), span)),
            Curve::Circle(c) => Of::Turn(Turn::of_circle(c)),
            Curve::Ellipse(e) => Of::Turn(Turn::of(e)),
            Curve::Parabola(p) => Of::Powers(Powers::of_parabola(p)),
            Curve::Nurbs(n) => {
                let mut runs: Vec<Self> = Vec::new();
                for piece in spans(n, span)? {
                    let smooth = is_smooth(n, piece.span[0]);
                    match runs.last_mut().filter(|_| smooth) {
                        Some(run) => run.pieces.push(piece),
                        None => runs.push(Self {
                            entity,
                            part: at,
                            pieces: vec![piece],
                        }),
                    }
                }
                return Some(runs);
            }
            _ => return None,
        };
        let pieces = vec![Piece { of, span }];
        Some(vec![Self {
            entity,
            part: at,
            pieces,
        }])
    }

    /// Leaves out each piece that takes the disc of `radius` no farther than [`TINY`], and has the one
    /// before go on over it, or the next one start there, where that goes no farther than [`TINY`] there
    /// either: two polynomials that meet smoothly can part at once, and a long way in the parameter may be
    /// a short one in space. How far (mm) the disc is off for that at most.
    fn without_tiny(&mut self, radius: f64) -> f64 {
        let all = std::mem::take(&mut self.pieces);
        let mut lost = 0.0;
        // Those before the first that stays, and how far they go.
        let (mut first, mut passed) = (Vec::new(), 0.0);
        for mut piece in all {
            let [lo, hi] = piece.span;
            if let Some(long) = piece.short(piece.span, radius) {
                let Some(before) = self.pieces.last_mut() else {
                    passed += long;
                    first.push(piece);
                    continue;
                };
                if let Some(over) = before.short([lo, hi], radius) {
                    lost += long + over;
                    before.span[1] = hi;
                    continue;
                }
            }
            if self.pieces.is_empty()
                && let Some([from, _]) = first.first().map(|p: &Piece| p.span)
            {
                if let Some(over) = piece.short([from, lo], radius) {
                    lost += passed + over;
                    piece.span[0] = from;
                } else {
                    self.pieces.append(&mut first);
                }
            }
            self.pieces.push(piece);
        }
        if self.pieces.is_empty() {
            lost += passed;
        }
        lost
    }

    /// It moved by a turn and a step to start where `before` ends and as that goes, as they are apart now
    /// by `joint`; and how far (mm) that moves the disc of `radius` at most. It stays where it is where that
    /// is no farther than [`TINY`].
    fn onto(&self, before: &Self, joint: &Joint, radius: f64) -> Option<(Self, f64)> {
        let [way, along] = joint.ways.map(UnitVec3::as_vec);
        let across = along.cross(way);
        let (sin, cos) = (across.length(), along.dot(way));
        let at = self.jet(self.span()[0])?[0];
        let to = before.jet(before.span()[1])?[0];
        let mut wide = 0.0_f64;
        for piece in &self.pieces {
            wide = wide.max(piece.farthest(at));
        }
        let far = (joint.gap + fmath::atan2(sin, cos) * (wide + radius)).next_up();
        if far <= TINY || sin == 0.0 {
            let step = to - at;
            let stays = far <= TINY;
            let moved = if stays {
                self.clone()
            } else {
                self.moved(|v| v, step.map(Ivl::from))
            };
            return Some((moved, if stays { 0.0 } else { far }));
        }
        let axis = (across / sin).map(Ivl::from);
        let (s, c) = (Ivl::from(sin), Ivl::from(cos));
        let turned = |v: Vec3<Ivl>| {
            let on = axis * (axis.dot(v) * (Ivl::from(1.0) - c));
            v * c + axis.cross(v) * s + on
        };
        let step = to.map(Ivl::from) - turned(at.map(Ivl::from));
        Some((self.moved(turned, step), far))
    }

    /// It turned by `turned`, and then moved by `step`.
    fn moved(&self, turned: impl Fn(Vec3<Ivl>) -> Vec3<Ivl>, step: Vec3<Ivl>) -> Self {
        let place = |v: Vec3<Ivl>| turned(v) + step;
        let of = |piece: &Piece| Piece {
            of: match &piece.of {
                Of::Turn(turn) => Of::Turn(Turn {
                    centre: place(turn.centre),
                    x: turned(turn.x),
                    y: turned(turn.y),
                    axes: turn.axes,
                }),
                Of::Powers(powers) => Of::Powers(Powers {
                    about: place(powers.about),
                    factors: powers.factors.iter().map(|v| turned(*v)).collect(),
                    weights: powers.weights.clone(),
                    ..*powers
                }),
            },
            span: piece.span,
        };
        Self {
            entity: self.entity,
            part: self.part,
            pieces: self.pieces.iter().map(of).collect(),
        }
    }

    /// The line or the arc that it is, and how far (mm) the disc of `radius` is off along that at most:
    /// no farther than [`TINY`]. `None` where it is neither.
    pub(crate) fn exact(&self, radius: f64) -> Option<(Exact, f64)> {
        let [lo, hi] = self.span();
        if let [
            Piece {
                of: Of::Turn(turn), ..
            },
        ] = self.pieces.as_slice()
        {
            let [centre, x, y] = [turn.centre, turn.x, turn.y].map(|v| v.map(Ivl::mid));
            let [a, b] = turn.axes;
            let axis = x.cross(y).normalized()?.as_vec();
            let arc = Exact::Arc {
                centre,
                axis,
                radius: a,
                turn: hi - lo,
            };
            return (a.total_cmp(&b).is_eq()).then_some((arc, 0.0));
        }
        let [from, to] = [self.jet(lo)?[0], self.jet(hi)?[0]];
        let along = (to - from).normalized()?.as_vec();
        let mut off = 0.0_f64;
        for piece in &self.pieces {
            off = off.max(piece.off_line(from, along, radius)?);
        }
        (off <= TINY).then_some((Exact::Line, off))
    }

    /// Whether two of its pieces meet at `t`, or it starts there.
    pub(crate) fn meets(&self, t: f64) -> bool {
        let at = self.pieces.binary_search_by(|p| p.span[0].total_cmp(&t));
        at.is_ok()
    }

    /// Where it starts and ends in its own parameter.
    pub(crate) fn span(&self) -> [f64; 2] {
        let first = self.pieces.first().map_or(f64::NAN, |p| p.span[0]);
        let last = self.pieces.last().map_or(f64::NAN, |p| p.span[1]);
        [first, last]
    }

    /// The piece that the parameter `t` is on, the later one where two meet.
    pub(crate) fn on(&self, t: f64) -> Option<&Piece> {
        let next = self.pieces.partition_point(|p| p.span[0] <= t);
        self.pieces.get(next.saturating_sub(1))
    }

    /// The point at `t` and the first two derivatives there.
    pub(crate) fn jet(&self, t: f64) -> Option<[Vec3; 3]> {
        Some(self.on(t)?.jet(t))
    }

    /// How much it bends at `t`: one over the radius of curvature.
    pub(crate) fn bend(&self, t: f64) -> f64 {
        let Some([_, v, a]) = self.jet(t) else {
            return f64::NAN;
        };
        let speed = v.length();
        v.cross(a).length() / (speed * speed * speed)
    }
}

impl Piece {
    /// Whether it runs in the parameter of a spline, a line or a parabola, not in an angle.
    pub(crate) fn is_polynomial(&self) -> bool {
        matches!(self.of, Of::Powers(_))
    }

    /// The point at `t` and the first two derivatives there.
    pub(crate) fn jet<T: Scalar>(&self, t: T) -> [Vec3<T>; 3] {
        match &self.of {
            Of::Turn(turn) => turn.jet(t),
            Of::Powers(powers) => powers.jet(t),
        }
    }

    /// How far (mm) any point of the disc of `radius` that faces along it goes at most for one of the
    /// parameter, anywhere in `over`: as far as the path, and as the disc turns. `None` where it may stand
    /// still.
    fn rate(&self, over: Ivl, radius: f64) -> Option<f64> {
        let [_, v, a] = self.jet(over);
        let speed = v.norm();
        let rate = speed + Ivl::from(radius) * a.norm() / speed;
        (speed.lo > 0.0 && rate.is_finite()).then_some(rate.hi)
    }

    /// How far (mm) the disc of `radius` along its curve goes at most over the parameters `over`, on it or
    /// past it, where that is no farther than [`TINY`].
    fn short(&self, [lo, hi]: [f64; 2], radius: f64) -> Option<f64> {
        let rate = self.rate(Ivl::new(lo, hi), radius)?;
        let long = (Ivl::from(rate) * (Ivl::from(hi) - Ivl::from(lo))).hi;
        (long <= TINY).then_some(long)
    }

    /// In how many parts [`Self::slowest`] looks at it.
    pub(crate) const PARTS: u8 = 64;

    /// The least speed on it: 0 where it is not known to be more, as at a cusp.
    pub(crate) fn slowest(&self) -> f64 {
        let [lo, hi] = self.span.map(Ivl::from);
        let all = Ivl::from(f64::from(Self::PARTS));
        let at = |k: u8| lo + (hi - lo) * (Ivl::from(f64::from(k)) / all);
        let speed = |k: u8| {
            let [_, v, _] = self.jet(at(k).hull(at(k + 1)));
            let speed = v.norm();
            if speed.is_finite() {
                speed.lo.max(0.0)
            } else {
                0.0
            }
        };
        (0..Self::PARTS).map(speed).fold(f64::INFINITY, f64::min)
    }

    /// In how many parts [`Self::farthest`] looks at it.
    pub(crate) const LOOKS: u8 = 16;

    /// How far (mm) it goes from the point `from` at most.
    fn farthest(&self, from: Vec3) -> f64 {
        let [lo, hi] = self.span.map(Ivl::from);
        let at =
            |k: u8| lo + (hi - lo) * (Ivl::from(f64::from(k)) / Ivl::from(f64::from(Self::LOOKS)));
        let from = from.map(Ivl::from);
        let far = |k: u8| (self.jet(at(k).hull(at(k + 1)))[0] - from).norm().hi;
        (0..Self::LOOKS).map(far).fold(0.0, f64::max)
    }

    /// How far (mm) the disc of `radius` along it is at most from that along the line from the point `from`
    /// in the direction `along`: by its centre, and as it leans. `None` where that is not known.
    fn off_line(&self, from: Vec3, along: Vec3, radius: f64) -> Option<f64> {
        let Of::Powers(powers) = &self.of else {
            return None;
        };
        if !powers.weights.is_empty() {
            return None;
        }
        let along = along.map(Ivl::from);
        let mut centre = (powers.about - from.map(Ivl::from)).cross(along).norm();
        // How fast it goes aside.
        let mut aside = Ivl::from(0.0);
        let mut power = Ivl::from(0.0);
        for factor in &powers.factors {
            let off = factor.cross(along).norm();
            centre = centre + off;
            aside = aside + off * power;
            power = power + Ivl::from(1.0);
        }
        let lean = aside * powers.rate / Ivl::from(self.slowest());
        // The sine is of a small angle: no more than a part in a million short of it.
        let off = centre + lean * Ivl::from(radius * 1.000_001);
        off.hi.is_finite().then_some(off.hi)
    }

    /// The least radius of curvature on it, where that is known in closed form.
    ///
    /// Between the ends of its two axes that of an ellipse goes one way: it is least at an end of
    /// the long axis, or where the path ends short of one.
    pub(crate) fn tightest(&self) -> Option<f64> {
        let Of::Turn(Turn { axes: [a, b], .. }) = self.of else {
            return None;
        };
        let [lo, hi] = self.span;
        let quarter = std::f64::consts::FRAC_PI_2;
        // The first end of the long axis on the way or past it.
        let phase = if a >= b { 0.0 } else { quarter };
        let turns = ((lo - phase) / (2.0 * quarter)).ceil();
        if phase + turns * 2.0 * quarter <= hi {
            return Some(a.min(b) * a.min(b) / a.max(b));
        }
        let at = |t: f64| {
            let (s, c) = fmath::sin_cos(t);
            let speed = fmath::hypot(a * s, b * c);
            speed * speed * speed / (a * b)
        };
        Some(at(lo).min(at(hi)))
    }
}

impl Powers {
    /// The line between two points, over the parameters `span`.
    fn between(ends: [Point3; 2], [lo, hi]: [f64; 2]) -> Self {
        let [a, b] = ends.map(|p| p.to_vec().map(Ivl::from));
        Self {
            from: Ivl::from(lo),
            rate: Ivl::from(1.0) / (Ivl::from(hi) - Ivl::from(lo)),
            about: a,
            factors: vec![Vec3::ZERO.map(Ivl::from), b - a],
            weights: Vec::new(),
        }
    }

    /// A parabola, which runs evenly along its tangent at the vertex.
    fn of_parabola(p: &Parabola) -> Self {
        let frame = p.frame();
        let focal = Ivl::from(p.focal().mm());
        let across = Ivl::from(2.0) * focal * Ivl::from(p.sense().sign());
        let along = |axis: Vec3, by: Ivl| axis.map(|a| Ivl::from(a) * by);
        Self {
            from: Ivl::from(0.0),
            rate: Ivl::from(1.0),
            about: frame.origin().to_vec().map(Ivl::from),
            weights: Vec::new(),
            factors: vec![
                Vec3::ZERO.map(Ivl::from),
                along(frame.y().as_vec(), across),
                along(frame.x().as_vec(), focal),
            ],
        }
    }

    /// The span of `n` that the knot `at` starts.
    ///
    /// The points of the span alone are the values of its polar form at so many of its first knot and so
    /// many of its last, and the factors are their differences. With weights that is so of each point times
    /// its weight, and of these: the points count from one of their own, so that how far they are from the
    /// origin does not matter.
    fn of_span(n: &NurbsCurve<3>, at: usize) -> Option<Self> {
        let degree = n.degree();
        let knots = n.knots();
        let knot = |k: usize| knots.get(k).map(|k| Ivl::from(*k));
        let [lo, hi] = [knot(at)?, knot(at + 1)?];
        let first = at.checked_sub(degree)?;
        let points = n.points().get(first..=at)?.iter();
        let points: Vec<Vec3<Ivl>> = points.map(|p| Vec3::from_array(p.map(Ivl::from))).collect();
        let about = *points.first()?;
        let polar = |near: &[Vec3<Ivl>], last: usize| {
            let mut d = near.to_vec();
            for round in 1..=degree {
                let t = if round > degree - last { hi } else { lo };
                let mut next = Vec::with_capacity(d.len());
                for (i, pair) in d.windows(2).enumerate() {
                    let &[p, q] = pair else { return None };
                    let from = knot(first + round + i)?;
                    let to = knot(at + 1 + i)?;
                    let part = (t - from) / (to - from);
                    next.push(p + (q - p) * part);
                }
                d = next;
            }
            d.first().copied()
        };
        let factors = |near: &[Vec3<Ivl>]| {
            let all = (0..=degree).map(|last| polar(near, last));
            differences(all.collect::<Option<_>>()?)
        };
        let uneven = |w: &&[f64]| {
            w.windows(2)
                .any(|w| matches!(w, [a, b] if a.total_cmp(b).is_ne()))
        };
        // Those of this span alone matter.
        let weights = n.weights().and_then(|w| w.get(first..=at)).filter(uneven);
        let none = Ivl::from(0.0);
        let from = points.iter().map(|p| *p - about);
        let (points, weights) = match weights {
            None => (from.collect(), Vec::new()),
            Some(w) => {
                let times = from.zip(w).map(|(p, w)| p * Ivl::from(*w));
                let alone: Vec<_> = w
                    .iter()
                    .map(|w| Vec3::new(Ivl::from(*w), none, none))
                    .collect();
                let weights = factors(&alone)?.iter().map(|w| w.x).collect();
                (times.collect::<Vec<_>>(), weights)
            }
        };
        Some(Self {
            from: lo,
            rate: Ivl::from(1.0) / (hi - lo),
            about,
            factors: factors(&points)?,
            weights,
        })
    }

    fn jet<T: Scalar>(&self, t: T) -> [Vec3<T>; 3] {
        let rate = T::of(self.rate);
        let u = (t - T::of(self.from)) * rate;
        let none = Vec3::new(T::lift(0.0), T::lift(0.0), T::lift(0.0));
        // By Horner's rule: the value, its first derivative, and half its second.
        let (mut p, mut v, mut a) = (none, none, none);
        for factor in self.factors.iter().rev() {
            a = a * u + v;
            v = v * u + p;
            p = p * u + factor.map(T::of);
        }
        if !self.weights.is_empty() {
            let (mut w, mut dw, mut ddw) = (none.x, none.x, none.x);
            for factor in self.weights.iter().rev() {
                ddw = ddw * u + dw;
                dw = dw * u + w;
                w = w * u + T::of(*factor);
            }
            // The derivatives of what times `w` is the other.
            let over = T::lift(1.0) / w;
            p = p * over;
            v = (v - p * dw) * over;
            a = (a - v * dw - p * ddw) * over;
        }
        let about = self.about.map(T::of);
        [about + p, v * rate, a * (rate * rate * T::lift(2.0))]
    }
}

/// The factors for each power of the polynomial with the controls `row` over a span from 0 to 1: the
/// differences of these, times how many ways there are to take so many of the degree.
fn differences(mut row: Vec<Vec3<Ivl>>) -> Option<Vec<Vec3<Ivl>>> {
    let (mut factors, mut ways) = (Vec::with_capacity(row.len()), 1.0);
    let mut left = f64::from(u32::try_from(row.len().checked_sub(1)?).ok()?);
    let mut taken = 1.0;
    while let Some(&first) = row.first() {
        factors.push(first * Ivl::from(ways));
        row = row
            .windows(2)
            .filter_map(|w| Some(*w.get(1)? - *w.first()?))
            .collect();
        ways = ways * left / taken;
        left -= 1.0;
        taken += 1.0;
    }
    Some(factors)
}

impl Turn {
    fn jet<T: Scalar>(&self, t: T) -> [Vec3<T>; 3] {
        let Self { centre, x, y, .. } = self;
        let [centre, x, y] = [centre, x, y].map(|v| v.map(T::of));
        let (s, c) = t.sin_cos();
        let out = x * c + y * s;
        [centre + out, y * c - x * s, out * T::lift(-1.0)]
    }

    fn of_circle(c: &Circle) -> Self {
        let frame = c.frame();
        let along = |axis: Vec3, by: f64| axis.map(|a| Ivl::from(a) * Ivl::from(by));
        let radius = c.radius().mm();
        Self {
            centre: frame.origin().to_vec().map(Ivl::from),
            x: along(frame.x().as_vec(), radius),
            y: along(frame.y().as_vec(), radius * c.sense().sign()),
            axes: [radius; 2],
        }
    }

    fn of(e: &Ellipse) -> Self {
        let frame = e.frame();
        let along = |axis: Vec3, by: f64| axis.map(|a| Ivl::from(a) * Ivl::from(by));
        let axes = [e.semi_x().mm(), e.semi_y().mm()];
        Self {
            centre: frame.origin().to_vec().map(Ivl::from),
            x: along(frame.x().as_vec(), axes[0]),
            y: along(frame.y().as_vec(), axes[1] * e.sense().sign()),
            axes,
        }
    }
}

/// The parameters from `lo` to `hi` as a Taylor model.
pub(crate) fn over([lo, hi]: [f64; 2]) -> Tm {
    let [lo, hi] = [lo, hi].map(Ivl::from);
    let half = Ivl::from(0.5);
    Tm::from_poly(&[(lo + hi) * half, (hi - lo) * half], Ivl::from(0.0))
}

/// `v` as long as one, where it is proved to be longer than nothing.
pub(crate) fn unit(v: &Vec3<Tm>) -> Option<Vec3<Tm>> {
    let v = *v;
    let square = v.dot(v);
    square
        .range()
        .is_positive()
        .then(|| v * square.sqrt_tm().recip())
}

/// Whether `f` is proved to be more than nothing everywhere. Its range is bounded term by term, which
/// is too far off where it has a low minimum: there it is bounded on a small part of it at a time, by
/// the terms about the middle of that.
pub(crate) fn is_positive(f: &Tm) -> bool {
    const PARTS: u32 = 32;
    let part = |k: u32| {
        let half = 1.0 / f64::from(PARTS);
        let at = Tm::from_points(&[f64::from(2 * k + 1) * half - 1.0, half]);
        let sum = Tm::constant(Ivl::from(0.0));
        let sum = f.c.iter().rev().fold(sum, |sum, c| (sum * at).add_ivl(*c));
        sum.with_rem(f.rem).range().is_positive()
    };
    f.range().is_positive() || (0..PARTS).all(part)
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;

    use super::*;

    /// Each span of a spline is the spline: at its ends and between them, with its derivatives, and in
    /// plain numbers as in ranges.
    #[test]
    fn a_span_is_the_spline_there() {
        let points = [
            [0.0, 1.0, 2.0],
            [3.0, -1.0, 0.5],
            [4.0, 5.0, 1.0],
            [7.0, 2.0, -3.0],
            [9.0, 4.0, 4.0],
            [12.0, 0.0, 1.0],
        ];
        let square = vec![1.0, 1.0, 1.0, 1.5, 3.0, 3.5, 5.0, 5.0, 5.0];
        let cubic = vec![1.0, 1.0, 1.0, 1.0, 1.5, 3.0, 5.0, 5.0, 5.0, 5.0];
        let twice = vec![1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 5.0, 5.0, 5.0, 5.0];
        let uneven = vec![1.0, 0.7, 2.0, 1.5, 0.9, 1.0];
        for (degree, knots, weights) in [
            (2, &square, None),
            (3, &cubic, None),
            (3, &twice, None),
            (2, &square, Some(&uneven)),
            (3, &cubic, Some(&uneven)),
        ] {
            let knots = KnotVector::new(degree, knots.clone()).unwrap();
            let n = NurbsCurve::new(knots, points.to_vec(), weights.cloned()).unwrap();
            let curve = Curve::Nurbs(std::sync::Arc::new(n.clone()));
            for at in n.knot_vector().span_indices() {
                let powers = Powers::of_span(&n, at).unwrap();
                let (lo, hi) = (n.knots()[at], n.knots()[at + 1]);
                for k in 0..=8 {
                    let t = lo + (hi - lo) * f64::from(k) / 8.0;
                    let [p, v, _] = powers.jet(t);
                    assert!(p.to_point().distance(curve.point(t)) < 1e-13, "{t}");
                    // What such a step leaves out is a fourth of that of one twice as long.
                    let h = 5e-6;
                    let [[from, v0, _], [to, v1, _]] = [t - h, t + h].map(|t| powers.jet(t));
                    let [_, _, a] = powers.jet(t);
                    assert!(((to - from) / (2.0 * h) - v).length() < 1e-7, "{t}");
                    assert!(((v1 - v0) / (2.0 * h) - a).length() < 1e-7, "{t}");
                    let [held, _, _] = powers.jet(Ivl::from(t));
                    for (held, p) in held.to_array().into_iter().zip(p.to_array()) {
                        assert!(held.lo <= p && p <= held.hi && held.hi - held.lo < 1e-11);
                    }
                }
            }
        }
    }

    /// A piece that is next to nothing in space and long in its parameter is not left out where the one
    /// beside it, run on over that, goes far: here `50 t^3 + v t` up to 0 and `v t` after it, which meet
    /// smoothly to the second derivative. Where both are short it is, and both are told.
    #[test]
    fn a_short_piece_is_left_out_where_its_neighbour_stays_near() {
        let v = 3.0 / f64::from(u32::MAX);
        let run = |knots: [f64; 3], points: [f64; 5], [from, to]: [f64; 2]| {
            let [a, b, c] = knots;
            let knots = KnotVector::new(3, vec![a, a, a, a, b, c, c, c, c]).unwrap();
            let points = points.map(|x| [x, 0.0, 0.0]).to_vec();
            let n = NurbsCurve::new(knots, points, None).unwrap();
            let curve = Curve::Nurbs(std::sync::Arc::new(n));
            let range = Extent1d::new(from, to).unwrap();
            let mut runs = Run::of(&CurvePiece { curve, range }, 1, 0).unwrap();
            assert_eq!(runs.len(), 1);
            runs.remove(0)
        };
        let up = [-50.0 - v, -2.0 * v / 3.0, 0.0, 2.0 * v / 3.0, v];
        let down = up.map(|x| -x);
        let down = [down[4], down[3], down[2], down[1], down[0]];
        for (points, far) in [(up, [-50.0 - v, v]), (down, [-v, 50.0 + v])] {
            let mut run = run([-1.0, 0.0, 1.0], points, [-1.0, 1.0]);
            assert_eq!(run.without_tiny(1e-3).to_bits(), 0.0_f64.to_bits());
            assert_eq!(run.pieces.len(), 2);
            for (t, x) in [-1.0, 1.0].into_iter().zip(far) {
                assert!((run.jet(t).unwrap()[0].x - x).abs() < 1e-13, "{t}");
            }
        }
        // The same line all along, cut just past the knot in its middle or just before it.
        let h = 1e-10;
        let line = [0.0, 1.0 / 3.0, 1.0, 5.0 / 3.0, 2.0];
        for span in [[0.0, 1.0 + h], [1.0 - h, 2.0]] {
            let mut run = run([0.0, 1.0, 2.0], line, span);
            assert_eq!(run.pieces.len(), 2);
            let lost = run.without_tiny(1.0);
            assert!((1.9 * h..2.1 * h).contains(&lost), "{lost}");
            assert_eq!(run.pieces.len(), 1);
            assert_eq!(run.span(), span);
        }
    }

    /// A square with a low minimum off its middle is told from one that touches nothing.
    #[test]
    fn a_low_minimum_is_more_than_nothing() {
        let x = Tm::from_points(&[0.3, 1.0]);
        for (more, is) in [(1.0, true), (1e-2, true), (0.0, false), (-1e-9, false)] {
            assert_eq!(is_positive(&(x * x).add_ivl(Ivl::from(more))), is, "{more}");
        }
    }

    /// The sine and the cosine of a range of angles hold those of each of them, and by no more than a few
    /// roundings of the angle where the range is as long as a wall is between two stations.
    #[test]
    fn a_sine_holds_all_of_its_angles() {
        for (lo, hi, wide) in [
            (0.0, 0.05, 1e-15),
            (-7.0, -6.2, 1e-9),
            (100.0, 100.4, 1e-12),
        ] {
            let (sin, cos) = over([lo, hi]).sin_cos();
            for k in 0..=64 {
                let u = f64::from(k) / 32.0 - 1.0;
                let t = f64::midpoint(lo, hi) + u * (hi - lo) / 2.0;
                let (s, c) = fmath::sin_cos(t);
                for (of, at) in [(sin, s), (cos, c)] {
                    let held = of.at(u);
                    assert!(held.lo <= at + 1e-15 && at - 1e-15 <= held.hi, "{t}");
                    assert!(held.hi - held.lo < wide + 1e-14, "{t}: {held:?}");
                }
            }
        }
    }
}
