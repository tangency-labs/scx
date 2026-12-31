// Written for solidcorex. Apache-2.0.
//! A corner of four faces with one edge unlike the other three (row PF11003, the pin's `side_of_other`:
//! [`odd_edge`], which the plane route's `mixed` in scx-offset asks too), for the split of a corner
//! ([`split`](super::split)).
//!
//! **The sides.** Three edges convex and one concave: the body is `(P or Q) and R and S` near the corner,
//! `P` and `Q` the faces at the odd edge, so a corner off `P` or `Q` stands outside it (the other of the
//! two takes over from it there) and one off `R` or `S` inside it. With one edge convex and three concave
//! the complement is so, and the sides turn round. A blind notch whose wall comes flush with the block's
//! side: the side, the front, the notch's floor and its wall meet in one corner, and moved, the floor and
//! the side get an edge. A corner with an edge not read ([`Work::edge_turns`]), or two edges of each kind,
//! is not told by this rule and is split as before. The edges are read, and paid for, before that is
//! known: a reading that fails or runs out ends the split of such a corner too.
//!
//! **A folded edge.** The wall may be tangent to the side there, the block coming to nothing between them:
//! such faces fold back on each other, and their bends tell how the edge turns ([`fold`]).
//!
//! **Two places.** Folded faces, moved, may cross the third face at two places as near the old corner as each
//! other, one to each side of it. The corner is the one where the edge still turns so
//! ([`Work::turn_moved`], which is where the pin reads the turn). A place where it is seen to turn the
//! other way is none; one where that cannot be read may be the corner, so then no place is taken
//! ([`only`]). Nor is one where another place may have gone unseen ([`Work::met_by`]). This is asked for
//! each corner of three by itself; a pair of them that stands, but on other sides than the rule's, may
//! still be taken at the mitre (docs of [`split`](super::split)).
//!
//! **Beside a knot.** A face's normal and bend may step across a line of its surface, and a foot lies on
//! such a line only to rounding. So a surface is read at the foot and at both sides of every line within
//! the tolerance of it ([`Work::beside`]): between two of them it is one formula. The lines are walked
//! from the foot each way, up to the first proved farther than that over its whole length: a way over
//! the surface to anything past it leaves the tolerance on that line. The foot and the line are both
//! enclosed from the net's own numbers ([`Isoline`]): where large ones cancel, the point they leave says
//! nothing of how far it is off. A line is read at its own knot,
//! never at a copy of it a period away, which rounds to one side. An offset has the lines of its base,
//! which its net need not have; its net tells how far they are, and the place is not read where the
//! offset goes on past an end of its net that may be within the tolerance, nor beside a line of an
//! offset of a procedural surface, which is read on one side of it only. The surface tells only what
//! it tells at all of them, and nothing where its lines cannot be told, or are too many.
//!
//! **Left.** The way an edge leaves the corner is its curve's at that end alone: a kink of the curve
//! itself within the tolerance is read from one side.
//!
//! **A tie.** Distances are compared as intervals ([`off`]). A place, or a part of a section, is passed
//! over only where it is proved nearer or farther than the corner by more than the tolerance, and two
//! places are one only where they are proved thinner apart than the resolution.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_bodyq::{BodyqError, Convexity, convex_at_metered, odd_edge};
use scx_brep::{EdgeId, FaceId, Fin, VertexId};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{CurveSurfaceHit, Definition, Generator, Surface, SurfaceError, intersect_curve};

use super::{NewCurve, Work, absent};
use crate::error::{LocalDefect, LocalError};
use crate::motion::TANGENT_ANGLE;

/// How an edge turns at a corner ([`Work::edge_turns`]).
#[derive(Clone, Copy)]
pub(super) struct Turn {
    convex: bool,
    /// Its faces fold back on each other there.
    folds: bool,
}

/// A corner of four faces with one edge unlike the other three (module docs).
pub(super) struct Odd {
    /// The edges' turns, edge `i` between faces `i` and `i + 1`.
    turns: [Turn; 4],
    /// For each face, the side of its new surface the corner of the other three stands on, as the
    /// sign of the height over its natural normal.
    pub(super) signs: [f64; 4],
}

impl Odd {
    /// How edge `i`, counted round and round, turns.
    pub(super) const fn turn(&self, i: usize) -> Turn {
        let [a, b, c, d] = self.turns;
        match i % 4 {
            0 => a,
            1 => b,
            2 => c,
            _ => d,
        }
    }
}

/// A face at a point: its unit normal out of the body, and the vector its surface bends by across an
/// edge. One, or one for each side of the lines beside the point (module docs).
type Looks = Vec<(Vec3, Vec3)>;

/// The most lines of a surface across one axis that are read beside a foot: more are not told.
const MOST_LINES: usize = 4;

/// The knots, or the spans of a curve, walked between two asks of the budget and the stop.
const BLOCK: usize = 64;

/// A point of a curve, as computed and as enclosed at the same parameter.
type Met = (Point3, Point3<Ivl>);

/// Places on a surface, each with the side it is read from along either axis.
type Reads = Vec<(Point2, [Approach; 2])>;

/// Whose knots are the lines of a surface across an axis.
enum Knots<'a> {
    Net(&'a NurbsSurface<3>, ParamAxis),
    Generator(Arc<NurbsCurve<3>>),
}

/// The lines of a surface across an axis: the knots inside `ends`, and where it repeats (`closed`) the
/// cut between its ends, named by the last of them.
struct Lines<'a> {
    knots: Knots<'a>,
    ends: [f64; 2],
    closed: bool,
    /// Whether the surface's parameter is the knots' negated.
    flip: bool,
    /// Whether the surface is read on the side of a line that is asked for: an offset of a procedural
    /// surface is read above it whichever that is.
    sided: bool,
}

/// One axis of a surface about its foot.
struct Along<'a> {
    axis: ParamAxis,
    /// The foot's parameter, inside `ends`, and how far it may be off where it was moved there: by the
    /// size of what was given, which may be many periods out.
    x: f64,
    slack: f64,
    /// Those of the net's box, and whether the surface goes on past each.
    ends: [f64; 2],
    open: [bool; 2],
    /// The period of a surface whose net is one whole turn.
    turn: Option<f64>,
    lines: Option<Lines<'a>>,
}

impl Along<'_> {
    /// `None` where `x` is not on the net, or was moved by whole periods to where it may lie on either side
    /// of an end: the two places are one on the surface only, not on the net it is measured on.
    fn new(s: &Surface, net: &NurbsSurface<3>, axis: ParamAxis, x: f64) -> Option<Self> {
        let d = s.domain();
        let d = if axis == ParamAxis::U { d.u } else { d.v };
        let (a, b) = net.knot_vector(axis).ends();
        let edge = rounding(&[a, b]);
        let (open, turn) = match d {
            ParamDomain::Bounded(d) => ([d.min() < a - edge, d.max() > b + edge], None),
            ParamDomain::Periodic { period, .. } => {
                let whole = (b - a - period).abs() <= edge;
                ([!whole; 2], whole.then_some(period))
            }
            _ => ([true; 2], None),
        };
        let on = Self {
            axis,
            x,
            slack: 0.0,
            ends: [a, b],
            open,
            turn,
            lines: None,
        };
        if a <= x && x <= b {
            return Some(on);
        }
        let slack = rounding(&[x, a, b]);
        if let Some(period) = d.period() {
            let x = a + (x - a).rem_euclid(period);
            return (a <= x - slack && x + slack <= b).then_some(Self { x, slack, ..on });
        }
        (a - slack <= x && x <= b + slack).then(|| Self {
            x: x.clamp(a, b),
            slack,
            ..on
        })
    }

    /// Where the foot may be, on the net: what is left out lies past an end the surface does not go round,
    /// off it or on the part whose end is asked for ([`Work::beside`]).
    fn about(&self) -> Ivl {
        let [a, b] = self.ends;
        Ivl::new(
            (self.x - self.slack).clamp(a, b),
            (self.x + self.slack).clamp(a, b),
        )
    }
}

/// The most that a sum of a few parameters, none larger than these, is off by: `of` are the terms that
/// went into it, not what it came to.
fn rounding(of: &[f64]) -> f64 {
    16.0 * f64::EPSILON * of.iter().map(|x| x.abs()).sum::<f64>()
}

/// How the formula of a surface changes across an axis.
enum Changes<'a> {
    Nowhere,
    At(Lines<'a>),
    /// Not told for a short stretch of it: a sweep along a path or a screw, a surface in a volume.
    Unknown,
}

impl<'a> Changes<'a> {
    fn of(s: &'a Surface, axis: ParamAxis) -> Self {
        let net = |n: &'a NurbsSurface<3>, closed: bool| {
            let (a, b) = n.knot_vector(axis).ends();
            Self::At(Lines {
                knots: Knots::Net(n, axis),
                ends: [a, b],
                closed,
                flip: false,
                sided: true,
            })
        };
        let of = |g: Generator, range: Extent1d, closed: bool| match g {
            Generator::Line { .. } | Generator::Conic { .. } => Self::Nowhere,
            Generator::Nurbs(n) => Self::At(Lines {
                knots: Knots::Generator(n),
                ends: [range.min(), range.max()],
                closed,
                flip: false,
                sided: true,
            }),
            _ => Self::Unknown,
        };
        let p = match s {
            Surface::Nurbs(n) => return net(n, n.period(axis).is_some()),
            Surface::Procedural(p) => p,
            // one formula all over
            _ => return Self::Nowhere,
        };
        match (p.definition(), axis) {
            (Definition::Blend(b), _) => net(b.net(), b.net().period(axis).is_some()),
            // its net need not have a knot at a line of its base (row PF11003)
            (Definition::Offset(o), _) => match Self::of(o.base(), axis) {
                Self::At(lines) => {
                    let [u, v] = o.flip();
                    let against = if axis == ParamAxis::U { u } else { v };
                    Self::At(Lines {
                        flip: lines.flip != against,
                        sided: matches!(o.base(), Surface::Nurbs(_)),
                        ..lines
                    })
                }
                other => other,
            },
            (Definition::Revolution(r), ParamAxis::V) => of(r.generator(), r.range(), false),
            (Definition::Extrusion(e), ParamAxis::U) => of(e.generator(), e.range(), false),
            (Definition::DraftWall(w), ParamAxis::U) => of(w.generator(), w.range(), w.closes()),
            (Definition::Revolution(_), ParamAxis::U)
            | (Definition::Extrusion(_) | Definition::DraftWall(_), ParamAxis::V) => Self::Nowhere,
            _ => Self::Unknown,
        }
    }
}

impl Lines<'_> {
    fn knots(&self) -> &KnotVector {
        match &self.knots {
            Knots::Net(n, axis) => n.knot_vector(*axis),
            Knots::Generator(n) => n.knot_vector(),
        }
    }

    /// Whether there is a line at all.
    fn any(&self) -> bool {
        let [a, b] = self.ends;
        let inside = |(k, _): (f64, usize)| k > a && k < b;
        self.closed || self.knots().breakpoints_from(a).take(3).any(inside)
    }

    /// The lines from the knots' parameter `y` on, upward, and downward, nearest first and round past the
    /// cut, each with the turns it is away; a line at `y` itself is in one of the two at least. Each is
    /// found by bisection, as it is asked for.
    fn from(&self, y: f64) -> [Box<dyn Iterator<Item = (f64, f64)> + '_>; 2] {
        let ([a, b], kv) = (self.ends, self.knots());
        let up = move |y: f64, turns: f64| {
            (kv.breakpoints_from(y).map(|(k, _)| k))
                .take_while(move |&k| k < b)
                .filter(move |&k| k > a)
                .map(move |k| (k, turns))
        };
        let down = move |y: f64, turns: f64| {
            (kv.breakpoints_down_from(y).map(|(k, _)| k))
                .take_while(move |&k| k > a)
                .filter(move |&k| k < b)
                .map(move |k| (k, turns))
        };
        let round = |from: f64, turns: f64| self.closed.then_some((from, turns)).into_iter();
        [
            Box::new(
                up(y, 0.0)
                    .chain(round(b, 0.0))
                    .chain(round(a, 1.0).flat_map(move |(a, n)| up(a, n))),
            ),
            Box::new(
                down(y, 0.0)
                    .chain(round(b, -1.0))
                    .chain(round(b, -1.0).flat_map(move |(b, n)| down(b, n))),
            ),
        ]
    }

    /// The knots' parameter of the surface's `x`, between the ends: by whole periods where the surface
    /// repeats. `None` where it is past an end by more than rounding.
    fn home(&self, x: f64) -> Option<f64> {
        let [a, b] = self.ends;
        let y = if self.flip { -x } else { x };
        let y = if self.closed && y.is_finite() && !(a <= y && y <= b) {
            a + (y - a).rem_euclid(b - a)
        } else {
            y
        };
        let slack = rounding(&[y, a, b]);
        (a - slack <= y && y <= b + slack).then(|| y.clamp(a, b))
    }

    /// The two sides of the line `k`, each by the surface's parameter that is on that side of it.
    fn sides(&self, k: f64) -> [(f64, Approach); 2] {
        let [a, b] = self.ends;
        let above = if self.closed && k == b { a } else { k };
        if self.flip {
            [(-k, Approach::Above), (-above, Approach::Below)]
        } else {
            [(k, Approach::Below), (above, Approach::Above)]
        }
    }
}

/// `s` at `at` ([`Looks`]), the solid `behind` it or before it, its bends taken across an edge along
/// `leaves` where one is given, else 0. `None` where a normal or a bend is missing.
fn looks(s: &Surface, at: &Reads, behind: bool, leaves: Option<Vec3>) -> Option<Looks> {
    (at.iter())
        .map(|&(uv, sides)| {
            let n = s.normal(uv, sides)?.as_vec();
            let bend = match leaves {
                Some(leaves) => s.normal_curvature(uv, sides, n.cross(leaves))?.along,
                None => 0.0,
            };
            Some((if behind { n } else { -n }, n * bend))
        })
        .collect()
}

/// What two faces' normals and bends at an edge say of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fold {
    /// The faces fold back on each other, and the edge is convex, or concave.
    Folds { convex: bool },
    /// They do not, or their bends do not tell: the angle is asked.
    Open,
    /// They say one thing on one side of a line of a surface, and another on the other.
    Unread,
}

/// How the faces `f` and `g` fold at an edge.
///
/// Faces that fold back on each other part by their bends as well as by their angle. With `t` the
/// sine between their normals and `b` the difference of their bends, square to the edge, they come
/// back within `t^2 / 2b` of each other: where that is no more than `tol` the angle tells
/// nothing (the edge itself stands no nearer to them) and the bends do. Only a difference that parts
/// the faces by more than `tol` across `size`, the part they are seen over, is one: of faces that bend
/// alike the next terms decide, which no bend tells. It is a local estimate all the same.
fn fold(f: &Looks, g: &Looks, size: f64, tol: f64) -> Fold {
    let mut told = None;
    for &(a, ka) in f {
        for &(b, kb) in g {
            // how far `g` bends into the solid from `f`
            let apart = a.dot(ka - kb);
            let folds = a.dot(b) < 0.0
                && 0.5 * apart.abs() * size * size > tol
                && a.cross(b).length_squared() <= 2.0 * tol * apart.abs();
            let now = if folds {
                Fold::Folds {
                    convex: apart > 0.0,
                }
            } else {
                Fold::Open
            };
            if told.is_some_and(|was| was != now) {
                return Fold::Unread;
            }
            told = Some(now);
        }
    }
    told.unwrap_or(Fold::Unread)
}

/// Whether an edge along `along`, as the loop of `f` runs, is convex between faces of the normals `f` and
/// `g` out of the body; `None` within the tangent angle of one line, or where the looks disagree.
fn turned(f: &Looks, g: &Looks, along: Vec3) -> Option<bool> {
    let mut told = None;
    for (a, _) in f {
        for (b, _) in g {
            let across = a.cross(*b).dot(along);
            let now = (across.abs() > fmath::sin(TANGENT_ANGLE)).then_some(across > 0.0)?;
            if told.is_some_and(|was| was != now) {
                return None;
            }
            told = Some(now);
        }
    }
    told
}

/// Whether a corner at a place has its folded edges turning as they did.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Stands {
    Same,
    /// One turns the other way: the corner is not here.
    Other,
    Unread,
}

/// The one place of `places` that is the corner: the only one that stands the `Same`, with none `Unread`.
fn only(places: &[Stands]) -> Option<usize> {
    if places.contains(&Stands::Unread) {
        return None;
    }
    let mut same = (places.iter().enumerate()).filter(|(_, s)| **s == Stands::Same);
    let (i, _) = same.next()?;
    same.next().is_none().then_some(i)
}

/// How far the box `b` is from `x`, from its nearest point to its farthest, enclosed.
fn off(b: Point3<Ivl>, x: Point3) -> Ivl {
    let along = |b: Ivl, x: f64| (b - Ivl::from(x)).square();
    (along(b.x, x.x) + along(b.y, x.y) + along(b.z, x.z)).sqrt()
}

/// The point `x` as a box of no size.
fn exactly(x: Point3) -> Point3<Ivl> {
    Point3::new(Ivl::from(x.x), Ivl::from(x.y), Ivl::from(x.z))
}

/// Whether what lies at the distances `d` from the old corner may be as near to it as the corner
/// chosen, `reach` from it, within `tol`: a tie may.
fn may_rival(d: Ivl, reach: Ivl, tol: f64) -> bool {
    let tol = Ivl::from(tol);
    d.lo <= (reach + tol).hi && d.hi >= (reach - tol).lo
}

/// Whether the places `x` and `y` are one at the resolution `zone`: exactly that far apart they are two (D190).
fn one_place(x: Point3<Ivl>, y: Point3<Ivl>, zone: f64) -> bool {
    let along = |x: Ivl, y: Ivl| (x - y).square();
    let d = (along(x.x, y.x) + along(x.y, y.y) + along(x.z, y.z)).sqrt();
    d.hi < zone
}

/// The next stretch over `knots` from `from` on, no more than [`BLOCK`] of their spans and not past `hi`:
/// where it ends, and how many spans it has at most.
fn stretch(knots: &[f64], from: f64, hi: f64) -> (f64, usize) {
    let ahead = knots.partition_point(|&k| k <= from);
    let ahead = knots.get(ahead..).unwrap_or_default();
    match ahead.get(BLOCK - 1).copied().filter(|&k| k < hi) {
        Some(next) => (next, BLOCK),
        None => (hi, ahead.partition_point(|&k| k < hi) + 1),
    }
}

/// [`stretch`] of the curve `c`, and what its box costs.
fn stretch_of(c: &Curve, from: f64, hi: f64) -> (f64, usize) {
    let Curve::Nurbs(n) = c else {
        return (hi, 1);
    };
    let (to, spans) = stretch(n.knots(), from, hi);
    // a span's box takes its Bezier points, each by de Boor's recurrence
    (to, spans * (n.degree() + 1).pow(2).div_ceil(16))
}

/// How far `c` over `[lo, hi]` is from `x`, from no farther than its nearest point to no nearer than its
/// farthest: the boxes round one [`stretch`] at a time, `pay` asked before each.
fn span_from(
    c: &Curve,
    [lo, hi]: [f64; 2],
    x: Point3,
    pay: &mut impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<Ivl, LocalError> {
    let mut all: Option<Ivl> = None;
    let mut from = lo;
    loop {
        let (to, units) = stretch_of(c, from, hi);
        pay(units)?;
        let d = off(c.enclose_over(from, to), x);
        let d = all.map_or(d, |all| all.hull(d));
        if to >= hi {
            return Ok(d);
        }
        all = Some(d);
        from = to;
    }
}

/// The line `t` across `axis` of a net, read from the `side` of it: boxes of the net itself, so that they
/// hold every rounding of its numbers, which a curve taken off it by knot insertion would not.
struct Isoline<'a> {
    net: &'a NurbsSurface<3>,
    axis: ParamAxis,
    t: f64,
    side: Approach,
}

impl Isoline<'_> {
    fn along(&self) -> &KnotVector {
        self.net.knot_vector(match self.axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        })
    }

    /// What a box over `spans` spans of it costs.
    fn units(&self, spans: usize) -> usize {
        let [p, q] = [ParamAxis::U, ParamAxis::V].map(|a| self.net.degree(a) + 1);
        spans * (p * q).div_ceil(16)
    }

    /// How far it is from `x` over `r`, enclosed.
    fn off(&self, r: Ivl, x: Point3) -> Ivl {
        let (t, any) = (Ivl::from(self.t), Approach::Above);
        let (uv, sides) = match self.axis {
            ParamAxis::U => ([t, r], [self.side, any]),
            ParamAxis::V => ([r, t], [any, self.side]),
        };
        let d = self.net.point_less(uv, sides, x.to_array());
        off(Point3::from_array(d), Point3::ORIGIN)
    }

    /// Whether it may come as near to `x` as `reach`: `false` is proved, by the boxes round ever shorter
    /// stretches of it. A distance that is the reach to a thousandth of it counts as near, and so does
    /// one that has no bound.
    fn comes_near(
        &self,
        x: Point3,
        reach: f64,
        pay: &mut impl FnMut(usize) -> Result<(), LocalError>,
    ) -> Result<bool, LocalError> {
        let (knots, (mut from, hi)) = (self.along().knots(), self.along().ends());
        while from < hi {
            let (to, _) = stretch(knots, from, hi);
            // no weight or number of a net asks for shorter ones before its box has a size
            let least = (to - from) / 1_048_576.0;
            let mut open = vec![[from, to]];
            while let Some([a, b]) = open.pop() {
                pay(self.units(stretch(knots, a, b).1 + 1))?;
                let d = self.off(Ivl::new(a, b), x);
                if d.lo > reach {
                    continue;
                }
                let mid = 0.5 * a + 0.5 * b;
                let wide = if d.is_finite() {
                    d.hi - d.lo > 1e-3 * reach
                } else {
                    b - a > least
                };
                if !(wide && a < mid && mid < b) {
                    return Ok(true);
                }
                let there = self.off(Ivl::from(mid), x);
                if there.is_finite() && there.lo <= reach {
                    return Ok(true);
                }
                open.extend([[a, mid], [mid, b]]);
            }
            from = to;
        }
        Ok(false)
    }
}

/// Whether what `run` leaves out of `c` is proved farther than `far` from `x`, and `c` not to end
/// nearer than that; `pay` as [`span_from`].
fn all_within(
    c: &Curve,
    run: &Extent1d,
    x: Point3,
    far: f64,
    pay: &mut impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<bool, LocalError> {
    let d = match c.domain() {
        ParamDomain::Bounded(d) => d,
        // the run is its whole turn
        ParamDomain::Periodic { .. } => return Ok(true),
        // a line runs away from `x` past both ends of a run that holds its foot; no other curve
        // without an end is read
        _ => {
            let past = |t: f64| off(c.point_over(Ivl::from(t)), x).lo > far;
            return Ok(matches!(c, Curve::Line(_)) && past(run.min()) && past(run.max()));
        }
    };
    for [lo, hi] in [[d.min(), run.min()], [run.max(), d.max()]] {
        // a closed piece has no end; an open one may have been cut where it ends
        let closed = lo >= hi && c.point(d.min()) == c.point(d.max());
        if !closed && span_from(c, [lo, hi.max(lo)], x, pay)?.lo <= far {
            return Ok(false);
        }
    }
    Ok(true)
}

impl Work<'_, '_> {
    /// Asks the stop and pays `units`, before they are worked.
    pub(super) fn pay(&mut self, units: usize) -> Result<(), LocalError> {
        self.stop.check().map_err(|_| LocalError::Stopped)?;
        let paid = self.budget.charge(units as u64);
        Ok(paid.map_err(SurfaceError::Exhausted)?)
    }

    /// The one edge unlike the other three ([`odd_edge`]) of the corner `v`, at `old` with its edges `size`
    /// long at most; `None` where it has none, or an edge is tangent or not read.
    pub(super) fn odd(
        &mut self,
        v: VertexId,
        (old, size): (Point3, f64),
        at: &dyn Fn(usize) -> Result<FaceId, LocalError>,
        edge: &dyn Fn(usize) -> Result<EdgeId, LocalError>,
    ) -> Result<Option<Odd>, LocalError> {
        let mut turns = [Turn {
            convex: true,
            folds: false,
        }; 4];
        for (i, turn) in turns.iter_mut().enumerate() {
            let faces = [at(i)?, at(i + 1)?];
            let Some(read) = self.edge_turns(v, (old, size), edge(i)?, faces)? else {
                return Ok(None);
            };
            *turn = read;
        }
        let Some(odd) = odd_edge(turns.map(|t| t.convex)) else {
            return Ok(None);
        };
        // The sign that a height over each face's natural normal has where the corner of the
        // other three stands. A face may be stored with the solid on either side.
        let mut signs = [-1.0; 4];
        for (i, s) in signs.iter_mut().enumerate() {
            // edge `i` runs between faces `i` and `i + 1`
            let within = odd.corner_within(i == odd.at || i == (odd.at + 1) % 4);
            if (self.solid_behind(at(i)?) == Some(false)) == within {
                *s = 1.0;
            }
        }
        Ok(Some(Odd { turns, signs }))
    }

    /// How edge `e` between `faces` turns at its end `v`, at `old`: by their bends where they fold
    /// ([`fold`]), else as [`scx_bodyq::convex_at`] reads it. `None` where the faces are tangent, or not
    /// read.
    fn edge_turns(
        &mut self,
        v: VertexId,
        (old, size): (Point3, f64),
        e: EdgeId,
        faces: [FaceId; 2],
    ) -> Result<Option<Turn>, LocalError> {
        self.pay(1)?;
        let body = self.body;
        let Some([leaves, _]) = self.leaving(e, v) else {
            return Ok(None);
        };
        let mut seen = [None, None];
        for (seen, f) in seen.iter_mut().zip(faces) {
            let s = (body.face(f).ok_or_else(|| absent(f.into()))?).surface();
            *seen = self.looks_at(s, f, old, Some(leaves))?;
            // beside its lines such a face is seen whole or not at all
            if seen.is_none() && matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
                return Ok(None);
            }
        }
        // how the normals beside the lines all have it turn, where a face has lines there
        let mut agreed = None;
        if let [Some(f), Some(g)] = &seen {
            self.pay(f.len() * g.len())?;
            match fold(f, g, size, self.tol) {
                Fold::Folds { convex } => {
                    return Ok(Some(Turn {
                        convex,
                        folds: true,
                    }));
                }
                Fold::Unread => return Ok(None),
                Fold::Open => {}
            }
            if f.len() * g.len() > 1 {
                let Some(along) = self.runs(e, v, faces[0], leaves) else {
                    return Ok(None);
                };
                let Some(convex) = turned(f, g, along) else {
                    return Ok(None);
                };
                agreed = Some(convex);
            }
        }
        let convex = match convex_at_metered(body, e, v, TANGENT_ANGLE, self.budget, self.stop) {
            Ok(Convexity::Convex) => true,
            Ok(Convexity::Concave) => false,
            Ok(_) | Err(BodyqError::Unsupported(_)) => return Ok(None),
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(e) => return Err(LocalDefect::Query(e).into()),
        };
        if agreed.is_some_and(|a| a != convex) {
            return Ok(None);
        }
        Ok(Some(Turn {
            convex,
            folds: false,
        }))
    }

    /// Face `f` seen on `s`, its old surface or its new one, at `x`, and its bends across an edge along
    /// `leaves` where one is given. `None` where it is not seen on every side of its lines there.
    fn looks_at(
        &mut self,
        s: &Surface,
        f: FaceId,
        x: Point3,
        leaves: Option<Vec3>,
    ) -> Result<Option<Looks>, LocalError> {
        let Some(behind) = self.solid_behind(f) else {
            return Ok(None);
        };
        let (uv, _) = self.foot(s, x)?;
        let Some(at) = self.beside(s, uv)? else {
            return Ok(None);
        };
        self.pay(at.len())?;
        Ok(looks(s, &at, behind, leaves))
    }

    /// Where `s` is read for its foot `uv`: there, and at both sides of each of its lines that may be within
    /// the tolerance of it, or on it to the rounding of its parameters (module docs). `None` where its
    /// lines cannot be told, or are more than [`MOST_LINES`] across an axis.
    fn beside(&mut self, s: &Surface, uv: Point2) -> Result<Option<Reads>, LocalError> {
        let above = Approach::Above;
        // for distances alone: the surface, or one near it in the same parameters
        let net = match s {
            Surface::Nurbs(n) => &**n,
            Surface::Procedural(p) => p.net(),
            _ => return Ok(Some(vec![(uv, [above; 2])])),
        };
        let mut along = Vec::with_capacity(2);
        for (axis, x) in [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)] {
            let lines = match Changes::of(s, axis) {
                Changes::Unknown => return Ok(None),
                Changes::Nowhere => None,
                Changes::At(lines) => Some(lines).filter(Lines::any),
            };
            along.push((axis, x, lines));
        }
        if along.iter().all(|(.., lines)| lines.is_none()) {
            return Ok(Some(vec![(uv, [above; 2])]));
        }
        let mut axes = Vec::with_capacity(2);
        for (axis, x, lines) in along {
            let Some(at) = Along::new(s, net, axis, x) else {
                return Ok(None);
            };
            axes.push(Along { lines, ..at });
        }
        let [u, v] = axes.as_slice() else {
            return Ok(None);
        };
        // perf: the first ask of an offset sampled when it was fitted proves its net
        let gap = match s {
            Surface::Procedural(p) => p.proved_gap(self.budget, self.stop)?,
            _ => 0.0,
        };
        // the point only names a place to measure from: how far the foot may be from it, and the line, are
        // both read from the net's own numbers, each within the gap of the surface
        let p = s.point(Point2::new(u.x, v.x));
        let mut units = 1;
        for at in [u, v] {
            let about = at.about();
            let (to, spans) = stretch(net.knot_vector(at.axis).knots(), about.lo, about.hi);
            // so many periods out that the foot may be anywhere
            if to < about.hi {
                return Ok(None);
            }
            units *= spans * (net.degree(at.axis) + 1);
        }
        self.pay(units)?;
        let foot = net.point_less([u.about(), v.about()], [above; 2], p.to_array());
        let foot = off(Point3::from_array(foot), Point3::ORIGIN);
        let gaps = Ivl::from(gap) * Ivl::from(2.0);
        let reach = (Ivl::from(self.tol) + gaps + foot).hi;
        if !reach.is_finite() {
            return Ok(None);
        }
        for at in &axes {
            let sides = [Approach::Above, Approach::Below];
            for ((t, side), open) in at.ends.into_iter().zip(sides).zip(at.open) {
                let axis = at.axis;
                let end = Isoline { net, axis, t, side };
                if open && end.comes_near(p, reach, &mut |n| self.pay(n))? {
                    return Ok(None);
                }
            }
        }
        let mut on = Vec::with_capacity(2);
        for at in &axes {
            let mut reads = vec![(at.x, above)];
            if let Some(lines) = &at.lines {
                let Some(near) = self.lines_near(net, at, lines, (p, reach))? else {
                    return Ok(None);
                };
                reads.extend(near.into_iter().flat_map(|k| lines.sides(k)));
            }
            on.push(reads);
        }
        let [us, vs] = on.as_slice() else {
            return Ok(None);
        };
        self.pay(us.len() * vs.len())?;
        let each =
            |&(u, a): &(f64, Approach)| (vs.iter()).map(move |&(v, b)| (Point2::new(u, v), [a, b]));
        Ok(Some(us.iter().flat_map(each).collect()))
    }

    /// Those of `lines`, by their knots, that may come within `reach` of the foot's point `p`: each way from
    /// there up to the first that is proved not to. What is proved is the line of the net a rounding before
    /// it, seen from the foot: all that lies past that is farther by any way that stays within reach.
    /// `None` where they are more than [`MOST_LINES`], or their two sides are not told apart.
    fn lines_near(
        &mut self,
        net: &NurbsSurface<3>,
        at: &Along<'_>,
        lines: &Lines<'_>,
        (p, reach): (Point3, f64),
    ) -> Result<Option<Vec<f64>>, LocalError> {
        let ([a, b], [lo, hi]) = (lines.ends, at.ends);
        let Some(y) = lines.home(at.x) else {
            return Ok(None);
        };
        let slack = at.slack + rounding(&[at.x, a, b, lo, hi]);
        let mut near = Vec::new();
        for (way, sign) in lines.from(y).into_iter().zip([1.0, -1.0]) {
            for (k, turns) in way {
                self.pay(1)?;
                if near.contains(&k) {
                    continue;
                }
                let before = sign * (k + turns * (b - a) - y) - slack;
                if before > 0.0 {
                    let up = (sign > 0.0) != lines.flip;
                    let t = at.x + if up { before } else { -before };
                    let t = match at.turn {
                        Some(period) if t < lo => t + period,
                        Some(period) if t > hi => t - period,
                        _ => t,
                    };
                    // past the net: the surface ends there, or its end is out of reach
                    if at.turn.is_none() && !(lo <= t && t <= hi) {
                        break;
                    }
                    // from the foot's side
                    let line = Isoline {
                        net,
                        axis: at.axis,
                        t: t.clamp(lo, hi),
                        side: if up { Approach::Below } else { Approach::Above },
                    };
                    if !line.comes_near(p, reach, &mut |n| self.pay(n))? {
                        break;
                    }
                }
                near.push(k);
                if near.len() > MOST_LINES || !lines.sided {
                    return Ok(None);
                }
            }
        }
        Ok(Some(near))
    }

    /// The two faces' passes of edge `e`; `None` where it has not two.
    fn sides_of(&self, e: EdgeId) -> Option<[Fin; 2]> {
        let mut fins = self.body.edge(e)?.fins();
        match (fins.next(), fins.next(), fins.next()) {
            (Some(a), Some(b), None) => Some([a, b]),
            _ => None,
        }
    }

    /// The unit way edge `e` runs at its end `v`, which it leaves along `leaves`, as the loop of its face `f`
    /// does seen from outside the body.
    fn runs(&self, e: EdgeId, v: VertexId, f: FaceId, leaves: Vec3) -> Option<Vec3> {
        let sense = (self.sides_of(e)?.into_iter().find(|u| u.face == f))?.sense;
        let along = leaves.normalized()?.as_vec();
        let from_start = self.body.edge(e)?.geometry().ends[0] == v;
        // along the curve, then as the loop
        let runs = from_start == ((sense == Sense::Forward) == self.solid_behind(f)?);
        Some(if runs { along } else { -along })
    }

    /// Where the corner of the new `faces` chosen at `p` stands, the end of the edges `ends` between the
    /// first two and the last two, each with how it turned: `p` where neither folds. A folded edge's
    /// faces may cross at two places as near the old corner as each other: of those, the one where the
    /// edge turns as it did; `None` where not one does, or it cannot be told (module docs).
    pub(super) fn still_turns(
        &mut self,
        v: VertexId,
        faces: [FaceId; 3],
        ends: [(EdgeId, Turn); 2],
        p: Option<Point3>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        let Some(p) = p else {
            return Ok(None);
        };
        if ends.iter().all(|(_, t)| !t.folds) {
            return Ok(Some(p));
        }
        let old = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let ([f, g, h], [(first, _), (second, _)]) = (faces, ends);
        let reach = off(exactly(p), old);
        let zone = self.res.zone().mm();
        let mut places = vec![(p, exactly(p))];
        // Each section holds every place of the three faces; one that was read whole will do.
        let mut whole = false;
        // perf: each edge's section against the third face once more, at a corner with a folded edge.
        for (e, third) in [(first, h), (second, f)] {
            let (met, mut all) = self.met_by(e, third, (old, reach), curves, corners)?;
            for (q, about) in met {
                self.pay(places.len())?;
                let near = may_rival(off(about, old), reach, self.tol);
                if !near || places.iter().any(|&(_, x)| one_place(x, about, zone)) {
                    continue;
                }
                let mut held = true;
                for g in faces {
                    let s = self.surface_of(g)?.clone();
                    held = held && self.foot(&s, q)?.1 <= self.tol;
                }
                if held {
                    places.push((q, about));
                }
                // one that is off a face says that the section is not the faces' there
                all &= held;
            }
            whole |= all;
        }
        if !whole {
            return Ok(None);
        }
        let mut stand = Vec::with_capacity(places.len());
        for &(q, _) in &places {
            let mut now = Stands::Same;
            for ((e, was), sides) in ends.into_iter().zip([[f, g], [g, h]]) {
                if !was.folds || now == Stands::Other {
                    continue;
                }
                now = match self.turn_moved(v, e, sides, q)? {
                    Some(convex) if convex == was.convex => now,
                    Some(_) => Stands::Other,
                    None => Stands::Unread,
                };
            }
            stand.push(now);
        }
        Ok(only(&stand).and_then(|i| places.get(i).map(|&(q, _)| q)))
    }

    /// The points where edge `e`'s new section meets the new surface of `third`, and whether that is every
    /// one no farther from `old` than `reach`: every piece of the section read, over its whole length
    /// there and out to where the faces were met, none of them loose or lying on `third` there.
    fn met_by(
        &mut self,
        e: EdgeId,
        third: FaceId,
        (old, reach): (Point3, Ivl),
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<(Vec<Met>, bool), LocalError> {
        let far = (reach + Ivl::from(self.tol)).hi;
        self.pay(1)?;
        let Some([a, b]) = self.sides_of(e).map(|s| s.map(|u| u.face)) else {
            return Ok((Vec::new(), false));
        };
        // Two moved faces are met only as far as their margins past their boxes
        // (`Work::face_extent`), and an edge of two kept ones has one curve of their section. The
        // section over the whole work box then: that holds every place a corner may move to.
        let near = |f: &FaceId| self.reaches.get(f).is_none_or(|&m| m > far);
        let had = curves
            .get(&e)
            .filter(|c| c.picks().is_some() && [a, b].iter().all(near));
        let again;
        let section = if let Some(c) = had {
            c
        } else {
            let (a, b) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
            again = match self.section_of(e, &a, &b, corners) {
                Err(e) if e.refused() => return Ok((Vec::new(), false)),
                met => met?,
            };
            &again
        };
        let Some(picks) = section.picks() else {
            return Ok((Vec::new(), false));
        };
        let mut whole = picks.loose(e).is_none() && !picks.certified().is_empty();
        let s = self.surface_of(third)?.clone();
        let over = self.extent(&s, corners)?;
        let mut met = Vec::new();
        for piece in picks.certified() {
            self.pay(1)?;
            let c = &piece.curve;
            let Some(run) = self.run_about(c, old, corners)? else {
                whole = false;
                continue;
            };
            whole = whole && all_within(c, &run, old, far, &mut |n| self.pay(n))?;
            self.calls += 1;
            for hit in intersect_curve(c, &run, &s, &over, self.res, self.budget, self.stop)? {
                self.pay(1)?;
                match hit {
                    CurveSurfaceHit::Point { t, point, .. } => {
                        met.push((point, c.point_over(Ivl::from(t))));
                    }
                    CurveSurfaceHit::Overlap { t } => {
                        // met all along: no list of places, unless none of it is a rival
                        let d = span_from(c, [t.min(), t.max()], old, &mut |n| self.pay(n))?;
                        whole = whole && !may_rival(d, reach, self.tol);
                    }
                }
            }
        }
        Ok((met, whole))
    }

    /// Whether edge `e`, between faces `[f, g]`, is convex at its new end `x`: the faces' new
    /// normals there, out of the body, turn about the way the edge runs along `f` (the pin's
    /// `CornerEdge::convex`). `None` where they lie within the tangent angle of one line still, the edge
    /// has turned that near to square to the way it left `v`, or a normal is not read, or not one
    /// (module docs).
    fn turn_moved(
        &mut self,
        v: VertexId,
        e: EdgeId,
        [f, g]: [FaceId; 2],
        x: Point3,
    ) -> Result<Option<bool>, LocalError> {
        self.pay(1)?;
        let along = (self.leaving(e, v)).and_then(|[leaves, _]| self.runs(e, v, f, leaves));
        let Some(along) = along else {
            return Ok(None);
        };
        let mut seen = [None, None];
        for (seen, face) in seen.iter_mut().zip([f, g]) {
            let s = self.surface_of(face)?.clone();
            *seen = self.looks_at(&s, face, x, None)?;
        }
        let [Some(f), Some(g)] = &seen else {
            return Ok(None);
        };
        self.pay(f.len() * g.len())?;
        Ok(turned(f, g, along))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeShape, UseGeom};
    use scx_curve::Curve2;
    use scx_num::Proofs;
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs_surface::Net;
    use scx_surface::{Extrusion, Offset, Plane, Procedural, WholeBox};

    use super::*;
    use crate::replace::reach_extent_tests::beside_open;

    const TOL: f64 = 1e-5;

    /// The sheet of `x` and `z` across `u`, of `degree` over `knots`, a unit long along `y`.
    fn sheet(degree: usize, knots: &[f64], across: &[[f64; 2]]) -> Surface {
        let u = KnotVector::new(degree, knots.to_vec()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = (across.iter()).flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]]);
        let net = Net::new(across.len(), 2, points.collect()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// `s` with its two parameters the other way round, its natural normal turned with them.
    fn across(s: &Surface) -> Surface {
        let Surface::Nurbs(n) = s else {
            panic!("a sheet is a net");
        };
        Surface::Nurbs(Arc::new(n.swapped()))
    }

    /// `s` as a corner sees it at its foot `uv`.
    fn seen(s: &Surface, uv: Point2, behind: bool, leaves: Option<Vec3>) -> Option<Looks> {
        let body = cube();
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let any = body.faces().next().unwrap().id();
        let mut work = beside_open(&body, BTreeMap::new(), any, budget, stop);
        looks(s, &work.beside(s, uv).unwrap()?, behind, leaves)
    }

    /// The plane z = 0 and `s`, folded together at its line `u`, the solid between them.
    fn folded(s: &Surface, u: f64) -> Fold {
        let flat = Surface::Plane(Plane::new(Frame::WORLD));
        let f = seen(&flat, Point2::ORIGIN, true, Some(Vec3::Y)).unwrap();
        // the sheet's natural normal is up as well, and down with its parameters the other way round
        let g = seen(s, Point2::new(u, 0.5), false, Some(Vec3::Y)).unwrap();
        let turned = seen(&across(s), Point2::new(0.5, u), true, Some(Vec3::Y)).unwrap();
        assert!(f[0].0.dot(g[0].0) < -0.9);
        let told = fold(&f, &g, 1.0, TOL);
        assert_eq!(told, fold(&f, &turned, 1.0, TOL));
        assert_eq!(told, fold(&g, &f, 1.0, TOL));
        told
    }

    /// How an edge along `y` turns between z = 0 and the sheet of `degree` of `across` at `u`.
    fn creased(degree: usize, knots: &[f64], ends: &[[f64; 2]], u: f64) -> Option<bool> {
        let s = sheet(degree, knots, ends);
        let g = seen(&s, Point2::new(u, 0.5), true, None).unwrap();
        turned(&vec![(Vec3::Z, Vec3::ZERO)], &g, Vec3::Y)
    }

    /// Bends that differ tell a fold. Those of z = 0 and z = x^3 or -x^3 at x = 0 do not, though the one
    /// sheet leaves over the plane and the other under it: neither is called either.
    #[test]
    fn faces_that_bend_alike_do_not_tell_how_they_fold() {
        let mut told = Vec::new();
        for s in [1.0, -1.0] {
            let bent = [[0.0, 0.0], [0.5, 0.0], [1.0, s]];
            told.push(folded(
                &sheet(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &bent),
                0.0,
            ));
            // x^3 from x = 0 on, and with x = 0 inside the sheet
            let half = [[0.0, 0.0], [1.0 / 3.0, 0.0], [2.0 / 3.0, 0.0], [1.0, s]];
            let whole = [[-1.0, -s], [-1.0 / 3.0, s], [1.0 / 3.0, -s], [1.0, s]];
            let knots = |from: f64| [from, from, from, from, 1.0, 1.0, 1.0, 1.0];
            for (from, across) in [(0.0, half), (-1.0, whole)] {
                let cubic = sheet(3, &knots(from), &across);
                assert!((cubic.point(Point2::new(0.5, 0.0)).z - 0.125 * s).abs() < 1e-15);
                let got = folded(&cubic, 0.0);
                assert!(!matches!(got, Fold::Folds { .. }), "{s} {from}: {got:?}");
            }
        }
        let folds = |convex| Fold::Folds { convex };
        assert!(told == [folds(true), folds(false)] || told == [folds(false), folds(true)]);
    }

    /// At a knot a sheet may bend one way before it and the other after it. Its foot lies there to
    /// rounding, on either side; no side is called the face's.
    #[test]
    fn a_step_at_a_knot_is_not_read_from_one_side() {
        let knots = [-1.0, -1.0, -1.0, 0.0, 1.0, 1.0, 1.0];
        let bent =
            |[a, b]: [f64; 2]| sheet(2, &knots, &[[-1.0, a], [-0.5, 0.0], [0.5, 0.0], [1.0, b]]);
        for u in [0.0, 1e-13, -1e-13] {
            assert_eq!(folded(&bent([1.0, -1.0]), u), Fold::Unread);
            assert_eq!(folded(&bent([-1.0, 1.0]), u), Fold::Unread);
            let [up, down] = [[1.0, 2.0], [-1.0, -2.0]].map(|ends| folded(&bent(ends), u));
            assert!(
                matches!((up, down), (Fold::Folds { convex: a }, Fold::Folds { convex: b }) if a != b)
            );
            let creased = |a: f64, b: f64| {
                let ends = [[-1.0, a], [0.0, 0.0], [1.0, b]];
                creased(1, &[-1.0, -1.0, 0.0, 1.0, 1.0], &ends, u)
            };
            assert_eq!(creased(1.0, 1.0), None);
            assert!(creased(-1.0, 2.0).is_some());
        }
    }

    /// Far out in its parameter a step of the tolerance is less than one place of it, and the foot
    /// is on the knot itself: both sides of it are read all the same.
    #[test]
    fn a_step_far_out_in_the_parameter_is_read_from_both_sides() {
        // 2^38, either way
        for far in [274_877_906_944.0, -274_877_906_944.0] {
            assert_eq!(far + TOL, far);
            let bent = |a: f64, b: f64| {
                let knots = [-1.0, -1.0, -1.0, 0.0, 1.0, 1.0, 1.0].map(|k| k + far);
                let s = sheet(2, &knots, &[[-1.0, a], [-0.5, 0.0], [0.5, 0.0], [1.0, b]]);
                folded(&s, far)
            };
            assert_eq!(bent(1.0, -1.0), Fold::Unread);
            assert_eq!(bent(-1.0, 1.0), Fold::Unread);
            assert!(matches!(bent(1.0, 1.0), Fold::Folds { .. }));
            let creased = |a: f64, b: f64| {
                let knots = [-1.0, -1.0, 0.0, 1.0, 1.0].map(|k| k + far);
                creased(1, &knots, &[[-1.0, a], [0.0, 0.0], [1.0, b]], far)
            };
            assert_eq!(creased(1.0, 1.0), None);
            assert!(creased(-1.0, 1.0).is_some());
        }
    }

    /// A span shorter than the tolerance, between two that agree, has a say: it may be the one the foot
    /// is on. Read from either end of it, and with the sheet's parameter the other way.
    #[test]
    fn a_span_shorter_than_the_tolerance_is_read() {
        const H: f64 = 1e-6;
        // `x` and `z` turned over, so that the sheet runs back through the same points
        let back = |knots: &[f64], ends: &[[f64; 2]]| {
            let knots: Vec<f64> = knots.iter().rev().map(|k| -k).collect();
            (knots, ends.iter().rev().copied().collect::<Vec<_>>())
        };
        for (dips, want) in [(true, false), (false, true)] {
            // up, down over `H` and up again, or up all along
            let s = if dips { -1.0 } else { 1.0 };
            let ends = [[-1.0, -1.0], [0.0, 0.0], [H, s * H], [1.0, 1.0 - H + s * H]];
            let knots = [-1.0, -1.0, 0.0, H, 1.0, 1.0];
            let (turned_knots, turned_ends) = back(&knots, &ends);
            for u in [0.0, H, 0.5 * H] {
                let told = creased(1, &knots, &ends, u);
                assert_eq!(told.is_some(), want, "{u}: {told:?}");
                let told = creased(1, &turned_knots, &turned_ends, -u);
                assert_eq!(told.is_some(), want, "{u} back: {told:?}");
            }
            // its slope goes 0 to -2 back from 0, by `bend` over `H`, and on by 2: a bend of 2 but for
            // the span between
            let at = 2.0 * s * H;
            let end = at + 2.0 * (1.0 - H);
            let mut z = [0.0; 5];
            let slopes = [(-2.0, 1.0), (0.0, 1.0 + H), (at, 1.0), (end, 1.0 - H)];
            for (i, (slope, run)) in slopes.into_iter().enumerate() {
                z[i + 1] = z[i] + 0.5 * slope * run;
            }
            let x = [-1.0, -0.5, 0.5 * H, 0.5 * (1.0 + H), 1.0];
            let low = z[1];
            let ends: Vec<_> = x.into_iter().zip(z).map(|(x, z)| [x, z - low]).collect();
            let knots = [-1.0, -1.0, -1.0, 0.0, H, 1.0, 1.0, 1.0];
            for u in [0.0, H] {
                let told = folded(&sheet(2, &knots, &ends), u);
                assert_eq!(matches!(told, Fold::Folds { .. }), want, "{u}: {told:?}");
                assert_eq!(told == Fold::Unread, dips);
            }
        }
    }

    /// A foot on the cut of a closed sheet, or beside it, is read on both sides of every line there,
    /// whichever end of the parameter names it: a knot a hair past the start is found from the last end
    /// too, where its copy a period on rounds to one side of it.
    #[test]
    fn a_cut_is_read_from_either_end() {
        const H: f64 = 9e-6;
        let knots = [0.0, 0.0, H, 0.5, 0.75, 1.0, 1.0];
        // the same sheet turned back: its cut lies past the short span, not before it
        let back = knots.map(|k| 1.0 - k);
        for (ends, told) in [
            ([[0.0, 0.0], [H, H], [0.5, -0.5], [-0.25, -0.25]], false),
            // rising on both sides of the cut and of the knot
            ([[0.0, 0.0], [H, H], [0.5, 0.8], [-0.25, -0.25]], true),
        ] {
            let ring: Vec<_> = ends.into_iter().chain([[0.0, 0.0]]).collect();
            for turned_back in [false, true] {
                let (mut knots, mut ring) = (knots.to_vec(), ring.clone());
                if turned_back {
                    knots = back.iter().rev().copied().collect();
                    ring.reverse();
                }
                let Surface::Nurbs(n) = sheet(1, &knots, &ring) else {
                    panic!("a sheet is a net");
                };
                let closed = NurbsSurface::clone(&n).with_period(ParamAxis::U).unwrap();
                let s = Surface::Nurbs(Arc::new(closed));
                for u in [0.0, 1.0, 0.5 * H, 1.0 - 1e-6, 1e-6, 1.0 - 0.5 * H] {
                    for (s, uv) in [
                        (s.clone(), Point2::new(u, 0.5)),
                        (across(&s), Point2::new(0.5, u)),
                    ] {
                        let flat = vec![(Vec3::Z, Vec3::ZERO)];
                        let looks = seen(&s, uv, true, None).unwrap();
                        let got = turned(&flat, &looks, Vec3::Y);
                        assert_eq!(got.is_some(), told, "{u} {turned_back}: {looks:?}");
                        let falls = looks.iter().filter(|(n, _)| n.x * n.z > 0.0).count();
                        assert_eq!(0 < falls && falls < looks.len(), !told, "{u}: {looks:?}");
                    }
                }
            }
        }
    }

    /// A line within the tolerance is found however fast the parameter runs where the foot is: a straight
    /// first piece drawn at an even pace and at an uneven one tells the same, a crease or none.
    #[test]
    fn a_line_behind_a_fast_start_is_found() {
        let knots = [-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        for (first, u) in [
            ([-33.0, 4.0, 5.0, 6.0], 0.0),
            ([-33.0, -20.0, -7.0, 6.0], 9.0 / 13.0),
        ] {
            for (turns, told) in [(true, false), (false, true)] {
                let last = if turns {
                    [5.0, 4.0, 3.0]
                } else {
                    [7.0, 8.0, 9.0]
                };
                let past = [7.0, 8.0, 9.0].into_iter().zip(last);
                let ends: Vec<[f64; 2]> = (first.into_iter().map(|x| (x, x)))
                    .chain(past)
                    .map(|(x, z): (f64, f64)| [x / 1_048_576.0, z / 1_048_576.0])
                    .collect();
                let got = creased(3, &knots, &ends, u);
                assert_eq!(got.is_some(), told, "{u}: {got:?}");
                // the parameter the other way
                let back: Vec<f64> = knots.iter().rev().map(|k| -k).collect();
                let turned: Vec<_> = ends.iter().rev().copied().collect();
                assert_eq!(creased(3, &back, &turned, -u).is_some(), told, "{u} back");
            }
        }
    }

    /// The offset of `base` by 0.01 over `[a, b]`, and the same with its first parameter turned round, each
    /// with the sign of that.
    fn offsets(base: &Surface, [a, b]: [f64; 2]) -> [(Surface, f64); 2] {
        let over = Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap();
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let out = Length::from_mm(0.01);
        let o = Offset::new(base.clone(), out, over, 1e-7, budget, stop).unwrap();
        let o = Procedural::new(Definition::Offset(o)).unwrap();
        let (back, _) = o.reversed(ParamAxis::U);
        [(o, 1.0), (back, -1.0)].map(|(o, turn)| (Surface::Procedural(Arc::new(o)), turn))
    }

    /// The least and the most that `s` bends beside `u`, across a line along `y`; `None` where not read.
    fn bends(s: &Surface, u: f64) -> Option<[f64; 2]> {
        let looks = seen(s, Point2::new(u, 0.5), true, Some(Vec3::Y))?;
        let bends = looks.iter().map(|(_, k)| k.length());
        Some(bends.fold([f64::INFINITY, 0.0], |[lo, hi], k| [lo.min(k), hi.max(k)]))
    }

    /// An offset is read on both sides of its base's lines, where its parameters run against the base's
    /// too: the bend of a sheet that steps at a knot steps on its offset. The offset of a wall drawn along
    /// a curve is read on one side of its lines only: not beside one then.
    #[test]
    fn an_offset_steps_where_its_base_does() {
        let knots = [0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0];
        let ends = [[0.0, 0.0], [0.25, 0.0], [0.5, 0.0], [1.0, 0.5]];
        let c = NurbsCurve::new(
            KnotVector::new(2, knots.to_vec()).unwrap(),
            ends.map(|[x, z]| [x, 0.0, z]).to_vec(),
            None,
        );
        let c = Curve::Nurbs(Arc::new(c.unwrap()));
        let one = Extent1d::new(0.0, 1.0).unwrap();
        let wall = Extrusion::new(&c, one, Vec3::Y, one).unwrap();
        let wall = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
        for (base, sided) in [(sheet(2, &knots, &ends), true), (wall, false)] {
            for (s, turn) in offsets(&base, [0.0, 1.0]) {
                for u in [0.25, 0.25 + 1e-7, 0.25 - 1e-7] {
                    let steps = bends(&s, turn * u).map(|[least, most]| least < 1e-3 && most > 0.5);
                    assert_eq!(steps, sided.then_some(true), "{turn} {u}");
                }
                let [least, most] = bends(&s, turn * 0.6).unwrap();
                assert!(most - least < 1e-9 && least > 0.1);
            }
            // its net ends short of the line, or on it, and the offset goes on: not read there
            for end in [0.25 - 1e-7, 0.25] {
                for (s, turn) in offsets(&base, [0.0, end]) {
                    assert_eq!(bends(&s, turn * (end - 1e-7)), None);
                    assert!(bends(&s, turn * 0.1).is_some());
                }
            }
        }
    }

    /// The offset of a closed sheet over a turn that starts elsewhere than its base's: the bend steps at the
    /// base's cut, inside the offset's net, and at none of its own ends.
    #[test]
    fn an_offset_is_read_across_its_bases_cut() {
        let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0];
        let ring = [
            [0.0, -1.0],
            [1.0, -1.0],
            [1.0, 3.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [0.0, -1.0],
        ];
        let Surface::Nurbs(n) = sheet(2, &knots, &ring) else {
            panic!("a sheet is a net");
        };
        let closed = NurbsSurface::clone(&n).with_period(ParamAxis::U).unwrap();
        for (s, turn) in offsets(&Surface::Nurbs(Arc::new(closed)), [0.5, 4.5]) {
            for u in [4.0, 4.0 + 1e-7, 4.0 - 1e-7, 0.0, 8.0] {
                let [least, most] = bends(&s, turn * u).unwrap();
                assert!(most - least > 0.4, "{turn} {u}: {least} {most}");
            }
            for u in [0.5, 4.5, 3.8] {
                let [least, most] = bends(&s, turn * u).unwrap();
                assert!(most - least < 1e-9, "{turn} {u}: {least} {most}");
            }
        }
    }

    /// A wall drawn along a curve is read on both sides of the curve's knots, far along its way too.
    #[test]
    fn an_extruded_curve_is_read_beside_its_knots() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 1.0, 1.0]).unwrap();
        let roof = vec![
            [-2.0, 0.0, -2.0],
            [-1.0, 0.0, -1.0],
            [0.0; 3],
            [1.0, 0.0, -1.0],
        ];
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, roof, None).unwrap()));
        let range = |a, b| Extent1d::new(a, b).unwrap();
        let wall = Extrusion::new(&c, range(0.0, 1.0), Vec3::Y, range(0.0, 1e3)).unwrap();
        let s = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
        for (u, both) in [
            (0.5, true),
            (0.5 + 1e-7, true),
            (0.5 - 1e-7, true),
            (0.4, false),
        ] {
            let looks = seen(&s, Point2::new(u, 900.0), true, None).unwrap();
            let falls = looks.iter().filter(|(n, _)| n.x * n.z > 0.0).count();
            assert_eq!(0 < falls && falls < looks.len(), both, "{u}: {looks:?}");
        }
    }

    /// A line of a net is near or proved not to be, out to the reach itself.
    #[test]
    fn a_line_is_near_out_to_the_reach() {
        // the parabola z = x^2 / 100 over 200, along the line v = 0
        let bent = [[-100.0, 100.0], [0.0, -100.0], [100.0, 100.0]];
        let Surface::Nurbs(net) = sheet(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &bent) else {
            panic!("a sheet is a net");
        };
        let line = Isoline {
            net: &net,
            axis: ParamAxis::V,
            t: 0.0,
            side: Approach::Above,
        };
        for (z, want) in [
            (0.0, true),
            (0.999 * TOL, true),
            (TOL, true),
            (1.01 * TOL, false),
        ] {
            let near = line.comes_near(Point3::new(0.0, 0.0, -z), TOL, &mut |_| Ok(()));
            assert_eq!(near.unwrap(), want, "{z}");
        }
    }

    /// The foot of a net whose large heights cancel is off by their rounding, not by that of the small
    /// height they leave: a crease that near to the tolerance is read on both sides all the same, and one
    /// clearly farther is not.
    #[test]
    fn heights_that_cancel_do_not_hide_a_line() {
        // the tolerance the corner is made with
        const TOL: f64 = 2e-5;
        let sheet = |high: f64, h: f64| {
            let m = 1e-4;
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
            let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let rows = [
                (0.0, [high, -2.0 * m, -high]),
                (0.1 * h, [h - m; 3]),
                (0.1, [-m; 3]),
            ];
            let points = rows.into_iter().flat_map(|(x, z)| {
                let [a, b, c] = z;
                [[x, 0.0, a], [x, 0.5, b], [x, 1.0, c]]
            });
            let net = Net::new(3, 3, points.collect()).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
        };
        for high in [4096.0, 524_288.0] {
            // 1.99999999e-5 away, and a tenth farther than the tolerance
            for (h, told) in [(0.000_019_900_743, None), (1.1 * TOL, Some(false))] {
                let s = sheet(high, h);
                for (s, uv, behind) in [
                    (s.clone(), Point2::new(0.0, 0.5), true),
                    (across(&s), Point2::new(0.5, 0.0), false),
                ] {
                    let looks = seen(&s, uv, behind, None).unwrap();
                    let got = turned(&vec![(Vec3::Z, Vec3::ZERO)], &looks, Vec3::Y);
                    assert_eq!(got, told, "{high} {h}: {looks:?}");
                }
            }
        }
    }

    /// A foot named many periods out is off by the rounding of that number, which here is a good part of
    /// the way to the crease: read on both sides, as the crease itself is, or not at all.
    #[test]
    fn a_foot_many_periods_out_is_not_told_apart_from_a_near_line() {
        let ends = [
            [0.0, 0.0],
            [0.5, 0.5],
            [0.5, -0.5],
            [-0.25, -0.25],
            [0.0, 0.0],
        ];
        let Surface::Nurbs(n) = sheet(1, &[0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0], &ends) else {
            panic!("a sheet is a net");
        };
        let closed = NurbsSurface::clone(&n).with_period(ParamAxis::U).unwrap();
        let s = Surface::Nurbs(Arc::new(closed));
        let sides = |u: f64| seen(&s, Point2::new(u, 0.5), true, None).map(|l| l.len());
        // 1e-3 of the parameter from the crease at 0.25
        assert_eq!(sides(0.249), Some(1));
        assert!(sides(1e12 + 0.249).is_none_or(|n| n > 1));
    }

    /// A foot moved by whole periods to within its rounding of the cut may be on the other side of it, where
    /// other lines are near: not read. The domain starts a little past 0, so that what is moved rounds
    /// to the start, and the foot itself is a little before the end.
    #[test]
    fn a_foot_moved_to_the_cut_is_not_read_from_one_side() {
        let (a, far) = (1.0 / 65_536.0, 1_099_511_627_776.0);
        let u = KnotVector::new(1, vec![a, a, 0.25, 1.0, 1.0 + a, 1.0 + a]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 0.75, 1.0, 1.0]).unwrap();
        // narrow at u = 1 alone: the crease at v = 0.75 is 2.5e-6 from the middle there
        let rows = [
            (0.0, 0.0, 1.0),
            (0.25, 0.25, 1.0),
            (1.0, 0.0, 1e-5),
            (0.0, 0.0, 1.0),
        ];
        let points = rows.into_iter().flat_map(|(x, z, wide)| {
            [0.0_f64, 0.75, 1.0].map(|v| [x, wide * (v - 0.5), z + (v - 0.75).max(0.0)])
        });
        let net = Net::new(4, 3, points.collect()).unwrap();
        let n = NurbsSurface::new(u, v, net, None).unwrap();
        let n = n.with_period(ParamAxis::U).unwrap();
        let back = n.reversed(ParamAxis::U);
        for (n, turn) in [(n, 1.0), (back, -1.0)] {
            let s = Surface::Nurbs(Arc::new(n));
            let t = across(&s);
            let sides = |u: f64| {
                let of = |s, uv| seen(s, uv, true, None).map(|l| l.len());
                let got = of(&s, Point2::new(turn * u, 0.5));
                assert_eq!(got, of(&t, Point2::new(0.5, turn * u)), "{turn} {u}");
                got
            };
            // the foot itself, on the line u = 1 and beside v = 0.75: there and both sides of each
            assert_eq!(sides(1.0), Some(9));
            // the same place, named many periods out
            assert_eq!(sides(far), None);
            // a period out, on the cut itself
            assert_eq!(sides(2.0 + a), None);
            // clear of the cut it is read, as near as it is known
            assert_eq!(sides(0.5), Some(1));
            assert_eq!(sides(1.5), Some(1));
            assert_eq!(sides(far + 0.5), Some(1));
        }
    }

    /// An offset fitted within an estimate alone is read as a proved one is: its gap is proved first.
    #[test]
    fn an_offset_of_estimated_gap_is_read_beside_its_lines() {
        let knots = [0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0];
        let base = sheet(
            2,
            &knots,
            &[[0.0, 0.0], [0.25, 0.0], [0.5, 0.0], [1.0, 0.5]],
        );
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let (out, how) = (Length::from_mm(0.01), (1e-7, Proofs::Sample));
        let o = Offset::regular_on(base, out, over, (over, &WholeBox), how, budget, stop).unwrap();
        let o = Procedural::new(Definition::Offset(o)).unwrap();
        assert!(o.pad_is_estimate());
        let s = Surface::Procedural(Arc::new(o));
        for u in [0.25, 0.25 + 1e-7, 0.25 - 1e-7] {
            let [least, most] = bends(&s, u).unwrap();
            assert!(least < 1e-3 && most > 0.5, "{u}: {least} {most}");
        }
        let [least, most] = bends(&s, 0.6).unwrap();
        assert!(most - least < 1e-9 && least > 0.1);
    }

    /// Where a net has more lines beside the foot than are read, nothing is told of it.
    #[test]
    fn a_foot_among_many_lines_is_not_told() {
        for (lines, told) in [(MOST_LINES, true), (MOST_LINES + 1, false)] {
            let inner = (0..lines).map(|i| i as f64 * 1e-7);
            let at: Vec<f64> = [-1.0].into_iter().chain(inner).chain([1.0]).collect();
            let knots: Vec<f64> = [-1.0].iter().chain(&at).chain(&[1.0]).copied().collect();
            let flat: Vec<_> = at.iter().map(|&x| [x, 0.0]).collect();
            let s = sheet(1, &knots, &flat);
            let got = seen(&s, Point2::new(0.0, 0.5), true, None);
            assert_eq!(got.is_some(), told, "{lines}");
        }
    }

    /// A tie counts: what is as far as the tolerance from the corner's distance is a rival, on either
    /// side, and two places exactly the resolution apart are two.
    #[test]
    fn a_tie_is_not_passed_over() {
        let reach = Ivl::from(0.5);
        let tol = 1.0 / 65536.0;
        for (d, want) in [
            (0.5 + tol, true),
            (0.5 - tol, true),
            (0.5 + 1.001 * tol, false),
            (0.5 - 1.001 * tol, false),
        ] {
            assert_eq!(may_rival(Ivl::from(d), reach, tol), want, "{d}");
        }
        // a stretch that runs by the corner's distance
        assert!(may_rival(Ivl::new(0.1, 0.9), reach, tol));
        for at in [Point3::ORIGIN, Point3::new(1e5, -2e5, 3.0)] {
            let by = |d: f64| one_place(exactly(at), exactly(at + Vec3::new(0.0, 0.0, d)), 1e-5);
            assert!(by(0.0) && by(9.9e-6) && !by(1.01e-5));
        }
        let up = |d: f64| {
            one_place(
                exactly(Point3::ORIGIN),
                exactly(Point3::new(0.0, 0.0, d)),
                1e-5,
            )
        };
        assert!(!up(1e-5) && up(0.999_999 * 1e-5));
    }

    /// Of two places one is the corner only where the other is seen not to be.
    #[test]
    fn an_unread_rival_leaves_no_corner() {
        use Stands::{Other, Same, Unread};
        for (places, want) in [
            (&[Same][..], Some(0)),
            (&[Same, Other], Some(0)),
            (&[Other, Same], Some(1)),
            (&[Same, Same], None),
            (&[Same, Unread], None),
            (&[Unread, Same], None),
            (&[Other, Other], None),
            (&[Unread], None),
            (&[], None),
        ] {
            assert_eq!(only(places), want, "{places:?}");
        }
    }

    /// The cube of side 10 from the origin.
    fn cube() -> Brep {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let size = [Length::from_mm(10.0); 3];
        scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// A section that runs along the third face where a corner could be tells no list of places; one
    /// that crosses it, or runs along it only farther out, does.
    #[test]
    fn a_section_along_the_third_face_is_not_read_whole() {
        let body = cube();
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let any = body.faces().next().unwrap().id();
        let e = (body.edges())
            .find(|e| {
                let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
                ends.iter().all(|p| p.x.abs() + p.y.abs() < 1e-9)
            })
            .unwrap();
        let sides: Vec<_> = e.fins().map(|f| f.face).collect();
        let face = |up: Vec3| {
            let f = body.faces().find(|f| {
                let n = f
                    .surface()
                    .normal(Point2::new(0.0, 0.0), [Approach::Above; 2])
                    .unwrap();
                !sides.contains(&f.id()) && n.as_vec().dot(up).abs() > 0.9
            });
            f.unwrap().id()
        };
        let third = face(Vec3::Z);
        let corners = core::array::from_fn(|i| {
            let at = |bit: usize| if i & bit == 0 { -20.0 } else { 30.0 };
            Point3::new(at(1), at(2), at(4))
        });
        let plane = |at: Point3, n: Vec3, x: Vec3| {
            Surface::Plane(Plane::new(Frame::new(at, n, x).unwrap()))
        };
        let old = Point3::ORIGIN;
        for (s, want) in [
            // across the edge's line, and along it
            (plane(Point3::ORIGIN, Vec3::Z, Vec3::X), true),
            (
                plane(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.0), Vec3::Z),
                false,
            ),
        ] {
            let mut work = beside_open(&body, BTreeMap::from([(third, s)]), any, budget, stop);
            let [a, b] = [sides[0], sides[1]].map(|f| body.face(f).unwrap().surface().clone());
            let section = work.section_of(e.id(), &a, &b, &corners).unwrap();
            let curves = BTreeMap::from([(e.id(), section)]);
            let (met, whole) = work
                .met_by(e.id(), third, (old, Ivl::from(1.0)), &curves, &corners)
                .unwrap();
            assert_eq!((met.len(), whole), (usize::from(want), want));
            // a margin short of the reach, or no curve given: the section is cut again
            work.reaches = sides.iter().map(|&f| (f, 0.5)).collect();
            for curves in [curves, BTreeMap::new()] {
                let again = work
                    .met_by(e.id(), third, (old, Ivl::from(1.0)), &curves, &corners)
                    .unwrap();
                assert_eq!((again.0.len(), again.1), (met.len(), whole));
            }
        }
    }

    /// A curve that ends near the corner, or whose run leaves a part near it out, is not read whole.
    #[test]
    fn a_curve_is_read_whole_out_to_the_reach_alone() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let x = Point3::new(4.0, 0.0, 0.0);
        for (run, reach, want) in [
            ([0.0, 10.0], 3.0, true),
            ([0.5, 7.5], 3.0, true),
            ([1.5, 10.0], 3.0, false),
            ([0.0, 6.5], 3.0, false),
            // a tie is not read whole
            ([0.0, 7.0], 3.0, false),
            ([0.0, 7.0], 3.0 - 1e-12, true),
            ([0.0, 10.0], 5.0, false),
        ] {
            let run = Extent1d::new(run[0], run[1]).unwrap();
            let whole = all_within(&c, &run, x, reach, &mut |_| Ok(())).unwrap();
            assert_eq!(whole, want, "{run:?} {reach}");
        }
    }

    /// What a run leaves out of a dense section is paid for a block at a time: a short grant ends there,
    /// and so does a stop set within it.
    #[test]
    fn a_long_tail_is_paid_for_in_blocks() {
        const N: usize = 50_000;
        let knots = [0.0]
            .into_iter()
            .chain((0..=N).map(|i| i as f64))
            .chain([N as f64]);
        let knots = KnotVector::new(1, knots.collect()).unwrap();
        let points = (0..=N).map(|i| [i as f64, 0.0, 0.0]).collect();
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        // the curve's own start is farther than the reach, and so is all of the tail
        let (run, x, reach) = (
            Extent1d::new(0.0, 100.0).unwrap(),
            Point3::new(50.0, 0.0, 0.0),
            40.0,
        );
        let body = cube();
        let any = body.faces().next().unwrap().id();
        // with a grant, and a stop set as the walk asks for the `stop_at`th time
        let read = |grant: u64, stop_at: usize| {
            let (mut budget, stop, mut asks) = (Budget::new(grant), Stop::new(), 0);
            let mut work = beside_open(&body, BTreeMap::new(), any, &mut budget, &stop);
            let got = all_within(&c, &run, x, reach, &mut |n| {
                assert!(n <= BLOCK, "{n}");
                asks += 1;
                if asks == stop_at {
                    stop.set();
                }
                work.pay(n)
            });
            (got.map_err(|e| e.kind()), budget.used())
        };
        let (all, used) = read(u64::MAX, usize::MAX);
        assert_eq!(all, Ok(true));
        assert!(used >= N as u64 - 100, "{used}");
        let (short, used) = read(1000, usize::MAX);
        assert_eq!(short, Err(ErrorKind::Exhausted));
        assert!(used <= 1000 + BLOCK as u64, "{used}");
        // the start takes one unit
        let (stopped, used) = read(u64::MAX, 100);
        assert_eq!(stopped, Err(ErrorKind::Cancelled));
        assert_eq!(used, 1 + 98 * BLOCK as u64);
    }

    /// The reading of a corner pays for the pieces of its edges' trims before it lists them: a short
    /// grant and a stop set between two edges end it there.
    #[test]
    fn a_dense_trim_is_paid_for_before_it_is_read() {
        const N: usize = 4000;
        let body = scx_bodyq::nurbs_twin(&cube(), &[]).unwrap().body;
        let e = body.edges().next().unwrap();
        let (e, v) = (e.id(), e.ends()[0]);
        let old = body.vertex(v).unwrap().point();
        let sides: Vec<_> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
        // the trim on the first face, the same line in N parts
        let mut draft = body.edit();
        draft
            .edit_face(sides[0], |face| {
                for u in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                    if let UseGeom::Pcurve { curve, interval } = &mut u.geom
                        && u.edge == e
                    {
                        let (lo, hi) = (interval.min(), interval.max());
                        let at = |i: usize| {
                            if i == N {
                                hi
                            } else {
                                lo + (hi - lo) * i as f64 / N as f64
                            }
                        };
                        let knots = (core::iter::once(lo)).chain((0..=N).map(at)).chain([hi]);
                        let knots = KnotVector::new(1, knots.collect()).unwrap();
                        let points = (0..=N).map(|i| curve.point(at(i))).map(|p| [p.x, p.y]);
                        let c = NurbsCurve::new(knots, points.collect(), None).unwrap();
                        *curve = Curve2::Nurbs(Arc::new(c));
                    }
                }
            })
            .unwrap();
        let dense = draft.finish(&Document::default()).unwrap().0;
        assert!(matches!(
            dense.edge(e).unwrap().shape(),
            EdgeShape::Curve { .. }
        ));
        // the corner's rows: this edge four times over
        let read = |grant: u64, stop_at: usize| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let got = {
                let mut work = beside_open(&dense, BTreeMap::new(), sides[0], &mut budget, &stop);
                let edge = |i: usize| {
                    if i == stop_at {
                        stop.set();
                    }
                    Ok(e)
                };
                work.odd(v, (old, 10.0), &|i| Ok(sides[i % 2]), &edge)
            };
            (
                got.map(|odd| odd.is_some()).map_err(|e| e.kind()),
                budget.used(),
            )
        };
        let (free, whole) = read(u64::MAX, usize::MAX);
        // four edges alike: none is unlike the others
        assert_eq!(free, Ok(false));
        assert!(whole > 4 * 5 * N as u64, "{whole}");
        let one = whole / 4;
        // a grant that ends in the second edge's trim: nothing after it is worked
        let (short, used) = read(one + 100, usize::MAX);
        assert_eq!(short, Err(ErrorKind::Exhausted));
        assert!(used <= one + 100 + 256, "{used} of {one}");
        // the grant is asked before the first trim too
        assert_eq!(read(0, usize::MAX), (Err(ErrorKind::Exhausted), 1));
        // a stop set as the third edge is asked for
        let (stopped, used) = read(u64::MAX, 2);
        assert_eq!(stopped, Err(ErrorKind::Cancelled));
        assert_eq!(used, 2 * one);
    }
}
