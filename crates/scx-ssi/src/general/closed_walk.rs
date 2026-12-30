// Written for solidcorex. Apache-2.0.
//! The walk of a closed form along its curves (research 80 `BL15s`, shared since PF2205): a
//! closed form gives each of its curves as a point of one angle `t` on one `Way` ([`Walk::at`]),
//! with the point's uv on both surfaces; the curves are cut at their tangent nodes into pieces,
//! each walked span by span until the span's bounds ([`Walk::span`]) meet the bar, then clipped
//! to both extents ([`clip`]) and made a certified branch ([`branches`]): a cubic through the
//! vertices, its tangent there the normals' cross product (C1 wherever the normals give one;
//! along its chord at a node or on a contact curve, [`Walk::normals`]), each span within
//! [`bulge`] of its chord (PF2292: a polyline's every vertex is a corner, and near a knee of
//! the curve tighter than the bar's spans they turned past Full's one degree; PF2246: a
//! polyline's sag put its crossings with a third surface past coincidence of the true
//! curve's), and pcurves through the vertices' uv, the chords' on each surface. Each form's
//! module docs give its form and its bounds (`tube`: a ring torus and a cylinder;
//! `ring_pair`: two ring tori of one size).

use core::ops::Range;
use std::borrow::Cow;
use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

use super::Traced;
use super::net::up;
use super::traced::{
    Branch, Certificate, CurveBound, End, Ends, Node, NodeKind, OnSurface, Rim, Touch,
};
use crate::SsiError;

use core::f64::consts::{FRAC_PI_2, TAU};

/// A span is halved at most this often below its first try before the pair is left to the
/// general method.
pub(super) const MAX_HALVINGS: u32 = 60;

/// A span the clip made is halved at most this often before the pair is left to the general method.
const PART_HALVINGS: u32 = 8;

/// The most vertices one piece of a closed form's walk takes (row PF2363): a hard bound on
/// the walk's memory, about a hundred megabytes a piece. A walk past it is refused,
/// [`SsiError::Stalled`] where it got to, and not answered another way: a pair the form takes
/// is walked well within it, and one that is not the form's is decided before the walk
/// (`tube::Pair::of`).
pub(super) const MAX_WALK_VERTICES: usize = 1 << 20;

/// The most the general method may spend on a pair the closed form can answer after it: three
/// quarters of what a check gives a pair of faces, so the closed form has a quarter there: four
/// units a vertex of the longest piece, which takes two (its walk, and the passes over it after) and
/// one for each step the walk tried in vain.
pub(super) const GENERAL_FIRST: u64 = 12 * MAX_WALK_VERTICES as u64;

/// Why a stretch was not walked ([`Walk::stretch`]).
pub(super) enum Unwalked {
    /// Halving does not reach the bar: the pair is the general method's.
    Unreached,
    /// The piece passed [`MAX_WALK_VERTICES`], or the budget or the stop ended it: refused.
    Ended(SsiError),
}

/// Bisection steps for a crossing of an extent's side or seam.
pub(super) const CUT_STEPS: u32 = 60;

/// Which curve of a closed form a point is on, by two signs: `sigma` and `s`, `s` zero at a
/// node where the form reads it so (each form's docs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Way {
    pub(super) sigma: f64,
    pub(super) s: f64,
}

impl Way {
    pub(super) fn side(sigma: f64) -> Self {
        Self { sigma, s: 1.0 }
    }
}

/// A point of a closed form: its angle `t` on its way, the form's own coordinate `w`, the 3D
/// point, and its STEP angles on both surfaces in the walk's order (unwrapped later).
#[derive(Clone, Copy, Debug)]
pub(super) struct Pt {
    pub(super) t: f64,
    pub(super) way: Way,
    pub(super) w: f64,
    pub(super) p: Point3,
    /// The STEP coordinates on the walk's first surface and on its second.
    pub(super) st: [f64; 2],
    pub(super) sk: [f64; 2],
    /// The point's exact distances to both surfaces (rounding included).
    pub(super) res: f64,
    /// The form's own offset (`tube`: `rho - R`), and a bound on how far the point stands
    /// from the closed form's exact point at its `t` (each form's docs).
    pub(super) off: f64,
    pub(super) fe: f64,
}

/// One stretch of a walk: the walk's angle `beta + side delta` with `delta` from `d0` to
/// `d1`, on the curve `way`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Seg {
    pub(super) side: f64,
    pub(super) way: Way,
    pub(super) d0: f64,
    pub(super) d1: f64,
}

/// A walk's piece: its vertices, and whether it is a closed loop (else node to node).
pub(super) struct Piece {
    pub(super) verts: Vec<Pt>,
    pub(super) closed: bool,
    /// The node index at each end, for an open piece.
    pub(super) nodes: [Option<usize>; 2],
}

/// Bounds of one span: the pcurves' distances from the chord on each surface and the
/// chord's distance to the intersection.
pub(super) struct Bounds {
    pub(super) on: [f64; 2],
    pub(super) to: f64,
    /// The chord's distance to a crossing of the two surfaces: `to`, but of a pair the numbers do
    /// not tell from the form's ([`Walk::told`]) only where the surfaces are proved to cross
    /// beside the span, else infinite.
    pub(super) cross: f64,
}

/// Where a form's own curve runs between two of its points ([`Walk::course`]).
#[derive(Clone, Copy, Debug)]
pub(super) struct Course {
    /// How far a point of the curve stands from the point at the same share of the chord at most,
    /// the share its angle's; infinite where that is not bounded.
    pub(super) off: f64,
    /// The most any two points of the curve there are apart, where the form knows it better than by
    /// the chord and `off` at both ends; else infinite.
    pub(super) long: f64,
    /// The coordinates of each surface's uv that are one number all along the curve.
    pub(super) still: [[bool; 2]; 2],
    /// Those that only rise or only fall along it.
    pub(super) steady: [[bool; 2]; 2],
    /// How far either point stands at most from one of the curve, with no other of the stretch
    /// beyond that in a `steady` coordinate; infinite where the form knows no better than `off`.
    pub(super) ends: f64,
}

/// A closed form walked along its curves: its points, its curves' way between two points, the
/// points' uv on both surfaces (the walk's first surface first), their periods and a span's
/// bounds.
pub(super) trait Walk {
    /// The point at the angle `t` on `way`.
    fn at(&self, t: f64, way: Way) -> Pt;
    /// The curve between two points of one piece.
    fn way(&self, a: &Pt, b: &Pt) -> Way;
    /// `a`'s uv on the walk's first surface and on its second.
    fn uvs(&self, a: &Pt) -> [Point2; 2];
    /// The periods of the two surfaces' uv.
    fn periods(&self) -> [[f64; 2]; 2];
    /// The bounds of the span from `a` to `b`.
    fn span(&self, a: &Pt, b: &Pt) -> Bounds;
    /// Where the form's curve from `a` to `b` runs, from its own derivatives: the curve
    /// [`Walk::at`] gives, not merely one of the two surfaces' crossings ([`Bounds::to`] says
    /// nothing of which). Unless `fine`, a looser bound will do where it costs less.
    fn course(&self, a: &Pt, b: &Pt, fine: bool) -> Course;
    /// The two surfaces' normals at `a` (any length, sign free), the walk's first surface
    /// first: their cross product is the curve's tangent off a node.
    fn normals(&self, a: &Pt) -> [Vec3; 2];
    /// The bar every span meets.
    fn bar(&self) -> f64;
    /// The angle a stretch's `delta`s are measured from.
    fn base(&self) -> f64;
    /// Whether the walk's first surface is the pair's second.
    fn swapped(&self) -> bool;
    /// Whether a run's curve is one along which the surfaces touch (its bound is to the
    /// surfaces, not to a crossing).
    fn contact(&self, vs: &[RunPt]) -> bool;

    /// Whether the pair's numbers tell that it is the form's. Where they do not, a run is a
    /// crossing only over the spans that prove one ([`Bounds::cross`]), and is split from the
    /// rest, beside its nodes ([`branches`]).
    fn told(&self) -> bool {
        true
    }

    /// `a`'s angle on the curve from `a` to `b` (the one [`Walk::at`] takes on
    /// [`Walk::way`]): its `t`, unless a node shared by curves on different angles (a tube's
    /// secant pair, PF2620) stands elsewhere on this one. Bisections between two points read
    /// both ends here, else one between a node and its neighbour mixes two angles.
    fn place(&self, a: &Pt, _b: &Pt) -> f64 {
        a.t
    }

    /// How far the surfaces stand from the pair the curves are of, where they are read as one a
    /// gap away: each normal is told only to it ([`tangent`]).
    fn read_across(&self) -> f64 {
        0.0
    }

    /// `v`'s uv on each surface moved into its extent, or `None` outside it.
    fn ins(&self, v: &Pt, ext: [&Extent2d; 2]) -> [Option<Point2>; 2] {
        zip3(self.uvs(v), ext, self.periods(), |uv, e, [pu, pv]| {
            inside(uv, e, pu, pv)
        })
    }

    /// Whether a span's bounds meet the bar. A pair the numbers do not tell from the form's
    /// ([`Walk::told`]) keeps a quarter of it for what parts a crossing of the surfaces from the
    /// form's curve: a span that filled the bar would prove none however little that is, and end
    /// the crossing's branch wherever the walk's steps put one.
    fn ok(&self, b: &Bounds) -> bool {
        let share = if self.told() { 1.0 } else { 0.75 };
        b.on[0] <= self.bar() && b.on[1] <= self.bar() && b.to <= share * self.bar()
    }

    /// The vertices of a stretch from its start (excluded) to its end, each span meeting
    /// the bar, none left over at the end: where a step would leave less than itself, the rest is
    /// halved, and one that fails is halved from what it tried. (A leftover span is as short as
    /// chance has it, and its direction is its points' rounding over its length: 2e-6 mm beside
    /// a pipe's node, PF6806.) One unit of `budget` a step tried, before its point is read, and
    /// `stop` with it. [`Unwalked::Unreached`] where halving does not reach the bar, and
    /// [`Unwalked::Ended`] by the budget, the stop, or where the piece's vertices in `out` reach
    /// [`MAX_WALK_VERTICES`].
    fn stretch(
        &self,
        s: &Seg,
        from: &Pt,
        out: &mut Vec<Pt>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Unwalked> {
        let total = s.d1 - s.d0;
        let mut step = total / 8.0;
        let min = total.abs() * fmath::exp2(-f64::from(MAX_HALVINGS)) + f64::EPSILON;
        let mut x = s.d0;
        let mut last = *from;
        while (s.d1 - x) * total.signum() > 0.0 {
            stop.check().map_err(|e| Unwalked::Ended(e.into()))?;
            budget.charge(1).map_err(|e| Unwalked::Ended(e.into()))?;
            let rest = s.d1 - x;
            let nx = if step.abs() >= rest.abs() {
                s.d1
            } else if 2.0 * step.abs() > rest.abs() {
                x + 0.5 * rest
            } else {
                x + step
            };
            let q = self.at(self.base() + s.side * nx, s.way);
            let d = q.p - last.p;
            let b = self.span(&last, &q);
            let b = b.lifted(bulge(
                [tangent(self, &last, d), tangent(self, &q, d)],
                &last,
                &q,
            ));
            if self.ok(&b) {
                if out.len() >= MAX_WALK_VERTICES {
                    return Err(Unwalked::Ended(SsiError::Stalled {
                        at: last.p,
                        step: Length::from_mm(d.length()),
                    }));
                }
                out.push(q);
                last = q;
                x = nx;
                // Sag and lift grow roughly as the square of the step. Growing a full
                // step by half, then halving on failure, leaves only three quarters
                // of that step (#2385). Aim at nine tenths of the bar next time.
                // Keep the old growth where a crossing needs a separate reserve.
                // Let a step too small to move the point grow again as well.
                // This only proposes a step: the bounds above still decide it.
                let used = b.on[0].max(b.on[1]).max(b.to);
                step *= if self.told() && used > 0.0 && d != Vec3::ZERO {
                    (0.9 * self.bar() / used).sqrt().clamp(1.0, 1.5)
                } else {
                    1.5
                };
            } else {
                step = 0.5 * (nx - x);
                if step.abs() < min {
                    return Err(Unwalked::Unreached);
                }
            }
        }
        Ok(())
    }
}

impl Bounds {
    /// The bounds of a span's cubic standing `lift` off its chord ([`bulge`]): each grows by
    /// it.
    pub(super) fn lifted(self, lift: f64) -> Self {
        Self {
            on: self.on.map(|x| up(x + lift)),
            to: up(self.to + lift),
            cross: up(self.cross + lift),
        }
    }
}

/// The curve's unit tangent at `a`, signed along `along`: the normals' cross product
/// ([`Walk::normals`]), or `along` itself where that has no direction beyond the normals'
/// rounding (a node, where the normals are parallel) and the gap the pair is read across
/// ([`Walk::read_across`]: at a node read so the normals are parallel but for the tilt, and
/// their cross product is the tilt's direction, not a curve's: PF7390). Any direction makes a valid span ([`bulge`] bounds what it costs);
/// this one makes it close to the curve.
pub(super) fn tangent(cx: &(impl Walk + ?Sized), a: &Pt, along: Vec3) -> Vec3 {
    let [na, nb] = cx.normals(a);
    let t = na.cross(nb);
    let (lt, la) = (t.length(), along.length());
    // the normals' rounding, each within a few units of the point's size: a cross product
    // no longer than its share of that has no direction
    let size = a.p.x.abs().max(a.p.y.abs()).max(a.p.z.abs()).max(1.0);
    let noise = (32.0 * f64::EPSILON * size + cx.read_across()) * (na.length() + nb.length());
    if lt > noise && lt.is_finite() {
        let t = t / lt;
        if t.dot(along) < 0.0 { -t } else { t }
    } else if la > 0.0 {
        along / la
    } else {
        along
    }
}

/// How far a span's cubic stands from its chord (PF2292): the span from `a` to `b`, `h`
/// long, is the Bezier cubic `a, a + t0 h / 3, b - t1 h / 3, b` on its chord-length
/// parameter, and the chord is the cubic `a, a + d / 3, b - d / 3, b` (`d = b - a`), so their
/// difference is the cubic `0, (t0 h - d) / 3, (d - t1 h) / 3, 0`: at most `3 s (1 - s) <= 3/4`
/// (its two inner Bernstein weights) times the larger of those, plus the rounding of the
/// control points.
pub(super) fn bulge(t: [Vec3; 2], a: &Pt, b: &Pt) -> f64 {
    let d = b.p - a.p;
    let h = d.length();
    let [t0, t1] = t;
    let inner = (t0 * h - d).length().max((t1 * h - d).length());
    let reach = [a.p.x, a.p.y, a.p.z, b.p.x, b.p.y, b.p.z]
        .iter()
        .fold(h, |m, x| m.max(x.abs()));
    up(0.25 * inner + 16.0 * f64::EPSILON * reach)
}

/// `x` moved by whole periods into `(-period / 2, period / 2]`.
pub(super) fn wrap(x: f64, period: f64) -> f64 {
    if period.is_finite() {
        x - (x / period).round() * period
    } else {
        x
    }
}

/// The slack an extent's side from `lo` to `hi` is read within: the rounding of its numbers.
fn slack(lo: f64, hi: f64) -> f64 {
    64.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(1.0)
}

/// Whether `uv` lies in the extent `e`, within [`slack`].
fn within(uv: Point2, e: &Extent2d) -> bool {
    let (sx, sy) = (slack(e.x_min(), e.x_max()), slack(e.y_min(), e.y_max()));
    uv.x >= e.x_min() - sx
        && uv.x <= e.x_max() + sx
        && uv.y >= e.y_min() - sy
        && uv.y <= e.y_max() + sy
}

/// `uv` moved by whole periods into the extent, within a small slack; `None` outside.
pub(super) fn inside(uv: Point2, e: &Extent2d, pu: f64, pv: f64) -> Option<Point2> {
    let fit = |x: f64, lo: f64, hi: f64, per: f64| {
        let sl = slack(lo, hi);
        let x = if per.is_finite() {
            x - ((x - lo) / per).floor() * per
        } else {
            x
        };
        if x >= lo - sl && x <= hi + sl {
            Some(x.clamp(lo, hi))
        } else if per.is_finite() && x - per >= lo - sl && x - per <= hi + sl {
            Some((x - per).clamp(lo, hi))
        } else {
            None
        }
    };
    Some(Point2::new(
        fit(uv.x, e.x_min(), e.x_max(), pu)?,
        fit(uv.y, e.y_min(), e.y_max(), pv)?,
    ))
}

/// A run's vertex: the point and its uv on both surfaces, continuous along
/// the run.
#[derive(Clone, Copy, Debug)]
pub(super) struct RunPt {
    pub(super) pt: Pt,
    pub(super) uv: [Point2; 2],
    /// Whether the clip put it there: not a vertex of the walk, which held the bounds of the spans
    /// between its own.
    pub(super) new: bool,
}

pub(super) type Run = (Vec<RunPt>, [End; 2]);

/// Whether a run ends at the walk's vertex `v` in place of its cut `q` beside it (row PF8586): where
/// a span between them would have its first two poles in one place to a curve's check
/// (`ShapeTest::StartPoles`: [`EFF_ZERO`] scaled by the place, the poles a third of the span apart;
/// the fourth third is for their own rounding). No vertex of the walk goes: it may be where two
/// stretches join, and no span's bound reaches over that. The check's measure grows with the place
/// and is no leave to end short of the extent's side: `None` where `v` may stand farther from the cut
/// than the bar, the two points' placement rounding included, and the pair is the general method's.
///
/// So it is within the two points' own error ([`Pt::fe`]) where the span does not run along the
/// curve, which comes from `past`, the vertex outside: beside a root's end the closed form's points
/// are off by the root of the rounding, 4e-10 mm on a ring of 120 mm, and a span as short stood
/// square to its neighbour, a kink to the full check (#2389).
fn ends_at(cx: &impl Walk, q: &Pt, v: &Pt, past: &Pt) -> Option<bool> {
    let d = v.p - q.p;
    let (gap, size) = (d.length(), 1.0 + v.p.max_dimension());
    // the same point is `branches`' to drop
    if gap == 0.0 {
        return Some(false);
    }
    if gap > 4.0 * EFF_ZERO * size {
        let astray = || d.dot(tangent(cx, v, v.p - past.p)) < 0.5 * gap;
        return Some(gap <= (q.fe + v.fe).min(0.5 * cx.bar()) && astray());
    }
    (up(gap + 32.0 * f64::EPSILON * size) <= cx.bar()).then_some(true)
}

/// Each surface's two sides across `u` and across `v`, where it has them.
type Sides = [[Option<[f64; 2]>; 2]; 2];

/// The two surfaces of a walk and the extents it is clipped to, in the walk's order.
#[derive(Clone, Copy)]
struct Windows<'a> {
    ext: [&'a Extent2d; 2],
    surfaces: [&'a Surface; 2],
    periods: [[f64; 2]; 2],
}

/// Where one coordinate of a stretch of the curve is, against its extent's two sides.
#[derive(Clone, Copy, PartialEq)]
enum Held {
    /// Between them all along.
    In,
    /// Past one of them all along.
    Out,
    /// Neither is proved: how many sides it may pass, whether all of one turn of the extent, and
    /// from where to where on its ends' own line (of 1) it may be between them.
    Open {
        sides: usize,
        one: bool,
        at: [f64; 2],
    },
}

impl Windows<'_> {
    /// Each surface's two sides across `u` and across `v`, `None` for a whole turn: it has a seam
    /// there and no outside.
    fn sides(&self) -> Sides {
        zip2(self.ext, self.periods, |e, [pu, pv]| {
            [([e.x_min(), e.x_max()], pu), ([e.y_min(), e.y_max()], pv)]
                .map(|([lo, hi], per)| (hi - lo < per - slack(lo, hi)).then_some([lo, hi]))
        })
    }

    /// At least how fast each coordinate of each surface moves its point (mm a unit), anywhere:
    /// nothing where that is not known.
    fn speeds(&self) -> [[f64; 2]; 2] {
        self.surfaces.map(|s| match s {
            Surface::Torus(t) => {
                let (big, small) = (t.major().mm(), t.minor().mm());
                [TURNING * (big - small).max(0.0), TURNING * small]
            }
            Surface::Cylinder(_) => [TURNING / TAU, 1.0],
            _ => [0.0; 2],
        })
    }

    /// Whether the point at `uv`, inside both extents, is within `gap` of a side of each: the way to
    /// the side along the surface, the other coordinate held, is no shorter than the distance.
    fn beside(&self, uv: [Point2; 2], gap: f64) -> [bool; 2] {
        zip3(self.surfaces, uv, self.sides(), |s, uv, [us, vs]| {
            // the angles or heights at `q`, and how far a unit of each moves the point at `uv`
            let step = |q: Point2| match s {
                Surface::Torus(t) => Some(t.to_step(q)),
                Surface::Cylinder(c) => Some(c.to_step(q)),
                _ => None,
            };
            let Some(at) = step(uv) else {
                return false;
            };
            let (across, along) = match s {
                Surface::Torus(t) => (
                    t.major().mm() + t.minor().mm() * fmath::cos(at.y),
                    (t.minor().mm(), TAU),
                ),
                Surface::Cylinder(c) => (c.radius().mm(), (1.0, f64::INFINITY)),
                _ => return false,
            };
            let near = |q: Point2| {
                step(q).is_some_and(|q| {
                    let du = wrap(q.x - at.x, TAU).abs() * across;
                    let dv = wrap(q.y - at.y, along.1).abs() * along.0;
                    up(du + dv) <= gap
                })
            };
            us.is_some_and(|us| us.iter().any(|&u| near(Point2::new(u, uv.y))))
                || vs.is_some_and(|vs| vs.iter().any(|&v| near(Point2::new(uv.x, v))))
        })
    }

    /// Where the curve's coordinates are over the span from `a` to `b`, no point of the curve
    /// farther than `by` from the point at the same share of the line between the ends' uv, as far
    /// as each coordinate goes: `by` in a coordinate is at most a quarter turn's arc to its chord
    /// over the coordinate's speed. So the curve is between two sides only where the line is between
    /// the two moved out by that. (The second number of `by` is for the coordinate's range alone:
    /// how far past the ends' own values it may go.) A coordinate that is `still` is on one side of
    /// each all along, as its ends are, and hides nothing. The extents' `sides` and the least
    /// `speeds` anywhere are the caller's, once for all its spans.
    fn held(
        &self,
        (sides, speeds): (Sides, [[f64; 2]; 2]),
        [a, b]: [[Point2; 2]; 2],
        by: [[[f64; 2]; 2]; 2],
        still: [[bool; 2]; 2],
    ) -> [[Held; 2]; 2] {
        let one = |side: Option<[f64; 2]>,
                   [x, y]: [f64; 2],
                   per: f64,
                   speed: f64,
                   by: [f64; 2],
                   still| {
            let Some([lo, hi]) = side else {
                return Held::In;
            };
            let (d, sl) = (wrap(y - x, per), slack(lo, hi));
            let [far, past] = by.map(|by| up(FRAC_PI_2 * by / speed));
            let turns = if per.is_finite() { per } else { 0.0 };
            // `x` in the turn from `lo`, and the extent's copies a turn either way
            let x = if per.is_finite() {
                x - ((x - lo) / per).floor() * per
            } else {
                x
            };
            let (least, most) = (x + d.min(0.0) - past, x + d.max(0.0) + past);
            let copies = [-1.0, 0.0, 1.0].map(|k| [lo + k * turns, hi + k * turns]);
            if copies
                .iter()
                .any(|[lo, hi]| least >= lo - sl && most <= hi + sl)
            {
                return Held::In;
            }
            let whole = most - least < per;
            if whole
                && copies
                    .iter()
                    .all(|[lo, hi]| most < lo - sl || least > hi + sl)
            {
                return Held::Out;
            }
            if still {
                return Held::In;
            }
            let once = copies.get(if per.is_finite() { 0.. } else { 2.. });
            let (mut sides, mut met, mut at) = (0, 0, [f64::INFINITY, f64::NEG_INFINITY]);
            for [lo, hi] in once.into_iter().flatten() {
                let reached = |s: &&f64| **s >= least - sl && **s <= most + sl;
                let n = [lo, hi].iter().filter(|s| reached(s)).count();
                (sides, met) = (sides + n, met + usize::from(n > 0));
                // where the line is between the two sides, each moved out
                let (lo, hi) = (lo - sl - far, hi + sl + far);
                let [from, to] = if d == 0.0 {
                    if x < lo || x > hi {
                        continue;
                    }
                    [0.0, 1.0]
                } else {
                    let [p, q] = [(lo - x) / d, (hi - x) / d];
                    [p.min(q).max(0.0), p.max(q).min(1.0)]
                };
                if from <= to {
                    at = [at[0].min(from), at[1].max(to)];
                }
            }
            Held::Open {
                sides,
                one: met <= 1,
                at,
            }
        };
        let of = |i: usize| -> Option<[Held; 2]> {
            let (side, x, y) = (sides.get(i)?, a.get(i)?, b.get(i)?);
            let (per, v) = (self.periods.get(i)?, speeds.get(i)?);
            let (by, still) = (by.get(i)?, still.get(i)?);
            Some([
                one(side[0], [x.x, y.x], per[0], v[0], by[0], still[0]),
                one(side[1], [x.y, y.y], per[1], v[1], by[1], still[1]),
            ])
        };
        let open = Held::Open {
            sides: usize::MAX,
            one: false,
            at: [0.0, 1.0],
        };
        [0, 1].map(|i| of(i).unwrap_or([open; 2]))
    }
}

/// `piece`'s vertices, and a point in each stretch its vertices do not show: where a span passes
/// over an extent narrower than itself, or over its corner, both ends are outside and a stretch
/// between them inside; over a gap in a turn both are inside; and a curve that turns beside a side
/// can come back through it. The vertices as they are where no extent has a side.
///
/// The form's own derivatives say where its curve runs over a span ([`Walk::course`]): each of its
/// points within `by` of the point at the same share of the line between the ends' uv. (Not
/// [`Bounds::to`], which says how far the chord is from the surfaces' crossing and not where the
/// curve goes on to.) So most spans are told from their ends ([`Windows::held`]). One that is not is
/// halved on the closed form until each part is told, or what it may hide is small:
///
/// - Only one side is within reach of the curve, and the coordinate it is of only rises or only falls
///   ([`Course::steady`]): the curve passes it once or not at all, and hides nothing.
/// - Each coordinate not proved inside only rises or only falls and passes the sides of one turn of
///   its extent: it is between them on one stretch, and so are all of them at once. Where that has
///   one of the ends in it, the ends show it.
/// - Only one side is within reach, and `by` within the bar: the curve goes past a side
///   it comes back through by no more than an arc over a chord of `by`. (Asked for is [`SHALLOW`] of
///   the bar; the bar itself only where two halvings have not halved `by`, which is then the points'
///   own error, or the part is the last.)
/// - More are, also ones it only runs beside: all the curve may have inside both extents is where the
///   ends' line is between the sides moved out by `by`, all of them at once. That stretch of the
///   chord, and the curve's way off it added at both ends, is no longer than two bars, or all of the
///   part is not ([`Course::long`]). (Asked for is a quarter of that, on the same terms.)
///
/// A part is the last at a quarter of the bar, or between two angles with no number between them.
/// `None` where such a one's course tells neither, or has no bound: the pair is the general
/// method's.
///
/// One unit of `budget` a vertex, for this and for the passes over it after ([`runs`],
/// [`branches`]), before any is read and also where no extent has a side; one more a part, and
/// `stop` read at each. The places of the points put in come with the list, in order.
#[expect(
    clippy::type_complexity,
    reason = "the list and the places, or neither"
)]
fn shown<'p>(
    cx: &impl Walk,
    piece: &'p Piece,
    windows: &Windows<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Cow<'p, [Pt]>, Vec<usize>)>, SsiError> {
    let vs = &piece.verts;
    stop.check()?;
    budget.charge(vs.len() as u64)?;
    let sides = windows.sides();
    if sides.iter().flatten().all(Option::is_none) {
        return Ok(Some((Cow::Borrowed(vs), Vec::new())));
    }
    let both = |v: &Pt| matches!(cx.ins(v, windows.ext), [Some(_), Some(_)]);
    let about = (sides, windows.speeds());
    // whether a span is told, how many sides are within reach of it, and how much of its line may
    // be inside both extents: the curve within `course` of the chord, and that within `on` of the
    // line between the ends' uv on each surface
    let told = |a: &Pt, b: &Pt, uv: [[Point2; 2]; 2], on: [f64; 2], course: &Course| {
        let own_res = a.res.max(b.res);
        let own = up(own_res + a.fe.max(b.fe));
        let by = zip2(on, course.still, |on, still| {
            still.map(|still| if still { own } else { up(on + course.off) })
        });
        // one that goes one way goes no farther than its ends
        let by = zip2(by, course.steady, |by, steady| {
            zip2(by, steady, |by, steady| {
                let ends = up(course.ends + own_res);
                [by, if steady { by.min(ends) } else { by }]
            })
        });
        let held = windows.held(about, uv, by, course.still);
        let held = held.as_flattened();
        let (mut sides, mut from, mut to) = (0_usize, 0.0_f64, 1.0_f64);
        let (mut steady, mut one) = (true, true);
        for (h, one_way) in held.iter().zip(course.steady.as_flattened()) {
            if let Held::Open {
                sides: n,
                one: turn,
                at,
            } = h
            {
                sides = sides.saturating_add(*n);
                steady &= one_way;
                one &= turn;
                (from, to) = (from.max(at[0]), to.min(at[1]));
            }
        }
        let known = held.contains(&Held::Out)
            || held.iter().all(|h| *h == Held::In)
            || from > to
            || (sides <= 1 && steady)
            || (steady && one && (both(a) || both(b)));
        (known, sides, to - from)
    };
    let mut out: Option<Vec<Pt>> = None;
    let mut new = Vec::new();
    let mut uv_next = vs.first().map(|v| cx.uvs(v));
    let next = vs.iter().skip(1).chain(vs.first().filter(|_| piece.closed));
    for (i, (a, b)) in vs.iter().zip(next).enumerate() {
        stop.check()?;
        if let Some(out) = &mut out {
            out.push(*a);
        }
        let uv_b = cx.uvs(b);
        let uv_a = uv_next.replace(uv_b).unwrap_or_else(|| cx.uvs(a));
        // The walk held each span's uv to the bar, but for a piece's end put on its node after.
        let on_node = !piece.closed && (i == 0 || i + 2 == vs.len());
        if !on_node {
            let course = cx.course(a, b, false);
            if told(a, b, [uv_a, uv_b], [cx.bar(); 2], &course).0 {
                continue;
            }
        }
        let way = cx.way(a, b);
        // the last point of each part, in order
        let mut parts = vec![*a];
        // with each part, the bends of the two it came from
        let mut rest = vec![(*a, *b, [f64::INFINITY; 2])];
        while let Some((a, b, [last, before])) = rest.pop() {
            stop.check()?;
            budget.charge(1)?;
            let on = cx.span(&a, &b).on;
            let course = cx.course(&a, &b, true);
            let by = up(on[0].max(on[1]) + course.off);
            let (told, sides, inside) = told(&a, &b, [cx.uvs(&a), cx.uvs(&b)], on, &course);
            let (bar, len) = (cx.bar(), (b.p - a.p).length());
            let from = cx.place(&a, &b);
            let to = from + wrap(cx.place(&b, &a) - from, TAU);
            let mid = 0.5 * (from + to);
            // where the points are off by the root of the rounding, two angles with none between them
            // may stand a bar apart
            let last_angle = mid == from || mid == to;
            let last_part = last_angle || len <= 0.25 * bar;
            let stays = by > 0.5 * before || last_part;
            let most = if stays { 2.0 * bar } else { 0.5 * bar };
            let small = up(inside * len + 2.0 * course.off).min(course.long) <= most
                || (sides <= 1 && (by <= SHALLOW * bar || (by <= bar && stays)));
            if told || small {
                parts.push(b);
                continue;
            }
            if last_part || by.is_nan() {
                return Ok(None);
            }
            let q = cx.at(mid, way);
            rest.push((q, b, [by, last]));
            rest.push((a, q, [by, last]));
        }
        // the stretches alike, but the ones the span's own ends are in
        let mut alike: Vec<&[Pt]> = parts.chunk_by(|x, y| both(x) == both(y)).collect();
        alike.pop();
        let inmost = |s: &&[Pt]| {
            let ends = [s.first()?.p, s.last()?.p];
            let far = |q: &Pt| {
                ends.map(|e| (e - q.p).length())
                    .into_iter()
                    .fold(f64::INFINITY, f64::min)
            };
            s.iter().max_by(|x, y| far(x).total_cmp(&far(y))).copied()
        };
        let hidden = alike.iter().skip(1).filter_map(inmost);
        if alike.len() > 1 {
            let out = out.get_or_insert_with(|| vs.iter().take(i + 1).copied().collect());
            let first = out.len();
            out.extend(hidden);
            new.extend(first..out.len());
        }
    }
    let vs = match out {
        Some(mut out) => {
            if !piece.closed {
                out.extend(vs.last());
            }
            Cow::Owned(out)
        }
        None => Cow::Borrowed(vs.as_slice()),
    };
    Ok(Some((vs, new)))
}

/// At least how fast an angle goes with its parameter, a turn over 1: each quarter turn is a
/// rational quadratic arc over a quarter, slowest at its ends, `4 sqrt(2)` (`2 pi` on average).
const TURNING: f64 = 4.0 * core::f64::consts::SQRT_2;

/// How far a part of a span may bend off its ends' line, in bars, and be read as straight
/// ([`shown`]).
const SHALLOW: f64 = 1.0 / 64.0;

/// The runs of `piece` inside both extents, cut where it leaves either (an end on that
/// rim) and where it crosses a periodic seam of an extent one period wide (a seam node).
fn clip(
    cx: &impl Walk,
    piece: &Piece,
    windows: &Windows<'_>,
    node_ix: &[Option<usize>],
    nodes: &mut Vec<Node>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Run>>, SsiError> {
    let Some((vs, new)) = shown(cx, piece, windows, budget, stop)? else {
        return Ok(None);
    };
    Ok(runs(cx, piece, (&vs, &new), windows, node_ix, nodes))
}

/// [`clip`] over `piece`'s vertices `vs`, which show every stretch inside, those at `new` not the
/// walk's.
fn runs(
    cx: &impl Walk,
    piece: &Piece,
    (vs, new): (&[Pt], &[usize]),
    windows: &Windows<'_>,
    node_ix: &[Option<usize>],
    nodes: &mut Vec<Node>,
) -> Option<Vec<Run>> {
    let Windows { ext, periods, .. } = *windows;
    let ins = |v: &Pt| cx.ins(v, ext);
    let both = |v: &Pt| matches!(ins(v), [Some(_), Some(_)]);
    let n = vs.len();
    if n < 2 {
        return Some(Vec::new());
    }
    // a closed loop starts at a vertex outside, where there is one
    let start = if piece.closed {
        (0..n)
            .find(|&i| vs.get(i).is_some_and(|v| !both(v)))
            .unwrap_or(0)
    } else {
        0
    };
    let count = if piece.closed { n + 1 } else { n };
    let seq: Vec<Pt> = (0..count)
        .filter_map(|k| vs.get((start + k) % n).copied())
        .collect();
    let whole = piece.closed && seq.iter().all(both);
    let mut runs: Vec<Run> = Vec::new();
    let mut cur: Vec<RunPt> = Vec::new();
    let mut cur_start = End::Rim(Rim::Both);
    let to_rp = |v: &Pt| -> Option<RunPt> {
        let [Some(t), Some(k)] = ins(v) else {
            return None;
        };
        Some(RunPt {
            pt: *v,
            uv: [t, k],
            new: false,
        })
    };
    let end_node = |end: Option<usize>| -> Option<End> {
        end.and_then(|k| node_ix.get(k).copied().flatten())
            .map(End::Node)
    };
    for (i, v) in seq.iter().enumerate() {
        let here = to_rp(v).map(|rp| RunPt {
            new: new.binary_search(&((start + i) % n)).is_ok(),
            ..rp
        });
        match (cur.is_empty(), here) {
            (true, Some(rp)) => {
                if i == 0 {
                    cur_start = if piece.closed {
                        End::Rim(Rim::Both)
                    } else {
                        end_node(piece.nodes[0]).unwrap_or(End::Rim(Rim::Both))
                    };
                    cur.push(rp);
                } else {
                    // entering: cut at the side crossed
                    let prev = seq.get(i - 1)?;
                    let (q, rim) = cut(cx, prev, v, windows);
                    cur_start = End::Rim(rim);
                    if !ends_at(cx, &q, v, prev)? {
                        cur.push(to_rp_force(cx, &q, ext, periods));
                    }
                    cur.push(rp);
                }
            }
            (false, Some(mut rp)) => {
                // a seam jump within the run: split there
                let last = *cur.last()?;
                let jump = zip3(rp.uv, last.uv, periods, |x, y, [pu, pv]| {
                    (x.x - y.x).abs() > 0.5 * pu || (x.y - y.y).abs() > 0.5 * pv
                })
                .contains(&true);
                // A run's end on the seam line itself (a node there, PF5329: a rim round's
                // torus and a boss's cylinder tangent at the torus's seam) has its uv on both
                // sides of it: the end is read on the side the run lies, and no seam is
                // crossed. Cut there, the cut stood a rounding from the end, where the closed
                // form's points are off the curve by the square root of the rounding and the
                // normals' cross product there is no tangent of it.
                let on_seam = |v: &RunPt, near: &RunPt| {
                    let uv = align(v.uv, near.uv, periods);
                    (zip2(uv, ext, within) == [true, true]).then(|| clamp(uv, ext))
                };
                let first = cur.len() == 1;
                let end = i + 1 == seq.len() && !piece.closed;
                if jump
                    && first
                    && let Some(uv) = on_seam(&last, &rp)
                {
                    if let Some(f) = cur.first_mut() {
                        f.uv = uv;
                    }
                } else if jump
                    && end
                    && let Some(uv) = on_seam(&rp, &last)
                {
                    rp.uv = uv;
                } else if jump {
                    let node = nodes.len();
                    let q = seam_cut(cx, &last, &rp, ext, periods);
                    nodes.push(Node {
                        point: q.pt.p,
                        uv: if cx.swapped() {
                            [q.uv[1], q.uv[0]]
                        } else {
                            q.uv
                        },
                        kind: NodeKind::Seam,
                        owed: None,
                    });
                    let mut endq = q;
                    endq.uv = align(q.uv, last.uv, periods);
                    cur.push(endq);
                    runs.push((core::mem::take(&mut cur), [cur_start, End::Node(node)]));
                    cur_start = End::Node(node);
                    let mut startq = q;
                    startq.uv = align(q.uv, rp.uv, periods);
                    cur.push(startq);
                }
                cur.push(rp);
            }
            (false, None) => {
                let prev = seq.get(i - 1)?;
                let (q, rim) = cut(cx, prev, v, windows);
                let mut rq = to_rp_force(cx, &q, ext, periods);
                if let Some(l) = cur.last() {
                    rq.uv = align(rq.uv, l.uv, periods);
                }
                // a run of one vertex keeps its cut: it has no other end
                if !ends_at(cx, &q, prev, v)? || cur.len() < 2 {
                    cur.push(rq);
                }
                runs.push((core::mem::take(&mut cur), [cur_start, End::Rim(rim)]));
            }
            (true, None) => {}
        }
    }
    if !cur.is_empty() {
        let end = if piece.closed {
            End::Rim(Rim::Both)
        } else {
            end_node(piece.nodes[1]).unwrap_or(End::Rim(Rim::Both))
        };
        runs.push((cur, [cur_start, end]));
    }
    if whole {
        // one loop inside: closed unless a seam split it
        if let [(vs, [End::Rim(_), End::Rim(_)])] = runs.as_slice() {
            let vs = vs.clone();
            return Some(vec![(vs, [CLOSED; 2])]);
        }
        // the seam pieces: the first and last runs join across the loop's start
        if runs.len() >= 2 {
            let first = runs.remove(0);
            if let Some(last) = runs.last_mut() {
                let mut tail = first.0;
                if let (Some(l), Some(f)) = (last.0.last(), tail.first())
                    && (l.pt.p - f.pt.p).length() == 0.0
                {
                    tail.remove(0);
                }
                last.0.extend(tail);
                last.1[1] = first.1[1];
            }
        }
    }
    Some(runs)
}

/// The ends of a run that is a whole loop.
pub(super) const CLOSED: End = End::Node(usize::MAX);

/// `f` over the pairs of two arrays of two.
pub(super) fn zip2<A: Copy, B: Copy, C>(a: [A; 2], b: [B; 2], f: impl Fn(A, B) -> C) -> [C; 2] {
    let ([a0, a1], [b0, b1]) = (a, b);
    [f(a0, b0), f(a1, b1)]
}

/// `f` over the triples of three arrays of two.
pub(super) fn zip3<A: Copy, B: Copy, C: Copy, D>(
    a: [A; 2],
    b: [B; 2],
    c: [C; 2],
    f: impl Fn(A, B, C) -> D,
) -> [D; 2] {
    let ([a0, a1], [b0, b1], [c0, c1]) = (a, b, c);
    [f(a0, b0, c0), f(a1, b1, c1)]
}

/// `uv` clamped into the extents.
pub(super) fn clamp(uv: [Point2; 2], ext: [&Extent2d; 2]) -> [Point2; 2] {
    zip2(uv, ext, |x, e| {
        Point2::new(
            x.x.clamp(e.x_min(), e.x_max()),
            x.y.clamp(e.y_min(), e.y_max()),
        )
    })
}

/// `uv` moved by whole periods next to `near`.
pub(super) fn align(uv: [Point2; 2], near: [Point2; 2], periods: [[f64; 2]; 2]) -> [Point2; 2] {
    zip3(uv, near, periods, |x, n, [pu, pv]| {
        Point2::new(n.x + wrap(x.x - n.x, pu), n.y + wrap(x.y - n.y, pv))
    })
}

pub(super) fn to_rp_force(
    cx: &impl Walk,
    q: &Pt,
    ext: [&Extent2d; 2],
    periods: [[f64; 2]; 2],
) -> RunPt {
    let mids = zip2(ext, ext, |e, _| e.mid());
    RunPt {
        pt: *q,
        uv: clamp(align(cx.uvs(q), mids, periods), ext),
        new: true,
    }
}

/// The closed-form point between `a` and `b`, one of them inside both extents and one outside,
/// where the curve crosses the side, by bisection on the walk's angle, and the rim crossed: the
/// extent the curve is out of just past the point, and the other's too where the point is within
/// the bar of a side of it. (Not what `a` or `b` is out of: farther on the curve leaves the other
/// extent as well, or comes back.)
fn cut(cx: &impl Walk, a: &Pt, b: &Pt, windows: &Windows<'_>) -> (Pt, Rim) {
    let ins = |v: &Pt| cx.ins(v, windows.ext);
    let (inside_pt, outside_pt) = if ins(a).iter().all(Option::is_some) {
        (*a, *b)
    } else {
        (*b, *a)
    };
    let mut past = ins(&outside_pt);
    let way = cx.way(&inside_pt, &outside_pt);
    let (mut lo, mut hi) = (
        cx.place(&inside_pt, &outside_pt),
        cx.place(&outside_pt, &inside_pt),
    );
    // stay on the stretch: the angles are within one step, never across a turn
    hi = lo + wrap(hi - lo, TAU);
    let mut best = inside_pt;
    for _ in 0..CUT_STEPS {
        let mid = 0.5 * (lo + hi);
        let mut q = cx.at(mid, way);
        if (q.w == 0.0) && inside_pt.w != 0.0 {
            q.w = 0.0;
        }
        let at = ins(&q);
        if at.iter().all(Option::is_some) {
            lo = mid;
            best = q;
        } else {
            hi = mid;
            past = at;
        }
    }
    let beside = windows.beside(cx.uvs(&best), cx.bar());
    let rim = match zip2(past, beside, |p, on| p.is_none() || on) {
        [true, true] => Rim::Both,
        [first, _] if first != cx.swapped() => Rim::A,
        _ => Rim::B,
    };
    (best, rim)
}

/// The point between run vertices `a` and `b` where the run crosses a seam of an extent
/// one period wide: bisected on the closed form while its uv, continued from `a`, stays in
/// the extents, then put on the seam (its uv the extents' clamp, the seam's own value).
pub(super) fn seam_cut(
    cx: &impl Walk,
    a: &RunPt,
    b: &RunPt,
    ext: [&Extent2d; 2],
    periods: [[f64; 2]; 2],
) -> RunPt {
    let way = cx.way(&a.pt, &b.pt);
    let held = |q: &Pt| {
        let uv = align(cx.uvs(q), a.uv, periods);
        clamp(uv, ext) == uv
    };
    let (ta, tb) = (cx.place(&a.pt, &b.pt), cx.place(&b.pt, &a.pt));
    let (mut lo, mut hi) = (ta, ta + wrap(tb - ta, TAU));
    for _ in 0..CUT_STEPS {
        let mid = 0.5 * (lo + hi);
        if held(&cx.at(mid, way)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let q = cx.at(hi, way);
    let uv = align(cx.uvs(&q), a.uv, periods);
    RunPt {
        pt: q,
        uv: clamp(uv, ext),
        new: true,
    }
}

/// A closed form the steps could not certify within the bar: the pair goes to the general
/// method.
#[derive(Debug)]
pub(super) struct Unmet;

/// Why a run did not become branches.
#[derive(Debug)]
enum Unbuilt {
    /// The pair is the general method's.
    Unmet,
    /// The budget or the stop ended it.
    Halted(SsiError),
}

impl From<Unmet> for Unbuilt {
    fn from(_: Unmet) -> Self {
        Self::Unmet
    }
}

/// The span from `a` to `b`, its cubic leaving them along `t`: its bounds.
fn bounds(cx: &impl Walk, a: &RunPt, b: &RunPt, t: [Vec3; 2]) -> Bounds {
    cx.span(&a.pt, &b.pt).lifted(bulge(t, &a.pt, &b.pt))
}

/// The tangents at the ends of the span from `a` to `b`, signed along its chord.
fn tangents(cx: &impl Walk, a: &RunPt, b: &RunPt) -> [Vec3; 2] {
    let d = b.pt.p - a.pt.p;
    [tangent(cx, &a.pt, d), tangent(cx, &b.pt, d)]
}

/// Whether a span's bounds are within the bar.
fn meets(cx: &impl Walk, b: &Bounds) -> bool {
    [b.on[0], b.on[1], b.to].iter().all(|x| *x <= cx.bar())
}

/// The span from `a` to `b`, past the bar, halved on the closed form until each part meets it: each
/// part's end, tangents and bounds, in order. (A part may be told less closely than the whole: it is
/// another bound that holds.) No span but these is measured again. One unit of `budget` a part,
/// before it is read, and `stop` with it.
fn parted(
    cx: &impl Walk,
    a: &RunPt,
    b: &RunPt,
    ext: [&Extent2d; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(RunPt, [Vec3; 2], Bounds)>, Unbuilt> {
    let mut out = Vec::new();
    let mut rest = vec![(*a, *b, 0)];
    while let Some((a, b, halvings)) = rest.pop() {
        stop.check().map_err(|e| Unbuilt::Halted(e.into()))?;
        budget.charge(1).map_err(|e| Unbuilt::Halted(e.into()))?;
        let t = tangents(cx, &a, &b);
        let bd = bounds(cx, &a, &b, t);
        if meets(cx, &bd) {
            out.push((b, t, bd));
            continue;
        }
        if halvings == PART_HALVINGS {
            return Err(Unbuilt::Unmet);
        }
        let from = cx.place(&a.pt, &b.pt);
        let mid = from + 0.5 * wrap(cx.place(&b.pt, &a.pt) - from, TAU);
        let pt = cx.at(mid, cx.way(&a.pt, &b.pt));
        let uv = clamp(align(cx.uvs(&pt), a.uv, cx.periods()), ext);
        let q = RunPt { pt, uv, new: true };
        rest.push((q, b, halvings + 1));
        rest.push((a, q, halvings + 1));
    }
    Ok(out)
}

/// The branches of a run, oriented along `n_a x n_b`, each on a chord-length parameter with its
/// certificate (module docs): one, but of a pair the numbers do not tell from the form's
/// ([`Walk::told`]), where the longest stretch of spans that prove a crossing is a branch of its
/// own ([`CurveBound::ToIntersection`]), split at a [`NodeKind::Seam`] node of `nodes` from what
/// lies beside the run's nodes, where only the distance to both surfaces is proved: those are
/// [`CurveBound::ToSurfaces`], and the selected crossing's curve goes on through them
/// ([`Certificate::walls`]). A run with no span that proves a crossing, or a closed one with only
/// some, is one such branch whole.
///
/// The spans are paid for with the clip ([`shown`]); parting one the clip made ([`parted`]) is
/// charged to `budget`. `stop` is read at every span.
fn branches(
    cx: &impl Walk,
    mut vs: Vec<RunPt>,
    mut ends: [End; 2],
    surfaces: [&Surface; 2],
    ext: [&Extent2d; 2],
    nodes: &mut Vec<Node>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Branch>, Unbuilt> {
    let swap = cx.swapped();
    vs.dedup_by(|b, a| (b.pt.p - a.pt.p).length() == 0.0);
    let closed = ends[0] == CLOSED;
    // A curve the surfaces touch along is within its bound of both, not of a crossing.
    let contact = cx.contact(&vs);
    if let (true, Some(f)) = (closed, vs.first().copied()) {
        vs.push(f);
    }
    if vs.len() < 2 {
        return Ok(Vec::new());
    }
    let told = contact || cx.told();
    let crosses = |w: &[RunPt]| match w {
        [a, b] => bounds(cx, a, b, tangents(cx, a, b)).cross <= cx.bar(),
        _ => false,
    };
    // orientation at the middle chord, or at the nearest one that proves a crossing: beside a
    // node the normals' cross product may be the tilt's
    let mid = (vs.len() - 1) / 2;
    let m = if told {
        mid
    } else {
        vs.windows(2)
            .enumerate()
            .filter(|(_, w)| crosses(w))
            .map(|(i, _)| i)
            .min_by_key(|i| i.abs_diff(mid))
            .unwrap_or(mid)
    };
    let (va, vb) = (vs.get(m).ok_or(Unmet)?, vs.get(m + 1).ok_or(Unmet)?);
    let uv_of = |v: &RunPt| if swap { [v.uv[1], v.uv[0]] } else { v.uv };
    let [ua, ub] = uv_of(va);
    let na = surfaces[0]
        .normal(ua, [Approach::Above; 2])
        .ok_or(Unmet)?
        .as_vec();
    let nb = surfaces[1]
        .normal(ub, [Approach::Above; 2])
        .ok_or(Unmet)?
        .as_vec();
    if (vb.pt.p - va.pt.p).dot(na.cross(nb)) < 0.0 {
        vs.reverse();
        ends.reverse();
    }
    // each span's end tangents, signed along its chord, as the walk bounded them
    // ([`Walk::stretch`]): where the normals give a direction both spans at a vertex share
    // it (C1 there); where they do not (a node, a contact curve) each span runs along its
    // own chord
    //
    // The walk held its spans to the bar, but for one put on its node after, whose bounds are its
    // claim. A cut's spans are new, and are held here ([`parted`]).
    let walked = |end: End, v: &RunPt| !v.new && matches!(end, End::Node(_));
    let (mut tans, mut spans) = (Vec::new(), Vec::new());
    let mut held: Vec<RunPt> = Vec::with_capacity(vs.len());
    held.extend(vs.first());
    for (i, w) in vs.windows(2).enumerate() {
        stop.check().map_err(|e| Unbuilt::Halted(e.into()))?;
        let [a, b] = w else {
            continue;
        };
        let t = tangents(cx, a, b);
        let bd = bounds(cx, a, b, t);
        let claimed = (i == 0 && walked(ends[0], a)) || (i + 2 == vs.len() && walked(ends[1], b));
        if (a.new || b.new) && !claimed && !meets(cx, &bd) {
            for (v, t, bd) in parted(cx, a, b, ext, budget, stop)? {
                held.push(v);
                tans.push(t);
                spans.push(bd);
            }
        } else {
            held.push(*b);
            tans.push(t);
            spans.push(bd);
        }
    }
    let vs = held;
    let part = |r: Range<usize>, claim: Claim, ends: [End; 2]| {
        let (Some(vs), Some(tans), Some(spans)) = (
            vs.get(r.start..=r.end),
            tans.get(r.clone()),
            spans.get(r.clone()),
        ) else {
            return Err(Unmet);
        };
        branch(vs, tans, spans, claim, ends, swap)
    };
    let all = 0..spans.len();
    if told {
        let claim = if contact {
            Claim::Contact
        } else {
            Claim::Crossing
        };
        return Ok(part(all, claim, ends)?.into_iter().collect());
    }
    let proved = longest(spans.iter().map(|b| b.cross <= cx.bar()));
    if proved.is_empty() || (closed && proved != all) {
        return Ok(part(all, Claim::Through, ends)?.into_iter().collect());
    }
    let mut at = |i: usize| -> Result<End, Unmet> {
        let v = vs.get(i).ok_or(Unmet)?;
        nodes.push(Node {
            point: v.pt.p,
            uv: uv_of(v),
            kind: NodeKind::Seam,
            owed: None,
        });
        Ok(End::Node(nodes.len() - 1))
    };
    let from = if proved.start == 0 {
        ends[0]
    } else {
        at(proved.start)?
    };
    let to = if proved.end == all.end {
        ends[1]
    } else {
        at(proved.end)?
    };
    let mut out = Vec::new();
    if proved.start > 0 {
        out.extend(part(0..proved.start, Claim::Through, [ends[0], from])?);
    }
    out.extend(part(proved.clone(), Claim::Crossing, [from, to])?);
    if proved.end < all.end {
        out.extend(part(proved.end..all.end, Claim::Through, [to, ends[1]])?);
    }
    Ok(out)
}

/// What a branch of a walk claims.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Claim {
    /// The surfaces cross along it.
    Crossing,
    /// They touch along it.
    Contact,
    /// The selected crossing's curve goes on along it: its distance to both surfaces is proved,
    /// a crossing there is not. Mostly a piece beside a node, but a whole run where no span proves
    /// one.
    Through,
}

/// The longest run of `true`, the first of equals; empty where there is none.
fn longest(flags: impl Iterator<Item = bool>) -> Range<usize> {
    let (mut best, mut start) = (0..0, 0);
    for (i, f) in flags.enumerate() {
        if !f {
            start = i + 1;
        } else if i + 1 - start > best.len() {
            best = start..i + 1;
        }
    }
    best
}

/// One branch over the vertices `vs`, its spans' end tangents and bounds given.
fn branch(
    vs: &[RunPt],
    tans: &[[Vec3; 2]],
    bounds: &[Bounds],
    claim: Claim,
    ends: [End; 2],
    swap: bool,
) -> Result<Option<Branch>, Unmet> {
    let closed = ends[0] == CLOSED;
    let mut on = [0.0_f64; 2];
    let mut to = 0.0_f64;
    for bd in bounds {
        on = [on[0].max(bd.on[0]), on[1].max(bd.on[1])];
        to = to.max(if claim == Claim::Crossing {
            bd.cross
        } else {
            bd.to
        });
    }
    let walls = (claim == Claim::Through).then(|| {
        vs.windows(2)
            .zip(bounds)
            .filter_map(|(w, bd)| match w {
                [a, b] => Some(([a.pt.p, b.pt.p], bd.to)),
                _ => None,
            })
            .collect()
    });
    // the curve: a cubic, each span the Bezier cubic of [`bulge`]; the pcurves: the chords'
    // (within [`Walk::span`]'s `on` of the chord, so within the lifted bound of the cubic)
    let mut knots = vec![0.0, 0.0];
    let mut cknots = vec![0.0; 4];
    // poles: the start, each span's two inner Bezier points, the end. Where the spans at a
    // vertex share its tangent the knot is double and the vertex is its two neighbours'
    // knot-weighted mean (C1); where they do not it is triple and the vertex a pole (C0)
    let mut p3: Vec<[f64; 3]> = Vec::with_capacity(2 * vs.len());
    let mut t = 0.0;
    let mut spans = vs.windows(2).zip(tans).peekable();
    while let Some((w, [t0, t1])) = spans.next() {
        let [a, b] = w else {
            continue;
        };
        let l = (b.pt.p - a.pt.p).length();
        if t + l <= t || l.is_nan() {
            return Ok(None);
        }
        t += l;
        knots.push(t);
        if p3.is_empty() {
            p3.push(a.pt.p.to_array());
        }
        p3.push((a.pt.p + *t0 * (l / 3.0)).to_array());
        p3.push((b.pt.p - *t1 * (l / 3.0)).to_array());
        match spans.peek() {
            Some((_, [n0, _])) if n0 == t1 => cknots.extend([t, t]),
            _ => {
                cknots.extend([t, t, t]);
                p3.push(b.pt.p.to_array());
            }
        }
    }
    knots.push(t);
    cknots.push(t);
    let kv = KnotVector::new(1, knots).map_err(|_| Unmet)?;
    let ckv = KnotVector::new(3, cknots).map_err(|_| Unmet)?;
    let pt: Vec<[f64; 2]> = vs.iter().map(|v| v.uv[0].to_array()).collect();
    let pk: Vec<[f64; 2]> = vs.iter().map(|v| v.uv[1].to_array()).collect();
    let curve = NurbsCurve::new(ckv, p3, None).map_err(|_| Unmet)?;
    let ct = NurbsCurve::new(kv.clone(), pt, None).map_err(|_| Unmet)?;
    let ck = NurbsCurve::new(kv, pk, None).map_err(|_| Unmet)?;
    let (pa, pb, oa, ob) = if swap {
        (ck, ct, on[1], on[0])
    } else {
        (ct, ck, on[0], on[1])
    };
    let ends = if closed {
        Ends::Closed
    } else {
        Ends::Open {
            start: ends[0],
            end: ends[1],
        }
    };
    Ok(Some(Branch {
        curve: Arc::new(curve),
        pcurves: [Curve2::Nurbs(Arc::new(pa)), Curve2::Nurbs(Arc::new(pb))],
        ends,
        certificate: Certificate {
            curve: if claim == Claim::Crossing {
                CurveBound::ToIntersection(Length::from_mm(to))
            } else {
                CurveBound::ToSurfaces(Length::from_mm(to))
            },
            on_surface: [
                OnSurface::Within(Length::from_mm(oa)),
                OnSurface::Within(Length::from_mm(ob)),
            ],
            away: None,
            definitions: None,
            walls,
            read: None,
            displaced: false,
            at_cut: false,
            stretch: None,
        },
    }))
}

/// The branches, nodes and touches of a closed form within the extents `ext` (the walk's order):
/// each piece of `cuts` walked from its start ([`Walk::stretch`]), its ends put on its nodes
/// exactly, then clipped ([`clip`]) and made branches ([`branches`]); the nodes and `touches`
/// inside both extents kept. `Ok(None)` where a span cannot meet the bar (the pair is the
/// general method's); [`SsiError::Stalled`] where a piece passes [`MAX_WALK_VERTICES`].
pub(super) fn traced(
    cx: &impl Walk,
    cuts: Vec<(Vec<Seg>, Option<[usize; 2]>)>,
    node_pts: &[Pt],
    touches: &[Pt],
    ext: [&Extent2d; 2],
    surfaces: [&Surface; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let mut walk_pieces = Vec::new();
    for (segs, ends) in cuts {
        let Some(first) = segs.first() else {
            return Ok(None);
        };
        let mut verts = vec![cx.at(cx.base() + first.side * first.d0, first.way)];
        for s in &segs {
            let Some(&from) = verts.last() else {
                return Ok(None);
            };
            match cx.stretch(s, &from, &mut verts, budget, stop) {
                Ok(()) => {}
                Err(Unwalked::Unreached) => return Ok(None),
                Err(Unwalked::Ended(e)) => return Err(e),
            }
        }
        if let Some(e) = ends {
            // the ends are the nodes, exactly
            if let (Some(v), Some(n)) = (verts.first_mut(), node_pts.get(e[0])) {
                *v = *n;
            }
            if let (Some(v), Some(n)) = (verts.last_mut(), node_pts.get(e[1])) {
                *v = *n;
            }
        } else {
            // a loop's last vertex is its first
            verts.pop();
        }
        walk_pieces.push(Piece {
            verts,
            closed: ends.is_none(),
            nodes: ends.map_or([None, None], |e| e.map(Some)),
        });
    }
    clipped(
        cx,
        walk_pieces,
        node_pts,
        touches,
        ext,
        surfaces,
        budget,
        stop,
    )
}

/// [`traced`]'s pieces, walked, clipped to the extents and made branches.
fn clipped(
    cx: &impl Walk,
    walk_pieces: Vec<Piece>,
    node_pts: &[Pt],
    touches: &[Pt],
    ext: [&Extent2d; 2],
    surfaces: [&Surface; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let mut out = Traced::default();
    let swap = cx.swapped();
    let order = |[t, k]: [Point2; 2]| if swap { [k, t] } else { [t, k] };
    // nodes inside both extents
    let mut node_ix: Vec<Option<usize>> = Vec::new();
    for n in node_pts {
        match cx.ins(n, ext) {
            [Some(t), Some(k)] => {
                node_ix.push(Some(out.nodes.len()));
                out.nodes.push(Node {
                    point: n.p,
                    uv: order([t, k]),
                    kind: NodeKind::Crossing,
                    owed: None,
                });
            }
            _ => node_ix.push(None),
        }
    }
    for q in touches {
        if let [Some(t), Some(k)] = cx.ins(q, ext) {
            out.touches.push(Touch {
                point: q.p,
                uv: order([t, k]),
            });
        }
    }
    let [first, second] = surfaces;
    let windows = Windows {
        ext,
        surfaces: if swap { [second, first] } else { surfaces },
        periods: cx.periods(),
    };
    for piece in walk_pieces {
        let nodes = &mut out.nodes;
        let Some(runs) = clip(cx, &piece, &windows, &node_ix, nodes, budget, stop)? else {
            return Ok(None);
        };
        for (vs, ends) in runs {
            let nodes = &mut out.nodes;
            let found = match branches(cx, vs, ends, surfaces, ext, nodes, budget, stop) {
                Ok(found) => found,
                Err(Unbuilt::Unmet) => return Ok(None),
                Err(Unbuilt::Halted(e)) => return Err(e),
            };
            out.branches.extend(found);
        }
    }
    Ok(Some(out))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::sync::atomic::{AtomicUsize, Ordering};

    use scx_num::frame::{Frame, Sense};
    use scx_surface::{Cylinder, Plane, Torus};

    use super::*;

    /// The x axis walked as where two planes cross, its bounds within the bar but over a span that
    /// holds `bad` and is longer than `least`.
    struct Line<'a> {
        bad: f64,
        least: f64,
        /// How many spans were measured, and at which one the stop is set.
        read: AtomicUsize,
        halt: Option<(usize, &'a Stop)>,
    }

    impl Walk for Line<'_> {
        fn at(&self, t: f64, way: Way) -> Pt {
            Pt {
                t,
                way,
                w: 1.0,
                p: Point3::new(t, 0.0, 0.0),
                st: [t, 0.0],
                sk: [t, 0.0],
                res: 0.0,
                off: 0.0,
                fe: 0.0,
            }
        }
        fn way(&self, a: &Pt, _: &Pt) -> Way {
            a.way
        }
        fn uvs(&self, a: &Pt) -> [Point2; 2] {
            [Point2::from(a.st), Point2::from(a.sk)]
        }
        fn periods(&self) -> [[f64; 2]; 2] {
            [[f64::INFINITY; 2]; 2]
        }
        fn span(&self, a: &Pt, b: &Pt) -> Bounds {
            let read = 1 + self.read.fetch_add(1, Ordering::Relaxed);
            if let Some((at, stop)) = self.halt
                && read == at
            {
                stop.set();
            }
            let (lo, hi) = (a.t.min(b.t), a.t.max(b.t));
            let far = lo <= self.bad && self.bad <= hi && hi - lo > self.least;
            let to = if far { 1.0 } else { 0.0 };
            Bounds {
                on: [0.0; 2],
                to,
                cross: to,
            }
        }
        fn course(&self, a: &Pt, b: &Pt, _: bool) -> Course {
            Course {
                off: self.span(a, b).to,
                long: f64::INFINITY,
                still: [[false; 2]; 2],
                steady: [[false; 2]; 2],
                ends: f64::INFINITY,
            }
        }
        fn normals(&self, _: &Pt) -> [Vec3; 2] {
            [Vec3::Z, Vec3::Y]
        }
        fn bar(&self) -> f64 {
            5e-6
        }
        fn base(&self) -> f64 {
            0.0
        }
        fn swapped(&self) -> bool {
            false
        }
        fn contact(&self, _: &[RunPt]) -> bool {
            false
        }
    }

    /// Parting the one bad span at the end of a long run measures no other again, is charged a unit
    /// a part, and ends with the budget and with a stop set meanwhile as themselves, not as a pair
    /// that is another method's.
    #[test]
    fn a_late_bad_cut_is_parted_alone_and_paid() {
        let level = Surface::Plane(Plane::new(Frame::WORLD));
        let upright = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let upright = Surface::Plane(Plane::new(upright));
        let whole = Extent2d::from_bounds(-1e4, -1e4, 1e4, 1e4).unwrap();
        let spans = 2_000;
        let ask = |least: f64, halt: Option<(usize, &Stop)>, budget: &mut Budget, stop: &Stop| {
            let line = Line {
                bad: 1_999.27,
                least,
                read: AtomicUsize::new(0),
                halt,
            };
            let vs = (0..=spans)
                .map(|i| {
                    // the last is the cut
                    let new = i == spans;
                    let t = f64::from(i) - if new { 0.4 } else { 0.0 };
                    let pt = line.at(t, Way::side(1.0));
                    let uv = line.uvs(&pt);
                    RunPt { pt, uv, new }
                })
                .collect();
            let ends = [End::Rim(Rim::A); 2];
            let made = branches(
                &line,
                vs,
                ends,
                [&upright, &level],
                [&whole; 2],
                &mut Vec::new(),
                budget,
                stop,
            );
            (made, line.read.load(Ordering::Relaxed))
        };
        let mut ample = Budget::new(1_000);
        let (made, read) = ask(0.03, None, &mut ample, &Stop::new());
        assert_eq!(made.unwrap().len(), 1);
        // 0.6 in halves: five times, each a part that is well and one that is not
        assert_eq!(ample.used(), 11);
        assert_eq!(read, 2_000 + 11);
        let (made, _) = ask(0.03, None, &mut Budget::new(10), &Stop::new());
        assert!(matches!(made, Err(Unbuilt::Halted(SsiError::Budget(_)))));
        let stop = Stop::new();
        let mut paid = Budget::new(1_000);
        let (made, read) = ask(0.03, Some((2_004, &stop)), &mut paid, &stop);
        assert!(matches!(made, Err(Unbuilt::Halted(SsiError::Stopped))));
        assert_eq!((read, paid.used()), (2_004, 4));
        let (made, _) = ask(0.0, None, &mut Budget::new(1_000), &Stop::new());
        assert!(matches!(made, Err(Unbuilt::Unmet)));
    }

    /// In bars: a chord 20 long over the angles from -1 to 1, whose curve is inside each of two sides
    /// by `side` ten times its angle, a parabola off the chord's own even way of at most `high`.
    struct Graze {
        side: [fn(f64) -> f64; 2],
        high: f64,
    }

    impl Walk for Graze {
        fn at(&self, t: f64, way: Way) -> Pt {
            let [first, second] = self.side.map(|f| f(10.0 * t) * self.bar());
            Pt {
                t,
                way,
                w: 1.0,
                p: Point3::new(10.0 * t * self.bar(), 0.0, 0.0),
                st: [0.0, first],
                sk: [0.0, second],
                res: 0.0,
                off: 0.0,
                fe: 0.0,
            }
        }
        fn way(&self, a: &Pt, _: &Pt) -> Way {
            a.way
        }
        fn uvs(&self, a: &Pt) -> [Point2; 2] {
            [Point2::from(a.st), Point2::from(a.sk)]
        }
        fn periods(&self) -> [[f64; 2]; 2] {
            [[f64::INFINITY; 2]; 2]
        }
        fn span(&self, _: &Pt, _: &Pt) -> Bounds {
            Bounds {
                on: [0.0; 2],
                to: 0.0,
                cross: 0.0,
            }
        }
        fn course(&self, a: &Pt, b: &Pt, _: bool) -> Course {
            Course {
                off: self.high * self.bar() * fmath::powi(0.5 * (b.t - a.t), 2),
                long: f64::INFINITY,
                still: [[false; 2]; 2],
                steady: [[false; 2]; 2],
                ends: f64::INFINITY,
            }
        }
        fn normals(&self, _: &Pt) -> [Vec3; 2] {
            [Vec3::Z, Vec3::Y]
        }
        fn bar(&self) -> f64 {
            1e-5
        }
        fn base(&self) -> f64 {
            0.0
        }
        fn swapped(&self) -> bool {
            false
        }
        fn contact(&self, _: &[RunPt]) -> bool {
            false
        }
    }

    /// A curve that grazes two sides at once is inside both over a stretch its chord knows nothing
    /// of: over eight bars where the chord is inside them in one point alone, however little it
    /// leaves the chord, and over six where the chord passes one side and only runs beside the other.
    #[test]
    fn a_stretch_inside_two_grazed_sides_is_shown() {
        let rod = Cylinder::new(Frame::WORLD, Length::from_mm(4.7), Sense::Forward).unwrap();
        let rod = Surface::Cylinder(rod);
        let ext = Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0).unwrap();
        let bent: fn(f64) -> f64 = |s| 0.001 * s + 0.005 * (1.0 - s * s / 100.0);
        let back: fn(f64) -> f64 = |s| -0.001 * s + 0.005 * (1.0 - s * s / 100.0);
        let beside: fn(f64) -> f64 = |s| -0.003 + 0.005 * (1.0 - s * s / 100.0);
        for (side, inside) in [([bent, back], [-4.0, 4.0]), ([beside, bent], [-4.0, 6.0])] {
            let line = Graze { side, high: 0.005 };
            let ends = [-1.0, 1.0].map(|t| line.at(t, Way::side(1.0)));
            let windows = Windows {
                ext: [&ext; 2],
                surfaces: [&rod; 2],
                periods: line.periods(),
            };
            let both = |v: &Pt| matches!(line.ins(v, windows.ext), [Some(_), Some(_)]);
            assert!(!ends.iter().any(both));
            for s in inside {
                assert!(both(&line.at(0.099 * s, Way::side(1.0))), "{s}");
            }
            // a span between two others, so that it is told as the walk's own are
            let verts = [-3.0, -1.0, 1.0, 3.0].map(|t| line.at(t, Way::side(1.0)));
            let piece = Piece {
                verts: verts.to_vec(),
                closed: false,
                nodes: [None; 2],
            };
            let (mut budget, stop) = (Budget::new(1_000), Stop::new());
            let (vs, new) = shown(&line, &piece, &windows, &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert_eq!(new.len(), 1, "{inside:?}");
            assert!(new.iter().all(|&i| vs.get(i).is_some_and(both)));
        }
    }

    /// The walk is paid step by step, also those that fail and where neither window has a side, and
    /// the passes after it a unit a vertex: what it takes pays, a unit less does not, and a stop set at
    /// any of its points ends it there.
    #[test]
    fn a_walk_is_paid_and_stopped_at_its_steps() {
        let rod = |x: Vec3| {
            let f = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
            Surface::Cylinder(Cylinder::new(f, Length::from_mm(4.7), Sense::Forward).unwrap())
        };
        let (level, upright) = (rod(Vec3::X), rod(Vec3::Y));
        let whole = Extent2d::from_bounds(-1e4, -1e4, 1e4, 1e4).unwrap();
        let ask = |halt: Option<(usize, &Stop)>, grant: u64, stop: &Stop| {
            let line = Line {
                bad: 40.3,
                least: 0.01,
                read: AtomicUsize::new(0),
                halt,
            };
            let seg = Seg {
                side: 1.0,
                way: Way::side(1.0),
                d0: 0.0,
                d1: 64.0,
            };
            let ends = [0.0, 64.0].map(|t| line.at(t, Way::side(1.0)));
            let mut budget = Budget::new(grant);
            let got = traced(
                &line,
                vec![(vec![seg], Some([0, 1]))],
                &ends,
                &[],
                [&whole; 2],
                [&upright, &level],
                &mut budget,
                stop,
            );
            (got, budget.used())
        };
        let (got, used) = ask(None, 10_000, &Stop::new());
        let got = got.unwrap().unwrap();
        assert_eq!(got.branches.len(), 1);
        assert!(used > 20, "{used}");
        assert_eq!(ask(None, used, &Stop::new()).1, used);
        assert!(ask(None, used, &Stop::new()).0.unwrap().is_some());
        for grant in [0, 1, used / 2, used - 1] {
            let (got, _) = ask(None, grant, &Stop::new());
            let Err(SsiError::Budget(e)) = got else {
                panic!("{grant}: {got:?}");
            };
            assert_eq!(e.limit, grant);
        }
        // the first steps, and one that fails at the bad place
        for at in [1, 2, 9, 12] {
            let stop = Stop::new();
            let (got, spent) = ask(Some((at, &stop)), 10_000, &stop);
            assert!(matches!(got, Err(SsiError::Stopped)), "{at}: {got:?}");
            assert_eq!(spent, at as u64);
        }
    }

    /// A side is told by the way to it on the surface: in the middle of a quarter turn the
    /// parameter goes a sixth faster than at its ends.
    #[test]
    fn a_side_within_the_gap_is_told_by_its_distance() {
        let (mm, at) = (Length::from_mm, Frame::WORLD);
        let ring = Torus::new(at, mm(12.0), mm(2.0), Sense::Forward).unwrap();
        let rod = Cylinder::new(at, mm(4.7), Sense::Forward).unwrap();
        let gap = 5e-6;
        // the extent whose side across `u`, or across `v`, goes through `side`
        let up_to = |q: Point2, side: Point2, across_u: bool| {
            let (lo, hi) = if across_u {
                ([q.x - 0.01, q.y - 0.2], [side.x, q.y + 0.2])
            } else {
                ([q.x - 0.01, q.y - 0.2], [q.x + 0.01, side.y])
            };
            Extent2d::from_bounds(lo[0], lo[1], hi[0], hi[1]).unwrap()
        };
        for i in 0..32 {
            let turn = TAU * (f64::from(i) + 0.25) / 32.0;
            let rho = 12.0 + 2.0 * fmath::cos(turn);
            for (part, want) in [(0.99, true), (1.01, false)] {
                let off = part * gap;
                for (u, v) in [(off, 0.0), (0.0, off)] {
                    let on_ring = ring.from_step(Point2::new(turn, turn));
                    let on_rod = rod.from_step(Point2::new(turn, 3.0));
                    let ring_side = ring.from_step(Point2::new(turn + u / rho, turn + v / 2.0));
                    let rod_side = rod.from_step(Point2::new(turn + u / 4.7, 3.0 + v));
                    let ext = [
                        up_to(on_ring, ring_side, v == 0.0),
                        up_to(on_rod, rod_side, v == 0.0),
                    ];
                    let windows = Windows {
                        ext: [&ext[0], &ext[1]],
                        surfaces: [&Surface::Torus(ring), &Surface::Cylinder(rod)],
                        periods: [[1.0; 2], [TAU * 4.7, f64::INFINITY]],
                    };
                    let got = windows.beside([on_ring, on_rod], gap);
                    assert_eq!(got, [want; 2], "{turn}, {part}, across u {}", v == 0.0);
                }
            }
        }
    }

    /// A span whose bounds stay past the bar however short it is hides what no one can tell: where
    /// a side is near, the pair is another method's.
    #[test]
    fn a_part_nothing_tells_is_declined() {
        let line = Line {
            bad: 3.3,
            least: 0.0,
            read: AtomicUsize::new(0),
            halt: None,
        };
        let piece = Piece {
            verts: (0..8)
                .map(|i| line.at(f64::from(i), Way::side(1.0)))
                .collect(),
            closed: false,
            nodes: [None; 2],
        };
        let rod = Cylinder::new(Frame::WORLD, Length::from_mm(4.7), Sense::Forward).unwrap();
        let rod = Surface::Cylinder(rod);
        let ask = |side: f64| {
            let ext = Extent2d::from_bounds(-100.0, -3.0, side, 3.0).unwrap();
            let windows = Windows {
                ext: [&ext; 2],
                surfaces: [&rod; 2],
                periods: line.periods(),
            };
            let (mut budget, stop) = (Budget::new(10_000), Stop::new());
            shown(&line, &piece, &windows, &mut budget, &stop)
                .unwrap()
                .is_some()
        };
        // (`v` stays clear of its own sides whatever the bad span's bounds)
        assert!(!ask(3.300_001));
        assert!(ask(50.0));
    }

    /// No coordinate moves its point slower than the clip takes it to, all over both walls
    /// (an angle's parameter is no even share of it).
    #[test]
    fn the_speeds_are_the_least() {
        let (mm, at) = (Length::from_mm, Frame::WORLD);
        let ring = Torus::new(at, mm(12.0), mm(2.0), Sense::Reversed).unwrap();
        let rod = Cylinder::new(at, mm(4.7), Sense::Forward).unwrap();
        let (ring, rod) = (Surface::Torus(ring), Surface::Cylinder(rod));
        let round = TAU * 4.7;
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let windows = Windows {
            ext: [&whole; 2],
            surfaces: [&ring, &rod],
            periods: [[1.0; 2], [f64::INFINITY; 2]],
        };
        let step = 1e-4;
        for i in 0..40 {
            for j in 0..40 {
                let uv = Point2::new(f64::from(i) / 40.0, f64::from(j) / 40.0);
                let least = windows.speeds();
                for ((s, turn), least) in [(&ring, 1.0), (&rod, round)].into_iter().zip(least) {
                    let p = |x: f64, y: f64| s.point(Point2::new(uv.x * turn + x, uv.y + y));
                    let speeds = [p(step, 0.0), p(0.0, step)].map(|q| (q - p(0.0, 0.0)).length());
                    for (speed, least) in speeds.into_iter().zip(least) {
                        assert!(speed / step >= 0.999 * least, "{uv:?}: {speed:e} {least}");
                    }
                }
            }
        }
    }
}
