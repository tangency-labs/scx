// Written for solidcorex. Apache-2.0.
//! The side of one of its edges a face lies on, in the parameters of its surface ([`KeptSide`]).
//!
//! A face may end exactly at a knot of its surface. Past that knot the surface is another
//! polynomial piece: it may bend another way, and across a knot as many times as the degree run
//! another way. That piece is no part of the face, so whatever goes on from the face (a blend, a
//! loft held to it, a fill) reads each derivative there on the face's own side.
//!
//! **The side** comes from the edge's pcurve: a loop runs with its face on the left in the
//! surface's parameters, inner loops and reversed faces too. A parameter the edge does not change
//! has the face on the edge's left. One it changes is passed along the edge, which at an end lies
//! one way only. Between the ends the face is on both sides of it, and no side is the face's: what
//! leaves the face there in a given direction goes on from the piece it comes from
//! ([`KeptSide::toward`]).
//!
//! At an end the sign of what the pcurve does decides, however little that is: nothing is measured
//! there, so neither the scale of a parameter nor where it has its zero counts. Each parameter is
//! asked by itself: an edge that starts along a knot line and bends away from it, as `u = 1 - t^2`,
//! runs on the side it bends to, and only a parameter that is constant has the face on the edge's
//! left. A change within the rounding of the stored numbers is no sign alone; where what else tells
//! (the first sampled term beyond rounding, or the edge's left) says the other side and the two pieces differ, no side is told
//! ([`NoSide`]). Between the ends, whether the edge changes a parameter is measured on the piece on
//! its left, never on one that may be past the face.
//!
//! A knot is met by exact comparison: an edge a rounding past a knot has a strip of the piece past
//! it in its face, and that strip is read.

use core::fmt;

use scx_curve::Curve2;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::rational::Rational;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use crate::surface::Surface;

/// How near an edge's end a place counts as on it, in lengths of the edge's interval.
const AT_END: f64 = 1e-9;

/// The least part of an edge's way in one parameter that passes a knot line between the edge's ends,
/// as lengths in space and in widths of the parameter's spans ([`KeptSide::sides`]): up to it in
/// both, itself included, the edge runs along the line. A direction passes a knot line too only by
/// more than this part of it. Also the most of a span, itself included, that a change within
/// rounding may be ([`ROUNDING`]).
const PART: f64 = 1e-9;

/// The most a stored parameter that should not change may change by rounding, itself included, of its
/// own size or of the width of its span where that is more. Also of a curve's own parameter, or of 1
/// where that is more: how near a place a parameter may turn to be looked at ([`Turn`]).
const ROUNDING: f64 = 4.0 * f64::EPSILON;

/// How often the way of a pcurve's terms is halved to look for where it is first off a knot by more
/// than rounding: past the 52 bits of a number.
const HALVINGS: i32 = 60;

/// The most pieces of a curve seen through a chart that its derivatives at one place are enclosed
/// over, repeated knots counted each: a rounding of the parameter may hold any number of them.
const PIECES: usize = 32;

/// The highest order of the derivatives compared where only they tell ([`told`]).
const ORDERS: usize = 4;

/// Where a face lies about a place on one of its edges, read in the surface's parameters: a
/// loop runs with its face on the left there, whatever the surface does across the edge.
#[derive(Debug, Clone, Copy)]
pub struct KeptSide {
    /// The way of the edge's pcurve, in the use's sense.
    along: [f64; 2],
    /// At an end of the edge, the way along it that the face lies: 1 on along `along`, -1 back.
    /// `None` between the ends.
    end: Option<f64>,
    /// At an end of the edge, how each parameter first changes from there into the edge, by itself:
    /// zero for one that is constant. Not read between the ends.
    into: [f64; 2],
    /// The width of each parameter's span the edge runs in; `None` where the surface has no knots.
    wide: Option<[f64; 2]>,
}

/// On a knot of a face's surface past which that is another, which side the face lies on is not
/// determined: the pcurve there stands still, or its numbers are past exact arithmetic, or at an end
/// it leaves the knot by no more than rounding, to the other side than what else tells there, or a
/// crease crosses the edge that what leaves the face runs into on both of its sides, or on none.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NoSide;

impl fmt::Display for NoSide {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("which side of a knot of its surface the face lies on is not determined")
    }
}

impl core::error::Error for NoSide {}

/// A surface read on a face's own side, for what leaves the face in one direction
/// ([`KeptSide::toward`]).
#[derive(Debug, Clone, Copy)]
pub struct Leaving {
    /// The side of each parameter to read the surface's derivatives on.
    pub sides: [Approach; 2],
    /// The direction in the tangent plane there, unit.
    pub leave: Vec3,
    /// The same as a step in the surface's parameters.
    pub step: [f64; 2],
}

impl KeptSide {
    /// Where the face lies whose pcurve `along` (in the use's sense) and place `end` are given:
    /// at an end of the edge the way along it that the face lies, 1 on along `along`, -1 back,
    /// and `None` between the ends.
    #[must_use]
    pub const fn new(along: [f64; 2], end: Option<f64>) -> Self {
        let into = match end {
            Some(e) => [e * along[0], e * along[1]],
            None => [0.0; 2],
        };
        Self {
            along,
            end,
            into,
            wide: None,
        }
    }

    /// Where the face of `surface` lies about the place `t` of an edge with the interval `over`,
    /// whose use has `sense` and the pcurve `pcurve`, for a reader of the derivatives up to the
    /// order `most`. The pcurve's way is its derivative on the span inside `over`, however short,
    /// or where that is zero (a curve at rest at its end) the first higher term that is not. At an
    /// end each parameter's own first term that is not zero tells the side the edge runs on.
    ///
    /// # Errors
    ///
    /// [`NoSide`] where the pcurve has no such way, or at an end of the edge leaves the knot by no
    /// more than rounding and to the other side than its first
    /// sampled term beyond rounding, or its left, says, or can't be read, on a knot past which the
    /// surface is another in a derivative up to the order `most`.
    pub fn at(
        surface: &Surface,
        pcurve: &Curve2,
        over: Extent1d,
        sense: Sense,
        t: f64,
        most: usize,
    ) -> Result<Self, NoSide> {
        let (lo, hi) = (over.min(), over.max());
        let near = (hi - lo) * AT_END;
        let first = t - lo <= near;
        let last = !first && hi - t <= near;
        let (inside, onto) = if last {
            (Approach::Below, -1.0)
        } else {
            (Approach::Above, 1.0)
        };
        let run = |all| match pcurve {
            Curve2::Nurbs(nurbs) => terms_of(nurbs, t, inside, all),
            _ => Some(by_derivatives(pcurve, t, inside, hi - lo, all)),
        };
        let terms = run(false);
        let uv = pcurve.point(t);
        let way = terms.as_ref().map(|terms| terms.way.map(|d| onto * d));
        let way = told(way.filter(|d| *d != [0.0; 2]), surface, uv, most)?;
        let sense = sense.sign();
        let mut kept = Self::new(
            way.map(|d| d * sense),
            (first || last).then_some(onto * sense),
        );
        if let (Some(_), Some(terms)) = (kept.end, terms) {
            kept.into = terms.first();
            kept.wide = widths(surface, uv, kept.start());
            // what is computed is asked in enclosures, however long it is
            let computed = !matches!(pcurve, Curve2::Nurbs(_));
            kept.settle(surface, uv, most, terms, computed, || run(true))?;
        } else {
            kept.wide = widths(surface, uv, kept.start());
        }
        Ok(kept)
    }

    /// At an end of the edge the parameters that `terms` leave open, one that doesn't change in them
    /// and one that changes by no more than rounding, or all of them, asked of `all` the terms.
    fn settle(
        &mut self,
        surface: &Surface,
        uv: Point2,
        most: usize,
        mut terms: Terms,
        every: bool,
        all: impl FnOnce() -> Option<Terms>,
    ) -> Result<(), NoSide> {
        let open = |[u, v]: [f64; 2], [lu, lv]: [f64; 2]| u.abs() <= lu || v.abs() <= lv;
        if !(every || open(self.into, self.roundings(uv)))
            || one_piece(surface)
            || smooth_by_knots(surface, uv, most)
        {
            return Ok(());
        }
        match all() {
            Some(all) => terms = all,
            None => terms.whole = false,
        }
        self.into = terms.first();
        self.wide = widths(surface, uv, self.start());
        // one that turns within a rounding of the narrower of the spans it meets runs the way it turns;
        // where there are no spans to tell by, its side is not known. This replaces a sign that may be
        // certain, so where the parameter has its zero may not count: `roundings` only finds doubt.
        let far = widths(surface, uv, self.start().map(other));
        let least = self.wide.zip(far).map(|([wu, wv], [fu, fv])| {
            let least = |w: f64, f: f64| Some(ROUNDING * w.min(f));
            [least(wu, fu), least(wv, fv)]
        });
        let [lu, lv] = least.unwrap_or([None; 2]);
        let turned =
            |d: f64, turn: Option<Turn>, least: Option<f64>, untold: bool| match (turn, least) {
                (Some(turn), Some(least)) if turn.off <= least => (turn.bend, false),
                (Some(_), None) => (d, true),
                _ => (d, untold),
            };
        let ([du, dv], [tu, tv]) = (self.into, terms.turns);
        let [untold_u, untold_v] = terms.untold;
        let (du, untold_u) = turned(du, tu, lu, untold_u);
        let (dv, untold_v) = turned(dv, tv, lv, untold_v);
        self.into = [du, dv];
        self.wide = widths(surface, uv, self.start());
        let on = self.start();
        let whole = terms.whole;
        let check =
            |on: Approach, untold: bool, d: f64, later: Option<f64>, left: f64, round: f64| {
                if untold {
                    other(on)
                } else if d.abs() > round {
                    on
                } else if let Some(later) = later {
                    // the first sampled term beyond rounding: it may only agree or refuse
                    side(later)
                } else if !whole {
                    other(on)
                } else if left != 0.0 {
                    side(left)
                } else {
                    on
                }
            };
        let e = self.end.unwrap_or(1.0);
        let [lu, lv] = self.roundings(uv);
        let later_u = terms.past(|&[u, _]| u, lu);
        let later_v = terms.past(|&[_, v]| v, lv);
        let either = [
            check(on[0], untold_u, du, later_u, -e * dv, lu),
            check(on[1], untold_v, dv, later_v, e * du, lv),
        ];
        if either != on && !alike(surface, uv, most, on, either) {
            return Err(NoSide);
        }
        Ok(())
    }

    /// The most each parameter may change at `uv` by rounding, itself included: it may be one that
    /// doesn't change. Zero where the surface has no knots.
    fn roundings(&self, uv: Point2) -> [f64; 2] {
        let one = |at: f64, wide: f64| (ROUNDING * at.abs().max(wide)).min(PART * wide);
        match self.wide {
            Some([wu, wv]) => [one(uv.x, wu), one(uv.y, wv)],
            None => [0.0; 2],
        }
    }

    /// The side of each parameter whose piece the edge itself runs in, as far as its way tells: at an
    /// end the one it runs on, however slightly, and between the ends the one on its left, which is
    /// the face's where the edge doesn't pass the knot.
    fn start(&self) -> [Approach; 2] {
        let [u, v] = self.along;
        let pick = |d: f64, left: f64| match self.end {
            Some(_) if d != 0.0 => side(d),
            _ => side(left),
        };
        let [du, dv] = self.into;
        [pick(du, -v), pick(dv, u)]
    }

    /// The side of each parameter the face lies on, `scale` the lengths of the surface's
    /// derivatives in the two on the piece the edge runs in. A parameter the edge does not change has
    /// the face on the edge's left; one it does change is passed along the edge, which at an end lies
    /// one way only, also where straight back into the face is past the next edge. `None` for one it
    /// changes between its ends: the face is on both sides.
    ///
    /// At an end any change is one, each parameter's by itself. Between the ends the edge does not
    /// change a parameter that is no part of its way (at most [`PART`] of it, that included) in space,
    /// nor in widths of the spans it runs in: a span may be very short in space beside the other
    /// parameter's.
    #[must_use]
    pub fn sides(&self, scale: [f64; 2]) -> [Option<Approach>; 2] {
        let [u, v] = self.along;
        if self.end.is_some() {
            let on = self.start();
            return if [u, v] == [0.0; 2] {
                [None; 2]
            } else {
                on.map(Some)
            };
        }
        let part = |scale: [f64; 2]| {
            let (lu, lv) = (u.abs() * scale[0], v.abs() * scale[1]);
            let least = PART * fmath::hypot(lu, lv);
            [lu > least, lv > least]
        };
        let mut runs = part(scale);
        if let Some([wu, wv]) = self.wide {
            let own = part([1.0 / wu, 1.0 / wv]);
            runs = [runs[0] || own[0], runs[1] || own[1]];
        }
        let on = self.start();
        [
            (!runs[0] && runs[1]).then_some(on[0]),
            (!runs[1] && runs[0]).then_some(on[1]),
        ]
    }

    /// [`KeptSide::sides`] of `surface` at `uv`, asked on the piece the edge runs in.
    fn found(&self, surface: &Surface, uv: Point2) -> [Option<Approach>; 2] {
        let j = surface.jet::<1>(uv, self.start());
        let long = |i, k| j.get(i, k).map_or(0.0, |d: Vec3| d.length());
        self.sides([long(1, 0), long(0, 1)])
    }

    /// Whether the way `d` in the surface's parameters leaves the face, to the edge's right.
    fn leaves(&self, d: [f64; 2]) -> bool {
        self.along[0] * d[1] - self.along[1] * d[0] < 0.0
    }

    /// The natural unit normal of `surface` at `uv` on the face's side, a parameter the face is
    /// on both sides of read on the edge's left, and from above where that is neither: how little
    /// the edge changes it is not asked.
    #[must_use]
    pub fn normal(&self, surface: &Surface, uv: Point2) -> Option<Vec3> {
        surface.normal(uv, self.start()).map(Vec3::from)
    }

    /// The sides of the parameters that `surface` is read on at `uv` for what goes on from the
    /// face along `leave`, projected into the tangent plane: the face's own, and where the face
    /// is on both sides of a parameter, the one `leave` runs into, or comes from where it leaves
    /// the face, as that piece itself reads it. A `leave` that runs along the knot line comes from
    /// neither piece sooner than from the other: the one above is read. `None` where the surface has
    /// no normal there, or `leave` runs along it.
    ///
    /// # Errors
    ///
    /// [`NoSide`] where a crease crosses the edge and `leave` comes from both of its sides, or from
    /// neither, each read by itself.
    pub fn toward(
        &self,
        surface: &Surface,
        uv: Point2,
        leave: Vec3,
    ) -> Result<Option<Leaving>, NoSide> {
        let found = self.found(surface, uv);
        let ways = |s: Option<Approach>| match s {
            Some(s) => [Some(s), None],
            None => [Some(Approach::Above), Some(Approach::Below)],
        };
        let (mut runs, mut along, mut any) = (None, None, false);
        for u in ways(found[0]).into_iter().flatten() {
            for v in ways(found[1]).into_iter().flatten() {
                let Some((read, lengths)) = leaving(surface, uv, leave, [u, v]) else {
                    continue;
                };
                any = true;
                let back = if self.leaves(read.step) { -1.0 } else { 1.0 };
                // of each parameter the face is on both sides of: whether the way in runs into the
                // piece read (`Some(true)`), the other, or along the knot line (`None`)
                let into = |found: Option<Approach>, step: f64, length: f64, on: Approach| {
                    if found.is_some() {
                        return Some(true);
                    }
                    let d = back * step;
                    (d.abs() * length > PART).then(|| side(d) == on)
                };
                let ([du, dv], [lu, lv]) = (read.step, lengths);
                match [into(found[0], du, lu, u), into(found[1], dv, lv, v)] {
                    [Some(true), Some(true)] if runs.is_some() => return Err(NoSide),
                    [Some(true), Some(true)] => runs = Some(read),
                    [Some(false), _] | [_, Some(false)] => {}
                    _ => along = along.or(Some(read)),
                }
            }
        }
        match runs.or(along) {
            None if any => Err(NoSide),
            read => Ok(read),
        }
    }

    /// The sides [`KeptSide::toward`] reads `surface` on for what leaves the face along `leave`,
    /// also where the surface has no plane to leave in (a pole): there the face's own.
    ///
    /// # Errors
    ///
    /// As [`KeptSide::toward`].
    pub fn sides_toward(
        &self,
        surface: &Surface,
        uv: Point2,
        leave: Vec3,
    ) -> Result<[Approach; 2], NoSide> {
        if one_piece(surface) {
            return Ok([Approach::Above; 2]);
        }
        let read = self.toward(surface, uv, leave)?;
        Ok(read.map_or_else(|| self.start(), |l| l.sides))
    }

    /// [`KeptSide::sides_toward`] straight out of the face across the edge, whose tangent in space
    /// and in the use's sense is `tangent`: square to it, away from the face, which lies on its
    /// left about the natural normal.
    ///
    /// # Errors
    ///
    /// As [`KeptSide::toward`].
    pub fn sides_across(
        &self,
        surface: &Surface,
        uv: Point2,
        tangent: Vec3,
    ) -> Result<[Approach; 2], NoSide> {
        match self.normal(surface, uv) {
            Some(n) => self.sides_toward(surface, uv, tangent.cross(n)),
            None => Ok(self.start()),
        }
    }
}

/// The side `d` runs to; above where it is nothing.
fn side(d: f64) -> Approach {
    if d < 0.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The side that `on` is not.
fn other(on: Approach) -> Approach {
    match on {
        Approach::Above => Approach::Below,
        Approach::Below => Approach::Above,
    }
}

/// Whether `surface` is one piece all over.
fn one_piece(surface: &Surface) -> bool {
    match surface {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => true,
        Surface::Nurbs(_) | Surface::Procedural(_) => false,
    }
}

/// `leave` on `surface` at `uv` read on `sides`, and the lengths of the first derivatives there;
/// `None` where they span no plane or `leave` is square to it.
fn leaving(
    surface: &Surface,
    uv: Point2,
    leave: Vec3,
    sides: [Approach; 2],
) -> Option<(Leaving, [f64; 2])> {
    let j = surface.jet::<1>(uv, sides);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let n = su.cross(sv).normalized().map(Vec3::from)?;
    let w = (leave - n * leave.dot(n)).normalized().map(Vec3::from)?;
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = a * c - b * b;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let step = [
        (c * w.dot(su) - b * w.dot(sv)) / det,
        (a * w.dot(sv) - b * w.dot(su)) / det,
    ];
    let read = Leaving {
        sides,
        leave: w,
        step,
    };
    Some((read, [su.length(), sv.length()]))
}

/// The width of the span on the side `on` of each parameter at `uv`; `None` for a surface with no
/// knots.
fn widths(surface: &Surface, uv: Point2, on: [Approach; 2]) -> Option<[f64; 2]> {
    let Surface::Nurbs(s) = surface else {
        return None;
    };
    let one = |axis, at, on| {
        let knots = s.knots(axis);
        let (at, on) = s.home(axis, at, on);
        // past an end the end's span
        let i = match on {
            Approach::Above => knots.partition_point(|k| *k <= at),
            Approach::Below => knots.partition_point(|k| *k < at),
        };
        let (first, last) = (knots.first()?, knots.last()?);
        let (lo, hi) = if i == 0 {
            (*first, *knots.get(knots.partition_point(|k| k <= first))?)
        } else if i == knots.len() {
            let below = knots.partition_point(|k| k < last).checked_sub(1)?;
            (*knots.get(below)?, *last)
        } else {
            (*knots.get(i - 1)?, *knots.get(i)?)
        };
        Some(hi - lo)
    };
    Some([
        one(ParamAxis::U, uv.x, on[0])?,
        one(ParamAxis::V, uv.y, on[1])?,
    ])
}

/// `way`, or where none is known no way, and that only where nothing hangs on it: every
/// derivative up to the order `most` is the same on every side of `uv`. Past [`ORDERS`] only the
/// knots can tell that.
fn told(
    way: Option<[f64; 2]>,
    surface: &Surface,
    uv: Point2,
    most: usize,
) -> Result<[f64; 2], NoSide> {
    if let Some(way) = way {
        return Ok(way);
    }
    if smooth_by_knots(surface, uv, most) {
        return Ok([0.0; 2]);
    }
    if most > ORDERS {
        return Err(NoSide);
    }
    let (up, down) = (Approach::Above, Approach::Below);
    let above = read_to(surface, uv, most, [up, up]);
    let same = [[up, down], [down, up], [down, down]]
        .into_iter()
        .all(|sides| read_to(surface, uv, most, sides) == above);
    if same { Ok([0.0; 2]) } else { Err(NoSide) }
}

/// The partials of `surface` at `uv` up to the order `most`, itself at most [`ORDERS`].
fn read_to(surface: &Surface, uv: Point2, most: usize, sides: [Approach; 2]) -> Vec<Option<Vec3>> {
    let j = surface.jet::<ORDERS>(uv, sides);
    let orders = (0..=most).flat_map(|i| (0..=most - i).map(move |k| (i, k)));
    orders.map(|(i, k)| j.get(i, k)).collect()
}

/// Whether every partial up to the order `most` is the same on the sides `a` and `b` of `uv`, and
/// on those that take one parameter from each. Past [`ORDERS`] only the knots can tell that.
fn alike(surface: &Surface, uv: Point2, most: usize, a: [Approach; 2], b: [Approach; 2]) -> bool {
    if smooth_by_knots(surface, uv, most) {
        return true;
    }
    if most > ORDERS {
        return false;
    }
    let first = read_to(surface, uv, most, a);
    [b, [a[0], b[1]], [b[0], a[1]]]
        .into_iter()
        .all(|sides| read_to(surface, uv, most, sides) == first)
}

/// Whether the knots of `surface` alone prove its partials up to the order `most` the same on every
/// side of `uv`: across a knot met `m` times a surface of degree `p` has `p - m` of them. The knot
/// is looked for where the surface itself reads `uv`, which along a direction with a period is in
/// its domain. Where its two sides are read at two ends (the period's cut) no one knot tells.
fn smooth_by_knots(surface: &Surface, uv: Point2, most: usize) -> bool {
    let Surface::Nurbs(s) = surface else {
        return false;
    };
    [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)]
        .into_iter()
        .all(|(axis, at)| {
            let [above, below] =
                [Approach::Above, Approach::Below].map(|side| s.home(axis, at, side).0);
            let knots = s.knots(axis);
            let times =
                knots.partition_point(|k| *k <= above) - knots.partition_point(|k| *k < above);
            let left = s.degree(axis).checked_sub(times);
            #[allow(clippy::float_cmp)] // one place, to the bit
            let one = above == below;
            one && (times == 0 || left.is_some_and(|left| most <= left))
        })
}

/// How a pcurve leaves its point at a place, to one side of it: the terms of its displacement, the
/// lowest first, as lengths in the parameters.
#[derive(Debug)]
struct Terms {
    /// The first of them that is not zero in both parameters, the direction the curve leaves in;
    /// zero where there is none.
    way: [f64; 2],
    /// The terms. The first that is not zero in one parameter has the sign of that parameter's
    /// change near enough to the place, however short it is beside the later ones.
    of: Vec<[f64; 2]>,
    /// Whether they are all: a parameter that is zero in each of them is constant.
    whole: bool,
    /// Whether the sign of a parameter's first term is not known, the terms being computed.
    untold: [bool; 2],
    /// Where a parameter is proved to turn next to the place, asked of the conics alone.
    turns: [Option<Turn>; 2],
}

/// A parameter that has its lowest or highest value next to a place, in the first half of the edge
/// from there or at most as far behind it.
#[derive(Debug, Clone, Copy)]
struct Turn {
    /// No less than it changes from the place to there.
    off: f64,
    /// The bend there, as a length in the parameter: the way it runs on from there.
    bend: f64,
}

impl Terms {
    /// Each parameter's own first term that is not zero, or zero.
    fn first(&self) -> [f64; 2] {
        let mut first = [0.0; 2];
        for term in &self.of {
            for (f, d) in first.iter_mut().zip(term) {
                if *f == 0.0 {
                    *f = *d;
                }
            }
        }
        first
    }

    /// The first sampled change beyond rounding (`round`) of the parameter that `of` picks, at the
    /// halves, quarters, ... of the way the terms go. `None` where none is.
    ///
    /// A check on a sign known otherwise, not a proof of where the edge is: the terms may run on past
    /// the edge's other end or be mirrored past a span, and with weights they are not lengths.
    ///
    /// A term by itself may be far longer than a rounding and the curve never that far on its side,
    /// as a longer one the other way overtakes it first.
    fn past(&self, of: impl Fn(&[f64; 2]) -> f64, round: f64) -> Option<f64> {
        let mut part = fmath::powi(0.5, HALVINGS);
        for _ in 0..=HALVINGS {
            // de Casteljau's points, from the place itself
            let mut row: Vec<f64> = core::iter::once(0.0)
                .chain(self.of.iter().map(&of))
                .collect();
            while row.len() > 1 {
                let next = row.iter().zip(row.iter().skip(1));
                row = next.map(|(a, b)| a + (b - a) * part).collect();
            }
            if let Some(d) = row.first().filter(|d| d.abs() > round) {
                return Some(*d);
            }
            part *= 2.0;
        }
        None
    }
}

/// The terms of a curve that is not a NURBS curve, over `long` of its parameter from `t`: its first
/// two derivatives, as the terms of the quadratic that has them. In none of the kinds does a
/// parameter that is not constant have both zero, but for a curve seen through a surface's chart,
/// whose terms are not all of them.
///
/// They are computed, not stored: where `sure`, their signs are those of enclosures, or untold.
/// Then a conic, one smooth piece all over, is also asked for a [`Turn`]: next to `t` a parameter's
/// second derivative has one sign and is long enough to bring the first, not zero, to zero. A curve
/// seen through a chart isn't: it may have any number of pieces there. Where `t` itself, taken back
/// to that curve's parameter, may be on more than [`PIECES`] of them, no sign is known.
fn by_derivatives(curve: &Curve2, t: f64, inside: Approach, long: f64, sure: bool) -> Terms {
    let [d, dd] = curve.jet::<2>(t, inside).d.map(Vec2::to_array);
    let onto = if inside == Approach::Below {
        -long
    } else {
        long
    };
    let terms = |[u, v]: [f64; 2], [uu, vv]: [f64; 2]| {
        let half = |d: f64| d * onto / 2.0;
        let bent = |d: f64, dd: f64| d * onto + dd * long * long / 2.0;
        vec![[half(u), half(v)], [bent(u, uu), bent(v, vv)]]
    };
    let mut told = Terms {
        way: d.map(|d| d * onto),
        of: terms(d, dd),
        whole: !matches!(curve, Curve2::OnChart(_)),
        untold: [false; 2],
        turns: [None; 2],
    };
    if !sure {
        return told;
    }
    if let Curve2::OnChart(seen) = curve
        && seen.spans_over(t, t) > PIECES
    {
        told.untold = [true; 2];
        return told;
    }
    let pair = |v: Vec2<Ivl>| [v.x, v.y];
    let [d, dd] = curve.jet_over::<Ivl, 2>(Ivl::from(t), inside).d.map(pair);
    // a sign of its own, or zero
    let known = |x: Ivl| x.lo > 0.0 || x.hi < 0.0 || (x.lo == 0.0 && x.hi == 0.0);
    let zero = |x: Ivl| x.lo == 0.0 && x.hi == 0.0;
    let untold = |d: Ivl, dd: Ivl| !known(d) || (zero(d) && !known(dd));
    let ([du, dv], [ddu, ddv]) = (d, dd);
    told.untold = [untold(du, ddu), untold(dv, ddv)];
    told.of = terms(d.map(Ivl::mid), dd.map(Ivl::mid));
    let conic = matches!(
        curve,
        Curve2::Circle(_) | Curve2::Ellipse(_) | Curve2::Parabola(_) | Curve2::Hyperbola(_)
    );
    if !conic {
        return told;
    }
    // as near as the rounding of `t`, and no further than the edge's middle
    let near = (ROUNDING * t.abs().max(1.0)).min(long / 2.0);
    let about = Ivl::new((t - near).next_down(), (t + near).next_up());
    let [_, about] = curve.jet_over::<Ivl, 2>(about, inside).d.map(pair);
    let turn = |d: Ivl, dd: Ivl| {
        let (d, least) = (d.mag(), dd.mig());
        (d > 0.0 && least > 0.0 && d <= (near * least).next_down()).then(|| Turn {
            off: (d * (d / least).next_up()).next_up(),
            bend: dd.mid() * long * long / 2.0,
        })
    };
    let [au, av] = about;
    told.turns = [turn(du, au), turn(dv, av)];
    told
}

/// The terms of a NURBS curve at `t` to its side `inside`, as far as they go over the span from `t`:
/// a parameter that doesn't change is zero to the bit in each. Only up to the first that is not zero
/// in both parameters, or `all`.
///
/// With `H / w` the curve on that span, its displacement is `H(s) w(t) - H(t) w(s)` over two
/// weights of one sign. The terms are that polynomial's Bernstein coefficients from `t` on, but for
/// a positive factor. They are read in exact rationals from the curve as stored (its numerators and
/// weights, or its poles where it has no weights), so whether one is zero is not left to rounding.
/// At a clamped end they are the end's control against the next ones in turn, as cross products
/// with the weights. Past the knots the end span goes on, as the curve's point there does.
///
/// `None` for a curve that stands still on the span, a weight of zero at `t`, and numbers past
/// the rationals' size.
fn terms_of(curve: &NurbsCurve<2>, t: f64, inside: Approach, all: bool) -> Option<Terms> {
    let knots = curve.knots();
    let span = curve.knot_vector().span(t, inside).ok()?;
    let (&a, &b) = (knots.get(span)?, knots.get(span + 1)?);
    // as far as from `t` to the span's further end; past the knots the end span goes on
    let onward = t - a <= b - t;
    // perf: a derivative no coordinate of which can be zero, proved in intervals, is the first
    // term already
    if !all && !curve.is_rational() {
        let (_, [d]) = curve.jet_over::<Ivl, 1>(Ivl::from(t), inside);
        if d.iter().all(|x| x.lo > 0.0 || x.hi < 0.0) {
            let far = if onward { b - t } else { t - a };
            let far = if inside == Approach::Below { -far } else { far };
            let way = d.map(|x| x.mid() * (far / curve.degree() as f64));
            return Some(Terms {
                way,
                of: vec![way],
                whole: false,
                untold: [false; 2],
                turns: [None; 2],
            });
        }
    }
    let [near, far] = [t, if onward { b } else { a }].map(|x| Rational::from_f64(x).ok());
    let (near, mut far) = (near?, far?);
    if onward != (inside == Approach::Above) {
        // as far to the other side, where the span's polynomial goes on
        far = near.checked_add(&near)?.checked_sub(&far)?;
    }
    // de Boor's points with 0, 1, ... of the arguments `t`
    let mut levels = vec![stored(curve, span)?];
    for _ in 0..curve.degree() {
        levels.push(step(levels.last()?, knots, span, &near)?);
    }
    let [x0, y0, w0] = levels.pop()?.pop()?;
    // the blossom of `order` arguments at the far end and the others at `t`, against the point
    let mut term = |order: usize| {
        let mut at = levels.pop()?;
        for _ in 0..order {
            at = step(&at, knots, span, &far)?;
        }
        let [x, y, w] = at.pop()?;
        let cross = |p: &Rational, p0: &Rational| {
            let c = p.checked_mul(&w0)?.checked_sub(&p0.checked_mul(&w)?)?;
            // as a length in the parameters
            c.checked_div(&w0)?.checked_div(&w0)
        };
        Some([cross(&x, &x0)?, cross(&y, &y0)?])
    };
    let mut way = None;
    let mut of = Vec::new();
    let mut whole = true;
    for order in 1..=curve.degree() {
        let Some(term) = term(order) else {
            whole = false;
            break;
        };
        if way.is_none() && !term.iter().all(Rational::is_zero) {
            way = Some(term.each_ref().map(Rational::to_f64_approx));
        }
        // what is not zero stays so
        of.push(term.map(|c| {
            let least = f64::from(c.signum()) * f64::from_bits(1);
            let d = c.to_f64_approx();
            if d == 0.0 { least } else { d }
        }));
        if way.is_some() && !all {
            whole = order == curve.degree();
            break;
        }
    }
    let way = way.filter(|d| *d != [0.0; 2])?;
    Some(Terms {
        way,
        of,
        whole,
        untold: [false; 2],
        turns: [None; 2],
    })
}

/// A homogeneous point: the two weighted coordinates and the weight.
type Exact = [Rational; 3];

/// The controls of `curve`'s span `span`, as they are stored.
fn stored(curve: &NurbsCurve<2>, span: usize) -> Option<Vec<Exact>> {
    let over = span.checked_sub(curve.degree())?..=span;
    let (points, weights) = match curve.weighted_points().zip(curve.weights()) {
        Some((h, w)) => (h, Some(w)),
        None => (curve.points(), None),
    };
    over.map(|k| {
        let &[x, y] = points.get(k)?;
        let w = weights.map_or(Some(1.0), |w| w.get(k).copied())?;
        let [x, y, w] = [x, y, w].map(|c| Rational::from_f64(c).ok());
        Some([x?, y?, w?])
    })
    .collect()
}

/// One step of de Boor's recurrence at `x` on the points `from` of the span `span`, one fewer
/// each step.
fn step(from: &[Exact], knots: &[f64], span: usize, x: &Rational) -> Option<Vec<Exact>> {
    let knot = |i: usize| Rational::from_f64(*knots.get(i)?).ok();
    let first = (span + 1).checked_sub(from.len())? + 1;
    from.iter()
        .zip(from.iter().skip(1))
        .enumerate()
        .map(|(i, (p, q))| {
            let lo = knot(first + i)?;
            let wide = knot(span + 1 + i)?.checked_sub(&lo)?;
            let part = x.checked_sub(&lo)?.checked_div(&wide)?;
            if part.is_zero() {
                return Some(p.clone());
            }
            let on =
                |p: &Rational, q: &Rational| p.checked_add(&q.checked_sub(p)?.checked_mul(&part)?);
            let ([a, b, c], [d, e, f]) = (p, q);
            Some([on(a, d)?, on(b, e)?, on(c, f)?])
        })
        .collect()
}

#[cfg(test)]
#[path = "kept_side_tests.rs"]
mod tests;
