// Written for solidcorex. Apache-2.0.
//! Whether a strip folds over or lies on itself, asked of the rows it is made of (row `PF10352`):
//! the edge and the far edge as they are, whoever gave them.
//!
//! **A flat strip** ([`plane_of`] the rows). Between the edge `B(u)` and the far edge `C(u)` the
//! signed area a step along and a step across span is `(B' (1 - v) + C' v) x (C - B)`: linear across
//! the strip, so one strict sign along both edges is that sign everywhere, whichever way the
//! rulings lean ([`Facing`]). It is read on control points, not at samples: a Bezier piece's
//! tangent lies in the cone of its legs and its rulings in the cone of the rulings between its
//! control points (the weights being positive and the same on both edges). Where that shows
//! nothing the piece is halved. Two signs are a fold. A strip with one sign folds nowhere, and then
//! lies on itself only where its outline meets itself ([`outline`]).
//!
//! **A strip along one direction** off its plane meets itself where its edge, seen along that
//! direction, meets itself at two places nearer along it than the strip is wide ([`seen_along`]).
//! What the far edge as stored is off the edge moved, and the rounding, count against both answers.
//!
//! **Any other strip** whose rulings stand square to its edge folds where its far edge runs back
//! against its edge ([`runs_with`], on control points too); one on given handles folds where a flat
//! piece of it does. Whether it passes through itself is searched by samples
//! ([`NurbsSurface::crosses_itself_anywhere`]).
//!
//! A fold or an overlap that is detected refuses the strip. What stays undecided does not: the strip
//! is built and owes the proof ([`scx_num::cert::Owed::RuledStripClear`]). So two flat parts of a
//! strip on handles that lie on each other in one plane can remain under that debt: each is asked by
//! itself, and the search finds sheets that cross, not sheets that lie on each other (`PF11437`).
//!
//! **Poles.** A far edge that is one point is the tip the rulings meet in, and one that stands still
//! for a piece of a given strip is a fan: the strip ends there, so its area is asked along the edge
//! alone.

use std::collections::VecDeque;
use std::sync::Arc;

use scx_curve::{Curve, Meeting};
use scx_make::{MakeError, RuledError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{bezier_spans, split};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError};

use super::follow::{pay, pay_list, spans};
use super::{StripError, StripRefusal, refused, unit, with_points};
use scx_bodyq::BodyqError;

/// Halvings of a piece that shows neither sign, past which it is undecided.
const DEPTH: u32 = 24;
/// The pieces read for each piece there was: one place without a sign takes two a halving.
const READ: usize = 64;
/// The legs of one stretch of a flat curve turn less than this (radians).
const STRETCH_TURN: f64 = 1.5;
/// Legs within less than this of each other (radians, under a half turn) have a common forward
/// direction, and a way that always goes forward never meets itself.
const FORWARD: f64 = 3.0;
/// How far off a plane a piece may be for its length and still be flat.
const FLAT: f64 = 1e-3;
/// Rounding of a difference of two coordinates, for the largest there is.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// A strip to be asked.
pub(super) struct Asked<'a> {
    pub(super) base: &'a NurbsCurve<3>,
    pub(super) top: &'a NurbsCurve<3>,
    /// The strip's place in the chain.
    pub(super) place: usize,
    /// The one ruling of a strip along one direction, at its full length.
    pub(super) along: Option<Vec3>,
    /// Its far edge is the caller's.
    pub(super) given: bool,
    /// A line's strip, or an arc's own ring, cylinder or cone: once unfolded it is clear.
    pub(super) plain: bool,
    pub(super) zone: f64,
}

/// A surface's fault as the strip's: what ran out or was stopped as such.
fn sheet_fault(e: NurbsSurfaceError) -> StripError {
    match e {
        NurbsSurfaceError::Exhausted(e) => BodyqError::from(e).into(),
        NurbsSurfaceError::Stopped(e) => BodyqError::from(e).into(),
        e => RuledError::Surface(e).into(),
    }
}

const fn not_a_number() -> StripError {
    StripError::Check(scx_surface::ruled_strip::StripError::NotANumber)
}

/// A Bezier piece's homogeneous control points.
type Piece4 = Vec<[f64; 4]>;

/// The same piece of the edge and of the far edge.
type Rows = [Piece4; 2];

fn pieces(c: &NurbsCurve<3>, budget: &mut Budget, stop: &Stop) -> Result<Vec<Piece4>, StripError> {
    // every knot raised to the degree
    pay_list(c.knots().len() * (c.degree() + 1), budget, stop)?;
    Ok(bezier_spans(c)
        .ok_or(StripError::Check(
            scx_surface::ruled_strip::StripError::NotEvaluated,
        ))?
        .into_iter()
        .map(|s| {
            s.into_iter()
                .map(|([x, y, z], w)| [x, y, z, w])
                .collect::<Piece4>()
        })
        .collect())
}

fn place(h: &[f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// The legs of a piece's control polygon, those of no length left out.
fn legs(c: &[[f64; 4]]) -> Vec<Vec3> {
    c.iter()
        .zip(c.iter().skip(1))
        .map(|(a, b)| place(b) - place(a))
        .filter(|l| l.length() > 0.0)
        .collect()
}

/// The rulings between the control points of `rows`, those of no length left out.
fn rulings([b, t]: &Rows) -> Vec<Vec3> {
    b.iter()
        .zip(t)
        .map(|(b, t)| place(t) - place(b))
        .filter(|l| l.length() > 0.0)
        .collect()
}

fn length(legs: &[Vec3]) -> f64 {
    legs.iter().map(|l| l.length()).sum()
}

/// The unit normal of the plane `points` lie in: `edge` of an edge, then as many of the far edge.
/// Within `off`, and [`FLAT`] of the edge's length and the rulings'. `None` where they are off it,
/// or all on one line.
fn plane_of(points: &[Point3], edge: usize, off: f64) -> Option<Vec3> {
    let &o = points.first()?;
    let most = |f: &dyn Fn(Vec3) -> f64, of: &[Point3]| -> (f64, Vec3) {
        of.iter().fold((0.0, Vec3::ZERO), |best, q| {
            let v = *q - o;
            let by = f(v);
            if by > best.0 { (by, v) } else { best }
        })
    };
    let along = most(&|v| v.length(), points).1;
    let normal = unit(along.cross(most(&|v| along.cross(v).length(), points).1))?;
    let (base, top) = points.split_at_checked(edge)?;
    let wide = base
        .iter()
        .zip(top)
        .fold(0.0, |m: f64, (p, q)| m.max(p.distance(*q)));
    let off = off.min(FLAT * most(&|v| v.length(), base).0.min(wide));
    points
        .iter()
        .all(|q| (*q - o).dot(normal).abs() <= off)
        .then_some(normal)
}

/// What the signs of a strip's pieces say.
enum Facing {
    /// One strict sign.
    One,
    /// Both: it folds, by this place.
    Turns(Point3),
    /// Neither shown, nowhere against the other.
    Undecided,
}

/// Reads `left` piece by piece with `signs`, halving those it does not say both signs of.
fn facing(
    left: impl Iterator<Item = Rows>,
    signs: impl Fn(&Rows) -> [Option<bool>; 2],
    against: Option<bool>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Facing, StripError> {
    let mut left: VecDeque<(Rows, u32)> = left.map(|r| (r, 0)).collect();
    let mut may = left.len().saturating_mul(READ);
    let mut had = against;
    let mut decided = true;
    // the nearest to whole first: a sign that changes shows on both sides after few halvings
    while let Some((rows, depth)) = left.pop_front() {
        let [b, t] = &rows;
        pay(1 + b.len() * b.len() / 64, budget, stop)?;
        if legs(b).is_empty() && legs(t).is_empty() {
            // one ruling: what it does is seen on the pieces beside it
            continue;
        }
        let read = signs(&rows);
        for way in read.into_iter().flatten() {
            if had.is_some_and(|h| h != way) {
                return Ok(Facing::Turns(b.first().map_or(Point3::ORIGIN, place)));
            }
            had = Some(way);
        }
        if read.iter().all(Option::is_some) {
            continue;
        }
        if depth >= DEPTH || may == 0 {
            decided = false;
            continue;
        }
        may -= 1;
        let ((b0, b1), (t0, t1)) = (split(b, 0.5)?, split(t, 0.5)?);
        left.push_back(([b0, t0], depth + 1));
        left.push_back(([b1, t1], depth + 1));
    }
    Ok(if decided {
        Facing::One
    } else {
        Facing::Undecided
    })
}

/// The sign of every one of `values`, each with the size of its rounding.
fn one_sign(values: impl Iterator<Item = (f64, f64)>) -> Option<bool> {
    let mut had = None;
    for (x, off) in values {
        if x.is_nan() || x.abs() <= off || had.is_some_and(|h| h != (x > 0.0)) {
            return None;
        }
        had = Some(x > 0.0);
    }
    had
}

/// The signs of the area of `rows`, flat square to `normal`, along the edge and along the far edge;
/// the edge's for both where the far edge is a pole.
fn area_signs(rows: &Rows, normal: Vec3, tip: bool, rounding: f64) -> [Option<bool>; 2] {
    let across = rulings(rows);
    let side = |along: &[Vec3]| {
        one_sign(along.iter().flat_map(|a| {
            across.iter().map(|r| {
                (
                    a.cross(*r).dot(normal),
                    rounding * (a.length() + r.length()),
                )
            })
        }))
    };
    let [b, t] = rows.each_ref().map(|c| legs(c));
    match (tip || t.is_empty(), b.is_empty()) {
        (true, _) => [side(&b); 2],
        (_, true) => [side(&t); 2],
        _ => [side(&b), side(&t)],
    }
}

/// Whether the legs of the far edge all run with those of the edge, or all against them.
fn runs_with([b, t]: &Rows, rounding: f64) -> [Option<bool>; 2] {
    let far = legs(t);
    let one = one_sign(legs(b).iter().flat_map(|a| {
        far.iter()
            .map(|f| (a.dot(*f), rounding * (a.length() + f.length())))
    }));
    [one; 2]
}

/// Refuses a strip that folds over itself or lies on itself; whether it is proved clear where it
/// does not (module docs).
pub(super) fn clear(s: &Asked<'_>, budget: &mut Budget, stop: &Stop) -> Result<bool, StripError> {
    let count = s.base.points().len();
    pay_list(4 * count, budget, stop)?;
    let points: Vec<Point3> = [s.base, s.top]
        .iter()
        .flat_map(|c| c.points())
        .map(|p| Point3::from_array(*p))
        .collect();
    let largest = points
        .iter()
        .flat_map(|p| p.to_array())
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    if !largest.is_finite() {
        return Err(not_a_number());
    }
    let rounding = ROUNDING * largest;
    let tip = points
        .get(count..)
        .and_then(|t| {
            t.first()
                .map(|a| t.iter().all(|q| q.distance(*a) <= s.zone))
        })
        .unwrap_or(false);
    let both: Vec<Rows> = pieces(s.base, budget, stop)?
        .into_iter()
        .zip(pieces(s.top, budget, stop)?)
        .map(|(b, t)| [b, t])
        .collect();
    // a fitted far edge that stands still has no way of its own to be read
    if !s.given
        && !tip
        && both
            .iter()
            .any(|[b, t]| length(&legs(b)) > s.zone && length(&legs(t)) <= s.zone * 1e-3)
    {
        return refused(StripRefusal::Folds { strip: s.place });
    }
    let folds = |at: Point3| match s.along {
        // one direction: its rulings do not cross, they lie on each other
        Some(_) => refused(StripRefusal::CrossesItself { strip: s.place, at }),
        None => refused(StripRefusal::Folds { strip: s.place }),
    };
    if let Some(normal) = plane_of(&points, count, s.zone) {
        let signs = |r: &Rows| area_signs(r, normal, tip, rounding);
        let proved = match facing(both.into_iter(), signs, None, budget, stop)? {
            Facing::Turns(at) => return folds(at),
            Facing::One => true,
            Facing::Undecided => false,
        };
        let outlined = s.plain || outline(s, normal, budget, stop)?;
        return Ok(proved && outlined);
    }
    if let Some(v) = s.along {
        if s.plain || seen_along(s, v, budget, stop)? {
            return Ok(true);
        }
    } else if s.given {
        for r in both {
            pay_list(8 * r[0].len(), budget, stop)?;
            let of: Vec<Point3> = r.iter().flatten().map(place).collect();
            let Some(normal) = plane_of(&of, r[0].len(), s.zone) else {
                continue;
            };
            let signs = |r: &Rows| area_signs(r, normal, tip, rounding);
            if let Facing::Turns(at) = facing(core::iter::once(r), signs, None, budget, stop)? {
                return folds(at);
            }
        }
    } else if !tip {
        let signs = |r: &Rows| runs_with(r, rounding);
        match facing(both.into_iter(), signs, Some(true), budget, stop)? {
            Facing::Turns(at) => return folds(at),
            Facing::One if s.plain => return Ok(true),
            Facing::One | Facing::Undecided => {}
        }
    } else if s.plain {
        return Ok(true);
    }
    if let Some(at) = passes(s, budget, stop)? {
        return refused(StripRefusal::CrossesItself { strip: s.place, at });
    }
    Ok(false)
}

/// A place where the strip's surface is proved to pass through itself, searched for by samples.
fn passes(s: &Asked<'_>, budget: &mut Budget, stop: &Stop) -> Result<Option<Point3>, StripError> {
    let count = s.base.points().len();
    pay_list(8 * count, budget, stop)?;
    let rows = s
        .base
        .points()
        .iter()
        .zip(s.top.points())
        .flat_map(|(p, q)| [*p, *q])
        .collect();
    let weights = s
        .base
        .weights()
        .map(|w| Net::new(count, 2, w.iter().flat_map(|w| [*w, *w]).collect()))
        .transpose()
        .map_err(sheet_fault)?;
    let sheet = NurbsSurface::new(
        s.base.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
        Net::new(count, 2, rows).map_err(sheet_fault)?,
        weights,
    )
    .map_err(sheet_fault)?;
    let found = sheet
        .crosses_itself_anywhere(s.zone, budget, stop)
        .map_err(sheet_fault)?;
    Ok(found.map(|c| {
        sheet
            .point(c.at[0], [Approach::Above; 2])
            .map_or(Point3::ORIGIN, Point3::from_array)
    }))
}

/// A range of a flat curve, a box round it, and the cone its legs lie in: a direction, and how far
/// they turn from it either way.
#[derive(Clone, Copy)]
struct Stretch {
    over: Extent1d,
    room: Extent3d,
    from: Vec3,
    turned: [f64; 2],
    /// The heights it lies between, of a curve seen along a direction; none else.
    up: [f64; 2],
}

/// The angle from `a` to `b` about `normal`.
fn angle(a: Vec3, b: Vec3, normal: Vec3) -> f64 {
    fmath::atan2(a.cross(b).dot(normal), a.dot(b))
}

impl Stretch {
    /// The cone of both, about this one's direction.
    fn cone_with(&self, o: &Self, normal: Vec3) -> [f64; 2] {
        let by = angle(self.from, o.from, normal);
        let [[a, z], [b, y]] = [self.turned, o.turned];
        [a.min(by + b), z.max(by + y)]
    }

    /// Whether a way through both always goes forward in one direction.
    fn forward_with(&self, o: &Self, normal: Vec3) -> bool {
        let [lo, hi] = self.cone_with(o, normal);
        hi - lo < FORWARD
    }
}

/// A curve in the plane square to `normal`, in stretches that each go forward in one direction.
struct Flat {
    curve: Curve,
    /// Its two ends' parameters.
    ends: [f64; 2],
    stretches: Vec<Stretch>,
}

impl Flat {
    fn new(
        c: &NurbsCurve<3>,
        normal: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, StripError> {
        let over = spans(c, budget, stop)?;
        let mut left: Vec<(Piece4, [f64; 2], u32)> = pieces(c, budget, stop)?
            .into_iter()
            .zip(over)
            .map(|(p, s)| (p, s, 0))
            .rev()
            .collect();
        let mut stretches: Vec<Stretch> = Vec::new();
        while let Some((piece, [a, z], depth)) = left.pop() {
            pay(1, budget, stop)?;
            let legs = legs(&piece);
            // a piece that is one point is an end of those beside it
            let Some(&from) = legs.first() else { continue };
            let turned = legs.iter().fold([0.0; 2], |[lo, hi]: [f64; 2], l| {
                let by = angle(from, *l, normal);
                [lo.min(by), hi.max(by)]
            });
            if turned[1] - turned[0] >= STRETCH_TURN && depth < DEPTH {
                let (p, q) = split(&piece, 0.5)?;
                let mid = 0.5 * (a + z);
                left.push((q, [mid, z], depth + 1));
                left.push((p, [a, mid], depth + 1));
                continue;
            }
            let (Some(over), Some(room)) =
                (Extent1d::new(a, z), Extent3d::hull(piece.iter().map(place)))
            else {
                return Err(not_a_number());
            };
            let own = Stretch {
                over,
                room,
                from,
                turned,
                up: [0.0; 2],
            };
            if let Some(last) = stretches.last_mut() {
                let with = last.cone_with(&own, normal);
                if with[1] - with[0] < STRETCH_TURN {
                    *last = Stretch {
                        over: last.over.union(over),
                        room: last.room.union(room),
                        from: last.from,
                        turned: with,
                        up: last.up,
                    };
                    continue;
                }
            }
            stretches.push(own);
        }
        let d = c.domain();
        pay_list(4 * c.points().len(), budget, stop)?;
        Ok(Self {
            curve: Curve::Nurbs(Arc::new(c.clone())),
            ends: [d.min(), d.max()],
            stretches,
        })
    }

    /// The line from `a` to `b`, its parameter 0 to 1.
    fn line(a: Point3, b: Point3) -> Result<Self, StripError> {
        let line = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
            vec![a.to_array(), b.to_array()],
            None,
        )?;
        let room = Extent3d::hull([a, b]).ok_or_else(not_a_number)?;
        Ok(Self {
            stretches: vec![Stretch {
                over: line.domain(),
                room,
                from: b - a,
                turned: [0.0; 2],
                up: [0.0; 2],
            }],
            curve: Curve::Nurbs(Arc::new(line)),
            ends: [0.0, 1.0],
        })
    }
}

/// What two places that meet, by their parameters, say of the strip: that it lies on itself there
/// (`true`), that it does not, or nothing.
type Judge<'a> = &'a dyn Fn([f64; 2]) -> Option<bool>;

/// Asks curves whether they meet.
struct Meets<'a> {
    normal: Vec3,
    reach: f64,
    /// Stretches farther than this apart in height do not meet.
    wide: f64,
    judge: Judge<'a>,
    /// Whether every answer so far was proved.
    proved: bool,
}

impl Meets<'_> {
    /// The parameter on `a` of a place where the stretch `s` of `a` and the stretch `t` of `b` meet, but for the places they
    /// `share` as the two ends of one another (a parameter on each).
    #[allow(
        clippy::too_many_arguments,
        reason = "two curves, a stretch of each, what they share and the work"
    )]
    fn pair(
        &mut self,
        (a, s): (&Flat, &Stretch),
        (b, t): (&Flat, &Stretch),
        share: &[[f64; 2]],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, StripError> {
        pay(1, budget, stop)?;
        let above = (s.up[0] - t.up[1]).max(t.up[0] - s.up[1]);
        if s.room.min_distance(&t.room) > self.reach || above > self.wide {
            return Ok(None);
        }
        let met = a
            .curve
            .meetings(s.over, &b.curve, t.over, self.reach, budget, stop)
            .map_err(MakeError::from)?;
        self.proved &= met.proved && met.owed.is_none();
        for m in &met.meets {
            pay(1, budget, stop)?;
            let places: Vec<[f64; 2]> = match m {
                Meeting::Point { t, .. } if share.contains(t) => continue,
                Meeting::Point { t, .. } => vec![*t],
                Meeting::Overlap {
                    over: [p, q],
                    reversed,
                    ..
                } => {
                    let (from, to) = if *reversed {
                        (q.max(), q.min())
                    } else {
                        (q.min(), q.max())
                    };
                    vec![[p.min(), from], [p.max(), to]]
                }
            };
            let run = places.len() > 1;
            for at in places {
                match (self.judge)(at) {
                    Some(true) => return Ok(Some(at[0])),
                    // the ends of a run say nothing of what is between them
                    Some(false) if !run => {}
                    _ => self.proved = false,
                }
            }
        }
        Ok(None)
    }

    /// The parameter of a place where `a` meets itself; `closed` where its two ends are one place.
    fn itself(
        &mut self,
        a: &Flat,
        closed: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, StripError> {
        let last = a.stretches.len().saturating_sub(1);
        for (i, s) in a.stretches.iter().enumerate() {
            // one that turns too far however short it is cut: a cusp
            self.proved &= s.turned[1] - s.turned[0] < FORWARD;
            for (j, t) in a.stretches.iter().enumerate().skip(i + 1) {
                let (next, round) = (j == i + 1, closed && i == 0 && j == last);
                if (next || round) && s.forward_with(t, self.normal) {
                    continue;
                }
                let mut share = Vec::new();
                if next {
                    share.push([s.over.max(), t.over.min()]);
                }
                if round {
                    share.push(a.ends);
                }
                if let Some(p) = self.pair((a, s), (a, t), &share, budget, stop)? {
                    return Ok(Some(p));
                }
            }
        }
        Ok(None)
    }

    /// A place where `a` and `b` meet but for those they `share`.
    fn other(
        &mut self,
        a: &Flat,
        b: &Flat,
        share: &[[f64; 2]],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point3>, StripError> {
        for s in &a.stretches {
            for t in &b.stretches {
                if let Some(p) = self.pair((a, s), (b, t), share, budget, stop)? {
                    return Ok(Some(a.curve.point(p)));
                }
            }
        }
        Ok(None)
    }
}

/// The two ends of a curve.
fn ends(c: &NurbsCurve<3>) -> Result<[Point3; 2], StripError> {
    match (c.points().first(), c.points().last()) {
        (Some(a), Some(z)) => Ok([*a, *z].map(Point3::from_array)),
        _ => Err(not_a_number()),
    }
}

/// Refuses a flat strip, folding nowhere, whose outline meets itself: it lies on itself. Whether
/// the outline is proved to meet itself nowhere else.
///
/// The edge is one of a body's, and does not meet itself.
fn outline(
    s: &Asked<'_>,
    normal: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    let base = Flat::new(s.base, normal, budget, stop)?;
    let top = Flat::new(s.top, normal, budget, stop)?;
    let ([b0, b1], [t0, t1]) = (ends(s.base)?, ends(s.top)?);
    let (start, end) = (Flat::line(b0, t0)?, Flat::line(b1, t1)?);
    let (shut, joined) = (b0.distance(b1) <= s.zone, t0.distance(t1) <= s.zone);
    let mut meets = Meets {
        normal,
        // nearer than the resolution, not at it: what is exactly as wide stays
        reach: s.zone * (1.0 - 1e-6),
        wide: 0.0,
        judge: &|_| Some(true),
        proved: true,
    };
    // where a side stands on a curve: at its own end, and at the other where the two are one place
    let on = |c: &Flat, end: usize, side: f64, closed: bool| -> Vec<[f64; 2]> {
        let [a, z] = c.ends;
        let (own, other) = if end == 0 { (a, z) } else { (z, a) };
        let mut at = vec![[side, own]];
        if closed {
            at.push([side, other]);
        }
        at
    };
    let mut found = meets.other(&top, &base, &[], budget, stop)?;
    if found.is_none() {
        found = meets
            .itself(&top, joined, budget, stop)?
            .map(|t| top.curve.point(t));
    }
    for (k, line) in [&start, &end].into_iter().enumerate() {
        for (c, side, closed) in [(&base, 0.0, shut), (&top, 1.0, joined)] {
            if found.is_none() {
                found = meets.other(line, c, &on(c, k, side, closed), budget, stop)?;
            }
        }
    }
    // the two sides of a strip closed on itself are one
    if found.is_none() && !(shut && joined) {
        let share: &[[f64; 2]] = match (shut, joined) {
            (true, _) => &[[0.0, 0.0]],
            (_, true) => &[[1.0, 1.0]],
            _ => &[],
        };
        found = meets.other(&start, &end, share, budget, stop)?;
    }
    match found {
        Some(at) => refused(StripRefusal::CrossesItself { strip: s.place, at }),
        None => Ok(meets.proved),
    }
}

/// Refuses a strip along `v` that lies on or passes through itself, by its edge seen along `v`:
/// two places of the edge are on one ruling's line where that meets itself, and the strip on
/// itself where they are nearer along it than it is wide. Whether it is proved that none are.
fn seen_along(
    s: &Asked<'_>,
    v: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    let Some(way) = unit(v) else {
        return Ok(false);
    };
    let count = s.base.points().len();
    pay_list(16 * count, budget, stop)?;
    let place = |p: &[f64; 3]| Point3::from_array(*p);
    // all of it read from a place on the edge, so that no error grows with how far out it lies
    let Some(o) = s.base.points().first().map(place) else {
        return Err(not_a_number());
    };
    let near: Vec<Vec3> = s.base.points().iter().map(|p| place(p) - o).collect();
    let size = near.iter().fold(v.length(), |m: f64, p| m.max(p.length()));
    // how far the far edge as it is stored is from the edge moved by `v`
    let moved = s
        .base
        .points()
        .iter()
        .zip(s.top.points())
        .fold(0.0, |m: f64, (p, q)| {
            m.max((place(q) - place(p) - v).length())
        });
    // the points of a rational curve are read off its weighted ones
    let read = s.base.weights().map_or(0.0, |_| {
        let far = s.base.points().iter().flatten();
        far.fold(0.0, |m: f64, x| m.max(x.abs()))
    });
    // what two places of the strip may be off the distance they are seen at, along `v` or square
    // to it: the far edge's place at both, and the rounding of what is read and projected here
    let stray = 2.0 * moved + 4.0 * ROUNDING * (size + read);
    let level: Vec<Point3> = near
        .iter()
        .map(|p| Point3::ORIGIN + (*p - way * p.dot(way)))
        .collect();
    let up: Vec<f64> = near.iter().map(|p| p.dot(way)).collect();
    let near: Vec<Point3> = near.into_iter().map(|p| Point3::ORIGIN + p).collect();
    let mut seen = Flat::new(&with_points(s.base, &level)?, way, budget, stop)?;
    let (knots, p) = (s.base.knots(), s.base.degree());
    for t in &mut seen.stretches {
        // the control points whose pieces reach into the stretch
        let first = knots.partition_point(|k| *k <= t.over.min());
        let last = knots.partition_point(|k| *k < t.over.max()).min(count);
        let held = first.saturating_sub(p + 1)..last;
        pay_list(held.len(), budget, stop)?;
        t.up = up
            .get(held)
            .unwrap_or(&up)
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                [lo.min(*x), hi.max(*x)]
            });
    }
    let [a, z] = ends(s.base)?;
    let (edge, wide) = (
        Curve::Nurbs(Arc::new(with_points(s.base, &near)?)),
        v.length(),
    );
    let (reach, seen_at) = (s.zone * (1.0 - 1e-6), seen.curve.clone());
    let apart = |[p, q]: [f64; 2]| {
        let by = (edge.point(p) - edge.point(q)).dot(way).abs();
        if by > wide + s.zone + stray {
            Some(false)
        } else if by < wide - s.zone - stray
            && seen_at.point(p).distance(seen_at.point(q)) <= reach - stray
        {
            Some(true)
        } else {
            None
        }
    };
    let mut meets = Meets {
        normal: way,
        reach: reach + stray,
        wide: wide + s.zone + stray,
        judge: &apart,
        proved: true,
    };
    match meets.itself(&seen, a.distance(z) <= s.zone, budget, stop)? {
        Some(t) => refused(StripRefusal::CrossesItself {
            strip: s.place,
            at: point_on(s.base, t),
        }),
        None => Ok(meets.proved),
    }
}

/// The point of `c` at its parameter `t`.
fn point_on(c: &NurbsCurve<3>, t: f64) -> Point3 {
    c.point(t, Approach::Above)
        .map_or(Point3::ORIGIN, Point3::from_array)
}

#[cfg(test)]
#[path = "clear/tests.rs"]
mod tests;
