// Written for solidcorex. Apache-2.0.
//! [`loft_hull`]: the convex hull of two convex sections on parallel planes, the developable
//! loft of sheet-metal transition pieces (task `CO32`, research 74 §103).
//!
//! Each point of one section is joined to the point of the other with the same outward
//! normal in the shared plane direction: where the support of both sections in a direction
//! is a point, the line between them is a ruling of the hull's wall; where it is a side,
//! the wall there is flat. Walking the normal's angle once round:
//!
//! - **a side of either section** at an angle is a flat wall: a trapezoid when the other
//!   section has a side there too (the two are parallel), else a triangle to the other's
//!   corner or arc point;
//! - **an arc of either section** over an interval of angles is a ruled wall to the other's
//!   corner (an oblique cone, its apex the corner) or to its arc over the same angles (a
//!   cone or cylinder through two parallel circles);
//! - **two corners** over an interval make no wall: their line is the edge between the walls
//!   either side.
//!
//! Flat walls are [`Surface::Plane`]; ruled walls are rational NURBS of degree 2 by 1, each
//! arc cut into equal arcs of at most a quarter turn (The NURBS Book §7.5) with the same
//! weights on both rows (or a corner's point repeated on its row), so every `u` line is the
//! straight ruling and the wall is the exact quadric. A corner's row is a collapsed edge.
//!
//! This is the loft a sheet-metal hood is made by (a square to an octagon, a square to a
//! round): it differs from [`loft`](super::loft), which pairs vertices with vertices by
//! least cost and skins each matched pair of segments, so a square's corner is never joined
//! to a whole side of the other section. Each section must be convex (consecutive pieces
//! turning left or running on smoothly, and the loop going round once) and the two planes
//! parallel; collinear neighbouring sides are joined into one.
//!
//! The work is linear in the sections' pieces, plus a binary search per angle.
//!
//! **To a point** ([`loft_hull_to_point`], task `CO32b`): the hull of one convex section and
//! an apex off its plane, the apex taken as a collapsed second section, a corner holding every
//! normal. Each side gives a flat triangle and each arc an oblique cone to the apex: the
//! pin's `loft_to_point`, its walls exact.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::{Document, EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::section::{Kept, Piece, Section, area_centroid, closed, pieces_in};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::face_nurbs::face_surface;

/// The faces of a [`loft_hull`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HullFaces {
    /// The cap on the first section.
    pub start: FaceId,
    /// The cap on the second section.
    pub end: FaceId,
    /// The walls, in order round the shared normal, counter-clockwise.
    pub walls: Vec<FaceId>,
}

/// The faces of a [`loft_hull_to_point`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ApexFaces {
    /// The cap on the section.
    pub base: FaceId,
    /// The walls, in order round the section's normal toward the apex, counter-clockwise.
    pub walls: Vec<FaceId>,
}

/// The convex hull of two convex sections on parallel planes (the [module](self)'s walls),
/// capped by both sections.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: refused for a section open, degenerate or not
/// finite, [`LoftRefusal::NotConvex`], [`LoftRefusal::NotParallel`], or
/// [`LoftRefusal::StepInPlane`] when the second plane is within the resolution of the
/// first; the constructor's defects.
pub fn loft_hull(sections: &[Section; 2], cx: &mut Cx<'_>) -> Result<Made<HullFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let res = doc.resolution().zone().mm();
    let [first, second] = sections;
    for (k, s) in sections.iter().enumerate() {
        if !s.frame.origin().is_finite() {
            return Err(LoftError::Refused(LoftRefusal::NotFinite { section: k }).into());
        }
        closed(k, &s.segments, res)?;
    }
    let mut budget = cx.budget();
    let kept = [first, second].map(|s| s.without_points(res, &mut budget, cx.stop));
    cx.scratch.note_charged(budget.used());
    let [below, above] = kept;
    let kept = [below?, above?];
    for (k, own) in kept.iter().enumerate() {
        still_closed(k, own, res)?;
    }
    let n0 = *first.frame.z();
    let a = *first.frame.x();
    let o = first.frame.origin();
    let step = second.frame.origin() - o;
    let rise = n0.dot(step);
    if rise.is_nan() || rise.abs() <= res {
        return Err(LoftError::Refused(LoftRefusal::StepInPlane).into());
    }
    let n = if rise > 0.0 { n0 } else { -n0 };
    let h = rise.abs();
    let s = n.cross(a);
    let [lower, own] = &kept;
    let (lower, own) = (hull_pieces(0, lower, a, s)?, hull_pieces(1, own, a, s)?);
    // The second plane tilts by the sine between the normals; over its own reach that is
    // how far its points leave the plane parallel to the first.
    let tilt = n0.cross(*second.frame.z()).length();
    let reach = own.iter().map(radius).fold(0.0, f64::max);
    let lean = tilt * reach;
    if lean > res || lean.is_nan() {
        return Err(LoftError::Refused(LoftRefusal::NotParallel).into());
    }
    let shift = Vec2::new(step.dot(a), step.dot(s));
    let upper: Vec<Piece> = own.iter().map(|p| p.shifted(shift)).collect();
    let reach = lower.iter().chain(&upper).map(radius).fold(1.0, f64::max);
    // Two normal directions closer than this are one: their rulings part by less than the
    // resolution over the sections' reach.
    let eps = res / reach;
    let lo = Support::new(0, &ccw(lower), eps)?;
    let hi = Support::new(1, &ccw(upper), eps)?;
    let walls = walls(&lo, &hi, eps);
    let place = Place { o, a, s, n, h };
    let built = build(&walls, &place, *doc)?;
    let end = built
        .end
        .ok_or(MakeError::Loft(LoftError::Defect(LoftDefect::Matching)))?;
    Ok(Made {
        body: built.body,
        faces: HullFaces {
            start: built.start,
            end,
            walls: built.walls,
        },
    })
}

/// The convex hull of the convex `section` and the point `apex` off its plane: the pyramid or
/// cone on it (the [module](self)'s walls to a point), capped by the section.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: refused for a section open, degenerate or not
/// finite, an apex not finite ([`LoftRefusal::NotFinite`] naming section 1),
/// [`LoftRefusal::NotConvex`], [`LoftRefusal::StepInPlane`] when the apex is within the
/// resolution of the section's plane; the constructor's defects. A cone beside a flat wall
/// (a rounded square's pyramid) is built: the body check decides the walls where they meet at
/// the apex (the pin builds it).
pub fn loft_hull_to_point(
    section: &Section,
    apex: Point3,
    cx: &mut Cx<'_>,
) -> Result<Made<ApexFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let res = doc.resolution().zone().mm();
    if !section.frame.origin().is_finite() {
        return Err(LoftError::Refused(LoftRefusal::NotFinite { section: 0 }).into());
    }
    if !apex.is_finite() {
        return Err(LoftError::Refused(LoftRefusal::NotFinite { section: 1 }).into());
    }
    closed(0, &section.segments, res)?;
    let n0 = *section.frame.z();
    let a = *section.frame.x();
    let o = section.frame.origin();
    let step = apex - o;
    let rise = n0.dot(step);
    if rise.is_nan() || rise.abs() <= res {
        return Err(LoftError::Refused(LoftRefusal::StepInPlane).into());
    }
    let n = if rise > 0.0 { n0 } else { -n0 };
    let s = n.cross(a);
    let mut budget = cx.budget();
    let kept = section.without_points(res, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let kept = kept?;
    still_closed(0, &kept, res)?;
    let lower = hull_pieces(0, &kept, a, s)?;
    let tip = Point2::new(step.dot(a), step.dot(s));
    let reach = lower
        .iter()
        .map(radius)
        .fold(tip.to_vec().length().max(1.0), f64::max);
    let eps = res / reach;
    let lo = Support::new(0, &ccw(lower), eps)?;
    let hi = Support::apex(tip, lo.base, eps);
    let walls = walls(&lo, &hi, eps);
    let place = Place {
        o,
        a,
        s,
        n,
        h: rise.abs(),
    };
    let built = build(&walls, &place, *doc)?;
    Ok(Made {
        body: built.body,
        faces: ApexFaces {
            base: built.start,
            walls: built.walls,
        },
    })
}

/// Refuses the section `i` where what is `kept` of it does not close within `res`: each segment left
/// out met its neighbours, and several in a row may bridge more than that.
fn still_closed(i: usize, kept: &Kept<'_>, res: f64) -> Result<(), LoftError> {
    closed(i, &kept.section.segments, res).map_err(|e| kept.named(e))
}

/// The section's pieces in the plane of `a`, `s`; refused when a piece is free-form, which
/// the walls (of lines and circular arcs) do not take.
fn hull_pieces(i: usize, kept: &Kept<'_>, a: Vec3, s: Vec3) -> Result<Vec<Piece>, LoftError> {
    let section = kept.section.as_ref();
    let pieces =
        pieces_in(i, &section.frame, &section.segments, a, s).map_err(|e| kept.named(e))?;
    match pieces.iter().position(|p| matches!(p, Piece::Free { .. })) {
        Some(segment) => Err(LoftError::Refused(LoftRefusal::FreeForm {
            section: i,
            segment: kept.given(segment),
        })),
        None => Ok(pieces),
    }
}

/// How far a piece reaches from the origin of its coordinates (a bound for a free-form one,
/// which [`hull_pieces`] refuses before).
fn radius(p: &Piece) -> f64 {
    match *p {
        Piece::Line { a, b } => a.to_vec().length().max(b.to_vec().length()),
        Piece::Arc { c, r, .. } => c.to_vec().length() + r,
        Piece::Free { f, .. } => f.reach(),
    }
}

/// The loop wound counter-clockwise.
fn ccw(pieces: Vec<Piece>) -> Vec<Piece> {
    if area_centroid(&pieces).0 < 0.0 {
        pieces.iter().rev().map(Piece::reversed).collect()
    } else {
        pieces
    }
}

/// `x` brought into `(-PI, PI]`.
fn wrap(x: f64) -> f64 {
    let y = x.rem_euclid(TAU);
    if y > PI { y - TAU } else { y }
}

/// The outward normal's angle along a counter-clockwise line from `a` to `b`.
fn line_normal(a: Point2, b: Point2) -> f64 {
    let d = b - a;
    fmath::atan2(-d.x, d.y)
}

fn on_circle(c: Point2, r: f64, angle: f64) -> Point2 {
    let (sn, cs) = fmath::sin_cos(angle);
    Point2::new(c.x + r * cs, c.y + r * sn)
}

/// A piece of a convex loop by the outward normals it holds, `lo` to `hi` on an unwrapped
/// angle (`lo == hi` for a side).
#[derive(Debug, Clone, Copy)]
enum Feat {
    /// A side from `p` to `q` whose normal is at `at`.
    Side { p: Point2, q: Point2, at: f64 },
    /// An arc about `c` of radius `r` from `p` (normal `lo`) to `q` (normal `hi`).
    Arc {
        c: Point2,
        r: f64,
        lo: f64,
        hi: f64,
        p: Point2,
        q: Point2,
    },
    /// A corner at `p` holding the normals from `lo` to the next feature's.
    Corner { p: Point2, lo: f64 },
}

impl Feat {
    const fn lo(&self) -> f64 {
        match *self {
            Self::Side { at, .. } => at,
            Self::Arc { lo, .. } | Self::Corner { lo, .. } => lo,
        }
    }
}

/// A section's support: what it holds at each outward normal.
struct Support {
    feats: Vec<Feat>,
    /// The first feature's `lo`; the features run over `[base, base + TAU)`.
    base: f64,
    eps: f64,
}

/// What a section holds at one normal: a side, or a point.
#[derive(Debug, Clone, Copy, PartialEq)]
enum At {
    Side(Point2, Point2),
    Point(Point2),
}

impl At {
    /// The end met first going counter-clockwise, and the last.
    const fn ends(self) -> (Point2, Point2) {
        match self {
            Self::Side(p, q) => (p, q),
            Self::Point(p) => (p, p),
        }
    }
}

/// What a section holds over an open interval of normals.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Over {
    Corner(Point2),
    /// An arc about `c` of radius `r` from the angle `t0` through `sweep`, from `p` to `q`.
    Arc {
        c: Point2,
        r: f64,
        t0: f64,
        sweep: f64,
        p: Point2,
        q: Point2,
    },
}

impl Support {
    /// A collapsed section: one corner at `p` holding every normal from `base` round.
    fn apex(p: Point2, base: f64, eps: f64) -> Self {
        Self {
            feats: vec![Feat::Corner { p, lo: base }],
            base,
            eps,
        }
    }

    fn new(section: usize, pieces: &[Piece], eps: f64) -> Result<Self, LoftError> {
        let bent = || LoftError::Refused(LoftRefusal::NotConvex { section });
        let m = pieces.len();
        // The normals at each piece's start and end, as given.
        let ends = |p: &Piece| -> Result<(f64, f64), LoftError> {
            match *p {
                Piece::Line { a, b } => {
                    let t = line_normal(a, b);
                    Ok((t, t))
                }
                Piece::Arc { from, sweep, .. } if sweep > 0.0 => Ok((from, from + sweep)),
                // A clockwise arc; a free-form piece is refused by `hull_pieces` before.
                Piece::Arc { .. } | Piece::Free { .. } => Err(bent()),
            }
        };
        // Start at a corner when there is one, so collinear sides never straddle the start.
        let mut start = 0;
        for i in 0..m {
            let prev = pieces.get((i + m - 1) % m).ok_or_else(bent)?;
            let here = pieces.get(i).ok_or_else(bent)?;
            if wrap(ends(here)?.0 - ends(prev)?.1) > eps {
                start = i;
                break;
            }
        }
        let mut feats: Vec<Feat> = Vec::with_capacity(2 * m);
        let first = pieces.get(start).ok_or_else(bent)?;
        let base = ends(first)?.0;
        let mut cur = base;
        // Each piece starts where the one before ends, bit for bit.
        let mut joint = pieces.get((start + m - 1) % m).ok_or_else(bent)?.end();
        for k in 0..m {
            let piece = *pieces.get((start + k) % m).ok_or_else(bent)?;
            let (t0, t1) = ends(&piece)?;
            let turn = if k == 0 { 0.0 } else { wrap(t0 - cur) };
            if turn < -eps {
                return Err(bent());
            }
            if turn > eps {
                feats.push(Feat::Corner { p: joint, lo: cur });
                cur += turn;
            }
            match piece {
                Piece::Line { b, .. } => {
                    if let Some(Feat::Side { q, .. }) = feats.last_mut()
                        && turn <= eps
                        && k > 0
                    {
                        // Collinear with the side before: one side.
                        *q = b;
                    } else {
                        feats.push(Feat::Side {
                            p: joint,
                            q: b,
                            at: cur,
                        });
                    }
                    joint = b;
                }
                Piece::Arc { c, r, sweep, b, .. } => {
                    let _ = t1;
                    feats.push(Feat::Arc {
                        c,
                        r,
                        lo: cur,
                        hi: cur + sweep,
                        p: joint,
                        q: b,
                    });
                    cur += sweep;
                    joint = b;
                }
                // Refused by `ends` above.
                Piece::Free { .. } => return Err(bent()),
            }
        }
        // The closing turn back to the start, which must bring the normal round exactly once.
        let last = pieces.get((start + m - 1) % m).ok_or_else(bent)?;
        let turn = wrap(base - ends(last)?.1);
        let round = cur + turn - base;
        let off = (round - TAU).abs();
        if turn < -eps || off > 1e-6 || off.is_nan() {
            return Err(bent());
        }
        if turn > eps {
            feats.push(Feat::Corner { p: joint, lo: cur });
        }
        if feats.is_empty() {
            return Err(bent());
        }
        Ok(Self { feats, base, eps })
    }

    /// `angle` brought into `[base, base + TAU)`.
    fn local(&self, angle: f64) -> f64 {
        self.base + (angle - self.base).rem_euclid(TAU)
    }

    /// The index of the feature whose `lo` is the last at or below `t` (local).
    fn index(&self, t: f64) -> usize {
        self.feats
            .partition_point(|f| f.lo() <= t)
            .saturating_sub(1)
    }

    /// The side at `angle` within `eps`, if any.
    fn side(&self, angle: f64) -> Option<(Point2, Point2)> {
        let t = self.local(angle);
        let i = self.index(t + self.eps);
        let near = |f: &Feat| match *f {
            Feat::Side { p, q, at } => {
                let d = wrap(t - at).abs();
                (d <= self.eps).then_some((p, q))
            }
            _ => None,
        };
        let n = self.feats.len();
        // The side just below (or, across the wrap, the last feature).
        self.feats
            .get(i)
            .and_then(near)
            .or_else(|| self.feats.get((i + n - 1) % n).and_then(near))
            .or_else(|| self.feats.first().and_then(near))
    }

    /// What the section holds at `angle`.
    fn at(&self, angle: f64) -> At {
        if let Some((p, q)) = self.side(angle) {
            return At::Side(p, q);
        }
        At::Point(self.point(angle))
    }

    /// The point the section holds at `angle`, where it holds no side.
    fn point(&self, angle: f64) -> Point2 {
        let t = self.local(angle);
        let n = self.feats.len();
        let i = self.index(t);
        let f = self.feats.get(i % n.max(1)).copied();
        match f {
            Some(Feat::Corner { p, .. }) => p,
            Some(Feat::Side { q, .. }) => q,
            Some(Feat::Arc {
                c, r, lo, hi, p, q, ..
            }) => {
                if (t - lo).abs() <= self.eps {
                    p
                } else if (hi - t).abs() <= self.eps {
                    q
                } else {
                    on_circle(c, r, t)
                }
            }
            None => Point2::new(0.0, 0.0),
        }
    }

    /// What the section holds over the angles from `from` to `to`, between breaks; `p` and
    /// `q` are its points at the two breaks.
    fn over(&self, from: f64, to: f64, p: Point2, q: Point2) -> Over {
        let mid = self.local((from + to) / 2.0);
        let n = self.feats.len();
        match self.feats.get(self.index(mid) % n.max(1)).copied() {
            Some(Feat::Arc { c, r, .. }) => Over::Arc {
                c,
                r,
                t0: from,
                sweep: to - from,
                p,
                q,
            },
            Some(Feat::Corner { p, .. }) => Over::Corner(p),
            // A side holds one angle; between breaks it can only be a rounding's sliver.
            Some(Feat::Side { q: e, .. }) => Over::Corner(e),
            None => Over::Corner(p),
        }
    }

    /// Every break of the section: each feature's lowest normal.
    fn breaks(&self) -> impl Iterator<Item = f64> + '_ {
        self.feats.iter().map(Feat::lo)
    }
}

/// A side of a wall: one section's part of it.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Part {
    Point(Point2),
    Side(Point2, Point2),
    Arc {
        c: Point2,
        r: f64,
        t0: f64,
        sweep: f64,
        p: Point2,
        q: Point2,
    },
}

impl Part {
    const fn start(&self) -> Point2 {
        match *self {
            Self::Point(p) | Self::Side(p, _) | Self::Arc { p, .. } => p,
        }
    }

    const fn end(&self) -> Point2 {
        match *self {
            Self::Point(p) | Self::Side(_, p) | Self::Arc { q: p, .. } => p,
        }
    }

    const fn is_point(&self) -> bool {
        matches!(self, Self::Point(_))
    }
}

impl From<At> for Part {
    fn from(a: At) -> Self {
        match a {
            At::Side(p, q) => Self::Side(p, q),
            At::Point(p) => Self::Point(p),
        }
    }
}

impl From<Over> for Part {
    fn from(o: Over) -> Self {
        match o {
            Over::Corner(p) => Self::Point(p),
            Over::Arc {
                c,
                r,
                t0,
                sweep,
                p,
                q,
            } => Self::Arc {
                c,
                r,
                t0,
                sweep,
                p,
                q,
            },
        }
    }
}

/// A wall: the first section's part and the second's.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Wall {
    lower: Part,
    upper: Part,
}

impl Wall {
    const fn flat(&self) -> bool {
        !matches!(self.lower, Part::Arc { .. }) && !matches!(self.upper, Part::Arc { .. })
    }
}

/// The walls, counter-clockwise round the normal.
fn walls(lo: &Support, hi: &Support, eps: f64) -> Vec<Wall> {
    let base = lo.base;
    let mut breaks: Vec<f64> = lo
        .breaks()
        .chain(hi.breaks())
        .map(|t| base + (t - base).rem_euclid(TAU))
        .collect();
    breaks.sort_by(f64::total_cmp);
    let mut merged: Vec<f64> = Vec::with_capacity(breaks.len());
    for t in breaks {
        match merged.last() {
            Some(&l) if t - l <= eps => {}
            _ => merged.push(t),
        }
    }
    if let (Some(&f), Some(&l)) = (merged.first(), merged.last())
        && merged.len() > 1
        && f + TAU - l <= eps
    {
        merged.pop();
    }
    let count = merged.len();
    let first = merged.first().copied().unwrap_or(base);
    let mut out = Vec::with_capacity(2 * count);
    for (k, &t) in merged.iter().enumerate() {
        let next = merged.get(k + 1).copied().unwrap_or(first + TAU);
        let (a, b) = (lo.at(t), hi.at(t));
        if matches!(a, At::Side(..)) || matches!(b, At::Side(..)) {
            out.push(Wall {
                lower: a.into(),
                upper: b.into(),
            });
        }
        let (na, nb) = (lo.at(next), hi.at(next));
        let lower = lo.over(t, next, a.ends().1, na.ends().0);
        let upper = hi.over(t, next, b.ends().1, nb.ends().0);
        if matches!(lower, Over::Arc { .. }) || matches!(upper, Over::Arc { .. }) {
            out.push(Wall {
                lower: lower.into(),
                upper: upper.into(),
            });
        }
    }
    out
}

/// Where the sections lie: the first's origin, the shared axes and the rise `h` along `n`.
struct Place {
    o: Point3,
    a: Vec3,
    s: Vec3,
    n: Vec3,
    h: f64,
}

impl Place {
    fn world(&self, p: Point2, up: bool) -> Point3 {
        let z = if up { self.h } else { 0.0 };
        self.o + self.a * p.x + self.s * p.y + self.n * z
    }

    fn dir(&self, d: Vec2) -> Vec3 {
        self.a * d.x + self.s * d.y
    }
}

fn xyz(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The rational quadratic of a part over the angles of its wall's arc: knots, weights, and
/// each row's points (`Point` parts repeat their point).
struct Rows {
    knots: Vec<f64>,
    weights: Vec<f64>,
    points: [Vec<[f64; 3]>; 2],
}

fn rows(wall: &Wall, place: &Place) -> Result<Rows, MakeError> {
    let ((Part::Arc { sweep, .. }, _) | (_, Part::Arc { sweep, .. })) = (wall.lower, wall.upper)
    else {
        return Err(LoftError::Defect(LoftDefect::Matching).into());
    };
    let m = (sweep / FRAC_PI_2 - 1e-9).ceil().max(1.0);
    let count = m as usize;
    let step = sweep / m;
    let w = fmath::cos(step / 2.0);
    let mut knots = vec![0.0; 3];
    let mut weights = Vec::with_capacity(2 * count + 1);
    for k in 0..count {
        weights.extend([1.0, w]);
        let u = if k + 1 == count {
            1.0
        } else {
            (k + 1) as f64 / m
        };
        knots.extend([u, u]);
    }
    knots.push(1.0);
    weights.push(1.0);
    let row = |part: Part, up: bool| -> Vec<[f64; 3]> {
        let mut out = Vec::with_capacity(2 * count + 1);
        match part {
            Part::Arc { c, r, t0, p, q, .. } => {
                for k in 0..count {
                    let a = t0 + step * k as f64;
                    let start = if k == 0 { p } else { on_circle(c, r, a) };
                    out.push(xyz(place.world(start, up)));
                    out.push(xyz(place.world(on_circle(c, r / w, a + step / 2.0), up)));
                }
                out.push(xyz(place.world(q, up)));
            }
            other => {
                let p = xyz(place.world(other.start(), up));
                out.resize(2 * count + 1, p);
            }
        }
        out
    };
    Ok(Rows {
        knots,
        weights,
        points: [row(wall.lower, false), row(wall.upper, true)],
    })
}

/// A hull's body as built: the second cap is none when the second section is a point.
struct Built {
    body: scx_brep::Brep,
    start: FaceId,
    end: Option<FaceId>,
    walls: Vec<FaceId>,
}

/// The body of `walls` between the two caps (one, when the second section is a point).
fn build(walls: &[Wall], place: &Place, doc: Document) -> Result<Built, MakeError> {
    let count = walls.len();
    let bad = || MakeError::from(LoftError::Defect(LoftDefect::Matching));
    if count == 0 {
        return Err(bad());
    }
    let wall = |j: usize| walls.get(j % count).copied().ok_or_else(bad);
    for j in 0..count {
        let (w, next) = (wall(j)?, wall(j + 1)?);
        if w.lower.end() != next.lower.start() || w.upper.end() != next.upper.start() {
            return Err(bad());
        }
    }
    let mut asm = Assembly::new(&doc)?;
    // A ruling's vertex on each section: shared with the ruling before when the wall
    // between holds a point of that section.
    let mut verts: [Vec<Option<VertexId>>; 2] = [vec![None; count], vec![None; count]];
    for (side, list) in verts.iter_mut().enumerate() {
        let part = |j: usize| -> Result<Part, MakeError> {
            let w = wall(j)?;
            Ok(if side == 0 { w.lower } else { w.upper })
        };
        let Some(first) =
            (0..count).find(|&j| part((j + count - 1) % count).is_ok_and(|p| !p.is_point()))
        else {
            // Every wall holds a point of this section: a collapsed section, one vertex.
            let v = asm.vertex(place.world(part(0)?.start(), side == 1))?;
            list.fill(Some(v));
            continue;
        };
        let mut last: Option<VertexId> = None;
        for t in 0..count {
            let j = (first + t) % count;
            let v = match last {
                Some(v) if part((j + count - 1) % count)?.is_point() => v,
                _ => asm.vertex(place.world(part(j)?.start(), side == 1))?,
            };
            if let Some(slot) = list.get_mut(j) {
                *slot = Some(v);
            }
            last = Some(v);
        }
    }
    let vert = |side: usize, j: usize| -> Result<VertexId, MakeError> {
        verts
            .get(side)
            .and_then(|l| l.get(j % count))
            .copied()
            .flatten()
            .ok_or_else(bad)
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
    let straight = |asm: &mut Assembly<'_>, p: Point3, q: Point3, ends: [VertexId; 2]| {
        let line = Line::new(p, q - p).map_err(|e| MakeError::Defect(Defect::Curve(e)))?;
        asm.edge(Curve::Line(line), unit, ends)
    };
    let mut rulings: Vec<EdgeId> = Vec::with_capacity(count);
    for j in 0..count {
        let w = wall(j)?;
        let (p, q) = (
            place.world(w.lower.start(), false),
            place.world(w.upper.start(), true),
        );
        rulings.push(straight(&mut asm, p, q, [vert(0, j)?, vert(1, j)?])?);
    }
    let ruling = |j: usize| rulings.get(j % count).copied().ok_or_else(bad);
    // Each wall's edge on each section (none for a point), and the wall's rows.
    let mut rims: [Vec<Option<EdgeId>>; 2] = [vec![None; count], vec![None; count]];
    let mut nets: Vec<Option<Rows>> = Vec::with_capacity(count);
    for j in 0..count {
        let w = wall(j)?;
        let rws = if w.flat() {
            None
        } else {
            Some(rows(&w, place)?)
        };
        for (side, part) in [(0, w.lower), (1, w.upper)] {
            let up = side == 1;
            let ends = [vert(side, j)?, vert(side, j + 1)?];
            let e = match part {
                Part::Point(_) => None,
                Part::Side(p, q) => Some(straight(
                    &mut asm,
                    place.world(p, up),
                    place.world(q, up),
                    ends,
                )?),
                Part::Arc { .. } => {
                    let r = rws.as_ref().ok_or_else(bad)?;
                    let row = r.points.get(side).ok_or_else(bad)?;
                    let curve = NurbsCurve::new(
                        KnotVector::new(2, r.knots.clone()).map_err(nurbs)?,
                        row.clone(),
                        Some(r.weights.clone()),
                    )
                    .map_err(nurbs)?;
                    Some(asm.edge(Curve::Nurbs(Arc::new(curve)), unit, ends)?)
                }
            };
            if let Some(slot) = rims.get_mut(side).and_then(|l| l.get_mut(j)) {
                *slot = e;
            }
        }
        nets.push(rws);
    }
    let rim = |side: usize, j: usize| rims.get(side).and_then(|l| l.get(j)).copied().flatten();
    let mut faces = Vec::with_capacity(count);
    for j in 0..count {
        let w = wall(j)?;
        let face = match nets.get(j).and_then(Option::as_ref) {
            None => {
                // Flat: along a side, across the rulings.
                let along = match (w.lower, w.upper) {
                    (Part::Side(p, q), _) | (_, Part::Side(p, q)) => place.dir(q - p),
                    _ => return Err(bad()),
                };
                let across =
                    place.world(w.upper.start(), true) - place.world(w.lower.start(), false);
                let normal = along.cross(across);
                let frame = Frame::new(place.world(w.lower.start(), false), normal, along)
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                let mut lp = Vec::with_capacity(4);
                if let Some(e) = rim(0, j) {
                    lp.push((e, Sense::Forward));
                }
                lp.push((ruling(j + 1)?, Sense::Forward));
                if let Some(e) = rim(1, j) {
                    lp.push((e, Sense::Reversed));
                }
                lp.push((ruling(j)?, Sense::Reversed));
                asm.face(Surface::Plane(Plane::new(frame)), &[lp])?
            }
            Some(r) => {
                let [low, high] = &r.points;
                let mut pts = Vec::with_capacity(2 * low.len());
                let mut wts = Vec::with_capacity(2 * low.len());
                for ((p, q), wt) in low.iter().zip(high).zip(&r.weights) {
                    pts.extend([*p, *q]);
                    wts.extend([*wt, *wt]);
                }
                let rows_n = low.len();
                let surface = NurbsSurface::new(
                    KnotVector::new(2, r.knots.clone()).map_err(nurbs)?,
                    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(nurbs)?,
                    Net::new(rows_n, 2, pts).map_err(surf)?,
                    Some(Net::new(rows_n, 2, wts).map_err(surf)?),
                )
                .map_err(surf)?;
                let line = |o: Point2, d: Vec2| -> Result<UseGeom, MakeError> {
                    Ok(UseGeom::Pcurve {
                        curve: Curve2::Line(
                            Line2::new(o, d).map_err(|e| MakeError::Defect(Defect::Curve(e)))?,
                        ),
                        interval: unit,
                    })
                };
                let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
                let p = |u: f64, v: f64| Point2::new(u, v);
                let bottom = match rim(0, j) {
                    Some(e) => EdgeUse::new(e, Sense::Forward, line(p(0.0, 0.0), x)?),
                    None => EdgeUse::new(
                        asm.collapsed(vert(0, j)?)?,
                        Sense::Forward,
                        line(p(0.0, 0.0), x)?,
                    ),
                };
                let top = match rim(1, j) {
                    Some(e) => EdgeUse::new(e, Sense::Reversed, line(p(0.0, 1.0), x)?),
                    None => EdgeUse::new(
                        asm.collapsed(vert(1, j)?)?,
                        Sense::Forward,
                        line(p(1.0, 1.0), -x)?,
                    ),
                };
                let uses = vec![
                    bottom,
                    EdgeUse::new(ruling(j + 1)?, Sense::Forward, line(p(1.0, 0.0), y)?),
                    top,
                    EdgeUse::new(ruling(j)?, Sense::Reversed, line(p(0.0, 0.0), y)?),
                ];
                asm.face_records(face_surface(Arc::new(surface)), vec![LoopRecord::new(uses)])?
            }
        };
        faces.push(face);
    }
    let cap = |up: bool, z: Vec3| {
        let o = place.world(Point2::new(0.0, 0.0), up);
        Frame::new(o, z, place.a)
            .map(|f| Surface::Plane(Plane::new(f)))
            .ok_or(MakeError::Defect(Defect::PlaneFrame))
    };
    let start_loop: Vec<(EdgeId, Sense)> = (0..count)
        .rev()
        .filter_map(|j| rim(0, j))
        .map(|e| (e, Sense::Reversed))
        .collect();
    let end_loop: Vec<(EdgeId, Sense)> = (0..count)
        .filter_map(|j| rim(1, j))
        .map(|e| (e, Sense::Forward))
        .collect();
    let start = asm.face(cap(false, -place.n)?, &[start_loop])?;
    let end = if end_loop.is_empty() {
        None
    } else {
        Some(asm.face(cap(true, place.n)?, &[end_loop])?)
    };
    Ok(Built {
        body: asm.finish()?,
        start,
        end,
        walls: faces,
    })
}

fn nurbs(e: scx_nurbs::NurbsError) -> MakeError {
    LoftError::Defect(LoftDefect::Nurbs(e)).into()
}

fn surf(e: scx_nurbs_surface::NurbsSurfaceError) -> MakeError {
    LoftError::Defect(LoftDefect::Surface(e)).into()
}
