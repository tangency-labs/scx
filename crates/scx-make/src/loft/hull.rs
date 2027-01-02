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
//!   corner or arc point. Two sides turned from each other by next to nothing are one wall too,
//!   where its four corners are within the resolution of one plane: the wall, its plane and the
//!   gap recorded on its edges are those of [`loft`](super::loft), which makes a
//!   [`polyhedron`](crate::polyhedron) there. Past the resolution they are two triangles.
//!   Beside an arc's wall they are two triangles already where the turn is more than the
//!   resolution over the sections' reach;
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
//! Normals closer than the resolution over the sections' reach are one. That is decided once, when
//! they are put in order, and the walls are read off it. An arc is not cut closer than the
//! resolution to its ends or to the cut before, as an edge that short is none.
//!
//! The work is linear in the sections' pieces, plus the sort of their normals.
//!
//! **To a point** ([`loft_hull_to_point`], task `CO32b`): the hull of one convex section and
//! an apex off its plane, the apex taken as a collapsed second section, a corner holding every
//! normal. Each side gives a flat triangle and each arc an oblique cone to the apex: the
//! pin's `loft_to_point`, its walls exact.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::{EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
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
use crate::polyhedron::RingPlane;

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
/// Two sides, one of each section, that are turned a little from each other are one flat wall as
/// long as its four corners are within the resolution of its plane, and two triangles past that.
/// Where the wall is beside an arc's, it is two triangles as soon as the turn, in radians, is more
/// than the resolution over the sections' reach: the distance of their farthest point from the
/// first section's origin, or 1 where that is less.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: refused for a section open, degenerate or not
/// finite, [`LoftRefusal::NotConvex`], [`LoftRefusal::NotParallel`], or
/// [`LoftRefusal::StepInPlane`] when the second plane is within the resolution of the
/// first; the constructor's defects.
pub fn loft_hull(sections: &[Section; 2], cx: &mut Cx<'_>) -> Result<Made<HullFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = hull_within(sections, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_hull`] under the caller's `budget`.
fn hull_within(
    sections: &[Section; 2],
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<HullFaces>, MakeError> {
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
    let [below, above] = [first, second].map(|s| s.without_points(res, budget, cx.stop));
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
    pay([lower, own], budget, cx.stop)?;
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
    // Two normal directions closer than this are one: a point no farther out than the reach
    // moves by less than the resolution between them.
    let eps = res / reach;
    let lo = Support::new(0, &ccw(lower), eps)?;
    let hi = Support::new(1, &ccw(upper), eps)?;
    let place = Place { o, a, s, n, h };
    let walls = walls(&lo, &hi, eps, &place, res);
    let built = build(&walls, &place, cx, budget)?;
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
    let mut budget = cx.budget();
    let made = hull_to_point_within(section, apex, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_hull_to_point`] under the caller's `budget`.
fn hull_to_point_within(
    section: &Section,
    apex: Point3,
    cx: &Cx<'_>,
    budget: &mut Budget,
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
    let kept = section.without_points(res, budget, cx.stop)?;
    still_closed(0, &kept, res)?;
    pay([&kept], budget, cx.stop)?;
    let lower = hull_pieces(0, &kept, a, s)?;
    let tip = Point2::new(step.dot(a), step.dot(s));
    let reach = lower
        .iter()
        .map(radius)
        .fold(tip.to_vec().length().max(1.0), f64::max);
    let eps = res / reach;
    let lo = Support::new(0, &ccw(lower), eps)?;
    let hi = Support::apex(tip, lo.base);
    let place = Place {
        o,
        a,
        s,
        n,
        h: rise.abs(),
    };
    let walls = walls(&lo, &hi, eps, &place, res);
    let built = build(&walls, &place, cx, budget)?;
    Ok(Made {
        body: built.body,
        faces: ApexFaces {
            base: built.start,
            walls: built.walls,
        },
    })
}

/// Pays for the walls of the `kept` sections: some passes over their pieces, and the sort of their
/// normals.
fn pay<const N: usize>(
    kept: [&Kept<'_>; N],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    stop.check().map_err(LoftError::Stopped)?;
    let pieces: u64 = kept.iter().map(|k| k.section.segments.len() as u64).sum();
    let work = pieces.saturating_mul(u64::from(pieces.max(1).ilog2()) + 1);
    budget.charge(work).map_err(LoftError::Exhausted)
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

    /// Whether `later`, a feature of the same section further round, can't start at the same
    /// station: it would leave out this arc, or a side.
    const fn parts_from(&self, later: &Self) -> bool {
        matches!(
            (self, later),
            (Self::Arc { .. }, _) | (Self::Side { .. }, Self::Side { .. })
        )
    }
}

/// A section's support: what it holds at each outward normal.
struct Support {
    /// In order round. A side's normal is the next feature's too.
    feats: Vec<Feat>,
    /// The normal the features start from; they run over `[base, base + TAU)`.
    base: f64,
}

impl Support {
    /// A collapsed section: one corner at `p` holding every normal from `base` round.
    fn apex(p: Point2, base: f64) -> Self {
        Self {
            feats: vec![Feat::Corner { p, lo: base }],
            base,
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
        // Start at a corner when there is one, else not between two lines: collinear sides never
        // straddle the start.
        let mut corner = None;
        for i in 0..m {
            let prev = pieces.get((i + m - 1) % m).ok_or_else(bent)?;
            let here = pieces.get(i).ok_or_else(bent)?;
            if wrap(ends(here)?.0 - ends(prev)?.1) > eps {
                corner = Some(i);
                break;
            }
        }
        let line = |i: usize| matches!(pieces.get(i % m), Some(Piece::Line { .. }));
        let start = match corner {
            Some(i) => i,
            None if line(0) && line(m - 1) => (1..m).find(|&i| !line(i - 1)).unwrap_or(0),
            None => 0,
        };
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
        // The closing turn back to the start, which must bring the normal round once. `cur` stands
        // off the last piece's normal by the turns under `eps` that were left out, so `round` is
        // whole turns only to within that.
        let last = pieces.get((start + m - 1) % m).ok_or_else(bent)?;
        let turn = wrap(base - ends(last)?.1);
        let round = cur + turn - base;
        let off = (round - TAU).abs();
        if turn < -eps || off > PI || off.is_nan() {
            return Err(bent());
        }
        if turn > eps {
            feats.push(Feat::Corner { p: joint, lo: cur });
        } else if let [_, .., Feat::Side { .. }] = feats.as_slice() {
            // A side that runs smoothly into the first arc has that one's first normal.
            feats.rotate_right(1);
        }
        if feats.is_empty() {
            return Err(bent());
        }
        Ok(Self { feats, base })
    }

    /// `angle` brought into `[base, base + TAU)`.
    fn local(&self, angle: f64) -> f64 {
        self.base + (angle - self.base).rem_euclid(TAU)
    }

    /// The normal each feature starts at, in `[from, from + TAU)`. A side or a corner that
    /// rounding puts past the next feature starts where that one does: they are at most half a
    /// turn apart.
    fn breaks(&self, from: f64) -> Vec<f64> {
        let at: Vec<f64> = self
            .feats
            .iter()
            .map(|f| from + (f.lo() - from).rem_euclid(TAU))
            .collect();
        let next = at.iter().cycle().skip(1);
        self.feats
            .iter()
            .zip(at.iter().zip(next))
            .map(|(f, (&t, &next))| {
                // Past it over `from` too, where the next one is nearly a turn further on.
                let past = t - next;
                let past = (0.0..FRAC_PI_2).contains(&past) || past < FRAC_PI_2 - TAU;
                if past && !matches!(f, Feat::Arc { .. }) {
                    next
                } else {
                    t
                }
            })
            .collect()
    }

    /// What the section holds at each of the stations at the normals `at` and on from it to the
    /// next, where feature `i` starts at the station `starts[i]`.
    ///
    /// Each stretch starts at the point the one before ends at. Along an arc the section steps on
    /// only to a point at least `res` from where it stands and from the arc's end: a shorter edge
    /// is none.
    fn stretches(&self, starts: &[usize], at: &[f64], res: f64) -> Vec<Stretch> {
        let count = at.len();
        let start = at.first().copied().unwrap_or(self.base);
        let normal = |j: usize| at.get(j).copied().unwrap_or(start + TAU);
        let nowhere = Part::Point(Point2::new(0.0, 0.0));
        let unset = Stretch {
            at: nowhere,
            on: nowhere,
        };
        let mut out = vec![unset; count];
        for (i, (feat, &from)) in self.feats.iter().zip(starts).enumerate() {
            let to = starts.get(i + 1).or_else(|| starts.first());
            let to = to.copied().unwrap_or(from);
            // From a station to the same one an arc goes right round, and so does a lone feature.
            let round = matches!(feat, Feat::Arc { .. }) || self.feats.len() == 1;
            let steps = if to < from || (to == from && round) {
                to + count - from
            } else {
                to - from
            };
            // Where the section comes to the station, unless it runs along a side there.
            if let Some(s) = out.get_mut(from) {
                match *feat {
                    Feat::Side { p, q, .. } => s.at = Part::Side(p, q),
                    Feat::Arc { p, .. } | Feat::Corner { p, .. } => {
                        if !matches!(s.at, Part::Side(..)) {
                            s.at = Part::Point(p);
                        }
                    }
                }
            }
            let mut here = match *feat {
                Feat::Side { q, .. } => q,
                Feat::Arc { p, .. } | Feat::Corner { p, .. } => p,
            };
            // How far along an arc that is.
            let mut gone = 0.0;
            for k in 0..steps {
                let j = (from + k) % count;
                let on = if let Feat::Arc {
                    c, r, lo, hi, q, ..
                } = *feat
                {
                    let whole = hi - lo;
                    let (point, along) = if k + 1 == steps {
                        (q, whole)
                    } else {
                        let t = normal((j + 1) % count);
                        let along = (t - lo).rem_euclid(TAU).min(whole);
                        let point = on_circle(c, r, self.local(t));
                        // Near along the arc too: one that goes nearly round ends near its start.
                        if along - gone < PI && point.distance(here) < res {
                            (here, gone)
                        } else if whole - along < PI && point.distance(q) < res {
                            (q, whole)
                        } else {
                            (point, along)
                        }
                    };
                    let (p, before) = (here, gone);
                    (here, gone) = (point, along);
                    if along == before {
                        Part::Point(p)
                    } else {
                        let t0 = normal(j);
                        Part::Arc {
                            c,
                            r,
                            t0,
                            sweep: normal(j + 1) - t0,
                            p,
                            q: point,
                        }
                    }
                } else {
                    Part::Point(here)
                };
                if let Some(s) = out.get_mut(j) {
                    s.on = on;
                }
                if k + 1 < steps
                    && let Some(s) = out.get_mut((j + 1) % count)
                {
                    s.at = Part::Point(here);
                }
            }
        }
        out
    }
}

/// The normals at which a feature of either section starts, those within `eps` of the first of
/// them as one.
struct Stations {
    /// Increasing over less than a turn, from about the first section's base: from the first of
    /// the normals that run up to it in steps within `eps`. Of several as one, the first at which
    /// an arc starts or ends, so that its wall is tangent to the side beside it; else the first.
    at: Vec<f64>,
    /// For each section, the station each of its features starts at.
    starts: [Vec<usize>; 2],
}

impl Stations {
    /// The stations of the sections `lo` and `hi`. No station holds two sides of one section, or
    /// the start of an arc and its end.
    fn new(lo: &Support, hi: &Support, eps: f64) -> Self {
        let breaks = |s: usize, of: &Support| -> Vec<(f64, usize, usize, Feat)> {
            let at = of.breaks(lo.base);
            let feats = of.feats.iter().copied().enumerate();
            at.into_iter()
                .zip(feats)
                .map(|(t, (i, f))| (t, s, i, f))
                .collect()
        };
        let mut all = breaks(0, lo);
        all.extend(breaks(1, hi));
        all.sort_by(|a, b| a.0.total_cmp(&b.0));
        // Which normals are one is asked from one that none stands close before, so the answer is
        // the same wherever the first section's drawing starts.
        let before = all.iter().rev().zip(all.iter().rev().skip(1));
        let gap = before.take_while(|(b, a)| b.0 - a.0 <= eps).count() + 1;
        if let (Some(a), Some(b)) = (all.first(), all.last())
            && a.0 + TAU - b.0 <= eps
            && gap < all.len()
        {
            all.rotate_right(gap);
            for (t, ..) in all.iter_mut().take(gap) {
                *t -= TAU;
            }
        }
        let arc = |s: usize, i: usize| {
            let feats = if s == 0 { &lo.feats } else { &hi.feats };
            let before = i.checked_sub(1).or_else(|| feats.len().checked_sub(1));
            let held = |i: usize| matches!(feats.get(i), Some(Feat::Arc { .. }));
            held(i) || before.is_some_and(held)
        };
        let mut at: Vec<f64> = Vec::with_capacity(all.len());
        // The first normal of the last station so far, and whether it stands at an arc's.
        let (mut from, mut ruled) = (f64::NEG_INFINITY, false);
        // What that station holds.
        let mut last: Vec<(usize, Feat)> = Vec::new();
        // Each feature's section, index and station.
        let mut placed: Vec<(usize, usize, usize)> = Vec::with_capacity(all.len());
        for (t, s, i, f) in all {
            if t - from > eps || last.iter().any(|(o, e)| *o == s && e.parts_from(&f)) {
                at.push(t);
                last.clear();
                (from, ruled) = (t, arc(s, i));
            } else if !ruled
                && arc(s, i)
                && let Some(l) = at.last_mut()
            {
                (*l, ruled) = (t, true);
            }
            last.push((s, f));
            placed.push((s, i, at.len() - 1));
        }
        placed.sort_unstable();
        let starts = [0, 1].map(|s| {
            let own = placed.iter().filter(|(o, _, _)| *o == s);
            own.map(|&(_, _, k)| k).collect()
        });
        Self { at, starts }
    }
}

/// What a section holds at a station, and on from it to the next one.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    /// A side or a point.
    at: Part,
    /// An arc or a point.
    on: Part,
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

    /// The plane of a flat wall. With one side it is through that and the other section's point;
    /// with two it is the one its four corners are held to.
    fn plane(&self, place: &Place) -> Result<Plane, MakeError> {
        let none = || MakeError::Defect(Defect::PlaneFrame);
        let start = place.world(self.lower.start(), false);
        let frame = match (self.lower, self.upper) {
            (Part::Side(p, q), Part::Side(..)) => {
                let held = self.held(place).ok_or_else(none)?;
                Frame::new(held.origin, held.normal, place.dir(q - p))
            }
            (Part::Side(p, q), _) | (_, Part::Side(p, q)) => {
                let along = place.dir(q - p);
                let across = place.world(self.upper.start(), true) - start;
                Frame::new(start, along.cross(across), along)
            }
            _ => return Err(LoftError::Defect(LoftDefect::Matching).into()),
        };
        frame.map(Plane::new).ok_or_else(none)
    }

    /// The plane the four corners of a wall with two sides are held to.
    fn held(&self, place: &Place) -> Option<RingPlane> {
        let ring = [
            place.world(self.lower.start(), false),
            place.world(self.lower.end(), false),
            place.world(self.upper.end(), true),
            place.world(self.upper.start(), true),
        ];
        RingPlane::of(ring.into_iter(), place.world(self.lower.start(), false))
    }

    /// This triangle and the `next` one as one wall, and the turn between their sides; `None`
    /// where they aren't two triangles on a side of each section.
    fn with(&self, next: &Self) -> Option<(Self, f64)> {
        let ((l @ Part::Side(..), Part::Point(_), Part::Point(_), u @ Part::Side(..))
        | (Part::Point(_), u @ Part::Side(..), l @ Part::Side(..), Part::Point(_))) =
            (self.lower, self.upper, next.lower, next.upper)
        else {
            return None;
        };
        let (d, e) = (l.end() - l.start(), u.end() - u.start());
        let turn = fmath::atan2(d.cross(e), d.dot(e)).abs();
        let one = Self { lower: l, upper: u };
        Some((one, turn))
    }
}

/// The walls, counter-clockwise round the normal.
fn walls(lo: &Support, hi: &Support, eps: f64, place: &Place, zone: f64) -> Vec<Wall> {
    let Stations { at, starts } = Stations::new(lo, hi, eps);
    let [below, above] = starts;
    let below = lo.stretches(&below, &at, zone);
    let above = hi.stretches(&above, &at, zone);
    let mut out = Vec::with_capacity(2 * at.len());
    for (a, b) in below.iter().zip(&above) {
        // Two sides at one station are in one plane to half the resolution: no side is longer
        // than twice the reach, and the corners stand off by a quarter of side times turn.
        let wall = Wall {
            lower: a.at,
            upper: b.at,
        };
        if !(a.at.is_point() && b.at.is_point()) {
            out.push(wall);
        }
        let on = Wall {
            lower: a.on,
            upper: b.on,
        };
        if !on.flat() {
            out.push(on);
        }
    }
    joined(&out, place, zone)
}

/// The `walls` with two triangles side by side made one wall where a plane takes its corners
/// within `zone`. Of a side between two others, with the one that turns less from it.
///
/// Not beside a ruled wall. That one is tangent to the sides, so a plane that stands off their common
/// edge by `d` meets it again at the root of `2 r d` from there, far past the zone for a large arc.
fn joined(walls: &[Wall], place: &Place, zone: f64) -> Vec<Wall> {
    let count = walls.len();
    let flat = |j: usize| walls.get(j % count).is_some_and(Wall::flat);
    let pairs = walls.iter().zip(walls.iter().cycle().skip(1)).enumerate();
    let mut pairs: Vec<(f64, usize, Wall)> = pairs
        .filter(|(j, _)| flat(j + count - 1) && flat(j + 2))
        .filter_map(|(j, (wall, next))| {
            let (one, turn) = wall.with(next)?;
            (one.held(place)?.off <= zone).then_some((turn, j, one))
        })
        .collect();
    // Of two that turn alike the first one round, counted from a pair with none before it: the
    // same one wherever the walls start.
    let mut alone = vec![true; count];
    for (_, j, _) in &pairs {
        if let Some(a) = alone.get_mut((j + 1) % count) {
            *a = false;
        }
    }
    let first = alone.iter().position(|&a| a).unwrap_or(0);
    let round = |j: usize| (j + count - first) % count;
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then(round(a.1).cmp(&round(b.1))));
    let mut out: Vec<Option<Wall>> = walls.iter().copied().map(Some).collect();
    let mut free = vec![true; count];
    for (_, j, one) in pairs {
        let next = (j + 1) % count;
        if free.get(j) != Some(&true) || free.get(next) != Some(&true) {
            continue;
        }
        for (k, wall) in [(j, Some(one)), (next, None)] {
            if let (Some(slot), Some(free)) = (out.get_mut(k), free.get_mut(k)) {
                *slot = wall;
                *free = false;
            }
        }
    }
    out.into_iter().flatten().collect()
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
fn build(
    walls: &[Wall],
    place: &Place,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Built, MakeError> {
    let doc = *cx.doc;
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
        cx.stop.check()?;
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
        cx.stop.check()?;
        let w = wall(j)?;
        let face = match nets.get(j).and_then(Option::as_ref) {
            None => {
                let mut lp = Vec::with_capacity(4);
                if let Some(e) = rim(0, j) {
                    lp.push((e, Sense::Forward));
                }
                lp.push((ruling(j + 1)?, Sense::Forward));
                if let Some(e) = rim(1, j) {
                    lp.push((e, Sense::Reversed));
                }
                lp.push((ruling(j)?, Sense::Reversed));
                // An edge more than half the resolution off the plane has no exact pcurve there.
                asm.face_fitted(
                    Surface::Plane(w.plane(place)?),
                    &[lp],
                    &[],
                    Proofs::Prove,
                    budget,
                    cx.stop,
                )?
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
