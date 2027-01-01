// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_sections.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). SolidCraft's loft
// section matching (`crates/kernel/src/ build.rs` `loft_numbered_loops`, `loft_pairing.rs`, and
// the circle re-splitting of `numbered.rs`), moved into the kernel so no application builds it.
// Changes: the pairing is MK9's (`pair.rs`); here are the winding, the carried frame, the cuts
// and the circle splitting. Every section is wound counter-clockwise about the normal the
// sections share by its signed area (the pin kept the first section's winding as given and
// flipped later ones by the planes alone). Areas and centroids of arcs are in closed form. A
// loft of circles only starts each circle at the first one's angle in the carried frame (the pin
// followed the last circle's seam). Errors are typed. Ellipse arcs and cubics are taken as the pin's
// curved segments of #16943 are (task PF19-a3, [`free`](super::free)). The runs of drawn curves
// (`joins`, `spread_soft`, `started_nearest`) are after commit 08ddd4cd09; the soft vertices
// paired among themselves (`soft_paired`, `spread_partner`) after 303f928276.

//! The sections of a loft matched one to one (research 75 §4.1; task MK10): every section in
//! the carried frame, wound alike, cut where the other's lone vertices land, and circles split
//! at their neighbour's directions, so that segment `j` of every section bounds wall `j`.
//!
//! - **The shared normal.** The first section's normal is its plane's, turned toward the
//!   second section's centre, or away from it ([`Way::Back`]). Each next one is its plane's, flipped when the step from the
//!   centre before to its own has the two normals on opposite sides (the pin's `faces_back`).
//! - **The carried frame.** The first plane's x axis, carried from each normal to the next by
//!   the least rotation between them, then projected onto the plane: each section is read in
//!   `(a, n × a)`, so that sections that turn keep one sense of "round".
//! - **Winding.** Each section is wound counter-clockwise about its normal, by signed area.
//! - **Pairing.** Each section that is not a full circle is aligned with the last one before it
//!   that is not ([`align`](super::pair::align)). Each lone vertex lands at the same share of the length between
//!   the pairs either side of it (with no pair at all, the first section's vertex 0 pairs with
//!   its nearest point of the other); two lone vertices at one share pair. Each landing cuts
//!   its segment at that share of its length, in the section and in every section before,
//!   and the new section is turned to start at the partner of the first's vertex 0.
//! - **Circles.** A full circle is split at the directions, from its centroid, of the
//!   vertices of the section before it (the first section that is not a circle, when the
//!   circle comes first), in the carried frame of each; when those do not go round once in
//!   order, at that section's perimeter shares. It is started where its vertices line up best with the
//!   section's. A loft of circles only keeps each circle whole, started at the angle the first
//!   one starts at, in the carried frame: where a circle was begun carries no pairing (issue #637).
//! - **Runs.** Where a section knows which segments are one drawn curve
//!   ([`Section::with_joins`]), a vertex that only divides a smooth run is not the loft's to keep:
//!   it pairs with nothing, lands alone and is spread evenly between the kept ones. Between two
//!   pairs, such vertices of both loops pair among themselves, spread evenly (the pin's
//!   `soft_paired`, #25995), so a section keeps as many as the section with more, not those of
//!   every section paired before it. The pairing
//!   then starts at the first section with a vertex to keep and goes on and back from there, so
//!   that a smooth section starts by its neighbour, not where it was drawn from. A wall's run
//!   ends where any section keeps a vertex.
//! - **Connectors and rails.** A connector's points are vertices that pair with each other
//!   ([`connect`](super::connect)). One or two rails turn the smooth runs and circles of a loft,
//!   and cut nothing.
//! - **Kinds.** Lines, arcs and circles, and ellipse arcs and cubics as free-form pieces
//!   ([`free`](super::free), task PF19-a3): a cut lands on one at its share of the length, the
//!   parameter there found from the summed length. A whole ellipse (equal ends) is refused
//!   `Degenerate`.
//! - **Points.** A segment that is one point within the resolution is no segment and is left out,
//!   whatever its kind and in every loft, as a curve of a section in space is
//!   ([`Section::without_points`], issue 1477).

use core::f64::consts::TAU;
use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::op::{Warning, WarningKind};
use scx_brep::{Entity, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{CrossError, LoopCrossing, Segment};

use super::connect::{
    Label, Pin, SectionPoint, Spot, one_or_two, one_order, pinned, spots, turned_breaks,
};
use super::crossing::spend;
use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::folds;
use super::free::Free;
use super::grid::thin_point;
use super::nurbs;
use super::pair::{Event, Mark, Marked, about_start, align_marked};
use super::parts::{Drawn, Whole, drawn};
use super::rails::{Crossing, crossings};
use super::rules::LoftRules;
use super::runs::runs_on;
use super::stack::{A_DERIVATIVE, Meter};
use super::warp::points_of;
use crate::sweep::rail::Rail;

/// The smallest arc a circle is split into (radians), and the least step between breaks.
pub(super) const MIN_SWEEP: f64 = 1e-9;
/// A piece no longer (mm) than this on a given segment does not lie on it: twice what a whole arc's
/// length can be off that of the arcs it was drawn in, each within the resolution of it.
pub(super) const END_SLACK: f64 = 2.0 * TAU * MIN_EDGE;
/// Two lone vertices whose shares of the gap between two pairs are closer than this pair.
const SAME_SHARE: f64 = 1e-9;
/// Two points of a loop whose distances to another are this close, as a share of its length, are
/// as near (the pin's, of its extent).
const SAME_NEAREST: f64 = 1e-9;
/// A loop started this near one of its vertices (mm along it) starts there (the pin's).
pub(super) const MIN_EDGE: f64 = 1e-5;
/// A cut this close to a segment's end (as a share of its length) is a defect of the match.
const END_SHARE: f64 = 1e-12;

/// One section of a loft: a closed loop of segments in the `x, y` plane of `frame`.
///
/// The segments run end to start round the loop, within the document's resolution, or the
/// loop is one [`Segment::Circle`]. Either winding is taken.
#[derive(Debug, Clone, PartialEq)]
pub struct Section {
    /// The section's plane and its coordinates.
    pub frame: Frame,
    /// The loop, in `frame`'s `x, y` coordinates.
    pub segments: Vec<Segment>,
    /// Which segments go on the curve before them, where the caller knows the curves that were
    /// drawn ([`Section::with_joins`]).
    pub joins: Option<Vec<bool>>,
}

impl Section {
    /// The section of `segments` in `frame`'s plane.
    #[must_use]
    pub const fn new(frame: Frame, segments: Vec<Segment>) -> Self {
        Self {
            frame,
            segments,
            joins: None,
        }
    }

    /// The section with its segments known by the curves they were drawn as: `joins[i]` where
    /// segment `i` goes on the curve of segment `i - 1` (a closed section's first on the last's),
    /// as the spans of one fitted spline do. A missing entry is `false`.
    ///
    /// The segments of one curve make one wall as smooth as the curve is, up to where another
    /// section has a corner, and the walls meet tangentially where the sections do
    /// ([`section_runs`](super::section_runs)). A section without them is taken as segments each
    /// drawn on its own, as with them all `false`: the loft is the same (PF5353).
    #[must_use]
    pub fn with_joins(self, joins: Vec<bool>) -> Self {
        Self {
            joins: Some(joins),
            ..self
        }
    }

    /// The section without its segments that are one point within `res` ([`is_point`]), as every
    /// loft reads it (issue 1477): such a segment has no vertex of its own, two within the
    /// resolution of each other being one, and the piece before it runs over it. The next kept
    /// segment goes on the curve before only where both it and the dropped one did (a corner where
    /// either is, the pin's `hard`). The segments either side must then meet within the resolution
    /// themselves. A section of points only is kept as it is, for the match to refuse.
    ///
    /// Each segment costs one unit, and a curve whose ends are one place ten more, for its control points.
    ///
    /// # Errors
    ///
    /// [`LoftError::Exhausted`] and [`LoftError::Stopped`].
    pub(super) fn without_points(
        &self,
        res: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Kept<'_>, LoftError> {
        let points = (self.segments.iter())
            .map(|s| is_point(s, res, budget, stop))
            .collect::<Result<Vec<bool>, _>>()?;
        if !points.contains(&true) || !points.contains(&false) {
            return Ok(Kept {
                section: Cow::Borrowed(self),
                from: (0..self.segments.len()).collect(),
                points: points.first() == Some(&true),
            });
        }
        let n = self.segments.len();
        let mut segments = Vec::with_capacity(n);
        let mut joins = Vec::with_capacity(n);
        let mut from = Vec::with_capacity(n);
        // a dropped segment's join carries to the next kept one; the first one's, round a closed
        // section, from the last ones dropped
        let trailing = points.iter().rev().take_while(|&&p| p).count();
        let mut carried = (n - trailing..n).all(|i| self.joined(i));
        for (i, (s, point)) in self.segments.iter().zip(points).enumerate() {
            if point {
                carried &= self.joined(i);
                continue;
            }
            segments.push(*s);
            joins.push(self.joined(i) && carried);
            from.push(i);
            carried = true;
        }
        Ok(Kept {
            section: Cow::Owned(Self {
                frame: self.frame,
                segments,
                joins: self.joins.as_ref().map(|_| joins),
            }),
            from,
            points: false,
        })
    }

    /// Whether segment `i` goes on the curve of the one before it.
    pub(super) fn joined(&self, i: usize) -> bool {
        let joins = self.joins.as_ref();
        joins.and_then(|j| j.get(i)).copied().unwrap_or(false)
    }
}

/// A section as a loft reads it, without its points ([`Section::without_points`]).
pub(super) struct Kept<'a> {
    pub(super) section: Cow<'a, Section>,
    /// The segment as given that each of its segments is, or starts on.
    from: Vec<usize>,
    /// Every segment of it is a point.
    points: bool,
}

impl Kept<'_> {
    /// Refuses a section of points only, each of no length to loft.
    pub(super) fn some_length(&self, section: usize) -> Result<(), LoftError> {
        if self.points {
            let segment = 0;
            return Err(LoftError::Refused(LoftRefusal::Degenerate {
                section,
                segment,
            }));
        }
        Ok(())
    }

    /// The segment as given that segment `i` is.
    pub(super) fn given(&self, i: usize) -> usize {
        self.from.get(i).copied().unwrap_or(i)
    }

    /// `e` of the section, its segment the one as given.
    pub(super) fn named(&self, mut e: LoftError) -> LoftError {
        if let LoftError::Segment { segment, .. }
        | LoftError::Refused(
            LoftRefusal::Open { segment, .. }
            | LoftRefusal::Degenerate { segment, .. }
            | LoftRefusal::FreeForm { segment, .. }
            | LoftRefusal::Gap { curve: segment, .. },
        ) = &mut e
        {
            *segment = self.given(*segment);
        }
        e
    }

    /// The place `p`, on a segment as given, on the segments kept: a segment left out is the point
    /// the one after it starts at, or behind the last of an open section the one before ends at.
    pub(super) fn place(&self, p: SectionPoint, closed: bool) -> SectionPoint {
        // Which are kept before it. (One past the last given stays one past the last.)
        let before = self.from.partition_point(|&i| i < p.segment);
        if self.from.get(before) == Some(&p.segment) {
            return SectionPoint {
                segment: before,
                ..p
            };
        }
        let last = self.from.len().saturating_sub(1);
        let (segment, fraction) = match (before > last, closed) {
            (false, _) => (before, 0.0),
            (true, true) => (0, 0.0),
            (true, false) => (last, 1.0),
        };
        SectionPoint { segment, fraction }
    }
}

/// The `connectors` on the sections `kept`, each place of theirs on a segment as given. One off
/// its section stays off it, for the match to refuse.
pub(super) fn connectors_on(
    connectors: &[Vec<SectionPoint>],
    given: &[Section],
    kept: &[Kept<'_>],
    closed: bool,
) -> Vec<Vec<SectionPoint>> {
    let place = |(k, p): (usize, &SectionPoint)| match (given.get(k), kept.get(k)) {
        (Some(s), Some(kept)) if p.segment < s.segments.len() => {
            if (0.0..=1.0).contains(&p.fraction) {
                kept.place(*p, closed)
            } else {
                *p
            }
        }
        // past the last given, and so past the last kept
        _ => *p,
    };
    let one = |c: &Vec<SectionPoint>| c.iter().enumerate().map(place).collect();
    connectors.iter().map(one).collect()
}

/// Whether the segment is one point, thinner than `res`: the control points of its curve are shown to
/// lie nearer its start than that, as a curve in space is read ([`Chain`](super::sheet::Chain)). An arc of no turn or no
/// radius and an ellipse's arc of no turn are none, for the match to refuse: from a point to
/// itself, each may be meant to go right round.
fn is_point(s: &Segment, res: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, LoftError> {
    spend(budget, stop, 1)?;
    let ends = [s.start(), s.end()].map(|p| Point3::new(p.x, p.y, 0.0));
    if matches!(s, Segment::Circle { .. }) || !thin_point(&ends, res) {
        return Ok(false);
    }
    if matches!(s, Segment::Line { .. }) {
        return Ok(true);
    }
    // No segment has more control points than a Bezier of the highest degree, 10.
    spend(budget, stop, 10)?;
    let (frame, x, y) = (Frame::WORLD, *Frame::WORLD.x(), *Frame::WORLD.y());
    let Ok(pieces) = pieces_in(0, &frame, core::slice::from_ref(s), x, y) else {
        return Ok(false);
    };
    let placed = Placed {
        origin: frame.origin(),
        a: x,
        s: y,
        n: *frame.z(),
        pieces,
    };
    Ok(nurbs::open(&placed).is_ok_and(|c| thin_point(&points_of(&c), res)))
}

/// A piece of a matched section in its carried coordinates: a line, a circular arc or a
/// free-form segment, its ends kept as given so that pieces meet exactly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Piece {
    /// From `a` to `b`.
    Line { a: Point2, b: Point2 },
    /// About `c` of radius `r`, from the angle `from` through `sweep` (counter-clockwise when
    /// positive), from `a` to `b`.
    Arc {
        c: Point2,
        r: f64,
        from: f64,
        sweep: f64,
        a: Point2,
        b: Point2,
    },
    /// The conic arc or Bézier `f`, from `a` to `b`, of length `len`.
    Free {
        f: Free,
        a: Point2,
        b: Point2,
        len: f64,
    },
}

impl Piece {
    /// The free-form segment `f` from `a` to `b`.
    pub(super) fn free(f: Free, a: Point2, b: Point2) -> Self {
        Self::Free {
            f,
            a,
            b,
            len: f.length(),
        }
    }

    pub(super) const fn start(&self) -> Point2 {
        match *self {
            Self::Line { a, .. } | Self::Arc { a, .. } | Self::Free { a, .. } => a,
        }
    }

    pub(super) const fn end(&self) -> Point2 {
        match *self {
            Self::Line { b, .. } | Self::Arc { b, .. } | Self::Free { b, .. } => b,
        }
    }

    /// The point at the share `t` of the length.
    pub(super) fn point(&self, t: f64) -> Point2 {
        match *self {
            Self::Line { a, b } => a + (b - a) * t,
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => {
                if t == 0.0 {
                    a
                } else if t == 1.0 {
                    b
                } else {
                    on_circle(c, r, from + sweep * t)
                }
            }
            Self::Free { f, a, b, len } => {
                if t == 0.0 {
                    a
                } else if t == 1.0 {
                    b
                } else {
                    f.point(f.param_at(t, len))
                }
            }
        }
    }

    pub(super) fn length(&self) -> f64 {
        match *self {
            Self::Line { a, b } => (b - a).length(),
            Self::Arc { r, sweep, .. } => r * sweep.abs(),
            Self::Free { len, .. } => len,
        }
    }

    /// The share of the length before the fraction `t` of the parameter.
    pub(super) fn share_at(&self, t: f64) -> f64 {
        match self {
            Self::Free { f, len, .. } if t < 1.0 => f.length_to(t) / len,
            _ => t,
        }
    }

    /// The fraction of the parameter at the share `t` of the length.
    pub(super) fn fraction_at(&self, t: f64) -> f64 {
        match self {
            Self::Free { f, len, .. } => f.param_at(t, *len),
            _ => t,
        }
    }

    /// A tangent at an end, along the piece.
    fn tangent(&self, at: End) -> Vec2 {
        match *self {
            Self::Line { a, b } => b - a,
            Self::Arc { c, sweep, a, b, .. } => {
                let r = if at == End::Start { a - c } else { b - c };
                Vec2::new(-r.y, r.x) * sweep.signum()
            }
            Self::Free { ref f, .. } => f.tangent(if at == End::Start { 0.0 } else { 1.0 }),
        }
    }

    /// Whether `next` goes on from this piece without a corner.
    fn runs_on(&self, next: &Self) -> bool {
        let flat = |v: Vec2| Vec3::new(v.x, v.y, 0.0);
        runs_on(flat(self.tangent(End::End)), flat(next.tangent(End::Start)))
    }

    pub(super) fn reversed(&self) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: b, b: a },
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => Self::Arc {
                c,
                r,
                from: from + sweep,
                sweep: -sweep,
                a: b,
                b: a,
            },
            Self::Free { f, a, b, len } => Self::Free {
                f: f.reversed(),
                a: b,
                b: a,
                len,
            },
        }
    }

    /// The piece moved by `d`.
    pub(super) fn shifted(&self, d: Vec2) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: a + d, b: b + d },
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => Self::Arc {
                c: c + d,
                r,
                from,
                sweep,
                a: a + d,
                b: b + d,
            },
            Self::Free { f, a, b, len } => Self::Free {
                f: f.mapped(|p| p + d, |v| v),
                a: a + d,
                b: b + d,
                len,
            },
        }
    }

    /// The piece cut at the share `t` of its length.
    pub(super) fn split(&self, t: f64) -> (Self, Self) {
        match *self {
            Self::Line { a, b } => {
                let m = self.point(t);
                (Self::Line { a, b: m }, Self::Line { a: m, b })
            }
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => {
                let m = self.point(t);
                (
                    Self::Arc {
                        c,
                        r,
                        from,
                        sweep: sweep * t,
                        a,
                        b: m,
                    },
                    Self::Arc {
                        c,
                        r,
                        from: from + sweep * t,
                        sweep: sweep * (1.0 - t),
                        a: m,
                        b,
                    },
                )
            }
            Self::Free { f, a, b, len } => {
                // Cut at the parameter of that length; the part before is `t` of it.
                let (head, tail) = f.split(f.param_at(t, len));
                let m = head.point(1.0);
                let first = t * len;
                (
                    Self::Free {
                        f: head,
                        a,
                        b: m,
                        len: first,
                    },
                    Self::Free {
                        f: tail,
                        a: m,
                        b,
                        len: len - first,
                    },
                )
            }
        }
    }

    /// The segment MK9's pairing reads; `None` only for a free-form piece whose segment is
    /// refused ([`Free::segment`]).
    pub(super) fn segment(&self) -> Option<Segment> {
        Some(match *self {
            Self::Line { a, b } => Segment::line(a, b),
            Self::Arc {
                c, sweep, a, b, r, ..
            } => {
                let sense = if sweep < 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                if sweep.abs() >= TAU - MIN_SWEEP {
                    Segment::circle(c, r, sense)
                } else {
                    Segment::arc(c, a, b, sense)
                }
            }
            Self::Free { f, a, b, .. } => return f.segment(a, b),
        })
    }

    /// Green's terms: twice the signed area, and twice the moments `∬ x` and `∬ y` swept
    /// between the piece and the origin.
    fn green(&self) -> (f64, f64, f64) {
        match *self {
            Self::Line { a, b } => {
                let (dx, dy) = (b.x - a.x, b.y - a.y);
                let area = a.x * b.y - b.x * a.y;
                let mx = dy * (a.x * a.x + a.x * dx + dx * dx / 3.0);
                let my = -dx * (a.y * a.y + a.y * dy + dy * dy / 3.0);
                (area, mx, my)
            }
            Self::Arc {
                c, r, from, sweep, ..
            } => {
                let (t0, t1) = (from, from + sweep);
                let (s0, c0) = fmath::sin_cos(t0);
                let (s1, c1) = fmath::sin_cos(t1);
                let (ds, dc) = (s1 - s0, c1 - c0);
                // ∮ x dy - y dx.
                let area = c.x * r * ds - c.y * r * dc + r * r * sweep;
                // ∮ x² dy = r ∫ (cx² cos + 2 cx r cos² + r² cos³).
                let cos2 = sweep / 2.0 + (fmath::sin(2.0 * t1) - fmath::sin(2.0 * t0)) / 4.0;
                let sin2 = sweep / 2.0 - (fmath::sin(2.0 * t1) - fmath::sin(2.0 * t0)) / 4.0;
                let cos3 = ds - (s1 * s1 * s1 - s0 * s0 * s0) / 3.0;
                let sin3 = -dc + (c1 * c1 * c1 - c0 * c0 * c0) / 3.0;
                let mx = r * (c.x * c.x * ds + 2.0 * c.x * r * cos2 + r * r * cos3);
                // -∮ y² dx = r ∫ (cy² sin + 2 cy r sin² + r² sin³).
                let my = r * (-c.y * c.y * dc + 2.0 * c.y * r * sin2 + r * r * sin3);
                (area, mx, my)
            }
            Self::Free { f, .. } => f.green(),
        }
    }
}

fn on_circle(c: Point2, r: f64, angle: f64) -> Point2 {
    let (s, co) = fmath::sin_cos(angle);
    Point2::new(c.x + r * co, c.y + r * s)
}

/// The signed area of a loop and its centroid (by area; the mean of its starts with none),
/// summed about its first point when it lies far from the origin for its size ([`about_start`],
/// the pin's `signed_area` and `centroid`, #30288).
pub(super) fn area_centroid(pieces: &[Piece]) -> (f64, Point2) {
    let length: f64 = pieces.iter().map(Piece::length).sum();
    let o = about_start(
        pieces.first().map_or(Vec2::ZERO, |p| p.start().to_vec()),
        length,
    );
    let green = |p: &Piece| {
        if o == Vec2::ZERO {
            p.green()
        } else {
            p.shifted(-o).green()
        }
    };
    let (a2, mx, my) = pieces
        .iter()
        .map(green)
        .fold((0.0, 0.0, 0.0), |s, g| (s.0 + g.0, s.1 + g.1, s.2 + g.2));
    let area = a2 / 2.0;
    // `mx` and `my` are twice the moments, as `a2` is twice the area.
    let c = Point2::new(mx / a2, my / a2);
    if area != 0.0 && c.x.is_finite() && c.y.is_finite() {
        return (area, c + o);
    }
    let n = pieces.len().max(1) as f64;
    let (sx, sy) = pieces.iter().fold((0.0, 0.0), |s, p| {
        let q = p.start() - o;
        (s.0 + q.x, s.1 + q.y)
    });
    (area, Point2::new(sx / n, sy / n) + o)
}

/// A section placed: its plane's origin, the carried axes `a`, `s = n × a` and the shared
/// normal `n`, and its loop in `(a, s)` coordinates about the origin.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Placed {
    pub(super) origin: Point3,
    pub(super) a: Vec3,
    pub(super) s: Vec3,
    pub(super) n: Vec3,
    pub(super) pieces: Vec<Piece>,
}

impl Placed {
    pub(super) fn world(&self, p: Point2) -> Point3 {
        self.origin + self.a * p.x + self.s * p.y
    }

    /// The point `p` of space in the section's coordinates.
    pub(super) fn local(&self, p: Point3) -> Point2 {
        let d = p - self.origin;
        Point2::new(d.dot(self.a), d.dot(self.s))
    }

    /// The loop's centroid in space.
    pub(super) fn centre(&self) -> Point3 {
        self.world(area_centroid(&self.pieces).1)
    }
}

/// The loop of `segments` (in the plane of `frame`) as pieces in the coordinates of the
/// orthonormal axes `a`, `s` of that plane.
/// Section `k`'s middle in space, the centroid of the area its loop bounds, refused for an
/// origin not finite or a loop not closed within `res`.
pub(super) fn middle(k: usize, s: &Section, res: f64) -> Result<Point3, LoftError> {
    if !s.frame.origin().is_finite() {
        return Err(LoftError::Refused(LoftRefusal::NotFinite { section: k }));
    }
    closed(k, &s.segments, res)?;
    let own = pieces_in(k, &s.frame, &s.segments, *s.frame.x(), *s.frame.y())?;
    let (_, c) = area_centroid(&own);
    Ok(s.frame.origin() + *s.frame.x() * c.x + *s.frame.y() * c.y)
}

pub(super) fn pieces_in(
    section: usize,
    frame: &Frame,
    segments: &[Segment],
    a: Vec3,
    s: Vec3,
) -> Result<Vec<Piece>, LoftError> {
    let (x, y) = (*frame.x(), *frame.y());
    let m = [[x.dot(a), y.dot(a)], [x.dot(s), y.dot(s)]];
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    let map = |p: Point2| Point2::new(m[0][0] * p.x + m[0][1] * p.y, m[1][0] * p.x + m[1][1] * p.y);
    let turn = |v: Vec2| Vec2::new(m[0][0] * v.x + m[0][1] * v.y, m[1][0] * v.x + m[1][1] * v.y);
    let not_finite = || LoftError::Refused(LoftRefusal::NotFinite { section });
    let mut out = Vec::with_capacity(segments.len());
    for (k, seg) in segments.iter().enumerate() {
        let degenerate = || {
            LoftError::Refused(LoftRefusal::Degenerate {
                section,
                segment: k,
            })
        };
        let piece = match *seg {
            Segment::Line { start, end } => Piece::Line {
                a: map(start),
                b: map(end),
            },
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let r = u.length();
                let (t0, t1) = (fmath::atan2(u.y, u.x), fmath::atan2(v.y, v.x));
                let turn = if sense == Sense::Forward {
                    (t1 - t0).rem_euclid(TAU)
                } else {
                    (t0 - t1).rem_euclid(TAU)
                };
                if !(turn > MIN_SWEEP && r > 0.0) {
                    // From one point to another, an arc that hardly turns is its chord to
                    // rounding.
                    if turn <= MIN_SWEEP && r > 0.0 && start != end {
                        out.push(Piece::Line {
                            a: map(start),
                            b: map(end),
                        });
                        continue;
                    }
                    return Err(degenerate());
                }
                let c = map(centre);
                let a0 = map(start);
                let d = a0 - c;
                Piece::Arc {
                    c,
                    r,
                    from: fmath::atan2(d.y, d.x),
                    sweep: turn * sense.sign() * det.signum(),
                    a: a0,
                    b: map(end),
                }
            }
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            } => {
                if radius.is_nan() || radius <= 0.0 {
                    return Err(degenerate());
                }
                let c = map(centre);
                let seam = map(seg.start());
                let d = seam - c;
                Piece::Arc {
                    c,
                    r: radius,
                    from: fmath::atan2(d.y, d.x),
                    sweep: TAU * sense.sign() * det.signum(),
                    a: seam,
                    b: seam,
                }
            }
            Segment::Ellipse { .. }
            | Segment::Conic { .. }
            | Segment::Cubic { .. }
            | Segment::Bezier(_) => {
                let (start, end) = (seg.start(), seg.end());
                let ellipse_whole = matches!(seg, Segment::Ellipse { .. }) && start == end;
                let f = Free::of(seg).ok_or_else(degenerate)?.mapped(map, turn);
                let piece = Piece::free(f, map(start), map(end));
                let len = piece.length();
                if ellipse_whole || len.is_nan() || len < 0.0 {
                    return Err(degenerate());
                }
                if len == 0.0 {
                    let a = map(start);
                    Piece::Line { a, b: a }
                } else {
                    piece
                }
            }
            _ => {
                return Err(LoftError::Segment {
                    section,
                    segment: k,
                    kind: seg.kind(),
                });
            }
        };
        let (p, q) = (piece.start(), piece.end());
        if ![p.x, p.y, q.x, q.y].iter().all(|c| c.is_finite()) {
            return Err(not_finite());
        }
        out.push(piece);
    }
    Ok(out)
}

/// Checks that `segments` close round within `res` and are finite.
pub(super) fn closed(section: usize, segments: &[Segment], res: f64) -> Result<(), LoftError> {
    let open = |segment| LoftError::Refused(LoftRefusal::Open { section, segment });
    if segments.is_empty() {
        return Err(open(0));
    }
    let circles = segments
        .iter()
        .filter(|s| matches!(s, Segment::Circle { .. }))
        .count();
    if circles > 0 {
        return if segments.len() == 1 {
            Ok(())
        } else {
            Err(open(0))
        };
    }
    for (k, s) in segments.iter().enumerate() {
        let next = segments
            .get(k + 1)
            .or_else(|| segments.first())
            .ok_or_else(|| open(k))?;
        let gap = s.end().distance(next.start());
        if !gap.is_finite() {
            return Err(LoftError::Refused(LoftRefusal::NotFinite { section }));
        }
        if gap > res {
            return Err(open(k));
        }
    }
    Ok(())
}

/// The pin's `faces_back`: whether the two normals point to opposite sides of the step.
pub(super) fn faces_back(
    before_normal: Vec3,
    before_middle: Point3,
    normal: Vec3,
    middle: Point3,
) -> bool {
    let step = middle - before_middle;
    let (a, b) = (before_normal.dot(step), normal.dot(step));
    (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)
}

/// `axis` (square to the unit normal `from`) carried onto the plane of the unit normal `to`
/// by the least rotation taking `from` onto `to`, then projected onto it.
pub(super) fn carried(axis: Vec3, from: Vec3, to: Vec3) -> Vec3 {
    let k = from.cross(to);
    let (sin, cos) = (k.length(), from.dot(to));
    let turned = match k.normalized() {
        Some(k) if sin > 1e-12 => {
            let k = *k;
            axis * cos + k.cross(axis) * sin + k * (k.dot(axis) * (1.0 - cos))
        }
        _ => axis,
    };
    let projected = turned - to * to.dot(turned);
    projected
        .normalized()
        .map_or_else(|| to.any_perp().as_vec(), |u| *u)
}

/// Whether a section is one full circle.
fn is_circle(segments: &[Segment]) -> bool {
    matches!(segments, [Segment::Circle { .. }])
}

/// Which way a loft's first normal points.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(super) enum Way {
    /// Toward the second section's centre.
    #[default]
    Step,
    /// Away from it: a loft whose first step runs against the rest of it, its first section at the
    /// bottom of a hollow in its end, encloses its volume this way round.
    Back,
}

/// What a loft's sections are held to besides each other.
#[derive(Clone, Copy)]
#[allow(clippy::struct_excessive_bools)] // each asked for alone
pub(super) struct Holds<'a> {
    /// A point the loft runs on to after the last section (a collapsed section, task `CO32b`).
    pub(super) apex: Option<Point3>,
    /// The connectors, each a point on every section.
    pub(super) connectors: &'a [Vec<SectionPoint>],
    /// The sections the walls turn a corner at (`Loft::with_corners`).
    pub(super) corners: &'a [usize],
    /// How each section moves on (`Loft::with_motions`); empty where that is not given.
    pub(super) motions: &'a [super::build::Motion],
    /// The rails the loft runs along.
    pub(super) rails: &'a [Rail],
    /// Whether the rails leave the sections as they would be matched without any: a smooth section
    /// begins, and a circle is split, where it is then, not where the rails meet it.
    pub(super) unguided: bool,
    /// How far from a section a rail meeting its plane more than once may meet it
    /// ([`Reach::within`](super::rails::Reach)): the loft's tolerance; below the resolution
    /// (as by default), the resolution.
    pub(super) within: f64,
    /// Which way the first normal points.
    pub(super) way: Way,
    /// Every piece its own wall, the sections' runs not joined
    /// ([`loft_piecewise`](super::loft_piecewise)'s correspondence).
    pub(super) piecewise: bool,
    /// No caps: the walls alone ([`loft_uncapped`](super::loft_uncapped)).
    pub(super) uncapped: bool,
    /// Whether a wall seen to run through itself is made again (`super::stack`).
    pub(super) again: bool,
    /// The rules it is made by.
    pub(super) rules: LoftRules,
}

impl Holds<'_> {
    /// Held to nothing else, made by `rules`.
    pub(super) fn by(rules: LoftRules) -> Self {
        Self {
            apex: None,
            connectors: &[],
            corners: &[],
            motions: &[],
            rails: &[],
            unguided: false,
            within: 0.0,
            way: Way::default(),
            piecewise: false,
            uncapped: false,
            again: false,
            rules,
        }
    }
}

/// A loft's sections matched.
pub(super) struct Matched {
    /// The sections, piece `j` of each between the same walls.
    pub(super) placed: Vec<Placed>,
    /// Which pieces go on the run before them, where a section says which of its segments are one
    /// curve. `None`: every piece bounds a wall of its own.
    pub(super) joins: Option<Vec<bool>>,
    /// The connector through the start of each piece. Empty without connectors.
    pub(super) connectors: Vec<Option<usize>>,
    /// Where each rail crosses each section's plane.
    pub(super) crossings: Vec<Vec<Crossing>>,
    /// What the match owes: [`Owed::PinRetry`] for a retry it took (where the rails could not
    /// turn the sections and they were matched without them, or a smooth section's nearest start
    /// folded, `folds`), and [`Owed::WallsFold`] where it sampled the walls for folds. The
    /// caller owes each on its operation (`Scratch::owe`).
    pub(super) owed: Vec<Owed>,
    /// The sections two of whose segments may cross ([`WarningKind::SectionMayCross`]) or were not
    /// told apart ([`WarningKind::SectionNotChecked`]).
    pub(super) warnings: Vec<Warning>,
    /// The sections on the whole curves they run along, where one was drawn in parts
    /// ([`LoftRules::whole_curves`]).
    pub(super) drawn: Option<Vec<Drawn>>,
}

impl Matched {
    /// Whether a wall starts at piece `j`.
    pub(super) fn wall(&self, j: usize) -> bool {
        let joins = self.joins.as_ref();
        !joins.and_then(|joins| joins.get(j)).is_some_and(|&j| j)
    }

    /// The connector at the start of each piece, if each runs through a start of a wall: its point
    /// on every section ([`spots`], by section) within [`MIN_EDGE`] of the section's there. One
    /// that is another (`same`) has no name.
    fn through(&self, spots: &[Vec<Spot>], same: &[Option<usize>]) -> Option<Vec<Option<usize>>> {
        let count = self.placed.first()?.pieces.len();
        let mut out = vec![None; count];
        for c in (0..same.len()).filter(|&c| same.get(c).is_some_and(Option::is_none)) {
            let at = |j: usize| {
                let meets = |(p, on): (&Placed, &Vec<Spot>)| {
                    let (piece, spot) = (p.pieces.get(j)?, on.get(c)?);
                    Some(piece.start().distance(spot.point) < MIN_EDGE)
                };
                let mut sections = self.placed.iter().zip(spots);
                self.wall(j) && sections.all(|s| meets(s) == Some(true))
            };
            let j = (0..count).find(|&j| at(j))?;
            out.get_mut(j)?.get_or_insert(c);
        }
        Some(out)
    }
}

/// The sections matched one to one (the [module](self)'s rules), each with the same number of
/// pieces, piece `j` of each bounding wall `j`, or with runs the wall of its run. With one section
/// and an apex, the first normal is turned toward the apex; `to.way` turns it round.
pub(super) fn matched(
    sections: &[Section],
    to: Holds<'_>,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Matched, LoftError> {
    if sections.len() + usize::from(to.apex.is_some()) < 2 {
        return Err(LoftError::Refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        }));
    }
    // PF1368: a segment that is one point (a corner drawn twice) is left out of the match, as the
    // pin's `Traced::without_points`; [`sources`] names it under the wall before it.
    let mut kept = Vec::with_capacity(sections.len());
    for (k, s) in sections.iter().enumerate() {
        let one = s.without_points(res, budget, stop)?;
        if one.points || one.from.len() < s.segments.len() {
            closed(k, &s.segments, res)?;
            one.some_length(k)?;
        }
        kept.push(one);
    }
    let mut connectors = connectors_on(to.connectors, sections, &kept, true);
    // (a wall for each piece as given is what `piecewise` asks for)
    let whole_curves = to.rules.whole_curves && !to.piecewise;
    let mut meter = Meter::new(budget, stop);
    // each segment read, and each place of a connector looked for among them
    let each = A_DERIVATIVE + connectors.len();
    let whole = (kept.iter())
        .map(|k| k.read_by(whole_curves, res, &mut || meter.step(each)))
        .collect::<Result<Vec<Whole<'_>>, _>>()?;
    meter.settle()?;
    for c in &mut connectors {
        for (p, whole) in c.iter_mut().zip(&whole) {
            *p = whole.place(*p);
        }
    }
    let read: Vec<&Section> = whole.iter().map(|w| w.section.as_ref()).collect();
    let sections = read.as_slice();
    let (mut loops, turned) =
        Loops::new(sections, to.apex, to.way, res).map_err(|e| named_as_given(&kept, &whole, e))?;
    let warnings = not_crossed(&kept, res, budget, stop)?;
    loops.piecewise = to.piecewise;
    let crossings = crossings(&loops.placed, to.rails, res, res.max(to.within), to.apex)?;
    // One or two rails turn the smooth sections and circles of the loft.
    let guides: Vec<Vec<Point2>> = if !to.unguided && (1..=2).contains(&to.rails.len()) {
        let on = loops.placed.iter().enumerate();
        on.map(|(k, p)| {
            let hits = crossings.iter().filter_map(|r| r.get(k));
            hits.map(|c| p.local(c.hit)).collect()
        })
        .collect()
    } else {
        Vec::new()
    };
    let mut retried = Vec::new();
    let made = if to.connectors.is_empty() {
        if guides.is_empty() {
            loops.matched(&[], budget, stop)
        } else {
            // Rails only turn the sections: where they cannot, the loft is as without them.
            match loops.clone().matched(&guides, budget, stop) {
                Err(LoftError::Refused(_)) => {
                    // Owed::PinRetry (RD67, removal PF1669): the pin's own retry ("Rails only
                    // turn the pairing"): the match refused with the rails is run again without
                    // them.
                    retried.push(Owed::PinRetry);
                    loops.matched(&[], budget, stop)
                }
                made => made,
            }
        }
    } else {
        loops.connected(&connectors, &turned, &guides, budget, stop)
    }?;
    let Matched {
        placed,
        joins,
        connectors,
        mut owed,
        ..
    } = made;
    // Two sections in parallel planes are skinned as matched, by ruled walls: walls that would
    // fold through themselves are refused, not built (`folds`, the pin's match_runs). Rails and
    // an apex make walls of their own.
    if let ([a, b], true, None) = (&placed[..], to.rails.is_empty(), to.apex)
        && folds::parallel(a, b)
    {
        // Sampled: Owed::WallsFold (the pin's folds::walls_fold).
        // perf: the written curves are built once more here and sampled 32 times a piece: two
        // parallel squares +0.21M instructions (+22%), two fitted eggs +8.5M (+19%).
        owed.push(Owed::WallsFold);
        let found = folds::walls_fold(&placed, joins.as_deref(), res, budget, stop)?;
        if let Some(folds::Fold { place, by, .. }) = found {
            return Err(LoftError::Refused(LoftRefusal::WallsFold {
                section: 0,
                place,
                by,
            }));
        }
    }
    for o in retried {
        if !owed.contains(&o) {
            owed.push(o);
        }
    }
    Ok(Matched {
        placed,
        joins,
        connectors,
        crossings,
        owed,
        warnings,
        drawn: drawn(whole),
    })
}

/// `e` of the sections `kept`, its segment the one as given.
fn named_as_given(kept: &[Kept<'_>], whole: &[Whole<'_>], mut e: LoftError) -> LoftError {
    let (LoftError::Segment {
        section, segment, ..
    }
    | LoftError::Refused(
        LoftRefusal::Open { section, segment } | LoftRefusal::Degenerate { section, segment },
    )) = &mut e
    else {
        return e;
    };
    let (Some(k), Some(w)) = (kept.get(*section), whole.get(*section)) else {
        return e;
    };
    let (first, last) = (w.kept(*segment), w.last_kept(*segment));
    if let LoftError::Refused(LoftRefusal::Open { segment, .. }) = &mut e {
        // open past its end
        *segment = last;
    } else if let LoftError::Segment { segment, .. }
    | LoftError::Refused(LoftRefusal::Degenerate { segment, .. }) = &mut e
    {
        *segment = first;
    }
    k.named(e)
}

/// Refuses a section with two segments proved to cross, as drawn and as the skin closes it
/// ([`loop_crossing`](scx_planar::loop_crossing)): it bounds no one region. The warnings are of the
/// sections where two may cross, or whose search did not finish. All name the segments as given, whose
/// points `kept` leaves out.
// perf: the box pairs of each section, one contact for each pair of neighbours and the certified
// crossings of two that turn enough to meet again beside their corner, which no loft paid before.
fn not_crossed(
    kept: &[Kept<'_>],
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Warning>, LoftError> {
    let Some(res) = Resolution::new(Length::from_mm(res)) else {
        return Err(LoftError::Defect(LoftDefect::Matching));
    };
    let mut warnings = Vec::new();
    let mut warn = |kind| {
        warnings.push(Warning {
            entity: Entity::Region(RegionId::OUTSIDE),
            kind,
        });
    };
    for (section, k) in kept.iter().enumerate() {
        match scx_planar::loop_crossing(&k.section.segments, res, budget, stop) {
            // A cusp or a touch is a profile, and builds.
            Ok(LoopCrossing::NoneFound) => {}
            Ok(LoopCrossing::Undecided { segments }) => {
                let segments = segments.map(|i| k.given(i));
                warn(WarningKind::SectionNotChecked { section, segments });
            }
            // A crossing the numbers do not settle builds as one: nothing says it is simple.
            Ok(LoopCrossing::Unresolved { segments, .. }) => {
                let segments = segments.map(|i| k.given(i));
                warn(WarningKind::SectionMayCross { section, segments });
            }
            Ok(LoopCrossing::Crosses { segments, .. }) => {
                let segments = segments.map(|i| k.given(i));
                return Err(LoftRefusal::SectionCrosses { section, segments }.into());
            }
            Err(CrossError::Exhausted(e)) => return Err(LoftError::Exhausted(e)),
            Err(CrossError::Stopped(e)) => return Err(LoftError::Stopped(e)),
            Err(_) => return Err(LoftError::Defect(LoftDefect::Matching)),
        }
    }
    Ok(warnings)
}

/// The sections as they are matched.
#[derive(Clone)]
struct Loops {
    /// Each in the carried frame, wound alike.
    placed: Vec<Placed>,
    /// What each section's vertices are.
    marks: Vec<Vec<Mark>>,
    /// Which sections are full circles.
    circle: Vec<bool>,
    /// Where the first section starts, if it is a full circle: the direction of its seam
    /// (PF1043) from its centre, in the carried frame.
    start: Option<Vec2>,
    /// Each connector's point on each section, by section, if they are to be matched.
    spots: Vec<Vec<Spot>>,
    /// The resolution (mm): pieces meet within it.
    res: f64,
    /// What the match owes ([`Matched::owed`]).
    owed: Vec<Owed>,
    /// Every piece its own wall ([`Holds::piecewise`]).
    piecewise: bool,
}

impl Loops {
    /// The start of the smooth section `p` (its length from its first vertex): `near`, unless
    /// it is paired with `there` (one smooth run in a parallel plane) and its walls fold from
    /// `near`, when [`folds::unfolded_start`] moves it. What it owes goes on `owed`; pieces
    /// meet within `res`.
    fn unfolded(
        owed: &mut Vec<Owed>,
        res: f64,
        there: Option<&Placed>,
        p: &Placed,
        near: f64,
    ) -> Result<f64, LoftError> {
        let Some(there) = there else {
            return Ok(near);
        };
        // Sampled: Owed::WallsFold (the pin's folds::unfolded_start).
        owed.push(Owed::WallsFold);
        let Some(unfolded) = folds::unfolded_start(there, p, near, res)? else {
            return Ok(near);
        };
        // Owed::PinRetry (RD79): the pin's own fallback (match_runs, folds::unfolded_start):
        // the nearest start's walls fold, so the start whose walls turn least is taken.
        owed.push(Owed::PinRetry);
        Ok(unfolded)
    }

    /// The `sections` placed, and which of them run against how they were drawn.
    fn new(
        sections: &[&Section],
        apex: Option<Point3>,
        way: Way,
        res: f64,
    ) -> Result<(Self, Vec<bool>), LoftError> {
        let mut middles = Vec::with_capacity(sections.len());
        for (k, s) in sections.iter().enumerate() {
            middles.push(middle(k, s, res)?);
        }
        let (Some(first), Some(&m0), Some(m1)) = (
            sections.first(),
            middles.first(),
            middles.get(1).copied().or(apex),
        ) else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        let z0 = *first.frame.z();
        let side = z0.dot(m1 - m0);
        if side.is_nan() || side.abs() <= res {
            return Err(LoftError::Refused(LoftRefusal::StepInPlane));
        }
        let as_drawn = (side > 0.0) == (way == Way::Step);
        let mut normal = if as_drawn { z0 } else { -z0 };
        // The carried frame is the first section's own, its y axis turned over with the normal.
        let start = match first.segments[..] {
            [Segment::Circle { seam, .. }] if as_drawn => Some(*seam),
            [Segment::Circle { seam, .. }] => Some(Vec2::new(seam.x, -seam.y)),
            _ => None,
        };
        let mut axis = *first.frame.x();
        let mut placed: Vec<Placed> = Vec::with_capacity(sections.len());
        let mut marks: Vec<Vec<Mark>> = Vec::with_capacity(sections.len());
        let mut turned = Vec::with_capacity(sections.len());
        for (k, s) in sections.iter().enumerate() {
            let pn = *s.frame.z();
            let n = if k == 0 {
                normal
            } else {
                let before = middles.get(k - 1).copied().unwrap_or(m0);
                let here = middles.get(k).copied().unwrap_or(m0);
                let n = if faces_back(normal, before, pn, here) {
                    -pn
                } else {
                    pn
                };
                axis = carried(axis, normal, n);
                n
            };
            normal = n;
            let side = n.cross(axis);
            let mut pieces = pieces_in(k, &s.frame, &s.segments, axis, side)?;
            let before = pieces.iter().cycle().skip(pieces.len().saturating_sub(1));
            let mut own: Vec<Mark> = pieces
                .iter()
                .zip(before)
                .enumerate()
                .map(|(i, (p, before))| {
                    if s.joined(i) && before.runs_on(p) {
                        Mark::Soft
                    } else {
                        Mark::Kept
                    }
                })
                .collect();
            let back = area_centroid(&pieces).0 < 0.0;
            if back {
                pieces = pieces.iter().rev().map(Piece::reversed).collect();
                // Vertex `j` is now where vertex `n - j` was.
                own.reverse();
                own.rotate_right(1);
            }
            turned.push(back);
            marks.push(own);
            placed.push(Placed {
                origin: s.frame.origin(),
                a: axis,
                s: side,
                n,
                pieces,
            });
        }
        let circle = sections.iter().map(|s| is_circle(&s.segments)).collect();
        let loops = Self {
            placed,
            marks,
            circle,
            start,
            spots: Vec::new(),
            res,
            owed: Vec::new(),
            piecewise: false,
        };
        Ok((loops, turned))
    }

    /// The sections matched with the `connectors`: as without them where each runs along an edge
    /// the loft then has, else with their points pinned.
    fn connected(
        mut self,
        connectors: &[Vec<SectionPoint>],
        turned: &[bool],
        guides: &[Vec<Point2>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Matched, LoftError> {
        let given = self.placed.iter().map(|p| p.pieces.as_slice());
        let spots = spots(connectors, given.zip(turned.iter().copied()))?;
        let total: Vec<f64> = self.placed.iter().map(|p| stations(&p.pieces).1).collect();
        let along = |c: usize| spots.iter().filter_map(|s| Some(s.get(c)?.along)).collect();
        let along: Vec<Vec<f64>> = (0..connectors.len()).map(along).collect();
        let same = one_or_two(&along, &total)?;
        let mut places: Vec<(Label, Vec<f64>)> = along
            .into_iter()
            .enumerate()
            .filter(|&(c, _)| same.get(c).is_some_and(Option::is_none))
            .map(|(c, along)| (Label::Connector(c), along))
            .collect();
        for rail in 0..guides.first().map_or(0, Vec::len) {
            let on = self.placed.iter().zip(guides).filter_map(|(p, g)| {
                let (before, _) = stations(&p.pieces);
                Some(nearest(&p.pieces, &before, *g.get(rail)?, 0.0))
            });
            places.push((Label::Rail(rail), on.collect()));
        }
        one_order(&places, &total)?;
        match self.clone().matched(guides, budget, stop) {
            Ok(plain) => {
                if let Some(connectors) = plain.through(&spots, &same) {
                    return Ok(Matched {
                        connectors,
                        ..plain
                    });
                }
            }
            Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => {
                return Err(e);
            }
            // It may be the connectors that make a match.
            Err(_) => {}
        }
        for (k, on) in spots.iter().enumerate() {
            if self.circle.get(k) == Some(&true) {
                continue;
            }
            if let Some((p, m)) = self.placed.get_mut(k).zip(self.marks.get_mut(k)) {
                let cut = pinned(&p.pieces, m, on, &same, true, k)?;
                (p.pieces, *m) = (cut.pieces, cut.marks);
            }
        }
        // A circle's are read where it is split, but the first of circles only follows none.
        if self.circle.iter().all(|&c| c)
            && let (Some(p), Some(m), Some(on)) = (
                self.placed.first_mut(),
                self.marks.first_mut(),
                spots.first(),
            )
            && let Some(&Piece::Arc { c, r, .. }) = p.pieces.first()
        {
            let live = same.iter().zip(on).zip(0..);
            let mut live: Vec<(&Spot, usize)> = live
                .filter(|((same, _), _)| same.is_none())
                .map(|((_, spot), c)| (spot, c))
                .collect();
            live.sort_by(|a, b| a.0.along.total_cmp(&b.0.along));
            let angle = |q: Point2| fmath::atan2(q.y - c.y, q.x - c.x);
            let angles: Vec<f64> = live.iter().map(|l| angle(l.0.point)).collect();
            let breaks = one_turn(&angles).ok_or(LoftError::Defect(LoftDefect::Matching))?;
            p.pieces = arcs(c, r, &breaks);
            *m = live.iter().map(|l| Mark::Pinned(l.1)).collect();
        }
        self.spots = spots;
        self.matched(guides, budget, stop)
    }

    /// The sections matched, smooth ones and circles turned by the `guides`: the points of the
    /// rails, by section.
    fn matched(
        mut self,
        guides: &[Vec<Point2>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Matched, LoftError> {
        let lead = self.pair_all(guides, budget, stop)?;
        self.split_circles(guides, lead)?;
        let Self {
            mut placed,
            marks,
            owed,
            piecewise,
            ..
        } = self;
        let n = placed.first().map_or(0, |p| p.pieces.len());
        if n == 0 || placed.iter().any(|p| p.pieces.len() != n) {
            return Err(LoftError::Defect(LoftDefect::Matching));
        }
        let mut connectors: Vec<Option<usize>> = Vec::new();
        for (j, m) in marks.iter().flat_map(|m| m.iter().enumerate()) {
            if let Mark::Pinned(c) = *m {
                connectors.resize(n, None);
                if let Some(x) = connectors.get_mut(j) {
                    *x = Some(c);
                }
            }
        }
        // A run ends where any section has a vertex to keep; every section starts at one. A
        // section that does not say which of its segments are one curve has each drawn on its
        // own (a vertex to keep at every segment), so its loft is the one with its joins all
        // `false`: one drawing, one loft (PF5353). A piece-by-piece loft has no runs: every
        // piece is a wall's curve at its own parameter.
        if piecewise {
            return Ok(Matched {
                placed,
                joins: None,
                connectors,
                crossings: Vec::new(),
                owed,
                warnings: Vec::new(),
                drawn: None,
            });
        }
        let kept = |j: usize| marks.iter().any(|m| m.get(j).is_some_and(|m| m.kept()));
        let mut on: Vec<bool> = (0..n).map(|j| !kept(j)).collect();
        let first = on.iter().position(|j| !j).unwrap_or(0);
        on.rotate_left(first);
        if let Some(j) = on.first_mut() {
            *j = false;
        }
        for p in &mut placed {
            p.pieces.rotate_left(first);
        }
        if !connectors.is_empty() {
            connectors.rotate_left(first);
        }
        let joins = Some(on);
        Ok(Matched {
            placed,
            joins,
            connectors,
            crossings: Vec::new(),
            owed,
            warnings: Vec::new(),
            drawn: None,
        })
    }

    /// Pairs each section that is not a circle with its neighbour that is not, cutting it and every
    /// one paired before it alike. The pairing starts at the first section with a vertex to keep (the
    /// first of all without runs), which is returned, and goes on from it, then back from it: a smooth
    /// section before it starts where the rule of [`started`] puts it, not where it was drawn from.
    fn pair_all(
        &mut self,
        guides: &[Vec<Point2>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, LoftError> {
        let bad = || LoftError::Defect(LoftDefect::Matching);
        let others: Vec<usize> = (0..self.placed.len())
            .filter(|&k| self.circle.get(k) != Some(&true))
            .collect();
        let kept = |&k: &usize| {
            self.marks
                .get(k)
                .is_some_and(|m| m.iter().any(|m| m.kept()))
        };
        let origin = others.iter().position(kept).unwrap_or(0);
        let (back, on) = others.split_at(origin);
        let Some(&lead) = on.first() else {
            return Ok(None);
        };
        let forth = on.iter().zip(on.iter().skip(1));
        let back = back.iter().rev();
        let back = core::iter::once(&lead).chain(back.clone()).zip(back);
        self.started(guides, lead, None)?;
        let mut paired = vec![lead];
        for (&last, &k) in forth.chain(back) {
            let starts = self.started(guides, k, Some(last))?;
            let (Some(a), Some(b), Some(ma), Some(mb)) = (
                self.placed.get(last).map(|p| p.pieces.clone()),
                self.placed.get(k).map(|p| p.pieces.clone()),
                self.marks.get(last).cloned(),
                self.marks.get(k).cloned(),
            ) else {
                return Err(bad());
            };
            let (Some(first), Some(second)) = (
                a.iter().map(Piece::segment).collect::<Option<Vec<_>>>(),
                b.iter().map(Piece::segment).collect::<Option<Vec<_>>>(),
            ) else {
                return Err(bad());
            };
            let marked = |segments, marks| Marked { segments, marks };
            let alignment = align_marked(
                marked(&first, &ma),
                marked(&second, &mb),
                starts,
                budget,
                stop,
            )
            .map_err(|cause| LoftError::Pair { section: k, cause })?;
            let m = correspond(&a, &ma, &b, &mb, &alignment.events)?;
            // A pairing that cuts nothing of the section before leaves every earlier one as it
            // is (the pin's match_runs, #26109).
            let cuts_before = m.a_cuts.iter().any(|v| !v.is_empty());
            for &q in paired.iter().filter(|_| cuts_before) {
                if let (Some(p), Some(h)) = (self.placed.get_mut(q), self.marks.get_mut(q)) {
                    p.pieces = cut(&p.pieces, &m.a_cuts)?;
                    *h = cut_marks(h, &m.a_cuts);
                }
            }
            if let (Some(p), Some(h)) = (self.placed.get_mut(k), self.marks.get_mut(k)) {
                p.pieces = cut(&b, &m.b_cuts)?;
                p.pieces.rotate_left(m.b_start);
                *h = cut_marks(&mb, &m.b_cuts);
                h.rotate_left(m.b_start);
            }
            paired.push(k);
        }
        Ok(Some(lead))
    }

    /// Starts section `k` at its first vertex to keep. One that has none, a smooth run, starts at its
    /// point nearest the start of its neighbour `beside` (both about their centroids at unit area),
    /// the first of equal ones, or with rails where the first rail's point is at the share of its
    /// length it is at on the neighbour, or where it was drawn from without a neighbour; that vertex is
    /// then kept. Whether the two starts are one pair.
    fn started(
        &mut self,
        guides: &[Vec<Point2>],
        k: usize,
        beside: Option<usize>,
    ) -> Result<bool, LoftError> {
        let bad = || LoftError::Defect(LoftDefect::Matching);
        let start = beside
            .and_then(|b| self.placed.get(b))
            .and_then(|p| Some((p.pieces.first()?.start(), area_centroid(&p.pieces))));
        let rail = |k: usize| guides.get(k).and_then(|g| g.first());
        let share = beside.and_then(|b| {
            let (pieces, &there) = (&self.placed.get(b)?.pieces, rail(b)?);
            let (before, total) = stations(pieces);
            Some(nearest(pieces, &before, there, 0.0) / total)
        });
        // Without rails, a smooth neighbour in a parallel plane: the walls from the nearest start
        // are checked for folds (`folds`, the pin's match_runs).
        let unfold_from = beside
            .filter(|_| share.zip(rail(k)).is_none())
            .and_then(|b| {
                let smooth = self.marks.get(b)?.iter().skip(1).all(|m| !m.kept());
                let (there, here) = (self.placed.get(b)?, self.placed.get(k)?);
                (smooth && folds::parallel(there, here)).then(|| there.clone())
            });
        let marks = self.marks.get_mut(k);
        let (p, h) = self.placed.get_mut(k).zip(marks).ok_or_else(bad)?;
        if let Some(first) = h.iter().position(|h| h.kept()) {
            p.pieces.rotate_left(first);
            h.rotate_left(first);
            return Ok(false);
        }
        if let Some((from, (area_from, middle_from))) = start {
            let (area, middle) = area_centroid(&p.pieces);
            let q = middle + (from - middle_from) * (area.abs() / area_from.abs()).sqrt();
            let (before, total) = stations(&p.pieces);
            let at = if let Some((share, &here)) = share.zip(rail(k)) {
                (nearest(&p.pieces, &before, here, 0.0) - share * total).rem_euclid(total)
            } else {
                let near = nearest(&p.pieces, &before, q, SAME_NEAREST * total.max(1.0));
                Self::unfolded(&mut self.owed, self.res, unfold_from.as_ref(), p, near)?
            };
            if started_at(&mut p.pieces, &before, at).ok_or_else(bad)? {
                h.push(Mark::Soft);
            }
        }
        if let Some(h) = h.first_mut() {
            *h = Mark::Kept;
        }
        Ok(start.is_some())
    }

    /// Splits each full circle at the directions of the section it follows (the [module](self)'s
    /// rule), the first of all at those of `lead`, and keeps the vertices that one keeps. Connectors
    /// and rails turn and spread them ([`turned_breaks`]). A loft of circles only keeps each whole,
    /// started where the first starts, or with connectors splits the first at their points.
    fn split_circles(
        &mut self,
        guides: &[Vec<Point2>],
        lead: Option<usize>,
    ) -> Result<(), LoftError> {
        let bad = || LoftError::Defect(LoftDefect::Matching);
        if lead.is_none() && self.spots.is_empty() {
            // The wall's seam runs from the first circle's own start. A later one's is only where
            // it was begun: a wall from the one to the other is twisted
            // (`bug:loft-circle-seam-twists`).
            let out = self.start.ok_or_else(bad)?;
            let from = fmath::atan2(out.y, out.x);
            for p in &mut self.placed {
                if let Some(Piece::Arc { c, r, sweep, .. }) = p.pieces.first().copied() {
                    let seam = c + out * r;
                    p.pieces = vec![Piece::Arc {
                        c,
                        r,
                        from,
                        sweep: TAU * sweep.signum(),
                        a: seam,
                        b: seam,
                    }];
                }
            }
            if guides.is_empty() {
                return Ok(());
            }
        }
        for k in 0..self.placed.len() {
            let followed = match lead {
                _ if self.circle.get(k) != Some(&true) => continue,
                Some(lead) if k == 0 => lead,
                None if k == 0 => continue,
                _ => k - 1,
            };
            let (local, shares, length) = {
                let f = self.placed.get(followed).ok_or_else(bad)?;
                let centre = f.centre();
                // The directions in the frame the sections share, which is this one's too.
                let local: Vec<Vec2> = f
                    .pieces
                    .iter()
                    .map(|p| f.world(p.start()) - centre)
                    .map(|d| Vec2::new(d.dot(f.a), d.dot(f.s)))
                    .collect();
                let (before, total) = stations(&f.pieces);
                let shares: Vec<f64> = before.iter().map(|s| s / total).collect();
                (local, shares, total)
            };
            let pins = self.pins(guides, k, followed)?;
            let p = self.placed.get_mut(k).ok_or_else(bad)?;
            let Some(Piece::Arc { c, r, .. }) = p.pieces.first().copied() else {
                return Err(bad());
            };
            let angles: Vec<f64> = local.iter().map(|d| fmath::atan2(d.y, d.x)).collect();
            let mut breaks = circle_breaks(local.len(), &angles, &shares);
            let turned = !pins.is_empty();
            if turned {
                breaks = turned_breaks(&breaks, pins, r, length, k)?;
            }
            let mut pieces = arcs(c, r, &breaks);
            // Start where the vertices line up best with the followed section's, which breaks that
            // pins turned do already.
            let m = pieces.len();
            let fit = |k: usize| -> f64 {
                local
                    .iter()
                    .enumerate()
                    .filter_map(|(i, d)| pieces.get((i + k) % m).map(|s| (s.start() - c).dot(*d)))
                    .sum()
            };
            let mut best = 0;
            for j in 1..if turned { 1 } else { m } {
                if fit(j) > fit(best) {
                    best = j;
                }
            }
            pieces.rotate_left(best);
            p.pieces = pieces;
            let marks = self.marks.get(followed).cloned();
            if let (Some(m), Some(marks)) = (self.marks.get_mut(k), marks) {
                *m = marks;
            }
        }
        Ok(())
    }

    /// The places of the loop `followed` that circle `k` has at angles of its own: the connectors'
    /// points on it, and the rails'.
    fn pins(
        &self,
        guides: &[Vec<Point2>],
        k: usize,
        followed: usize,
    ) -> Result<Vec<Pin>, LoftError> {
        if self.spots.is_empty() && guides.is_empty() {
            return Ok(Vec::new());
        }
        let bad = || LoftError::Defect(LoftDefect::Matching);
        let (Some(p), Some(f), Some(marks)) = (
            self.placed.get(k),
            self.placed.get(followed),
            self.marks.get(followed),
        ) else {
            return Err(bad());
        };
        let Some(&Piece::Arc { c: centre, .. }) = p.pieces.first() else {
            return Err(bad());
        };
        let angle = |q: Point2| fmath::atan2(q.y - centre.y, q.x - centre.x);
        let (before, _) = stations(&f.pieces);
        let mut pins = Vec::new();
        for (i, (mark, &along)) in marks.iter().zip(&before).enumerate() {
            if let Mark::Pinned(c) = *mark {
                let spot = self.spots.get(k).and_then(|s| s.get(c)).ok_or_else(bad)?;
                pins.push(Pin {
                    at: i as f64,
                    along,
                    angle: angle(spot.point),
                    label: Label::Connector(c),
                });
            }
        }
        let rails = guides.get(followed).zip(guides.get(k));
        for (rail, (&there, &here)) in rails
            .into_iter()
            .flat_map(|(f, k)| f.iter().zip(k))
            .enumerate()
        {
            let along = nearest(&f.pieces, &before, there, 0.0);
            let (e, share) = on_piece(&f.pieces, &before, along).ok_or_else(bad)?;
            let piece = f.pieces.get(e).ok_or_else(bad)?;
            pins.push(Pin {
                at: (e as f64 + piece.fraction_at(share)).rem_euclid(before.len() as f64),
                along,
                angle: angle(here),
                label: Label::Rail(rail),
            });
        }
        Ok(pins)
    }
}

/// `pieces` started at the length `at` along them from their first vertex: turned to start at the
/// vertex there (within [`MIN_EDGE`] of one), else at the piece there cut in two. Whether a
/// piece was cut (a new vertex, after the last); `None` for no piece there.
pub(super) fn started_at(pieces: &mut Vec<Piece>, before: &[f64], at: f64) -> Option<bool> {
    let e = before.partition_point(|&x| x <= at).saturating_sub(1);
    let (&piece, from) = (pieces.get(e)?, before.get(e)?);
    let (along, whole) = (at - from, piece.length());
    Some(if along < MIN_EDGE {
        pieces.rotate_left(e);
        false
    } else if whole - along < MIN_EDGE {
        let n = pieces.len();
        pieces.rotate_left((e + 1) % n);
        false
    } else {
        let (head, tail) = piece.split(along / whole);
        pieces.splice(e..=e, [head, tail]);
        pieces.rotate_left(e + 1);
        true
    })
}

/// The piece the place `along` a loop is on, and the share of the piece's length there.
pub(super) fn on_piece(pieces: &[Piece], before: &[f64], along: f64) -> Option<(usize, f64)> {
    let e = before.partition_point(|&x| x <= along).saturating_sub(1);
    let share = (along - before.get(e)?) / pieces.get(e)?.length();
    Some((e, share.clamp(0.0, 1.0)))
}

/// Where a segment is cut: the share of its length, and what the vertex there is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Cut {
    pub(super) at: f64,
    pub(super) mark: Mark,
}

/// The `marks` of a loop's vertices once it is cut.
pub(super) fn cut_marks(marks: &[Mark], cuts: &[Vec<Cut>]) -> Vec<Mark> {
    marks
        .iter()
        .zip(cuts)
        .flat_map(|(&m, cuts)| core::iter::once(m).chain(cuts.iter().map(|c| c.mark)))
        .collect()
}

/// Each group of cuts of `piece` (in order) that need not be kept moved evenly apart along its
/// parameter, between the kept cuts or the ends either side. They only keep the sections' pieces
/// one for one, and evenly apart none is too short for its run's join to read a speed from.
fn spread(piece: &Piece, cuts: &mut [Cut]) {
    let mut from = 0.0;
    let mut rest = cuts;
    loop {
        let count = rest.iter().take_while(|c| !c.mark.kept()).count();
        let (soft, kept) = rest.split_at_mut(count);
        let to = kept.first().map_or(1.0, |c| piece.fraction_at(c.at));
        for (k, c) in soft.iter_mut().enumerate() {
            c.at = piece.share_at(from + (to - from) * (k + 1) as f64 / (count + 1) as f64);
        }
        let Some((_, after)) = kept.split_first_mut() else {
            return;
        };
        (from, rest) = (to, after);
    }
}

/// The cuts that make two aligned loops correspond one to one: by segment, where to cut it
/// (increasing), and the new second loop's vertex that partners the first's vertex 0.
struct Match {
    a_cuts: Vec<Vec<Cut>>,
    b_cuts: Vec<Vec<Cut>>,
    b_start: usize,
}

/// A point of a matched pair of loops: its place along each, by length from the loop's
/// vertex 0, whether it is a vertex of that loop already, and what the vertex it is of the one
/// loop is where it cuts the other.
#[derive(Clone, Copy)]
struct Twin {
    a: f64,
    a_vertex: bool,
    b: f64,
    b_vertex: bool,
    mark: Mark,
}

/// The lengths before each vertex of a loop, and its whole length.
pub(super) fn stations(pieces: &[Piece]) -> (Vec<f64>, f64) {
    let mut out = Vec::with_capacity(pieces.len());
    let mut total = 0.0;
    for p in pieces {
        out.push(total);
        total += p.length();
    }
    (out, total)
}

/// For each piece of the matched sections `placed`, the segments of each given section it runs
/// over, `[section][piece]`, increasing: the pin's `MatchedSection::from`
/// (`ops::sweep::match_loft_section_runs`). Matching only cuts, turns and restarts a section's
/// pieces, so each matched piece lies on one given segment: the one whose stretch of the loop,
/// as given and placed alike ([`pieces_in`]), holds the piece's middle. A piece along a curve drawn
/// in parts ([`super::parts`]) lies on each it has a length of. A given segment no piece
/// lies on has no length (a corner drawn twice): as in the pin, the piece before it runs over it,
/// the one whose middle comes last before it. One longer than [`MIN_EDGE`] is a short part of a side,
/// and the piece that holds its middle runs over it.
///
/// # Errors
///
/// As [`pieces_in`] (never, for sections that matched).
pub(super) fn piece_sources(
    sections: &[Section],
    placed: &[Placed],
) -> Result<Vec<Vec<Vec<usize>>>, LoftError> {
    let mut out = Vec::with_capacity(sections.len());
    for (k, (section, p)) in sections.iter().zip(placed).enumerate() {
        let given = pieces_in(k, &section.frame, &section.segments, p.a, p.s)?;
        let (before, total) = stations(&given);
        // Each matched piece's middle, by length round the given loop.
        let mut middles: Vec<f64> = Vec::with_capacity(p.pieces.len());
        let mut from: Vec<Vec<usize>> = Vec::with_capacity(p.pieces.len());
        // perf: one `nearest` over the whole given loop per matched piece, O(pieces x
        // segments) per section (a free piece's foot is a search); a walk from the last
        // answer would be linear. Measured in the slice report.
        for piece in &p.pieces {
            let at = nearest(&given, &before, piece.point(0.5), 0.0);
            let holds = before.partition_point(|&b| b <= at).saturating_sub(1);
            let half = 0.5 * piece.length();
            // Whether it has a length of the segment, once round the loop either way.
            let runs_over = |i: usize| {
                let (lo, hi) = (
                    before.get(i).copied().unwrap_or(total),
                    before.get(i + 1).copied().unwrap_or(total),
                );
                [-total, 0.0, total].iter().any(|round| {
                    (hi + round).min(at + half) - (lo + round).max(at - half) > END_SLACK
                })
            };
            // The others it may have a length of begin before its end, or end after its start: on from
            // the one that holds its middle, and back.
            let n = given.len();
            let start = |i: usize| before.get(i % n).copied().unwrap_or(total);
            let on = (1..n)
                .take_while(|&k| (start(holds + k) - at).rem_euclid(total) < half)
                .map(|k| (holds + k) % n);
            let back = (1..n)
                .take_while(|&k| (at - start(holds + n + 1 - k)).rem_euclid(total) < half)
                .map(|k| (holds + n - k) % n);
            let mut over: Vec<usize> = on.chain(back).filter(|&i| runs_over(i)).collect();
            over.push(holds);
            over.sort_unstable();
            over.dedup();
            from.push(over);
            middles.push(at);
        }
        let mut named = vec![false; given.len()];
        for &i in from.iter().flatten() {
            if let Some(named) = named.get_mut(i) {
                *named = true;
            }
        }
        for (i, &b) in before.iter().enumerate() {
            if named.get(i) == Some(&true) {
                continue;
            }
            let round = total.max(f64::MIN_POSITIVE);
            let back = |at: f64| (b - at).rem_euclid(round);
            let length = before.get(i + 1).copied().unwrap_or(total) - b;
            let last = if length > MIN_EDGE {
                // how far its middle is past the end of a piece, either way round
                let past = |(at, piece): (&f64, &Piece)| {
                    let off = (b + 0.5 * length - at).rem_euclid(round);
                    off.min(round - off) - 0.5 * piece.length()
                };
                let on = middles.iter().zip(&p.pieces).map(past).enumerate();
                on.min_by(|x, y| x.1.total_cmp(&y.1)).map(|(j, _)| j)
            } else {
                middles
                    .iter()
                    .enumerate()
                    .min_by(|x, y| back(*x.1).total_cmp(&back(*y.1)))
                    .map(|(j, _)| j)
            };
            if let Some(f) = last.and_then(|j| from.get_mut(j)) {
                f.push(i);
            }
        }
        for f in &mut from {
            f.sort_unstable();
            f.dedup();
        }
        out.push(from);
    }
    Ok(out)
}

/// For each wall of the matched sections `placed` (`joins` its runs, none for a wall per
/// piece), the segments of each given section it runs over, `[section][wall]`, increasing:
/// [`piece_sources`] read for a whole wall.
///
/// # Errors
///
/// As [`pieces_in`] (never, for sections that matched).
pub(super) fn sources(
    sections: &[Section],
    placed: &[Placed],
    joins: Option<&[bool]>,
) -> Result<Vec<Vec<Vec<usize>>>, LoftError> {
    let by_piece = piece_sources(sections, placed)?;
    let mut out = Vec::with_capacity(by_piece.len());
    for pieces in by_piece {
        let mut walls: Vec<Vec<usize>> = Vec::new();
        for (j, from) in pieces.into_iter().enumerate() {
            let carries_on = j > 0 && joins.is_some_and(|on| on.get(j).copied().unwrap_or(false));
            match walls.last_mut() {
                Some(wall) if carries_on => wall.extend(from),
                _ => walls.push(from),
            }
        }
        for wall in &mut walls {
            wall.sort_unstable();
            wall.dedup();
        }
        out.push(walls);
    }
    Ok(out)
}

/// The place of the point nearest `q` on `pieces`, by length from vertex 0: the first of those
/// within `tie` of each other.
pub(super) fn nearest(pieces: &[Piece], before: &[f64], q: Point2, tie: f64) -> f64 {
    let mut best = (f64::INFINITY, 0.0);
    for (p, &s0) in pieces.iter().zip(before) {
        let (dist, along) = landing(p, q);
        if dist < best.0 - tie {
            best = (dist, s0 + along);
        }
    }
    best.1
}

/// Where `q` lands on the piece `p` (the pin's `Side::land`, its `nearest`): the distance to
/// the piece's nearest point and the length of the piece before it.
fn landing(p: &Piece, q: Point2) -> (f64, f64) {
    let t = match *p {
        Piece::Line { a, b } => {
            let d = b - a;
            let l2 = d.dot(d);
            if l2 > 0.0 {
                ((q - a).dot(d) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            }
        }
        Piece::Arc { c, from, sweep, .. } => {
            let d = q - c;
            let ang = fmath::atan2(d.y, d.x);
            // The angle from the start in the arc's direction, in [0, 2π).
            let along = ((ang - from) * sweep.signum()).rem_euclid(TAU);
            let span = sweep.abs();
            if along <= span {
                along / span
            } else if along - span < TAU - along {
                1.0
            } else {
                0.0
            }
        }
        Piece::Free { f, .. } => {
            // By its own parameter, not a share of its length.
            let s = f.nearest(q);
            return (f.point(s).distance(q), f.length_to(s));
        }
    };
    (p.point(t).distance(q), t * p.length())
}

/// The twins of two loops the walk `events` pairs no vertex of (the pin's `pair_loops` with
/// no pair, row PF3053): each lone vertex at the nearest point (`landing`, the pin's
/// `Side::land`) of the other loop's segment the walk put it beside, both loops at unit area
/// about their centroids (the pin's shared `Frame`). The landings on one segment are kept in
/// the walk's order from `a`'s vertex 0, and strictly inside the segment ([`in_order`], the
/// pin's `keep_in_order` with `increasing`); `sa`, `sb`: the loops' stations.
fn landed_alone(
    a: &[Piece],
    marks_a: &[Mark],
    b: &[Piece],
    marks_b: &[Mark],
    events: &[Event],
    (sa, sb): (&[f64], &[f64]),
) -> Result<Vec<Twin>, LoftError> {
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let (area_a, ca) = area_centroid(a);
    let (area_b, cb) = area_centroid(b);
    let scale = (area_b.abs() / area_a.abs()).sqrt();
    let landed = |m: &[Mark], v: usize| m.get(v).map_or(Mark::Kept, |m| m.landed());
    // From the event at `a`'s vertex 0, as the pin rotates them.
    let first = events
        .iter()
        .position(|e| matches!(e, Event::FirstAlone { vertex: 0, .. }))
        .ok_or_else(bad)?;
    let events: Vec<Event> = events
        .iter()
        .cycle()
        .skip(first)
        .take(events.len())
        .copied()
        .collect();
    // Each event's vertex (its loop, 0 for `a`), and the segment of the other loop it lands
    // on with the share of that segment's length.
    let mut lands: Vec<(usize, usize, usize, f64)> = Vec::with_capacity(events.len());
    for e in &events {
        let (side, vertex, on, pieces, q) = match *e {
            Event::FirstAlone { vertex, on } => {
                let p = a.get(vertex).ok_or_else(bad)?.start();
                (0, vertex, on, b, cb + (p - ca) * scale)
            }
            Event::SecondAlone { vertex, on } => {
                let p = b.get(vertex).ok_or_else(bad)?.start();
                (1, vertex, on, a, ca + (p - cb) * (1.0 / scale))
            }
            Event::Pair { .. } => return Err(bad()),
        };
        let piece = pieces.get(on).ok_or_else(bad)?;
        let l = piece.length();
        let share = if l > 0.0 {
            landing(piece, q).1 / l
        } else {
            0.0
        };
        lands.push((side, vertex, on, share));
    }
    // Along `b`, the landings the events end with come first on the segment `a`'s vertex 0
    // lands inside (the pin's `lead`).
    let lead = lands.iter().take_while(|l| l.0 == 0).count();
    let count = lands.len();
    for side in [0, 1] {
        let order: Vec<usize> = if side == 1 {
            (lead..count).chain(0..lead).collect()
        } else {
            (0..count).collect()
        };
        let mut runs: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for k in order {
            // the vertex of `side`'s other loop lands on `side`
            if let Some(&(from, _, on, _)) = lands.get(k)
                && from != side
            {
                runs.entry(on).or_default().push(k);
            }
        }
        for at in runs.values() {
            let ts: Vec<f64> = at
                .iter()
                .filter_map(|&k| lands.get(k).map(|l| l.3))
                .collect();
            for (&k, t) in at.iter().zip(in_order(&ts)) {
                if let Some(l) = lands.get_mut(k) {
                    l.3 = t;
                }
            }
        }
    }
    lands
        .iter()
        .map(|&(side, vertex, on, share)| {
            Ok(if side == 0 {
                let p = b.get(on).ok_or_else(bad)?;
                Twin {
                    a: *sa.get(vertex).ok_or_else(bad)?,
                    a_vertex: true,
                    b: sb.get(on).ok_or_else(bad)? + share * p.length(),
                    b_vertex: false,
                    mark: landed(marks_a, vertex),
                }
            } else {
                let p = a.get(on).ok_or_else(bad)?;
                Twin {
                    a: sa.get(on).ok_or_else(bad)? + share * p.length(),
                    a_vertex: false,
                    b: *sb.get(vertex).ok_or_else(bad)?,
                    b_vertex: true,
                    mark: landed(marks_b, vertex),
                }
            })
        })
        .collect()
}

/// `ts` (shares along one segment, in order) made strictly increasing inside (0, 1), each
/// moved as little as the order allows, at least the pin's gap apart (`1e-3`, less where more
/// landings share the segment); evenly apart where that fails (the pin's `increasing`).
fn in_order(ts: &[f64]) -> Vec<f64> {
    let k = ts.len();
    // the pin's gap between landings (`increasing`)
    let gap = (1e-3f64).min(0.5 / (k as f64 + 1.0));
    let mut out: Vec<f64> = Vec::with_capacity(k);
    for (q, &t) in ts.iter().enumerate() {
        let floor = out.last().map_or(gap, |p| p + gap);
        let ceil = 1.0 - gap * (k - q) as f64;
        out.push(t.max(floor).min(ceil));
    }
    for q in (0..k.saturating_sub(1)).rev() {
        let Some(&next) = out.get(q + 1) else {
            continue;
        };
        if let Some(x) = out.get_mut(q) {
            *x = x.min(next - gap);
        }
    }
    let increasing = out.windows(2).all(|w| w.first() < w.get(1))
        && out.first().is_none_or(|&t| t > 0.0)
        && out.last().is_none_or(|&t| t < 1.0);
    if increasing {
        out
    } else {
        (1..=k).map(|q| q as f64 / (k as f64 + 1.0)).collect()
    }
}

/// The [`Match`] of the loops `a` and `b`, whose vertices are marked `marks_a` and `marks_b`,
/// aligned by `events` (MK9's).
fn correspond(
    a: &[Piece],
    marks_a: &[Mark],
    b: &[Piece],
    marks_b: &[Mark],
    events: &[Event],
) -> Result<Match, LoftError> {
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let (sa, la) = stations(a);
    let (sb, lb) = stations(b);
    let at = |s: &[f64], i: usize| s.get(i).copied().ok_or_else(bad);
    let landed = |m: &[Mark], v: usize| m.get(v).map_or(Mark::Kept, |m| m.landed());
    // The pairs, in order round both.
    let mut anchors: Vec<(f64, f64)> = Vec::new();
    let mut lone_a: Vec<usize> = Vec::new();
    let mut lone_b: Vec<usize> = Vec::new();
    for e in events {
        match *e {
            Event::Pair { first, second } => anchors.push((at(&sa, first)?, at(&sb, second)?)),
            Event::FirstAlone { vertex, .. } => lone_a.push(vertex),
            Event::SecondAlone { vertex, .. } => lone_b.push(vertex),
        }
    }
    let mut twins: Vec<Twin> = Vec::new();
    if anchors.is_empty() {
        // No pair (the pin's `pair_loops` with no paired vertex, row PF3053): each lone vertex
        // lands at the nearest point of the segment the walk put it beside, both loops at unit
        // area about their centroids (the pin's shared `Frame`), so a square's corner lands at
        // the middle of the rounded corner it faces; the landings on one segment are kept in
        // the walk's order ([`in_order`]).
        twins = landed_alone(a, marks_a, b, marks_b, events, (&sa, &sb))?;
    } else {
        for &(x, y) in &anchors {
            twins.push(Twin {
                a: x,
                a_vertex: true,
                b: y,
                b_vertex: true,
                mark: Mark::Kept,
            });
        }
    }
    // Each run between two pairs (the last round to the first, a loop on).
    let count = anchors.len();
    for r in 0..count {
        let (a0, b0) = *anchors.get(r).ok_or_else(bad)?;
        let (mut a1, mut b1) = *anchors.get((r + 1) % count).ok_or_else(bad)?;
        if a1 <= a0 {
            a1 += la;
        }
        if b1 <= b0 {
            b1 += lb;
        }
        let (ra, rb) = (a1 - a0, b1 - b0);
        let share = |s: f64, s0: f64, l: f64, run: f64| (s - s0).rem_euclid(l) / run;
        // Lone vertices that only divide smooth runs on both loops pair among themselves (the
        // pin's #25995): each loop keeps as many as the loop with more, not both loops' together.
        let in_run = |lone: &[usize], s: &[f64], s0: f64, l: f64, run: f64| {
            let mut out: Vec<(usize, f64)> = lone
                .iter()
                .filter_map(|&v| Some((v, share(*s.get(v)?, s0, l, run))))
                .filter(|&(_, f)| f > 0.0 && f < 1.0)
                .collect();
            out.sort_by(|x, y| x.1.total_cmp(&y.1));
            out
        };
        let soft = |m: &[Mark], run: &[(usize, f64)]| {
            !run.is_empty() && run.iter().all(|&(v, _)| m.get(v) == Some(&Mark::Soft))
        };
        let (run_a, run_b) = (
            in_run(&lone_a, &sa, a0, la, ra),
            in_run(&lone_b, &sb, b0, lb, rb),
        );
        if soft(marks_a, &run_a) && soft(marks_b, &run_b) {
            twins.extend(soft_paired(
                (
                    &run_a,
                    Strip {
                        s: &sa,
                        l: la,
                        s0: a0,
                        run: ra,
                    },
                ),
                (
                    &run_b,
                    Strip {
                        s: &sb,
                        l: lb,
                        s0: b0,
                        run: rb,
                    },
                ),
            )?);
            continue;
        }
        let mut ins: Vec<(f64, bool, Mark)> =
            lone_a
                .iter()
                .filter_map(|&v| Some((share(*sa.get(v)?, a0, la, ra), true, landed(marks_a, v))))
                .chain(lone_b.iter().filter_map(|&v| {
                    Some((share(*sb.get(v)?, b0, lb, rb), false, landed(marks_b, v)))
                }))
                .filter(|&(f, ..)| f > 0.0 && f < 1.0)
                .collect();
        ins.sort_by(|x, y| x.0.total_cmp(&y.0).then(y.1.cmp(&x.1)));
        let mut i = 0;
        while let Some(&(f, from_a, mark)) = ins.get(i) {
            let pairs_next = ins
                .get(i + 1)
                .is_some_and(|&(g, other, _)| other != from_a && g - f <= SAME_SHARE);
            let (pa, pb) = ((a0 + f * ra).rem_euclid(la), (b0 + f * rb).rem_euclid(lb));
            if pairs_next {
                let (g, ..) = *ins.get(i + 1).ok_or_else(bad)?;
                let (fa, fb) = if from_a { (f, g) } else { (g, f) };
                twins.push(Twin {
                    a: (a0 + fa * ra).rem_euclid(la),
                    a_vertex: true,
                    b: (b0 + fb * rb).rem_euclid(lb),
                    b_vertex: true,
                    mark: Mark::Kept,
                });
                i += 2;
            } else {
                twins.push(Twin {
                    a: pa,
                    a_vertex: from_a,
                    b: pb,
                    b_vertex: !from_a,
                    mark,
                });
                i += 1;
            }
        }
    }
    // The cuts, by segment.
    let cuts = |pieces: &[Piece], before: &[f64], places: &mut dyn Iterator<Item = Cut>| {
        let mut out: Vec<Vec<Cut>> = vec![Vec::new(); pieces.len()];
        for c in places {
            let e = before.partition_point(|&x| x <= c.at).saturating_sub(1);
            let (p, s0) = (pieces.get(e).ok_or_else(bad)?, at(before, e)?);
            let at = (c.at - s0) / p.length();
            out.get_mut(e).ok_or_else(bad)?.push(Cut { at, ..c });
        }
        for (p, c) in pieces.iter().zip(&mut out) {
            c.sort_by(|x, y| x.at.total_cmp(&y.at));
            spread(p, c);
            if !c.iter().all(|c| c.at > END_SHARE && c.at < 1.0 - END_SHARE) {
                return Err(bad());
            }
        }
        Ok(out)
    };
    let a_cuts = cuts(
        a,
        &sa,
        &mut twins.iter().filter(|t| !t.a_vertex).map(|t| Cut {
            at: t.a,
            mark: t.mark,
        }),
    )?;
    let b_cuts = cuts(
        b,
        &sb,
        &mut twins.iter().filter(|t| !t.b_vertex).map(|t| Cut {
            at: t.b,
            mark: t.mark,
        }),
    )?;
    // The order round each: `a`'s from its vertex 0, and `b`'s must be the same, turned.
    twins.sort_by(|x, y| x.a.total_cmp(&y.a));
    let mut by_b: Vec<(f64, usize)> = twins.iter().enumerate().map(|(i, t)| (t.b, i)).collect();
    by_b.sort_by(|x, y| x.0.total_cmp(&y.0));
    let n = twins.len();
    let mut rank = vec![0; n];
    for (r, &(_, i)) in by_b.iter().enumerate() {
        *rank.get_mut(i).ok_or_else(bad)? = r;
    }
    let b_start = *rank.first().ok_or_else(bad)?;
    if rank
        .iter()
        .enumerate()
        .any(|(i, &r)| r != (b_start + i) % n)
    {
        return Err(bad());
    }
    Ok(Match {
        a_cuts,
        b_cuts,
        b_start,
    })
}

/// One loop's stretch between two pairs: the loop's stations (`s`, by length from its vertex 0),
/// its length `l`, and where the stretch starts (`s0`) and how long it is (`run`).
#[derive(Clone, Copy)]
struct Strip<'a> {
    s: &'a [f64],
    l: f64,
    s0: f64,
    run: f64,
}

impl Strip<'_> {
    /// The place along the loop at share `f` of the stretch.
    fn at(&self, f: f64) -> f64 {
        (self.s0 + f * self.run).rem_euclid(self.l)
    }

    /// The share of the stretch where the segment after vertex `v` ends, or with no vertex the
    /// segment holding the stretch's start (1 at the stretch's end), and the share it starts at.
    fn segment_after(&self, v: Option<usize>) -> (f64, f64) {
        let (from, e) = match v {
            Some(v) => (self.share(self.s.get(v).copied().unwrap_or(self.s0)), v + 1),
            None => (0.0, self.s.partition_point(|&x| x <= self.at(0.0))),
        };
        let next = self.s.get(e).copied().unwrap_or(self.l);
        let g = self.share(next);
        (from, if g > from && g < 1.0 { g } else { 1.0 })
    }

    /// The share of the stretch place `p` is at.
    fn share(&self, p: f64) -> f64 {
        (p - self.s0).rem_euclid(self.l) / self.run
    }
}

/// The soft lone vertices `a` and `b` of one stretch between two pairs (each vertex with its
/// share of the stretch, in order) as twins (the pin's `soft_paired`, #25995): each vertex of
/// the loop with fewer pairs with one of the other's, spread evenly among them
/// ([`spread_partner`]), and each vertex left lands on the other loop's segment after the vertex
/// it last paired with (the stretch's start before any), the landings of one segment evenly
/// apart.
fn soft_paired(
    (a, strip_a): (&[(usize, f64)], Strip<'_>),
    (b, strip_b): (&[(usize, f64)], Strip<'_>),
) -> Result<Vec<Twin>, LoftError> {
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let a_long = a.len() >= b.len();
    let (long, short, strip_long, strip_short) = if a_long {
        (a, b, strip_a, strip_b)
    } else {
        (b, a, strip_b, strip_a)
    };
    let (l, sh) = (long.len(), short.len());
    let mut partner = Vec::with_capacity(sh);
    for y in 1..=sh {
        partner.push(spread_partner(y, l, sh).ok_or_else(bad)?);
    }
    let twin = |on_long: f64, long_vertex: bool, on_short: f64, short_vertex: bool| {
        if a_long {
            Twin {
                a: on_long,
                a_vertex: long_vertex,
                b: on_short,
                b_vertex: short_vertex,
                mark: Mark::Soft,
            }
        } else {
            Twin {
                a: on_short,
                a_vertex: short_vertex,
                b: on_long,
                b_vertex: long_vertex,
                mark: Mark::Soft,
            }
        }
    };
    let mut out = Vec::with_capacity(l);
    // The landings waiting for the short loop's segment after its vertex `after`.
    let flush = |out: &mut Vec<Twin>, lone: &mut Vec<f64>, after: Option<usize>| {
        let (from, to) = strip_short.segment_after(after);
        let count = lone.len() as f64 + 1.0;
        for (r, x) in core::mem::take(lone).into_iter().enumerate() {
            let f = from + (to - from) * (r as f64 + 1.0) / count;
            out.push(twin(x, true, strip_short.at(f), false));
        }
    };
    let mut after = None;
    let mut lone: Vec<f64> = Vec::new();
    let mut next = partner.iter().zip(short).peekable();
    for (x, &(vl, _)) in long.iter().enumerate() {
        let on_long = *strip_long.s.get(vl).ok_or_else(bad)?;
        match next.next_if(|&(&px, _)| px == x) {
            Some((_, &(v, _))) => {
                flush(&mut out, &mut lone, after);
                let on_short = *strip_short.s.get(v).ok_or_else(bad)?;
                out.push(twin(on_long, true, on_short, true));
                after = Some(v);
            }
            None => lone.push(on_long),
        }
    }
    flush(&mut out, &mut lone, after);
    Ok(out)
}

/// The long vertex (from 0) that short vertex `y` (counted from 1) pairs with, of `l` long and
/// `s` short: `y (l + 1) / (s + 1) - 1`, increasing by at least one with `y` (`l >= s`) and
/// below `l`; the product in 128 bits, so no count overflows it. `None` only when `s` is 0 or
/// `y` past it.
fn spread_partner(y: usize, l: usize, s: usize) -> Option<usize> {
    let wide = |v: usize| u128::try_from(v).ok();
    let x = wide(y)?
        .checked_mul(wide(l)?.checked_add(1)?)?
        .checked_div(wide(s)?.checked_add(1)?)?;
    usize::try_from(x).ok()?.checked_sub(1)
}

/// `pieces` with segment `e` cut where `cuts[e]` says (increasing).
pub(super) fn cut(pieces: &[Piece], cuts: &[Vec<Cut>]) -> Result<Vec<Piece>, LoftError> {
    if cuts.len() != pieces.len() {
        return Err(LoftError::Defect(LoftDefect::Matching));
    }
    let mut out = Vec::with_capacity(pieces.len());
    for (p, ts) in pieces.iter().zip(cuts) {
        let mut rest = *p;
        let mut done = 0.0;
        for &Cut { at: t, .. } in ts {
            let (head, tail) = rest.split((t - done) / (1.0 - done));
            out.push(head);
            rest = tail;
            done = t;
        }
        out.push(rest);
    }
    Ok(out)
}

/// The circle about `c` of radius `r` split at `breaks`, increasing angles of one turn.
fn arcs(c: Point2, r: f64, breaks: &[f64]) -> Vec<Piece> {
    let round = breaks.first().map(|first| first + TAU);
    let ends = breaks.iter().skip(1).copied().chain(round);
    let points: Vec<Point2> = breaks.iter().map(|&t| on_circle(c, r, t)).collect();
    let b = points.iter().cycle().skip(1);
    breaks
        .iter()
        .zip(ends)
        .zip(points.iter().zip(b))
        .map(|((&from, to), (&a, &b))| Piece::Arc {
            c,
            r,
            from,
            sweep: to - from,
            a,
            b,
        })
        .collect()
}

/// `n` increasing break angles of one turn (the pin's `circle_breaks`, counter-clockwise):
/// `angles` when they go round once in order, else from the first of them at the perimeter
/// `shares`, or evenly.
fn circle_breaks(n: usize, angles: &[f64], shares: &[f64]) -> Vec<f64> {
    if angles.len() == n
        && let Some(run) = one_turn(angles)
    {
        return run;
    }
    let start = angles
        .first()
        .copied()
        .filter(|a| a.is_finite())
        .unwrap_or(0.0);
    let usable = shares.len() == n
        && shares.first().is_some_and(|f| f.abs() < MIN_SWEEP)
        && shares
            .windows(2)
            .all(|w| matches!(w, [a, b] if b - a > MIN_SWEEP))
        && shares
            .last()
            .is_some_and(|f| f.is_finite() && *f < 1.0 - MIN_SWEEP);
    if usable {
        shares.iter().map(|f| start + TAU * f).collect()
    } else {
        (0..n).map(|i| start + TAU * i as f64 / n as f64).collect()
    }
}

/// `along` unwrapped into one increasing turn, or `None` when they do not go round once in
/// order.
fn one_turn(along: &[f64]) -> Option<Vec<f64>> {
    let mut out: Vec<f64> = Vec::with_capacity(along.len());
    for &x in along {
        if !x.is_finite() {
            return None;
        }
        let next = match out.last() {
            Some(&prev) => {
                let step = (x - prev).rem_euclid(TAU);
                if step <= MIN_SWEEP {
                    return None;
                }
                prev + step
            }
            None => x,
        };
        out.push(next);
    }
    let (first, last) = (*out.first()?, *out.last()?);
    (last - first < TAU - MIN_SWEEP).then_some(out)
}

#[cfg(test)]
mod tests {
    use scx_num::vector2d::{Point2, Vec2};

    use super::{Free, Piece, area_centroid};

    /// The 20 x 10 rectangle capped by a conic of weight `w` from `(0, 0)` over `(10, 20)` to
    /// `(20, 0)`, shifted by `by` (the pin's `conic_capped_rectangle`).
    fn conic_capped_rectangle(w: f64, by: Vec2) -> Vec<Piece> {
        let q = |x: f64, y: f64| Point2::new(x, y) + by;
        let line = |a: Point2, b: Point2| Piece::Line { a, b };
        let conic = Free::Rational {
            a: q(0.0, 0.0),
            apex: q(10.0, 20.0),
            b: q(20.0, 0.0),
            w,
        };
        vec![
            Piece::free(conic, q(0.0, 0.0), q(20.0, 0.0)),
            line(q(20.0, 0.0), q(20.0, -10.0)),
            line(q(20.0, -10.0), q(0.0, -10.0)),
            line(q(0.0, -10.0), q(0.0, 0.0)),
        ]
    }

    /// A conic loop far from the origin keeps its area and centre (the pin's
    /// `a_conic_loop_far_from_the_origin_keeps_its_area_centre`): the centre is the unshifted
    /// one plus the shift to within 1e-6 (the shift's own rounding, about 1e6 * 2e-16 per
    /// operation, with margin), and the area the unshifted one to within the same share.
    #[test]
    fn a_conic_loop_far_from_the_origin_keeps_its_area_and_centre() {
        let (area, near) = area_centroid(&conic_capped_rectangle(999.0, Vec2::ZERO));
        // The pin's centre of this loop, checked against its closed form in the pin.
        assert!(
            (near.x - 10.0).abs() < 1e-9 && (near.y - 0.833_273_297_235).abs() < 1e-9,
            "centre {near:?}"
        );
        let shift = Vec2::new(1e6, 1e6);
        let (far_area, far) = area_centroid(&conic_capped_rectangle(999.0, shift));
        assert!(
            (far - shift).distance(near) < 1e-6,
            "centre {far:?}, expected {:?}",
            near + shift
        );
        assert!(
            (far_area - area).abs() < 1e-6 * area.abs(),
            "{far_area} vs {area}"
        );
    }
}
