// Written for solidcorex. Apache-2.0.
//! The planar faces filling the gap between an open sweep's two cut runs at a corner next to
//! an arc piece (PF1536, KC-18 item 1 part b; the 12-06 ruling "KC-18 sheet corner next to an
//! arc").
//!
//! Each run's sheet is trimmed on the corner's mitre plane ([`cornered`](super::cornered)).
//! A point of the section at the joint standing `h` from the plane reaches it along a line or
//! a lead on one side and, where that side's piece is an arc, along the arc's walls on the
//! other: past the plane (`h > 0`) on the arriving piece, short of it (`h < 0`) on the
//! leaving one. The two runs' cut curves therefore share every point a line or a lead carries
//! to the plane on both sides, and part where an arc carries it, by about `h^2` over the
//! arc's radius. A point on the plane (`h = 0`, on the corner's axis) is on both curves as it
//! stands: the joint section crosses the plane there, and both runs' cuts pass from the arc's
//! walls to the lead's at that point, so it is a vertex of both.
//!
//! So the section is split where it crosses the plane, and each stretch an arc carries is one
//! gap, a face of the mitre plane bounded by the arriving run's cut edges over the stretch,
//! the leaving run's back, and, at a chain end, the straight edge between the two runs' ends
//! on the plane (both images found in closed form: a lead's by its line, an arc's by turning
//! the point about the arc's axis to the plane). The faces copy the runs' cut edges (curve,
//! interval, accuracy) and vertices, so the stitch joins them to the runs edge for edge: the
//! sheet is exact, never sewn over a gap.
//!
//! Where a stretch meets the plane at a point inside the section's segment, the two cut
//! curves leave that point along one tangent (they differ by `h^2`), so the face has a cusp
//! there, as the solid's union of the runs does (SG1-1).
//!
//! Each segment's stretches are their own faces, ending at its vertices like chain ends: a
//! segment whose two cuts lie on one line of the plane (a side along the corner's axis,
//! whose points the two runs carry to that one line) parts with no area and adds no face, so
//! a gap never doubles back along such a side. A closed chain's cut is a loop: a stretch is
//! taken the way round it that passes the stretch's middle, through the loop's start where
//! it does (PF1536 remainder, kc-make5).
//!
//! At a peak of the chain the two cuts can cross: an arc carries the peak nearer to the path than
//! the lead does, and its one cut runs over the other's next segment. The faces of the two
//! segments would both cover what lies between the peaks and the crossing. They end at the
//! crossing instead: both cuts are split there, each face runs on past its own cut's peak
//! to that vertex, and the straight edge between the peaks goes ([`Crossed`]). Each cut edge
//! bounds one face still, so the sheet stays joined. The two faces share the crossing alone, as
//! the region between two curves that cross does. So do the faces on both sides of the path where one
//! segment passes it on a plane that leans further than the corner's own.
//!
//! Where the section crosses the plane: a line's, circle's or ellipse's crossings in closed
//! form, a cubic's, Bézier's or hyperbola's certified ([`scx_planar::crossings`] against the
//! plane's trace line, kc-make6), so a stretch never hides a crossing its ends do not show.
//!
//! A chain tilted from the path (kc-make7) is turned through the corner, so the sections
//! arriving at and leaving the joint cross the plane in different points. The side without
//! an arc carries every point to one trace on the plane along its lines and lead (as at a
//! corner of lines, the reflection in the plane taking one side's lines onto the other's),
//! so the two cuts share the points where the arc's side's section crosses the plane: the
//! stretches are taken on that section ([`Corner::carrier`]). Between two arcs (kc-make9)
//! each side carries a point by its arc only where its own section stands past the plane,
//! else by its lead, and the two leads carry every point to one trace, so the section is
//! split at both sections' crossings ([`Corner::stretches_between_arcs`]).
//!
//! Where the plane cuts a run's walls out to the open path's end and back in (a stretch whose
//! image on the line side lies past the path's start for part of its length, kc-make9), the
//! run keeps the island between its free rim and the plane (the trim keeps what each chain
//! vertex on the rim picks, on the plane's kept side), its cut is two paths each ending on
//! the rim, and the gap face runs from one to the other along the line the rim's plane and
//! the mitre plane share: a straight free edge of the sheet.
//!
//! What is refused ([`Unsupported::CornerOnArc`]): crossings the certified arithmetic leaves
//! undecided (a cluster the resolution does not separate, a stretch on the plane), a cut end
//! or crossing that is not a vertex of the run's cut (as where a chain end's image on the
//! line side runs past the path's end), a cut of more than two paths, an arc that does not
//! carry its point to the plane within its own turn; and a chain so narrow that the arc carries it
//! past its own width, whose cuts lie beside each other and never cross ([`overlaps`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, SplitError, VertexId};
use scx_curve::{Curve, CurveError, Line, Meeting};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::Recorded;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{CrossError, Curve2, Segment};
use scx_surface::frames::Rotation;
use scx_surface::{Plane, Surface};

use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};

/// An arc piece next to the corner: its centre, unit axis and signed turn.
pub(super) type ArcPiece = (Point3, UnitVec3, f64);

/// One side of the corner: the section's place at the joint (its axes), the unit tangent
/// there and the arc piece on that side, if one.
#[derive(Clone, Copy)]
pub(super) struct Side {
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    pub(super) tangent: Vec3,
    pub(super) arc: Option<ArcPiece>,
    /// The free rim at that side's run's far end, where it ends the open path (the arriving
    /// run's start, the leaving run's end), past which its sheet does not go.
    pub(super) rim: Option<Rim>,
}

/// A run's free rim: the section's place at the path's end (a point and its axes) and its
/// plane's normal facing the run (kc-make8, kc-make9).
#[derive(Clone, Copy)]
pub(super) struct Rim {
    pub(super) at: Point3,
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    pub(super) inward: Vec3,
}

/// A cut corner whose runs part: the joint, the mitre plane's unit normal (along the leaving
/// run), the chain and the two sides.
pub(super) struct Corner<'a> {
    pub(super) number: usize,
    pub(super) at: Point3,
    pub(super) normal: Vec3,
    pub(super) chain: &'a [Segment],
    pub(super) arriving: Side,
    pub(super) leaving: Side,
    /// Whether the section is tilted from the path (kc-make7): turned through the corner, so
    /// the arriving and leaving sections at the joint stand differently to the plane.
    pub(super) tilted: bool,
    pub(super) zone: f64,
}

/// A stretch of the section between two [`End`]s, the side of the plane it lies on and a
/// profile point inside it.
#[derive(Clone, Copy, Debug)]
struct Stretch {
    from: End,
    to: End,
    side: i8,
    mid: Point2,
    /// The segment of the chain it lies on (a gap between two arcs may run on into the next).
    seg: usize,
}

/// Where a stretch of the chain ends: a chain end (first or last) or a crossing of the
/// plane, as a point of the profile.
#[derive(Clone, Copy, Debug)]
enum End {
    Chain(Point2),
    Crossing(Point2),
}

impl Corner<'_> {
    fn refused(&self) -> MakeError {
        MakeError::Unsupported(Unsupported::CornerOnArc {
            corner: self.number,
        })
    }

    /// The section at the joint whose heights decide the stretches (its axes) and the sign
    /// that makes a height past zero mean an arc carries the point: the arriving section as
    /// it stands. A tilted section (kc-make7) is turned through the corner, so the arriving
    /// and leaving sections cross the plane in different points, and the two runs' cuts
    /// share the points where the arc's side's section crosses it (the other side's lines and
    /// lead carry every point to the one trace, as at a corner of lines): there the leaving
    /// section where the arc leaves, its heights negated (short of the plane is where the
    /// leaving arc carries a point to it). Two arcs at a tilted corner take their own route
    /// ([`Corner::stretches_between_arcs`]).
    fn carrier(&self) -> (Vec3, Vec3, f64) {
        if self.tilted && self.arriving.arc.is_none() {
            (self.leaving.x, self.leaving.y, -1.0)
        } else {
            (self.arriving.x, self.arriving.y, 1.0)
        }
    }

    /// The height of profile point `p` above the plane (along its normal) on the carrying
    /// section ([`Corner::carrier`]).
    fn height(&self, p: Point2) -> f64 {
        let (x, y, sign) = self.carrier();
        sign * (x * p.x + y * p.y).dot(self.normal)
    }

    /// The section's stretches between its ends and its crossings of the plane, each with the
    /// side of the plane it lies on (`1` past it, `-1` short of it, `0` on it) and a point of
    /// the profile inside it.
    fn stretches(&self, cx: &mut Cx<'_>) -> Result<Vec<Stretch>, MakeError> {
        if self.two_arcs() {
            return self.stretches_between_arcs(cx);
        }
        let (x, y, sign) = self.carrier();
        let d = (sign * x.dot(self.normal), sign * y.dot(self.normal));
        let first = self
            .chain
            .first()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let last = self
            .chain
            .last()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        // (segment, parameter, end)
        let mut events = vec![(0usize, 0.0, End::Chain(first.start()))];
        for (i, s) in self.chain.iter().enumerate() {
            // each segment's stretch is its own (module docs): its walls' cuts part or meet
            // on their own, and a segment whose cuts lie on one line adds no face
            if i > 0 {
                events.push((i, 0.0, End::Chain(s.start())));
            }
            for t in self.crossings(s, d, cx)? {
                events.push((i, t, End::Crossing(s.point_at(t))));
            }
        }
        events.push((self.chain.len() - 1, 1.0, End::Chain(last.end())));
        let mut out = Vec::with_capacity(events.len());
        for w in events.windows(2) {
            let &[(i, s, a), (j, t, b)] = w else { continue };
            // the side at the stretch's middle: the middle of its first segment's piece
            let (k, m) = if i == j {
                (i, 0.5 * (s + t))
            } else {
                (i, 0.5 * (s + 1.0))
            };
            let seg = self
                .chain
                .get(k)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let mid = seg.point_at(m);
            let h = self.height(mid);
            let side = if h > self.zone {
                1
            } else if h < -self.zone {
                -1
            } else {
                0
            };
            out.push(Stretch {
                from: a,
                to: b,
                side,
                mid,
                seg: k,
            });
        }
        Ok(out)
    }

    /// Whether the corner is tilted and between two arcs (kc-make9): each side's own section
    /// decides where its arc carries a point ([`Corner::reach`]).
    fn two_arcs(&self) -> bool {
        self.tilted && self.arriving.arc.is_some() && self.leaving.arc.is_some()
    }

    /// The heights over the plane of profile point `p` on the two sections at a tilted corner
    /// between two arcs, each signed so that past zero means that side's arc carries it to
    /// the plane: the arriving section's as it stands, the leaving one's negated.
    fn heights(&self, p: Point2) -> (f64, f64) {
        let h = |s: &Side| (s.x * p.x + s.y * p.y).dot(self.normal);
        (h(&self.arriving), -h(&self.leaving))
    }

    /// [`Corner::stretches`] at a tilted corner between two arcs (kc-make9). The two sections
    /// cross the plane in different points, and a point reaches it on each side along that
    /// side's arc where its own height is past zero, else along its lead. The two leads carry
    /// every point to one trace (the reflection in the plane takes one lead onto the other
    /// side's, turned through the corner), so the cuts share the points both reach by their
    /// leads and part where either side's arc carries one. The section is split at both
    /// sections' crossings; a stretch is past the plane (a gap) where either height is, short
    /// of it where both are, and gaps meeting at a crossing inside a segment are one (the
    /// cuts do not meet there: one side turns from its arc to its lead at its own cut's
    /// vertex, the other carries on along its arc).
    fn stretches_between_arcs(&self, cx: &mut Cx<'_>) -> Result<Vec<Stretch>, MakeError> {
        let n = self.normal;
        let (a, b) = (&self.arriving, &self.leaving);
        let da = (a.x.dot(n), a.y.dot(n));
        let db = (-b.x.dot(n), -b.y.dot(n));
        let first = self
            .chain
            .first()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let last = self
            .chain
            .last()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let mut events = vec![(0usize, 0.0, End::Chain(first.start()))];
        for (i, s) in self.chain.iter().enumerate() {
            if i > 0 {
                events.push((i, 0.0, End::Chain(s.start())));
            }
            let mut ts = self.crossings(s, da, cx)?;
            ts.extend(self.crossings(s, db, cx)?);
            ts.sort_by(f64::total_cmp);
            ts.dedup_by(|x, y| s.point_at(*x).distance(s.point_at(*y)) <= self.zone);
            for t in ts {
                events.push((i, t, End::Crossing(s.point_at(t))));
            }
        }
        events.push((self.chain.len() - 1, 1.0, End::Chain(last.end())));
        let mut out: Vec<Stretch> = Vec::with_capacity(events.len());
        for w in events.windows(2) {
            let &[(i, s, from), (j, t, to)] = w else {
                continue;
            };
            let (k, m) = if i == j {
                (i, 0.5 * (s + t))
            } else {
                (i, 0.5 * (s + 1.0))
            };
            let seg = self
                .chain
                .get(k)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let mid = seg.point_at(m);
            let (ha, hb) = self.heights(mid);
            let side = if ha > self.zone || hb > self.zone {
                1
            } else if ha < -self.zone && hb < -self.zone {
                -1
            } else {
                0
            };
            match out.last_mut() {
                Some(prev) if side > 0 && prev.side > 0 && matches!(from, End::Crossing(_)) => {
                    prev.to = to;
                }
                _ => out.push(Stretch {
                    from,
                    to,
                    side,
                    mid,
                    seg: k,
                }),
            }
        }
        Ok(out)
    }

    /// Where the point `p` of the section reaches the plane on the arriving run (`arriving`)
    /// or the leaving one: [`Corner::image`] on that side's piece, except at a tilted corner
    /// between two arcs, where a side's arc carries `p` only where that side's own height is
    /// past the plane ([`Corner::heights`]) and its lead does otherwise (kc-make9).
    fn reach(&self, p: Point2, arriving: bool) -> Option<Point3> {
        let side = if arriving {
            &self.arriving
        } else {
            &self.leaving
        };
        let arc = if self.two_arcs() {
            let (ha, hb) = self.heights(p);
            side.arc
                .filter(|_| (if arriving { ha } else { hb }) > self.zone)
        } else {
            side.arc
        };
        self.image(side, p, arc, arriving)
    }

    /// Where segment `s` crosses the plane, by its parameter ([`Segment::point_at`]), strictly
    /// inside it and in order; `d` the plane normal's profile components, so the plane's trace
    /// on the profile is the line `p . d = 0`. A line's crossing is linear; a circle's or an
    /// ellipse's, the angles where it meets the line ([`conic_crossings`]); a Bézier's or a
    /// hyperbola's, its certified crossings of the line ([`scx_planar::crossings`], kc-make6),
    /// refused where they are undecided (a cluster of crossings the resolution does not
    /// separate, or a stretch lying on the line).
    fn crossings(
        &self,
        s: &Segment,
        d: (f64, f64),
        cx: &mut Cx<'_>,
    ) -> Result<Vec<f64>, MakeError> {
        let h = |p: Point2| p.x * d.0 + p.y * d.1;
        let hv = |v: Vec2| v.x * d.0 + v.y * d.1;
        let perp = |v: Vec2| Vec2::new(-v.y, v.x);
        let inside = |t: f64| t > 0.0 && t < 1.0;
        let ts = match *s {
            Segment::Line { start, end } => {
                let (h0, h1) = (h(start), h(end));
                return Ok(if (h0 > 0.0 && h1 < 0.0) || (h0 < 0.0 && h1 > 0.0) {
                    let t = h0 / (h0 - h1);
                    if inside(t) { vec![t] } else { Vec::new() }
                } else {
                    Vec::new()
                });
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                // the arc as `centre + a cos phi + perp(a) sin phi` from `phi = 0` at its start
                let a = start - centre;
                let a0 = fmath::atan2(a.y, a.x);
                let a1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
                let tau = core::f64::consts::TAU;
                let sweep = match sense {
                    Sense::Forward => (a1 - a0).rem_euclid(tau),
                    Sense::Reversed => -(a0 - a1).rem_euclid(tau),
                };
                conic_crossings(h(centre), hv(a), hv(perp(a)), 0.0, sweep)
            }
            Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let a = seam.as_vec() * radius;
                let sweep = sense.sign() * core::f64::consts::TAU;
                conic_crossings(h(centre), hv(a), hv(perp(a)), 0.0, sweep)
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let (p0, sweep) = s
                    .ellipse_angles()
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                conic_crossings(h(centre), hv(major), hv(perp(major) * ratio), p0, sweep)
            }
            _ => self.certified_crossings(s, d, cx)?,
        };
        let mut ts: Vec<f64> = ts.into_iter().filter(|&t| inside(t)).collect();
        ts.sort_by(f64::total_cmp);
        // two roots one point apart within the zone (a tangency's double root) are one
        ts.dedup_by(|a, b| s.point_at(*a).distance(s.point_at(*b)) <= self.zone);
        Ok(ts)
    }

    /// The crossings of the trace line `p . d = 0` by a segment with no closed form (a cubic,
    /// a Bézier, a hyperbola arc), by [`scx_planar::crossings`] against the stretch of the line
    /// spanning the segment's control points (the segment lies in their hull): each meet's
    /// parameter, the middle of its bracket. A meet the arithmetic does not settle (a cluster
    /// whose count is not exact), a stretch lying on the line, or a range the method leaves
    /// undecided or pending is [`Unsupported::CornerOnArc`]; nothing is guessed. A spent
    /// budget and a stop pass through typed, and numbers the method cannot take (not finite,
    /// out of range, degenerate) are [`Refusal::MitreCrossing`].
    fn certified_crossings(
        &self,
        s: &Segment,
        d: (f64, f64),
        cx: &mut Cx<'_>,
    ) -> Result<Vec<f64>, MakeError> {
        let curve = match *s {
            Segment::Cubic { start, c1, c2, end } => Curve2::Bezier {
                points: vec![start, c1, c2, end],
                weights: vec![1.0; 4],
            },
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => Curve2::Conic {
                start,
                apex,
                end,
                weight,
            },
            Segment::Bezier(b) => Curve2::Bezier {
                points: b.controls().to_vec(),
                weights: vec![1.0; b.controls().len()],
            },
            _ => return Err(self.refused()),
        };
        let controls: &[Point2] = match &curve {
            Curve2::Bezier { points, .. } => points,
            Curve2::Conic {
                start, apex, end, ..
            } => &[*start, *apex, *end],
            _ => return Err(self.refused()),
        };
        // the trace line through the profile's origin, past the hull's farthest point
        let rho = fmath::hypot(d.0, d.1);
        if rho <= 0.0 {
            return Ok(Vec::new());
        }
        let reach = controls
            .iter()
            .map(|p| fmath::hypot(p.x, p.y))
            .fold(0.0, f64::max)
            .max(self.zone);
        let along = Vec2::new(-d.1 / rho, d.0 / rho) * (2.0 * reach);
        let line = Curve2::Line {
            start: Point2::ORIGIN - along,
            end: Point2::ORIGIN + along,
        };
        let mut budget = cx.budget();
        let input = |cause| {
            MakeError::Refused(Refusal::MitreCrossing {
                corner: self.number,
                cause,
            })
        };
        // the input causes are named, not left to the arm a non-exhaustive enum needs
        #[allow(clippy::match_same_arms)]
        let found =
            match scx_planar::crossings(&curve, &line, cx.doc.resolution(), &mut budget, cx.stop) {
                Ok(f) => f,
                Err(CrossError::Stopped(e)) => return Err(e.into()),
                Err(CrossError::Exhausted(e)) => {
                    return Err(MakeError::Defect(Defect::Curve(CurveError::Exhausted(e))));
                }
                // what the certified arithmetic leaves open: the documented refusal
                Err(CrossError::Undecided { .. } | CrossError::Pending(_)) => {
                    return Err(self.refused());
                }
                // the segment's numbers, carried typed
                Err(
                    cause @ (CrossError::NotFinite { .. }
                    | CrossError::OutOfRange { .. }
                    | CrossError::Degenerate { .. }),
                ) => return Err(input(cause)),
                // a cause scx-planar adds later (the enum is non-exhaustive), carried typed too
                Err(cause) => return Err(input(cause)),
            };
        if !found.overlaps.is_empty() || found.meets.iter().any(|m| !m.exact) {
            return Err(self.refused());
        }
        Ok(found
            .meets
            .iter()
            .map(|m| 0.5 * (m.a[0] + m.a[1]))
            .collect())
    }

    /// The exact cut on the plane of an arc run's wall over a profile line along `d` from `p`
    /// to `q` (where the run reaches the plane at the stretch's ends): the line through them, where
    /// the wall is ruled the plane's way. A profile line along the arc's axis turns into a
    /// cylinder about it, which a plane holding the axis's direction cuts in its rulings,
    /// lines along the axis; a profile line square to the axis turns within one plane square to
    /// it, which the plane cuts in a line. Either way the cut is the line through `p` and `q`,
    /// exactly. Each test is to the zone (the line's drift off the axis's direction, or along
    /// it, over its length; the plane's tilt to the axis over the line's length). `None` for a
    /// side with no arc or a line neither way.
    fn ruling(&self, side: &Side, d: Vec2, [p, q]: [Point3; 2]) -> Option<Curve> {
        let (_, axis, _) = side.arc?;
        let k = axis.as_vec();
        let along = side.x * d.x + side.y * d.y;
        let len = along.length();
        let off = along.cross(k).length();
        let rise = along.dot(k).abs();
        let parallel = off <= self.zone && k.dot(self.normal).abs() * len <= self.zone;
        if !(parallel || rise <= self.zone) {
            return None;
        }
        Line::through(p, q).ok().map(Curve::Line)
    }

    /// The side whose lead carries a point where the runs meet ([`Corner::lead_image`]).
    fn lead(&self) -> &Side {
        match (self.arriving.arc, self.leaving.arc) {
            (Some(_), None) => &self.leaving,
            _ => &self.arriving,
        }
    }

    /// The exact curve on the plane where the runs meet along segment `s`: the segment carried
    /// to the plane along a lead, an affine map of the profile (each point moved along the
    /// lead's tangent by its height over the plane), so a line's image is a line and any other
    /// segment's its exact NURBS form with each control point carried (the knots and weights
    /// kept). The lead is the side without an arc piece, or the arriving one where neither or
    /// both have one: where the runs meet both carry the point to one place of the plane
    /// ([`Corner::stretches`]), and a lead's carry is affine. `None` for a whole circle (not
    /// taken here) or a lead along the plane.
    fn lead_image(&self, s: &Segment) -> Option<Curve> {
        let side = self.lead();
        let along = side.tangent.dot(self.normal);
        if along == 0.0 || !along.is_finite() {
            return None;
        }
        let image = |p: Point2| {
            let q = self.at + side.x * p.x + side.y * p.y;
            q - side.tangent * ((q - self.at).dot(self.normal) / along)
        };
        let at = scx_planar::SegmentRef {
            in_loop: scx_planar::LoopId::Outer,
            segment: 0,
        };
        match *s {
            Segment::Line { start, end } => Line::through(image(start), image(end))
                .ok()
                .map(Curve::Line),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => crate::screw::arc_nurbs(centre, start, end, sense, &image)
                .ok()
                .map(|n| Curve::Nurbs(std::sync::Arc::new(n))),
            Segment::Circle { .. } => None,
            _ => crate::extrude::segment_nurbs(s, &|p| image(p).to_array(), at)
                .ok()
                .map(|n| Curve::Nurbs(std::sync::Arc::new(n))),
        }
    }

    /// Where the point `p` of the section on `side` reaches the plane: along the side's tangent
    /// where `arc` is `None` (a line or a lead), else turned about the arc's axis, back along
    /// it on the arriving side (`back`), on along it on the leaving one, within its turn.
    fn image(&self, side: &Side, p: Point2, arc: Option<ArcPiece>, back: bool) -> Option<Point3> {
        let q = self.at + side.x * p.x + side.y * p.y;
        let h = (q - self.at).dot(self.normal);
        match arc {
            None => {
                let along = side.tangent.dot(self.normal);
                (along.abs() > 0.0).then(|| q - side.tangent * (h / along))
            }
            Some((centre, axis, angle)) => {
                let k = axis.as_vec();
                let v = q - centre;
                let kv = k.dot(v);
                let perp = v - k * kv;
                let sign = if (angle < 0.0) == back { 1.0 } else { -1.0 };
                // (centre + turn(sign phi) v - at) . normal = g + a cos phi + sign b sin phi
                let a = perp.dot(self.normal);
                let b = sign * k.cross(v).dot(self.normal);
                let g = (centre - self.at).dot(self.normal) + kv * k.dot(self.normal);
                let rho = fmath::hypot(a, b);
                if rho <= 0.0 {
                    return None;
                }
                let c = -g / rho;
                if !(-1.0..=1.0).contains(&c) {
                    return None;
                }
                let psi = fmath::atan2(b, a);
                let spread = fmath::acos(c);
                let tau = core::f64::consts::TAU;
                let phi = [psi + spread, psi - spread]
                    .iter()
                    .map(|&t| t.rem_euclid(tau))
                    .filter(|&t| t > 0.0 && t <= angle.abs())
                    .min_by(f64::total_cmp)?;
                Some(centre + Rotation::about(axis, sign * phi).apply(v))
            }
        }
    }
}

/// The parameters in `[0, 1]` where the conic arc `centre + a cos phi + b sin phi`, `phi`
/// from `p0` over the signed `sweep`, meets the line `p . d = 0`, given its heights `hc`,
/// `ha`, `hb` (the centre's and the axes' components along `d`): the angles where
/// `hc + ha cos phi + hb sin phi` is zero, in closed form. Unsorted; a tangency gives its
/// double root twice.
pub(super) fn conic_crossings(hc: f64, ha: f64, hb: f64, p0: f64, sweep: f64) -> Vec<f64> {
    let rho = fmath::hypot(ha, hb);
    if sweep == 0.0 || rho <= 0.0 {
        return Vec::new();
    }
    let c = -hc / rho;
    if !(-1.0..=1.0).contains(&c) {
        return Vec::new();
    }
    let psi = fmath::atan2(hb, ha);
    let spread = fmath::acos(c);
    let tau = core::f64::consts::TAU;
    [psi + spread, psi - spread]
        .iter()
        .map(|&phi| {
            let along = if sweep > 0.0 {
                (phi - p0).rem_euclid(tau)
            } else {
                (p0 - phi).rem_euclid(tau)
            };
            along / sweep.abs()
        })
        .collect()
}

/// A run's cut on the plane: its free edges lying on it, in order along the path they make
/// from one end to the other.
struct Cut<'b> {
    body: &'b Brep,
    path: Vec<(EdgeId, Sense)>,
    /// Whether the path closes on itself (a closed chain's cut).
    closed: bool,
    /// The largest accuracy of its edges and vertices, with the zone: how near a point must
    /// be to lie on it.
    tol: f64,
}

/// A piece of a cut edge as a gap face copies it: its ends (point and accuracy), the edge's
/// curve over the piece's interval, run in `sense`, and the edge's accuracy.
#[derive(Clone)]
struct Copied {
    edge: EdgeId,
    start: (Point3, Option<Recorded>),
    end: (Point3, Option<Recorded>),
    curve: Curve,
    interval: Extent1d,
    sense: Sense,
    accuracy: Option<Recorded>,
}

impl Copied {
    fn reversed(self) -> Self {
        Self {
            start: self.end,
            end: self.start,
            sense: flip(self.sense),
            ..self
        }
    }
}

/// Where a point lies on a cut ([`Cut::foot`]): its place along the path (as
/// [`Cut::locate`] gives it), the edge and the parameter of its curve there, and whether
/// that is inside the edge, farther than the cut's tolerance from both its vertices (so the
/// point is not a vertex of the cut).
#[derive(Clone, Copy, Debug)]
struct Foot {
    at: f64,
    edge: EdgeId,
    t: f64,
    inner: bool,
}

impl<'b> Cut<'b> {
    /// The cut of `body` on `c`'s plane; `None` where its free edges on the plane are not
    /// one path, open or closed, or two open paths that each end on the run's free `rim`
    /// (kc-make9): the plane cuts the walls out to the rim and back, and the path runs from
    /// one to the other across the rim, where the gap face closes along the line the rim's
    /// plane and the mitre plane share ([`lens`] puts a straight edge where pieces part).
    fn of(body: &'b Brep, c: &Corner<'_>, rim: Option<Rim>) -> Option<Self> {
        let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
        let on = |p: Point3, acc: f64| (p - c.at).dot(c.normal).abs() <= c.zone + acc;
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        let mut tol = c.zone;
        for e in body.edges() {
            if e.uses().len() != 1 {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let acc = mm(e.accuracy());
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            let (s, t) = (e.start(), e.end());
            if on(s.point(), acc) && on(t.point(), acc) && on(mid, acc) {
                at.entry(s.id()).or_default().push(e.id());
                at.entry(t.id()).or_default().push(e.id());
                tol = tol.max(c.zone + acc + mm(s.accuracy()).max(mm(t.accuracy())));
            }
        }
        // the path from vertex `v` along edge `e`, to its other end or round to `v`
        let walk = |first: VertexId, e: EdgeId| -> Option<(Vec<(EdgeId, Sense)>, VertexId)> {
            let mut path = Vec::new();
            let (mut v, mut e) = (first, e);
            loop {
                let edge = body.edge(e)?;
                let (s, t) = (edge.start().id(), edge.end().id());
                let (sense, next) = if s == v {
                    (Sense::Forward, t)
                } else {
                    (Sense::Reversed, s)
                };
                path.push((e, sense));
                if next == first {
                    return Some((path, next));
                }
                match at.get(&next)?.iter().find(|&&f| f != e) {
                    Some(&f) if path.len() < at.len() => (v, e) = (next, f),
                    Some(_) => return None,
                    None => return Some((path, next)),
                }
            }
        };
        let ends: Vec<(VertexId, EdgeId)> = at
            .iter()
            .filter_map(|(&v, es)| match es.as_slice() {
                [e] => Some((v, *e)),
                _ => None,
            })
            .collect();
        let closed = ends.is_empty();
        let path = match ends.as_slice() {
            [] => {
                let (&first, edges) = at.iter().next()?;
                walk(first, *edges.first()?)?.0
            }
            [(v, e), ..] if ends.len() == 2 => walk(*v, *e)?.0,
            [_, _, _, _] => {
                // two open paths, each with one end on the rim: run the first to its rim
                // end, then the second from its rim end
                let rim = rim?;
                let on_rim = |v: VertexId| {
                    body.vertex(v)
                        .is_some_and(|v| (v.point() - rim.at).dot(rim.inward).abs() <= tol)
                };
                let (off, onr): (Vec<_>, Vec<_>) = ends.iter().partition(|(v, _)| !on_rim(*v));
                let ([(a, ea), (b, eb)], [_, _]) = (off.as_slice(), onr.as_slice()) else {
                    return None;
                };
                let (mut first, last) = (walk(*a, *ea)?, walk(*b, *eb)?);
                if !on_rim(first.1) || !on_rim(last.1) || first.1 == last.1 {
                    return None;
                }
                first
                    .0
                    .extend(last.0.into_iter().rev().map(|(e, s)| (e, flip(s))));
                first.0
            }
            _ => return None,
        };
        // every cut edge on the path
        (2 * path.len() == at.values().map(Vec::len).sum::<usize>()).then_some(Self {
            body,
            path,
            closed,
            tol,
        })
    }

    /// Where `p` lies along the path, within the cut's tolerance: `i + u` for the point a
    /// fraction `u` along its `i`th edge as the path runs; `None` off the path.
    fn locate(&self, p: Point3, cx: &mut Cx<'_>) -> Result<Option<f64>, MakeError> {
        Ok(self.foot(p, cx)?.map(|f| f.at))
    }

    /// The nearest point of the path to `p`, within the cut's tolerance ([`Foot`]); `None`
    /// off the path.
    fn foot(&self, p: Point3, cx: &mut Cx<'_>) -> Result<Option<Foot>, MakeError> {
        let mut budget = cx.budget();
        let mut best: Option<(f64, Foot)> = None;
        for (i, &(e, sense)) in self.path.iter().enumerate() {
            let Some(edge) = self.body.edge(e) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let span = interval.max() - interval.min();
            if span <= 0.0 {
                continue;
            }
            // the nearest point of the edge itself: the foot inside its interval, else the
            // nearer end (an outside foot of a line's or a conic's lies off the edge)
            let (distance, t) =
                match curve.invert_within(p, Some(interval), &mut budget, cx.stop)? {
                    Inversion::Inside(f) => (f.distance, f.at),
                    Inversion::Outside(_) => {
                        let (lo, hi) = (interval.min(), interval.max());
                        let (dl, dh) = (curve.point(lo).distance(p), curve.point(hi).distance(p));
                        if dl <= dh { (dl, lo) } else { (dh, hi) }
                    }
                };
            if distance > self.tol {
                continue;
            }
            let u = ((t - interval.min()) / span).clamp(0.0, 1.0);
            let u = match sense {
                Sense::Forward => u,
                Sense::Reversed => 1.0 - u,
            };
            #[allow(clippy::cast_precision_loss)]
            let at = i as f64 + u;
            let q = curve.point(t);
            let inner = t > interval.min()
                && t < interval.max()
                && q.distance(edge.start().point()) > self.tol
                && q.distance(edge.end().point()) > self.tol;
            if best.as_ref().is_none_or(|(d, _)| distance < *d) {
                best = Some((
                    distance,
                    Foot {
                        at,
                        edge: e,
                        t,
                        inner,
                    },
                ));
            }
        }
        Ok(best.map(|(_, f)| f))
    }

    /// The pieces of the path from position `from` to `to` that pass `mid`: on an open path
    /// [`Self::between`]; on a closed one the way round from `from` to `to` that passes
    /// `mid`, through the path's start where that way does.
    fn around(&self, from: f64, mid: f64, to: f64) -> Result<Vec<Copied>, MakeError> {
        if !self.closed {
            return self.between(from, to);
        }
        #[allow(clippy::cast_precision_loss)]
        let n = self.path.len() as f64;
        let wrap = |x: f64| {
            let x = x.rem_euclid(n);
            if x >= n { 0.0 } else { x }
        };
        let (from, mid, to) = (wrap(from), wrap(mid), wrap(to));
        let up = (mid - from).rem_euclid(n) < (to - from).rem_euclid(n);
        let mut out = match (up, from <= to) {
            (true, true) | (false, false) => return self.between(from, to),
            (true, false) => self.between(from, n)?,
            (false, true) => self.between(from, 0.0)?,
        };
        out.extend(self.between(if up { 0.0 } else { n }, to)?);
        Ok(out)
    }

    /// The pieces of the path from position `from` to `to` (as [`Self::locate`] gives them),
    /// in the order and sense run that way. A position within the zone of a vertex is
    /// taken at the vertex.
    fn between(&self, from: f64, to: f64) -> Result<Vec<Copied>, MakeError> {
        let defect = || MakeError::Defect(Defect::Interval);
        let (lo, hi) = if from <= to { (from, to) } else { (to, from) };
        let mut out = Vec::new();
        for (i, &(e, sense)) in self.path.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let (a, b) = ((lo - i as f64).max(0.0), (hi - i as f64).min(1.0));
            if b <= a {
                continue;
            }
            let edge = self.body.edge(e).ok_or_else(defect)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(defect());
            };
            let span = interval.max() - interval.min();
            // a fraction along the path's run to the curve's parameter, not past the edge's own by a rounding:
            // the curve may end there
            let param = |u: f64| {
                let t = match sense {
                    Sense::Forward => interval.min() + u * span,
                    Sense::Reversed => interval.max() - u * span,
                };
                t.clamp(interval.min(), interval.max())
            };
            let acc = edge.accuracy().copied();
            let (v0, v1) = match sense {
                Sense::Forward => (edge.start(), edge.end()),
                Sense::Reversed => (edge.end(), edge.start()),
            };
            let near = |u: f64| -> bool {
                curve.point(param(u)).distance(curve.point(param(0.0))) <= self.tol
                    || curve.point(param(u)).distance(curve.point(param(1.0))) <= self.tol
            };
            let end_at = |u: f64| -> (Point3, Option<Recorded>) {
                if u <= 0.0 || (near(u) && curve.point(param(u)).distance(v0.point()) <= self.tol) {
                    (v0.point(), v0.accuracy().copied())
                } else if u >= 1.0 || near(u) {
                    (v1.point(), v1.accuracy().copied())
                } else {
                    (curve.point(param(u)), acc)
                }
            };
            let (start, end) = (end_at(a), end_at(b));
            if start.0.distance(end.0) <= self.tol {
                continue;
            }
            let ta = if start.0 == v0.point() {
                param(0.0)
            } else {
                param(a)
            };
            let tb = if end.0 == v1.point() {
                param(1.0)
            } else {
                param(b)
            };
            let (t0, t1) = if ta <= tb { (ta, tb) } else { (tb, ta) };
            out.push(Copied {
                edge: e,
                start,
                end,
                curve: curve.clone(),
                interval: Extent1d::new(t0, t1).ok_or_else(defect)?,
                sense,
                accuracy: acc,
            });
        }
        if from > to {
            out.reverse();
            out = out.into_iter().map(Copied::reversed).collect();
        }
        Ok(out)
    }
}

/// The gap faces at corner `c` and the runs' sheets they meet ([`filled`]): `arriving` and
/// `leaving` are the runs' sheets with their cut edges split where a gap ends inside one
/// (`None`: unchanged).
pub(super) struct Filled {
    pub(super) faces: Vec<Brep>,
    pub(super) arriving: Option<Brep>,
    pub(super) leaving: Option<Brep>,
    /// Whether the two cuts may cross where it is not decided: the faces are made as if they
    /// did not.
    pub(super) undecided: bool,
    /// The refusal of faces that lie over each other, for the caller to give once the sheet's own walls
    /// are asked whether they cross: that says more, and where.
    pub(super) overlap: Option<MakeError>,
}

/// A stretch the runs part over and where each reaches the plane at its ends.
struct Gap {
    stretch: Stretch,
    arriving: [Point3; 2],
    leaving: [Point3; 2],
    /// Whether the next gap goes on from this one's end, a vertex of the chain off the plane.
    goes_on: bool,
}

/// The two runs' cuts over one gap, both the way the chain runs.
struct Runs {
    arriving: Vec<Copied>,
    leaving: Vec<Copied>,
}

/// Where the arriving run's cut over one gap meets the leaving run's over another one of
/// the same row: the gap and the point on each.
#[derive(Clone, Copy)]
struct Crossed {
    arriving: (usize, Point3),
    leaving: (usize, Point3),
}

/// The gap faces at corner `c` between the arriving run's cut sheet `a` and the leaving
/// run's `b`, each a sheet of its own (module docs). A gap's end that falls inside a run's
/// cut edge (not one of its vertices: a crossing where that run's walls carry on across
/// the plane in one face, as a lead and a line piece do) splits that edge there first, at
/// its curve's foot of the point, so the gap face meets the run edge for edge (kc-make6).
pub(super) fn filled(
    c: &Corner<'_>,
    a: &Brep,
    b: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Filled, MakeError> {
    let stretches = c.stretches(cx)?;
    // a point past the plane reaches it on each run's piece at the corner (the arriving run's
    // before the joint, the leaving run's after it); one short of it, on both runs' leads.
    // So the runs part past the plane, where either piece is an arc.
    let gap = |side: i8| side > 0 && (c.arriving.arc.is_some() || c.leaving.arc.is_some());
    let (Some(cut_a), Some(cut_b)) = (Cut::of(a, c, c.arriving.rim), Cut::of(b, c, c.leaving.rim))
    else {
        return Err(c.refused());
    };
    // a vertex on the plane is a crossing like any other (between two arcs a chain end
    // is taken on each side as it reaches the plane, and the faces join images that meet)
    let crossing = |e: End| match e {
        End::Chain(p) if !c.two_arcs() && c.height(p).abs() <= c.zone => End::Crossing(p),
        e => e,
    };
    // where each run reaches the plane at a stretch's end
    let ends = |e: End| -> Result<(Point3, Point3), MakeError> {
        match e {
            // between two arcs a crossing where the cuts meet is where both leads carry the
            // point, to one point of the plane
            End::Crossing(p) if c.two_arcs() => {
                let q = c
                    .image(&c.arriving, p, None, true)
                    .ok_or_else(|| c.refused())?;
                Ok((q, q))
            }
            End::Crossing(p) => {
                let (x, y, _) = c.carrier();
                let q = c.at + x * p.x + y * p.y;
                Ok((q, q))
            }
            End::Chain(p) => {
                let ia = c.reach(p, true);
                let ib = c.reach(p, false);
                ia.zip(ib).ok_or_else(|| c.refused())
            }
        }
    };
    let mut gaps: Vec<Gap> = Vec::new();
    // whether the stretch before is a gap that ends at a vertex off the plane
    let mut open = false;
    // the exact curves of each run's cut: where the runs meet, the lead's image of the
    // segment on both; over a gap, that image on the side with no arc and an arc run's
    // ruling
    let (mut exact_a, mut exact_b): (Vec<Curve>, Vec<Curve>) = (Vec::new(), Vec::new());
    let image = |k: usize| c.chain.get(k).and_then(|s| c.lead_image(s));
    for st in stretches {
        if !gap(st.side) {
            if let (true, Some(image)) = (st.side < 0, image(st.seg)) {
                exact_a.push(image.clone());
                exact_b.push(image);
            }
            open = false;
            continue;
        }
        let st = Stretch {
            from: crossing(st.from),
            to: crossing(st.to),
            ..st
        };
        let (fa, fb) = ends(st.from)?;
        let (ta, tb) = ends(st.to)?;
        match (c.arriving.arc, c.leaving.arc, image(st.seg)) {
            (None, Some(_), Some(image)) => exact_a.push(image),
            (Some(_), None, Some(image)) => exact_b.push(image),
            _ => {}
        }
        if let Some(Segment::Line { start, end }) = c.chain.get(st.seg) {
            let d = *end - *start;
            exact_a.extend(c.ruling(&c.arriving, d, [fa, ta]));
            exact_b.extend(c.ruling(&c.leaving, d, [fb, tb]));
        }
        if let Some(before) = gaps.last_mut() {
            before.goes_on = open && matches!(st.from, End::Chain(_));
        }
        open = matches!(st.to, End::Chain(_));
        gaps.push(Gap {
            stretch: st,
            arriving: [fa, ta],
            leaving: [fb, tb],
            goes_on: false,
        });
    }
    // round a closed chain the last one may go on into the first
    let round = cut_a.closed
        && cut_b.closed
        && (gaps.first())
            .is_some_and(|g| g.stretch.seg == 0 && matches!(g.stretch.from, End::Chain(_)));
    if let Some(last) = gaps.last_mut() {
        last.goes_on = round && open;
    }
    let split_a = split_at(&cut_a, gaps.iter().flat_map(|g| g.arriving), cx)?;
    let split_b = split_at(&cut_b, gaps.iter().flat_map(|g| g.leaving), cx)?;
    let (Some(cut_a), Some(cut_b)) = (
        Cut::of(split_a.as_ref().unwrap_or(a), c, c.arriving.rim),
        Cut::of(split_b.as_ref().unwrap_or(b), c, c.leaving.rim),
    ) else {
        return Err(c.refused());
    };
    // the cuts' edges written on the exact curves first: the gaps' faces copy them
    let arriving = shared(&cut_a, &exact_a, cx)?.or(split_a);
    let leaving = shared(&cut_b, &exact_b, cx)?.or(split_b);
    let (a, b) = (
        arriving.as_ref().unwrap_or(a),
        leaving.as_ref().unwrap_or(b),
    );
    let (Some(cut_a), Some(cut_b)) = (Cut::of(a, c, c.arriving.rim), Cut::of(b, c, c.leaving.rim))
    else {
        return Err(c.refused());
    };
    let runs = runs_over(c, &gaps, [&cut_a, &cut_b], cx)?;
    let (crossed, mut undecided) = crossings_between(c, &gaps, &runs, [&cut_a, &cut_b], cx)?;
    if !crossed.is_empty() {
        match crossed_faces(c, &gaps, &crossed, [&cut_a, &cut_b], cx) {
            Ok(Some(made)) => {
                return Ok(Filled {
                    arriving: made.arriving.or(arriving),
                    leaving: made.leaving.or(leaving),
                    undecided: undecided || made.undecided,
                    ..made
                });
            }
            // no faces from crossing to crossing fill it: as where none is known
            Ok(None) | Err(MakeError::Unsupported(Unsupported::CornerOnArc { .. })) => {
                undecided = true;
            }
            Err(e) => return Err(e),
        }
    }
    let pieces: Vec<_> = (runs.into_iter().map(|r| [r.arriving, r.leaving])).collect();
    let over = overlaps(c, &pieces, cut_a.tol.max(cut_b.tol), cx)?;
    let (faces, leaving_b) = faces_of(c, pieces, [&cut_a, &cut_b], cx)?;
    drop(cut_b);
    Ok(Filled {
        faces,
        leaving: leaving_b.or(leaving),
        arriving,
        undecided: undecided || over.is_none(),
        overlap: (over == Some(true)).then(|| c.refused()),
    })
}

/// The faces of the gaps of two `cuts` that are `crossed`, both cuts split there; `None` where the two
/// don't meet in one order.
fn crossed_faces(
    c: &Corner<'_>,
    gaps: &[Gap],
    crossed: &[Crossed],
    [cut_a, cut_b]: [&Cut<'_>; 2],
    cx: &mut Cx<'_>,
) -> Result<Option<Filled>, MakeError> {
    let arriving = split_at(cut_a, crossed.iter().map(|x| x.arriving.1), cx)?;
    let leaving = split_at(cut_b, crossed.iter().map(|x| x.leaving.1), cx)?;
    let a = arriving.as_ref().unwrap_or(cut_a.body);
    let b = leaving.as_ref().unwrap_or(cut_b.body);
    let (Some(cut_a), Some(cut_b)) = (Cut::of(a, c, c.arriving.rim), Cut::of(b, c, c.leaving.rim))
    else {
        return Ok(None);
    };
    let runs = runs_over(c, gaps, [&cut_a, &cut_b], cx)?;
    let tol = cut_a.tol.max(cut_b.tol);
    let Some(pieces) = between_crossings(gaps, runs, crossed, tol) else {
        return Ok(None);
    };
    let over = overlaps(c, &pieces, tol, cx)?;
    let (faces, leaving_b) = faces_of(c, pieces, [&cut_a, &cut_b], cx)?;
    drop((cut_a, cut_b));
    Ok(Some(Filled {
        faces,
        leaving: leaving_b.or(leaving),
        arriving,
        undecided: over.is_none(),
        overlap: (over == Some(true)).then(|| c.refused()),
    }))
}

/// The pieces of both `cuts` (the arriving run's, the leaving run's) over each gap.
fn runs_over(
    c: &Corner<'_>,
    gaps: &[Gap],
    [cut_a, cut_b]: [&Cut<'_>; 2],
    cx: &mut Cx<'_>,
) -> Result<Vec<Runs>, MakeError> {
    let mut out = Vec::with_capacity(gaps.len());
    for g in gaps {
        cx.stop.check()?;
        let ([fa, ta], [fb, tb]) = (g.arriving, g.leaving);
        let mut on = |cut: &Cut<'_>, p: Point3| -> Result<f64, MakeError> {
            cut.locate(p, cx)?.ok_or_else(|| c.refused())
        };
        let (a0, a1) = (on(cut_a, fa)?, on(cut_a, ta)?);
        let (b0, b1) = (on(cut_b, fb)?, on(cut_b, tb)?);
        // the stretch's middle on each cut, which way round a closed cut runs
        let (ma, mb) = if cut_a.closed || cut_b.closed {
            let ia = c.reach(g.stretch.mid, true);
            let ib = c.reach(g.stretch.mid, false);
            let (ia, ib) = ia.zip(ib).ok_or_else(|| c.refused())?;
            (on(cut_a, ia)?, on(cut_b, ib)?)
        } else {
            (a0, b0)
        };
        let arriving = cut_a.around(a0, ma, a1)?;
        let leaving = cut_b.around(b0, mb, b1)?;
        if arriving.is_empty() || leaving.is_empty() {
            return Err(c.refused());
        }
        out.push(Runs { arriving, leaving });
    }
    Ok(out)
}

/// The faces between `pieces` of the two cuts, and the leaving run's body with each of its cuts
/// over a gap of no area written on the arriving run's own (`None`: unchanged).
fn faces_of(
    c: &Corner<'_>,
    pieces: impl IntoIterator<Item = [Vec<Copied>; 2]>,
    [cut_a, cut_b]: [&Cut<'_>; 2],
    cx: &mut Cx<'_>,
) -> Result<(Vec<Brep>, Option<Brep>), MakeError> {
    let mut out = Vec::new();
    // the arriving run's cuts the leaving run's lie on (gaps of no area)
    let mut onto = Vec::new();
    for [run_a, run_b] in pieces {
        cx.stop.check()?;
        // a gap of no area: the cuts lie on one curve there, so the leaving run's cut over it
        // takes the arriving run's own (the two runs' fits of one section, both on a curve
        // that has no closed form, e.g. two arcs' tori cut through their mirror plane)
        let single = match (run_a.as_slice(), run_b.as_slice()) {
            ([one], [_]) => Some(one.curve.clone()),
            _ => None,
        };
        match lens(c, cut_a, run_a, run_b, *cx.doc)? {
            Some(face) => out.push(face),
            None => onto.extend(single),
        }
    }
    Ok((out, shared(cut_b, &onto, cx)?))
}

/// Where the arriving run's cut over one gap meets the leaving run's over another that goes on
/// from it, through others or none, and whether any of it is undecided; and where the two cuts of one
/// gap meet inside it. A gap with no area has no face, so nothing overlaps it, and a meeting at a
/// vertex of the chain on either cut leaves the faces beside each other. None, and undecided, where
/// two such cuts run along each other.
///
/// # Errors
///
/// A spent budget or a stop.
fn crossings_between(
    c: &Corner<'_>,
    gaps: &[Gap],
    runs: &[Runs],
    [cut_a, cut_b]: [&Cut<'_>; 2],
    cx: &mut Cx<'_>,
) -> Result<(Vec<Crossed>, bool), MakeError> {
    let tol = cut_a.tol.max(cut_b.tol);
    let (mut out, mut undecided) = (Vec::new(), false);
    let mut budget = cx.budget();
    // each cut's pieces over the gaps with area, with the row and the gap they are of
    let (mut over_a, mut over_b) = (Vec::new(), Vec::new());
    let mut ask = || -> Result<bool, MakeError> {
        for (r, (row, _)) in rows_of(gaps).iter().enumerate() {
            for &i in row {
                let Some(run) = runs.get(i) else { continue };
                // the two cuts of one gap cross where the chain passes the path, if at all: there both
                // runs reach one point, a vertex of each
                for p in run.arriving.iter().skip(1).map(|p| p.start.0) {
                    for q in run.leaving.iter().skip(1).map(|q| q.start.0) {
                        budget.charge(1).map_err(spent)?;
                        if p.distance(q) <= tol {
                            out.push(Crossed {
                                arriving: (i, p),
                                leaving: (i, q),
                            });
                        }
                    }
                }
                let back = run.leaving.iter().rev().cloned().map(Copied::reversed);
                let round: Vec<Copied> = run.arriving.iter().cloned().chain(back).collect();
                let (_, area, perimeter) = extent(c, &round)?;
                if 0.5 * area.abs() > c.zone * perimeter {
                    over_a.extend(run.arriving.iter().map(|p| ([r, i], p)));
                    over_b.extend(run.leaving.iter().map(|q| ([r, i], q)));
                }
            }
        }
        let boxes = |of: &[([usize; 2], &Copied)]| -> Vec<Extents> {
            (of.iter())
                .map(|(_, p)| box_of(&p.curve, p.interval))
                .collect()
        };
        let pairs = near_pairs(&boxes(&over_a), &boxes(&over_b), tol, &mut budget, cx.stop)?;
        for (k, l) in pairs {
            let (Some(&([r, i], p)), Some(&([s, j], q))) = (over_a.get(k), over_b.get(l)) else {
                continue;
            };
            if r != s || i == j {
                continue;
            }
            let met =
                (p.curve).meetings(p.interval, &q.curve, q.interval, tol, &mut budget, cx.stop);
            let met = match met {
                Ok(met) => met,
                Err(CurveError::Unsupported(_)) => {
                    undecided = true;
                    continue;
                }
                Err(e) => return Err(ended(e, &budget, cx.stop)),
            };
            undecided |= !met.proved;
            for m in met.meets {
                let Meeting::Point { t: [s, t], .. } = m else {
                    // one only sampled may be none
                    if met.owed.is_some() {
                        continue;
                    }
                    return Ok(true);
                };
                let (at_a, at_b) = (p.curve.point(s), q.curve.point(t));
                let at_vertex = gaps.iter().any(|g| {
                    g.arriving.iter().any(|v| v.distance(at_a) <= tol)
                        || g.leaving.iter().any(|v| v.distance(at_b) <= tol)
                });
                let known = out.iter().any(|x: &Crossed| {
                    x.arriving.1.distance(at_a) <= tol && x.leaving.1.distance(at_b) <= tol
                });
                if !at_vertex && !known {
                    out.push(Crossed {
                        arriving: (i, at_a),
                        leaving: (j, at_b),
                    });
                }
            }
        }
        Ok(false)
    };
    let along = ask();
    cx.scratch.note_charged(budget.used());
    if along? {
        return Ok((Vec::new(), true));
    }
    Ok((out, undecided))
}

/// What a curve keeps to along each axis, from its least to its greatest.
type Extents = [[f64; 2]; 3];

/// The pairs of an `a` and a `b` that come within `tol` of each other, in order. Both are sorted along the axis
/// they reach over the farthest, so that only those beside each other there are compared, each
/// comparison paid for.
fn near_pairs(
    a: &[Extents],
    b: &[Extents],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, usize)>, MakeError> {
    let reach = |axis: usize| {
        let on = |e: &Extents| e.get(axis).copied().unwrap_or_default();
        let all = a.iter().chain(b).map(on);
        let (lo, hi) = all.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), [l, h]| {
            (lo.min(l), hi.max(h))
        });
        hi - lo
    };
    let axis = (0..3).max_by(|&i, &j| reach(i).total_cmp(&reach(j)));
    let axis = axis.unwrap_or_default();
    // every one by where it begins; those still open when another begins are beside it
    let mut all: Vec<([f64; 2], bool, usize)> = Vec::with_capacity(a.len() + b.len());
    for (of_a, boxes) in [(true, a), (false, b)] {
        let on = |e: &Extents| e.get(axis).copied().unwrap_or_default();
        all.extend(boxes.iter().enumerate().map(|(i, e)| (on(e), of_a, i)));
    }
    budget.charge(all.len() as u64).map_err(spent)?;
    all.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]));
    let mut open_a: Vec<(f64, usize)> = Vec::new();
    let mut open_b: Vec<(f64, usize)> = Vec::new();
    let mut out = Vec::new();
    for ([from, to], of_a, i) in all {
        stop.check()?;
        let (own, others) = if of_a {
            (&mut open_a, &mut open_b)
        } else {
            (&mut open_b, &mut open_a)
        };
        budget.charge(others.len() as u64).map_err(spent)?;
        others.retain(|&(end, _)| end + tol >= from);
        for &(_, j) in others.iter() {
            let (k, l) = if of_a { (i, j) } else { (j, i) };
            if let (Some(p), Some(q)) = (a.get(k), b.get(l))
                && near(p, q, tol)
            {
                out.push((k, l));
            }
        }
        own.push((to, i));
    }
    out.sort_unstable();
    Ok(out)
}

/// A straight end of a gap's face, from the one cut to the other, or a piece of a cut beside it.
#[derive(Clone)]
struct Bound {
    curve: Curve,
    interval: Extent1d,
    ends: [Point3; 2],
    extent: Extents,
}

impl Bound {
    fn of(p: &Copied) -> Self {
        Self {
            curve: p.curve.clone(),
            interval: p.interval,
            ends: [p.start.0, p.end.0],
            extent: box_of(&p.curve, p.interval),
        }
    }

    /// The straight edge from `p` to `q`; `None` where they are one place.
    fn straight(p: Point3, q: Point3, tol: f64) -> Option<Self> {
        let apart = p.distance(q) > tol;
        let curve = Curve::Line(Line::new(p, apart.then_some(q - p)?).ok()?);
        let interval = Extent1d::new(0.0, 1.0)?;
        Some(Self {
            extent: box_of(&curve, interval),
            curve,
            interval,
            ends: [p, q],
        })
    }

    fn ends_at(&self, p: Point3, tol: f64) -> bool {
        self.ends.iter().any(|e| e.distance(p) <= tol)
    }
}

/// Whether faces over `pieces` of the two cuts lie over each other though no two cuts cross, as where
/// the arc carries a narrow chain past all of its width: a cut, or the end of another face, comes into a
/// face over the straight end it has between the cuts. So does a face that lies over itself there. What is
/// not found so is built; `None` where some of it is not decided.
///
/// # Errors
///
/// A spent budget or a stop.
fn overlaps(
    c: &Corner<'_>,
    pieces: &[[Vec<Copied>; 2]],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<bool>, MakeError> {
    // each face's straight ends, each with the way into the face, and what may come in over them: the
    // two cuts of each, and the straight ends of another
    let (mut straight, mut sides) = (Vec::new(), Vec::new());
    for (i, [a, b]) in pieces.iter().enumerate() {
        let back = b.iter().rev().cloned().map(Copied::reversed);
        let round: Vec<Copied> = a.iter().cloned().chain(back).collect();
        let (_, area, perimeter) = extent(c, &round)?;
        let (Some(a0), Some(a1), Some(b0), Some(b1)) = (a.first(), a.last(), b.first(), b.last())
        else {
            continue;
        };
        if 0.5 * area.abs() <= c.zone * perimeter {
            continue;
        }
        // the loop runs up the arriving cut and back down the leaving one
        let ends = [(a1.end.0, b1.end.0), (b0.start.0, a0.start.0)];
        for (p, q) in ends {
            let into = c.normal.cross(q - p) * (area.signum() / p.distance(q));
            if let Some(end) = Bound::straight(p, q, tol) {
                straight.push((i, end, into));
            }
        }
        sides.extend(a.iter().chain(b).map(|p| (i, false, Bound::of(p))));
    }
    for (i, end, _) in &straight {
        sides.push((*i, true, end.clone()));
    }
    let mut budget = cx.budget();
    let mut overlap = || -> Result<Option<bool>, MakeError> {
        let ends: Vec<Extents> = straight.iter().map(|(_, e, _)| e.extent).collect();
        let over: Vec<Extents> = sides.iter().map(|(_, _, s)| s.extent).collect();
        let mut decided = true;
        for (k, l) in near_pairs(&ends, &over, tol, &mut budget, cx.stop)? {
            let (Some((i, end, into)), Some((j, is_end, side))) = (straight.get(k), sides.get(l))
            else {
                continue;
            };
            // a face's own cuts may cross its straight end as well, its other end does not
            if i == j && *is_end {
                continue;
            }
            match comes_in(end, *into, side, tol, &mut budget, cx.stop)? {
                Some(true) => return Ok(Some(true)),
                Some(false) => {}
                None => decided = false,
            }
        }
        Ok(decided.then_some(false))
    };
    let found = overlap();
    cx.scratch.note_charged(budget.used());
    found
}

/// Whether `side` meets the straight `end` of a face away from both its ends and goes on `into` the face
/// there; `None` where that is not decided.
fn comes_in(
    end: &Bound,
    into: Vec3,
    side: &Bound,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, MakeError> {
    let met = (end.curve).meetings(end.interval, &side.curve, side.interval, tol, budget, stop);
    let met = match met {
        Ok(met) => met,
        Err(CurveError::Unsupported(_)) => return Ok(None),
        Err(e) => return Err(ended(e, budget, stop)),
    };
    let found = met.meets.iter().any(|m| {
        let Meeting::Point { t: [s, t], .. } = *m else {
            return false;
        };
        let at = end.curve.point(s);
        if end.ends_at(at, 2.0 * tol) {
            return false;
        }
        // the nearest place of it on either hand that is off the straight end for certain
        [side.interval.min() - t, side.interval.max() - t]
            .iter()
            .any(|way| {
                let steps = (0..40).scan(*way, |step, _| {
                    *step *= 0.5;
                    Some(*step)
                });
                let depths = steps.map(|step| (side.curve.point(t + step) - at).dot(into));
                (depths.filter(|d| d.abs() > 2.0 * tol).last()).is_some_and(|d| d > 0.0)
            })
    });
    // two lines are near each other along one stretch at most, which is then all there is
    let lines = matches!(side.curve, Curve::Line(_)) && met.owed.is_none();
    Ok((found || met.proved || lines).then_some(found))
}

/// The gaps in rows, each going on from the one before it, and whether a row closes on itself.
fn rows_of(gaps: &[Gap]) -> Vec<(Vec<usize>, bool)> {
    let n = gaps.len();
    // the first that none goes on into; where there is none they are one closed row
    let from = (0..n).find(|&i| {
        let before = (i + n - 1) % n;
        gaps.get(before).is_some_and(|g| !g.goes_on)
    });
    let Some(from) = from else {
        return vec![((0..n).collect(), true)];
    };
    let mut rows = Vec::new();
    let mut row = Vec::new();
    for i in (from..n).chain(0..from) {
        row.push(i);
        if gaps.get(i).is_some_and(|g| !g.goes_on) {
            rows.push((core::mem::take(&mut row), false));
        }
    }
    rows
}

/// The box of the points of `curve` along `over`.
fn box_of(curve: &Curve, over: Extent1d) -> Extents {
    let b = curve.enclose_over(over.min(), over.max());
    [b.x, b.y, b.z].map(|s| [s.lo, s.hi])
}

/// Whether two boxes come within `tol` of each other.
fn near(a: &Extents, b: &Extents, tol: f64) -> bool {
    a.iter()
        .zip(b)
        .all(|(x, y)| x[0] <= y[1] + tol && y[0] <= x[1] + tol)
}

/// The pieces of both cuts that bound each face, from crossing to crossing: between two a row of
/// gaps is parted at each vertex of the chain that both cuts pass there. `None` where the two
/// cuts don't meet in one order.
fn between_crossings(
    gaps: &[Gap],
    runs: Vec<Runs>,
    crossed: &[Crossed],
    tol: f64,
) -> Option<Vec<[Vec<Copied>; 2]>> {
    let mut runs: Vec<Option<Runs>> = runs.into_iter().map(Some).collect();
    let mut out = Vec::new();
    for (row, closed) in rows_of(gaps) {
        // both cuts over the whole row, and where each gap starts on them
        let (mut a, mut b) = (Vec::new(), Vec::new());
        let mut starts = Vec::with_capacity(row.len());
        for &i in &row {
            let r = runs.get_mut(i)?.take()?;
            starts.push([a.len(), b.len()]);
            a.extend(r.arriving);
            b.extend(r.leaving);
        }
        let place = |on: &[Copied], k: usize, side: usize, p: Point3| -> Option<usize> {
            let from = *starts.get(k)?.get(side)?;
            let to = starts
                .get(k + 1)
                .map_or(Some(on.len()), |s| s.get(side).copied())?;
            let far = |i: usize| {
                let at = on.get(i).map(|q| q.start.0);
                let at = at.or_else(|| on.last().map(|q| q.end.0));
                at.map_or(f64::INFINITY, |q| q.distance(p))
            };
            let at = (from..=to).min_by(|&x, &y| far(x).total_cmp(&far(y)))?;
            (far(at) <= tol).then_some(at)
        };
        let mut cuts = Vec::new();
        for x in crossed {
            let k = |i: usize| row.iter().position(|&r| r == i);
            let (Some(i), Some(j)) = (k(x.arriving.0), k(x.leaving.0)) else {
                continue;
            };
            cuts.push([
                place(&a, i, 0, x.arriving.1)?,
                place(&b, j, 1, x.leaving.1)?,
            ]);
        }
        cuts.sort_unstable();
        if closed && let Some(&[p, q]) = cuts.first() {
            // start the row at its first crossing
            let (n, m) = (a.len(), b.len());
            a.rotate_left(p % n.max(1));
            b.rotate_left(q % m.max(1));
            for s in starts.iter_mut().chain(&mut cuts) {
                *s = [(s[0] + n - p) % n.max(1), (s[1] + m - q) % m.max(1)];
            }
            starts.sort_unstable();
            cuts.sort_unstable();
        }
        // where the faces part: at a crossing, and at a chain's vertex both cuts pass between two
        let ends = [[0, 0], [a.len(), b.len()]];
        let mut stops: Vec<[usize; 2]> = cuts.iter().chain(&ends).copied().collect();
        stops.sort_unstable();
        stops.dedup();
        let in_order = |s: &[[usize; 2]]| {
            let mut steps = s.iter().zip(s.iter().skip(1));
            steps.all(|(x, y)| x[0] < y[0] && x[1] < y[1])
        };
        if !in_order(&stops) {
            return None;
        }
        let both = |&[i, j]: &[usize; 2]| {
            let mut spans = stops.iter().zip(stops.iter().skip(1));
            spans.any(|(&[a0, b0], &[a1, b1])| a0 < i && i < a1 && b0 < j && j < b1)
        };
        let mut parts: Vec<[usize; 2]> = starts.iter().filter(|s| both(s)).copied().collect();
        parts.extend(&stops);
        parts.sort_unstable();
        if !in_order(&parts) {
            return None;
        }
        for w in parts.windows(2) {
            let &[[a0, b0], [a1, b1]] = w else { continue };
            out.push([a.get(a0..a1)?.to_vec(), b.get(b0..b1)?.to_vec()]);
        }
    }
    Some(out)
}

/// `cut`'s body with each cut edge that lies on one of `curves` written on it: where the runs
/// meet, the image of the stretch's segment carried along a lead to the plane
/// ([`Corner::lead_image`]), the curve both runs' cuts lie on; over a gap, that image on the
/// side with no arc and an arc run's ruling ([`Corner::ruling`]); over a gap of no area, the
/// arriving run's own cut, on the leaving run's ([`filled`]). The trim's own curve there is
/// the plane's section of the run's wall, fitted where the section has no closed form (a
/// lead's extrusion cut through its end at a crossing, an arc's revolution), so two cuts over
/// one stretch were two curves a fit's width apart and the stitch searched their gap to its
/// width (SD60, SD77, SD87). An edge lies on a curve where its ends and its points at a
/// quarter, half and three quarters of its interval all fall inside the curve's domain within
/// the cut's tolerance; it is turned to run with the curve, so both runs' edges carry the one
/// curve. Its faces' uses get their pcurves again, projected where the wall has a closed-form
/// nearest point, else fitted, each use's bound certified (proved as the settings ask). The
/// edge keeps its accuracy and vertices. `None` where no edge is written.
fn shared(cut: &Cut<'_>, curves: &[Curve], cx: &mut Cx<'_>) -> Result<Option<Brep>, MakeError> {
    let mut budget = cx.budget();
    let mut found = Vec::new();
    for &(e, _) in &cut.path {
        found.extend(lies_on(cut.body, e, cut.tol, curves, &mut budget, cx.stop)?);
    }
    if found.is_empty() {
        return Ok(None);
    }
    written_on(cut.body, found, &mut budget, cx).map(Some)
}

/// An edge that lies on a curve of another ([`lies_on`]), to be written on it ([`written_on`]).
pub(super) struct LiesOn {
    edge: EdgeId,
    curve: Curve,
    interval: Extent1d,
    /// Whether the edge runs against the curve.
    against: bool,
    /// How near it lies (mm).
    tol: f64,
}

/// Where the edge `e` of `body` lies on the first of `curves` that holds it within `tol`, as
/// [`shared`] says: a screen by five of its points, no proof that the two agree between them. That is
/// the bound of each pcurve written after it. Each curve asked and each foot is paid for from
/// `budget` before it is looked for, whether one is found or not.
pub(super) fn lies_on(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    curves: &[Curve],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<LiesOn>, MakeError> {
    let defect = || MakeError::Defect(Defect::Interval);
    let edge = body.edge(e).ok_or_else(defect)?;
    let EdgeShape::Curve {
        curve: old,
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let (s, t) = (edge.start().point(), edge.end().point());
    let (lo, hi) = (interval.min(), interval.max());
    let inner = [0.25, 0.5, 0.75].map(|f| old.point(lo + f * (hi - lo)));
    for curve in curves {
        let mut feet = [0.0; 5];
        let mut on = true;
        for (at, x) in feet.iter_mut().zip([s, inner[0], inner[1], inner[2], t]) {
            stop.check()?;
            budget.charge(1).map_err(spent)?;
            // the curve's parameter of `x`, where `x` lies on it within the tolerance
            let foot = curve.invert_within(x, None, budget, stop);
            match foot.map_err(|e| ended(e, budget, stop))? {
                Inversion::Inside(f) if f.distance <= tol => *at = f.at,
                _ => {
                    on = false;
                    break;
                }
            }
        }
        let Some([a, b]) = (if on { run_over(curve, feet, tol) } else { None }) else {
            continue;
        };
        return Ok(Some(LiesOn {
            edge: e,
            curve: curve.clone(),
            interval: Extent1d::new(a.min(b), a.max(b)).ok_or_else(defect)?,
            against: a > b,
            tol,
        }));
    }
    Ok(None)
}

/// `e`, or the balance or the caller's stop that ended the step with it.
fn ended(e: impl Into<MakeError>, budget: &Budget, stop: &Stop) -> MakeError {
    if stop.is_set() {
        return MakeError::Stopped(Stopped);
    }
    if budget.used() > budget.limit() {
        return spent(Exhausted {
            limit: budget.limit(),
        });
    }
    e.into()
}

/// The balance of a sweep's own questions run out.
fn spent(e: Exhausted) -> MakeError {
    MakeError::Unsupported(Unsupported::CrossingWork(e))
}

/// `body` with each edge `found` to lie on another curve written on it, as [`shared`] says: one
/// rebuild for all of them, paid for from `budget` before it is made.
pub(super) fn written_on(
    body: &Brep,
    found: Vec<LiesOn>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, MakeError> {
    let defect = || MakeError::Defect(Defect::Interval);
    cx.stop.check()?;
    let size = body.faces().len() + body.edges().len();
    budget.charge(size as u64).map_err(spent)?;
    let mut draft = body.edit();
    // by face, how near the edges written on it lie
    let mut faces: BTreeMap<FaceId, f64> = BTreeMap::new();
    // and by face, those of them that turn round
    let mut turned: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    for LiesOn {
        edge: e,
        curve,
        interval,
        against,
        tol,
    } in found
    {
        for fin in body.edge(e).ok_or_else(defect)?.fins() {
            let near = faces.entry(fin.face).or_insert(tol);
            *near = near.max(tol);
            if against {
                turned.entry(fin.face).or_default().insert(e);
            }
        }
        let geom = draft.edge_mut(e).ok_or_else(defect)?;
        geom.shape = EdgeShape::Curve { curve, interval };
        if against {
            geom.ends.reverse();
        }
    }
    for (f, edges) in turned {
        for l in body.face(f).ok_or_else(defect)?.loops() {
            cx.stop.check()?;
            budget.charge(l.uses().len() as u64).map_err(spent)?;
        }
        draft
            .edit_face(f, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if edges.contains(&u.edge) {
                        u.sense = flip(u.sense);
                    }
                }
            })
            .ok_or_else(defect)?;
    }
    for (f, tol) in faces {
        let within = Length::from_mm(tol);
        match draft.write_pcurves_projecting(f, cx.doc, within, budget, cx.stop) {
            Ok(_) => {}
            // a wall with no nearest point in closed form (a NURBS net): fitted, each bound
            // proved as the settings ask
            Err(scx_brep::PcurveWriteError::NeedsFit { .. }) => {
                draft
                    .write_pcurves_fitting(f, cx.doc, cx.settings.proofs, budget, cx.stop)
                    .map_err(|e| ended(e, budget, cx.stop))?;
            }
            Err(e) => return Err(ended(e, budget, cx.stop)),
        }
    }
    let (written, _) = draft
        .finish(cx.doc)
        .map_err(|u| MakeError::Defect(Defect::Finish(u.cause)))?;
    Ok(written)
}

/// Where along `curve` an edge runs, from its start to its end, from the parameters of five of its
/// points in order: a foot on a closed curve's own joint may be given at either end of it, so
/// each is taken the whole turn nearest the one before. `None` where they do not go one way, or
/// pass the joint of a closed curve that has no more than its one turn.
fn run_over(curve: &Curve, mut feet: [f64; 5], tol: f64) -> Option<[f64; 2]> {
    let (turn, range) = match curve.domain() {
        ParamDomain::Periodic { period, .. } => (Some(period), None),
        ParamDomain::Bounded(over) => {
            let (lo, hi) = (over.min(), over.max());
            let closed = curve.point(lo).distance(curve.point(hi)) <= tol;
            (closed.then_some(hi - lo), Some((lo, hi)))
        }
        _ => (None, None),
    };
    if let Some(turn) = turn {
        let mut last = feet[0];
        for t in &mut feet {
            *t += turn * ((last - *t) / turn).round();
            last = *t;
        }
        // (from the joint back, the first may have been given at the other end)
        if let Some((lo, hi)) = range {
            let slack = 1e-9 * turn;
            let (least, most) = (feet[0].min(feet[4]), feet[0].max(feet[4]));
            let by = if least < lo - slack {
                turn
            } else if most > hi + slack {
                -turn
            } else {
                0.0
            };
            for t in &mut feet {
                *t += by;
            }
            if feet.iter().any(|t| *t < lo - slack || *t > hi + slack) {
                return None;
            }
            for t in &mut feet {
                *t = t.clamp(lo, hi);
            }
        }
    }
    let one_way = |up: f64| {
        let mut steps = feet.iter().zip(feet.iter().skip(1));
        steps.all(|(a, b)| (b - a) * up > 0.0)
    };
    (one_way(1.0) || one_way(-1.0)).then_some([feet[0], feet[4]])
}

/// `cut`'s body with each cut edge split where one of `points` falls inside it ([`Foot`]),
/// at its curve's foot of the point; `None` where none does. A point off the cut splits
/// nothing (the gap refuses it when it locates it).
fn split_at(
    cut: &Cut<'_>,
    points: impl IntoIterator<Item = Point3>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, MakeError> {
    let mut at: BTreeMap<EdgeId, Vec<f64>> = BTreeMap::new();
    for p in points {
        if let Some(f) = cut.foot(p, cx)?
            && f.inner
        {
            at.entry(f.edge).or_default().push(f.t);
        }
    }
    if at.is_empty() {
        return Ok(None);
    }
    let mut draft = cut.body.edit();
    for (e, mut ts) in at {
        let EdgeShape::Curve { curve, .. } = cut
            .body
            .edge(e)
            .ok_or(MakeError::Defect(Defect::Interval))?
            .shape()
        else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        // from the highest down, so each cut stays inside the part of the edge that keeps its id
        ts.sort_by(|x, y| y.total_cmp(x));
        ts.dedup_by(|x, y| curve.point(*x).distance(curve.point(*y)) <= cut.tol);
        for t in ts {
            draft.split_edge(e, t).map_err(|err| match err {
                SplitError::Absent(a) => MakeError::Defect(Defect::Absent(a)),
                SplitError::Full(f) => MakeError::Full(f),
                _ => MakeError::Defect(Defect::Interval),
            })?;
        }
    }
    let (body, _) = draft
        .finish(cx.doc)
        .map_err(|u| MakeError::Defect(Defect::Finish(u.cause)))?;
    Ok(Some(body))
}

/// The face of the plane bounded by `ra` (over the arriving cut), `rb` (over the leaving
/// cut, run back), and a straight edge wherever one piece's end and the next's start part
/// (at a chain end): copies of the runs' edges and vertices. It runs each copied arriving
/// edge against the arriving face's use, so the sheet keeps one side, and its plane faces
/// the way that loop turns.
fn lens(
    c: &Corner<'_>,
    cut_a: &Cut<'_>,
    ra: Vec<Copied>,
    rb: Vec<Copied>,
    doc: scx_brep::Document,
) -> Result<Option<Brep>, MakeError> {
    let defect = || MakeError::Defect(Defect::Interval);
    let first = ra.first().ok_or_else(defect)?;
    let face_sense = cut_a
        .body
        .edge(first.edge)
        .and_then(|e| e.uses().next().map(scx_brep::Use::sense))
        .ok_or_else(defect)?;
    let keep = face_sense != first.sense;
    let mut ps: Vec<Copied> = ra;
    ps.extend(rb.into_iter().rev().map(Copied::reversed));
    if !keep {
        ps.reverse();
        ps = ps.into_iter().map(Copied::reversed).collect();
    }
    let mm = |r: Option<Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let mut asm = Assembly::sheets(&doc);
    let n = ps.len();
    // whether piece `i`'s start parts from the one before's end: apart by more than the zone
    // and both points' accuracies (two cuts' points at one crossing are one vertex)
    let mut parts = Vec::with_capacity(n);
    let mut starts: Vec<VertexId> = Vec::with_capacity(n);
    for (i, p) in ps.iter().enumerate() {
        let prev = ps.get((i + n - 1) % n).ok_or_else(defect)?;
        let gap = prev.end.0.distance(p.start.0);
        let apart = gap > c.zone + mm(prev.end.1) + mm(p.start.1);
        let acc = if apart {
            mm(p.start.1)
        } else {
            mm(p.start.1).max(mm(prev.end.1)).max(gap)
        };
        starts.push(asm.vertex_within(p.start.0, (acc > c.zone).then_some(acc))?);
        parts.push(apart);
    }
    let mut uses: Vec<(EdgeId, Sense)> = Vec::with_capacity(n + 2);
    for (i, p) in ps.iter().enumerate() {
        let from = *starts.get(i).ok_or_else(defect)?;
        let next = (i + 1) % n;
        let next_start = *starts.get(next).ok_or_else(defect)?;
        let parts = *parts.get(next).ok_or_else(defect)?;
        let to = if parts {
            let acc = mm(p.end.1);
            asm.vertex_within(p.end.0, (acc > c.zone).then_some(acc))?
        } else {
            next_start
        };
        let ends = match p.sense {
            Sense::Forward => [from, to],
            Sense::Reversed => [to, from],
        };
        let e = asm.edge_within(p.curve.clone(), p.interval, ends, p.accuracy)?;
        uses.push((e, p.sense));
        if parts {
            uses.push(asm.line(to, next_start)?);
        }
    }
    // the plane faces the way the loop turns about it
    let (axis, area, perimeter) = extent(c, &ps)?;
    // A gap with no area (the section and the path in one plane: both cuts on one line of
    // the mitre plane) is no face; the stitch cuts the longer cut at the shorter's end.
    if 0.5 * area.abs() <= c.zone * perimeter {
        return Ok(None);
    }
    let z = if area >= 0.0 { c.normal } else { -c.normal };
    let frame = Frame::new(c.at, z, axis).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    asm.sheet_face(Surface::Plane(Plane::new(frame)), &[uses])?;
    asm.finish().map(Some)
}

/// An axis of the plane, and twice the signed area and the perimeter of the loop `ps` run round on
/// it, each piece read at eight points.
fn extent(c: &Corner<'_>, ps: &[Copied]) -> Result<(Vec3, f64, f64), MakeError> {
    let mut outline: Vec<Point3> = Vec::with_capacity(8 * ps.len());
    for p in ps {
        let (lo, hi) = (p.interval.min(), p.interval.max());
        for k in 0..8_u8 {
            let f = f64::from(k) / 8.0;
            let t = match p.sense {
                Sense::Forward => lo + f * (hi - lo),
                Sense::Reversed => hi - f * (hi - lo),
            };
            outline.push(p.curve.point(t));
        }
    }
    let axis = c
        .normal
        .cross(c.arriving.tangent)
        .normalized()
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?
        .as_vec();
    let other = c.normal.cross(axis);
    let mut area = 0.0;
    let mut perimeter = 0.0;
    for (p, q) in outline.iter().zip(outline.iter().cycle().skip(1)) {
        perimeter += p.distance(*q);
        let (pu, pv) = ((*p - c.at).dot(axis), (*p - c.at).dot(other));
        let (qu, qv) = ((*q - c.at).dot(axis), (*q - c.at).dot(other));
        area += pu * qv - qu * pv;
    }
    Ok((axis, area, perimeter))
}

const fn flip(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}
