// Written for solidcorex. Apache-2.0.
//! Stage 2: the interferences, every place an entity of one operand meets one of the other
//! within coincidence.
//!
//! The candidates come from the face pairs: for a pair `(fa, fb)`, each vertex of one face
//! against each vertex, edge and the face of the other, and each edge of one face against
//! the other face. They are deduplicated and sorted before any is tested, so a vertex or
//! edge shared by many pairs is tested once, and the order (and work) does not depend on
//! how the pairs named it.
//!
//! An edge against a face is a curve-surface intersection. A point hit within coincidence
//! of a boundary vertex of the face is left to the vertex-edge test; one within
//! coincidence of boundary edges is an edge-edge contact with each such edge; otherwise one
//! `Inside` the face is an edge-face contact. A hit `Near` the boundary with no boundary
//! entity within coincidence is a defect: `Near` is a few rounding errors wide. A stretch
//! where the edge lies on the surface is a [`Span`], left to BO2 and BO3.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, Loop, UseGeom, UvSide, VertexId,
};
use scx_curve::circle_gap::{one_circle, one_hyperbola};
use scx_curve::{Curve, Curve2, Line, PairEquations, PairZero, PropertyError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Decision, DecisionSite, Mark, MarkSampled, Owed, Proofs, Site};
use scx_num::domain::ParamDomain;
use scx_num::eft;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::deviation::distance_within;
use scx_ssi::general::SpindlePair;
use scx_surface::{
    Aim, Contact as HitContact, CurveSurfaceHit, GapError, KNOT_RANGE_SLACK, OnSurface, Plane,
    Sphere, Surface, SurfaceError, curve_on_surface, grown_by, intersect_curve_apart,
    intersect_curve_ranged, read_as,
};

use crate::ball_ring::{
    Ring, SeamAtPlane, on_edge, passes_by, seam_at_plane, seam_dip, seam_past_rim, seam_surface,
};
use crate::clear::{Clear, faces_of, walls_within};
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
use crate::faceface::{read_spindles, spindle_torus};
use crate::fitted_touch::Placed;
use crate::geom::{
    EdgeFoot, Operands, Side, edge_foot, edge_foot_by_span, face_foot, pay, recorded, surface_foot,
};
use crate::given::{Given, Lies, Rail, Rails, false_fact, of_edge_face};
use crate::over_seam::{OverSeams, SeamMemo};
use crate::own_crossing::{OwnCrossings, SeamPast};
use crate::past_rim::Places;
use crate::reading::Readings;
use crate::sampled;
use crate::together::together;
use crate::touch_place;

/// `b` within `s`'s domain where an end of it is bounded; a periodic or unbounded direction
/// as it is (`grown_by` grows a repeating one to one period at most). `None` where nothing
/// is left.
fn within(s: &Surface, b: Extent2d) -> Option<Extent2d> {
    let d = s.domain();
    let side = |e: Extent1d, p: &ParamDomain| match *p {
        ParamDomain::Bounded(k) => Extent1d::new(e.min().max(k.min()), e.max().min(k.max())),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(e.min().max(from), e.max()),
        ParamDomain::AtMost { to, .. } => Extent1d::new(e.min(), e.max().min(to)),
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => Some(e),
    };
    Some(Extent2d::from_intervals(
        side(b.x_interval(), &d.u)?,
        side(b.y_interval(), &d.v)?,
    ))
}

/// An overlap and the largest gap it was bridged over with the parameter there ([`bridged`]).
type Bridged = (CurveSurfaceHit, Option<(f64, f64)>);

/// `hits` with the overlaps that one overlap of `wide` covers taken as one, from the first
/// one's start to the last one's end, each gap between two of them bridged only where `gap`
/// measures it (the edge's distance from the face over the gap, and the parameter where it
/// is largest) below `limit`; other hits as they are. Each overlap comes with the largest gap
/// it bridged and where (`None` where none).
fn bridged<E>(
    hits: Vec<CurveSurfaceHit>,
    wide: &[CurveSurfaceHit],
    limit: f64,
    mut gap: impl FnMut(Extent1d) -> Result<(f64, f64), E>,
) -> Result<Vec<Bridged>, E> {
    let runs: Vec<Extent1d> = wide
        .iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Overlap { t } => Some(*t),
            CurveSurfaceHit::Point { .. } => None,
        })
        .collect();
    let mut out: Vec<Bridged> = Vec::with_capacity(hits.len());
    // For each run, the last overlap it holds in `out`: its index and span.
    let mut joined: Vec<Option<(usize, Extent1d)>> = vec![None; runs.len()];
    for h in hits {
        let CurveSurfaceHit::Overlap { t } = h else {
            out.push((h, None));
            continue;
        };
        let Some(k) = runs
            .iter()
            .position(|r| r.min() <= t.min() && t.max() <= r.max())
        else {
            out.push((h, None));
            continue;
        };
        let Some(slot) = joined.get_mut(k) else {
            out.push((h, None));
            continue;
        };
        if let Some((at, span)) = slot {
            // Pieces that meet or overlap join with no gap.
            let g = match Extent1d::new(span.max(), t.min()) {
                Some(between) => gap(between)?,
                None => (0.0, t.min()),
            };
            if g.0 < limit {
                *span = span.union(t);
                if let Some((CurveSurfaceHit::Overlap { t: o }, most)) = out.get_mut(*at) {
                    *o = *span;
                    if most.is_none_or(|m| m.0 < g.0) {
                        *most = Some(g);
                    }
                }
                continue;
            }
        }
        *slot = Some((out.len(), t));
        out.push((h, None));
    }
    Ok(out)
}

/// Whether the overlaps among `hits` of a closed edge over `interval` leave out its start and its
/// end: none reaches either, nor goes on over it.
fn ends_beside_start(hits: &[CurveSurfaceHit], interval: Extent1d) -> bool {
    let mut runs = hits
        .iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Overlap { t } => Some(*t),
            CurveSurfaceHit::Point { .. } => None,
        })
        .peekable();
    runs.peek().is_some() && runs.all(|t| interval.min() < t.min() && t.max() < interval.max())
}

/// Whether `run` holds all of `part` moved by `by`, the moved ends compared as they are and not as
/// they round: far from zero a sum rounds onto the end of a run that stops short of it (t2 1313N: from
/// `2^30`, a turn on, `6.4e-8` short).
fn holds_moved(run: Extent1d, part: Extent1d, by: f64) -> bool {
    // A sum rounded to one side of a double is on that side of it or on it; rounded onto it, what
    // the rounding left off says which.
    let (lo, lo_rest) = eft::two_sum(part.min(), by);
    let (hi, hi_rest) = eft::two_sum(part.max(), by);
    (run.min() < lo || (run.min() == lo && lo_rest >= 0.0))
        && (hi < run.max() || (hi == run.max() && hi_rest <= 0.0))
}

/// The gap a closed edge's overlaps leave across its start ([`ends_beside_start`]) closed as
/// [`bridged`] closes one between two of them: the first is taken back to the edge's start and the
/// last on to its end, where one run of `wide` holds both parts of the gap and `gap` measures each,
/// from the vertex to the overlap, below `limit`. On a curve of `period` the run may hold one of the
/// parts a turn on, or a turn back ([`holds_moved`]). Else none of it is closed.
fn close_up<E>(
    out: &mut [Bridged],
    wide: &[CurveSurfaceHit],
    (interval, period): (Extent1d, Option<f64>),
    limit: f64,
    mut gap: impl FnMut(f64, f64) -> Result<(f64, f64), E>,
) -> Result<(), E> {
    let overlap = |h: &CurveSurfaceHit| match h {
        CurveSurfaceHit::Overlap { t } => Some(*t),
        CurveSurfaceHit::Point { .. } => None,
    };
    let runs = || {
        out.iter()
            .enumerate()
            .filter_map(|(i, b)| Some((i, overlap(&b.0)?)))
    };
    let first = runs().min_by(|a, b| a.1.min().total_cmp(&b.1.min()));
    let last = runs().max_by(|a, b| a.1.max().total_cmp(&b.1.max()));
    let (Some((i, first)), Some((j, last))) = (first, last) else {
        return Ok(());
    };
    let (Some(after), Some(before)) = (
        Extent1d::new(interval.min(), first.min()),
        Extent1d::new(last.max(), interval.max()),
    ) else {
        return Ok(());
    };
    let whole = wide.iter().filter_map(overlap).any(|r| {
        let both = |on: f64, back: f64| holds_moved(r, after, on) && holds_moved(r, before, back);
        both(0.0, 0.0) || period.is_some_and(|p| both(p, 0.0) || both(0.0, -p))
    });
    if !whole {
        return Ok(());
    }
    let low = gap(after.min(), after.max())?;
    let high = gap(before.max(), before.min())?;
    if low.0 >= limit || high.0 >= limit {
        return Ok(());
    }
    for (at, to, g) in [(i, interval.min(), low), (j, interval.max(), high)] {
        if let Some((CurveSurfaceHit::Overlap { t }, most)) = out.get_mut(at)
            && let Some(more) = Extent1d::new(t.min().min(to), t.max().max(to))
        {
            *t = more;
            if most.is_none_or(|m| m.0 < g.0) {
                *most = Some(g);
            }
        }
    }
    Ok(())
}

/// Where on its operand a member of a contact lies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum On {
    /// At a vertex.
    Vertex(VertexId),
    /// On an edge, inside it, at curve parameter `t`.
    Edge {
        /// The edge.
        edge: EdgeId,
        /// The parameter.
        t: f64,
    },
    /// On a face, inside it, at `uv`.
    Face {
        /// The face.
        face: FaceId,
        /// The surface parameters.
        uv: Point2,
    },
}

impl On {
    /// The order key: lowest dimension first, then id.
    pub(crate) const fn key(&self) -> (u8, u32) {
        match *self {
            Self::Vertex(v) => (0, v.raw()),
            Self::Edge { edge, .. } => (1, edge.raw()),
            Self::Face { face, .. } => (2, face.raw()),
        }
    }
}

/// One side of a contact: the entity and its own point there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Member {
    /// The entity.
    pub(crate) on: On,
    /// Its point: the vertex's, or the foot or hit on the edge or face.
    pub(crate) point: Point3,
}

/// An entity of `a` and one of `b` within coincidence of each other.
#[derive(Debug, Clone, Copy, PartialEq)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "facts read independently of each other, not a state"
)]
pub(crate) struct Contact {
    /// `a`'s member, then `b`'s.
    pub(crate) members: [Member; 2],
    /// The coincidence distance of the two entities, in mm.
    pub(crate) reach: f64,
    /// Whether an edge touches a surface here without crossing it.
    pub(crate) tangent: bool,
    /// `a`'s, then `b`'s curved NURBS edge a member was placed on through its foot, or
    /// that touches the other side's face here, where one was: what the contact builds
    /// owes [`Owed::NurbsEdgeFoot`] (80 `BO23k` and `BO41` as built).
    pub(crate) sampled: [Option<EdgeId>; 2],
    /// Whether a vertex member is held on the other side's face past its own coincidence,
    /// at its measured distance, because both lie in a plane band (`vf`, PF3261, PF3262).
    pub(crate) banded: bool,
    /// By side, whether its edge member crosses here within coincidence of an end of its edge, a
    /// ball's pole that is on neither of the two walls it stands between ([`between_faces`],
    /// PF6288), or an end the other member is clear of ([`Clear::off_ends`]): the crossing is a place of
    /// its own, never that end.
    pub(crate) off_end: [bool; 2],
    /// The side whose member places the point. An edge's, where the other member is a procedural
    /// face read through its fitted net (`ef`): the crossing was solved on the net, so the edge's
    /// own point is exact on the edge, and the face's is its definition at the net's uv, off the
    /// edge by the fit (PF6294). A face's, where a fitted edge touches it at a place the surfaces
    /// give ([`crate::fitted_touch`]). `None` where neither member is the better witness.
    pub(crate) placed_by: Option<Side>,
    /// Whether the two members meet on the curve a thin lens closes on past two chamfers' rims, each
    /// within its reach of a corner on its own rim, though the corners may stand farther apart
    /// (PF7022): one place all the same, on the curve, not at either corner.
    pub(crate) closing: bool,
    /// Whether an edge member is a seam that crosses here because its surface and the other face's cross
    /// here all round ([`crate::ball_wall`], PF12791): the section's place, never the touch of an end of
    /// the seam, however near the two surfaces stay between.
    pub(crate) by_section: bool,
}

impl Contact {
    /// The contact with `mine` on `side` and `theirs` on the other.
    pub(crate) const fn of(
        side: Side,
        mine: Member,
        theirs: Member,
        reach: f64,
        tangent: bool,
    ) -> Self {
        let members = match side {
            Side::A => [mine, theirs],
            Side::B => [theirs, mine],
        };
        Self {
            members,
            reach,
            tangent,
            sampled: [None, None],
            banded: false,
            off_end: [false; 2],
            placed_by: None,
            closing: false,
            by_section: false,
        }
    }

    /// The contact, its member of `side` a crossing off its edge's end where `off`.
    const fn off_end_where(mut self, off: bool, side: Side) -> Self {
        if off {
            match side {
                Side::A => self.off_end[0] = true,
                Side::B => self.off_end[1] = true,
            }
        }
        self
    }

    /// Whether `side`'s member is off its edge's end ([`Self::off_end`]).
    pub(crate) const fn is_off_end(&self, side: Side) -> bool {
        match side {
            Side::A => self.off_end[0],
            Side::B => self.off_end[1],
        }
    }

    /// The contact, placed by `side`'s member (see its `placed_by`).
    const fn placed_by(mut self, side: Option<Side>) -> Self {
        self.placed_by = side;
        self
    }

    /// The contact, the section's own place on a seam where `by_section` (see its `by_section`).
    const fn by_section(mut self, by_section: bool) -> Self {
        self.by_section = by_section;
        self
    }

    /// The contact, held in a plane band where `banded` (see its `banded`).
    const fn in_band(mut self, banded: bool) -> Self {
        self.banded = banded;
        self
    }

    /// The contact, its member on `edge` of `side` placed there through a foot owing
    /// `owed` (none leaves it as it is).
    pub(crate) const fn owing(mut self, owed: Option<Owed>, side: Side, edge: EdgeId) -> Self {
        if owed.is_some() {
            let [a, b] = &mut self.sampled;
            *match side {
                Side::A => a,
                Side::B => b,
            } = Some(edge);
        }
        self
    }

    /// The contact, made on the strength of `touch`: it owes what the touch does beside its own.
    pub(crate) fn resting_on(mut self, touch: &Self) -> Self {
        for (own, theirs) in self.sampled.iter_mut().zip(touch.sampled) {
            *own = own.or(theirs);
        }
        self
    }

    /// The curved NURBS edges the contact's members owe [`Owed::NurbsEdgeFoot`] on, by side.
    pub(crate) fn feet(&self) -> impl Iterator<Item = (Side, EdgeId)> + '_ {
        [Side::A, Side::B]
            .into_iter()
            .zip(self.sampled)
            .filter_map(|(side, e)| Some((side, e?)))
    }

    /// The midpoint of the two members' points.
    pub(crate) fn mid(&self) -> Point3 {
        let [p, q] = self.members;
        p.point + (q.point - p.point) * 0.5
    }
}

/// An edge of `side` lying on a face of the other side over a parameter range: the curve
/// stays within coincidence of the face's surface there. The range is of the surface's
/// uv box, not trimmed to the face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Span {
    /// The edge's side.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The face, of the other side.
    pub(crate) face: FaceId,
    /// The curve's parameters: on a closed edge a stretch across its vertex, or one read in the
    /// face's own turn, stands whole periods past the edge's interval ([`on_interval`]).
    pub(crate) t: Extent1d,
    /// Whether the span is a stretch the pin's coincident drop reads, sampled
    /// ([`Owed::CoincidentRange`], 80 `BO23m`).
    pub(crate) ranged: bool,
    /// The farthest from the face it can stand: the coincidence distance, and twice the gap of
    /// the net a procedural face is read through ([`read_as`]), once for the reading, taken
    /// that much wider so none is missed, and once for the net's own distance from the face
    /// (row PF2812: a box's edge out of a screwed wall stood 1.57e-5 off the wall where its
    /// span was read to 1.32e-5 off the net). A stretch stage 4 proves between two merged points
    /// is proved to the coincidence distance and the wider of their gaps, and carries that. An
    /// open end of the span is judged by it (`faceface::left_at_rim`, `PF745`), and whether the
    /// rim's point is the edge's (`rim_touch`).
    pub(crate) read: f64,
    /// How far from a point on it, all along, the scrap of the span past that point may lie
    /// and be the point: the coincidence distance and the gap once, by which the net's window
    /// closes apart from the face's. No distance from the face, so not [`Self::read`] (row
    /// PF2812).
    pub(crate) stub: f64,
    /// The largest gap between two overlap pieces the span was bridged over ([`ef`],
    /// PF2989, PF3002), and the edge's point there: the edge's measured distance from the
    /// face, below the coincidence. The result records it ([`crate::build`]).
    pub(crate) bridged: Option<(f64, Point3)>,
}

/// The rounding of the parameters of `interval`, and of `t` beside them: it finds the candidates
/// for a place, and never decides one ([`once_round`], [`span_holds`], [`on_interval`]).
fn parameter_rounding(interval: Extent1d, t: f64) -> f64 {
    let most = interval.min().abs().max(interval.max().abs()).max(t.abs());
    8.0 * f64::EPSILON * most
}

/// The period of `curve` where an edge along it over `interval` goes at most once round it, so
/// that a parameter outside the interval stands for one place of the edge at most. `None` for a
/// curve that is not closed, and for an edge longer than its curve's period, whose spans are read
/// and recorded where the intersector gives them. Only a wire is that long, and one that would be
/// cut where it passes twice is refused before (`wires::cuts`, PF7263).
///
/// An end one turn on is rounded, so an edge closed at its vertex may be longer than the period
/// by a few units of its parameters. It is once round only where that excess is no second pass:
/// - it is within the parameters' rounding, itself under a quarter turn, so that the turns are
///   told apart (from `2^54` a step is 4, and five turns are within eight roundings of one);
/// - the curve goes no further than `within` over it, by its greatest speed there (from `2^30`
///   the rounding of a circle of radius 20 is `4e-5` long).
///
/// The excess is read from the two ends with what their difference rounds off: `[-2^-51, TAU]`
/// is `TAU` long in doubles, and 2e-5 mm more than once round a circle of radius 1e11.
pub(crate) fn once_round(curve: &Curve, interval: Extent1d, within: f64) -> Option<f64> {
    let period = curve.domain().period()?;
    let hi = interval.max();
    let (length, rest) = eft::two_sum(hi, -interval.min());
    // the first difference is exact for a length near the period, and the sum has the sign of
    // the exact one
    let excess = (length - period) + rest;
    if excess <= 0.0 {
        return Some(period);
    }
    let excess = excess.next_up();
    let rounding = parameter_rounding(interval, period);
    if excess > rounding || rounding > 0.25 * period {
        return None;
    }
    let [d] = curve.enclose_jet_over((hi - excess).next_down(), hi).d;
    let speed = Ivl::from(d.x.mag()) + Ivl::from(d.y.mag()) + Ivl::from(d.z.mag());
    ((speed * Ivl::from(excess)).hi <= within).then_some(period)
}

/// `t` moved by whole periods into `over`, widened by `slack`: the places there are, of the
/// three turns that can reach a range at most one period long.
pub(crate) fn lifts(period: f64, over: Extent1d, slack: f64, t: f64) -> impl Iterator<Item = f64> {
    let (lo, hi) = (over.min() - slack, over.max() + slack);
    let first = ((lo - t) / period).ceil();
    [first - 1.0, first, first + 1.0]
        .into_iter()
        .map(move |n| t + n * period)
        .filter(move |x| lo <= *x && *x <= hi)
}

/// Whether the span `over` of an edge along `curve` over `interval` holds the edge's place at
/// `t`: a span of an edge once round a closed curve may be read whole periods from the edge's
/// interval ([`Span::t`]).
///
/// `t` itself is asked of the span as it is. A turn of `t` is rounded, so the turns within the
/// rounding of the span are candidates only, and one is held where the curve's point there (at
/// the span's end, for one past it) stands within `within` of the point at `t`. `None` where
/// there are candidates and none stands there: the parameters are too coarse to say.
fn span_holds(
    curve: &Curve,
    interval: Extent1d,
    over: Extent1d,
    t: f64,
    within: f64,
) -> Option<bool> {
    if over.contains_value(t, 0.0) {
        return Some(true);
    }
    let Some(period) = once_round(curve, interval, within) else {
        return Some(false);
    };
    let mut turns = lifts(period, over, parameter_rounding(over, t), t)
        .filter(|x| *x != t)
        .map(|x| x.clamp(over.min(), over.max()))
        .peekable();
    if turns.peek().is_none() {
        return Some(false);
    }
    let at = curve.point(t);
    turns
        .any(|x| curve.point(x).distance(at) <= within)
        .then_some(true)
}

/// Whether an edge along `curve` over `interval` lies on a face from end to end, by the `spans` of
/// it that do: every stretch of the interval outside all of them, whole periods counted
/// ([`Span::t`]), is no longer than `within`, by the curve's greatest speed there. The distance
/// between a stretch's ends says nothing of it: once round a closed edge they are one point, and a
/// short span across its vertex leaves out all the rest (PF7363, review 1256G).
// perf: one jet enclosure per stretch left out, two at most for one span on an open edge.
pub(crate) fn lies_all_along(
    curve: &Curve,
    interval: Extent1d,
    spans: impl IntoIterator<Item = Extent1d>,
    within: f64,
) -> bool {
    let (lo, hi) = (interval.min(), interval.max());
    let period = once_round(curve, interval, within);
    let mut held: Vec<[f64; 2]> = Vec::new();
    for t in spans {
        let Some(period) = period else {
            held.push([t.min(), t.max()]);
            continue;
        };
        // The turns of the span that reach the interval; one rounded away at an end is a
        // stretch left out, measured below. Of a moved span only what it surely holds counts:
        // the move rounds either way, and the period is a rounding of the curve's own (a
        // circle's is `TAU`, 2.4e-16 under it), 2e-5 mm on a circle of radius 1e11 (1259Q).
        let (first, last) = ((lo - t.max()) / period, (hi - t.min()) / period);
        // Of a span and an interval once round at most, three at most.
        let turns = [0.0, 1.0, 2.0].map(|k| first.ceil() + k);
        let true_period = Ivl::new(period.next_down(), period.next_up());
        for turn in turns.into_iter().filter(|k| *k <= last) {
            if turn == 0.0 {
                held.push([t.min(), t.max()]);
                continue;
            }
            let by = Ivl::from(turn) * true_period;
            let (from, to) = ((Ivl::from(t.min()) + by).hi, (Ivl::from(t.max()) + by).lo);
            if from <= to {
                held.push([from, to]);
            }
        }
    }
    held.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let short = |a: f64, b: f64| {
        let [d] = curve.enclose_jet_over(a, b).d;
        let speed = Ivl::from(d.x.mag()) + Ivl::from(d.y.mag()) + Ivl::from(d.z.mag());
        (speed * (Ivl::from(b) - Ivl::from(a))).hi <= within
    };
    let mut reached = lo;
    for [a, b] in held {
        if a > reached && !short(reached, a.min(hi)) {
            return false;
        }
        reached = reached.max(b);
        if reached >= hi {
            return true;
        }
    }
    reached > lo && short(reached, hi)
}

/// `t`, a parameter of a span of an edge along `curve`, as a parameter of the edge, so that a
/// contact's place is inside its edge's `interval`, as a hit's is (PF7004: a mitre's ellipse
/// closed at `5 pi / 2` was read as crossing at 8.36, and the search along it from there to its
/// vertex had no curve).
/// - One inside is kept to the bit, both ends included: the upper end of an edge once round its
///   curve stays the upper end, though it is the vertex of the lower one too.
/// - One outside but within eight roundings of an end is that end.
/// - One further out is moved by the whole periods that bring it inside, however many. Only a
///   place so moved is ever turned into the vertex: on an edge once round, where its turn is
///   within the rounding of either end, inside or out, it is recorded at the lower end.
/// - The rounding is of the parameter, so a place other than `t` is taken only where its point
///   stands within `within` of the point at `t`.
/// - `None` where no turn is inside.
/// - An edge longer than its curve's period keeps `t` as it was read ([`once_round`]).
fn on_interval(curve: &Curve, interval: Extent1d, t: f64, within: f64) -> Option<f64> {
    let (lo, hi) = (interval.min(), interval.max());
    if lo <= t && t <= hi {
        return Some(t);
    }
    let at = curve.point(t);
    let same = |x: f64| (curve.point(x).distance(at) <= within).then_some(x);
    let rounding = parameter_rounding(interval, t);
    let period = once_round(curve, interval, within);
    if period.is_none() && curve.domain().period().is_some() {
        return Some(t);
    }
    if lo - rounding <= t && t <= hi + rounding {
        return same(t.clamp(lo, hi));
    }
    let period = period?;
    let near_end = |x: f64| (x - lo).abs() <= rounding || (x - hi).abs() <= rounding;
    if (hi - lo - period).abs() <= parameter_rounding(interval, period)
        && lifts(period, interval, rounding, t).any(near_end)
        && let Some(vertex) = same(lo)
    {
        return Some(vertex);
    }
    let mut inside = lifts(period, interval, 0.0, t);
    if let Some(x) = inside.next() {
        return inside.next().is_none().then_some(x).and_then(same);
    }
    let x = lifts(period, interval, rounding, t).next()?;
    same(x.clamp(lo, hi))
}

/// [`on_interval`], a parameter with no one place on the edge refused by the edge's name.
fn placed(
    curve: &Curve,
    interval: Extent1d,
    t: f64,
    within: f64,
    (side, edge): (Side, EdgeId),
) -> Result<f64, BooleanError> {
    on_interval(curve, interval, t, within).ok_or_else(|| {
        BooleanError::Defect(BooleanDefect::LooseSpan {
            operand: side.operand(),
            edge,
        })
    })
}

/// Stage 2's decision that the seam `edge` of `side` is not on `face` of the other side,
/// though within `reach` of it all along ([`seam_between`], PF6281). Stage 4 reads this one
/// decision and does not make its own.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Apart {
    /// The seam's side.
    pub(crate) side: Side,
    /// The seam.
    pub(crate) edge: EdgeId,
    /// The wall, of the other side.
    pub(crate) face: FaceId,
    /// The distance it was decided at.
    pub(crate) reach: f64,
}

/// What stage 2 found: contacts and spans, each in candidate order.
#[derive(Debug, Default)]
pub(crate) struct Found {
    /// The contacts.
    pub(crate) contacts: Vec<Contact>,
    /// The spans.
    pub(crate) spans: Vec<Span>,
    /// The seams on neither of the two walls they stand between, by wall.
    pub(crate) apart: Vec<Apart>,
    /// The faces the pairs name, with their parts.
    pub(crate) touched: Touched,
    /// The NURBS faces read as the plane or cylinder they are ([`ef`], PF2242).
    pub(crate) readings: Readings,
    /// The crossings of an edge with a face read as the touch of an end vertex of the edge
    /// and left out of `contacts` ([`crate::points::face_touch_of_vertex`], PF3279).
    pub(crate) touches: Vec<crate::points::VertexTouch>,
}

/// A stage-2 decision whose sampled arm ran (row PF3627), with the faces a later check asks
/// again to prove or refute it: the face of one operand the vertex's foot or the edge's
/// coincidence was read on, and the faces of the other about that vertex or along that edge.
/// The answer taken is the result's topology: whether the vertex or edge lies on the face's
/// pieces (a contact, imprinted) or not.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Taken {
    pub(crate) what: Rests,
    pub(crate) faces: Vec<(Side, FaceId)>,
}

/// What a result rests on without a proof ([`Taken`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Rests {
    /// A decision site's sampled arm.
    On(Mark),
    /// The estimate an operand's face states of its net, which owes this proof (row PF7071).
    Net(Owed),
    /// A search of the stage not proved whole, which owes this proof (row PF7867).
    Search(Owed),
}

impl Rests {
    /// Notes it in `cx`, for `at` of the result (`None`: the whole body's).
    pub(crate) fn note(self, cx: &mut Cx<'_>, at: Option<Entity>) {
        match self {
            Self::On(mark) => cx.settle_mark(mark, at),
            Self::Net(owed) | Self::Search(owed) => cx.scratch.rest_on_at(owed, at),
        }
    }
}

/// Stage 2's decision sites (row PF3627): the mode, the marks of the sampled arms that ran,
/// one per site, and the sites whose sampled arm refused. The stage has no `Cx`, so the
/// operation that holds one makes this, lends it to the stage, and records what it holds:
/// on its result where it builds one ([`crate::boolean::record_sampled`]), at body level in
/// its context where a stage refuses ([`Sampling::refused`]), so a caller that catches the
/// refusal and builds on still owes the decisions. Under [`Proofs::Sample`] a vertex's foot
/// on a NURBS face ([`DecisionSite::SurfaceFoot`], [`vf`]) and the coincidence check of an
/// edge against one ([`DecisionSite::CoincidenceCheck`], [`ef`]) take the pin's seeds and
/// Newton; under Prove and Defer the certified search.
#[derive(Debug)]
pub(crate) struct Sampling {
    proofs: Proofs,
    pub(crate) promotes: bool,
    /// Whether the selection is a union's or a common part's ([`OwnCrossings::of`]).
    pub(crate) common: bool,
    /// Whether the selection is a union's, which keeps a lens under the resolution between two
    /// leaning cylinders as their crossing (PF11532).
    pub(crate) unites: bool,
    taken: Vec<Taken>,
    refused: Vec<Site>,
}

impl Sampling {
    /// The mode the stage's decision sites run under.
    pub(crate) const fn proofs(&self) -> Proofs {
        self.proofs
    }

    pub(crate) const fn new(proofs: Proofs) -> Self {
        Self {
            proofs,
            promotes: false,
            common: false,
            unites: false,
            taken: Vec::new(),
            refused: Vec::new(),
        }
    }

    /// These sites with the caller's `Cx::promotes` (row `PF6194`): whether a net proved a ball is
    /// taken as lying on it ([`Readings::one_ball`]). Off until asked.
    pub(crate) const fn promoting(mut self, promotes: bool) -> Self {
        self.promotes = promotes;
        self
    }

    /// The answer of a decision `d` of this stage's mode: where its sampled arm ran, the
    /// decision is kept with the faces `at` names ([`Taken`]); where it refused, its site is
    /// kept and the inner refusal goes on.
    pub(crate) fn keep<T>(
        &mut self,
        d: Result<Decision<T>, Refusal>,
        at: impl FnOnce() -> Vec<(Side, FaceId)>,
    ) -> Result<T, BooleanError> {
        let d = d.map_err(|r| {
            self.refused.extend(r.site);
            r.inner
        })?;
        Ok(d.settle_with(|mark| {
            self.taken.push(Taken {
                what: Rests::On(mark),
                faces: at(),
            });
        }))
    }

    /// The mark of a decision forked inside another's sampled arm (row PF3756: the
    /// curve-surface search inside the coincidence check's), settled there and carried out
    /// with its value, kept as [`Self::keep`] keeps one.
    fn keep_mark(&mut self, mark: Option<Mark>, at: impl FnOnce() -> Vec<(Side, FaceId)>) {
        if let Some(mark) = mark {
            self.taken.push(Taken {
                what: Rests::On(mark),
                faces: at(),
            });
        }
    }

    /// Keeps each face of the operands whose net states an estimate `proofs` takes (row PF7071).
    /// Whether the faces meet, and what a ray through them says of a point (a piece's class, a
    /// wire's), is read on that net, so the result owes its proof whether or not the face is in
    /// a pair or any piece of it is left.
    pub(crate) fn rest_on_nets(&mut self, ops: Operands<'_>, proofs: Proofs) {
        for side in Side::BOTH {
            for f in ops.of(side).faces() {
                if let Surface::Procedural(p) = f.surface()
                    && let Some(owed) = p.stated_estimate(proofs).and_then(|b| b.deferred())
                {
                    self.taken.push(Taken {
                        what: Rests::Net(owed),
                        faces: vec![(side, f.id())],
                    });
                }
            }
        }
    }

    /// Keeps that the result owes `owed` for a search along these edges, on their faces.
    pub(crate) fn owe(&mut self, owed: Owed, edges: [(Side, EdgeId); 2], ops: Operands<'_>) {
        let faces = edges
            .into_iter()
            .flat_map(|(side, e)| {
                let fins = ops.of(side).edge(e).into_iter().flat_map(Edge::fins);
                fins.map(move |fin| (side, fin.face)).collect::<Vec<_>>()
            })
            .collect();
        self.owe_on(owed, faces);
    }

    /// Keeps that the result owes `owed` for a search between these faces.
    pub(crate) fn owe_on(&mut self, owed: Owed, faces: Vec<(Side, FaceId)>) {
        let what = Rests::Search(owed);
        let taken = Taken { what, faces };
        if !self.taken.contains(&taken) {
            self.taken.push(taken);
        }
    }

    /// The decisions taken so far, for the operation to record on its result.
    pub(crate) fn take(&mut self) -> Vec<Taken> {
        core::mem::take(&mut self.taken)
    }

    /// `e`, a refusal of a stage this lent itself to, after every decision taken and every
    /// sampled refusal is noted at body level in `cx` ([`Cx::settle_mark`], [`Cx::settle_err`]):
    /// nothing is built to carry them, but a caller that catches `e` and builds on records
    /// them on its own result.
    pub(crate) fn refused(&mut self, cx: &mut Cx<'_>, e: BooleanError) -> BooleanError {
        let mut e = e;
        for site in core::mem::take(&mut self.refused) {
            e = cx.settle_err(Refusal::sampled(site, Refusal::of(e))).inner;
        }
        note_taken(cx, &self.take(), e)
    }
}

/// `e`, a refusal of a stage after stage 2, after the decisions `taken` there are noted at
/// body level in `cx` ([`Sampling::refused`]).
pub(crate) fn note_taken(cx: &mut Cx<'_>, taken: &[Taken], e: BooleanError) -> BooleanError {
    for t in taken {
        t.what.note(cx, None);
    }
    e
}

/// A stage-2 arm's refusal: the inner refusal, and the site whose sampled arm it came from,
/// if one (R3: a Cx-less decision site's refusal is wrapped, so no catch in the stage takes
/// it for a Prove refusal). Both sites' sampled arms refuse only as their Prove arms do (the
/// budget, the stop, a surface's defect); [`Sampling::keep`] keeps the site for the operation
/// to note.
pub(crate) struct Refusal {
    inner: BooleanError,
    site: Option<Site>,
}

impl Refusal {
    /// A Prove arm's (or a gate's) refusal.
    pub(crate) const fn of(inner: BooleanError) -> Self {
        Self { inner, site: None }
    }

    /// The error, its site's mark dropped: for a sampled arm whose only refusals are its
    /// Prove arm's (the budget, the stop, a defect), which refuse the operation alike.
    pub(crate) fn into_inner(self) -> BooleanError {
        self.inner
    }
}

impl MarkSampled for Refusal {
    fn sampled(site: Site, inner: Self) -> Self {
        Self {
            inner: inner.inner,
            site: Some(site),
        }
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        match self.site {
            Some(site) => Ok((site, Self::of(self.inner))),
            None => Err(self),
        }
    }
}

/// A test to run. `side` is the side of the first entity named; the second is of the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Candidate {
    /// A vertex of `a` and a vertex of `b`.
    Vv(VertexId, VertexId),
    /// A vertex and an edge.
    Ve(Side, VertexId, EdgeId),
    /// A vertex and a face.
    Vf(Side, VertexId, FaceId),
    /// An edge and a face.
    Ef(Side, EdgeId, FaceId),
}

impl Candidate {
    /// Whether the two are proved apart by the faces they lie in ([`Clear`]), the faces read and compared
    /// paid for where there is a pair to find.
    fn clear(
        self,
        ops: Operands<'_>,
        clear: &Clear,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        if clear.is_empty() {
            return Ok(false);
        }
        let charge = &mut |n| pay(n, budget, stop);
        let (side, mine, theirs) = match self {
            Self::Vv(v, w) => {
                let mine = walls_within(ops, Side::A, v, charge)?;
                (Side::A, mine, walls_within(ops, Side::B, w, charge)?)
            }
            Self::Ve(s, v, e) => {
                let mine = walls_within(ops, s, v, charge)?;
                (s, mine, faces_of(ops, s.other(), e, charge)?)
            }
            Self::Vf(s, v, f) => (s, walls_within(ops, s, v, charge)?, vec![f]),
            Self::Ef(s, e, f) => (s, faces_of(ops, s, e, charge)?, vec![f]),
        };
        clear.part(side, &mine, &theirs, charge)
    }
}

/// What the tests read of a face, read once: its vertices and edges, each once in id
/// order, its accuracy, its accuracy away from its vertices and recorded edges, the vertices
/// and edges recorded wider than that, and its box (each derived in time linear in the
/// face's uses).
///
/// PF1745: a vertex's accuracy is a ball about its point (09 §3; the pin's vertex
/// tolerance, read by `object_zone_tol_3d` at that vertex only), so it holds the face only
/// within that ball. Away from its vertices the face is held by its edges and uses
/// (`accuracy`); an entity of the other operand reads the face at a wider vertex's accuracy
/// only where it comes within that vertex's coincidence ([`Parts::accuracy_by`]). Read at
/// the face's whole accuracy ([`Parts::accuracy`]), a corner of 0.01 on a face whose edges
/// are 0.005 made an edge 0.0075 off the face's middle, 0.011 from the corner, coincident
/// with the whole face, and the span it made met nothing at its ends.
///
/// PF2329 S3 (research 98: a record counts where it is): an edge's record is a tube about
/// its curve, as a vertex's is a ball, so it holds the face only near that edge. Away from
/// its rim the face is held by its uses' pcurve bounds ([`Parts::off_vertices`]); a wider
/// edge counts only where the other entity comes within that edge's box (its curve grown by
/// its own record and the resolution).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Parts {
    pub(crate) vertices: Vec<VertexId>,
    pub(crate) edges: Vec<EdgeId>,
    /// The face's rim accuracy ([`Face::rim_accuracy`]: its uses' pcurve bounds, its edges'
    /// and their end vertices' records), read only where the other side's entity is missing.
    pub(crate) accuracy: Option<Accuracy>,
    /// The largest pcurve bound of the face's uses ([`Face::accuracy`]): its accuracy away
    /// from its vertices and recorded edges.
    pub(crate) off_vertices: Option<Accuracy>,
    /// The face's vertices whose accuracy is past [`Parts::off_vertices`], each once, in
    /// id order, with that accuracy.
    pub(crate) wide: Vec<(VertexId, Accuracy)>,
    /// The face's edges whose record is past [`Parts::off_vertices`], each once, widest
    /// first, with that record and the edge's box (`None` for an edge that cannot be boxed,
    /// read as near everything).
    pub(crate) wide_edges: Vec<(EdgeId, Accuracy, Option<Extent3d>)>,
    pub(crate) at: Option<Extent3d>,
}

/// A wider rim entity of a face that [`Parts::accuracy_by`] asks about.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Held<'a> {
    /// A vertex.
    Vertex(VertexId),
    /// An edge, by its box grown by its own record and the resolution (`None`: it could
    /// not be boxed).
    Edge(Option<&'a Extent3d>),
}

/// Whether two boxes, either missing (read as everywhere), may hold points within `slack`
/// of each other.
fn boxes_meet(a: Option<&Extent3d>, b: Option<&Extent3d>, slack: f64) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => !a.are_disjoint(b, slack),
        _ => true,
    }
}

impl Parts {
    pub(crate) fn of(face: Face<'_>) -> Self {
        let mut vertices: Vec<VertexId> = Vec::new();
        let mut edges: Vec<EdgeId> = Vec::new();
        let off = face.accuracy();
        let mut records = Vec::new();
        let mut ends = Vec::new();
        for u in face.uses() {
            let ed = u.edge();
            vertices.push(u.start().id());
            edges.push(ed.id());
            records.extend(recorded(ed.accuracy()).map(|a| (ed.id(), a, ed)));
            for v in [ed.start(), ed.end()] {
                ends.extend(recorded(v.accuracy()).map(|a| (v.id(), a)));
            }
        }
        vertices.sort_unstable();
        vertices.dedup();
        edges.sort_unstable();
        edges.dedup();
        ends.retain(|&(_, a)| off.is_none_or(|b| a > b));
        ends.sort_unstable_by_key(|&(v, _)| v);
        ends.dedup_by_key(|&mut (v, _)| v);
        records.retain(|&(_, a, _)| off.is_none_or(|b| a > b));
        records.sort_unstable_by_key(|&(e, _, _)| e);
        records.dedup_by_key(|&mut (e, _, _)| e);
        // Widest first (ties by id), so the first one near decides and the narrower are
        // skipped. An edge is boxed only once it is wide.
        records.sort_by(|x, y| y.1.partial_cmp(&x.1).unwrap_or(core::cmp::Ordering::Equal));
        let wide_edges = records
            .into_iter()
            .map(|(e, a, ed)| (e, a, ed.bounding_box()))
            .collect();
        Self {
            vertices,
            edges,
            accuracy: face.rim_accuracy(),
            off_vertices: off,
            wide: ends,
            wide_edges,
            at: face.bounding_box(),
        }
    }

    /// The face's accuracy for an entity of the other operand: [`Parts::off_vertices`],
    /// widened to each wider edge's and vertex's record where `near` says the entity comes
    /// within that edge's or vertex's coincidence (the edges first, the cheaper test, widest
    /// first). Equal to [`Parts::accuracy`] for an entity near every wide entity, never
    /// past it.
    ///
    /// # Errors
    ///
    /// `near`'s.
    pub(crate) fn accuracy_by(
        &self,
        mut near: impl FnMut(Held<'_>, Accuracy) -> Result<bool, BooleanError>,
    ) -> Result<Option<Accuracy>, BooleanError> {
        let mut acc = self.off_vertices;
        let edges = self
            .wide_edges
            .iter()
            .map(|(_, a, b)| (Held::Edge(b.as_ref()), *a));
        let vertices = self.wide.iter().map(|&(v, a)| (Held::Vertex(v), a));
        for (held, a) in edges.chain(vertices) {
            if acc.is_some_and(|b| b >= a) {
                continue;
            }
            if near(held, a)? {
                acc = Some(a);
            }
        }
        Ok(acc)
    }

    /// Whether the face has a rim entity recorded past its pcurve bounds.
    pub(crate) fn has_wide(&self) -> bool {
        !self.wide.is_empty() || !self.wide_edges.is_empty()
    }

    /// The face's accuracy at the point `p` for a test at most `slack` from it: its
    /// pcurve bounds, widened to each wider edge whose box holds `p` within `slack` (an
    /// unboxed edge, everywhere). Its wider vertices are not read: the caller's own test
    /// at `p` reads them (as [`pair_accuracy`] reads the other face's).
    pub(crate) fn edges_at(&self, p: Point3, slack: f64) -> Option<Accuracy> {
        let mut acc = self.off_vertices;
        for &(_, a, ref b) in &self.wide_edges {
            if acc.is_some_and(|w| w >= a) {
                continue;
            }
            if b.as_ref().is_none_or(|b| b.contains_point(p, slack)) {
                acc = Some(a);
            }
        }
        acc
    }
}

/// The accuracies of A's face `fa` (its `pa`) and B's face `fb` (its `pb`) read where the
/// two meet ([`Parts::accuracy_by`]): a wider vertex of one counts where it lies within
/// coincidence of the other face (its foot not outside it), a wider edge where its box meets
/// the other face's (PF2329 S3; the cross check's pair reach, rulings 12-08). Read alike by
/// stage 4's face pairs and the classifier's sides along a section (PF1745).
///
/// # Errors
///
/// [`face_foot`]'s.
pub(crate) fn pair_accuracy(
    ops: Operands<'_>,
    faces: [(Face<'_>, &Parts); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<Accuracy>; 2], BooleanError> {
    let mut out = [None; 2];
    let copies = rounding_of_copies(ops.size()).mm();
    for (i, side) in Side::BOTH.into_iter().enumerate() {
        let (Some(&(_, mine)), Some(&(other, theirs))) = (faces.get(i), faces.get(1 - i)) else {
            continue;
        };
        let acc = mine.accuracy_by(|held, a| {
            // An edge's box is grown by its own record and the resolution, the other
            // face's by its rim's: boxes apart (past the rounding of copies) are near
            // nothing. A face with no box is read in full.
            let v = match held {
                Held::Edge(eb) => return Ok(boxes_meet(eb, theirs.at.as_ref(), copies)),
                Held::Vertex(v) => v,
            };
            let Some(w) = ops.of(side).vertex(v) else {
                return Ok(false);
            };
            let p = w.point();
            let slack0 = a.length().mm() + rounding_of_copies(size_of(&[p])).mm();
            let reach = ops.coincidence(Some(a), theirs.edges_at(p, slack0));
            // The face's box holds the face and its rim, grown by its accuracy: a vertex
            // further than `reach` (and the rounding of copies, as `vf`) from it is near
            // neither, so the surface foot is not sought (SD136). A face with no box is
            // read in full.
            let slack = reach + rounding_of_copies(size_of(&[p])).mm();
            if theirs.at.is_some_and(|b| !b.contains_point(p, slack)) {
                return Ok(false);
            }
            near_face(other, side.other(), p, reach, budget, stop)
        })?;
        if let Some(slot) = out.get_mut(i) {
            *slot = acc;
        }
    }
    Ok(out)
}

/// The accuracy of `fside`'s face (its `parts`) for the other side's edge `e`
/// ([`Parts::accuracy_by`]): a wider vertex of the face counts where it lies within
/// coincidence of the edge, inside it ([`vertex_on_edge`]) or at an end vertex; a wider
/// edge of the face where its box meets `e`'s (PF2329 S3).
/// Read alike by stage 2's edge-face test and stage 4's lying pieces (whose samples read it
/// where they are, [`face_accuracy_by_place`]).
///
/// # Errors
///
/// [`vertex_on_edge`]'s.
pub(crate) fn face_accuracy_for_edge(
    ops: Operands<'_>,
    parts: &Parts,
    fside: Side,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Accuracy>, BooleanError> {
    if !parts.has_wide() {
        return Ok(parts.off_vertices);
    }
    let Some(ed) = ops.of(fside.other()).edge(e) else {
        return Ok(parts.accuracy);
    };
    let copies = rounding_of_copies(ops.size()).mm();
    let mut eb: Option<Option<Extent3d>> = None;
    parts.accuracy_by(|held, a| {
        // Both boxes are grown by their own records and the resolution.
        let v = match held {
            Held::Edge(fb) => {
                let eb = eb.get_or_insert_with(|| ed.bounding_box());
                return Ok(boxes_meet(fb, eb.as_ref(), copies));
            }
            Held::Vertex(v) => v,
        };
        vertex_counts_for_edge(ops, fside, v, a, ed, budget, stop)
    })
}

/// Whether `fside`'s wider vertex `v` (recording `a`) counts for the other side's edge `ed`
/// ([`face_accuracy_for_edge`]): it lies within coincidence of an end vertex of `ed`, or of
/// `ed` inside it ([`vertex_on_edge`]).
fn vertex_counts_for_edge(
    ops: Operands<'_>,
    fside: Side,
    v: VertexId,
    a: Accuracy,
    ed: Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(w) = ops.of(fside).vertex(v) else {
        return Ok(false);
    };
    let at_end = ed.ends().iter().any(|&t| {
        ops.of(fside.other()).vertex(t).is_some_and(|x| {
            x.point().distance(w.point()) <= ops.coincidence(recorded(x.accuracy()), Some(a))
        })
    });
    Ok(at_end || vertex_on_edge(ops, fside, v, ed.id(), budget, stop)?.is_some())
}

/// [`face_accuracy_for_edge`] read where a point of the edge is: a record counts where it is
/// (research 98). `away` is the face's accuracy for the edge with its wider vertices left out;
/// each wider vertex that counts for the edge widens it only within its own ball, the
/// coincidence of its record and the edge's ([`ByPlace::at`]). Equal to
/// [`face_accuracy_for_edge`] in every vertex's ball that counts, never past it.
///
/// # Errors
///
/// [`vertex_on_edge`]'s.
pub(crate) fn face_accuracy_by_place(
    ops: Operands<'_>,
    parts: &Parts,
    fside: Side,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByPlace, BooleanError> {
    let Some(ed) = ops.of(fside.other()).edge(e) else {
        return Ok(ByPlace {
            away: parts.accuracy,
            edge: None,
            balls: Vec::new(),
        });
    };
    let edge = recorded(ed.accuracy());
    if !parts.has_wide() {
        return Ok(ByPlace {
            away: parts.off_vertices,
            edge,
            balls: Vec::new(),
        });
    }
    let copies = rounding_of_copies(ops.size()).mm();
    let eb = ed.bounding_box();
    let away = parts.accuracy_by(|held, _| match held {
        Held::Edge(fb) => Ok(boxes_meet(fb, eb.as_ref(), copies)),
        Held::Vertex(_) => Ok(false),
    })?;
    let mut balls = Vec::new();
    for &(v, a) in &parts.wide {
        if away.is_some_and(|w| w >= a) {
            continue;
        }
        if vertex_counts_for_edge(ops, fside, v, a, ed, budget, stop)?
            && let Some(w) = ops.of(fside).vertex(v)
        {
            balls.push((w.point(), a));
        }
    }
    Ok(ByPlace { away, edge, balls })
}

/// A face's accuracy for an edge of the other side, by where on the edge it is read
/// ([`face_accuracy_by_place`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ByPlace {
    /// Away from every ball.
    away: Option<Accuracy>,
    /// The edge's own record.
    edge: Option<Accuracy>,
    /// The wider vertices that count for the edge, each with its record.
    balls: Vec<(Point3, Accuracy)>,
}

impl ByPlace {
    /// The face's accuracy at `p`: [`ByPlace::away`], widened to each vertex whose ball (the
    /// coincidence of its record and the edge's) holds `p`.
    pub(crate) fn at(&self, ops: Operands<'_>, p: Point3) -> Option<Accuracy> {
        let mut acc = self.away;
        for &(w, a) in &self.balls {
            if acc.is_some_and(|b| b >= a) {
                continue;
            }
            if p.distance(w) <= ops.coincidence(Some(a), self.edge) {
                acc = Some(a);
            }
        }
        acc
    }

    /// The face's accuracy for the whole edge ([`face_accuracy_for_edge`]): the widest of
    /// [`ByPlace::away`] and every ball's record.
    pub(crate) fn widest(&self) -> Option<Accuracy> {
        self.balls.iter().fold(self.away, |w, &(_, a)| {
            if w.is_some_and(|w| w >= a) {
                w
            } else {
                Some(a)
            }
        })
    }

    /// The worse of the edge's own record and the face's accuracy at `p` ([`ByPlace::at`]):
    /// what a sample of the edge at `p` is read at.
    pub(crate) fn worst_at(&self, ops: Operands<'_>, p: Point3) -> Option<Accuracy> {
        let f = self.at(ops, p);
        if self.edge >= f { self.edge } else { f }
    }

    /// Whether `p` lies in the ball of a vertex that widens the face's accuracy past
    /// [`ByPlace::away`].
    pub(crate) fn in_ball(&self, ops: Operands<'_>, p: Point3) -> bool {
        self.at(ops, p) > self.away
    }
}

/// The faces the pairs name on each side, with their parts: built once, read by every
/// test and by the merge.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Touched(
    [BTreeMap<FaceId, Parts>; 2],
    RimMemo,
    OwnCrossings,
    Clear,
    SeamMemo,
    crate::fitted_touch::TouchMemo,
);

/// Each plane pair's rims ([`crate::geom::rims`]) once read, by the pair's face of `a` and of
/// `b`: stage 2's band tests, stage 4's closed form and the merge's coincident corners all
/// read the same pair's rims, whose `within` is a planar subtraction (PF3261, PF3262).
/// A memo of what the operands decide, so no part of what [`Touched`] answers.
#[derive(Debug, Default)]
struct RimMemo(std::sync::Mutex<BTreeMap<(FaceId, FaceId), scx_ssi::analytic::Rims>>);

impl RimMemo {
    fn read(
        &self,
    ) -> std::sync::MutexGuard<'_, BTreeMap<(FaceId, FaceId), scx_ssi::analytic::Rims>> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

impl Clone for RimMemo {
    fn clone(&self) -> Self {
        Self(std::sync::Mutex::new(self.read().clone()))
    }
}

impl PartialEq for RimMemo {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl Touched {
    /// The rims of `own`, a face of `side`, and `other`, a face of the other side, in that
    /// order ([`crate::geom::rims`]), read once per pair for the whole operation.
    // perf: one map lookup per ask; the rims (two boundary walks, and where the pair may have
    // a band two planar subtractions) once per plane pair rather than at each of stage 2's
    // band tests, stage 4's closed form and the coincident corners.
    pub(crate) fn rims(
        &self,
        ops: Operands<'_>,
        side: Side,
        own: Face<'_>,
        other: Face<'_>,
    ) -> scx_ssi::analytic::Rims {
        let (a, b) = match side {
            Side::A => (own, other),
            Side::B => (other, own),
        };
        let key = (a.id(), b.id());
        let cached = self.1.read().get(&key).copied();
        let rims = cached.unwrap_or_else(|| {
            let r = crate::geom::rims([a, b], ops.a.resolution());
            self.1.read().insert(key, r);
            r
        });
        match side {
            Side::A => rims,
            Side::B => rims.swapped(),
        }
    }

    /// The lines the pairs read for a fitted rim touch along ([`crate::fitted_touch`]).
    pub(crate) const fn touch_lines(&self) -> &crate::fitted_touch::TouchMemo {
        &self.5
    }

    /// Where the surfaces of `faces`, of `a` and of `b`, go on over their seams ([`OverSeams`]).
    pub(crate) fn over_seams<'a>(
        &self,
        ops: Operands<'a>,
        faces: [Face<'a>; 2],
        reach: f64,
    ) -> OverSeams<'a> {
        OverSeams::of(&self.4, ops, faces, reach)
    }

    /// The faces of `pairs` and their parts.
    pub(crate) fn of(ops: Operands<'_>, pairs: &[(FaceId, FaceId)]) -> Self {
        let mut t = Self::default();
        let [pa, pb] = &mut t.0;
        for &(fa, fb) in pairs {
            if let Some(f) = ops.a.face(fa) {
                pa.entry(fa).or_insert_with(|| Parts::of(f));
            }
            if let Some(f) = ops.b.face(fb) {
                pb.entry(fb).or_insert_with(|| Parts::of(f));
            }
        }
        t
    }

    /// The seams apart from the other side's walls (PF6253, [`OwnCrossings`]); none where these are
    /// not the faces of a whole stage 2.
    pub(crate) const fn apart(&self) -> &OwnCrossings {
        &self.2
    }

    /// The faces of the two sides proved clear of each other ([`Clear`]); none where these are not
    /// the faces of a whole stage 2.
    pub(crate) const fn clear(&self) -> &Clear {
        &self.3
    }

    /// The faces `faces` of `side` and their parts, nothing on the other side: the faces a
    /// wire edge of the other side is tested against (PT60).
    pub(crate) fn of_side(ops: Operands<'_>, side: Side, faces: &[FaceId]) -> Self {
        let mut t = Self::default();
        let [pa, pb] = &mut t.0;
        let map = match side {
            Side::A => pa,
            Side::B => pb,
        };
        for &f in faces {
            if let Some(face) = ops.of(side).face(f) {
                map.entry(f).or_insert_with(|| Parts::of(face));
            }
        }
        t
    }

    /// The faces of `side`, in id order.
    pub(crate) const fn faces(&self, side: Side) -> &BTreeMap<FaceId, Parts> {
        let [pa, pb] = &self.0;
        match side {
            Side::A => pa,
            Side::B => pb,
        }
    }

    /// The parts of `face` of `side`; a face not touched has none.
    pub(crate) fn parts(&self, side: Side, face: FaceId) -> Option<&Parts> {
        self.faces(side).get(&face)
    }
}

/// An entity of one side, for the sweep.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Ent {
    Vertex(VertexId),
    Edge(EdgeId),
    Face(FaceId),
}

impl Ent {
    const fn dim(self) -> u8 {
        match self {
            Self::Vertex(_) => 0,
            Self::Edge(_) => 1,
            Self::Face(_) => 2,
        }
    }
}

/// An entity and its box: a vertex's is its point grown by its coincidence, an edge's
/// and a face's their own (grown by accuracy and resolution). Two entities within
/// coincidence of each other have boxes that meet.
#[derive(Debug, Clone, Copy)]
struct Boxed {
    side: Side,
    ent: Ent,
    at: Extent3d,
}

/// The touched faces of both sides and their edges and vertices, each once, with boxes.
fn boxed(ops: Operands<'_>, touched: &Touched) -> Vec<Boxed> {
    let mut out = Vec::new();
    for side in Side::BOTH {
        let body = ops.of(side);
        let faces = touched.faces(side);
        let mut vertices: Vec<VertexId> = faces.values().flat_map(|p| p.vertices.clone()).collect();
        let mut edges: Vec<EdgeId> = faces.values().flat_map(|p| p.edges.clone()).collect();
        vertices.sort_unstable();
        vertices.dedup();
        edges.sort_unstable();
        edges.dedup();
        let vb = vertices.into_iter().filter_map(|v| {
            let vx = body.vertex(v)?;
            let c = ops.coincidence(recorded(vx.accuracy()), None);
            let at = Extent3d::from_point(vx.point())?.expanded(c)?;
            Some(Boxed {
                side,
                ent: Ent::Vertex(v),
                at,
            })
        });
        out.extend(vb);
        out.extend(edges.into_iter().filter_map(|e| {
            Some(Boxed {
                side,
                ent: Ent::Edge(e),
                at: body.edge(e)?.bounding_box()?,
            })
        }));
        out.extend(faces.iter().filter_map(|(&f, p)| {
            Some(Boxed {
                side,
                ent: Ent::Face(f),
                at: p.at?,
            })
        }));
    }
    out
}

/// The test two entities of opposite sides whose boxes meet call for: a vertex against
/// anything, an edge against a face. Edge against edge is found by edge against face (at
/// a hit near the face's boundary); face against face is BO2's.
const fn candidate(p: Boxed, q: Boxed) -> Option<Candidate> {
    let (p, q) = if p.ent.dim() <= q.ent.dim() {
        (p, q)
    } else {
        (q, p)
    };
    match (p.ent, q.ent) {
        (Ent::Vertex(v), Ent::Vertex(w)) => Some(match p.side {
            Side::A => Candidate::Vv(v, w),
            Side::B => Candidate::Vv(w, v),
        }),
        (Ent::Vertex(v), Ent::Edge(e)) => Some(Candidate::Ve(p.side, v, e)),
        (Ent::Vertex(v), Ent::Face(f)) => Some(Candidate::Vf(p.side, v, f)),
        (Ent::Edge(e), Ent::Face(f)) => Some(Candidate::Ef(p.side, e, f)),
        _ => None,
    }
}

/// The candidates among the touched entities: every opposite-side pair whose boxes meet,
/// by a sweep along x, deduplicated and sorted.
fn candidates(ops: Operands<'_>, touched: &Touched) -> Vec<Candidate> {
    let mut items = boxed(ops, touched);
    items.sort_by(|p, q| {
        p.at.x_min()
            .total_cmp(&q.at.x_min())
            .then((p.side, p.ent).cmp(&(q.side, q.ent)))
    });
    let mut out = Vec::new();
    let mut active: [Vec<Boxed>; 2] = [Vec::new(), Vec::new()];
    for &it in &items {
        let [aa, ab] = &mut active;
        aa.retain(|j| j.at.x_max() >= it.at.x_min());
        ab.retain(|j| j.at.x_max() >= it.at.x_min());
        let (mine, theirs) = match it.side {
            Side::A => (aa, &*ab),
            Side::B => (ab, &*aa),
        };
        out.extend(
            theirs
                .iter()
                .filter(|j| !j.at.are_disjoint(&it.at, 0.0))
                .filter_map(|&j| candidate(it, j)),
        );
        mine.push(it);
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Stage 2 over `pairs` (from [`crate::pairs::face_pairs`]).
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; a NURBS face or edge where
/// the operands meet is [`BooleanError::Unsupported`]; a surface's or boundary test's
/// failure on valid operands is [`BooleanError::Defect`].
pub(crate) fn interferences(
    ops: Operands<'_>,
    pairs: &[(FaceId, FaceId)],
    given: &Given,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, BooleanError> {
    let mut touched = Touched::of(ops, pairs);
    touched.2 = OwnCrossings::of(ops, pairs, sampling.common, budget, stop)?;
    let rails = given.rails(ops, sampling.proofs, budget, stop)?;
    let mut found = Found::default();
    let mut readings = Readings::promoting(sampling.promotes);
    for (held, faces) in crate::flat_dip::seams(ops, &touched, pairs, &mut readings, budget, stop)?
    {
        budget.charge(1)?;
        stop.check()?;
        touched.2.hold(held, faces);
    }
    for (side, v, f) in net_corners(ops, pairs, &mut readings, budget, stop)? {
        touched.2.part(side, v, f);
    }
    touched.3 = Clear::of(ops, &touched, pairs, given, &mut readings, budget, stop)?;
    let mut run = |found: &mut Found| -> Result<(), BooleanError> {
        for c in candidates(ops, &touched) {
            stop.check()?;
            if c.clear(ops, touched.clear(), budget, stop)? {
                continue;
            }
            match c {
                Candidate::Vv(va, vb) => {
                    found
                        .contacts
                        .extend(vv(ops, &touched, va, vb, budget, stop)?);
                }
                Candidate::Ve(s, v, e) => {
                    found
                        .contacts
                        .extend(ve(ops, &touched, s, v, e, budget, stop)?);
                }
                Candidate::Vf(s, v, f) => {
                    found
                        .contacts
                        .extend(vf(ops, &touched, s, v, f, sampling, budget, stop)?);
                }
                Candidate::Ef(s, e, f) => {
                    let (contacts, spans, apart) = ef(
                        ops,
                        &touched,
                        (given, &rails),
                        &mut readings,
                        sampling,
                        s,
                        e,
                        f,
                        budget,
                        stop,
                    )?;
                    found.contacts.extend(contacts);
                    found.spans.extend(spans);
                    found.apart.extend(apart);
                }
            }
        }
        crate::rolled_rim::touches_at_rims(ops, &touched, found, sampling, budget, stop)?;
        // perf: where a run beside an edge is dropped, the two readings of the spans below are
        // made again without it; elsewhere they are made once.
        let hits = found.contacts.len();
        read_spans(ops, &touched, found, sampling, budget, stop)?;
        let mut doubles = runs_beside_an_edge(ops, found, budget, stop)?;
        doubles.extend(runs_grazing_from_a_vertex(ops, found, budget, stop)?);
        doubles.sort_unstable();
        doubles.dedup();
        if !doubles.is_empty() {
            found.contacts.truncate(hits);
            drop_runs(ops, found, &doubles, budget, stop)?;
            read_spans(ops, &touched, found, sampling, budget, stop)?;
        }
        // PF3279: a crossing that is an end vertex's touch on the face is that vertex's.
        let held: BTreeSet<(Side, VertexId)> = found
            .contacts
            .iter()
            .flat_map(|c| {
                Side::BOTH
                    .into_iter()
                    .zip(c.members)
                    .filter_map(|(side, m)| match m.on {
                        On::Vertex(v) => Some((side, v)),
                        _ => None,
                    })
            })
            .collect();
        let mut touches = Vec::new();
        for (i, c) in found.contacts.iter().enumerate() {
            stop.check()?;
            let touch = crate::points::face_touch_of_vertex(
                ops,
                &touched,
                given,
                &found.contacts,
                &found.spans,
                &held,
                c,
                budget,
                stop,
            )?;
            touches.extend(touch.map(|t| (i, t)));
        }
        // rod-review-4 item 3: a crossing stage 3 merges into its vertex anyway is no reading
        // (nothing is cut, so nothing is removed or warned)
        if !touches.is_empty() {
            let absorbed = crate::points::absorbed_by_vertex(
                ops,
                &touched,
                &found.contacts,
                &touches,
                budget,
                stop,
            )?;
            touches = touches
                .into_iter()
                .zip(absorbed)
                .filter(|&(_, a)| !a)
                .map(|(t, _)| t)
                .collect();
        }
        let gone: BTreeSet<usize> = touches.iter().map(|&(i, _)| i).collect();
        found.touches.extend(touches.into_iter().map(|(_, t)| t));
        let mut i = 0_usize;
        found.contacts.retain(|_| {
            let kept = !gone.contains(&i);
            i += 1;
            kept
        });
        Ok(())
    };
    if let Err(e) = run(&mut found) {
        // the work past a sampled range is not bounded by what the stages read of it: the
        // call is refused at that edge, as it was before the range answered (80 `BO23m`)
        return Err(match (e, found.spans.iter().find(|s| s.ranged)) {
            (BooleanError::Exhausted { .. }, Some(s)) => {
                crate::geom::nurbs_at(s.edge, s.side, NurbsSite::Ranged)
            }
            (e, _) => e,
        });
    }
    found.touched = touched;
    found.readings = readings;
    Ok(found)
}

/// Adds to `found` the contacts its spans show: [`unnamed_crossings`], then
/// [`touches_on_lying`].
fn read_spans(
    ops: Operands<'_>,
    touched: &Touched,
    found: &mut Found,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let unnamed = unnamed_crossings(ops, touched, found, sampling, budget, stop)?;
    found.contacts.extend(unnamed);
    let on_lying = touches_on_lying(ops, found, budget, stop)?;
    found.contacts.extend(on_lying);
    touched
        .clear()
        .off_ends(ops, &mut found.contacts, budget, stop)
}

/// A span that runs from a vertex of its edge to a place inside the edge ([`run_from_vertex`]).
struct FromVertex {
    /// The vertex.
    vertex: VertexId,
    /// The edge's point at the inner end.
    at: Point3,
    /// The contact [`inner_end`] made there, by its place in the contacts.
    made: usize,
}

/// The contacts and spans read by the passes of [`runs_beside_an_edge`], charged one unit per
/// 64 in all: a unit is an evaluation or a search step, and an entry read and compared is a
/// small part of one.
/// Between passes only the entries past the last whole 64 are kept, not a running total: the
/// total passes 2^32 on arrays of a few ten thousand, and a 32-bit target's `usize` with it.
#[derive(Debug, Default)]
pub(crate) struct Scanned(u64);

impl Scanned {
    /// Charges a pass over `entries` more.
    pub(crate) fn pass(&mut self, entries: usize, budget: &mut Budget) -> Result<(), BooleanError> {
        // below 64 before, so the sum is far from the type's end
        let read = self.0 + entries as u64;
        self.0 = read % 64;
        budget.charge(read / 64)?;
        Ok(())
    }
}

/// Where `g` starts and ends if it runs from a vertex of its edge to a place inside it: the vertex, and
/// the edge's parameters there and at the inner end. `None` for a span with both ends at vertices or
/// neither.
fn vertex_run(ops: Operands<'_>, g: &Span) -> Option<(VertexId, [f64; 2])> {
    let ed = ops.of(g.side).edge(g.edge)?;
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    // an end of the edge by its point, as [`inner_end`] reads it: a span's end is read a
    // rounding off the interval's
    let coincidence = ops.coincidence(recorded(ed.accuracy()), None);
    let at_end = |x: f64, y: f64| curve.point(x).distance(curve.point(y)) <= coincidence;
    match (
        at_end(g.t.min(), interval.min()),
        at_end(g.t.max(), interval.max()),
    ) {
        (true, false) => Some((ed.ends()[0], [interval.min(), g.t.max()])),
        (false, true) => Some((ed.ends()[1], [interval.max(), g.t.min()])),
        _ => None,
    }
}

/// `g` as a run from a vertex of its edge to a place inside it ([`vertex_run`]), where [`inner_end`]
/// made one contact at that place. `None` for any other span, and for one whose inner end is on the
/// face's boundary, which is a place of its own.
fn run_from_vertex(
    ops: Operands<'_>,
    found: &Found,
    g: &Span,
    scanned: &mut Scanned,
    budget: &mut Budget,
) -> Result<Option<FromVertex>, BooleanError> {
    let Some((vertex, [_, inner])) = vertex_run(ops, g) else {
        return Ok(None);
    };
    let Some(EdgeShape::Curve { curve, .. }) = ops.of(g.side).edge(g.edge).map(Edge::shape) else {
        return Ok(None);
    };
    scanned.pass(found.contacts.len(), budget)?;
    let made = found.contacts.iter().position(|c| {
        let [mine, theirs] = match g.side {
            Side::A => c.members,
            Side::B => [c.members[1], c.members[0]],
        };
        !c.tangent
            && matches!(mine.on, On::Edge { edge, t } if edge == g.edge && t == inner)
            && matches!(theirs.on, On::Face { face, .. } if face == g.face)
    });
    Ok(made.map(|made| FromVertex {
        vertex,
        at: curve.point(inner),
        made,
    }))
}

/// Whether anything but the span `k` and the contact its end made is at that end: another
/// contact with a member there, or another span's end, within the larger of the two distances
/// they were read at (a distance that is not a number is within); or another contact whose
/// midpoint is within the larger of the two contacts' reaches of the made one's, which stage 3
/// would put at one point with it though both its members stand off the edge's
/// ([`crate::points`], asked here without its exceptions). The pin's `other_event_at_point`
/// (`duplicate_edge_run.rs`), which has no such midpoints.
fn other_event_at(ops: Operands<'_>, found: &Found, k: usize, run: &FromVertex) -> bool {
    let read = found.spans.get(k).map_or(f64::NAN, |g| g.read);
    let apart = |q: Point3, reach: f64| run.at.distance(q) > read.max(reach);
    let made = found.contacts.get(run.made);
    let joined = |c: &Contact| {
        made.is_none_or(|m| {
            let gap = m.mid().distance(c.mid());
            gap.is_nan() || gap <= m.reach.max(c.reach)
        })
    };
    let contact = found.contacts.iter().enumerate().any(|(i, c)| {
        i != run.made && (joined(c) || c.members.iter().any(|m| !apart(m.point, c.reach)))
    });
    contact
        || found.spans.iter().enumerate().any(|(i, s)| {
            i != k
                && match ops.of(s.side).edge(s.edge).map(Edge::shape) {
                    Some(EdgeShape::Curve { curve, .. }) => [s.t.min(), s.t.max()]
                        .into_iter()
                        .any(|t| !apart(curve.point(t), s.read)),
                    _ => true,
                }
        })
}

/// Whether the span `e` makes the run `g` of its neighbour edge: `e`'s edge is another edge of
/// `g`'s side that meets `g`'s at the run's vertex and shares a face with it, `e` is on the
/// same face of the other side from that vertex on, and the piece of `e` from the vertex to
/// its foot of the run's inner end is one line with the run to the distance the run was read
/// at, by the certified gap both ways. The foot only names the piece; the gaps prove it.
fn covers_run(
    ops: Operands<'_>,
    e: &Span,
    g: &Span,
    run: &FromVertex,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if e.side != g.side || e.face != g.face || e.edge == g.edge {
        return Ok(false);
    }
    let body = ops.of(g.side);
    let (Some(gd), Some(ed)) = (body.edge(g.edge), body.edge(e.edge)) else {
        return Ok(false);
    };
    let (
        EdgeShape::Curve { curve, .. },
        EdgeShape::Curve {
            curve: along,
            interval,
        },
    ) = (gd.shape(), ed.shape())
    else {
        return Ok(false);
    };
    if !ed.ends().contains(&run.vertex) || !ed.fins().any(|a| gd.fins().any(|b| a.face == b.face)) {
        return Ok(false);
    }
    let Some(foot) = edge_foot(ed, g.side, run.at, g.read, budget, stop)? else {
        return Ok(false);
    };
    if !(e.t.min() < foot.t && foot.t < e.t.max()) {
        return Ok(false);
    }
    let coincidence = ops.coincidence(recorded(ed.accuracy()), None);
    let [first, last] = ed.ends();
    let ends = [
        (first, interval.min(), e.t.min()),
        (last, interval.max(), e.t.max()),
    ];
    // an edge closed at the vertex may run from it either way
    for (v, end, from) in ends {
        if v != run.vertex || along.point(end).distance(along.point(from)) > coincidence {
            continue;
        }
        let Some(piece) = Extent1d::spanning(from, foot.t) else {
            continue;
        };
        if within_gap((curve, &g.t), (along, &piece), g.read, budget, stop)?
            && within_gap((along, &piece), (curve, &g.t), g.read, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether every point of `a` is within `reach` of `b`, certified. A gap the search leaves open
/// about the reach is not proved so: the two are then two lines, as a pair just past it is.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] where the budget or the stop ended
/// the search: nothing is known of the pair then.
pub(crate) fn within_gap(
    a: (&Curve, &Extent1d),
    b: (&Curve, &Extent1d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    stop.check()?;
    match scx_surface::curve_curve_gap(a.0, a.1, b.0, b.1, Aim::near(reach), budget, stop) {
        Ok(gap) => Ok(gap.upper() <= reach),
        Err(e) => {
            crate::returning::unproved(&e)?;
            Ok(matches!(e, GapError::Undecided { reached, .. } if reached.upper() <= reach))
        }
    }
}

/// The spans, by place, that are second copies of a neighbour edge's: two edges `e` and `g` of
/// one face meet at a vertex `v` and run beside each other from it, `e` lying on the other
/// side's face `f` past the place `p` where `g`, leaving it, is read off `f` (PF5098: the strip
/// of wall a full-depth chamfer leaves between a pocket's rim `e` and the chamfer's rail `g`,
/// which rises to the rim at `v`). Over the span of `g` from `v` to `p` the two are one line to
/// the reach, and `e`'s span makes it on `f`. Kept, `g`'s made it again, and its end `p`, where
/// `g` meets nothing, cut `e` there and ended the strip short of `v` between two edges lying
/// along each other. So `g` meets `f` at `v` alone, and the strip runs up to it as its own body
/// has it.
///
/// Only where all of these hold; any other span stays:
/// - `g`'s span runs from `v` to an end inside `g` and clear of `f`'s boundary
///   ([`run_from_vertex`]);
/// - nothing else that stage 2 finds is at that end, whichever of its readings found it
///   ([`other_event_at`]): a place where something meets `g` is no artefact of the reach;
/// - a span of `e` covers the run from `v` through `p` ([`covers_run`]), and that span stays. Of
///   two runs that each cover the other neither is dropped, whatever their order: nothing says
///   which of the two is the line.
///
/// The pin's `merge_runs_read_on_neighbour_edges` (`duplicate_edge_run.rs`, pin #29445 and
/// #29753), which reads the same two edges on the section curve: a run along `e` read on `g`,
/// or split at `g`, near `v` is one run along `e`. It samples the gap at 17 points.
// perf: per span that ends at a vertex of its edge and inside it, two passes over the contacts
// and two over the spans, charged to the budget ([`Scanned`]); for each span on the same face
// of an edge at that vertex that shares a face with it, one foot and two curve gaps.
pub(crate) fn runs_beside_an_edge(
    ops: Operands<'_>,
    found: &Found,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, BooleanError> {
    // each run that could go, with the spans that cover it
    let mut runs: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut scanned = Scanned::default();
    for (k, g) in found.spans.iter().enumerate() {
        stop.check()?;
        let Some(run) = run_from_vertex(ops, found, g, &mut scanned, budget)? else {
            continue;
        };
        scanned.pass(found.contacts.len() + 2 * found.spans.len(), budget)?;
        if other_event_at(ops, found, k, &run) {
            continue;
        }
        let mut by = Vec::new();
        for (i, e) in found.spans.iter().enumerate() {
            if covers_run(ops, e, g, &run, budget, stop)? {
                by.push(i);
            }
        }
        if !by.is_empty() {
            runs.push((k, by));
        }
    }
    let may_go: BTreeSet<usize> = runs.iter().map(|&(k, _)| k).collect();
    Ok(runs
        .into_iter()
        .filter(|(_, by)| by.iter().any(|i| !may_go.contains(i)))
        .map(|(k, _)| k)
        .collect())
}

/// The spans, by place, that are only the start of an edge leaving the other side's face `f`
/// slowly from a vertex `v` that lies on it (issue 3647: the edge between a curvature-continuous
/// round and the round over its end leaves the flat top both start at by the fourth power of the
/// way, so 0.11 mm of it are within coincidence of the top's plane). Kept, the span was a line
/// lying in `f`, a slit in it with the body on one side alone, and a union kept both sides of the
/// slit and both the body's faces: an edge of four fins that agree to second order, refused
/// (`NonManifold`). The edge meets `f` at `v`, and so do its faces.
///
/// Only where all of these hold; any other span stays:
/// - `f` is a plane, and the span runs from `v` to an end inside its edge ([`vertex_run`]) and clear
///   of `f`'s boundary ([`run_from_vertex`]), nothing else that stage 2 finds is at that end
///   ([`other_event_at`]), and `v` has a contact with `f` of its own, which stays;
/// - the edge is proved to leave `f` at `v` with no level stretch, however short, and to stand off it
///   on one side from there on;
/// - its two faces are proved to stay on that side with it, beside the whole span and as far to
///   either side as the span is long ([`crate::round_start`]).
///
/// The pin's `drop_grazing_edge_spurs` (`duplicate_edge_run.rs`), which reads the same stub on
/// the section curve of a face pair, drops it where nothing else is at its free end and keeps the
/// contact at the vertex.
// perf: per span on a plane that ends at a vertex of its edge and inside it, the proofs of
// [`crate::round_start`], each part charged where it is made; where they hold, passes over the
// contacts and the spans, charged ([`Scanned`]).
pub(crate) fn runs_grazing_from_a_vertex(
    ops: Operands<'_>,
    found: &Found,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, BooleanError> {
    let mut gone = Vec::new();
    let mut scanned = Scanned::default();
    for (k, g) in found.spans.iter().enumerate() {
        stop.check()?;
        // the geometry first: most spans end here, and none of it reads the contacts
        let Some(on) = ops.of(g.side.other()).face(g.face) else {
            continue;
        };
        let Surface::Plane(plane) = on.surface() else {
            continue;
        };
        let (Some(ed), Some((_, over))) = (ops.of(g.side).edge(g.edge), vertex_run(ops, g)) else {
            continue;
        };
        if !crate::round_start::leaves_with_its_faces(ed, over, plane, g.read, budget, stop)? {
            continue;
        }
        let Some(run) = run_from_vertex(ops, found, g, &mut scanned, budget)? else {
            continue;
        };
        if vertex_meets(ops, found, g, run.vertex, &mut scanned, budget, stop)? {
            scanned.pass(found.contacts.len() + found.spans.len(), budget)?;
            if !other_event_at(ops, found, k, &run) {
                gone.push(k);
            }
        }
    }
    Ok(gone)
}

/// Whether `v`, a vertex of `g`'s edge, has a contact of its own with `g`'s face: with the face, or
/// with an edge or a vertex the face is at.
///
/// perf: one pass over the contacts, and for each at `v` one over the fins of the edges at its other
/// member, all charged ([`Scanned`]).
fn vertex_meets(
    ops: Operands<'_>,
    found: &Found,
    g: &Span,
    v: VertexId,
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    scanned.pass(found.contacts.len(), budget)?;
    let other = ops.of(g.side.other());
    for c in &found.contacts {
        let [mine, theirs] = match g.side {
            Side::A => c.members,
            Side::B => [c.members[1], c.members[0]],
        };
        if !matches!(mine.on, On::Vertex(at) if at == v) {
            continue;
        }
        stop.check()?;
        if let On::Face { face, .. } = theirs.on {
            if face == g.face {
                return Ok(true);
            }
            continue;
        }
        for e in crate::points::edges_at(other, theirs.on) {
            scanned.pass(1 + e.fins().len(), budget)?;
            if e.fins().any(|f| f.face == g.face) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Takes the spans at `doubles` ([`runs_beside_an_edge`], [`runs_grazing_from_a_vertex`], in rising
/// order) out of `found`, each with the one contact its inner end made.
///
/// # Errors
///
/// [`BooleanError`] where the passes over the contacts exhaust `budget` or `stop` is set;
/// `found` is then as it was.
// perf: charged and stopped as the passes of [`runs_beside_an_edge`] are.
pub(crate) fn drop_runs(
    ops: Operands<'_>,
    found: &mut Found,
    doubles: &[usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let (mut made, mut scanned) = (BTreeSet::new(), Scanned::default());
    for g in doubles.iter().filter_map(|&k| found.spans.get(k)) {
        stop.check()?;
        made.extend(run_from_vertex(ops, found, g, &mut scanned, budget)?.map(|run| run.made));
    }
    let mut i = 0_usize;
    found.contacts.retain(|_| {
        i += 1;
        !made.contains(&(i - 1))
    });
    let mut k = 0_usize;
    found.spans.retain(|_| {
        k += 1;
        doubles.binary_search(&(k - 1)).is_err()
    });
    Ok(())
}

/// A touch of an edge on a face within coincidence of another edge of the same side lying on
/// that face (PF4608): the touch is on that edge too, as the pin classifies the point against
/// its own body's topology (`IIREdgeBrep`, an `Edge` point within the edge's tolerance) and
/// splits the edge there. A tangent hit of `e` (side `s`) inside face `f` (the other side)
/// within coincidence of a stage-2 span of `g` (side `s`, `g` not `e`) on `f` adds a touching
/// contact of `g`, at the hit's foot on it, with `f`; stage 3 merges it with the hit, so `g`'s
/// lying piece is cut at the touch and the touch is on the kept pieces' boundary. A pocket's
/// chamfer edge rising to the rim it is chamfered up to, `6.5e-7` under the band the rim lies
/// on: the touch on the band was on the chamfer edge alone, inside the rim's lying piece, and
/// the build refused it as no lone point (`NonManifold`).
///
/// perf: a pass over the tangent edge-face contacts; per such contact, one foot per span of its
/// side on its face.
fn touches_on_lying(
    ops: Operands<'_>,
    found: &Found,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let mut out = Vec::new();
    for c in found.contacts.iter().filter(|c| c.tangent) {
        for (side, [mine, theirs]) in [
            (Side::A, c.members),
            (Side::B, [c.members[1], c.members[0]]),
        ] {
            let (On::Edge { edge: e, .. }, On::Face { face: f, .. }) = (mine.on, theirs.on) else {
                continue;
            };
            let Some(ed) = ops.of(side).edge(e) else {
                continue;
            };
            for s in found
                .spans
                .iter()
                .filter(|s| s.side == side && s.face == f && s.edge != e)
            {
                stop.check()?;
                let Some(gd) = ops.of(side).edge(s.edge) else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = gd.shape() else {
                    continue;
                };
                let reach = ops.coincidence(recorded(gd.accuracy()), recorded(ed.accuracy()));
                let Some(foot) = edge_foot(gd, side, mine.point, reach, budget, stop)? else {
                    continue;
                };
                if foot.distance > reach {
                    continue;
                }
                match span_holds(curve, *interval, s.t, foot.t, reach) {
                    Some(true) => {}
                    Some(false) => continue,
                    None => {
                        return Err(BooleanError::Defect(BooleanDefect::LooseSpan {
                            operand: side.operand(),
                            edge: s.edge,
                        }));
                    }
                }
                let on = Member {
                    on: On::Edge {
                        edge: s.edge,
                        t: foot.t,
                    },
                    point: foot.point,
                };
                out.push(Contact::of(side, on, theirs, reach, true).owing(foot.owed, side, s.edge));
            }
        }
    }
    Ok(out)
}

/// The touch past `g` of the edge of the span `s`, which ends at its parameter `end` (the point `p`)
/// inside the boundary edge `g`, `foot` at `g`'s parameter: where the edge goes on over `g` along the
/// one face of `g` that holds no span of it, proved within the touch's own coincidence of that face and
/// inside its trim all the way to the touch, apart from the starting allowance
/// ([`crate::past_rim::stays_in`]). The touch's place in `found`. `None` leaves the end as it was:
/// where the span is only sampled, where another face of `g` holds none either, where the edge's next
/// place is anything but such a touch, and where the way is not proved.
// perf: read for the ends of spans near a boundary edge the other operand holds one side of: the
// index once a call of [`unnamed_crossings`], then a search in the edge's own contacts, its own spans
// on the faces of the two edges, and one gap search and one pass over the face's rim where a touch is
// found.
#[expect(clippy::too_many_arguments, reason = "one place of one span")]
fn touch_past_rim(
    ops: Operands<'_>,
    found: &Found,
    places: &Places,
    s: &Span,
    (end, p): (f64, Point3),
    (g, t2, foot): (EdgeId, f64, Point3),
    reach: f64,
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, BooleanError> {
    let fside = s.side.other();
    let (Some(ed), Some(gd)) = (ops.of(s.side).edge(s.edge), ops.of(fside).edge(g)) else {
        return Ok(None);
    };
    let (EdgeShape::Curve { curve, interval }, EdgeShape::Curve { curve: rim, .. }) =
        (ed.shape(), gd.shape())
    else {
        return Ok(None);
    };
    if s.ranged {
        return Ok(None);
    }
    // the fins of both edges, each asked once below
    scanned.pass(gd.fins().len() + ed.fins().len(), budget)?;
    let mut beyond = None;
    for fin in gd.fins() {
        stop.check()?;
        let on = (s.side, s.edge, fin.face);
        if fin.face == s.face || places.lies(on, (curve, end, p), reach, scanned, budget, stop)? {
            continue;
        }
        if beyond.is_some_and(|f| f != fin.face) {
            return Ok(None);
        }
        beyond = Some(fin.face);
    }
    let Some(beyond) = beyond else {
        return Ok(None);
    };
    let way = (curve, *interval);
    let touch = places.touch_past(
        &found.contacts,
        s,
        way,
        end,
        beyond,
        reach,
        scanned,
        budget,
        stop,
    )?;
    let Some((t, k)) = touch else {
        return Ok(None);
    };
    let (Some(face), Some(touch)) = (ops.of(fside).face(beyond), found.contacts.get(k)) else {
        return Ok(None);
    };
    for fin in ed.fins() {
        stop.check()?;
        let on = (fside, g, fin.face);
        if !places.lies(on, (rim, t2, foot), reach, scanned, budget, stop)? {
            return Ok(None);
        }
    }
    let way = [end, t];
    let within = touch.reach;
    let on = crate::past_rim::runs_on(curve, way, face.surface(), within, budget, stop)?
        && crate::past_rim::stays_in(
            ops,
            (fside, face),
            (curve, way),
            (gd, t2, foot),
            [reach, within],
            scanned,
            budget,
            stop,
        )?;
    Ok(on.then_some(k))
}

/// The contacts of an end of the edge `g` (`ends`), which may touch the edge `e` of `side` there, where none
/// of `contacts` names the crossing of the two within `r` of `p`. `None` where one does: the pass ends at
/// it. Each contact is paid for, and the stop read every 64.
pub(crate) fn unnamed<'c>(
    (side, e, (p, r)): (Side, EdgeId, (Point3, f64)),
    (g, ends): (EdgeId, Option<[VertexId; 2]>),
    contacts: impl Iterator<Item = &'c Contact>,
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<&'c Contact>>, BooleanError> {
    let mut held = Vec::new();
    for (k, c) in contacts.enumerate() {
        if k % 64 == 0 {
            stop.check()?;
        }
        scanned.pass(1, budget)?;
        let [ma, mb] = c.members;
        let (mine, theirs) = match side {
            Side::A => (ma, mb),
            Side::B => (mb, ma),
        };
        if matches!(mine.on, On::Edge { edge, .. } if edge == e)
            && matches!(theirs.on, On::Edge { edge, .. } if edge == g)
            && c.mid().distance(p) <= r
        {
            return Ok(None);
        }
        if let (On::Vertex(v), Some(ends)) = (theirs.on, ends)
            && ends.contains(&v)
        {
            held.push(c);
        }
    }
    Ok(Some(held))
}

/// The crossings no edge-face hit names (PF1876): an edge `e` lying on a face `f` of the other
/// side over a span whose end is on `f`'s boundary inside a boundary edge `g`, where `g` lies
/// along every face of `e` there and `e` along every face of `g`. Two pairs of coplanar faces,
/// each pair's common edge crossing the other's (the seams between two welds' square and
/// tapered bottoms in one floor): every face of either edge holds the other edge, so neither
/// edge crosses a face and no hit is made, though the two edges cross. Each such end is an
/// edge-edge contact of `e` and `g`, as a hit near the boundary makes in [`ef`], unless a
/// contact of the two names that place already. Anywhere an edge has a face no span of the
/// other side lies on, the edge-face test of that face names the crossing, and nothing is
/// added, except where that test found `e` touching the face beside `g` ([`touch_past_rim`]).
///
/// A span with an end near no boundary entity (PF2074 (2)) may run on past a crossing at a
/// small angle, over the band where the two edges are within reach: its edge's crossings
/// with each boundary edge `g` of the face that lies along the edge's faces are searched by
/// [`band_crossings`], as they are for every span on a sphere, whatever its ends are near. So are
/// those with a seam of the face, which a span runs over without ending (PF8138: the seam a healed
/// cone keeps leans across the rulings, and a cone of the other operand on it has a ruling for its
/// own).
fn unnamed_crossings(
    ops: Operands<'_>,
    touched: &Touched,
    found: &Found,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let mut out: Vec<Contact> = Vec::new();
    let (mut places, mut scanned) = (None, Scanned::default());
    // perf: a pass over the spans; boundary feet only at the ends of an edge whose every face
    // holds a span of the other side; one crossing search (`band_crossings`) per boundary edge
    // of the face where such an end is near none of it (PF2074), and for every such span on a
    // sphere (row PF7867)
    let lain: BTreeSet<(Side, FaceId)> = found
        .spans
        .iter()
        .map(|s| (s.side.other(), s.face))
        .collect();
    let all_lain = |side: Side, edge: EdgeId| {
        ops.of(side).edge(edge).is_some_and(|ed| {
            ed.fins().len() > 0 && ed.fins().all(|fin| lain.contains(&(side, fin.face)))
        })
    };
    // Whether `edge` of `side` (its point `at` at parameter `t`) lies on every face of
    // `other` (of the other side) by a span of stage 2 holding `t`, or ending within `reach`.
    let along_all = |side: Side, edge: EdgeId, t: f64, at: Point3, other: EdgeId, reach: f64| {
        let (Some(ed), Some(og)) = (ops.of(side).edge(edge), ops.of(side.other()).edge(other))
        else {
            return false;
        };
        let EdgeShape::Curve { curve, .. } = ed.shape() else {
            return false;
        };
        og.fins().len() > 0
            && og.fins().all(|fin| {
                found.spans.iter().any(|s| {
                    s.side == side
                        && s.edge == edge
                        && s.face == fin.face
                        && ((s.t.min() <= t && t <= s.t.max())
                            || [s.t.min(), s.t.max()]
                                .into_iter()
                                .any(|x| curve.point(x).distance(at) <= reach))
                })
            })
    };
    for s in &found.spans {
        stop.check()?;
        if !all_lain(s.side, s.edge) {
            continue;
        }
        let fside = s.side.other();
        let Some(ed) = ops.of(s.side).edge(s.edge) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            continue;
        };
        let acc = recorded(ed.accuracy());
        let coincidence = ops.coincidence(acc, None);
        // On a sphere the span's ends say nothing of the crossings between them: the box it is
        // read over is of latitudes and longitudes, which a trim of another frame need not
        // follow (row PF7867: a cap's seam under a split of the ball leant from it).
        let mut loose = ops
            .of(fside)
            .face(s.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)));
        for end in [s.t.min(), s.t.max()] {
            let p = curve.point(end);
            // an end of the edge is its vertex's
            if [interval.min(), interval.max()]
                .into_iter()
                .any(|x| curve.point(x).distance(p) <= coincidence)
            {
                continue;
            }
            let near = match boundary_near(
                ops,
                touched,
                fside,
                s.face,
                p,
                acc,
                (Some(s.edge), None),
                budget,
                stop,
            )? {
                Near::Edges(near) => near,
                Near::Clear => {
                    loose = true;
                    continue;
                }
                Near::Vertex(..) => continue,
            };
            for (g, t2, foot, r, owed) in near {
                // The touch past `g` the crossing rests on, where a face of `g` holds no span.
                let mut past = None;
                if all_lain(fside, g) {
                    if !along_all(fside, g, t2, foot, s.edge, r)
                        || !along_all(s.side, s.edge, end, p, g, r)
                    {
                        continue;
                    }
                } else {
                    let places = match &mut places {
                        Some(places) => places,
                        none => none.insert(Places::of(
                            &found.contacts,
                            &found.spans,
                            &mut scanned,
                            budget,
                            stop,
                        )?),
                    };
                    let rim = (g, t2, foot);
                    past = touch_past_rim(
                        ops,
                        found,
                        places,
                        s,
                        (end, p),
                        rim,
                        r,
                        &mut scanned,
                        budget,
                        stop,
                    )?;
                    if past.is_none() {
                        continue;
                    }
                }
                let ends = ops.of(fside).edge(g).map(Edge::ends);
                let own = (s.side, s.edge, (p, r));
                let all = found.contacts.iter().chain(&out);
                let Some(held) = unnamed(own, (g, ends), all, &mut scanned, budget, stop)? else {
                    continue;
                };
                if crate::points::touch_of_vertex(
                    ops,
                    &held,
                    s.side,
                    s.edge,
                    (g, t2),
                    r,
                    budget,
                    stop,
                )? {
                    continue;
                }
                let mut made = Contact::of(
                    s.side,
                    Member {
                        on: On::Edge {
                            edge: s.edge,
                            t: end,
                        },
                        point: p,
                    },
                    Member {
                        on: On::Edge { edge: g, t: t2 },
                        point: foot,
                    },
                    r,
                    false,
                )
                .owing(owed, fside, g);
                if let Some(touch) = past.and_then(|k| found.contacts.get(k)) {
                    made = made.resting_on(touch);
                }
                out.push(made);
            }
        }
        let edges: &[EdgeId] = match touched.parts(fside, s.face) {
            Some(parts) => &parts.edges,
            None => &[],
        };
        // A face's own seam (PF8138) does not end a span: an edge that runs over it goes on in
        // the face, so no end of the span shows where the two cross. Only a seam that lies along
        // every face of the edge can cross it unnamed: one that touches a face of it is put on the
        // edge there ([`crate::rolled_rim`]).
        // perf: one crossing search per span and seam where both lie on each other's faces and
        // not both are lines
        let seam = |g: EdgeId| {
            ops.of(fside)
                .edge(g)
                .is_some_and(|gd| gd.fins().len() > 1 && gd.fins().all(|fin| fin.face == s.face))
                && ed.fins().all(|fin| {
                    found
                        .spans
                        .iter()
                        .any(|x| x.side == fside && x.edge == g && x.face == fin.face)
                })
        };
        for &g in edges {
            if all_lain(fside, g) && (loose || seam(g)) {
                let made =
                    band_crossings(ops, found, &out, s, g, &along_all, sampling, budget, stop)?;
                out.extend(made);
            }
        }
    }
    Ok(out)
}

/// The crossings of edge `s.edge` (over the span `s`) with `g`, a boundary edge of the span's
/// face, where both lie on one plane within their coincidence and cross at so small an angle
/// that the span runs on past the crossing for the band where the two are within reach of
/// each other (PF2074 (2), the cubic strip w 3 h 1 r 3: W's top rail crosses the body's
/// inner top edge at about 3e-4 rad, and the span of either on the other's faces ends where
/// the band ends, at the reach from the other edge, so [`boundary_near`] finds no edge there
/// and no contact names the crossing).
///
/// The view is the normal of a plane face of one edge that the other lies on by a span: the
/// two edges meet where they meet seen along it (`PairEquations::Crossing`). A seam `g` of a curved
/// face is viewed along that face's normal ([`seam_view`]). The search runs
/// first to the edges' coincidence `r`, which answers the band as a stretch:
/// - a stretch or a point that is part of a touch at a vertex of either edge (the piece of one
///   edge from it to the vertex within reach of the other, [`crate::points::touch_of_vertex`])
///   is that vertex's, as is a point within reach of an end;
/// - a stretch whose two ends lie on one side of the other edge in the plane is a touch, and
///   no contact is made; the sides are the signs of `(g′ × (e − g))·n`, evaluated in interval
///   arithmetic, so each is certified;
/// - a stretch whose ends lie on opposite sides holds a crossing. It is found by the same
///   search over the stretch's ranges to the rounding of copies, which must answer exactly
///   one point, proved the only one there by the Krawczyk test: the crossing, a contact of
///   the two edges with reach `r` where its two points are within `r`;
/// - an end side that is not certified, a stretch with more than one crossing or none
///   proved, an unproved point, or a search that fails: undecided, and no contact is made
///   there, as before this search ran. A loose span that needed the crossing is still
///   reported by the later checks.
///
/// Two edges on one sphere (row PF7867) have no such view, nor need one: every place they are
/// within `r` in space is searched ([`together`]), and each point is a crossing. A stretch they
/// run together along is no crossing; its ends are asked as points are. A search not proved
/// whole makes no contact, and the result owes it ([`Owed::SphereEdgeMeetings`]).
///
/// Two lines are not searched: where they meet is closed form, and stage 2 places it. A
/// NURBS curve whose control points all lie on the line through its ends within the
/// rounding of copies (`Curve::line_within`: straight as far as the kernel can tell, as a
/// degree 1 curve of two points or a cubic recorded along a line) is a line here too. Two
/// such collinear edges meet all along their overlap, where the exact curves differ by
/// rounding only, so the search halved that whole run down to the coincidence and did not
/// end (`t_booleans` wedges less the grooved target, two degree 1 edges of one line; the
/// pin test of one weld's beads, a line edge of the tee along a straight cubic edge of the
/// bead over 6 mm).
///
/// Two circles that are one circle within the rounding of copies over the ranges searched
/// ([`one_circle`]) are not searched either, for the same reason: they meet all along their
/// overlap, a line of answers up to rounding, so no crossing there is isolated. Every answer
/// is then part of that band: a stretch or point ending at an end of `g`'s arc, which is
/// `g`'s vertex; or, where `g`'s arc covers the whole span, a stretch whose ends lie on
/// `g` up to rounding, whose sides are no crossing (the refining search over one circle
/// answers a stretch again, never one proved point). No contact can come of it, and the
/// search was costly on a long overlap (`ladder/02-booleans/025-flush-chord-layers-joined`:
/// two layered discs whose rims are arcs of one circle of radius 37, four searches of 12 to
/// 17 ms each, all answered by `g`'s vertices; SD283).
///
/// Nor are two pieces of one hyperbola ([`one_hyperbola`]): the outline of a flat on a cone, on
/// the body and on what its round takes off (row PF6586), two searches of 60 ms each with the
/// same answer.
///
/// Every boundary edge that the premise of [`unnamed_crossings`] holds for is tried, so there
/// is no nearest edge to choose and no tie. No distance is compared but the coincidence.
/// Decided up front: the second search refines the stretch the first answered, and runs only
/// where the first found a crossing; nothing is tried again after an undecided stretch.
#[allow(clippy::too_many_arguments)]
fn band_crossings(
    ops: Operands<'_>,
    found: &Found,
    out: &[Contact],
    s: &Span,
    g: EdgeId,
    along_all: &dyn Fn(Side, EdgeId, f64, Point3, EdgeId, f64) -> bool,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let (side, fside, e) = (s.side, s.side.other(), s.edge);
    let (Some(ee), Some(ge)) = (ops.of(side).edge(e), ops.of(fside).edge(g)) else {
        return Ok(Vec::new());
    };
    let (
        EdgeShape::Curve {
            curve: ec,
            interval: ei,
        },
        EdgeShape::Curve {
            curve: gc,
            interval: gi,
        },
    ) = (ee.shape(), ge.shape())
    else {
        return Ok(Vec::new());
    };
    let straight = rounding_of_copies(ops.size()).mm();
    if ec.line_within(*ei, straight).is_some() && gc.line_within(*gi, straight).is_some() {
        return Ok(Vec::new());
    }
    if let (Curve::Circle(a), Curve::Circle(b)) = (ec, gc)
        && one_circle(a, s.t, b, *gi, straight)
    {
        return Ok(Vec::new());
    }
    if let (Curve::Hyperbola(a), Curve::Hyperbola(b)) = (ec, gc)
        && one_hyperbola(a, s.t, b, *gi, straight)
    {
        return Ok(Vec::new());
    }
    // the faces of `edge` that `other` lies on by a span: the surface both edges lie on
    let under = |me: Side, edge: Edge<'_>, other: EdgeId| -> Vec<&Surface> {
        edge.fins()
            .filter(|fin| {
                found
                    .spans
                    .iter()
                    .any(|x| x.side == me.other() && x.edge == other && x.face == fin.face)
            })
            .filter_map(|fin| ops.of(me).face(fin.face).map(Face::surface))
            .collect()
    };
    let on: Vec<&Surface> = under(side, ee, g)
        .into_iter()
        .chain(under(fside, ge, e))
        .collect();
    let view = on
        .iter()
        .find_map(|s| match s {
            Surface::Plane(pl) => Some(*pl.frame().z()),
            _ => None,
        })
        .or_else(|| seam_view(ops, s, (ec, gc), (ge, *gi)));
    if view.is_none() && !on.iter().any(|s| matches!(s, Surface::Sphere(_))) {
        return Ok(Vec::new());
    }
    let r = ops.coincidence(recorded(ee.accuracy()), recorded(ge.accuracy()));
    let search = |n: Vec3, over: [Extent1d; 2], tol: f64, budget: &mut Budget| {
        ec.pair_zeros(
            over[0],
            gc,
            over[1],
            PairEquations::Crossing { view: n },
            tol,
            budget,
            stop,
        )
        .or_else(|x| match x {
            PropertyError::Exhausted(x) => Err(BooleanError::of_budget(x)),
            PropertyError::Stopped => Err(BooleanError::Cancelled),
            _ => Ok(Vec::new()),
        })
    };
    // the side of `g` (in the plane) that `e(t)` lies on, certified, or `None`
    let side_of = |n: Vec3, [t, u]: [f64; 2]| -> Option<bool> {
        let p = ec.point_over(Ivl::from(t));
        let jet = gc.jet_over::<Ivl, 1>(Ivl::from(u), Approach::Above);
        let sigma = jet.d[0].cross(p - jet.point).dot(n.map(Ivl::from));
        if sigma.lo > 0.0 {
            Some(true)
        } else if sigma.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    let mut made: Vec<Contact> = Vec::new();
    let places = if let Some(n) = view {
        search(n, [s.t, *gi], r, budget)?
    } else {
        // A stretch run together along ends where an edge does, whose vertex names the place,
        // or at a break of a curve, where the edges part: that place is asked as a point is.
        let Some(met) = together([(ec, s.t), (gc, *gi)], r, budget, stop)? else {
            // Not proved whole: no contact is made on what is not known, and the result
            // owes it.
            sampling.owe(Owed::SphereEdgeMeetings, [(side, e), (fside, g)], ops);
            return Ok(Vec::new());
        };
        let ends = met.run_ends([ec, gc], r);
        met.points
            .into_iter()
            .chain(ends)
            .map(|at| PairZero {
                at,
                within: [s.t, *gi],
                proved: true,
                to: None,
                sure: [None; 2],
            })
            .collect()
    };
    for z in places {
        stop.check()?;
        let ends = [Some(z.at), z.to].into_iter().flatten();
        let held: Vec<&Contact> = found.contacts.iter().chain(out).chain(&made).collect();
        let mut vertex = false;
        for [t, u] in ends.clone() {
            // a place of the span, which on a closed edge may stand turns from its interval
            let t = placed(ec, *ei, t, r, (side, e))?;
            let (pe, pg) = (ec.point(t), gc.point(u));
            vertex = vertex
                || [ei.min(), ei.max()]
                    .into_iter()
                    .any(|x| ec.point(x).distance(pe) <= r)
                || [gi.min(), gi.max()]
                    .into_iter()
                    .any(|x| gc.point(x).distance(pg) <= r)
                || crate::points::touch_of_vertex(ops, &held, side, e, (g, u), r, budget, stop)?
                || crate::points::touch_of_vertex(ops, &held, fside, g, (e, t), r, budget, stop)?;
            if vertex {
                break;
            }
        }
        if vertex {
            continue;
        }
        let [t, u] = match z.to {
            None if z.proved => z.at,
            None => continue,
            Some(to) => {
                let Some(n) = view else { continue };
                match (side_of(n, z.at), side_of(n, to)) {
                    (Some(a), Some(b)) if a == b => continue,
                    (Some(_), Some(_)) => {
                        let tol = rounding_of_copies(ops.size()).mm();
                        match search(n, z.within, tol, budget)?[..] {
                            [one] if one.proved && one.to.is_none() => one.at,
                            _ => continue,
                        }
                    }
                    _ => continue,
                }
            }
        };
        // the spans are asked where they stand, the contact is recorded on the edge
        let on = placed(ec, *ei, t, r, (side, e))?;
        let (pe, pg) = (ec.point(on), gc.point(u));
        if pe.distance(pg) > r
            || !along_all(fside, g, u, pg, e, r)
            || !along_all(side, e, t, pe, g, r)
        {
            continue;
        }
        let named = found.contacts.iter().chain(out).chain(&made).any(|c| {
            let [ma, mb] = c.members;
            let (mine, theirs) = match side {
                Side::A => (ma, mb),
                Side::B => (mb, ma),
            };
            matches!(mine.on, On::Edge { edge, .. } if edge == e)
                && matches!(theirs.on, On::Edge { edge, .. } if edge == g)
                && c.mid().distance(pe) <= r
        });
        if named {
            continue;
        }
        made.push(Contact::of(
            side,
            Member {
                on: On::Edge { edge: e, t: on },
                point: pe,
            },
            Member {
                on: On::Edge { edge: g, t: u },
                point: pg,
            },
            r,
            false,
        ));
    }
    Ok(made)
}

/// The view [`band_crossings`] looks along at a seam `g` of the curved face the span `s` lies
/// on: the face's normal at the middle of the one of the two edges that is a line, a ruling,
/// along which the normal does not turn, so it is the normal where they cross. A view can hide a
/// crossing, or show one of edges that pass each other at different depths: what it shows is taken
/// only where the two points themselves are within the edges' reach.
///
/// `None` where neither edge is a line: the normal turns along both, and one taken elsewhere is no
/// view of the place. A ball's at its seam's middle looks along the ball at its poles, and showed
/// the seams of a ball and its copy turned by `1e-5` as crossing beside a pole, where they run past
/// each other (row PF8517); two edges on a ball are searched in space instead. `None` too where `g` is no seam of the face, or the face is a net.
fn seam_view(
    ops: Operands<'_>,
    s: &Span,
    (ec, gc): (&Curve, &Curve),
    (ge, gi): (Edge<'_>, Extent1d),
) -> Option<Vec3> {
    if ge.fins().len() < 2 || ge.fins().any(|fin| fin.face != s.face) {
        return None;
    }
    let surface = ops.of(s.side.other()).face(s.face)?.surface();
    let at = match (ec, gc) {
        (_, Curve::Line(_)) => gc.point(gi.mid()),
        (Curve::Line(_), _) => ec.point(s.t.mid()),
        _ => return None,
    };
    let uv = match surface {
        Surface::Cylinder(c) => c.invert(at, None).foot().at,
        Surface::Cone(c) => c.invert(at, None).foot().at,
        _ => return None,
    };
    surface.normal(uv, [Approach::Above; 2]).map(|n| *n)
}

/// The parameters where the wire edge `e` of `side`, which no face of its body uses, meets
/// the other operand: each place it meets a face, an edge or a vertex of a face of the other
/// within coincidence, and the ends of each stretch where it lies on a face (PT60; the pin's
/// `sm_IntersectWireLaminaEdges`, `topology_intersector/p1.rs`). Sorted, each once. The tests
/// are the stage 2 tests of an edge of a face pair, so a wire is cut where a face edge would be.
///
/// # Errors
///
/// As [`interferences`].
pub(crate) fn wire_cuts(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BooleanError> {
    let Some(ed) = ops.of(side).edge(e) else {
        return Ok(Vec::new());
    };
    let Some(eb) = ed.bounding_box() else {
        return Ok(Vec::new());
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), None);
    let other = side.other();
    let faces: Vec<FaceId> = ops
        .of(other)
        .faces_meeting(eb.expanded(reach).unwrap_or(eb))
        .map(Face::id)
        .collect();
    let touched = Touched::of_side(ops, other, &faces);
    let at = |c: &Contact| {
        let [ma, mb] = &c.members;
        match (match side {
            Side::A => ma,
            Side::B => mb,
        })
        .on
        {
            On::Edge { edge, t } if edge == e => Some(t),
            _ => None,
        }
    };
    let mut ts: Vec<f64> = Vec::new();
    let mut readings = Readings::default();
    for &f in &faces {
        stop.check()?;
        let (contacts, spans, _) = ef(
            ops,
            &touched,
            (&Given::NONE, &Rails::default()),
            &mut readings,
            &mut Sampling::new(Proofs::Prove),
            side,
            e,
            f,
            budget,
            stop,
        )?;
        ts.extend(contacts.iter().filter_map(at));
        if let EdgeShape::Curve { curve, interval } = ed.shape() {
            let within = ops.coincidence(recorded(ed.accuracy()), None);
            for s in spans {
                for t in [s.t.min(), s.t.max()] {
                    ts.push(placed(curve, *interval, t, within, (side, e))?);
                }
            }
        }
    }
    let vertices: BTreeSet<VertexId> = touched
        .faces(other)
        .values()
        .flat_map(|p| p.vertices.iter().copied())
        .collect();
    for v in vertices {
        stop.check()?;
        if let Some(c) = ve(ops, &touched, other, v, e, budget, stop)? {
            ts.extend(at(&c));
        }
    }
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    Ok(ts)
}

/// PF605 step 1: where `d` (the distances of one run's ends, each measured once) are the
/// same gap read at several points, rounded each its own way: they spread by no more than
/// the rounding of copies at the run's size. The run is then within coincidence `reach` as
/// a whole when any end reads within it, as a tie within that rounding counts as touching
/// (the pin builds every tie: 88 "PF605, the design to start from"). `None` where the ends
/// spread wider: the edge is not parallel to what it is measured against, and each pair
/// keeps its own measure.
fn run_within(d: &[f64], size: f64, reach: f64) -> Option<bool> {
    let (lo, hi) = d
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
            (lo.min(x), hi.max(x))
        });
    // written so that a NaN distance reads no run
    (hi - lo <= rounding_of_copies(size).mm()).then_some(lo <= reach)
}

/// The largest coordinate of `ps`.
pub(crate) fn size_of(ps: &[Point3]) -> f64 {
    ps.iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()))
}

/// The ends of a straight edge: its line and the points at its interval's ends.
fn line_ends(ed: Edge<'_>) -> Option<(&Line, [Point3; 2])> {
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = ed.shape()
    else {
        return None;
    };
    Some((l, [l.point(interval.min()), l.point(interval.max())]))
}

/// The distance of `p` from the whole line `l`.
fn off_line(l: &Line, p: Point3) -> f64 {
    let d = l.direction();
    (p - l.origin()).cross(d).length() / d.length()
}

/// The reads of the pair of straight edges `e` of `side` and `g` of the other: each edge's
/// ends against the other's line, the ends themselves, and the pair's coincidence. `None`
/// where either is not straight.
fn line_reads(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    g: EdgeId,
) -> Option<([f64; 4], [Point3; 4], f64)> {
    let (ed, gd) = (ops.of(side).edge(e)?, ops.of(side.other()).edge(g)?);
    let ((l, [p, q]), (m, [r, s])) = (line_ends(ed)?, line_ends(gd)?);
    let reach = ops.coincidence(recorded(ed.accuracy()), recorded(gd.accuracy()));
    Some((
        [
            off_line(m, p),
            off_line(m, q),
            off_line(l, r),
            off_line(l, s),
        ],
        [p, q, r, s],
        reach,
    ))
}

/// PF605 step 1: whether the straight edge `e` of `side` and the straight edge `g` of the
/// other run along each other within coincidence, the verdict taken once over the whole run
/// and passed to the vertices at its ends: a vertex reads it in [`vertex_on_edge`] and
/// [`vv`]. One gap is read by every run that meets this one end to end with the same gap
/// (the edges of two parallel faces' rims, each pair of edges a rounding apart from the
/// next): the runs joined at their ends whose reads, with this one's, spread no wider than
/// the rounding of copies. They are one run, and one verdict ([`run_within`]) over all of
/// their reads, so no corner of it answers apart from another.
fn line_run(ops: Operands<'_>, side: Side, e: EdgeId, g: EdgeId) -> bool {
    let Some((d, pts, reach)) = line_reads(ops, side, e, g) else {
        return false;
    };
    let (mut reads, mut at) = (d.to_vec(), pts.to_vec());
    if run_within(&reads, size_of(&at), reach).is_none() {
        return false;
    }
    let ends = |s: Side, x: EdgeId| -> Vec<EdgeId> {
        let body = ops.of(s);
        body.edge(x).map_or_else(Vec::new, |ed| {
            ed.ends()
                .into_iter()
                .filter_map(|v| body.vertex(v))
                .flat_map(|v| v.edges().map(Edge::id))
                .collect()
        })
    };
    let mut seen = BTreeSet::from([(e, g)]);
    let mut next = vec![(e, g)];
    while let Some((x, y)) = next.pop() {
        let other = ends(side.other(), y);
        for x2 in ends(side, x) {
            for &y2 in &other {
                if !seen.insert((x2, y2)) {
                    continue;
                }
                let Some((d2, p2, _)) = line_reads(ops, side, x2, y2) else {
                    continue;
                };
                let (mut r, mut a) = (reads.clone(), at.clone());
                r.extend(d2);
                a.extend(p2);
                if run_within(&r, size_of(&a), reach).is_some() {
                    (reads, at) = (r, a);
                    next.push((x2, y2));
                }
            }
        }
    }
    run_within(&reads, size_of(&at), reach) == Some(true)
}

/// PF605 step 1: whether the straight edge `e` of `side` runs along the plane of the other
/// side's face `f` within coincidence, the verdict taken once over the whole edge (both
/// ends against the plane, [`run_within`]) and passed to its end vertices ([`vf`]).
fn plane_run(ops: Operands<'_>, side: Side, e: EdgeId, f: FaceId) -> bool {
    let (Some(ed), Some(fc)) = (ops.of(side).edge(e), ops.of(side.other()).face(f)) else {
        return false;
    };
    let (Some((_, [p, q])), Surface::Plane(pl)) = (line_ends(ed), fc.surface()) else {
        return false;
    };
    let (o, n) = (pl.frame().origin(), pl.frame().z());
    let reach = ops.coincidence(recorded(ed.accuracy()), fc.accuracy());
    let d = [(p - o).dot(*n).abs(), (q - o).dot(*n).abs()];
    run_within(&d, size_of(&[p, q, o]), reach) == Some(true)
}

/// PF605 step 1: the gap of the straight `line` over `interval` from the plane `surface`,
/// where the earlier stages matched the line to the plane and it is one run: its ends and
/// `miss` (the same gap read once more, by the pcurve writer's sample) spread no wider than
/// the rounding of copies, and the nearest is within `reach` by no more than that rounding,
/// a tie the contact stage counted as touching ([`run_within`]). The gap is the farthest of
/// the three. The ends' are read as bounds on where the stored line stands over the stored
/// plane ([`off_plane`]), so the gap bounds the true one, however the line is parameterised
/// (PF8382: a wall's rim read 2.4e-17 short was recorded nearer the other wall than it stands).
/// `None` for another surface, or a line that is not such a run or whose bounds are too wide to
/// tell.
pub(crate) fn plane_run_gap(
    line: &Line,
    interval: &Extent1d,
    surface: &Surface,
    miss: f64,
    reach: f64,
) -> Option<f64> {
    let Surface::Plane(pl) = surface else {
        return None;
    };
    let ends = [interval.min(), interval.max()];
    let [p, q] = ends.map(|t| line.point(t));
    let [h, k] = ends.map(|t| off_plane(line, t, pl));
    let d = [h, k, miss];
    if !d.iter().all(|x| x.is_finite()) {
        return None;
    }
    let size = size_of(&[p, q, pl.frame().origin()]);
    (run_within(&d, size, reach + rounding_of_copies(size).mm()) == Some(true))
        .then(|| d.into_iter().fold(0.0, f64::max))
}

/// A certified bound on how far the point of `line` at `t` stands from the plane through the
/// origin of `plane` along its x and y axes, in outward-rounded intervals: not finite, or a NaN,
/// where there is none.
fn off_plane(line: &Line, t: f64, plane: &Plane) -> f64 {
    let f = plane.frame();
    let [x, z] = [f.x(), f.z()].map(|d| d.as_vec().map(Ivl::from));
    // The y axis is not stored: it is `z` across `x`, and the two need not be square to a rounding.
    let n = x.cross(z.cross(x));
    let from = line.point_over(Ivl::from(t)) - f.origin().map(Ivl::from);
    (from.dot(n) / n.dot(n).sqrt()).mag()
}

/// Whether an edge at the vertex `v` of `side` runs along `theirs` (a straight run, as
/// `run` decides it for that edge).
fn at_run(ops: Operands<'_>, side: Side, v: VertexId, run: impl Fn(EdgeId) -> bool) -> bool {
    ops.of(side)
        .vertex(v)
        .is_some_and(|vx| vx.edges().any(|e| run(e.id())))
}

/// A vertex of `a` against a vertex of `b`: a distance, no work charged but for the faces at each where some
/// pair is proved clear.
fn vv(
    ops: Operands<'_>,
    touched: &Touched,
    va: VertexId,
    vb: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    if Candidate::Vv(va, vb).clear(ops, touched.clear(), budget, stop)? {
        return Ok(None);
    }
    Ok(vv_near(ops, touched, va, vb))
}

/// [`vv`] of two vertices not proved clear of each other.
fn vv_near(ops: Operands<'_>, touched: &Touched, va: VertexId, vb: VertexId) -> Option<Contact> {
    // PF6253: a seam's end apart from a wall is apart from that wall's vertices.
    if touched.apart().vertex(Side::A, va, walls_at(ops.b, vb))
        || touched.apart().vertex(Side::B, vb, walls_at(ops.a, va))
    {
        return None;
    }
    let (p, q) = (ops.a.vertex(va)?, ops.b.vertex(vb)?);
    let reach = ops.coincidence(recorded(p.accuracy()), recorded(q.accuracy()));
    // PF6889: the poles of two balls either side of a lens they cross round are two places.
    // perf: a read of both vertices' faces only where both are a ball's poles.
    if let (Some((k, x)), Some((s, y))) = (pole_of(ops.a, va), pole_of(ops.b, vb))
        && Ring::of(k, s, reach, ops.a.resolution().zone().mm())
            .is_some_and(|ring| ring.clear_of(x, reach) && ring.clear_of(y, reach))
    {
        return None;
    }
    let d = p.point().distance(q.point());
    // PF605 step 1: two ends of a run, apart across it (not along it), read its verdict,
    // within the rounding of copies
    let rounding = rounding_of_copies(size_of(&[p.point(), q.point()])).mm();
    let across = |e: EdgeId| {
        ops.a.edge(e).and_then(line_ends).is_some_and(|(l, _)| {
            let dir = l.direction();
            ((q.point() - p.point()).dot(dir) / dir.length()).abs() <= rounding
        })
    };
    let on = d <= reach
        || (d <= reach + rounding
            && at_run(ops, Side::A, va, |e| {
                across(e) && q.edges().any(|g| line_run(ops, Side::A, e, g.id()))
            }));
    on.then(|| {
        Contact::of(
            Side::A,
            Member {
                on: On::Vertex(va),
                point: p.point(),
            },
            Member {
                on: On::Vertex(vb),
                point: q.point(),
            },
            reach,
            false,
        )
    })
}

/// Whether the vertex `mine` of `side` and the vertex `theirs` of the other coincide ([`vv`]).
fn meet(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    mine: VertexId,
    theirs: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (va, vb) = match side {
        Side::A => (mine, theirs),
        Side::B => (theirs, mine),
    };
    Ok(vv(ops, touched, va, vb, budget, stop)?.is_some())
}

/// PF605: the one verdict on the pair of `side`'s vertex `v` and the other's edge `e`: the
/// edge's foot and the coincidence distance where the vertex is on the edge, else `None`.
/// Every stage that asks whether that vertex is on that edge reads this answer (the vertex
/// test [`ve`], and [`boundary_near`] at a point that is the vertex), so none measures the
/// pair again from a point of its own a rounding away.
pub(crate) fn vertex_on_edge(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeFoot, f64)>, BooleanError> {
    let (Some(vx), Some(ed)) = (ops.of(side).vertex(v), ops.of(side.other()).edge(e)) else {
        return Ok(None);
    };
    let p = vx.point();
    let reach = ops.coincidence(recorded(vx.accuracy()), recorded(ed.accuracy()));
    let slack = reach + rounding_of_copies(size_of(&[p])).mm();
    if !ed
        .bounding_box()
        .is_some_and(|b| b.contains_point(p, slack))
    {
        return Ok(None);
    }
    // PF605 step 1: a vertex at the end of a straight run along the edge reads the run's
    // verdict, so both ends of the run answer alike.
    let run = || at_run(ops, side, v, |x| line_run(ops, side, x, e));
    // On a curved NURBS edge the vertex is placed through the edge's foot, as the pin's
    // `drop_point` does, and the contact owes `NurbsEdgeFoot` for it.
    let Some(foot) = edge_foot(ed, side.other(), p, reach, budget, stop)?
        .filter(|f| f.distance <= reach || (f.distance <= slack && run()))
    else {
        return Ok(None);
    };
    // PF7694: a pole on the arc its ball cuts within the reach beside the edge is on the edge, which
    // stands for that arc ([`crate::faceface::dip_closed`]), whatever the edge's other face says.
    // perf: a read of the vertex's faces per vertex on an edge; two closed forms only for a pole.
    let zone = ops.a.resolution().zone().mm();
    if let (Some((k, at)), EdgeShape::Curve { curve, .. }) = (pole_of(ops.of(side), v), ed.shape())
        && ed.fins().any(|fin| {
            let wall = ops.of(side.other()).face(fin.face).map(Face::surface);
            let Some(Surface::Plane(p)) = wall else {
                return false;
            };
            Ring::on_plane(k, p, reach, zone).is_some_and(|ring| {
                ring.ends_at(p, (curve, fin.sense), reach) && ring.holds(at, reach)
            })
        })
    {
        return Ok(Some((foot, reach)));
    }
    // PF2882: a sphere's pole apart from a face the edge lies on is apart from the edge.
    for fin in ed.fins() {
        if let Some(g) = ops.of(side.other()).face(fin.face)
            && pole_apart(ops, side, v, g, None, reach, budget, stop)?
        {
            return Ok(None);
        }
    }
    Ok(Some((foot, reach)))
}

/// A vertex of `side` against an edge of the other: the edge's foot, inside the edge.
fn ve(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    // PF6253: a seam's end apart from a wall is apart from that wall's rims.
    let rim = ops.of(side.other()).edge(e);
    let walls = rim.iter().flat_map(|r| r.fins()).map(|fin| fin.face);
    if touched.apart().vertex(side, v, walls) {
        return Ok(None);
    }
    let Some(vx) = ops.of(side).vertex(v) else {
        return Ok(None);
    };
    let p = vx.point();
    let Some((
        EdgeFoot {
            t,
            point: foot,
            owed,
            ..
        },
        reach,
    )) = vertex_on_edge(ops, side, v, e, budget, stop)?
    else {
        return Ok(None);
    };
    Ok(Some({
        Contact::of(
            side,
            Member {
                on: On::Vertex(v),
                point: p,
            },
            Member {
                on: On::Edge { edge: e, t },
                point: foot,
            },
            reach,
            false,
        )
        .owing(owed, side.other(), e)
    }))
}

/// A vertex of `side` against a face of the other: the face's foot, inside the face. A
/// foot `Near` the boundary is left to the vertex-vertex and vertex-edge tests, which
/// must then find a boundary entity within coincidence. On a NURBS face the foot is the
/// decision site [`DecisionSite::SurfaceFoot`] ([`Sampling`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn vf(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    v: VertexId,
    f: FaceId,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let (Some(vx), Some(fc), Some(parts)) = (
        ops.of(side).vertex(v),
        ops.of(side.other()).face(f),
        touched.parts(side.other(), f),
    ) else {
        return Ok(None);
    };
    let p = vx.point();
    let acc = recorded(vx.accuracy());
    // PF1745: a wider vertex of the face holds it only within its coincidence of `p`.
    // PF2329 S3: a wider edge only where its box holds `p` within the vertex's record.
    let copies = rounding_of_copies(size_of(&[p])).mm();
    let face_acc = parts.accuracy_by(|held, a| {
        Ok(match held {
            Held::Edge(b) => {
                let slack = acc.map_or(0.0, |x| x.length().mm()) + copies;
                b.is_none_or(|b| b.contains_point(p, slack))
            }
            Held::Vertex(w) => ops
                .of(side.other())
                .vertex(w)
                .is_some_and(|w| w.point().distance(p) <= ops.coincidence(acc, Some(a))),
        })
    })?;
    let reach = ops.coincidence(acc, face_acc);
    let slack = reach + rounding_of_copies(size_of(&[p])).mm();
    if !parts.at.is_some_and(|b| b.contains_point(p, slack)) {
        return Ok(None);
    }
    let about = || {
        let mut at = vec![(side.other(), f)];
        at.extend(vx.edges().flat_map(Edge::fins).map(|fin| (side, fin.face)));
        at.sort();
        at.dedup();
        at
    };
    // A route chosen up front, never a retry: every kind but NURBS answers by its closed
    // form or the certified search alike.
    let nurbs = matches!(fc.surface(), Surface::Nurbs(_));
    // The fork's state is its own, made for the call (vet V2): the budget and stop lent.
    let foot = sampling.proofs.fork_decision_when(
        DecisionSite::SurfaceFoot,
        &mut (&mut *budget, stop),
        (),
        |_, ()| Ok(nurbs),
        |run, ()| face_foot(fc, side.other(), p, run.0, run.1).map_err(Refusal::of),
        |run, l, ()| sampled::face_foot(l, fc, side.other(), p, reach, run.0, run.1),
    );
    let foot = sampling.keep(foot, about)?;
    // A vertex past the reach inside a plane band of one of its own plane faces with the
    // face (PF3261, PF3262: a cap's corner in a gap narrower than the tolerance past the
    // band, folded in) is on the face: the band is one place of the two. Its contact holds
    // it at its measured distance (the merge records it on the vertex, `imprint`), and its
    // walls are not read apart (they lie in the band, cap-review-5 FIX 4).
    // perf: the band's closed form per plane wall, only for a vertex past the reach of a
    // plane face.
    let banded = foot.distance > reach
        && fc.uv_box().is_some_and(|oe| {
            walls_at(ops.of(side), v).into_iter().any(|w| {
                ops.of(side)
                    .face(w)
                    .is_some_and(|own| in_plane_band((ops, side, touched), own, fc, &oe, p, reach))
            })
        });
    let reach = if banded {
        foot.distance + rounding_of_copies(size_of(&[p])).mm()
    } else {
        reach
    };
    // PF605 step 1: a vertex at the end of a straight run along the face's plane reads the
    // run's verdict, within the rounding of copies.
    if foot.distance > reach
        && !(foot.distance <= slack && at_run(ops, side, v, |e| plane_run(ops, side, e, f)))
    {
        return Ok(None);
    }
    // PF2882: a sphere's pole whose sphere crosses the face beyond the reach is apart.
    // PF6253: so is a seam's end apart from the wall.
    if touched.apart().vertex(side, v, [f])
        || pole_apart(ops, side, v, fc, Some(foot.uv), reach, budget, stop)?
    {
        return Ok(None);
    }
    // PF1745: a vertex whose own wall crosses the face's plane beyond the reach is apart.
    // perf: the walls' feet only where the reach is wider than the resolution.
    if !banded
        && wider_than_resolution(ops, reach)
        && apart_by_own_wall(
            ops,
            side,
            walls_at(ops.of(side), v),
            p,
            fc,
            reach,
            budget,
            stop,
        )?
    {
        return Ok(None);
    }
    let fside = side.other();
    match foot.side {
        None => Err(undecided(fc, fside, f)),
        Some(UvSide::Outside) => Ok(None),
        Some(s) => {
            let near = boundary_near(
                ops,
                touched,
                fside,
                f,
                foot.point,
                acc,
                (None, Some(v)),
                budget,
                stop,
            )?;
            match near {
                Near::Clear if s == UvSide::Inside => Ok(Some(
                    Contact::of(
                        side,
                        Member {
                            on: On::Vertex(v),
                            point: p,
                        },
                        Member {
                            on: On::Face {
                                face: f,
                                uv: foot.uv,
                            },
                            point: foot.point,
                        },
                        reach,
                        false,
                    )
                    .in_band(banded),
                )),
                // PF605: the foot reads on the rim, but the vertex's one verdict against
                // the rim's vertices and edges says apart. The face's nearest point there is
                // its rim, so the vertex is apart from the face as from the rim: its foot
                // distance and its rim distance are one length rounded twice (19699: a draft
                // cylinder's vertex 1e-5 out from a turned pad's rim read 9.9999999996e-6
                // from the face and 1.0000000007e-5 from the rim). A rim with no entity at
                // the foot itself is still the defect.
                Near::Clear => {
                    let rim = boundary_near(
                        ops,
                        touched,
                        fside,
                        f,
                        foot.point,
                        acc,
                        (None, None),
                        budget,
                        stop,
                    )?;
                    match rim {
                        Near::Clear => Err(near_without(fside, f)),
                        Near::Vertex(..) | Near::Edges(_) => Ok(None),
                    }
                }
                Near::Vertex(..) | Near::Edges(_) => Ok(None),
            }
        }
    }
}

/// Whether `point`, where edge `ed` crosses the surface `other` (its extent `oe`), lies in a
/// band of `other` with the wall of one of `ed`'s own faces ([`scx_ssi::analytic::in_band`],
/// the one decision stage 4 makes its bands by): the edge lies on its own wall, and over the
/// band that wall is within the tolerance of `other`, so the whole stretch of the edge there
/// lies in the band.
fn in_band_of(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    oe: &Extent2d,
    point: Point3,
    tol: f64,
) -> bool {
    ed.fins().any(|fin| {
        ops.of(side).face(fin.face).is_some_and(|own| {
            own.uv_box().is_some_and(|ue| {
                scx_ssi::analytic::in_band(
                    (own.surface(), &ue),
                    (other.surface(), oe),
                    point,
                    Length::from_mm(tol),
                    ops.a.resolution().zone(),
                    // The faces read as stage 4 reads them (`geom::rims`).
                    touched.rims(ops, side, own, other),
                )
            })
        })
    })
}

/// Whether `point`, where the line edge `ed` crosses the plane face `other` (its extent `oe`),
/// lies in the band about the crossing of `other` with one of `ed`'s own plane faces, and so
/// do both ends of the edge (PF3261, PF3262): the band is convex in that face's plane, so the
/// whole edge lies in it.
fn in_plane_band_end_to_end(
    at: (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    oe: &Extent2d,
    point: Point3,
    tol: f64,
) -> bool {
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return false;
    };
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    ed.fins().any(|fin| {
        at.0.of(at.1).face(fin.face).is_some_and(|own| {
            [point, ends[0], ends[1]]
                .into_iter()
                .all(|p| in_plane_band(at, own, other, oe, p, tol))
        })
    })
}

/// Whether `p` lies in the band about the crossing of the plane faces `own` (of `side`) and
/// `other` (its extent `oe`), as stage 4 reads it ([`scx_ssi::analytic::in_band`] with the
/// faces' rims, `geom::rims`). `false` unless both are planes.
fn in_plane_band(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    oe: &Extent2d,
    p: Point3,
    tol: f64,
) -> bool {
    matches!(
        (own.surface(), other.surface()),
        (Surface::Plane(_), Surface::Plane(_))
    ) && own.uv_box().is_some_and(|ue| {
        scx_ssi::analytic::in_band(
            (own.surface(), &ue),
            (other.surface(), oe),
            p,
            Length::from_mm(tol),
            ops.a.resolution().zone(),
            touched.rims(ops, side, own, other),
        )
    })
}

/// Whether `p` lies within `reach` of `face` of `side`: its foot on the surface within
/// `reach` and inside the face's region, or, off the region, the face's rim within `reach`
/// (a rim vertex, or a foot on a rim edge).
///
/// # Errors
///
/// [`face_foot`]'s and [`edge_foot`]'s.
pub(crate) fn near_face(
    face: Face<'_>,
    side: Side,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let foot = face_foot(face, side, p, budget, stop)?;
    if foot.distance > reach {
        return Ok(false);
    }
    if foot.side != Some(UvSide::Outside) {
        return Ok(true);
    }
    // The foot is off the face's region: the ball meets the face only at its rim.
    for u in face.uses() {
        let ed = u.edge();
        if [ed.start(), ed.end()]
            .iter()
            .any(|q| q.point().distance(p) <= reach)
        {
            return Ok(true);
        }
        if edge_foot(ed, side, p, reach, budget, stop)?.is_some_and(|f| f.distance <= reach) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces at vertex `v` of `body`, each once, in id order.
pub(crate) fn walls_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = body
        .vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(|e| e.fins().map(|fin| fin.face))
        .collect();
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// PF2882: whether the vertex `v` of `side`, a pole of the sphere its faces lie on, is apart
/// from `other` (a face of the other side): its sphere meets `other` nowhere within `reach`
/// of the pole, and the pole is within `reach` of `other` only because the two surfaces
/// cross farther on at a small angle.
///
/// A pole is no corner: the sphere is smooth there, and its vertex is where the uv
/// collapses, not a place of the shape. A point of a smooth surface lies on another surface
/// only where the two surfaces meet, and that meeting is the sections' (stage 4); a pole in
/// the band of a shallow crossing (two equal balls whose centres are `d` apart square to
/// their axes: each pole stands `d^2 / 2r` from the other ball while the crossing circle
/// passes `d / 2` from it) is no more on the other face than any point of that band.
///
/// Read to second order from the pole: the pole's height `h` over `other` at its foot, the
/// angle `a` between the two normals, and the bend of both surfaces (the sphere's `1 / r`,
/// `other`'s greatest curvature `k` near the foot, [`bend_bound`]). Within `reach` of the
/// pole the gap between the two surfaces closes by at most about `sin a * reach` from the
/// tilt and `(1 / r + k) * reach^2 / 2` from the bend (bounded with the higher orders and
/// the arc against its chord in the code). Apart only where what is left of `|h|` is beyond
/// the rounding of the pole's coordinates:
/// a pole on the face to within that rounding (a ball inscribed in a cylinder's end touches
/// its wall at the pole) meets it there, and a gap that a bend may close within `reach` (a
/// ball resting on another, PF2882's review counter-case) is no proof of apart. A NURBS or
/// procedural `other` has no bound read here: never apart. The crossing the band belongs to
/// must also be found, to first order (`s = |h| / sin a` along the sphere's steepest way
/// towards `other`, pushed back onto the sphere, within `reach` of `other`, [`near_face`]),
/// so stage 4 reads that meeting as a section of its own, as [`apart_by_own_wall`] reads a
/// planar wall's; this only narrows. A cone's apex and a torus's pole are not smooth: not
/// asked. The vertex where a ring torus's two seams meet is as smooth a place as a pole, and is
/// asked the same of a plane ([`smooth_at`], PF8672). A pole the gap does not keep apart is still apart where it stands between `other`
/// and a face of the same side on its far side, the two more than the reach apart
/// ([`between_faces`], PF6219).
///
/// # Errors
///
/// [`face_foot`]'s and [`near_face`]'s.
// perf: one foot (and one more near the crossing) per sphere pole within reach of an
// analytic face, edge or edge end of the other side; nothing for any other vertex.
fn pole_apart(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    other: Face<'_>,
    known: Option<Point2>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if matches!(other.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok(false);
    }
    let Some((k, p)) = smooth_at(ops.of(side), v) else {
        return Ok(false);
    };
    if let Some(told) = clear_of((k, 0.0), p, (ops, side, other), known, reach, budget, stop)? {
        return Ok(told);
    }
    between_faces(ops, side, v, other, reach, budget, stop)
}

/// The centre of the round of the ball or the ring `k` through its point `p` that the normal there
/// runs from, and the least radius `k` bends by. `None` for any other surface.
fn round_through(k: &Surface, p: Point3) -> Option<(Point3, f64)> {
    match k {
        Surface::Sphere(k) => Some((k.frame().origin(), k.radius().mm())),
        Surface::Torus(t) => {
            let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
            let out = ((p - o) - z * (p - o).dot(z)).normalized()?;
            Some((o + *out * t.major().mm(), 1.0 / bend_bound(k, p, 0.0)?))
        }
        _ => None,
    }
}

/// Whether the place `p` of the surface `k`, smooth there, is apart from `other`, a face of the side
/// across from `side` ([`pole_apart`]); the face `p` is on may stand off `k` by the distance beside
/// it. `None` for a pole within the reach that the gap does not keep apart, which may still stand between
/// two faces.
fn clear_of(
    (k, off): (&Surface, f64),
    p: Point3,
    (ops, side, other): (Operands<'_>, Side, Face<'_>),
    known: Option<Point2>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    // A ring's vertex is asked of a plane alone (PF8672), where its seams' touches are told by the
    // same measure (`seam_at_plane`).
    if !matches!(k, Surface::Sphere(_)) && !matches!(other.surface(), Surface::Plane(_)) {
        return Ok(Some(false));
    }
    // The foot the caller holds (the vertex's, or an end hit's uv on the face itself), else
    // one more.
    let (uv, at) = if let Some(uv) = known {
        (uv, other.surface().point(uv))
    } else {
        let f = face_foot(other, side.other(), p, budget, stop)?;
        (f.uv, f.point)
    };
    if p.distance(at) > reach {
        return Ok(Some(false));
    }
    // PF7694: a pole inside the cap a ball sinks through a plane, away from the rim, as inside the lens
    // of two balls: however shallow, the two meet on their circle alone.
    if let Surface::Sphere(k) = k
        && Ring::with(k, other.surface(), reach, ops.a.resolution().zone().mm())
            .is_some_and(|ring| ring.clear_of(p, reach))
    {
        return Ok(Some(true));
    }
    let Some(ng) = other.surface().normal(uv, [Approach::Above; 2]) else {
        return Ok(Some(false));
    };
    // The centre of the surface's round through the vertex that its normal there runs from, and the
    // least radius it bends by.
    let Some((c, r)) = round_through(k, p) else {
        return Ok(Some(false));
    };
    let Some(no) = (p - c).normalized() else {
        return Ok(Some(false));
    };
    let h = (p - at).dot(*ng);
    let w = *ng - *no * ng.dot(*no);
    let sin = w.length();
    if sin <= 0.0 {
        return Ok(Some(false));
    }
    // The arc from the pole that holds every point of the sphere within `reach` of it (a
    // chord `c` is an arc of at most `c (1 + (c / r)^2)` while `c / r` is at most a half).
    let x = reach / r;
    if x > 0.5 {
        return Ok(Some(false));
    }
    let arc = reach * (1.0 + x * x);
    // How far from the foot, across `other`'s normal, those points stand: the pole's own
    // offset (none for an exact foot) and the arc.
    let across = ((p - at) - *ng * h).length() + arc;
    // Those points of `other` stand within `across` of the foot across its normal and, while
    // `y` below is at most a half, rise at most `0.27 * across` along it: all within
    // `2 * across` of the foot.
    let Some(bend) = bend_bound(other.surface(), at, 2.0 * across) else {
        return Ok(Some(false));
    };
    let y = bend * across;
    if y > 0.5 {
        return Ok(Some(false));
    }
    // The gap along `other`'s normal closes by at most: the tilt, `sin a` per unit of the
    // sphere's tangent step (at most the arc); the sphere's fall from its tangent plane,
    // `r (1 - cos(arc / r))`, at most `arc^2 / 2r`; `other`'s rise from its tangent plane at
    // the foot, `(1 - sqrt(1 - y^2)) / bend`, at most `bend across^2 / 2 (1 + y^2)` for `y`
    // at most a half.
    let left =
        h.abs() - sin * arc - arc * arc / (2.0 * r) - bend * across * across / 2.0 * (1.0 + y * y);
    let kept = match (k, other.surface()) {
        // the same with nothing given away, as the ring's seams are told (`seam_at_plane`)
        (Surface::Torus(_), Surface::Plane(plane)) => passes_by((k, off), p, plane, reach),
        _ => left > rounding_of_copies(size_of(&[p])).mm() + off,
    };
    if !kept {
        return Ok((!matches!(k, Surface::Sphere(_))).then_some(false));
    }
    let s = h.abs() / sin;
    // The first-order step holds only for a crossing within the arc's reading (`s / r` at
    // most a half, as `x` above): a step farther (two surfaces tangent at the pole to within
    // rounding, `sin` a few ulps: PF4414's ball inscribed in a torus's tube, its pole on the
    // meridian of contact) finds no crossing there, and the gap may close along a tangent
    // section instead: not proved apart.
    if s > 0.5 * r {
        return Ok(Some(false));
    }
    let to = p + w * (-h.signum() * s / sin);
    let q = match k {
        Surface::Torus(k) => k.invert(to, None).foot().point,
        _ => match (to - c).normalized() {
            Some(dir) => c + *dir * r,
            None => return Ok(Some(false)),
        },
    };
    near_face(other, side.other(), q, reach, budget, stop).map(Some)
}

/// The surface that is smooth across `v` and its point: the sphere `v` is a pole of ([`pole_of`]), or
/// the one ring torus every face about it lies on, where that ring's two seams meet (PF8672).
/// `None` for any other vertex.
fn smooth_at(body: &Brep, v: VertexId) -> Option<(&Surface, Point3)> {
    let walls = walls_at(body, v);
    let own = body.face(*walls.first()?).map(Face::surface)?;
    match own {
        Surface::Sphere(_) => pole_of(body, v).map(|(_, p)| (own, p)),
        Surface::Torus(_) => walls
            .iter()
            .all(|&w| body.face(w).map(Face::surface) == Some(own))
            .then_some(own)
            .zip(body.vertex(v).map(scx_brep::Vertex::point)),
        _ => None,
    }
}

/// The vertices where the two seams of a net proved a ring meet, each with a plane face of the
/// other side it is apart from: what [`pole_apart`] tells of a ring as such (PF8672).
// perf: per pair of a net and a plane, its corners' walls; the net is read, as stage 2 reads every
// net an edge reaches, only where such a corner is within the reach of the plane.
fn net_corners(
    ops: Operands<'_>,
    pairs: &[(FaceId, FaceId)],
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Side, VertexId, FaceId)>, BooleanError> {
    let mut out = Vec::new();
    for &(fa, fb) in pairs {
        for (side, f, g) in [(Side::A, fa, fb), (Side::B, fb, fa)] {
            let body = ops.of(side);
            let (Some(own), Some(other)) = (body.face(f), ops.of(side.other()).face(g)) else {
                continue;
            };
            let (Surface::Nurbs(_), Surface::Plane(plane)) = (own.surface(), other.surface())
            else {
                continue;
            };
            let mut corners: Vec<VertexId> = own
                .loops()
                .flat_map(Loop::uses)
                .flat_map(|u| u.edge().ends())
                .collect();
            corners.sort_unstable();
            corners.dedup();
            for v in corners {
                let Some(vx) = body.vertex(v) else {
                    continue;
                };
                let (p, reach) = (vx.point(), ops.coincidence(recorded(vx.accuracy()), None));
                let up = (p - plane.frame().origin()).dot(plane.frame().z().as_vec());
                if up.abs() > reach || walls_at(body, v) != [f] {
                    continue;
                }
                let Some((k @ Surface::Torus(_), gap)) =
                    readings.turned(ops, side, own, budget, stop)?
                else {
                    break;
                };
                let of = (ops, side, other);
                if clear_of((&k, gap), p, of, None, reach, budget, stop)? == Some(true) {
                    out.push((side, v, g));
                }
            }
        }
    }
    Ok(out)
}

/// The sphere `v` is a pole of, and its point: a collapsed edge ends there and every face
/// about it is on that one sphere. `None` for any other vertex, a cone's apex and a torus's
/// pole among them (not smooth).
pub(crate) fn pole_of(body: &Brep, v: VertexId) -> Option<(&Sphere, Point3)> {
    let vx = body.vertex(v)?;
    if !vx
        .edges()
        .any(|e| matches!(e.shape(), EdgeShape::Collapsed))
    {
        return None;
    }
    let walls = walls_at(body, v);
    let mut spheres = walls.iter().map(|&g| body.face(g).map(Face::surface));
    let Some(Some(Surface::Sphere(k))) = spheres.next() else {
        return None;
    };
    spheres
        .all(|w| matches!(w, Some(Surface::Sphere(x)) if x == k))
        .then(|| (k, vx.point()))
}

/// [`between_faces`]'s witness on a face: the pole's foot, its height off the face where
/// known exactly ([`clearance`]), the normal turned to the pole, and the bend bound.
type Witness = (Point3, Option<f64>, Vec3, f64);

/// PF6219: whether the pole `v`, within `reach` of `other` and not proved apart from it,
/// stands between `other` and a second face of the same side that passes on its far side,
/// the two more than `reach` apart there. Coincidence is not transitive: the pole cannot be
/// on two faces that are not on each other, and taken onto both it pinches the result at
/// one vertex (a ball less a strip narrower than twice the reach across its pole).
///
/// The witnesses: each face's foot of the pole on the face's own region (inside or on its
/// boundary, never where the region test cannot tell), each face's surface normal there
/// turned towards the pole, the normals opposed, and each foot beyond `reach` from the
/// other face's tangent plane along that normal, less what either face may bend towards
/// the other within twice the reach of its foot ([`bend_bound`]). A pole on one face (no
/// height off it), or by two faces that close about it (a wedge's edge: the normals not
/// opposed, or a foot within the reach of the other's plane), is not between them. A NURBS
/// or procedural face has no bound read: never between.
///
/// Between two such faces, the pole is on neither, and goes with the gap: a rim crossing the
/// sphere's seam within the resolution of the pole crosses it at a place of its own
/// ([`Contact`]'s `off_end`), so the two rims stand the faces' own distance apart, more than
/// the reach (PF6288). That is read only where the pole's height off each face is known
/// exactly ([`clearance`]) and is more than half the zone, the tolerance pcurves are written
/// to: a rim nearer the pole than that has no pcurve apart from the pole
/// (`scx_surface::pcurve_of` reads it through the pole). Nearer to either face, or off a face
/// whose height has no bound here (a tilted wall), it is refused,
/// [`BooleanUnsupported::PoleBetweenFaces`], located at the pole.
///
/// # Errors
///
/// [`face_foot`]'s; [`BooleanUnsupported::PoleBetweenFaces`] as above.
// perf: one foot on `other` and one per analytic face of the other side whose box holds
// the pole within the reach, only for a pole within the reach of `other` and not proved
// apart from it.
fn between_faces(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    other: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(vx) = ops.of(side).vertex(v) else {
        return Ok(false);
    };
    let acc = recorded(vx.accuracy()).map_or(0.0, |a| a.length().mm());
    match between_at(ops, side, vx.point(), acc, other, reach, budget, stop)? {
        Between::No => Ok(false),
        Between::Clear => Ok(true),
        Between::Near => Err(BooleanError::Unsupported(
            BooleanUnsupported::PoleBetweenFaces {
                operand: side.operand(),
                vertex: v,
            },
        )),
    }
}

/// PF6281: whether the whole seam `ed` of `side`, within `reach` of the plane face `other`,
/// stands between it and a second face of the same side, as [`between_at`] reads a pole:
/// clear of both, it is on neither. Decided for the edge as one at its middle,
/// which stands for every point of it where all of these hold:
///
/// - it is a seam: both its uses are of one face, one in each sense, so that face goes on
///   past it on both sides, and no other edge of the face with a curve comes within twice
///   the reach of its box. The face's own section with `other`, within the reach of the seam,
///   is then inside the face all along (an edge between two faces is a real end of each: a
///   section beside it may be off the face, review zzUK);
/// - it keeps one height off `other`'s plane, exactly: a line whose direction, or a circle
///   whose frame's x and y, have no component along the axis the plane is square to (each
///   point has its origin's coordinate there to the bit, which [`clearance`] reads);
/// - no edge of the other side comes within twice the reach of its box: a foot of it, within
///   the reach of it, crosses no face's boundary along it, so both faces hold it all along.
///
/// `false` for any other edge or face, and one nearer either wall (read as before).
fn seam_between(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    other: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Surface::Plane(pl), EdgeShape::Curve { curve, interval }) = (other.surface(), ed.shape())
    else {
        return Ok(false);
    };
    let mut fins = ed.fins();
    let (Some(p), Some(q), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(false);
    };
    if p.face != q.face || p.sense == q.sense {
        return Ok(false);
    }
    let Some(own) = ops.of(side).face(p.face) else {
        return Ok(false);
    };
    let comps = |v: Vec3| [v.x, v.y, v.z];
    let Some(axis) = comps(*pl.frame().z()).iter().position(|c| c.abs() == 1.0) else {
        return Ok(false);
    };
    let off = |v: Vec3| comps(v).get(axis).copied() != Some(0.0);
    let level = match curve {
        Curve::Line(l) => !off(l.direction()),
        Curve::Circle(c) => !off(*c.frame().x()) && !off(*c.frame().y()),
        _ => false,
    };
    if !level {
        return Ok(false);
    }
    let acc = recorded(ed.accuracy()).map_or(0.0, |a| a.length().mm());
    let p = curve.point(interval.mid());
    // Nearer `other` than [`between_at`] calls clear: decided from the one height, no foot
    // taken (an edge lying on the plane, a box resting on another, asks nothing more).
    let clear = ops.a.resolution().approx().mm().max(acc);
    if clearance(other.surface(), p).is_none_or(|h| h <= clear) {
        return Ok(false);
    }
    if between_at(ops, side, p, acc, other, reach, budget, stop)? != Between::Clear {
        return Ok(false);
    }
    let Some(eb) = ed.bounding_box() else {
        return Ok(false);
    };
    let clear_of = |g: Edge<'_>| {
        g.bounding_box()
            .is_some_and(|b| b.are_disjoint(&eb, 2.0 * reach))
    };
    let alone = own.loops().flat_map(Loop::uses).all(|u| {
        let g = u.edge();
        g.id() == ed.id() || matches!(g.shape(), EdgeShape::Collapsed) || clear_of(g)
    });
    Ok(alone && ops.of(side.other()).edges().all(clear_of))
}

/// [`between_at`]'s answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Between {
    /// Not between `other` and a second face.
    No,
    /// Between them, and proved farther from both than pcurves are written to.
    Clear,
    /// Between them, nearer either than that, or not proved farther.
    Near,
}

/// [`between_faces`] at the point `p` of `side` (its recorded accuracy `acc`).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn between_at(
    ops: Operands<'_>,
    side: Side,
    p: Point3,
    acc: f64,
    other: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Between, BooleanError> {
    let fside = side.other();
    // A witness on `face`: its foot on the face's region, the pole's height off the face
    // where known exactly ([`clearance`]), the normal turned towards the pole, and its bend
    // bound.
    let witness = |face: Face<'_>, budget: &mut Budget| -> Result<Option<Witness>, BooleanError> {
        if matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
            || !face
                .bounding_box()
                .is_some_and(|b| b.contains_point(p, reach))
        {
            return Ok(None);
        }
        let foot = face_foot(face, fside, p, budget, stop)?;
        if foot.distance > reach || !matches!(foot.side, Some(UvSide::Inside | UvSide::Near)) {
            return Ok(None);
        }
        let Some(n) = face.surface().normal(foot.uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let h = (p - foot.point).dot(*n);
        if h == 0.0 {
            return Ok(None);
        }
        let Some(k) = bend_bound(face.surface(), foot.point, 2.0 * reach) else {
            return Ok(None);
        };
        Ok(Some((
            foot.point,
            clearance(face.surface(), p),
            *n * h.signum(),
            k,
        )))
    };
    let Some((at, h, n, k)) = witness(other, budget)? else {
        return Ok(Between::No);
    };
    // Each rim stands its face's height from the pole, and has a pcurve of its own beside it
    // only past the tolerance pcurves are written to, or the pole's recorded accuracy where
    // wider. The rims' distance from each other is the faces', past the reach (below), so
    // neither height need be the zone. The heights are exact ([`clearance`]): no rounding of
    // copies is spent as clearance (review zzRC: it grew with the cutter's size).
    let clear = ops.a.resolution().approx().mm().max(acc);
    for g in ops.of(fside).faces() {
        if g.id() == other.id() {
            continue;
        }
        let Some((gat, gh, gn, gk)) = witness(g, budget)? else {
            continue;
        };
        if n.dot(gn) >= 0.0 {
            continue;
        }
        let bent = (k + gk) * (2.0 * reach) * (2.0 * reach);
        if (gat - at).dot(n) - bent <= reach || (at - gat).dot(gn) - bent <= reach {
            continue;
        }
        if h.zip(gh).is_some_and(|(h, gh)| h.min(gh) > clear) {
            return Ok(Between::Clear);
        }
        return Ok(Between::Near);
    }
    Ok(Between::No)
}

/// PF6219: the height of `p` off the surface `s`, where it is known exactly: off a plane
/// square to an axis, the actual coordinate offset of `p` from the plane's origin along that
/// axis, exact under Sterbenz's lemma (the two coordinates within a factor of two of each
/// other, or either zero), so a pole exactly the zone off the plane reads the zone. `None`
/// elsewhere: a height read through the surface's frame carries the rounding of the foot's
/// reconstruction, which grows with the frame's distance (review zzRF: a tilted wall whose
/// origin lies 1e4 away read 1.0000000076e-5 low for a pole 9.9999996671e-6 off it), and no
/// bound of it is read here, so no clearance is claimed (the caller refuses).
fn clearance(s: &Surface, p: Point3) -> Option<f64> {
    let Surface::Plane(pl) = s else {
        return None;
    };
    let (n, o) = (*pl.frame().z(), pl.frame().origin());
    let axes = [(n.x, p.x, o.x), (n.y, p.y, o.y), (n.z, p.z, o.z)];
    if axes.iter().filter(|(c, _, _)| *c == 0.0).count() != 2 {
        return None;
    }
    let &(_, a, b) = axes.iter().find(|(c, _, _)| c.abs() == 1.0)?;
    let exact = a == 0.0
        || b == 0.0
        || (a.signum() == b.signum() && a.abs() <= 2.0 * b.abs() && b.abs() <= 2.0 * a.abs());
    exact.then(|| (a - b).abs())
}

/// PF7023: whether the surfaces `wall`, which holds the vertex or edge point `p`, and `other`,
/// within `reach` of `p`, are proved to pass each other beside `p`: they cross, the crossing
/// stands more than `reach` from `p`, and on its far side `wall` leaves `other`'s
/// coincidence altogether. A corner there is close to `other` only because the crossing is near;
/// it is not where the two meet.
///
/// Read from `p` along `wall`'s steepest way towards `other` and away from it. With `a` the angle
/// between the two normals, a step `u` along `wall`'s tangent plane changes the height over
/// `other`'s tangent plane by `u sin a`, give or take the bends: `wall` leaves its tangent plane by
/// at most `k u^2 / 2 (1 + y^2)` (`k` its greatest curvature near, [`bend_bound`], `y = k u` at most
/// a half), and `other` its own by the same with its curvature and a step of at most `1.3 u`.
/// - `p` itself is within `reach` of `other`, up to what is not known of its height. That is asked here, for
///   every caller: a point farther off is no corner in the coincidence, and nothing is proved of it.
/// - At `u = 2 reach / sin a` the tilt is worth `2 reach`. Where the height or `reach`, the larger, and
///   the bends there are together worth less than that, one way the height has changed sign, and the
///   other way it is past `reach`. This is what tells a crossing from a touch: a ball's pole a hair past a plane, or two
///   nearly equal balls, turn back within the coincidence, and their bends are worth more.
/// - Within `reach` of `p` the tilt and the bends close less than the height, so the crossing is
///   farther than that. Nearer, the point is on the section.
///
/// A NURBS or procedural surface has no bend bound here: not proved. The caller reads a NURBS
/// face as the plane, cylinder or torus it is proved to be, where it is one, and gives in `read` how
/// far the two readings may stand from their faces, together: that much of every height is not known.
// perf: two closed-form feet.
pub(crate) fn passes_beside(
    wall: &Surface,
    other: &Surface,
    p: Point3,
    (reach, read): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    Beside::of(wall, other, p, read, budget, stop).is_some_and(|b| {
        b.h <= reach + b.slack
            && b.off_the_section(reach)
            && b.bends(2.0 * reach / b.sin)
                .is_some_and(|bent| b.h.max(reach) + bent + b.slack < 2.0 * reach)
    })
}

/// Whether the section of the surfaces `wall`, which holds the edge's end `p`, and `other`, within
/// `reach` of `p`, is proved to come nowhere within `reach` of `p`. As [`passes_beside`]'s last point,
/// and as conservative; whether the two cross at all is not asked. That is the caller's to know, who has
/// the edge's own crossing of `other` farther on.
// perf: two closed-form feet.
pub(crate) fn off_the_section(
    wall: &Surface,
    other: &Surface,
    p: Point3,
    (reach, read): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    Beside::of(wall, other, p, read, budget, stop).is_some_and(|b| b.off_the_section(reach))
}

/// Whether the surfaces `wall` and `other` part to either side of each other from the point `p` of `wall` on: one
/// way they bend together and another way apart ([`Beside::part_either_way`]).
// perf: two closed-form feet and three curvatures at each.
pub(crate) fn part_either_way(
    wall: &Surface,
    other: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    Beside::of(wall, other, p, 0.0, budget, stop).is_some_and(|b| b.part_either_way())
}

/// Whether an edge of `wall` that crosses `other` farther on is within `reach` of it at its end `p` only
/// because the section of the two runs by there: two rounds beside the place their rails cross at, nearly
/// tangent (#3604). The section comes nowhere within `reach` of `p` ([`off_the_section`]), and the two part to either
/// side of each other ([`part_either_way`]), so it runs on. Two balls that dip into each other by less than
/// `reach` bend apart every way: their section closes round a lens, which is one touch. A rod under a flat
/// bends from it one way alone: what is between the two is a film along the rod.
///
/// The bends are read by their size alone here, not with their directions: this gives the edge a crossing of its own
/// beside its end. Told at more ends, a bore's round cut first, with both seams 4.8e-6 rad from the crossing, had
/// one piece of a face on both sides of the other solid (#4242).
// perf: two closed-form feet, and three curvatures at each where the section is off.
pub(crate) fn crosses_past(
    wall: &Surface,
    other: &Surface,
    p: Point3,
    (reach, read): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    Beside::of(wall, other, p, read, budget, stop)
        .is_some_and(|b| b.off_by_size(reach) && b.part_either_way())
}

/// As [`crosses_past`], for the piece of the edge from `p` to its crossing `q`: `other` holds no such piece where
/// it is short against the bends too, the two bending by less than twice `reach` over it. A longer one is along
/// a film that thins out to `q`.
// perf: as `crosses_past`.
pub(crate) fn beside_a_crossing(
    wall: &Surface,
    other: &Surface,
    (p, q): (Point3, Point3),
    (reach, read): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    Beside::of(wall, other, p, read, budget, stop)
        .is_some_and(|b| b.off_the_section(reach) && b.short_saddle(p.distance(q), reach))
}

/// [`beside_a_crossing`] where the section may run within `reach` of `p`: whether `wall` and `other` part to
/// either side of each other from `p` on, and bend by less than twice `reach` over the piece to the crossing `q`.
// perf: as `beside_a_crossing`.
pub(crate) fn short_of_a_film(
    wall: &Surface,
    other: &Surface,
    (p, q): (Point3, Point3),
    (reach, read): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    Beside::of(wall, other, p, read, budget, stop)
        .is_some_and(|b| b.short_saddle(p.distance(q), reach))
}

/// A point's foot on a surface.
#[derive(Clone, Copy)]
struct Foot<'s> {
    on: &'s Surface,
    uv: Point2,
    at: Point3,
    normal: UnitVec3,
}

impl Foot<'_> {
    /// Two axes of the tangent plane.
    fn plane(&self) -> [Vec3; 2] {
        let x = self.normal.any_perp().as_vec();
        [x, self.normal.as_vec().cross(x)]
    }
}

/// How two surfaces stand to each other beside a point of the first ([`passes_beside`]).
struct Beside<'s> {
    /// The point's feet on the two surfaces.
    of: [Foot<'s>; 2],
    /// The point's height over the second, along that one's normal, and its size.
    up: f64,
    h: f64,
    /// What is not known of the height: the readings' bound, the point's own distance from the first and
    /// the rounding of its coordinates.
    slack: f64,
    /// The sine of the angle between the two normals.
    sin: f64,
}

impl<'s> Beside<'s> {
    /// `None` for a NURBS or procedural surface, and where a foot or a normal is not found.
    fn of(
        wall: &'s Surface,
        other: &'s Surface,
        p: Point3,
        read: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Self> {
        let mut foot = |on: &'s Surface| {
            if matches!(on, Surface::Nurbs(_) | Surface::Procedural(_)) {
                return None;
            }
            let f = on.invert(p, None, None, budget, stop).ok()?.into_foot();
            let n = on.normal(f.at, [Approach::Above; 2])?;
            Some(Foot {
                on,
                uv: f.at,
                at: f.point,
                normal: n,
            })
        };
        let of @ [own, over] = [foot(wall)?, foot(other)?];
        let up = (p - over.at).dot(over.normal.as_vec());
        Some(Self {
            of,
            up,
            h: up.abs(),
            slack: read + p.distance(own.at) + rounding_of_copies(size_of(&[p])).mm(),
            sin: own.normal.as_vec().cross(over.normal.as_vec()).length(),
        })
    }

    /// The most the two bends are worth over a step `u`; `None` where not bounded.
    fn bends(&self, u: f64) -> Option<f64> {
        let of = |f: Foot<'_>, x: f64| {
            let k = bend_bound(f.on, f.at, 2.0 * x)?;
            let y = k * x;
            (y <= 0.5).then_some(k * x * x / 2.0 * (1.0 + y * y))
        };
        let [wall, other] = self.of;
        Some(of(wall, u)? + of(other, 1.3 * u)?)
    }

    /// Whether the two are not tangent at the point, and the section of the two comes nowhere within `reach`
    /// of it: the tilt and the bends there close less than its height. Where both bend, they are read with
    /// their directions ([`Self::bent_off`]): a round whose rail another round's seam starts beside curves away
    /// from it, and the ridge of the two is twice as far as the tilt and the size of the bends tell.
    // perf: three curvatures on each and 40 steps in closed form where the first line does not tell.
    fn off_the_section(&self, reach: f64) -> bool {
        self.off_by_size(reach)
            || (self.sin > 0.0 && self.bent_off(reach).is_some_and(|left| left > 0.0))
    }

    /// [`Self::off_the_section`] told by the tilt and the size of the bends alone.
    fn off_by_size(&self, reach: f64) -> bool {
        // A chord of `reach` is a tangent step of at most as much.
        self.sin > 0.0
            && self
                .bends(reach)
                .is_some_and(|b| self.h > self.sin * reach + b + self.slack)
    }

    /// A lower bound of what is left of the point's height anywhere within `reach`, `None` where not bounded.
    ///
    /// A point `w` off this one and on both surfaces is over the tangent planes at the two feet, of the normals
    /// `n` and `m` (turned to one side), by half the curvature form of each on `w`, to the third order. The
    /// difference of the two is a quadratic of the part `u` of `w` along the first plane:
    /// `h + (m - n) . u + (K(u, u) - K'(u, u)) / 2`, zero on the section. Its least value over the disc
    /// `|u| <= reach` is bounded from below by its Lagrange dual, at any multiplier; what the quadratic leaves
    /// out is taken off:
    /// - the turn of each form along the step ([`bend_turn`]), at most `T reach^3 / 6`, and the slope's own part,
    ///   at most `2 K^3 reach^4`, while `K reach` is at most a hundredth;
    /// - the second form read along `u` in place of `w`, and `w` off the plane: at most
    ///   `(K s^2 + 2 K^2 reach s) reach^2` with `s` the sine between the normals.
    fn bent_off(&self, reach: f64) -> Option<f64> {
        let [own, over] = self.of;
        let (n, m) = (own.normal.as_vec(), over.normal.as_vec());
        let ([xx, yy, xy], _) = self.apart()?;
        let turn = m.dot(n).signum();
        let (mut most, mut left_out) = (0.0_f64, 0.0);
        for f in [own, over] {
            let k = bend_bound(f.on, f.at, 2.6 * reach)?;
            most = most.max(k);
            left_out += bend_turn(f.on, k)? * reach * reach * reach / 5.0
                + 2.0 * (k * reach) * (k * reach) * (k * reach) * reach;
        }
        if most * reach > 0.01 || self.sin > 0.5 {
            return None;
        }
        left_out +=
            (most * self.sin * self.sin + 2.0 * most * most * reach * self.sin) * reach * reach;
        // The height's own sign: the point is over the second surface or under it.
        let [x, y] = own.plane();
        let side = turn * self.up.signum();
        let tilt = (m * turn - n) * side;
        let (bx, by) = (tilt.dot(x), tilt.dot(y));
        let (xx, yy, xy) = (side * xx, side * yy, side * xy);
        let steep = fmath::hypot(bx, by);
        let least = f64::midpoint(xx, yy) - fmath::hypot((xx - yy) / 2.0, xy);
        let from = (-least).max(0.0);
        let dual = |by_how: f64| {
            let (p, q) = (xx + by_how, yy + by_how);
            let det = p * q - xy * xy;
            let step = [(q * bx - xy * by) / det, (p * by - xy * bx) / det];
            let value = self.h - (bx * step[0] + by * step[1]) / 2.0 - by_how * reach * reach / 2.0;
            (value, fmath::hypot(step[0], step[1]))
        };
        // The step is within `reach` at the upper end, and the dual is greatest where it is `reach`.
        let (mut lo, mut hi) = (from, from + steep / reach);
        let mut best = if steep > 0.0 {
            dual(hi).0
        } else {
            self.h - from * reach * reach / 2.0
        };
        for _ in 0..40 {
            let mid = f64::midpoint(lo, hi);
            if !(lo < mid && mid < hi) {
                break;
            }
            let (value, step) = dual(mid);
            best = best.max(value);
            if step > reach { lo = mid } else { hi = mid }
        }
        let left = best - left_out - 1.02 * self.slack;
        left.is_finite().then_some(left)
    }

    /// How the first surface bends away from the second, both about the first's normal: the form in the axes of
    /// [`Foot::plane`], as `[xx, yy, xy]`, and the sum of the two largest curvatures.
    fn apart(&self) -> Option<([f64; 3], f64)> {
        let [own, over] = self.of;
        let [x, y] = own.plane();
        let turn = over.normal.as_vec().dot(own.normal.as_vec()).signum();
        let mut largest = 0.0;
        let mut along = |d: Vec3| {
            let of = |f: Foot<'_>| f.on.normal_curvature(f.uv, [Approach::Above; 2], d);
            let (a, b) = (of(own)?, of(over)?);
            largest = a.largest + b.largest;
            Some(a.along - turn * b.along)
        };
        let (p, q, r) = (along(x)?, along(y)?, along(x + y)?);
        let xy = r - f64::midpoint(p, q);
        Some(([p, q, xy], largest))
    }

    /// Whether the two part to either side of each other here, and bend by less than twice `reach` over a step of
    /// `along`.
    fn short_saddle(&self, along: f64, reach: f64) -> bool {
        let bent: Option<f64> = (self.of.iter())
            .map(|f| Some(bend_bound(f.on, f.at, 2.0 * along)? * along * along / 2.0))
            .sum();
        self.part_either_way() && bent.is_some_and(|x| x < 2.0 * reach)
    }

    /// Whether the height of the one surface over the other bends up one way and down another here, by more than
    /// the rounding of their curvatures: a saddle.
    fn part_either_way(&self) -> bool {
        let Some(([p, q, xy], largest)) = self.apart() else {
            return false;
        };
        // the mean of the two principal ones, and half their difference
        let gap = fmath::hypot((p - q) / 2.0, xy);
        gap - f64::midpoint(p, q).abs() > 64.0 * f64::EPSILON * largest
    }
}

/// PF2882: the greatest curvature of the analytic surface `s` within `span` of its point
/// `at`, or `None` where none is read: a plane's 0, a cylinder's or sphere's
/// `1 / radius`, a torus's `max(1 / minor, 1 / (major - minor))` (none for a horn torus), a
/// cone's `cos a / rho` at the least distance `rho` from its axis there (none where that
/// reaches the apex), none for a NURBS or procedural surface.
pub(crate) fn bend_bound(s: &Surface, at: Point3, span: f64) -> Option<f64> {
    let k = match s {
        Surface::Plane(_) => 0.0,
        Surface::Cylinder(c) => 1.0 / c.radius().mm(),
        Surface::Sphere(c) => 1.0 / c.radius().mm(),
        Surface::Torus(t) => {
            let (major, minor) = (t.major().mm(), t.minor().mm());
            if minor >= major {
                return None;
            }
            (1.0 / minor).max(1.0 / (major - minor))
        }
        Surface::Cone(c) => {
            let (o, z) = (c.frame().origin(), *c.frame().z());
            let off = at - o;
            let rho = (off - z * off.dot(z)).length() - span;
            if rho <= 0.0 {
                return None;
            }
            fmath::cos(c.half_angle()).abs() / rho
        }
        _ => return None,
    };
    k.is_finite().then_some(k)
}

/// The most the curvature form of `s` along a unit step changes per length along it, where the curvatures are at most
/// `k` ([`bend_bound`]); `None` as there. A plane, a cylinder and a ball bend alike all along.
///
/// A ring's round curvature is the same everywhere; the other one, `cos v / d` at the distance `d` from
/// the axis, turns by `major sin v / (minor d^2)`, at most `(1 / minor + 1 / d) / d`. Both `1 / minor` and `1 / d`
/// are at most `2 k`, so that is under `6 k^2`. A cone's turns by `k^2 tan a` along its rulings. By
/// Codazzi's equation that one part is the whole of it, and on a unit step it counts
/// `3 max(c s^2) = 1.155` times.
fn bend_turn(s: &Surface, k: f64) -> Option<f64> {
    match s {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_) => Some(0.0),
        Surface::Torus(_) => Some(7.0 * k * k),
        Surface::Cone(c) => Some(1.2 * k * k * fmath::tan(c.half_angle()).abs()),
        _ => None,
    }
}

/// PF1745: whether `p`, a point of an edge or vertex of `side` within `reach` of the planar
/// face `other` (of the other side) or of its rim, is apart from it by a planar wall of its
/// own (one of `walls`): the wall's section with `other`'s plane, at the foot `q` of `p`'s
/// steepest way along the wall to that plane, lies farther than `reach` from `p`, and `q`
/// is within `reach` of both faces, so stage 4 reads that section as a crossing of its own.
/// The entity is then as near `other` as it is only because its wall crosses `other` close
/// by: it does not lie on `other` or on its rim. The pin builds that crossing, its entities
/// apart (#24029's pair lowered 0.0043 to 0.005: the small block's edge and corner stay
/// off the face `z = 0` and its rim, and the section of its turned face, 0.0051 or more
/// from them, is the crossing; at 0.0042 and under the section is within the faces'
/// 0.005 and all three are one).
///
/// Only a reach wider than the bodies' resolution, from a recorded accuracy of the entity
/// or of the face's rim, can hold an entity on a face that its exact wall crosses beyond
/// it. Within the resolution the section is the entity's own: a corner a resolution from a
/// face that its wall crosses at a small angle is on it (`strip_cubes`' notched box, the
/// pin's `wr_614`, PF1074), as is a cube's top under a plane a millionth steep
/// (`thin_lens`).
///
/// # Errors
///
/// [`near_face`]'s.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn apart_by_own_wall(
    ops: Operands<'_>,
    side: Side,
    walls: impl IntoIterator<Item = FaceId>,
    p: Point3,
    other: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if !wider_than_resolution(ops, reach) {
        return Ok(false);
    }
    let Surface::Plane(pf) = other.surface() else {
        return Ok(false);
    };
    let nf = *pf.frame().z();
    let height = (p - pf.frame().origin()).dot(nf);
    for g in walls {
        let Some(wall) = ops.of(side).face(g) else {
            continue;
        };
        let Surface::Plane(pg) = wall.surface() else {
            continue;
        };
        let ng = *pg.frame().z();
        // The wall's steepest way towards `other`'s plane: none where the two are parallel.
        let Some(w) = (nf - ng * nf.dot(ng)).normalized() else {
            continue;
        };
        let t = -height / w.dot(nf);
        if t.abs() <= reach {
            continue;
        }
        let q = p + *w * t;
        // The section is the other face's own where `q` is on that face (inside or on its
        // rim), and the wall's where `q` is within `reach` of the wall.
        let on_other = face_foot(other, side.other(), q, budget, stop)?
            .side
            .is_some_and(|x| x != UvSide::Outside);
        if on_other && near_face(wall, side, q, reach, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `reach` is wider than the bodies' own coincidence: only then may an entity's own
/// wall keep it apart from a face or rim within `reach` ([`apart_by_own_wall`]).
fn wider_than_resolution(ops: Operands<'_>, reach: f64) -> bool {
    reach > ops.coincidence(None, None)
}

/// PF2234: whether the other side's straight edge `x` is, at `t`, inside the ball of a
/// sphere the edge `ed` lies on (a face of `ed`'s), farther than `reach` from both its
/// crossings with that sphere ([`crate::faceface::deep_between_crossings`], the closed-form
/// roots). A point of `ed` is on the sphere, so it is not on `x` there however near: `x`
/// meets the sphere at its crossings only (the pin: a block edge grazing a small sphere has
/// no vertex where the sphere's seam passes over it). Near a crossing the point may be that
/// crossing's, so it is kept.
///
/// That holds where another curve closes the dip ([`crate::faceface::dip_closed`]). Where a face of `x`
/// only touches the ball, `x` stands for that face's arc and does meet `ed` there (PF7804: a
/// ball's seam crossed by a block's edge 1e-9 to 9e-6 inside it had no point on the edge, and the
/// ball's loop ran over its own seam uncut).
// perf: one closed-form root pair per sphere face of `ed`, only where a straight edge is near; one
// closed form per face of that edge where it is inside.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn inside_own_ball(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    x: EdgeId,
    t: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(xe) = ops.of(side.other()).edge(x) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, .. } = xe.shape() else {
        return Ok(false);
    };
    if !matches!(curve, Curve::Line(_)) {
        return Ok(false);
    }
    for fin in ed.fins() {
        if let Some(w) = ops.of(side).face(fin.face)
            && crate::faceface::deep_between_crossings(curve, t, w.surface(), reach)
            && crate::faceface::dip_closed(ops, (side.other(), xe), w, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// PF3553: whether the other side's straight edge `x` at `t` stands inside the ball of a
/// sphere the edge `ed` lies on by less than the resolution's zone, past the rounding of
/// copies at its coordinates: the closed-form depth `R - |q - c|`. `false` for any other
/// curve or surface.
// perf: one distance per sphere face of `ed`, only where a tangent hit's rim edge is inside
// that ball between its crossings.
fn shallow_in_own_ball(ops: Operands<'_>, side: Side, ed: Edge<'_>, x: EdgeId, t: f64) -> bool {
    let Some(xe) = ops.of(side.other()).edge(x) else {
        return false;
    };
    let EdgeShape::Curve { curve, .. } = xe.shape() else {
        return false;
    };
    if !matches!(curve, Curve::Line(_)) {
        return false;
    }
    let q = curve.point(t);
    let zone = ops.a.resolution().zone().mm();
    ed.fins().any(|fin| {
        ops.of(side).face(fin.face).is_some_and(|w| {
            let Surface::Sphere(k) = w.surface() else {
                return false;
            };
            let c = k.frame().origin();
            let depth = k.radius().mm() - q.distance(c);
            depth + rounding_of_copies(size_of(&[q, c])).mm() < zone
        })
    })
}

/// PF1745: whether the other side's straight edge `x`, within `reach` of `p` (a point of an
/// edge or vertex of `side` whose planar walls are `walls`), crosses one of those walls
/// inside it, at a point of `x` farther than `reach` from `p`. The edge then meets the
/// entity's body there, not at `p`: `p` is as near `x` as it is only because its wall
/// crosses `x` close by (#24029's pair lowered 0.0043 to 0.005: the small block's edge
/// passes under the unit block's rim within 0.005, and its turned face crosses that rim
/// 0.0089 or more away, where the pin puts the one vertex). Within the bodies' resolution
/// never, as in [`apart_by_own_wall`].
fn pierces_apart(
    ops: Operands<'_>,
    side: Side,
    walls: &[FaceId],
    p: Point3,
    x: EdgeId,
    reach: f64,
) -> bool {
    if !wider_than_resolution(ops, reach) {
        return false;
    }
    let Some(xe) = ops.of(side.other()).edge(x) else {
        return false;
    };
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = xe.shape()
    else {
        return false;
    };
    walls.iter().any(|&g| {
        let Some(wall) = ops.of(side).face(g) else {
            return false;
        };
        let Surface::Plane(pg) = wall.surface() else {
            return false;
        };
        let ng = *pg.frame().z();
        let rate = line.direction().dot(ng);
        if rate == 0.0 {
            return false;
        }
        let t = (pg.frame().origin() - line.origin()).dot(ng) / rate;
        if !(interval.min() <= t && t <= interval.max()) {
            return false;
        }
        let at = line.point(t);
        if at.distance(p) <= reach {
            return false;
        }
        let d = at - pg.frame().origin();
        let uv = Point2::new(d.dot(*pg.frame().x()), d.dot(*pg.frame().y()));
        wall.contains_uv(uv).is_some_and(|s| s != UvSide::Outside)
    })
}

/// [`ef`]'s answer: the contacts, the spans, and the decision that the edge is a seam on
/// neither of two walls, the face one of them.
type EdgeFace = (Vec<Contact>, Vec<Span>, Option<Apart>);

/// Where an edge meets a face along whose stated rails alone it can meet it ([`on_rails`]).
enum OnRails {
    /// At these crossings, each proved the one of its place, and nowhere else.
    At(Vec<Contact>),
    /// Not a pair for the rails: the ordinary query answers it.
    Ordinary,
    /// Partly known: the ordinary query's answer stands only where it is no other ([`agrees`]).
    Open(Railed),
}

/// What an edge's crossings with its rails are known to be where they are not all placed.
#[derive(Default)]
struct Railed {
    /// The proved crossings.
    met: Vec<Crossed>,
    /// The places left open, each no longer than the reach (a longer one is refused,
    /// [`rails_undecided`]).
    open: Vec<Place>,
    /// Where the edge runs along a rail.
    runs: Vec<Run>,
    /// Whether a rail is one the search does not take: what else the edge does there is the
    /// ordinary query's alone.
    unread: bool,
}

/// A crossing proved and placed.
#[derive(Clone, Copy, Debug)]
struct Crossed {
    /// The contact at it, where the search puts it.
    contact: Contact,
    /// The edge's parameters it is proved to lie within.
    over: Extent1d,
}

/// A place an edge may cross a rail.
#[derive(Clone, Copy)]
struct Place {
    /// A point of the edge there.
    at: Point3,
    /// The edge's parameters it lies within.
    over: Extent1d,
    /// How far from `at` it reaches, in mm.
    wide: f64,
    /// The reach of the edge and this rail, in mm.
    reach: f64,
    /// Whether one crossing is proved there, though its point is not placed.
    crossed: bool,
}

/// A stretch of an edge that stays within the reach of a rail.
#[derive(Clone, Copy)]
struct Run {
    /// The edge's parameters proved to lie on it, if any: what may be claimed of a crossing for
    /// its being on the run is claimed from these.
    sure: Option<Extent1d>,
    /// The parameters proved to hold the whole of it, and of every undecided place taken with it:
    /// what the face is asked to hold.
    over: Extent1d,
    /// The reach of the edge and this rail, in mm.
    reach: f64,
    /// Whether the two are one curve there ([`Curve::pair_crossings`]). Where they are only near
    /// each other any number of crossings may lie in it, and the face itself has to say that the
    /// edge lies on it.
    shared: bool,
}

/// The farthest a point of `c` over `t` is from `p`, bounded, in mm.
pub(crate) fn farthest(c: &Curve, t: Extent1d, p: Point3) -> f64 {
    let d = c.point_over(Ivl::new(t.min(), t.max())) - p.map(Ivl::from);
    d.dot(d).sqrt().hi
}

/// How far apart two points of `c` over `t` can be, bounded, in mm.
fn length_over(c: &Curve, t: Extent1d) -> f64 {
    let p = c.point_over(Ivl::new(t.min(), t.max()));
    let side = |x: Ivl| Ivl::from(x.hi).sub_ulp(Ivl::from(x.lo));
    let d = Vec3::new(side(p.x), side(p.y), side(p.z));
    d.dot(d).sqrt().hi
}

/// Where the edge `e` of `side`, which bounds the support of a stated tangent contact, meets
/// the other operand's face tangent to that support along its edges `rails` (row PF6586), the
/// whole of what the face holds of the contact line but for ends of its other edges
/// (`given::covers`). The face stands off the support everywhere else and `e` lies on the
/// support, so these are the edge's crossings with the rails, both seen one to one along the
/// rails' view, each a contact of the two.
///
/// Read on the face instead, a net `d` off its support crosses `e` up to `sqrt(2 r d)` from the
/// rail (`r` the round's radius: 2.4e-3 mm at 5 for 6e-7), inside the face, and the rail's own
/// span ends at the crossing with no merged point there (`LooseSpan`). A crossing at an end of
/// either edge is that vertex's, whose own tests answer.
///
/// Where `e` runs along a rail, or a rail is a curve the search does not take, the ordinary query
/// answers there, and there alone: the crossings proved elsewhere still have to be in its answer.
// perf: one search of the two curves' crossings in place of one curve-net intersection.
fn on_rails(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    rails: &[Rail],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OnRails, BooleanError> {
    let Some(ee) = ops.of(side).edge(e) else {
        return Ok(OnRails::Ordinary);
    };
    let EdgeShape::Curve {
        curve: ec,
        interval: ei,
    } = ee.shape()
    else {
        return Ok(OnRails::Ordinary);
    };
    let mut out = Railed::default();
    for &Rail {
        edge: rail, view, ..
    } in rails
    {
        let Some(re) = ops.of(side.other()).edge(rail) else {
            out.unread = true;
            continue;
        };
        let EdgeShape::Curve {
            curve: rc,
            interval: ri,
        } = re.shape()
        else {
            out.unread = true;
            continue;
        };
        let reach = ops.coincidence(recorded(ee.accuracy()), recorded(re.accuracy()));
        // Where the two run nearly along each other the crossings are read off the gap between
        // them, each proved however near the next, and a touch is one short place (row `PF7469`:
        // searched for at the rounding, a touch took millions of pieces, some `2 sqrt(2 r tol)`
        // over `tol`). What that leaves is searched in pieces of a quarter of the reach, then,
        // for so many halvings, down to the rounding, where a crossing of two nets is proved
        let zeros = match ec.pair_crossings(
            *ei,
            rc,
            *ri,
            view,
            [0.25 * reach, rounding_of_copies(ops.size()).mm()],
            budget,
            stop,
        ) {
            Ok(zeros) => zeros,
            Err(PropertyError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
            Err(PropertyError::Stopped) => return Err(BooleanError::Cancelled),
            // a curve past what the search takes: no answer of the rails, none against it
            Err(PropertyError::Breaks | PropertyError::Horizon) => {
                out.unread = true;
                continue;
            }
            // a range, tolerance or view the search refuses is none a sound edge gives
            Err(_) => return Err(rails_undecided(side, e)),
        };
        // the whole place, not a point of it, at an end of the curve
        let at_end = |c: &Curve, i: &Extent1d, over: Extent1d| {
            [i.min(), i.max()]
                .into_iter()
                .any(|x| farthest(c, over, c.point(x)) <= reach)
        };
        for z in zeros {
            let [t, u] = z.at;
            let (p, q) = (ec.point(t), rc.point(u));
            let [over_e, over_r] = z.within;
            // the two run along each other: judged before any end, as a stretch may begin at one
            if z.to.is_some() {
                let [sure, _] = z.sure;
                out.runs.push(Run {
                    sure,
                    over: over_e,
                    reach,
                    shared: z.proved,
                });
                continue;
            }
            if at_end(ec, ei, over_e) || at_end(rc, ri, over_r) {
                continue;
            }
            // more than one place: crossings farther apart than the reach may lie in it, and the
            // face, which can stand off its rail, does not say how many; nor, for a proved one,
            // where it is. Every crossing in it is a point of both curves
            if length_over(ec, over_e).min(length_over(rc, over_r)) > reach {
                return Err(rails_undecided(side, e));
            }
            // Both lie on the support, seen one to one along the view, so one crossing seen is
            // one in space: a pair farther apart than the reach is a crossing not placed (a
            // support steep to the view turns the rounding of the view into height), never none.
            if !z.proved || p.distance(q) > reach {
                out.open.push(Place {
                    at: p,
                    over: over_e,
                    reach,
                    wide: farthest(ec, over_e, p).max(farthest(rc, over_r, p)),
                    crossed: z.proved,
                });
                continue;
            }
            let contact = Contact::of(
                side,
                Member {
                    on: On::Edge { edge: e, t },
                    point: p,
                },
                Member {
                    on: On::Edge { edge: rail, t: u },
                    point: q,
                },
                reach,
                false,
            );
            out.met.push(Crossed {
                contact,
                over: over_e,
            });
        }
    }
    let Railed {
        met,
        open,
        runs,
        unread,
        ..
    } = &out;
    Ok(if open.is_empty() && runs.is_empty() && !unread {
        OnRails::At(out.met.into_iter().map(|m| m.contact).collect())
    } else if met.is_empty() && open.is_empty() && runs.iter().all(|r| r.shared) {
        OnRails::Ordinary
    } else {
        OnRails::Open(out)
    })
}

/// The refusal of an edge whose crossings with the rails are not decided: in a place wider than
/// the reach, or where its reading on the face is another ([`agrees`]).
const fn rails_undecided(side: Side, e: EdgeId) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Nurbs {
        operand: side.operand(),
        at: Entity::Edge(e),
        site: NurbsSite::EdgeSurface,
    })
}

/// Whether the ordinary query's `found` and `spans` are an answer the rails leave open:
///
/// - each proved crossing has a contact within its reach, or lies where the edge is found on the
///   face and runs along a rail, wherever in its place it is; a span past what is proved of the
///   rail's run does not answer for it;
/// - crossings share a contact only where every two of them, wherever in their places they are, are
///   within the reach of either's rail;
/// - each stretch only near a rail ([`Run::shared`]) is found on the face, all it may cover;
/// - a contact is at a crossing, in an open place, on a run or a span, or at an end of the edge;
/// - and a span is on a stretch of the edge that a rail runs along somewhere.
///
/// Every reach is that of the edge and the one rail it is read for: none lends another its own. A
/// rail that is not read excuses contacts and spans it may account for, no crossing of another.
fn agrees(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    found: &[Contact],
    spans: &[Span],
    rails: &Railed,
) -> bool {
    let Some(EdgeShape::Curve { curve, interval }) = ops.of(side).edge(e).map(Edge::shape) else {
        return false;
    };
    let mine = |c: &Contact| match side {
        Side::A => c.members[0].point,
        Side::B => c.members[1].point,
    };
    let t_of = |c: &Contact| {
        let [a, b] = c.members;
        match if side == Side::A { a.on } else { b.on } {
            On::Edge { t, .. } => t,
            _ => f64::INFINITY,
        }
    };
    // a span may stand a turn from the edge's interval
    let turns = curve
        .domain()
        .period()
        .map_or([0.0; 3], |turn| [-turn, 0.0, turn]);
    // where the face holds the edge, spans that touch as one, so that where they are cut says nothing
    let on: Vec<[f64; 2]> = {
        let mut cut: Vec<_> = (spans.iter())
            .flat_map(|s| turns.map(|by| [s.t.min() + by, s.t.max() + by]))
            .collect();
        cut.sort_by(|[p, _], [q, _]| p.total_cmp(q));
        let mut on: Vec<[f64; 2]> = Vec::with_capacity(cut.len());
        for [a, b] in cut {
            match on.last_mut() {
                Some([_, end]) if a <= *end => *end = end.max(b),
                _ => on.push([a, b]),
            }
        }
        on
    };
    // whether the edge from `t` to `u` is one place for `reach`
    let short = |t: f64, u: f64, reach: f64| {
        Extent1d::spanning(t.min(u), t.max(u)).is_some_and(|i| length_over(curve, i) <= reach)
    };
    // whether the spans hold the edge from `from` to `to`, but for gaps no longer than `reach`
    let covered = |from: f64, to: f64, reach: f64| {
        let mut t = from;
        for &[a, b] in &on {
            if t < to && b > t && (a <= t || (a < to && short(t, a, reach))) {
                t = b;
            }
        }
        t >= to || short(t, to, reach)
    };
    let on_span = |t: f64| on.iter().any(|&[a, b]| a <= t && t <= b);
    let on_run = |t: f64| {
        (rails.runs.iter()).any(|r| {
            r.over.contains_value(t, 0.0)
                || short(t, r.over.min(), r.reach)
                || short(t, r.over.max(), r.reach)
        })
    };
    // whether the face holds the edge all over a crossing's place, and one rail runs along it
    // there: past what is proved of the run, all from its end to the far side of the crossing's
    // place has to be one place, for the reach of the run and of the crossing both
    let along = |over: Extent1d, reach: f64| {
        let (from, to) = (over.min(), over.max());
        let held = |r: &Run, t: f64| {
            let most = reach.min(r.reach);
            r.sure.is_some_and(|sure| {
                sure.contains_value(t, 0.0)
                    || short(t, sure.min(), most)
                    || short(t, sure.max(), most)
            })
        };
        on.iter().any(|&[a, b]| a <= from && to <= b)
            && (rails.runs.iter()).any(|r| held(r, from) && held(r, to))
    };
    let ends = |p: Point3, reach: f64| {
        [interval.min(), interval.max()]
            .into_iter()
            .any(|t| curve.point(t).distance(p) <= reach)
    };
    let stray = |c: &Contact| {
        let (p, t) = (mine(c), t_of(c));
        !((rails.met.iter()).any(|m| mine(&m.contact).distance(p) <= m.contact.reach)
            || (rails.open.iter()).any(|o| o.at.distance(p) <= o.wide + c.reach)
            || ends(p, c.reach)
            || on_run(t)
            || on_span(t))
    };
    // a span lies on no stretch of the face's that a run is on
    let apart = |s: &Span| {
        !turns.iter().any(|by| {
            on.iter().any(|&[a, b]| {
                a <= s.t.min() + by
                    && s.t.max() + by <= b
                    && (rails.runs.iter()).any(|r| a <= r.over.max() && r.over.min() <= b)
            })
        })
    };
    if !rails.unread && (found.iter().any(stray) || spans.iter().any(apart)) {
        return false;
    }
    if !(rails.runs.iter()).all(|r| r.shared || covered(r.over.min(), r.over.max(), r.reach)) {
        return false;
    }
    // the proved crossings a contact is asked of
    let met = (rails.met.iter())
        .filter(|m| !along(m.over, m.contact.reach))
        .map(|m| Due {
            at: mine(&m.contact),
            wide: 0.0,
            within: farthest(curve, m.over, mine(&m.contact)),
            reach: m.contact.reach,
        });
    let crossed = (rails.open.iter())
        .filter(|o| o.crossed && !along(o.over, o.reach))
        .map(|o| Due {
            at: o.at,
            wide: o.wide,
            within: o.wide,
            reach: o.reach,
        });
    let mut hits: Vec<(f64, Point3)> = found.iter().map(|c| (t_of(c), mine(c))).collect();
    hits.sort_by(|p, q| p.0.total_cmp(&q.0));
    let hits: Vec<Point3> = hits.into_iter().map(|(_, p)| p).collect();
    served(met.chain(crossed).collect(), &hits)
}

/// A proved crossing a contact is asked of.
#[derive(Clone, Copy)]
struct Due {
    /// A point of the place it lies in, and how much farther than the reach from it a contact may
    /// be, in mm: nothing for a crossing that is placed.
    at: Point3,
    wide: f64,
    /// How far from `at` the crossing itself can lie, in mm.
    within: f64,
    /// The reach of the edge and the rail crossed, in mm.
    reach: f64,
}

impl Due {
    /// Whether a contact at `hit` may be this crossing.
    fn takes(&self, hit: Point3) -> bool {
        self.at.distance(hit) <= self.wide + self.reach
    }

    /// Whether this and `other`, wherever in their places they lie, are one place for the reach
    /// of either.
    fn one_with(&self, other: &Self) -> bool {
        self.at.distance(other.at) + self.within + other.within <= self.reach.min(other.reach)
    }
}

/// Whether each of `due` has one of `hits`, in order along the edge, one serving several only
/// where every two of them are one place ([`Due::one_with`]).
///
/// Each hit goes to the crossing it reaches whose last hit comes first, and to those one with it:
/// a crossing with a wide reach takes no hit that a narrower one has alone.
fn served(due: Vec<Due>, hits: &[Point3]) -> bool {
    let mut left = Vec::with_capacity(due.len());
    for d in due {
        let Some(last) = hits.iter().rposition(|h| d.takes(*h)) else {
            return false;
        };
        left.push((last, d));
    }
    left.sort_by_key(|(last, _)| *last);
    for hit in hits {
        let mut group: Vec<Due> = Vec::new();
        left.retain(|(_, d)| {
            let served = d.takes(*hit) && group.iter().all(|g| g.one_with(d));
            if served {
                group.push(*d);
            }
            !served
        });
    }
    left.is_empty()
}

mod outer_rim;

/// An edge of `side` against a face of the other: along the rails of the stated tangent
/// contacts where they say it can meet the face nowhere else (row PF6586, [`on_rails`]), else
/// read on the face ([`on_face`]).
#[allow(clippy::too_many_arguments)]
fn ef(
    ops: Operands<'_>,
    touched: &Touched,
    (given, rails): (&Given, &Rails),
    readings: &mut Readings,
    sampling: &mut Sampling,
    side: Side,
    e: EdgeId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeFace, BooleanError> {
    let rails = rails.of(ops, side, e, f);
    if rails.is_empty()
        && given.edge(side, e, f).is_none()
        && let Some(met) = outer_rim::meet(ops, side, e, f, budget, stop)?
    {
        return Ok((met, Vec::new(), None));
    }
    let railed = if rails.is_empty() {
        OnRails::Ordinary
    } else {
        on_rails(ops, side, e, &rails, budget, stop)?
    };
    if let OnRails::At(met) = railed {
        return Ok((met, Vec::new(), None));
    }
    let read = on_face(
        ops, touched, given, readings, sampling, side, e, f, budget, stop,
    )?;
    match railed {
        OnRails::Open(rails) if !agrees(ops, side, e, &read.0, &read.1, &rails) => {
            Err(rails_undecided(side, e))
        }
        _ => Ok(read),
    }
}

/// [`seam_surface`] for a net: the ball or the ring the one face on both sides of `ed` is proved to
/// be, and how far off it the net may be, in mm. `None` where the operation does not promote (row `PF6194`):
/// the general intersector's answer stands.
// perf: the net is read here again, not from the operation's readings, once per touch.
fn net_turned(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, f64)>, BooleanError> {
    let mut own = ed.fins().map(|fin| fin.face);
    let (Some(f), Some(g), None) = (own.next(), own.next(), own.next()) else {
        return Ok(None);
    };
    match ops.of(side).face(f) {
        Some(face) if f == g && matches!(face.surface(), Surface::Nurbs(_)) => {
            Readings::promoting(promotes).turned(ops, side, face, budget, stop)
        }
        _ => Ok(None),
    }
}

/// Where the edge `ed` of `body`, an arc `interval` of `curve` on a face recorded on a spindle
/// torus, crosses the torus part the face `other` is recorded on
/// ([`scx_ssi::general::SpindlePair::meridian_crossings`]); `None` where that does not decide it.
///
/// Under [`Proofs::Sample`], for a pair whose section is traced on that form, they are the form's own
/// as it is traced: the pair is the one the section is given ([`read_spindles`]), in either order of
/// the operands. For any other they are proved of the surfaces, as in every other mode. With them
/// whether they are the form's alone, for which the result owes [`Owed::BandNode`], whether there
/// are any or none.
///
/// # Errors
///
/// As [`read_spindles`].
fn meridian_crossings(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    (curve, interval): (&Curve, &Extent1d),
    (other, over): (Face<'_>, &Extent2d),
    reach: f64,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<f64>, bool)>, SurfaceError> {
    let Some(to) = spindle_torus(other.surface(), over) else {
        return Ok(None);
    };
    let body = ops.of(side);
    for fin in ed.fins() {
        let Some((own, of)) = body.face(fin.face).and_then(|f| Some((f, f.uv_box()?))) else {
            continue;
        };
        let Some(on) = spindle_torus(own.surface(), &of) else {
            continue;
        };
        let res = body.resolution();
        let traced = match side {
            Side::A => read_spindles([own, other], [&of, over], proofs, res, budget, stop)?,
            Side::B => read_spindles([other, own], [over, &of], proofs, res, budget, stop)?
                .map(|pair| pair.turned()),
        };
        let sampled = traced.is_some();
        let (pair, by) = match traced {
            Some(pair) => (Some(pair), proofs),
            None => (SpindlePair::new([on, to], [0.0; 2]), Proofs::Prove),
        };
        if let Some(at) = pair.and_then(|p| p.meridian_crossings(curve, *interval, reach, by)) {
            return Ok(Some((at, sampled)));
        }
    }
    Ok(None)
}

/// The crossings of `curve` at the parameters `at` that lie on `surface` over `over`, within
/// `reach` of its extent.
fn crossings_on(
    curve: &Curve,
    at: &[f64],
    surface: &Surface,
    over: &Extent2d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let mut hits = Vec::with_capacity(at.len());
    for &t in at {
        let point = curve.point(t);
        let foot = surface
            .invert(point, None, Some(over), budget, stop)?
            .into_foot()
            .at;
        // The foot in the extent's own turn: the extent may lie a turn on from the surface's, or
        // end at the seam on the other side of it. Held in the extent, its place decides.
        let turn = surface.domain().u.period();
        let turns = turn.map(|p| lifts(p, over.x_interval(), 0.5 * p, foot.x).collect());
        let near = |uv: &Point2| surface.point(*uv).distance(point) <= reach;
        let on = turns
            .unwrap_or_else(|| vec![foot.x])
            .into_iter()
            .map(|x| {
                Point2::new(
                    x.clamp(over.x_min(), over.x_max()),
                    foot.y.clamp(over.y_min(), over.y_max()),
                )
            })
            .find(near);
        if let Some(uv) = on {
            hits.push(CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact: HitContact::Crossing,
            });
        }
    }
    Ok(hits)
}

/// The contacts and spans of an edge of `side` against a face of the other: where a fact
/// covers the pair, read through [`curve_on_surface`] (the same hits; a stated fact the
/// edge leaves is refused).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
#[expect(
    clippy::too_many_lines,
    reason = "one edge against one face: the closed forms, then the search, then the hits judged"
)]
fn on_face(
    ops: Operands<'_>,
    touched: &Touched,
    given: &Given,
    readings: &mut Readings,
    sampling: &mut Sampling,
    side: Side,
    e: EdgeId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeFace, BooleanError> {
    let mut contacts = Vec::new();
    let mut spans = Vec::new();
    let fside = side.other();
    let (Some(ed), Some(fc), Some(parts)) = (
        ops.of(side).edge(e),
        ops.of(fside).face(f),
        touched.parts(fside, f),
    ) else {
        return Ok((contacts, spans, None));
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok((contacts, spans, None));
    };
    // PF6253: a seam apart from the wall meets it nowhere: the walls' section answers there.
    // PF6645: a wall's rim meets a chamfer past the other wall's rim at the two rims' crossings,
    // which the edge against that wall gives.
    // PF7793: a seam of a wall that leans to the face's meets it where its line crosses it.
    let pierced = touched.apart().pierced(side, e, f);
    if pierced.is_none()
        && (touched.apart().edge(side, e, [f]) || touched.apart().past_rim(side, e, f))
    {
        return Ok((contacts, spans, None));
    }
    let acc = recorded(ed.accuracy());
    let face_acc = face_accuracy_for_edge(ops, parts, fside, e, budget, stop)?;
    let reach = ops.coincidence(acc, face_acc);
    let (Some(eb), Some(fb)) = (ed.bounding_box(), parts.at) else {
        return Ok((contacts, spans, None));
    };
    if eb.are_disjoint(&fb, reach) {
        return Ok((contacts, spans, None));
    }
    let operand = fside.operand();
    let uv_box = fc
        .uv_box()
        .ok_or(BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: f,
        }))?;
    // The ring a round edge is the seam of, for [`crate::rim_crossings::seam_past_a_rim`], and how far its net
    // is from it. perf: a net's reading, made once.
    let mut own_ring = None;
    if matches!(curve, Curve::Circle(_))
        && matches!(fc.surface(), Surface::Torus(_) | Surface::Nurbs(_))
    {
        let mut fins = ed.fins();
        if let (Some(x), Some(y), None) = (fins.next(), fins.next(), fins.next())
            && x.face == y.face
            && let Some(wall) = ops.of(side).face(x.face)
        {
            let read = readings.of(ops, side, wall, budget, stop)?;
            own_ring = Some(read.map_or_else(|| (wall.surface(), 0.0), |r| (r.surface(), r.gap)))
                .filter(|(s, _)| matches!(s, Surface::Torus(_)))
                .map(|(s, gap)| (s.clone(), gap));
        }
    }
    // The cylinder a straight edge is the seam of, for [`crate::rim_crossings::past_a_rim`]: a net that is
    // one is read as it, as the other face is below (PF11532). perf: a net's reading, made once.
    let mut own_wall = None;
    if sampling.unites
        && matches!(curve, Curve::Line(_))
        && matches!(fc.surface(), Surface::Cylinder(_) | Surface::Nurbs(_))
    {
        let mut fins = ed.fins();
        if let (Some(x), Some(y), None) = (fins.next(), fins.next(), fins.next())
            && x.face == y.face
            && let Some(wall) = ops.of(side).face(x.face)
        {
            let read = readings.of(ops, side, wall, budget, stop)?;
            own_wall = Some(read.map_or_else(|| wall.surface(), |r| r.surface()))
                .filter(|s| matches!(s, Surface::Cylinder(_)))
                .cloned();
        }
    }
    // A procedural face is read through its net, the reach widened by its bound (BO32),
    // unless the intersector reads it by its own closed form (a turned line's hyperboloid,
    // BB2): the exact quadric decides an edge lying on it, where the net leaves it undecided;
    // and for a circle on a revolution's axis in a plane through it (a ball's seam), the
    // generator against the circle's sphere (PF1551). The route is asked at the operation's
    // resolution, at most the reach the face is then read at: a circle the generator is an
    // arc of within it (PF3573) is one within the reach too. A NURBS face proved a plane, a
    // cylinder (PF907) or a torus is read as that, the reach widened by the proved bound, as stage 4
    // reads it (PF2242: a twisted skin within 4e-8 of a cylinder, where the general
    // curve-net intersector refuses); its hits' uv are then the net's feet.
    // perf: the face is read once per operation, shared with stage 4; stage 2 reads every
    // NURBS face an edge reaches (booleans corpus +6.5% instructions, PF2242).
    let reading = readings.of(ops, fside, fc, budget, stop)?;
    let (surface, gap, over) = if let Some(r) = reading {
        (std::borrow::Cow::Borrowed(r.surface()), r.gap, *r.over())
    } else if scx_surface::reads_exactly_along(curve, interval, fc.surface(), ops.a.resolution()) {
        (std::borrow::Cow::Borrowed(fc.surface()), 0.0, uv_box)
    } else {
        let zone = ops.a.resolution().zone().mm();
        let (s, g) = read_as(fc.surface(), &uv_box, zone, sampling.proofs, budget, stop)
            .map_err(|x| of_edge_face(x, side, e, curve, f))?;
        (s, g, uv_box)
    };
    let is_read = reading.is_some();
    let promotes = sampling.promotes;
    let res = Resolution::new(Length::from_mm(reach + gap)).unwrap_or_else(|| ops.a.resolution());
    let on_surface = |x| of_edge_face(x, side, e, curve, f);
    let own = || own_edge(ops.of(fside), parts, curve, interval, reach);
    // The coincidence check on a NURBS surface is the decision site
    // `DecisionSite::CoincidenceCheck` ([`Sampling`]); a line takes no check (the pin answers
    // it by its line intersector), so no sampled arm. A NURBS curve that is straight, and a
    // curve decided before the check is reached, is still marked: over-marking is safe.
    let nurbs = matches!(&*surface, Surface::Nurbs(_)) && !matches!(curve, Curve::Line(_));
    // Along a meridian of one spindle torus, a face on another is read by the difference of the two
    // tori's forms (row PF8449), under Sample as the two faces' section is where that is traced on the
    // form too (rows PF7135, PF7136): the form finds every crossing, or leaves the pair to the search
    // below. The search gives a seam that dips into the other spindle by less than the coincidence as
    // one touch, and the section, which crosses the seam on either side of it, then goes over it uncut.
    let by_form = if given.edge(side, e, f).is_none() {
        meridian_crossings(
            ops,
            (side, ed),
            (curve, interval),
            (fc, &uv_box),
            reach,
            sampling.proofs,
            budget,
            stop,
        )
        .map_err(on_surface)?
    } else {
        None
    };
    let by_form = match by_form {
        // `surface` may be the face's net, which stands up to `gap` off it: the search counts it too.
        Some((at, sampled)) => Some((
            crossings_on(curve, &at, &surface, &over, reach + gap, budget, stop)
                .map_err(on_surface)?,
            sampled,
        )),
        None => None,
    };
    let mut read = |uv_box: &Extent2d,
                    budget: &mut Budget|
     -> Result<(Vec<CurveSurfaceHit>, bool), BooleanError> {
        Ok(match given.edge(side, e, f) {
            None if let Some(t) = own() => (vec![CurveSurfaceHit::Overlap { t }], false),
            None if let Some((hits, sampled)) = &by_form => {
                // No hit says as much of the form as one does: the edge goes by the face uncut.
                if *sampled {
                    let own = ed.fins().map(|fin| (side, fin.face));
                    sampling.owe_on(Owed::BandNode, own.chain([(fside, f)]).collect());
                }
                (hits.clone(), false)
            }
            None => {
                let proofs = sampling.proofs;
                let d = proofs.fork_decision_when(
                    DecisionSite::CoincidenceCheck,
                    &mut (&mut *budget, stop),
                    (curve, interval, &*surface, uv_box),
                    |_, _| Ok(nurbs),
                    |run, (c, ce, s, se)| {
                        intersect_curve_ranged(c, ce, s, se, res, run.0, run.1)
                            .map(|found| (found, None))
                            .map_err(|x| Refusal::of(on_surface(x)))
                    },
                    // The search after the check is the decision site
                    // `DecisionSite::CurveSurfaceSeeds` (row PF3756), forked inside the
                    // check's sampled arm; its mark rides out with the value.
                    |run, l, at| sampled::checked_then_seeded(proofs, l, run, at, res, on_surface),
                );
                let faces = || {
                    let mut at = vec![(fside, f)];
                    at.extend(ed.fins().map(|fin| (side, fin.face)));
                    at
                };
                let (found, seeds) = sampling.keep(d, faces)?;
                sampling.keep_mark(seeds, faces);
                found
            }
            Some(_)
                if !is_read
                    && let Some(t) = on_own_net(
                        ed,
                        fc.surface(),
                        uv_box,
                        (reach, ops.a.resolution()),
                        budget,
                        stop,
                    ) =>
            {
                (vec![CurveSurfaceHit::Overlap { t }], false)
            }
            Some(lies) => {
                let hits =
                    match curve_on_surface(curve, interval, &surface, uv_box, res, budget, stop)
                        .map_err(on_surface)?
                    {
                        OnSurface::Proved(t) | OnSurface::Isolated(t) => t
                            .into_iter()
                            .map(|t| CurveSurfaceHit::Overlap { t })
                            .collect(),
                        OnSurface::Leaves(hits) => match lies {
                            Lies::Stated(fact) => return Err(false_fact(fact)),
                            Lies::Implied => hits,
                        },
                    };
                (hits, false)
            }
        })
    };
    let (mut hits, ranged) = match (pierced, fc.surface()) {
        (Some(ts), Surface::Cylinder(k)) => (
            ts.iter()
                .map(|&t| {
                    let point = curve.point(t);
                    CurveSurfaceHit::Point {
                        t,
                        uv: k.invert(point, Some(&over)).foot().at,
                        point,
                        contact: HitContact::Crossing,
                    }
                })
                .collect(),
            false,
        ),
        _ => read(&over, budget)?,
    };
    // PF6889: a seam of a ball crosses another ball where the two balls' one circle does, twice,
    // though it dips no deeper between than the reach (a lens exactly the resolution deep), where
    // the intersector gives the dip as one touch.
    // PF8530, PF8672: against a plane a ball's or a ring's seam meets it where the surface's own
    // section does, though the seam dips no deeper than the reach: a touch only where the two are
    // that near. A ring's two seams meet in a vertex, where the touch is an end of the seam.
    // perf: one kind match per edge and face; three circles' closed form for such a seam with a
    // touch or an end on a plane, and the reading of its face where that is a net.
    let zone = ops.a.resolution().zone().mm();
    let touching = |h: &CurveSurfaceHit| match h {
        CurveSurfaceHit::Point { t, contact, .. } => {
            *contact == HitContact::Tangent || *t == interval.min() || *t == interval.max()
        }
        CurveSurfaceHit::Overlap { .. } => false,
    };
    let met = match (curve, &*surface, &hits[..]) {
        (Curve::Circle(c), Surface::Sphere(s), &[CurveSurfaceHit::Point { t, .. }]) => {
            seam_dip(ops.of(side), ed, c, s, t, (reach, zone))
                .map(|dip| (c, SeamAtPlane::Crosses(dip)))
        }
        (Curve::Circle(c), Surface::Plane(p), [CurveSurfaceHit::Point { t, .. }, rest @ ..])
            if rest.len() < 2 && hits.iter().all(touching) =>
        {
            match seam_surface(ops.of(side), ed) {
                Some(Surface::Nurbs(_)) => net_turned(ops, side, ed, promotes, budget, stop)?,
                k => k.map(|k| (k.clone(), 0.0)),
            }
            .and_then(|(k, off)| seam_at_plane((&k, off), c, (p, gap), *t, (reach, zone)))
            .map(|met| (c, met))
        }
        // PF7694: the touch may be past the face's rim, with a crossing still in the face.
        (Curve::Circle(c), Surface::Plane(p), []) => seam_surface(ops.of(side), ed)
            .and_then(|k| seam_past_rim(k, (c, *interval), (p, gap), (reach, zone)))
            .map(|met| (c, met)),
        _ => None,
    };
    // PF11783: a seam whose whole stretch on a plane is as far from it as the reach, nearly, stands
    // farther from the circle the ball and the plane cross in, by a second order in the reach. Its ends
    // at the poles are asked by that circle ([`pole_apart`]), and so is the stretch between them. `surface`
    // may be read off a net it stands up to `gap` from, by which it was found the farther. A stretch not
    // proved clear stays.
    // perf: the seam's surface for a circle that lies on a plane, and for a ball's a few exact sums.
    if let (Curve::Circle(c), Surface::Plane(p)) = (curve, &*surface)
        && let Some(Surface::Sphere(k)) = seam_surface(ops.of(side), ed)
        && let Some(ring) = Ring::on_plane(k, p, reach, zone)
    {
        hits.retain(|h| {
            !matches!(h, CurveSurfaceHit::Overlap { t }
                if ring.clear_of_stretch(k, (c, *t), p, reach + gap))
        });
    }
    if let Some((c, met)) = met {
        let slack = reach / c.radius().mm();
        let dip = match met {
            SeamAtPlane::Crosses(dip) => Some(dip),
            SeamAtPlane::Apart => None,
        };
        hits = dip
            .into_iter()
            .flatten()
            .filter_map(|t| on_edge(t, *interval, slack))
            .filter_map(|t| {
                let point = curve.point(t);
                let uv = match &*surface {
                    Surface::Sphere(s) => s.invert(point, Some(&over)).foot().at,
                    Surface::Plane(p) => p.invert(point, Some(&over)).foot().at,
                    _ => return None,
                };
                Some(CurveSurfaceHit::Point {
                    t,
                    uv,
                    point,
                    contact: HitContact::Crossing,
                })
            })
            .collect();
    }
    // PF12791: a seam of a ball or of the rod or cone about its middle crosses the other where their
    // circles are, though between the two it is within the reach all the way. The wall may end there, and
    // before the middle: the seam's touch is then past it, and no hit.
    // perf: one kind match per edge and face; the pair's closed form for a seam with a touch, an end or
    // no hit.
    let mut by_section = false;
    if (hits.is_empty() || hits.iter().any(touching))
        && let Some(at) =
            crate::ball_wall::seam_crossings(ops, (side, ed), (curve, *interval), fc, reach)?
    {
        hits =
            crossings_on(curve, &at, &surface, &over, reach, budget, stop).map_err(on_surface)?;
        by_section = true;
    }
    // PF13623: a straight edge that would touch a round wall past the wall's end meets it where its own
    // flat wall's section with it runs ([`crate::touch_past_end`]).
    let mut at_own_section = Vec::new();
    if let (Curve::Line(l), Surface::Cylinder(k), []) = (curve, &*surface, &hits[..])
        && given.edge(side, e, f).is_none()
    {
        let (reach, edge) = (reach + gap, (l, *interval));
        at_own_section = crate::touch_past_end::met_at(
            ops,
            (side, ed),
            edge,
            fc,
            (k, &over),
            reach,
            budget,
            stop,
        )?;
        hits = crossings_on(curve, &at_own_section, &surface, &over, reach, budget, stop)
            .map_err(on_surface)?;
    }
    // PF2882: an end of the edge at a sphere's pole apart from the face (its sphere crosses
    // the face beyond the reach, `pole_apart`) stands for no crossing: the run's root is the
    // crossing, and the end is no hit (a ball's seam from a pole in the band of a shallow
    // crossing with a ball beside it, the crossing 5e-3 on). Read again with such ends.
    // perf: the poles' feet only where a hit is at an end; a second read only where an end
    // is such a pole.
    if given.edge(side, e, f).is_none() && !matches!(&*surface, Surface::Nurbs(_)) {
        // An end hit's uv is on the face itself where the surface is the face's own.
        let at = |t: f64| {
            hits.iter().find_map(|h| match h {
                CurveSurfaceHit::Point { t: x, uv, .. } if *x == t => {
                    Some((!is_read).then_some(*uv))
                }
                _ => None,
            })
        };
        let [v0, v1] = ed.ends();
        let apart = [
            match at(interval.min()) {
                Some(uv) => {
                    touched.apart().vertex(side, v0, [f])
                        || pole_apart(ops, side, v0, fc, uv, reach, budget, stop)?
                }
                None => false,
            },
            match at(interval.max()) {
                Some(uv) => {
                    touched.apart().vertex(side, v1, [f])
                        || pole_apart(ops, side, v1, fc, uv, reach, budget, stop)?
                }
                None => false,
            },
        ];
        if apart.contains(&true) {
            hits =
                intersect_curve_apart(curve, interval, &surface, &over, res, apart, budget, stop)
                    .map_err(on_surface)?;
        }
        // PF7023, PF7302: an end at a corner stands for the run's root as well (`classify`), an edge
        // starting within the coincidence of the face and crossing it farther on. Where one of
        // the edge's walls passes the face beside the corner (`passes_beside`), the crossing is a
        // hit of its own: the section of the two crosses the edge there and never reaches the corner.
        // The corner's own hit stays. A line against a plane has its root already, and a NURBS curve
        // keeps it beside its end (PF1085).
        // Where the angle is too small for that proof against the bends, the edge's own root says that
        // the two cross, and it is enough that the section of no wall with the face comes to the corner, nor
        // closes about it (`crosses_past`): the seam of a bore's round that starts 7e-6 over the round of
        // the disc's rim, the two 5e-3 radians apart, and goes through it 1.3e-3 on. The run then holds
        // that one root and no turn, so past it the edge leaves the coincidence.
        // perf: per end hit of a conic edge, or of a straight one on a curved face, four closed-form feet per wall (a NURBS wall read
        // once more); a second read only where a wall passes or its section stays off.
        else if !matches!(
            (curve, &*surface),
            (Curve::Line(_), Surface::Plane(_)) | (Curve::Nurbs(_), _)
        ) {
            let (mut past, mut off) = ([false; 2], [false; 2]);
            for ((slot, off), (t, v)) in past
                .iter_mut()
                .zip(&mut off)
                .zip([(interval.min(), v0), (interval.max(), v1)])
            {
                let Some(p) = at(t)
                    .and_then(|_| ops.of(side).vertex(v))
                    .map(scx_brep::Vertex::point)
                else {
                    continue;
                };
                // unread where the edge has no wall: nothing says then what is near its end
                let mut none_comes = None;
                for wall in ed.fins().filter_map(|fin| ops.of(side).face(fin.face)) {
                    let own = Readings::default()
                        .of(ops, side, wall, budget, stop)?
                        .map(|r| (r.surface().clone(), r.gap));
                    let (own, own_gap) = own
                        .as_ref()
                        .map_or_else(|| (wall.surface(), 0.0), |(s, g)| (s, *g));
                    let reads = (reach, gap + own_gap);
                    if passes_beside(own, &surface, p, reads, budget, stop) {
                        *slot = true;
                        break;
                    }
                    none_comes = Some(
                        none_comes != Some(false)
                            && crosses_past(own, &surface, p, reads, budget, stop),
                    );
                }
                *off = !*slot && none_comes == Some(true);
            }
            for (apart, crossing) in [(past, false), (off, true)] {
                if !apart.contains(&true) {
                    continue;
                }
                let ends: Vec<Point3> = hits
                    .iter()
                    .filter_map(|h| match h {
                        CurveSurfaceHit::Point { point, .. } => Some(*point),
                        CurveSurfaceHit::Overlap { .. } => None,
                    })
                    .collect();
                let more = intersect_curve_apart(
                    curve, interval, &surface, &over, res, apart, budget, stop,
                )
                .map_err(on_surface)?;
                hits.extend(more.into_iter().filter(|h| {
                    matches!(h, CurveSurfaceHit::Point { point, contact, .. }
                        if (!crossing || *contact == HitContact::Crossing)
                            && ends.iter().all(|q| q.distance(*point) > reach))
                }));
                let place = |h: &CurveSurfaceHit| match h {
                    CurveSurfaceHit::Point { t, .. } => *t,
                    CurveSurfaceHit::Overlap { t } => t.min(),
                };
                hits.sort_by(|p, q| place(p).total_cmp(&place(q)));
            }
        }
    }
    // Two copies of one curve, the edge's and the face's, may be apart by their recorded
    // accuracies, and by the contact tolerance (the resolution) where nothing larger is
    // recorded: two places closer than that are one place (12-10 sub-resolution ruling (a)).
    // The face's box is where its own copy reaches, so the edge's copy may pass that box's
    // side by as much where the curve turns along it (a hole's edge at its lowest point;
    // PF2989: a rod's end circle moved `1e-14` off a thread's start rim passes the end disc's
    // box by that much for `2e-7` mm of the rim; PF3002: a pocket's top `1.5e-6` under a
    // bored block's end face, the bore's end circle passing the pocket's sides' boxes by
    // that much), and the overlap read in the exact box breaks there into pieces whose inner
    // ends meet no point (where stage 2 then made an edge-edge contact of the two rims, at an
    // arbitrary place along them, which held the march's end `1.2e-6` from it; or left the
    // pocket's span loose, `LooseSpan`). Where one run read over the box grown by that much
    // and the rounding of copies covers several pieces, they are one overlap, each gap
    // bridged only where the edge's normal distance from the face's surface over it, measured, is below the
    // coincidence by more than the rounding of copies: nothing at or above the resolution is
    // closed (ruling (e)). Only the gaps are bridged: the ends stay the exact box's, as at a
    // corner where the edge leaves the face a grown run would go on past the corner's point.
    // The span records the largest gap it bridged, raised onto the edge's pieces as a
    // sampled accuracy owing BridgeGap, with a warning (ruling (d), [`Span::bridged`]).
    // perf: one more read of the edge over the grown box, and three feet on the face per gap,
    // only where the exact box's read gave more than one overlap (before PF2989, only where
    // an accuracy was recorded), or where a closed edge's overlaps leave out its vertex: a
    // foot of it, and that read and six feet where it is beside the face.
    let rounding = rounding_of_copies(ops.size()).mm();
    let coincide = acc
        .zip(face_acc)
        .map(|(p, q)| p.sum(q))
        .or_else(|| acc.or(face_acc).map(Accuracy::length))
        .map_or(0.0, Length::mm)
        .max(ops.a.resolution().contact().mm());
    let pieces = hits
        .iter()
        .filter(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
        .count();
    // Round a closed edge the gap may lie across the edge's own vertex: the piece before it and the
    // piece after it are neighbours there too, and one piece may be both (PF8448: a cone's foot
    // circle `1e-5` beside a loft's of the same radius, past the box of the loft's flat end for 0.09 mm
    // about its start). Such a gap is closed up to the vertex from either side.
    let open = ed.ends()[0] == ed.ends()[1] && ends_beside_start(&hits, *interval);
    let grown = if pieces > 1 || open {
        within(&surface, grown_by(&surface, over, coincide + rounding))
    } else {
        None
    };
    // most such edges leave the face far from their vertex, which is then no gap's middle
    let across = match &grown {
        Some(grown) if open => {
            let foot = surface
                .invert(curve.point(interval.min()), None, Some(grown), budget, stop)
                .map_err(|x| BooleanError::of_surface(x, operand, f, NurbsSite::SurfaceFoot))?
                .into_foot();
            foot.distance < coincide && grown.contains_point(foot.at, 0.0)
        }
        _ => false,
    };
    let mut bridges: Vec<(Extent1d, f64, Point3)> = Vec::new();
    if let Some(grown) = grown.filter(|_| pieces > 1 || across) {
        let (wide, _) = read(&grown, budget)?;
        // The edge's distance from the face's surface over a gap: its normal distance, the
        // foot sought over the whole surface (not only the face's exact box, so a lateral
        // pass beyond the box is not counted), measured at the gap's quarter points
        // (sampled, not a bound; between the samples the gap is bounded only by the wide
        // read): the bridge choice owes Owed::BridgeGap, recorded on the bridged edges
        // (`build::record_bridged`).
        let mut off = |ts: [f64; 3]| -> Result<(f64, f64), BooleanError> {
            let mut most = (0.0_f64, ts[1]);
            for t in ts {
                let foot = surface
                    .invert(curve.point(t), None, Some(&over), budget, stop)
                    .map_err(|x| BooleanError::of_surface(x, operand, f, NurbsSite::SurfaceFoot))?
                    .into_foot();
                if foot.distance > most.0 {
                    most = (foot.distance, t);
                }
            }
            Ok(most)
        };
        let limit = coincide - rounding;
        let quarters = |g: Extent1d| [0.25, 0.5, 0.75].map(|k| g.min() + g.length() * k);
        let mut one = bridged(hits, &wide, limit, |g| off(quarters(g)))?;
        if across {
            let period = once_round(curve, *interval, rounding);
            // from the vertex, the middle of the whole gap, towards the piece
            let thirds = |v: f64, end: f64| [0.0, 1.0, 2.0].map(|k| v + (end - v) * k / 3.0);
            close_up(&mut one, &wide, (*interval, period), limit, |v, end| {
                off(thirds(v, end))
            })?;
        }
        hits = one
            .into_iter()
            .map(|(h, g)| {
                // A gap within the rounding of copies (pieces that met or overlapped, at
                // 0) closed nothing two copies may not already be apart by: not recorded.
                if let (CurveSurfaceHit::Overlap { t }, Some((g, at))) = (&h, g)
                    && g > rounding
                {
                    bridges.push((*t, g, curve.point(at)));
                }
                h
            })
            .collect();
    }
    // PF6281: an edge at one height off a plane wall, within the reach of it, that stands
    // between it and a second wall of the same side on its far side, the two more than the
    // reach apart, lies on neither ([`seam_between`]): a ball's seam in a strip one zone wide
    // each side of it (the ball about y less `|x| < d`, `d` the zone) is `d` from both walls;
    // read on both, its pieces end at no merged point. It stands in the gap, and goes with
    // it, as its poles do ([`between_faces`]).
    // perf: only for an overlap of a line or circle edge level with an axis-square plane
    // face and at least the zone off it: two feet, and one box test per edge of the other
    // side and of its own face where it is between.
    let overlap = |h: &CurveSurfaceHit| matches!(h, CurveSurfaceHit::Overlap { .. });
    let apart = (given.edge(side, e, f).is_none()
        && hits.iter().any(overlap)
        && seam_between(ops, side, ed, fc, reach, budget, stop)?)
    .then_some(Apart {
        side,
        edge: e,
        face: f,
        reach,
    });
    if apart.is_some() {
        hits.retain(|h| !overlap(h));
    }
    if let Curve::Line(line) = curve
        && hits
            .iter()
            .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
        && apart_by_own_wall(
            ops,
            side,
            ed.fins().map(|fin| fin.face),
            line.point(interval.mid()),
            fc,
            reach,
            budget,
            stop,
        )?
    {
        hits.retain(|h| !matches!(h, CurveSurfaceHit::Overlap { .. }));
    }
    // PF6253: a rim of a wall that crosses the face's in two lines meets it on those lines: the
    // intersector reads the dip between them, no deeper than the reach, as one touch, or as a run
    // along the face where the rim is parted there and this edge ends inside the dip, or as
    // nothing where the wall is parted there and this face's box leaves the dip's middle out.
    let touch = |h: &CurveSurfaceHit| {
        matches!(
            h,
            CurveSurfaceHit::Overlap { .. }
                | CurveSurfaceHit::Point {
                    contact: HitContact::Tangent,
                    ..
                }
        )
    };
    if let Surface::Cylinder(k) = fc.surface()
        && let Some(ts) = ed.fins().find_map(|fin| {
            touched
                .apart()
                .on_rim(side, [fin.face, f], (curve, *interval))
        })
    {
        hits.retain(|h| !touch(h));
        // a crossing the intersector did read is that line's, kept as it is
        let read: Vec<Point3> = hits
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { point, .. } => Some(*point),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect();
        hits.extend(ts.into_iter().filter_map(|t| {
            let point = curve.point(t);
            if read.iter().any(|p| p.distance(point) <= reach) {
                return None;
            }
            Some(CurveSurfaceHit::Point {
                t,
                uv: k.invert(point, Some(&over)).foot().at,
                point,
                contact: HitContact::Crossing,
            })
        }));
    }
    // PF12536: a rim whose wall runs along the plane and crosses it in lines meets it on those lines, though it
    // stands past the plane between them by no more than the reach ([`crate::flat_dip`]).
    // perf: the rim is read once; each touch of it passes its zeros, and each crossing given the hits read.
    let touch = |h: &CurveSurfaceHit| {
        matches!(
            h,
            CurveSurfaceHit::Point {
                contact: HitContact::Tangent,
                ..
            }
        )
    };
    let own = &mut Readings::default();
    if let Surface::Plane(p) = fc.surface()
        && hits.iter().any(touch)
        && let Some(rim) = crate::flat_dip::Rim::of(ops, (side, ed), fc, own, budget, stop)?
    {
        let (mut met, mut kept) = (Vec::new(), Vec::with_capacity(hits.len()));
        for h in hits {
            let places = match h {
                CurveSurfaceHit::Point {
                    t,
                    contact: HitContact::Tangent,
                    ..
                } => rim.crossings(t, reach, own, budget, stop)?,
                _ => None,
            };
            match places {
                Some(ts) => met.extend(ts.into_iter().filter(|x| x.crosses).map(|x| x.t)),
                None => kept.push(h),
            }
        }
        hits = kept;
        // a crossing read already is that line's, kept as it is
        for t in met {
            budget.charge(hits.len() as u64)?;
            stop.check()?;
            let at = curve.point(t);
            let read = |h: &CurveSurfaceHit| matches!(h, CurveSurfaceHit::Point { point, .. } if point.distance(at) <= reach);
            if !hits.iter().any(read) {
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv: p.invert(at, Some(&over)).foot().at,
                    point: at,
                    contact: HitContact::Crossing,
                });
            }
        }
    }
    // PF2234: a line edge proved to cross a sphere twice, its crossings farther apart than the
    // reach (the closed-form roots), is inside the ball between them. The intersector reads a
    // dip shallower than the reach as one touch at the nearest approach; the edge meets the
    // face at its two crossings instead, each placed as any crossing.
    // PF3258: the same for a cylinder, where the edge's faces are planes each of which the
    // plane section reads as crossing the cylinder (`plane_crosses_cylinder`, at the pair's
    // own reach as stage 4 reads it, PF3288): there the face's section with the cylinder
    // crosses the edge at the two roots, and the edge must meet it there (a hole tilted 1e-6
    // into a block's side, 1e-6 past it at the bottom and 1.1e-5 at the top: the side's section
    // is the exact conic, but the bottom edge read one touch, the posts pinched at one vertex).
    // Where a face reads the touch (a pocket a hair into a bore, the touch strip) or no section
    // at all (a plane no deeper than the tolerance into the cylinder over its height, standing
    // off it past the tolerance at one end, PF3288), the touch stands.
    // perf: one closed-form root pair per tangent hit of a line on a sphere; for a cylinder,
    // the root pair, and once per edge-face pair with a tangent hit, the pair accuracy and one
    // plane section per plane face of the edge.
    let line_touches = matches!(
        (curve, fc.surface()),
        (Curve::Line(_), Surface::Cylinder(_))
    ) && hits.iter().any(|h| {
        matches!(
            h,
            CurveSurfaceHit::Point {
                contact: HitContact::Tangent,
                ..
            }
        )
    });
    let planes_cross = if let Surface::Cylinder(k) = fc.surface()
        && line_touches
    {
        let mut all = true;
        for fin in ed.fins() {
            let Some(g) = ops.of(side).face(fin.face) else {
                all = false;
                break;
            };
            let (Surface::Plane(p), Some(pe)) = (g.surface(), g.uv_box()) else {
                all = false;
                break;
            };
            // The pair's reach, as stage 4 reads the pair ([`pair_accuracy`]); a plane face
            // stage 2 has not reached is read at its own accuracy.
            let [pa, pb] = match touched.parts(side, fin.face) {
                Some(pg) => {
                    let faces = match side {
                        Side::A => [(g, pg), (fc, parts)],
                        Side::B => [(fc, parts), (g, pg)],
                    };
                    pair_accuracy(ops, faces, budget, stop)?
                }
                None => match side {
                    Side::A => [g.accuracy(), fc.accuracy()],
                    Side::B => [fc.accuracy(), g.accuracy()],
                },
            };
            let tol = Length::from_mm(ops.coincidence(pa, pb));
            if !scx_ssi::analytic::plane_crosses_cylinder(k, &uv_box, p, &pe, tol) {
                all = false;
                break;
            }
        }
        all
    } else {
        false
    };
    // A seam can dip less than the reach between two branches of the section (#698): it is
    // split where each crosses it. One that passes as close outside, the section off it, meets
    // nothing: a place on it there would be on neither body's edge.
    let past = if let (Curve::Line(l), Surface::Cylinder(_)) = (curve, fc.surface()) {
        (touched.apart()).seam_past(ops, (side, ed), (l, *interval), fc, reach, budget, stop)?
    } else {
        None
    };
    let clear = past == Some(SeamPast::Clear);
    // PF10947: `seam_past` leaves walls that lean by no more than a hundredth to what is read of them here. Such a seam
    // over the neck of the section is cut too where each branch crosses it, farther apart than the reach.
    // perf: once per seam of a cylinder with a touch on another that leans so little: arithmetic on the two frames.
    // A seam has two fins, both of its one face; an open edge has one. No radial list is walked.
    let mut fins = ed.fins();
    let slight_wall = match (line_touches, fins.len(), fins.next(), fins.next()) {
        (true, 2, Some(x), Some(y)) if x.face == y.face => (ops.of(side).face(x.face))
            .filter(|g| crate::own_crossing::lean_slightly(g.surface(), fc.surface())),
        _ => None,
    };
    let seam_crossed = |t: f64| {
        slight_wall
            .and_then(|g| Some((g.surface(), g.uv_box()?)))
            .is_some_and(|(wall, over)| {
                scx_ssi::analytic::seam_crossed(
                    (wall, &over),
                    (fc.surface(), &uv_box),
                    [acc, face_acc].map(Option::unwrap_or_default),
                    ops.a.resolution(),
                    curve.point(t),
                )
            })
    };
    let cylinder_crossings = |t: f64| -> Option<[f64; 2]> {
        let (Curve::Line(l), Surface::Cylinder(k)) = (curve, fc.surface()) else {
            return None;
        };
        if !planes_cross && !matches!(past, Some(SeamPast::Cuts { .. })) && !seam_crossed(t) {
            return None;
        }
        if let Some(SeamPast::Cuts { at: Some(at), .. }) = past {
            return crate::faceface::told_crossings(l, *interval, at, t, reach);
        }
        crate::faceface::proved_cylinder_crossings(l, *interval, k, t, reach)
    };
    // PF3434: the same for a line on a NURBS face (not read as an analytic kind): the two
    // crossings either side of the tangent hit, each proved by the curve-net solve
    // ([`crate::faceface::net_line_crossings`]), farther apart than the reach; or the one
    // crossing inside the edge where the dip runs past its end.
    let mut net_crossings: Vec<(f64, Vec<scx_surface::NetCrossing>)> = Vec::new();
    if let (Curve::Line(l), Surface::Nurbs(_), false) = (curve, fc.surface(), is_read) {
        for h in &hits {
            if let CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } = *h
                && let Some(x) = crate::faceface::net_line_crossings(
                    l,
                    *interval,
                    fc.surface(),
                    t,
                    reach,
                    budget,
                    stop,
                )
                .map_err(|x| BooleanError::of_surface(x, operand, f, NurbsSite::EdgeSurface))?
            {
                net_crossings.push((t, x.crossings()));
            }
        }
    }
    // PF8129: a circle on a cone, a cylinder or a net that dips through it by less than the
    // reach meets it at its two crossings ([`crate::rim_crossings`]).
    let mut rim_crossings: Vec<(f64, [f64; 2])> = Vec::new();
    if let Curve::Circle(_) = curve {
        let at_net = !is_read && matches!(fc.surface(), Surface::Nurbs(_));
        let rim = (ops.of(side), ed);
        let failed = |x| BooleanError::of_surface(x, operand, f, NurbsSite::EdgeSurface);
        for h in &hits {
            let CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } = *h
            else {
                continue;
            };
            let (net, read) = if at_net {
                let x = crate::rim_crossings::on_net(rim, fc, t, reach, budget, stop);
                (x.map_err(failed)?, None)
            } else {
                let x = crate::rim_crossings::crossings(rim, fc, &surface, t, reach, budget, stop);
                (None, x.map_err(failed)?)
            };
            let places = match (&net, read) {
                (Some(x), _) => x.iter().map(|x| x.point).collect(),
                (None, Some(ts)) => ts.map(|t| curve.point(t)).to_vec(),
                (None, None) => continue,
            };
            if !crate::rim_crossings::opens(rim, &surface, curve.point(t), budget, stop)
                .map_err(failed)?
            {
                continue;
            }
            // Where the wall ends on its rim there, the two walls must stand on one side of the
            // edge's plane: on opposite sides no section leads from the crossings, and the
            // rims touch (a boss over a frustum's rim).
            let mut on_rim = false;
            for p in places {
                on_rim |= match boundary_near(
                    ops,
                    touched,
                    fside,
                    f,
                    p,
                    None,
                    (None, None),
                    budget,
                    stop,
                )? {
                    Near::Clear => false,
                    Near::Vertex(..) => true,
                    Near::Edges(near) => near.iter().any(|(e, ..)| {
                        let e = ops.of(fside).edge(*e);
                        e.is_none_or(|e| e.fins().any(|x| x.face != f))
                    }),
                };
            }
            // Both rims are asked then, each against the other's wall: with a cone held as a net
            // on either side only one would be read at the crossings, so neither is. (A cylinder
            // held as a net is read as one; an edge's own net against a cylinder is a cone's.)
            let cone_net = net.is_some()
                || matches!(&*surface, Surface::Cylinder(_))
                    && ed.fins().any(|x| {
                        let g = ops.of(side).face(x.face);
                        g.is_none_or(|g| matches!(g.surface(), Surface::Nurbs(_)))
                    });
            if on_rim && (cone_net || !crate::rim_crossings::one_side(rim, fc)) {
                continue;
            }
            net_crossings.extend(net.map(|x| (t, x)));
            rim_crossings.extend(read.map(|x| (t, x)));
        }
    }
    // PF10296: a ball's own seam past a post a hair off touching the ball from inside. The section
    // of the two crosses the seam on both sides of the touch, so the seam is cut there.
    if let (Curve::Circle(c), Surface::Cylinder(post)) = (curve, fc.surface()) {
        let mut fins = ed.fins();
        if let (Some(one), Some(two), None) = (fins.next(), fins.next(), fins.next())
            && one.face == two.face
            && let Some(g) = ops.of(side).face(one.face)
            && let Surface::Sphere(ball) = g.surface()
        {
            for h in &hits {
                budget.charge(1)?;
                if let CurveSurfaceHit::Point {
                    t,
                    contact: HitContact::Tangent,
                    ..
                } = *h
                {
                    let ts =
                        scx_ssi::analytic::seam_crossings((ball, post), c, *interval, t, reach);
                    rim_crossings.extend(ts.map(|ts| (t, ts)));
                }
            }
        }
    }
    // PF11532: a rod's own seam over a lens under the resolution that a rim cuts open, in a union:
    // the walls' section goes from rim to rim and crosses the seam once. The intersector reads the
    // dip as one touch at its middle, or as nothing where the middle is past the rim.
    if sampling.unites
        && let (Curve::Line(l), Surface::Cylinder(k)) = (curve, &*surface)
        && let Some(wall) = &own_wall
        && let Some((x, dip)) =
            crate::rim_crossings::past_a_rim(wall, (l, *interval), (k, &over), reach)
    {
        let read = |h: &CurveSurfaceHit| match h {
            CurveSurfaceHit::Point { t, contact, .. } => {
                *contact == HitContact::Crossing && (t - x).abs() * l.direction().length() <= reach
            }
            CurveSurfaceHit::Overlap { t } => t.min() <= x && x <= t.max(),
        };
        if !hits.iter().any(read) {
            // the touch at an end of the edge is its vertex's, and stays
            hits.retain(|h| {
                !matches!(h, CurveSurfaceHit::Point { t, contact: HitContact::Tangent, .. }
                    if dip.min() < *t && *t < dip.max()
                        && interval.min() < *t && *t < interval.max())
            });
            let point = curve.point(x);
            hits.push(CurveSurfaceHit::Point {
                t: x,
                uv: k.invert(point, Some(&over)).foot().at,
                point,
                contact: HitContact::Crossing,
            });
        }
    }
    // #3604: a round's own seam that dips through another round, deepest past that one's rail, crosses
    // it on its way there ([`crate::rim_crossings::seam_past_a_rim`]).
    if given.edge(side, e, f).is_none()
        && by_form.is_none()
        && let Some((own, own_gap)) = &own_ring
    {
        let crossings = crate::rim_crossings::seam_past_a_rim(
            (ops.of(side), ed, own),
            (fc, &surface, &over),
            (res, gap + own_gap),
            budget,
            stop,
        )
        .map_err(on_surface)?;
        for (touch, x) in crossings {
            let CurveSurfaceHit::Point { point: p, .. } = x else {
                continue;
            };
            hits.retain(|h| {
                !matches!(h, CurveSurfaceHit::Point { t, contact: HitContact::Tangent, .. } if *t == touch)
            });
            let read = |h: &CurveSurfaceHit| matches!(h, CurveSurfaceHit::Point { point, .. } if point.distance(p) <= reach);
            if !hits.iter().any(read) {
                hits.push(x);
                in_order(&mut hits);
            }
        }
    }
    // PF3410: a circle edge of a cone or cylinder touching the other across the crescent the
    // pair is one touch over meets it where it meets their generator ([`crate::crescent`]).
    let mut crescent_touches: Vec<(f64, CurveSurfaceHit)> = Vec::new();
    if let Curve::Circle(_) = curve {
        for h in &hits {
            if let CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } = *h
                && let Some(at) = crate::crescent::rim_touch(
                    (ops, side, touched),
                    ed,
                    fc,
                    (curve, *interval, t),
                    &over,
                    budget,
                    stop,
                )?
            {
                crescent_touches.push((t, at));
            }
        }
    }
    // PF4990: a NURBS edge lying along a NURBS face read as a plane, cylinder or torus meets
    // the reading where the face's own bend crosses it (a sheet's arch over a notch 0.5 wide,
    // the notch's top read as a plane 3e-7 off it): the hit says nothing of the face, which the
    // edge does not cross there, and the solve on the net has no root to prove. Where the edge
    // is proved within the reach of the face from one end of its run over it to the other, that
    // run is the answer, and the hits in it are part of it.
    let hits = if is_read && matches!(curve, Curve::Nurbs(_)) {
        let near = (reach - gap, reach);
        lying_through(
            hits,
            (curve, interval),
            (&surface, &over),
            near,
            budget,
            stop,
        )
        .map_err(|x| BooleanError::of_surface(x, operand, f, NurbsSite::EdgeSurface))?
    } else {
        hits
    };
    let hits: Vec<CurveSurfaceHit> = hits
        .into_iter()
        .flat_map(|h| match h {
            CurveSurfaceHit::Point {
                contact: HitContact::Tangent,
                ..
            } if clear => vec![],
            CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } if let Some((_, xs)) = net_crossings.iter().find(|(at, _)| *at == t) => xs
                .iter()
                .map(|x| CurveSurfaceHit::Point {
                    t: x.t,
                    uv: x.uv,
                    point: x.point,
                    contact: HitContact::Crossing,
                })
                .collect(),
            CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } if let Some(ts) =
                crate::faceface::proved_crossings(curve, *interval, fc.surface(), t, reach)
                    .or_else(|| cylinder_crossings(t)) =>
            {
                ts.into_iter()
                    .filter_map(|t| {
                        let point = curve.point(t);
                        let uv = match fc.surface() {
                            Surface::Sphere(k) => k.invert(point, Some(&over)).foot().at,
                            Surface::Cylinder(k) => k.invert(point, Some(&over)).foot().at,
                            _ => return None,
                        };
                        Some(CurveSurfaceHit::Point {
                            t,
                            uv,
                            point,
                            contact: HitContact::Crossing,
                        })
                    })
                    .collect()
            }
            CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } if let Some((_, at)) = crescent_touches.iter().find(|(from, _)| *from == t) => {
                vec![*at]
            }
            CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } if let Some((_, ts)) = rim_crossings.iter().find(|(at, _)| *at == t) => ts
                .iter()
                .filter_map(|&t| {
                    let point = curve.point(t);
                    let uv = match &*surface {
                        Surface::Cylinder(k) => k.invert(point, Some(&over)).foot().at,
                        Surface::Cone(k) => k.invert(point, Some(&over)).foot().at,
                        _ => return None,
                    };
                    Some(CurveSurfaceHit::Point {
                        t,
                        uv,
                        point,
                        contact: HitContact::Crossing,
                    })
                })
                .collect(),
            h => vec![h],
        })
        .collect();
    // A fitted edge touching the face that one of its own walls touches: placed by the surfaces.
    let at = ((ops, side, touched), ed, fc, (acc, reach));
    let (mut hits, mut by_surfaces) = placed_by_surfaces(at, curve, hits, budget, stop)?;
    // One the reach leaves out by the edge's own accuracy, where the walls touch.
    let missed = crate::fitted_touch::missed(
        (ops, side, touched),
        ed,
        fc,
        (curve, interval),
        (&surface, &over),
        &hits,
        reach,
        on_surface,
        budget,
        stop,
    )?;
    if !missed.is_empty() {
        let new = |x: &Placed| {
            by_surfaces
                .binary_search_by(|t| t.total_cmp(&x.foot.t))
                .is_err()
        };
        let missed: Vec<Placed> = missed.into_iter().filter(new).collect();
        by_surfaces.extend(missed.iter().map(|x| x.foot.t));
        by_surfaces.sort_by(f64::total_cmp);
        hits.extend(missed.into_iter().map(|x| CurveSurfaceHit::Point {
            t: x.foot.t,
            uv: x.uv,
            point: x.foot.point,
            contact: HitContact::Tangent,
        }));
        in_order(&mut hits);
    }
    // PF9899: which crossings of a run that ends in a touch are places of their own on this face.
    let hits = crate::returning::one_touch(ops, ed, (fside, fc), hits, reach, budget, stop)?;
    // PF11523: an edge between two spindles crosses a third where the three walls meet.
    let (hits, owing) = crate::three_spindles::placed(
        ops,
        (side, ed),
        (curve, interval),
        (fc, &uv_box),
        hits,
        reach,
        budget,
        stop,
    )?;
    let mut owing = owing.into_iter().peekable();
    // Where the contacts of the last hit start, if its place on the edge owes a proof.
    let mut from: Option<usize> = None;
    for (i, h) in hits.into_iter().enumerate() {
        if let Some(from) = from.take() {
            owe_the_foot(&mut contacts, from, (side, e), budget, stop)?;
        }
        from = owing.next_if_eq(&i).map(|_| contacts.len());
        match h {
            CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact,
            } => {
                // A hit on a read face is only located by the reading: a crossing is refined
                // onto the net by the certified curve-net solve from the reading's `t` and the
                // net's foot there (PF2242 ruling: hits left on the read cylinder lay up to
                // its bound off the net, and the loops built on them crossed); one past an end
                // of the edge is at that end where the end is proved within the reach (PF10049). A hit at an end of
                // the edge (the vertex, on the read face within its gap, places it) and a
                // tangent hit (no crossing to prove) keep their point; their uv is the net's
                // foot. So does one placed by the edge's own flat wall (`at_own_section`, PF14189): the
                // edge passes the net within the reach there, and need not cross it. The route is the
                // hit's kind and where it came from, decided before any solve; an unproved
                // crossing is refused by name. A hit whose net foot (certified, over the whole
                // net) is farther than the reach and the reading's bound is no point of the
                // face: the surface read runs on past the net's image (a half-turn net is read
                // over the whole turn, `reading::placed`), the net does not pass there, and the
                // hit is dropped before any solve (pt-9feda7b8: an edge across a boss's
                // half-cylinder meets the read cylinder on its far side too, 5.4 off the net).
                // perf: one foot per hit, and one Newton + Krawczyk solve per crossing, on a
                // read face.
                let (t, uv, point) = match fc.surface() {
                    Surface::Nurbs(net) if is_read => {
                        let (foot, _, d) = surface_foot(fc, fside, point, budget, stop)?;
                        if d > reach + gap {
                            continue;
                        }
                        if contact == HitContact::Crossing
                            && t != interval.min()
                            && t != interval.max()
                            && !at_own_section.contains(&t)
                        {
                            budget.charge(1)?;
                            let x = scx_surface::net_crossing(curve, *interval, net, t, foot, reach)
                                // one at an end is the vertex there: only within the reach
                                .filter(|x| {
                                    (interval.min() < x.t && x.t < interval.max())
                                        || x.bound <= reach
                                })
                                .ok_or(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                                    operand,
                                    at: Entity::Face(f),
                                    site: NurbsSite::EdgeSurface,
                                }))?;
                            (x.t, x.uv, x.point)
                        } else {
                            (t, foot, point)
                        }
                    }
                    _ => (t, uv, point),
                };
                // PF670 edge-level R2 (the coordinator's 12-06 ruling for boolean48's slice
                // 2): an edge of a wall crossing the other wall inside their band, where the
                // two walls are one surface to within the band's bound, meets it at no
                // determined place; it lies on that wall over the band (an overlap), and the
                // band's own pieces and ruling ends (stage 4) place it. No contact is made.
                if contact == HitContact::Crossing
                    && in_band_of((ops, side, touched), ed, fc, &uv_box, point, reach)
                {
                    // A straight rim of a plane face inside a plane band end to end (PF3261,
                    // PF3262: a cap's band taking the whole cap, a gap narrower than the
                    // tolerance past it folded in) lies on the other face over its whole
                    // length: the band is one place of the two faces, and no band-end line
                    // crosses the rim to place it (cap-review-5 FIX 4: the cap's side rims
                    // were placed nowhere, the face it lies on kept whole over the cap).
                    if let Curve::Line(_) = curve
                        && in_plane_band_end_to_end(
                            (ops, side, touched),
                            ed,
                            fc,
                            &uv_box,
                            point,
                            reach,
                        )
                    {
                        spans.push(Span {
                            side,
                            edge: e,
                            face: f,
                            t: *interval,
                            ranged,
                            read: reach + 2.0 * gap,
                            stub: reach + gap,
                            bridged: None,
                        });
                    }
                    continue;
                }
                let s = fc.contains_uv(uv).ok_or_else(|| undecided(fc, fside, f))?;
                // The boundary first, as stage 4 places a sample (`faceface::place`): a
                // point within coincidence of a boundary edge or vertex is on it, whatever
                // the rounding of the uv test says. A crossing at a face's rim in a tilted
                // frame reads a hair outside the region and was dropped (BO-tilt, 81 §34).
                // PF605: a hit at an end of the edge is the edge's vertex there, on the
                // boundary as that vertex is.
                let end = if t == interval.min() {
                    Some(ed.ends()[0])
                } else if t == interval.max() {
                    Some(ed.ends()[1])
                } else {
                    None
                };
                // PF1745: the point's own walls (the edge's faces, or at an end every face at
                // its vertex) may keep it apart from the face, as at the vertex itself (`vf`).
                // perf: only where the reach is wider than the resolution (recorded accuracy).
                // PF2882: an end at a sphere's pole whose sphere crosses the face beyond the
                // reach is apart from it, as at the pole itself (`vf`).
                // PF6253: so is an end of a seam apart from the wall.
                if let Some(v) = end
                    && (touched.apart().vertex(side, v, [f])
                        || Candidate::Vf(side, v, f).clear(ops, touched.clear(), budget, stop)?
                        || pole_apart(
                            ops,
                            side,
                            v,
                            fc,
                            (!is_read).then_some(uv),
                            reach,
                            budget,
                            stop,
                        )?)
                {
                    continue;
                }
                let walls = match end {
                    _ if !wider_than_resolution(ops, reach) => Vec::new(),
                    Some(v) => walls_at(ops.of(side), v),
                    None => ed.fins().map(|g| g.face).collect(),
                };
                if apart_by_own_wall(
                    ops,
                    side,
                    walls.iter().copied(),
                    point,
                    fc,
                    reach,
                    budget,
                    stop,
                )? {
                    continue;
                }
                let mut near = boundary_near(
                    ops,
                    touched,
                    fside,
                    f,
                    point,
                    acc,
                    (Some(e), end),
                    budget,
                    stop,
                )?;
                // PF1745: a straight rim edge that crosses one of the point's own planar
                // walls inside it farther than the reach from the point is apart from it there.
                // PF2234: a rim edge inside the ball of a sphere the hit's edge lies on, between
                // its two crossings, is not met there: the crossings' contacts answer for it.
                // The hit, on that rim by the boundary-first reading, is then no contact with
                // the face either, however the rounding of the uv test reads it (PF4075 fix: a
                // ball's seam over a block's edge turned off the axes read `Inside` 4.8e-13
                // from the rim, a face contact the lying run's pieces never hold; `Near` on
                // the axes, dropped).
                // PF6253: a seam through the face beside its rim, apart from the wall that rim
                // bounds, is on neither the rim nor a vertex of it.
                // PF9974: but where that rim is a seam that crosses this one's wall at the same place, the
                // two and the section meet in it, and the point is on both.
                // PF7022: but where both walls end in a chamfer there, the two chamfers' own edges cross
                // the curve the lens closes on, and may cross it at one place by both corners.
                let past_both = touched.apart().meets_past_both(side, ed, fc);
                let clear = match &mut near {
                    Near::Vertex(v, ..) => {
                        !past_both && touched.apart().edge(side, e, walls_at(ops.of(fside), *v))
                    }
                    Near::Edges(list) => {
                        list.retain(|x| {
                            let rim = ops.of(fside).edge(x.0);
                            let walls = rim.iter().flat_map(|r| r.fins()).map(|fin| fin.face);
                            !touched.apart().edge(side, e, walls)
                                || (touched.apart()).cross_at_one(ops, side, [e, x.0], point, x.3)
                        });
                        list.is_empty()
                    }
                    Near::Clear => false,
                };
                if clear {
                    near = Near::Clear;
                }
                // PF7021: a chamfer's edge that crosses the other wall elsewhere passes the rim at
                // that wall's end beside it.
                if let Near::Edges(list) = &mut near {
                    let apart = touched.apart();
                    list.retain(|x| !apart.passes_the_end(side, e, point, x.3, x.0));
                }
                let mut own_ball = false;
                if let Near::Edges(list) = &mut near {
                    list.retain(|x| !pierces_apart(ops, side, &walls, point, x.0, reach));
                    // PF3553: but for a tangent hit on a rim edge dipping surely under the
                    // resolution into the ball. The depth rule reads the edge's pass through the
                    // face no deeper than the coincidence as one touch at its deepest point;
                    // within the coincidence of a rim edge that the edge runs along there (a
                    // sphere's seam 3e-6 over a block's rim edge, which dips 3e-6 into the ball),
                    // the touch is the rim's, as for any hit there (module docs), so the merge
                    // cuts the rim where it cuts the seam. Dropped, the touch was the face's
                    // alone, the seam's run along the rim was cut at it and the rim's was not
                    // (`imprint_piece`). A rim at the resolution's depth or deeper is dropped as
                    // before (12-10 (e)).
                    let tangent = contact == HitContact::Tangent;
                    let rim = list.len();
                    let mut kept = Vec::with_capacity(rim);
                    for x in core::mem::take(list) {
                        if !inside_own_ball(ops, side, ed, x.0, x.1, reach, budget, stop)?
                            || (tangent && shallow_in_own_ball(ops, side, ed, x.0, x.1))
                        {
                            kept.push(x);
                        }
                    }
                    *list = kept;
                    own_ball = rim > 0 && list.is_empty();
                }
                if own_ball {
                    continue;
                }
                if matches!(&near, Near::Edges(list) if list.is_empty()) {
                    near = Near::Clear;
                }
                if s == UvSide::Outside && matches!(near, Near::Clear) {
                    continue;
                }
                let tangent = contact == HitContact::Tangent;
                // A curved NURBS edge touching the face (a lofted or swept rim grazing it) is
                // built as the pin builds any curve's tangent hit: a touching contact, which
                // owes the proof that imprint's topology there is right (80 `BO41` as built).
                let touch = (tangent && matches!(curve, Curve::Nurbs(n) if n.degree() > 1))
                    .then_some(Owed::NurbsEdgeFoot);
                let mine = Member {
                    on: On::Edge { edge: e, t },
                    point,
                };
                // PF6288: a seam's crossing beside a pole that goes with the gap it stands in
                // is no meeting with the pole.
                // perf: per crossing, whether an end is a sphere's pole; the feet only for a pole
                // within the reach of the crossing.
                // PF7021: so is a chamfer's edge crossing the other wall at that wall's end, near its
                // own corner.
                let mut off_end =
                    end.is_none() && touched.apart().off_its_corner(side, e, point, reach);
                if end.is_none() {
                    for v in ed.ends() {
                        off_end |= pole_of(ops.of(side), v)
                            .is_some_and(|(_, q)| q.distance(point) <= reach)
                            && between_faces(ops, side, v, fc, reach, budget, stop)?;
                    }
                }
                match near {
                    // The vertex tests answer there, and say nothing of a touch: a tangent
                    // hit at the vertex is a touching contact with it, so the merged point
                    // there is a touch (PF46: two parallel cylinders' rims touching at
                    // their seam vertices). Where the edge ends at that vertex, the two
                    // vertices place the point and nothing is read on the edge, so a curved
                    // NURBS edge owes no `NurbsEdgeFoot` there (PF660).
                    // PF7022: the two corners are apart from the walls, so no vertex test answers.
                    Near::Vertex(v, at, r) if past_both && !tangent => {
                        let theirs = Member {
                            on: On::Vertex(v),
                            point: at,
                        };
                        contacts.push(Contact {
                            closing: true,
                            ..Contact::of(side, mine, theirs, r, false)
                        });
                    }
                    Near::Vertex(v, at, r) => {
                        if tangent {
                            let mut placed = false;
                            for w in ed.ends() {
                                placed |= touch.is_some()
                                    && !placed
                                    && meet(ops, touched, side, w, v, budget, stop)?;
                            }
                            contacts.push(
                                Contact::of(
                                    side,
                                    mine,
                                    Member {
                                        on: On::Vertex(v),
                                        point: at,
                                    },
                                    r,
                                    true,
                                )
                                .owing(
                                    touch.filter(|_| !placed),
                                    side,
                                    e,
                                ),
                            );
                        }
                    }
                    Near::Edges(near) => {
                        for (edge, t2, foot, r, owed) in near {
                            let (mut mine, mut theirs) = (mine, (t2, foot));
                            // PF12649: the edge's own meeting with the rim places the touch.
                            if tangent
                                && end.is_none()
                                && let Some(rim) = ops.of(fside).edge(edge)
                                && let Some(m) =
                                    touch_place::meeting((ed, t), fc, (rim, t2), r, budget, stop)?
                            {
                                mine = Member {
                                    on: On::Edge {
                                        edge: e,
                                        t: m.mine.0,
                                    },
                                    point: m.mine.1,
                                };
                                theirs = m.theirs;
                            }
                            let (t2, foot) = theirs;
                            contacts.push(
                                Contact::of(
                                    side,
                                    mine,
                                    Member {
                                        on: On::Edge { edge, t: t2 },
                                        point: foot,
                                    },
                                    r,
                                    tangent,
                                )
                                .owing(owed, fside, edge)
                                .owing(touch, side, e)
                                .off_end_where(off_end, side)
                                .by_section(by_section),
                            );
                        }
                    }
                    Near::Clear if s == UvSide::Inside => {
                        // PF6294: a crossing inside the edge with a definition read through its
                        // fitted net is placed on the edge, whichever operand holds it: the hit
                        // is a root of the net, where the edge's point is its own curve's and
                        // the definition's point at the same uv is off by the fit. An edge with
                        // a recorded accuracy places it too: one rule for both. An end, a boundary
                        // contact, a tangent hit, an exact read and a face read as a primitive
                        // keep the merge's rule.
                        let fitted =
                            matches!(fc.surface(), Surface::Procedural(_)) && !is_read && gap > 0.0;
                        let direct = end.is_none() && !tangent;
                        // A touch placed by the surfaces is on this face, and the fitted edge
                        // passes beside it ([`crate::fitted_touch`]).
                        let by_surfaces =
                            tangent && by_surfaces.binary_search_by(|x| x.total_cmp(&t)).is_ok();
                        contacts.push(
                            Contact::of(
                                side,
                                mine,
                                Member {
                                    on: On::Face { face: f, uv },
                                    point: fc.surface().point(uv),
                                },
                                reach,
                                tangent,
                            )
                            .owing(touch, side, e)
                            .off_end_where(off_end, side)
                            .by_section(by_section)
                            .placed_by(if by_surfaces {
                                Some(fside)
                            } else {
                                (fitted && direct).then_some(side)
                            }),
                        );
                    }
                    // A hit past the face's uv box by up to the reach has its uv clamped
                    // onto the box's side (`intersect_curve`), which reads `Near` the rim
                    // there. Where `surface(uv)` then lies farther from the hit than the
                    // reach, the hit is past the face, not on its boundary, and no boundary
                    // entity is near for that reason (research 74 §78, PF941: a box edge
                    // 1.00025e-5 past a near-coincident face's corner, just beyond reach).
                    Near::Clear if point.distance(fc.surface().point(uv)) > reach + gap => {}
                    // A hit on the rim (its foot within rounding of a rim vertex or edge) that
                    // is farther than the coincidence from every rim entity is not on the
                    // boundary, as the vertex and edge tests decide there: no contact. The hit
                    // is within the reach of the face's point and a hair past that of the rim
                    // entity at the same place, by the rounding between the two (#18301: a
                    // hole's rim 1e-5 inside a cone's top rim, the two seams lined up).
                    Near::Clear => {
                        let foot = fc.surface().point(uv);
                        let rim = boundary_near(
                            ops,
                            touched,
                            fside,
                            f,
                            foot,
                            acc,
                            (None, None),
                            budget,
                            stop,
                        )?;
                        if matches!(rim, Near::Clear) {
                            return Err(near_without(fside, f));
                        }
                    }
                }
            }
            CurveSurfaceHit::Overlap { t } => {
                for end in [t.min(), t.max()] {
                    if let Some(c) = inner_end(
                        ops,
                        touched,
                        side,
                        e,
                        f,
                        (curve, interval),
                        end,
                        (acc, reach + gap),
                        budget,
                        stop,
                    )? {
                        contacts.push(c);
                    }
                }
                spans.push(Span {
                    side,
                    edge: e,
                    face: f,
                    t,
                    ranged,
                    read: reach + 2.0 * gap,
                    stub: reach + gap,
                    bridged: bridges.iter().find(|b| b.0 == t).map(|b| (b.1, b.2)),
                });
            }
        }
    }
    if let Some(from) = from {
        owe_the_foot(&mut contacts, from, (side, e), budget, stop)?;
    }
    Ok((contacts, spans, apart))
}

/// Marks the contacts from `from` on, those of a crossing moved along `edge` of `side` to a foot on it
/// (PF11523), as owing that foot's proof.
fn owe_the_foot(
    contacts: &mut [Contact],
    from: usize,
    (side, edge): (Side, EdgeId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    stop.check()?;
    budget.charge(contacts.len().saturating_sub(from) as u64)?;
    for c in contacts.iter_mut().skip(from) {
        *c = c.owing(Some(Owed::NurbsEdgeFoot), side, edge);
    }
    Ok(())
}

/// The contact at the end `t` of a span of edge `e` (of `side`) on face `f` of the other side,
/// where that end lies inside the face, clear of its boundary, and is no end of the edge: the
/// edge leaves the face's surface there (a crease of a ruled sheet, PF1075), so the span's end
/// is a point where edge and face meet, as a crossing is (the pin's range solution ends are
/// points of the classification). An end on the face's boundary is the boundary's own contact,
/// and an end of the edge its vertex's ([`vf`]). `reach` is the span's reading distance.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn inner_end(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    e: EdgeId,
    f: FaceId,
    (curve, interval): (&Curve, &Extent1d),
    t: f64,
    (acc, reach): (Option<Accuracy>, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let fside = side.other();
    let Some(fc) = ops.of(fside).face(f) else {
        return Ok(None);
    };
    let coincidence = ops.coincidence(acc, None);
    let t = placed(curve, *interval, t, coincidence, (side, e))?;
    let p = curve.point(t);
    // An end of the edge (by its point: a span end is read a rounding off the interval's)
    if [interval.min(), interval.max()]
        .into_iter()
        .any(|x| curve.point(x).distance(p) <= coincidence)
    {
        return Ok(None);
    }
    let foot = face_foot(fc, fside, p, budget, stop)?;
    if !(foot.distance <= reach && foot.side == Some(UvSide::Inside)) {
        return Ok(None);
    }
    let near = boundary_near(
        ops,
        touched,
        fside,
        f,
        foot.point,
        acc,
        (Some(e), None),
        budget,
        stop,
    )?;
    if !matches!(near, Near::Clear) {
        return Ok(None);
    }
    Ok(Some(Contact::of(
        side,
        Member {
            on: On::Edge { edge: e, t },
            point: p,
        },
        Member {
            on: On::Face {
                face: f,
                uv: foot.uv,
            },
            point: foot.point,
        },
        reach,
        false,
    )))
}

/// `hits` of the edge `curve` over `interval` with `surface` over `over`, a face's reading, the
/// point hits replaced by one overlap where the edge lies along the whole face through them
/// (PF4990).
///
/// From each hit the edge is followed both ways ([`run_end`]) to its own end or to where its
/// foot leaves `over`, grown by `reach`. It lies along the face there where it comes to one of
/// the two each way before it stands farther than `reach` from the surface, and every point
/// between is within `within` (the reach less the reading's bound) of the surface
/// ([`curve_on_surface`]: closed form, not the points stepped through). An edge that leaves the
/// surface by more over the face, on either side of the hit, crosses or touches it at a place,
/// and keeps its hit.
// perf: per point hit of a NURBS edge on a read face, some tens of closed-form feet, and one
// more curve-surface solve where the edge runs off the face both ways without leaving it.
fn lying_through(
    hits: Vec<CurveSurfaceHit>,
    (curve, interval): (&Curve, &Extent1d),
    (surface, over): (&Surface, &Extent2d),
    (within, reach): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let Some(res) = Resolution::new(Length::from_mm(within)) else {
        return Ok(hits);
    };
    let over = &grown_by(surface, *over, reach);
    let mut runs: Vec<Extent1d> = Vec::new();
    for h in &hits {
        let CurveSurfaceHit::Point { t, .. } = *h else {
            continue;
        };
        if runs.iter().any(|r| r.contains_value(t, 0.0)) {
            continue;
        }
        let on = (surface, over);
        let Some(lo) = run_end(curve, t, interval.min(), on, reach, budget, stop)? else {
            continue;
        };
        let Some(hi) = run_end(curve, t, interval.max(), on, reach, budget, stop)? else {
            continue;
        };
        let Some(run) = Extent1d::new(lo, hi).filter(|r| r.length() > 0.0) else {
            continue;
        };
        match curve_on_surface(curve, &run, surface, over, res, budget, stop) {
            Ok(OnSurface::Proved(t) | OnSurface::Isolated(t)) => runs.extend(t),
            Err(x @ (SurfaceError::Exhausted(_) | SurfaceError::Stopped)) => return Err(x),
            // It leaves the surface, or is not decided: no proof that the edge lies there, and
            // the hit stands.
            Ok(OnSurface::Leaves(_)) | Err(_) => {}
        }
    }
    if runs.is_empty() {
        return Ok(hits);
    }
    let mut out: Vec<CurveSurfaceHit> = hits
        .into_iter()
        .filter(|h| match h {
            CurveSurfaceHit::Point { t, .. } => !runs.iter().any(|r| r.contains_value(*t, 0.0)),
            CurveSurfaceHit::Overlap { .. } => true,
        })
        .collect();
    out.extend(runs.into_iter().map(|t| CurveSurfaceHit::Overlap { t }));
    Ok(out)
}

/// Where the curve followed from `t` towards `end` runs off `over` on `surface`: the last
/// parameter whose foot is on it, or `end` where it never does. `None` where the curve stands
/// farther than `reach` from the surface first, or at `t`, or where the place it runs off is
/// not found to rounding. By doubled steps, then halving: the parameter is a place to ask the
/// closed form up to, no proof itself. Every parameter it goes on from was read: a step lost
/// to rounding is the next parameter there is, and `end` is reached only by reading it.
fn run_end(
    curve: &Curve,
    t: f64,
    end: f64,
    (surface, over): (&Surface, &Extent2d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    // Over the face and within the reach; else whether it is off the face's side.
    let mut read = |x: f64| -> Result<(bool, bool), SurfaceError> {
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        let foot = surface
            .invert(curve.point(x), None, None, budget, stop)?
            .into_foot();
        let over_face = lies_over(surface, over, foot.at);
        Ok((over_face && foot.distance <= reach, !over_face))
    };
    if !read(t)?.0 {
        return Ok(None);
    }
    let mut step = (end - t) * f64::EPSILON.sqrt();
    let mut on = t;
    let mut off = loop {
        if on == end {
            return Ok(Some(end));
        }
        let next = if (end - on).abs() <= step.abs() {
            end
        } else if on + step != on {
            on + step
        } else if end > on {
            on.next_up()
        } else {
            on.next_down()
        };
        if !read(next)?.0 {
            break next;
        }
        on = next;
        step *= 2.0;
    };
    let mut adjacent = false;
    for _ in 0..f64::MANTISSA_DIGITS {
        let m = 0.5 * (on + off);
        adjacent = m == on || m == off;
        if adjacent {
            break;
        }
        if read(m)?.0 {
            on = m;
        } else {
            off = m;
        }
    }
    // Beside a parameter of 0 the floats never run out: there the two points are to be one to
    // the rounding of a length of `reach`, or the place is not found.
    let found =
        adjacent || curve.point(on).distance(curve.point(off)) <= reach * f64::EPSILON.sqrt();
    Ok((found && read(off)?.1).then_some(on))
}

/// Whether the foot `at` on `surface` lies in `over`, by any of its lifts: a foot is found on
/// the surface's own chart, whose cut may run through the middle of `over`. A side of `over` itself
/// is not told from a place a rounding outside it: `over` is a cell grown by a reach.
fn lies_over(surface: &Surface, over: &Extent2d, at: Point2) -> bool {
    let d = surface.domain();
    let holds = |x: f64, period: Option<f64>, lo: f64, hi: f64| match period {
        Some(p) if p > 0.0 => lo + (x - lo).rem_euclid(p) <= hi,
        _ => (lo..=hi).contains(&x),
    };
    holds(at.x, d.u.period(), over.x_min(), over.x_max())
        && holds(at.y, d.v.period(), over.y_min(), over.y_max())
}

/// The part of the NURBS edge `curve` over `interval` along which it is a boundary edge of a
/// face with `parts` in `body`: the whole edge but for rounding at its ends. `None` where no
/// boundary edge is the same curve, and the caller searches.
///
/// Two halves of one cut each carry the cut's traced curve, so joining them meets a traced
/// edge of one half with a face of the other that the same trace bounds. The
/// pin drops the edge to the surface by tracing it (`surface_drop_curve`).
///
/// Certificate: the two curves are within `reach` of each other at every shared parameter
/// ([`distance_within`]), and a face's boundary edge lies on its closed face, so the edge lies
/// on the face there as far as any point of it near the boundary does ([`boundary_near`]).
/// Nothing is sampled. The nets are compared first, so another curve costs a few flops.
pub(crate) fn own_edge(
    body: &Brep,
    parts: &Parts,
    curve: &Curve,
    interval: &Extent1d,
    reach: f64,
) -> Option<Extent1d> {
    let Curve::Nurbs(k) = curve else {
        return None;
    };
    parts.edges.iter().find_map(|&o| {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(m),
            interval: oi,
        } = body.edge(o)?.shape()
        else {
            return None;
        };
        let alike = k.degree() == m.degree()
            && k.points().len() == m.points().len()
            && k.points()
                .iter()
                .zip(m.points())
                .all(|(p, q)| Point3::from(*p).distance(Point3::from(*q)) <= reach);
        if !alike {
            return None;
        }
        let t = interval.intersect(*oi)?;
        // Each end may fall short of the interval's by the rounding of a parameter there: the
        // knot rounding, KNOT_RANGE_SLACK (64 ulps) times max(|end|, 1). Two cuts' parameters
        // for one point differ by no more.
        let ends = |x: f64| KNOT_RANGE_SLACK * x.abs().max(1.0);
        let whole = t.min() - interval.min() <= ends(interval.min())
            && interval.max() - t.max() <= ends(interval.max());
        (whole && distance_within(k, m, [t.min(), t.max()]).is_ok_and(|d| d <= reach)).then_some(t)
    })
}

/// All of the edge `ed`, where a face it bounds is on the net `net` itself and the edge
/// stays by the box `over` there: it lies on that face within its use's own allowance, by what a
/// body is, so on a face of the other operand on the same net too (row `PF7671`: a wall's end cut
/// across the open net its body shares, where the search for the edge's feet on the net is
/// undecided). The nets are compared record by record, never point by point, and nothing is
/// sampled. `None` where no such face is, or where the edge is not shown within `reach` of the net
/// over that box at every parameter ([`past_box`]), and the caller searches.
pub(crate) fn on_own_net(
    ed: Edge<'_>,
    net: &Surface,
    over: &Extent2d,
    (reach, res): (f64, Resolution),
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Extent1d> {
    if !matches!(net, Surface::Nurbs(_)) {
        return None;
    }
    let EdgeShape::Curve { curve: own, .. } = ed.shape() else {
        return None;
    };
    let u = ed
        .uses_on(|f| f.surface() == net)
        .find(|u| matches!(u.geom(), UseGeom::Pcurve { .. }))?;
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let past = past_box(net, curve, interval, over)?;
    let holds = |lift: f64| (Ivl::from(lift) + Ivl::from(past)).hi <= reach;
    // The use's own allowance, which may be more than its edge's: a resolution at the least.
    let zone = res.zone().mm();
    let allowed = recorded(u.bound()).map_or(zone, |a| a.length().mm().max(zone));
    if holds(allowed) {
        return Some(*interval);
    }
    // perf: the lift measured only where the allowance alone is too much
    let aim = Aim::Decide {
        allowance: (reach - past).max(0.0),
        width: LIFT_WIDTH * zone,
    };
    scx_surface::pcurve_edge_gap(net, curve, own, interval, aim, budget, stop)
        .is_ok_and(|lift| holds(lift.upper()))
        .then_some(*interval)
}

/// How narrow, in resolutions, a lift is searched where it straddles what is left for it: a choice
/// of method, the bound holds at any width.
const LIFT_WIDTH: f64 = 0.0625;

/// How far, at most, a point of `net` on `pcurve` over `run` lies from the net's own point at the
/// nearest place of the box `over`, in mm: 0 where the pcurve's enclosure is in the box, else the
/// steps back into it, along `u` and along `v`, times the net's slopes over all they cross. In mm and never in
/// parameters: a step that is rounding of one direction's numbers can be a whole mm of the other's.
/// `None` where that has no bound.
pub(crate) fn past_box(
    net: &Surface,
    pcurve: &Curve2,
    run: &Extent1d,
    over: &Extent2d,
) -> Option<f64> {
    let at = pcurve.enclose_held_over(run.min(), run.max());
    let step = |x: Ivl, lo: f64, hi: f64| {
        let below = (Ivl::from(lo) - Ivl::from(x.lo)).hi;
        let above = (Ivl::from(x.hi) - Ivl::from(hi)).hi;
        match (x.lo < lo, x.hi > hi) {
            (false, false) => 0.0,
            (true, false) => below,
            (false, true) => above,
            (true, true) => below.max(above),
        }
    };
    let steps = [
        step(at.x, over.x_min(), over.x_max()),
        step(at.y, over.y_min(), over.y_max()),
    ];
    if steps == [0.0; 2] {
        return Some(0.0);
    }
    let crossed = Extent2d::from_bounds(at.x.lo, at.y.lo, at.x.hi, at.y.hi)?.union(*over);
    let slopes = net.along_form(crossed)?;
    let mut far = [0.0_f64; 3];
    for (far, axis) in far.iter_mut().zip([Vec3::X, Vec3::Y, Vec3::Z]) {
        let slope = slopes.along(axis)?;
        let [u, v] = [(slope.du, steps[0]), (slope.dv, steps[1])]
            .map(|(d, step)| Ivl::from(d.mag()) * Ivl::from(step));
        *far = (u + v).hi;
    }
    let past = scx_num::interval::norm3_upper(far);
    past.is_finite().then_some(past)
}

/// `hits` of the edge `ed` of `side` with the face `fc`, each touch of a fitted edge where the surfaces
/// place it ([`crate::fitted_touch`]), and the edge's parameters of those, in order. Two touches the
/// surfaces place at one place are one: each came there over the one patch about it. Limit: that is the
/// place in space. An edge that returns to a point visits it at two parameters, and nothing here proves
/// those two visits are one event; two touches with no other placed between them are joined all the same.
///
/// # Errors
///
/// [`crate::fitted_touch::placed`]'s and [`on_the_face`]'s.
#[expect(clippy::type_complexity, reason = "the stage's read-only context")]
pub(crate) fn placed_by_surfaces(
    ((ops, side, touched), ed, fc, (acc, reach)): (
        (Operands<'_>, Side, &Touched),
        Edge<'_>,
        Face<'_>,
        (Option<Accuracy>, f64),
    ),
    curve: &Curve,
    hits: Vec<CurveSurfaceHit>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, Vec<f64>), BooleanError> {
    if !matches!(curve, Curve::Nurbs(_)) {
        return Ok((hits, Vec::new()));
    }
    // each by its parameter, its number in `out` and its place
    let mut placed: Vec<(f64, usize, Point3)> = Vec::new();
    let mut out = Vec::with_capacity(hits.len());
    for h in hits {
        let CurveSurfaceHit::Point {
            t,
            contact: HitContact::Tangent,
            ..
        } = h
        else {
            out.push(h);
            continue;
        };
        let by = (ops, side, touched);
        let at = crate::fitted_touch::placed(by, ed, fc, (curve, t), reach, budget, stop)?;
        let at = match at {
            Some(at) => on_the_face(ops, touched, (side, ed), fc, at, (acc, reach), budget, stop)?,
            None => None,
        };
        let Some(Placed { at, uv, foot, .. }) = at else {
            out.push(h);
            continue;
        };
        placed.push((foot.t, out.len(), at));
        out.push(CurveSurfaceHit::Point {
            t: foot.t,
            uv,
            point: foot.point,
            contact: HitContact::Tangent,
        });
    }
    placed.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut twice = vec![false; out.len()];
    placed.dedup_by(|x, kept| {
        let one = x.2.distance(kept.2) <= reach * crate::fitted_touch::NEAR;
        if let Some(gone) = twice.get_mut(x.1) {
            *gone = one;
        }
        one
    });
    let mut twice = twice.into_iter();
    out.retain(|_| twice.next() != Some(true));
    if !placed.is_empty() {
        in_order(&mut out);
    }
    Ok((out, placed.into_iter().map(|x| x.0).collect()))
}

/// Puts `hits` in the order of the edge's parameter, as the intersector gives them.
fn in_order(hits: &mut [CurveSurfaceHit]) {
    let start = |h: &CurveSurfaceHit| match *h {
        CurveSurfaceHit::Point { t, .. } => t,
        CurveSurfaceHit::Overlap { t } => t.min(),
    };
    hits.sort_by(|a, b| start(a).total_cmp(&start(b)));
}

/// The touch `at` of the fitted edge `ed` of `side` with the face `fc` ([`crate::fitted_touch`]), as
/// the face's boundary leaves it. Beside a seam of the face it is on the seam: the edge crosses the
/// seam there too, and the two are one place. On an edge that ends the face, or at a vertex, it is
/// `None`: that is a touch of two edges, which has its own reading ([`crate::one_touch`]). So it is beside
/// two seams, and where the way from the touch found to this one, the step to the seam with it, is not
/// proved to lie on one patch of the face ([`crate::fitted_touch::one_patch`]).
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; [`boundary_near`]'s and the feet's.
// perf: a second reading of the face's boundary for a touch placed so: a unit an edge, and 64 vertices or
// poles a unit; and `one_patch`.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn on_the_face(
    ops: Operands<'_>,
    touched: &Touched,
    (side, ed): (Side, Edge<'_>),
    fc: Face<'_>,
    at: Placed,
    (acc, reach): (Option<Accuracy>, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    let (f, fside) = (fc.id(), side.other());
    if let Some(parts) = touched.parts(fside, f) {
        pay(
            (parts.edges.len() + parts.vertices.len() / 64) as u64,
            budget,
            stop,
        )?;
        let poles = |&e: &EdgeId| match ops.of(fside).edge(e).map(Edge::shape) {
            Some(EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                ..
            }) => n.points().len(),
            _ => 0,
        };
        pay(
            parts.edges.iter().map(poles).sum::<usize>() as u64 / 64,
            budget,
            stop,
        )?;
    }
    let at = match boundary_near(
        ops,
        touched,
        fside,
        f,
        at.at,
        acc,
        (None, None),
        budget,
        stop,
    )? {
        Near::Clear => at,
        Near::Vertex(..) => return Ok(None),
        Near::Edges(near) => {
            // a seam is an edge with two fins of the face: an edge of an open sheet has one
            let seam = |e: EdgeId| {
                let e = ops.of(fside).edge(e);
                e.is_some_and(|e| e.fins().len() == 2 && e.fins().all(|x| x.face == f))
            };
            let &[(e, _, on, ..)] = near.as_slice() else {
                return Ok(None);
            };
            if !seam(e) {
                return Ok(None);
            }
            let Some(foot) = edge_foot_by_span(ed, side, on, reach, budget, stop)? else {
                return Ok(None);
            };
            let (uv, ..) = surface_foot(fc, fside, on, budget, stop)?;
            Placed {
                at: on,
                uv,
                foot,
                ..at
            }
        }
    };
    let by = (ops, side, touched);
    let whole = crate::fitted_touch::one_patch(by, ed, fc, &at, reach, budget, stop)?;
    Ok(whole.then_some(at))
}

/// What of a face's boundary lies within coincidence of a point.
enum Near {
    /// A boundary vertex, its point and the coincidence distance: the vertex tests answer
    /// there.
    Vertex(VertexId, Point3, f64),
    /// Boundary edges, inside them, and no vertex: each edge, its parameter, foot, the
    /// coincidence distance, and the proof the foot owes.
    Edges(Vec<(EdgeId, f64, Point3, f64, Option<Owed>)>),
    /// Nothing.
    Clear,
}

/// The boundary of `face` of `side` near `p`, a point on an entity of the other side with
/// accuracy `acc`.
fn boundary_near(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    face: FaceId,
    p: Point3,
    acc: Option<Accuracy>,
    (e, at): (Option<EdgeId>, Option<VertexId>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Near, BooleanError> {
    let Some(parts) = touched.parts(side, face) else {
        return Ok(Near::Clear);
    };
    let body = ops.of(side);
    // What the point lies in, where that may be clear of what bounds the face.
    let clear = touched.clear();
    if !clear.is_empty() {
        pay(
            (parts.vertices.len() + parts.edges.len()) as u64,
            budget,
            stop,
        )?;
    }
    let lies = match at {
        _ if clear.is_empty() => Vec::new(),
        Some(w) => walls_within(ops, side.other(), w, &mut |n| pay(n, budget, stop))?,
        None => match e {
            Some(e) => faces_of(ops, side.other(), e, &mut |n| pay(n, budget, stop))?,
            None => Vec::new(),
        },
    };
    // Whether what the point lies in is clear of a vertex or an edge of the face, its faces read and paid for.
    let apart = |on: On, budget: &mut Budget| -> Result<bool, BooleanError> {
        if lies.is_empty() {
            return Ok(false);
        }
        let charge = &mut |n| pay(n, budget, stop);
        let theirs = match on {
            On::Vertex(v) => walls_within(ops, side, v, charge)?,
            On::Edge { edge, .. } => faces_of(ops, side, edge, charge)?,
            On::Face { .. } => return Ok(false),
        };
        clear.part(side.other(), &lies, &theirs, charge)
    };
    // PF605: a point that is the other side's vertex `at` is on a boundary vertex or edge
    // as that vertex is, by the pair's one verdict ([`vv`], [`vertex_on_edge`]).
    let mine = side.other();
    for v in parts.vertices.iter().filter_map(|&v| body.vertex(v)) {
        if apart(On::Vertex(v.id()), budget)? {
            continue;
        }
        let reach = ops.coincidence(recorded(v.accuracy()), acc);
        let on = match at {
            Some(w) => meet(ops, touched, mine, w, v.id(), budget, stop)?,
            None => v.point().distance(p) <= reach,
        };
        if on {
            return Ok(Near::Vertex(v.id(), v.point(), reach));
        }
    }
    let mut near = Vec::new();
    if let Some(w) = at {
        for &e in &parts.edges {
            // PF6253: a seam's end apart from a wall is apart from that wall's rims ([`ve`]).
            let rim = body.edge(e);
            let walls = rim.iter().flat_map(|r| r.fins()).map(|fin| fin.face);
            if touched.apart().vertex(mine, w, walls)
                || apart(On::Edge { edge: e, t: 0.0 }, budget)?
            {
                continue;
            }
            if let Some((f, reach)) = vertex_on_edge(ops, mine, w, e, budget, stop)? {
                near.push((e, f.t, f.point, reach, f.owed));
            }
        }
        return Ok(if near.is_empty() {
            Near::Clear
        } else {
            Near::Edges(near)
        });
    }
    for ed in parts.edges.iter().filter_map(|&e| body.edge(e)) {
        if apart(
            On::Edge {
                edge: ed.id(),
                t: 0.0,
            },
            budget,
        )? {
            continue;
        }
        let reach = ops.coincidence(recorded(ed.accuracy()), acc);
        if !ed
            .bounding_box()
            .is_some_and(|b| b.contains_point(p, reach))
        {
            continue;
        }
        if let Some(f) = edge_foot(ed, side, p, reach, budget, stop)?
            && f.distance <= reach
        {
            near.push((ed.id(), f.t, f.point, reach, f.owed));
        }
    }
    Ok(if near.is_empty() {
        Near::Clear
    } else {
        Near::Edges(near)
    })
}

/// The boundary test of face `face` of `side` could not place a point. A face bounded by a
/// NURBS edge (a traced intersection, 73 §25) is the step 5 work [`BooleanUnsupported::Nurbs`]
/// names, refused at that edge; otherwise the method failed.
fn undecided(fc: Face<'_>, side: Side, face: FaceId) -> BooleanError {
    let nurbs = fc.uses().map(scx_brep::Use::edge).find(|e| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                ..
            }
        )
    });
    match nurbs {
        Some(e) => BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: side.operand(),
            at: Entity::Edge(e.id()),
            site: NurbsSite::PointInFace,
        }),
        None => BooleanError::Defect(BooleanDefect::UvUndecided {
            operand: side.operand(),
            face,
        }),
    }
}

const fn near_without(side: Side, face: FaceId) -> BooleanError {
    BooleanError::Defect(BooleanDefect::NearWithoutBoundary {
        operand: side.operand(),
        face,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod parts_tests {
    use std::sync::Arc;

    use scx_brep::{Brep, Document, EdgeId, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::{Made, block};

    use super::{Parts, face_accuracy_for_edge, pair_accuracy};
    use crate::geom::{Operands, Side};

    /// The top edge of a block's `top` face whose ends both have `y`.
    fn top_edge(body: &Brep, top: FaceId, y: f64) -> EdgeId {
        body.face(top)
            .unwrap()
            .uses()
            .find(|u| {
                let e = u.edge();
                (e.start().point().y - y).abs() + (e.end().point().y - y).abs() < 1e-9
            })
            .unwrap()
            .edge()
            .id()
    }

    /// A block of side `s` at `(x, y, z)`.
    fn at(
        x: f64,
        y: f64,
        z: f64,
        s: f64,
        doc: Document,
    ) -> Made<scx_testkit::bodies::made::BlockFaces> {
        let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        block(&frame, [Length::from_mm(s); 3], &doc).unwrap()
    }

    /// The unit block B with its top edge on y = 1 recorded 1e-3, and its top face.
    fn recorded_b(doc: Document) -> (Brep, FaceId) {
        let made = at(0.0, 0.0, 0.0, 1.0, doc);
        let far = top_edge(&made.body, made.faces.top, 1.0);
        let mut d = made.body.edit();
        d.edge_mut(far).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        (
            d.finish(&doc).map_err(|u| u.cause).unwrap().0,
            made.faces.top,
        )
    }

    /// PF7004: a span's parameter as its edge's. One inside keeps its place; one a rounding past
    /// an end is that end; one outside is brought in by the turns it stands away, where the point
    /// is the same; and it has no place where no turn is inside. An edge longer than its curve's
    /// period keeps what was read (PF7263).
    #[test]
    fn a_span_s_parameter_is_placed_inside_its_edge_s_interval() {
        use core::f64::consts::{FRAC_PI_2, PI, TAU};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Sense;

        let circle = scx_curve::Curve::Circle(
            scx_curve::Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        let over = |a, b| Extent1d::new(a, b).unwrap();
        let at = |e, t| super::on_interval(&circle, e, t, 1e-5);
        let near = |e, t, x: f64| at(e, t).is_some_and(|y| (y - x).abs() < 1e-14);

        // once round, closed at its vertex
        let whole = over(FRAC_PI_2, FRAC_PI_2 + TAU);
        for t in [whole.min(), 3.0, whole.max()] {
            assert_eq!(at(whole, t), Some(t));
        }
        assert_eq!(at(whole, whole.max().next_up()), Some(whole.max()));
        assert_eq!(at(whole, whole.min().next_down()), Some(whole.min()));
        assert!(near(whole, 8.357, 8.357 - TAU));
        assert!(near(whole, 0.25, 0.25 + TAU));
        assert!(near(over(0.0, TAU), 3.0 * TAU + 1.0, 1.0));
        // its vertex, a turn past either end
        assert!(near(whole, whole.max() + TAU, whole.min()));
        // the same wherever the vertex stands, though the lifts round to either side of an end
        // (the review's 1222rS), and a split beside the vertex stays where it is
        for lo in [0.2, 0.3] {
            let e = over(lo, lo + TAU);
            for t in [e.max() + TAU, e.min() - TAU, e.max() + 2.0 * TAU] {
                assert_eq!(at(e, t), Some(lo), "{lo} {t}");
            }
            for split in [lo + 1e-9, e.max() - 1e-9] {
                for turn in [TAU, -TAU] {
                    assert!(near(e, split + turn, split), "{lo} {split} {turn}");
                }
            }
        }
        // a rounding of the parameter that is a visible distance reaches no end
        let vast = scx_curve::Curve::Circle(
            scx_curve::Circle::new(Frame::WORLD, Length::from_mm(1e11), Sense::Forward).unwrap(),
        );
        assert_eq!(
            super::on_interval(&vast, whole, whole.max().next_up(), 1e-5),
            None
        );
        // a part of the circle: a turn in, its ends, and beside it
        let arc = over(0.5, PI);
        assert!(near(arc, 1.0 + TAU, 1.0) && near(arc, 1.0 - TAU, 1.0));
        assert_eq!(at(arc, PI.next_up()), Some(PI));
        assert_eq!(at(arc, 0.5_f64.next_down()), Some(0.5));
        assert_eq!(at(arc, 4.0), None);
        assert_eq!(at(arc, 0.5 - 1e-9), None);
        // a lift whose rounding is a visible distance is not taken either
        assert_eq!(
            super::on_interval(&vast, whole, 1e6 * TAU + 2.0, 1e-5),
            None
        );
        // longer than once round: as it was read, inside or out (row PF7263)
        let long = over(0.0, 3.0 * PI);
        for t in [0.25, TAU + 0.25, 2.0 * TAU + 0.25] {
            assert_eq!(at(long, t), Some(t));
        }
        let second = over(TAU, TAU + 1.0);
        let on_long = |t| super::span_holds(&circle, long, second, t, 1e-5);
        assert_eq!(on_long(TAU + 0.5), Some(true));
        assert_eq!(on_long(0.5), Some(false));
        // turns too large to count one by one end the search, with no place
        let far = scx_num::fmath::powi(2.0, 54) * TAU;
        assert_eq!(at(whole, far), None);

        let turn = over(0.0, TAU);
        let holds = |over, t| super::span_holds(&circle, turn, over, t, 1e-5);
        assert_eq!(holds(over(TAU, 2.0 * TAU), 2.0), Some(true));
        assert_eq!(holds(over(5.0 * TAU, 5.0 * TAU + 3.0), 2.0), Some(true));
        assert_eq!(holds(over(TAU, TAU + 1.0), 2.0), Some(false));
        // the vertex, at either end of the edge
        assert_eq!(holds(over(TAU, TAU + 1.0), 0.0), Some(true));
        assert_eq!(holds(over(0.0, 1.0), TAU), Some(true));
        let line = scx_curve::Curve::Line(
            scx_curve::Line::through(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)).unwrap(),
        );
        assert_eq!(
            super::span_holds(&line, over(0.0, 9.0), over(TAU, 2.0 * TAU), 2.0, 1e-5),
            Some(false)
        );
        assert_eq!(super::on_interval(&line, over(0.0, 1.0), 2.0, 1e-5), None);
    }

    /// PF7004, the review's 1222xL: the parameters' rounding finds a place, the curve's points
    /// decide it. An edge longer than its curve's period by a length that shows, or by turns the
    /// rounding cannot tell apart, is read as longer; and a span's place a turn away is the
    /// edge's only where the two points agree.
    #[test]
    fn a_turn_within_the_parameters_rounding_is_asked_of_the_points() {
        use core::f64::consts::TAU;
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Sense;

        let circle = |r| {
            scx_curve::Curve::Circle(
                scx_curve::Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
            )
        };
        let over = |a, b| Extent1d::new(a, b).unwrap();
        let within = 1e-5;
        let pipe = circle(20.0);

        // 8.9e-7 past a turn, under the rounding of 1.9e-6 and 1.8e-5 mm long
        let lo = scx_num::fmath::powi(2.0, 30);
        let more = over(lo, lo + TAU + 1e-6);
        let excess = more.length() - TAU;
        assert!(excess < super::parameter_rounding(more, TAU) && 20.0 * excess > within);
        assert_eq!(super::once_round(&pipe, more, within), None);
        let past = more.max() + 1.0;
        assert_eq!(super::on_interval(&pipe, more, past, within), Some(past));
        let last = over(more.max() - 7e-7, more.max());
        let first = lo + 4e-7;
        assert!(!last.contains_value(first, 0.0) && last.contains_value(first + TAU, 0.0));
        assert_eq!(
            super::span_holds(&pipe, more, last, first, within),
            Some(false)
        );
        // the same excess on a circle it does not show on is one turn
        let pin = circle(2.0);
        assert_eq!(super::once_round(&pin, more, within), Some(TAU));
        assert_eq!(
            super::span_holds(&pin, more, last, first, within),
            Some(true)
        );

        // an excess that the length's own rounding takes away (1222zK)
        let hidden = over(-scx_num::fmath::powi(2.0, -51), TAU);
        assert!(hidden.length() <= TAU);
        let (start, near_end) = (0.5 * hidden.min(), over(TAU - 0.01, TAU));
        let beyond = TAU.next_up();
        let wide = circle(1e11);
        assert_eq!(super::once_round(&wide, hidden, within), None);
        assert_eq!(
            super::on_interval(&wide, hidden, beyond, within),
            Some(beyond)
        );
        assert_eq!(
            super::span_holds(&wide, hidden, near_end, start, within),
            Some(false)
        );
        // it does not show at radius 2, and an edge of one period has none at any
        assert_eq!(super::once_round(&pin, hidden, within), Some(TAU));
        assert_eq!(super::on_interval(&pin, hidden, beyond, within), Some(TAU));
        assert_eq!(
            super::span_holds(&pin, hidden, near_end, start, within),
            Some(true)
        );
        assert_eq!(super::once_round(&wide, over(0.0, TAU), within), Some(TAU));

        // five turns, within the rounding of one
        let lo = scx_num::fmath::powi(2.0, 54);
        let five = over(lo, lo + 32.0);
        assert!(five.length() <= TAU + super::parameter_rounding(five, TAU));
        // on a circle too small for any excess to show, too
        for c in [&pipe, &circle(1e-7)] {
            assert_eq!(super::once_round(c, five, within), None);
            let past = five.max() + 8.0;
            assert_eq!(super::on_interval(c, five, past, within), Some(past));
            let end = over(lo + 16.0, lo + 32.0);
            assert_eq!(
                super::span_holds(c, five, end, lo + 12.0, within),
                Some(false)
            );
        }

        // a million turns on, a step of the parameter is 93 mm on this circle
        let (vast, t) = (circle(1e11), 0.2);
        let start = 1e6 * TAU + t;
        let step = over(start, start.next_up());
        for end in [step.min(), step.max()] {
            assert!(vast.point(end).distance(vast.point(t)) > 1.0);
        }
        let whole = over(0.0, TAU);
        assert_eq!(super::span_holds(&vast, whole, step, t, within), None);
        assert_eq!(super::on_interval(&vast, whole, start, within), None);
        // where the points agree, both ends of the same step hold it
        assert_eq!(super::span_holds(&pin, whole, step, t, within), Some(true));
        // and what is far from the span is not on it, however coarse the parameters
        assert_eq!(
            super::span_holds(&vast, whole, step, 3.0, within),
            Some(false)
        );
    }

    /// A span whole turns off its edge covers it only as far as the move's rounding and the period's
    /// allow (row PF7363, review 1259Q): `[-TAU, -2^-51]` a turn on is `[0, TAU]` in doubles, and
    /// leaves out 4e-5 mm of a circle of radius 1e11. On one of radius 2 that is under the tolerance.
    #[test]
    fn a_span_moved_by_a_turn_covers_no_more_than_it_surely_holds() {
        use core::f64::consts::{PI, TAU};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Sense;

        let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let circle = |r: f64| {
            scx_curve::Curve::Circle(
                scx_curve::Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
            )
        };
        let (pin, wide, whole) = (circle(2.0), circle(1e11), over(0.0, TAU));
        let lies = |c: &scx_curve::Curve, on: &[Extent1d]| {
            super::lies_all_along(c, whole, on.iter().copied(), 1e-5)
        };
        let hair = scx_num::fmath::powi(2.0, -51);
        assert_eq!(-hair + TAU, TAU);
        let far = 1e6 * TAU;
        for on in [
            over(-TAU, -hair),
            over(-TAU, 0.0),
            over(TAU, 2.0 * TAU),
            over(PI, PI + TAU),
            over(far, far + TAU),
        ] {
            assert!(lies(&pin, &[on]), "{on:?}");
            assert!(!lies(&wide, &[on]), "{on:?}");
        }
        // As it was read, with no turn, a lap is the edge at any size.
        assert!(lies(&wide, &[whole]) && lies(&pin, &[whole]));
        assert!(lies(&wide, &[over(0.0, 4.0), over(3.0, TAU)]));
        // Nor does a move hide a stretch that is left out at radius 2.
        for on in [over(-TAU, -1e-4), over(TAU + 1e-4, 2.0 * TAU)] {
            assert!(!lies(&pin, &[on]), "{on:?}");
        }
    }

    /// Research 98 (PF2329 S3, `Parts`): a face's edge record counts only near that edge.
    /// B's top edge on y = 1 records 1e-3 (B's pcurves are exact). A 0.2 block standing on
    /// B's top at y 0.1..0.3 meets it within the resolution's reach (every edge record of
    /// the face made it 1e-3); one at y 0.8..1.0, on the recorded edge, within its record.
    #[test]
    fn a_face_pair_reads_an_edge_record_only_near_that_edge() {
        let doc = Document::default();
        let (b, top) = recorded_b(doc);
        let gb = b.face(top).unwrap();
        let pb = Parts::of(gb);
        assert_eq!(pb.off_vertices, None);
        assert_eq!(pb.wide_edges.len(), 1);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let reach = |y: f64, budget: &mut Budget| {
            let a = at(0.4, y, 0.8, 0.2, doc);
            let fa = a.body.face(a.faces.top).unwrap();
            let pa = Parts::of(fa);
            let ops = Operands { a: &a.body, b: &b };
            let [_, acc] = pair_accuracy(ops, [(fa, &pa), (gb, &pb)], budget, &stop).unwrap();
            acc
        };
        assert_eq!(reach(0.1, &mut budget), None);
        let at_edge = reach(0.8, &mut budget).unwrap();
        assert!(at_edge.length().mm() >= 1e-3, "{at_edge:?}");
    }

    /// Research 98 (PF2329 S3, `face_accuracy_for_edge`): the other side's edge reads a
    /// face's edge record only where it comes near that edge. A's top edge on y = 0.1 reads
    /// B's top at its pcurve bounds; A's top edge on y = 1.0 reads B's edge's 1e-3.
    #[test]
    fn an_edge_reads_a_face_edge_record_only_near_that_edge() {
        let doc = Document::default();
        let (b, top) = recorded_b(doc);
        let pb = Parts::of(b.face(top).unwrap());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let read = |y0: f64, y: f64, budget: &mut Budget| {
            let a = at(0.4, y0, 0.8, 0.2, doc);
            let e = top_edge(&a.body, a.faces.top, y);
            let ops = Operands { a: &a.body, b: &b };
            face_accuracy_for_edge(ops, &pb, Side::B, e, budget, &stop).unwrap()
        };
        assert_eq!(read(0.1, 0.1, &mut budget), None);
        let at_edge = read(0.8, 1.0, &mut budget).unwrap();
        assert!(at_edge.length().mm() >= 1e-3, "{at_edge:?}");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod pole_tests {
    use scx_brep::{Brep, Document, Face};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;
    use scx_testkit::bodies::made::{block, sphere, torus};

    use super::pole_apart;
    use crate::geom::{Operands, Side};

    fn ball(c: Point3, doc: Document) -> Brep {
        let at = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        sphere(&at, Length::from_mm(5.0), &doc).unwrap().body
    }

    /// Whether A's north pole (at (0, 0, 10)) is read apart from B's one face.
    fn north_pole_apart(b: Point3) -> bool {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
        let (a, b) = (ball(Point3::new(0.0, 0.0, 5.0), doc), ball(b, doc));
        let ops = Operands { a: &a, b: &b };
        let pole = a
            .vertices()
            .find(|v| v.point().distance(Point3::new(0.0, 0.0, 10.0)) < 1e-9)
            .expect("north pole")
            .id();
        let face = b.faces().next().expect("one face");
        let reach = ops.coincidence(None, None);
        pole_apart(
            ops,
            Side::A,
            pole,
            face,
            None,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The vertex where a ring's seam round the axis, cut in two, meets a slanted plane exactly is
    /// on that plane, though the seam is told to cross it there and a long way off (PF8672, review
    /// 1282A): as either end of the parts, and with the ring as either operand.
    #[test]
    fn a_split_seam_s_vertex_on_a_plane_is_not_apart_from_it() {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
        let home = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let ring = torus(&home, mm(8.0), mm(3.0), &doc).unwrap().body;
        let round = |e: &scx_brep::Edge<'_>| match e.shape() {
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => (c.radius().mm() - 11.0).abs() < 1e-9,
            _ => false,
        };
        let round = ring.edges().find(round).unwrap().id();
        let half = scx_num::fmath::acos(10.99 / 11.0);
        // the face on x + z = 10.99, the block past it
        let (n, x) = (Vec3::X + Vec3::Z, Vec3::X - Vec3::Z);
        let corner = Point3::new(5.495, 0.0, 5.495) - x * 10.0 - n.cross(x) * 5.0;
        let at = Frame::new(corner, n, x).unwrap();
        let flat = block(&at, [mm(30.0), mm(30.0), mm(10.0)], &doc).unwrap();
        let flat = flat.body;
        let on_it = |f: &Face<'_>| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                (n.x - n.z).abs() < 1e-9
                    && ((Point3::new(10.99, 0.0, 0.0) - p.frame().origin()).dot(n)).abs() < 1e-9
            }
            _ => false,
        };
        let face = flat.faces().find(on_it).expect("the slanted face");
        for t in [half, core::f64::consts::TAU - half] {
            let mut d = ring.edit();
            let (v, _) = d.split_edge(round, t).unwrap();
            let split = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            for side in [Side::A, Side::B] {
                let ops = match side {
                    Side::A => Operands {
                        a: &split,
                        b: &flat,
                    },
                    Side::B => Operands {
                        a: &flat,
                        b: &split,
                    },
                };
                let apart = pole_apart(
                    ops,
                    side,
                    v,
                    face,
                    None,
                    ops.coincidence(None, None),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert!(!apart.unwrap(), "{t} {side:?}");
            }
        }
    }

    /// PF6281: whether the seam of a ball (radius 5) about y, in the half plane `x = 0`,
    /// `z > 0` or `z < 0`, is read between the walls `x = -1e-5` and `x = 1e-5` of a block
    /// `|y| <= by`, `|z| <= bz` (resolution 1e-5), asked of each wall.
    fn seam_by_walls(by: f64, bz: f64) -> [bool; 2] {
        let d = 1e-5;
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(d)).unwrap());
        let at = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap();
        let a = sphere(&at, Length::from_mm(5.0), &doc).unwrap().body;
        let at = Frame::new(Point3::new(-d, -by, -bz), Vec3::Z, Vec3::X).unwrap();
        let size = [2.0 * d, 2.0 * by, 2.0 * bz].map(Length::from_mm);
        let b = block(&at, size, &doc).unwrap().body;
        let ops = Operands { a: &a, b: &b };
        let seam = a
            .edges()
            .find(|e| matches!(e.shape(), scx_brep::EdgeShape::Curve { .. }))
            .expect("the seam");
        [-d, d].map(|x| {
            let wall = b
                .faces()
                .find(|f| match f.surface() {
                    Surface::Plane(p) => p.frame().z().x.abs() == 1.0 && p.frame().origin().x == x,
                    _ => false,
                })
                .expect("a wall");
            super::seam_between(
                ops,
                Side::A,
                seam,
                wall,
                ops.coincidence(None, None),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        })
    }

    /// The seam is on neither wall only where both hold it all along: not where a wall ends
    /// across it, whichever way, or inside the ball.
    #[test]
    fn a_seam_is_between_walls_only_where_neither_ends_by_it() {
        assert_eq!(seam_by_walls(10.0, 10.0), [true, true]);
        for (by, bz) in [(4.0, 10.0), (10.0, 4.0), (2.5, 2.5)] {
            assert_eq!(seam_by_walls(by, bz), [false, false], "{by} x {bz}");
        }
    }

    /// PF6219: A's north pole against two walls of B, the block at `corner` of `size`, each
    /// the plane where coordinate `axis` (0 x, 1 y) is `at` (resolution 1e-5): whether it is
    /// read apart from each.
    fn north_pole_by_walls(corner: Point3, size: [f64; 3], walls: [(usize, f64); 2]) -> [bool; 2] {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
        let a = ball(Point3::new(0.0, 0.0, 5.0), doc);
        let at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
        let b = block(&at, size.map(Length::from_mm), &doc).unwrap().body;
        let ops = Operands { a: &a, b: &b };
        let pole = a
            .vertices()
            .find(|v| v.point().distance(Point3::new(0.0, 0.0, 10.0)) < 1e-9)
            .expect("north pole")
            .id();
        let reach = ops.coincidence(None, None);
        walls.map(|(axis, at)| {
            let wall = b
                .faces()
                .find(|f| match f.surface() {
                    Surface::Plane(pl) => {
                        let (o, n) = (pl.frame().origin(), *pl.frame().z());
                        let [oa, na] = [[o.x, o.y, o.z][axis], [n.x, n.y, n.z][axis]];
                        (oa - at).abs() < 1e-12 && na.abs() > 0.5
                    }
                    _ => false,
                })
                .expect("the wall");
            pole_apart(
                ops,
                Side::A,
                pole,
                wall,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        })
    }

    /// PF6219: the strip `|x| < d`, `d` the resolution: the pole stands the reach from each
    /// wall, the walls `2d` apart (beyond the reach): it is between them, on neither.
    #[test]
    fn a_pole_between_two_walls_beyond_the_reach_apart_is_apart_from_both() {
        let d = 1e-5;
        let got = north_pole_by_walls(
            Point3::new(-d, -20.0, -20.0),
            [2.0 * d, 40.0, 40.0],
            [(0, -d), (0, d)],
        );
        assert_eq!(got, [true; 2]);
    }

    /// PF6219: two walls meeting at an edge by the pole (a block's corner `x, y >= -d`): the
    /// pole is within the reach of both, but they close about it (the edge is within the
    /// reach too), so it is between neither pair: not apart.
    #[test]
    fn a_pole_by_two_walls_meeting_at_an_edge_is_not_apart() {
        let d = 1e-5;
        let got = north_pole_by_walls(
            Point3::new(-d, -d, -20.0),
            [40.0, 40.0, 40.0],
            [(0, -d), (1, -d)],
        );
        assert_eq!(got, [false; 2]);
    }

    /// PF6219 review (zzRF): walls one zone each side of both poles of a ball (radius 10 at
    /// the origin), tilted (normal (0.6, 0.8, 0)) and placed from a corner 1e4 away: the
    /// pole's height off them is not known exactly, so no clearance is claimed: refused at
    /// each pole, against either wall.
    #[test]
    fn both_poles_between_tilted_walls_placed_from_far_are_refused() {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let a = sphere(&at, Length::from_mm(10.0), &doc).unwrap().body;
        let z = 1e-5;
        let n = Vec3::new(0.6, 0.8, 0.0);
        let along = Vec3::new(-0.8, 0.6, 0.0);
        let corner = Point3::ORIGIN - n * z - along * 1e4 - Vec3::Z * 20.0;
        let frame = Frame::new(corner, Vec3::Z, n).unwrap();
        let b = block(&frame, [2.0 * z, 2e4, 40.0].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let ops = Operands { a: &a, b: &b };
        let reach = ops.coincidence(None, None);
        let walls: Vec<_> = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(pl) => pl.frame().z().dot(n).abs() > 0.99,
                _ => false,
            })
            .collect();
        assert_eq!(walls.len(), 2);
        for pole in [Point3::new(0.0, 0.0, 10.0), Point3::new(0.0, 0.0, -10.0)] {
            let v = a
                .vertices()
                .find(|v| v.point().distance(pole) < 1e-9)
                .expect("the pole")
                .id();
            for &wall in &walls {
                let got = pole_apart(
                    ops,
                    Side::A,
                    v,
                    wall,
                    None,
                    reach,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert!(
                    matches!(
                        got,
                        Err(crate::BooleanError::Unsupported(
                            crate::BooleanUnsupported::PoleBetweenFaces { vertex, .. }
                        )) if vertex == v
                    ),
                    "{pole:?}: {got:?}"
                );
            }
        }
    }

    /// PF2882: in the band of a shallow crossing (B 4e-3 aside, square to the axes) the pole
    /// stands 1.6e-6 from B, its crossing 2e-3 on: apart.
    #[test]
    fn a_pole_in_a_shallow_crossings_band_is_apart() {
        assert!(north_pole_apart(Point3::new(4e-3, 0.0, 5.0)));
    }

    /// PF2882 review counter-case: B resting on A's pole, 1e-11 into it and 1e-6 aside. To
    /// first order (height 1e-11, normals 2e-7 apart) the crossing is 5e-5 on, beyond the
    /// reach; but both balls bend, and the true section is a circle of radius 7.07e-6 about
    /// a point 5e-7 from the pole, all within the reach. Not apart.
    #[test]
    fn a_pole_a_ball_rests_on_is_not_apart() {
        assert!(!north_pole_apart(Point3::new(1e-6, 0.0, 15.0 - 1e-11)));
    }
}

/// [`lying_through`] on edges whose runs are known by hand (PF4990).
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]
mod lying_tests {
    use std::f64::consts::FRAC_PI_2;
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Contact, CurveSurfaceHit, Cylinder, Plane, Surface, Torus, grown_by};

    use super::{lies_over, lying_through};

    const REACH: f64 = 1e-5;
    const RADIUS: f64 = 10.0;

    fn frame() -> Frame {
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// A point on the side of a cylinder's cell lies over the cell as [`lying_through`] asks it, grown by the
    /// reach: a foot a bit before the side, which the period would turn past the other, is inside the growth.
    #[test]
    fn a_point_on_a_cell_s_side_lies_over_it_at_every_angle() {
        let wall = Surface::Cylinder(
            Cylinder::new(frame(), Length::from_mm(RADIUS), Sense::Forward).unwrap(),
        );
        for deg in 1..=360 {
            let a = f64::from(deg).to_radians();
            let cell = Extent2d::from_bounds(a, 0.0, a + 0.2, 1.0).unwrap();
            let grown = grown_by(&wall, cell, REACH);
            for u in [a, a + 0.2] {
                for v in [0.0, 0.5, 1.0] {
                    let p = wall.point(Point2::new(u, v));
                    let foot = wall
                        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .into_foot();
                    assert!(lies_over(&wall, &grown, foot.at), "{deg} degrees: {u}, {v}");
                }
            }
        }
    }

    /// Two quadratic pieces over `[t[0], t[1]]` and `[t[1], t[2]]`, with their weights.
    fn two_pieces(t: [f64; 3], points: [(Point3, f64); 5]) -> Curve {
        let [a, b, c] = t;
        let knots = KnotVector::new(2, vec![a, a, a, b, b, c, c, c]).unwrap();
        let (p, w) = points
            .into_iter()
            .map(|(p, w)| ([p.x, p.y, p.z], w))
            .unzip();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, p, Some(w)).unwrap()))
    }

    /// The runs `lying_through` answers for one hit at `t`; `None` where the hit is kept.
    fn runs(
        c: &Curve,
        ends: [f64; 2],
        t: f64,
        s: &Surface,
        over: Extent2d,
    ) -> Option<Vec<Extent1d>> {
        let hit = CurveSurfaceHit::Point {
            t,
            uv: Point2::ORIGIN,
            point: c.point(t),
            contact: Contact::Crossing,
        };
        let out = lying_through(
            vec![hit],
            (c, &Extent1d::new(ends[0], ends[1]).unwrap()),
            (s, &over),
            (0.9 * REACH, REACH),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let kept = out
            .iter()
            .any(|h| matches!(h, CurveSurfaceHit::Point { .. }));
        let runs = out.iter().filter_map(|h| match h {
            CurveSurfaceHit::Overlap { t } => Some(*t),
            CurveSurfaceHit::Point { .. } => None,
        });
        (!kept).then(|| runs.collect())
    }

    /// Row PF8448: a closed edge's gap across its start is closed where the wide read holds it,
    /// whichever turn that run is read on, and both its parts are near the face; the last overlap
    /// and the first may be one. Else, and where an overlap reaches the start, all stays.
    #[test]
    fn a_closed_edges_gap_across_its_start_is_closed() {
        use super::{Bridged, close_up, ends_beside_start};
        use crate::BooleanError;

        let run = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let lies = |a: f64, b: f64| CurveSurfaceHit::Overlap { t: run(a, b) };
        let closed = |pieces: &[[f64; 2]], wide: [f64; 2], off: f64| {
            let hits: Vec<_> = pieces.iter().map(|&[a, b]| lies(a, b)).collect();
            if !ends_beside_start(&hits, run(0.0, 6.0)) {
                return None;
            }
            let mut out: Vec<Bridged> = hits.into_iter().map(|h| (h, None)).collect();
            let wide = [lies(wide[0], wide[1])];
            close_up(&mut out, &wide, (run(0.0, 6.0), Some(6.0)), 1.0, |v, _| {
                Ok::<_, BooleanError>((if v == 0.0 { off } else { 0.5 }, v))
            })
            .unwrap();
            let got = out.into_iter().map(|(h, g)| match h {
                CurveSurfaceHit::Overlap { t } => ([t.min(), t.max()], g),
                CurveSurfaceHit::Point { .. } => panic!("{h:?}"),
            });
            Some(got.collect::<Vec<_>>())
        };
        let (one, two) = ([[0.25, 5.75]], [[0.25, 1.0], [4.0, 5.75]]);
        assert_eq!(
            closed(&one, [0.0, 6.0], 0.25).unwrap(),
            [([0.0, 6.0], Some((0.5, 6.0)))]
        );
        let parts = [
            ([0.0, 1.0], Some((0.25, 0.0))),
            ([4.0, 6.0], Some((0.5, 6.0))),
        ];
        for wide in [[0.0, 6.0], [4.0, 7.0], [-2.0, 1.0]] {
            assert_eq!(closed(&two, wide, 0.25).unwrap(), parts, "{wide:?}");
        }
        // the wide read ends short of the start, or one part stands off the face
        let as_read = [([0.25, 1.0], None), ([4.0, 5.75], None)];
        assert_eq!(closed(&two, [4.0, 6.125], 0.25).unwrap(), as_read);
        assert_eq!(closed(&two, [0.0, 6.0], 1.0).unwrap(), as_read);
        // an overlap that reaches the start, or goes on over it, leaves no gap there
        assert_eq!(closed(&[[0.0, 5.0]], [0.0, 6.0], 0.25), None);
        assert_eq!(closed(&[[5.0, 6.5]], [0.0, 6.0], 0.25), None);
        assert_eq!(closed(&[], [0.0, 6.0], 0.25), None);
    }

    /// t2 1313N on PF8448: a run read a turn on, or a turn back, holds the part there only where it
    /// reaches the part's own end, not the double that end rounds to. From `2^30` a turn on, the run
    /// that stops at that double is `6.4e-8` short, `6.4e-6` mm at a radius of 100; one double
    /// further it holds the part.
    #[test]
    fn a_run_a_turn_on_that_stops_short_by_rounding_closes_no_gap() {
        use super::{Bridged, close_up, ends_beside_start};
        use crate::BooleanError;
        use core::f64::consts::TAU;

        let run = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let lies = |t: Extent1d| CurveSurfaceHit::Overlap { t };
        let a = f64::from(1_u32 << 30);
        let b = a + TAU;
        // each span of the case, and of its reflection
        for back in [false, true] {
            let at = |x: f64, y: f64| if back { run(-y, -x) } else { run(x, y) };
            let (edge, piece) = (at(a, b), at(a + 0.25, b - 0.25));
            let closed = |end: f64| {
                assert!(ends_beside_start(&[lies(piece)], edge));
                let mut out: Vec<Bridged> = vec![(lies(piece), None)];
                let wide = [lies(at(b - 0.25, end))];
                close_up(&mut out, &wide, (edge, Some(TAU)), 1e-5, |v, _| {
                    Ok::<_, BooleanError>((0.0, v))
                })
                .unwrap();
                out[0].0 == lies(edge)
            };
            assert!(!closed(b + 0.25), "back {back}");
            assert!(closed((b + 0.25).next_up()), "back {back}");
        }
    }

    /// An edge along the plane `z = 0` up to `t0`, then rising as `rise s^2` over the next
    /// unit of its parameter, all of it over the face. With `t0 = 2^30` the first step to the
    /// right is lost to rounding: that is no end of the run (the review's control), and the
    /// answer is the same as with `t0 = 0`.
    #[test]
    fn a_step_lost_to_rounding_ends_no_run() {
        let plane = Surface::Plane(Plane::new(frame()));
        let over = Extent2d::from_bounds(-100.0, -100.0, 100.0, 100.0).unwrap();
        for t0 in [0.0, f64::from(1_u32 << 30)] {
            let ends = [t0 - 32.0, t0 + 1.0];
            let edge = |rise: f64| {
                let p = |x: f64, z: f64| (Point3::new(x, 0.0, z), 1.0);
                two_pieces(
                    [ends[0], t0, ends[1]],
                    [
                        p(-32.0, 0.0),
                        p(-16.0, 0.0),
                        p(0.0, 0.0),
                        p(0.5, 0.0),
                        p(1.0, rise),
                    ],
                )
            };
            assert_eq!(runs(&edge(1.0), ends, t0, &plane, over), None, "from {t0}");
            let whole = runs(&edge(0.0), ends, t0, &plane, over).unwrap();
            assert_eq!(
                whole,
                [Extent1d::new(ends[0], ends[1]).unwrap()],
                "from {t0}"
            );
        }
    }

    /// An edge along a cylinder's circle through the start of the cylinder's own chart, over a
    /// face whose box runs across it: the chart's cut ends no run. The edge that lies there
    /// throughout is one overlap from end to end; the one that leaves along the circle's
    /// tangent past the cut, still over the face, keeps its hit. The same with the box one
    /// turn on.
    #[test]
    fn a_charts_cut_ends_no_run() {
        let cylinder = Surface::Cylinder(
            Cylinder::new(frame(), Length::from_mm(RADIUS), Sense::Forward).unwrap(),
        );
        let turn = cylinder.domain().u.period().unwrap();
        let at = |r: f64, a: f64| {
            Point3::new(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a), 1.0)
        };
        // An arc of the circle over `[a, b]`: its middle control point on the tangents' corner.
        let (a, b, c) = (-0.4, 0.2, 0.6);
        let arc = |a: f64, b: f64| {
            let w = scx_num::fmath::cos(0.5 * (b - a));
            (at(RADIUS / w, 0.5 * (a + b)), w)
        };
        let (on, first) = (|x: f64| (at(RADIUS, x), 1.0), arc(a, b));
        let lies = two_pieces([0.0, 0.5, 1.0], [on(a), first, on(b), arc(b, c), on(c)]);
        let along = |s: f64| {
            let (p, q) = (at(RADIUS, b), at(1.0, b + FRAC_PI_2));
            (p + (q - Point3::new(0.0, 0.0, 1.0)) * s, 1.0)
        };
        let leaves = two_pieces(
            [0.0, 0.5, 1.0],
            [on(a), first, on(b), along(1.0), along(2.0)],
        );
        for from in [-0.25 * turn, 0.75 * turn] {
            let over = Extent2d::from_bounds(from, 0.0, from + 0.5 * turn, 2.0).unwrap();
            let ends = [0.0, 1.0];
            let whole = runs(&lies, ends, 0.1, &cylinder, over).unwrap();
            assert_eq!(whole, [Extent1d::new(0.0, 1.0).unwrap()], "from {from}");
            assert_eq!(
                runs(&leaves, ends, 0.1, &cylinder, over),
                None,
                "from {from}"
            );
        }
    }

    /// An edge along a Villarceau circle of a torus, through the place where the cuts of both of
    /// the torus' parameters cross, over a face whose box runs across the two: neither cut ends
    /// the run, whichever turn each side of the box is given in. The edge that leaves along the
    /// circle's tangent past the cuts keeps its hit.
    #[test]
    fn the_cuts_of_both_of_a_toruss_parameters_end_no_run() {
        let origin = Point3::new(7.0, -3.0, 11.0);
        let (up, out) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let minor = 3.0;
        let torus = Surface::Torus(
            Torus::new(
                Frame::new(origin, up, out).unwrap(),
                Length::from_mm(RADIUS),
                Length::from_mm(minor),
                Sense::Forward,
            )
            .unwrap(),
        );
        let d = torus.domain();
        let turns = [d.u.period().unwrap(), d.v.period().unwrap()];
        // The circle of the major radius about the point `minor` out from the centre, in the
        // plane through `out` whose slope has the sine `minor / RADIUS`. At the angle 0 it is on
        // the outer equator, on the ray `out`: the start of both parameters.
        let tilt = minor / RADIUS;
        let across = Vec3::new(0.0, (1.0 - tilt * tilt).sqrt(), tilt);
        let way = |a: f64| out * scx_num::fmath::cos(a) + across * scx_num::fmath::sin(a);
        let at = |r: f64, a: f64| origin + out * minor + way(a) * r;
        let (a, b, c) = (-0.4, 0.2, 0.6);
        let arc = |a: f64, b: f64| {
            let w = scx_num::fmath::cos(0.5 * (b - a));
            (at(RADIUS / w, 0.5 * (a + b)), w)
        };
        let on = |x: f64| (at(RADIUS, x), 1.0);
        let first = arc(a, b);
        let lies = two_pieces([0.0, 0.5, 1.0], [on(a), first, on(b), arc(b, c), on(c)]);
        let along = |s: f64| (at(RADIUS, b) + way(b + FRAC_PI_2) * s, 1.0);
        let leaves = two_pieces(
            [0.0, 0.5, 1.0],
            [on(a), first, on(b), along(1.0), along(2.0)],
        );
        for u in [-0.25, 0.75] {
            for v in [-0.25, 0.75] {
                let [u0, v0] = [u * turns[0], v * turns[1]];
                let over = Extent2d::from_bounds(u0, v0, u0 + 0.5 * turns[0], v0 + 0.5 * turns[1])
                    .unwrap();
                let ends = [0.0, 1.0];
                let whole = runs(&lies, ends, 0.1, &torus, over).unwrap();
                assert_eq!(whole, [Extent1d::new(0.0, 1.0).unwrap()], "from {u}, {v}");
                let kept = runs(&leaves, ends, 0.1, &torus, over);
                assert_eq!(kept, None, "from {u}, {v}");
            }
        }
    }

    /// A straight edge in a plane that runs off the face's side at its parameter 0, where
    /// floats do not run out by halving. At 10 mm to the unit the halvings place the exit to
    /// rounding, and the run up to it is one overlap. At 1e5 mm to the unit they leave the exit
    /// between two points 1e-11 apart: it is not found, and the hit stays.
    #[test]
    fn an_exit_not_found_to_rounding_keeps_the_hit() {
        let plane = Surface::Plane(Plane::new(frame()));
        let over = Extent2d::from_bounds(-1e6, -1.0, 1.0, 1.0).unwrap();
        let side = grown_by(&plane, over, REACH).x_max();
        let edge = |speed: f64| {
            let p = |x: f64| (Point3::new(side + speed * x, 0.0, 0.0), 1.0);
            two_pieces([-1.0, 0.0, 1.0], [p(-1.0), p(-0.5), p(0.0), p(0.5), p(1.0)])
        };
        let found = runs(&edge(10.0), [-1.0, 1.0], -0.5, &plane, over).unwrap();
        let [run] = found[..] else {
            panic!("{found:?}");
        };
        assert!(
            run.min() == -1.0 && run.max().abs() < 1e-12,
            "the run {run:?}"
        );
        assert_eq!(runs(&edge(1e5), [-1.0, 1.0], -0.5, &plane, over), None);
    }
}

#[cfg(test)]
mod on_rails_tests {
    use super::*;
    use scx_brep::Document;
    use scx_testkit::bodies::made::{self, BlockFaces};

    fn block(lo: [f64; 3], size: [f64; 3]) -> (Brep, BlockFaces) {
        let frame = scx_num::frame::Frame::new(
            Point3::new(lo[0], lo[1], lo[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| unreachable!("a frame"));
        let made = made::block(&frame, size.map(Length::from_mm), &Document::default())
            .unwrap_or_else(|e| unreachable!("{e:?}"));
        (made.body, made.faces)
    }

    /// The edge of `b` whose middle is at `at`.
    fn edge(b: &Brep, at: [f64; 3]) -> EdgeId {
        let at = Point3::new(at[0], at[1], at[2]);
        b.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    curve.point(interval.mid()).distance(at) < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap_or_else(|| unreachable!("no edge at {at:?}"))
            .id()
    }

    /// The edge `e` of the plate against `own`, a face of the block on it, `rails` of its edges
    /// stated on the plate's top.
    fn railed(
        plate: &(Brep, BlockFaces),
        on: &Brep,
        e: EdgeId,
        own: FaceId,
        rails: &[EdgeId],
    ) -> OnRails {
        let rails: Vec<Rail> = rails
            .iter()
            .map(|&edge| Rail {
                side: Side::B,
                edge,
                own,
                support: plate.1.top,
                view: Vec3::new(0.0, 0.0, 1.0),
            })
            .collect();
        let ops = Operands { a: &plate.0, b: on };
        let mut budget = Budget::unlimited();
        on_rails(ops, Side::A, e, &rails, &mut budget, &Stop::new())
            .unwrap_or_else(|x| unreachable!("{x:?}"))
    }

    /// An edge of the support that runs along a rail from the rail's own end, either end, is no
    /// crossing to leave to that end's vertex: the overlap is the ordinary query's.
    #[test]
    fn an_edge_along_a_rail_from_its_end_is_not_lost() {
        let plate = block([0.0; 3], [10.0; 3]);
        let e = edge(&plate.0, [5.0, 0.0, 10.0]);
        // from the shared end x = 0, from x = 10, over the middle, and past both ends
        for (lo, len) in [(0.0, 4.0), (6.0, 4.0), (3.0, 4.0), (-1.0, 12.0)] {
            let (on, faces) = block([lo, 0.0, 10.0], [len, 6.0, 4.0]);
            let rail = edge(&on, [lo + 0.5 * len, 0.0, 10.0]);
            assert!(
                matches!(
                    railed(&plate, &on, e, faces.bottom, &[rail]),
                    OnRails::Ordinary
                ),
                "from {lo}, {len} long"
            );
        }
    }

    /// Two rails cross the plate's edge between their ends: two crossings, each once.
    #[test]
    fn an_edge_across_two_rails_meets_both() {
        let plate = block([0.0; 3], [10.0; 3]);
        let e = edge(&plate.0, [5.0, 0.0, 10.0]);
        let (on, faces) = block([2.0, -3.0, 10.0], [4.0, 6.0, 4.0]);
        let both = [2.0, 6.0].map(|x| edge(&on, [x, 0.0, 10.0]));
        let OnRails::At(met) = railed(&plate, &on, e, faces.bottom, &both) else {
            unreachable!("the crossings are proved")
        };
        let mut x: Vec<f64> = met.iter().map(|c| c.members[0].point.x).collect();
        x.sort_by(f64::total_cmp);
        assert!(
            matches!(x[..], [a, b] if (a - 2.0).abs() < 1e-9 && (b - 6.0).abs() < 1e-9),
            "{x:?}"
        );
    }

    /// The `x` of each contact of an edge and a face, and the spans.
    type Met = Result<(Vec<f64>, Vec<Span>), BooleanError>;

    /// Where the plate's top edge `e` meets the wall `own` of `boss`, which stands on the plate on
    /// its foot, the wall's stated rail, through [`ef`], the plate first and then second: the `x`
    /// of each contact, and the spans.
    fn on_its_foot(
        plate: &(Brep, BlockFaces),
        e: EdgeId,
        (boss, foot, own): (&Brep, EdgeId, FaceId),
        budget: u64,
    ) -> [Met; 2] {
        [Side::A, Side::B].map(|side| {
            let (a, b) = match side {
                Side::A => (&plate.0, boss),
                Side::B => (boss, &plate.0),
            };
            let ops = Operands { a, b };
            let rails = Rails::stated(vec![Rail {
                side: side.other(),
                edge: foot,
                own,
                support: plate.1.top,
                view: Vec3::new(0.0, 0.0, 1.0),
            }]);
            let touched = Touched::of_side(ops, side.other(), &[own]);
            let (found, spans, _) = ef(
                ops,
                &touched,
                (&Given::NONE, &rails),
                &mut Readings::default(),
                &mut Sampling::new(Proofs::Prove),
                side,
                e,
                own,
                &mut Budget::new(budget),
                &Stop::new(),
            )?;
            let mut x: Vec<f64> = found
                .iter()
                .map(|c| match side {
                    Side::A => c.members[0].point.x,
                    Side::B => c.members[1].point.x,
                })
                .collect();
            x.sort_by(f64::total_cmp);
            Ok((x, spans))
        })
    }

    /// [`on_its_foot`] for the plate's edge `y = h` and a cylinder of radius 1.
    fn on_a_foot(h: f64) -> [Result<Vec<f64>, BooleanError>; 2] {
        let plate = block([-2.0, h - 4.0, 0.0], [4.0, 4.0, 10.0]);
        let e = edge(&plate.0, [0.0, h, 10.0]);
        let frame = scx_num::frame::Frame::new(
            Point3::new(0.0, 0.0, 10.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| unreachable!("a frame"));
        let mm = Length::from_mm;
        let boss = made::cylinder(&frame, mm(1.0), mm(3.0), &Document::default())
            .unwrap_or_else(|x| unreachable!("{x:?}"));
        let foot = boss
            .body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => c.point(0.0).z < 11.0,
                _ => false,
            })
            .unwrap_or_else(|| unreachable!("a foot"))
            .id();
        on_its_foot(&plate, e, (&boss.body, foot, boss.faces.wall), 20_000).map(|met| {
            let (x, spans) = met?;
            assert!(spans.is_empty(), "{spans:?}");
            Ok(x)
        })
    }

    /// [`on_its_foot`] for the plate's edge `y = 0` from `from` to `to` and a block whose front
    /// wall stands on a spline.
    fn on_a_spline([from, to]: [f64; 2], spline: (usize, &[f64]), net: &[[f64; 2]]) -> [Met; 2] {
        let plate = block([from, -4.0, 0.0], [to - from, 4.0, 10.0]);
        let e = edge(&plate.0, [0.5 * (from + to), 0.0, 10.0]);
        let doc = Document::default();
        let made = scx_testkit::bodies::spline_block(spline, net, 5.0, [10.0, 13.0], &doc)
            .unwrap_or_else(|x| unreachable!("{x:?}"));
        let boss = made
            .draft
            .finish(&doc)
            .unwrap_or_else(|x| unreachable!("{:?}", x.cause))
            .0;
        on_its_foot(&plate, e, (&boss, made.foot, made.wall), 1 << 26)
    }

    /// The knots and control points of cubic Bezier pieces one after another, piece `i` over
    /// `[i, i + 1]` in `x`, from the `y` of its control points.
    fn cubics(pieces: &[[f64; 4]]) -> (Vec<f64>, Vec<[f64; 2]>) {
        let (mut knots, mut net, mut at) = (vec![0.0; 4], Vec::new(), 0.0);
        for (i, y) in pieces.iter().enumerate() {
            for (k, y) in [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].into_iter().zip(y) {
                if i == 0 || k > 0.0 {
                    net.push([at + k, *y]);
                }
            }
            at += 1.0;
            knots.extend([at; 3]);
        }
        knots.push(at);
        (knots, net)
    }

    /// A wall whose foot runs along the edge for a piece and crosses it two pieces on: the
    /// overlap does not lose the crossing (t2's review of PF7469).
    #[test]
    fn a_crossing_after_an_overlap_with_a_rail_is_met() {
        let (knots, net) = cubics(&[[0.0; 4], [0.0, 0.0, 0.1, 0.1], [0.1, 0.1, -0.1, -0.1]]);
        for met in on_a_spline([-1.0, 4.0], (3, &knots), &net) {
            let (x, spans) = met.unwrap_or_else(|x| unreachable!("{x:?}"));
            assert_eq!(
                x.iter().filter(|x| (**x - 2.5).abs() < 1e-6).count(),
                1,
                "{x:?} {spans:?}"
            );
            assert!(
                x.iter().all(|x| *x < 1.1 || (x - 2.5).abs() < 1e-6),
                "{x:?}"
            );
            assert!(!spans.is_empty());
        }
    }

    /// A foot that weaves about the edge within `1.4e-9` mm, more often than the search has
    /// halvings: the answer holds the whole of it, or it is refused at the edge; never silently
    /// nothing.
    #[test]
    fn a_rail_woven_about_an_edge_is_covered_or_refused() {
        const N: u32 = 2050;
        let c = 1.0 / f64::from(1_u32 << 26) / 32.0;
        let pieces: Vec<[f64; 4]> = (0..N)
            .map(|i| {
                let c = if i % 2 == 0 { c } else { -c };
                [-3.0, 13.0 / 3.0, -13.0 / 3.0, 3.0].map(|y| c * y)
            })
            .collect();
        let (knots, net) = cubics(&pieces);
        for met in on_a_spline([-1.0, f64::from(N) + 1.0], (3, &knots), &net) {
            match met {
                Ok((x, spans)) => {
                    let on = |at: f64| {
                        let t = (at + 1.0) / f64::from(N + 2);
                        spans.iter().any(|s| s.t.contains_value(t, 1e-9))
                            || x.iter().any(|x| (x - at).abs() < 1e-3)
                    };
                    for i in 0..N {
                        for s in [0.25, 0.5, 0.75] {
                            let at = f64::from(i) + s;
                            assert!(on(at), "the crossing at {at} is lost");
                        }
                    }
                }
                Err(x) => assert!(
                    matches!(
                        x,
                        BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                            at: Entity::Edge(_),
                            site: NurbsSite::EdgeSurface,
                            ..
                        })
                    ),
                    "{x:?}"
                ),
            }
        }
    }

    /// A foot that crosses the edge once, at 0.2, its `x` running so unevenly that Newton's steps
    /// for the inverse there leap from end to end: met where it is.
    #[test]
    fn a_crossing_of_an_uneven_rail_is_met_where_it_is() {
        let net: Vec<[f64; 2]> = (0..=6)
            .map(|i| {
                let x = f64::from(i) / 600.0 + if i >= 2 { 1.0 } else { 0.0 };
                [x, 1e-3 * (x - 0.2)]
            })
            .collect();
        let knots = [[0.0; 7], [1.0; 7]].concat();
        for met in on_a_spline([-0.1, 1.1], (6, &knots), &net) {
            let (x, spans) = met.unwrap_or_else(|x| unreachable!("{x:?}"));
            assert!(
                matches!(x[..], [x] if (x - 0.2).abs() < 1e-9) && spans.is_empty(),
                "{x:?} {spans:?}"
            );
        }
    }

    /// Two rails, one along the edge and one across it: the run does not lose the crossing,
    /// whichever rail is read first.
    #[test]
    fn a_run_along_one_rail_keeps_the_crossing_of_another() {
        use scx_testkit::bodies::made::{Region, Segment, Span as Heights, extrude};
        let plate = block([0.0; 3], [10.0; 3]);
        let e = edge(&plate.0, [5.0, 0.0, 10.0]);
        let doc = Document::default();
        let at = [
            [2.0, -3.0],
            [6.0, -3.0],
            [6.0, 0.0],
            [9.0, 0.0],
            [9.0, 3.0],
            [2.0, 3.0],
        ]
        .map(|[x, y]| Point2::new(x, y));
        let sides = (at.iter().zip(at.iter().cycle().skip(1)))
            .map(|(p, q)| Segment::line(*p, *q))
            .collect();
        let region =
            Region::new(sides, vec![], doc.resolution()).unwrap_or_else(|x| unreachable!("{x:?}"));
        let heights = Heights::new(Length::from_mm(10.0), Length::from_mm(13.0));
        let on = extrude(&region, &scx_num::frame::Frame::WORLD, heights, &doc)
            .unwrap_or_else(|x| unreachable!("{x:?}"));
        // the crossed one recorded twice as loose as the reach
        let mut body = on.body.edit();
        body.edge_mut(edge(&on.body, [2.0, 0.0, 10.0]))
            .unwrap_or_else(|| unreachable!("an edge"))
            .accuracy = Some(std::sync::Arc::new(scx_num::cert::Recorded {
            acc: Accuracy::new(Length::from_mm(2e-5)).unwrap_or_else(|| unreachable!()),
            basis: scx_num::cert::Basis::Measured,
        }));
        let body = body
            .finish(&doc)
            .unwrap_or_else(|x| unreachable!("{:?}", x.cause))
            .0;
        let along = edge(&body, [7.5, 0.0, 10.0]);
        let across = edge(&body, [2.0, 0.0, 10.0]);
        for rails in [[along, across], [across, along]] {
            let OnRails::Open(got) = railed(&plate, &body, e, on.faces.start, &rails) else {
                unreachable!("a run and a crossing")
            };
            assert!(
                matches!(got.met[..], [m] if (m.contact.members[0].point.x - 2.0).abs() < 1e-9),
                "{:?}",
                got.met
            );
            assert!(matches!(
                got.runs[..],
                [Run { sure: Some(t), shared: true, .. }]
                    if (0.0..1e-6).contains(&(t.min() - 0.6 + 1e-12))
                        && (0.0..1e-6).contains(&(0.9 + 1e-12 - t.max()))
            ));
            // each its own rail's reach, in either order
            assert!(got.met[0].contact.reach >= 2e-5 && got.runs[0].reach < 1.5e-5);
            assert!(got.open.is_empty() && !got.unread);
        }
    }

    /// Two crossings of a rail 1.02e-5 mm apart, farther than the reach, are two contacts, each
    /// proved, whichever operand the edge is of (PF7469).
    #[test]
    fn two_crossings_just_past_the_reach_are_both_met() {
        let x = 5.1e-6;
        for met in on_a_foot(1.0 - 0.5 * x * x) {
            // the height's rounding moves each by `ulp / x`
            assert!(
                matches!(met.as_deref(), Ok([a, b]) if (a + x).abs() < 1e-10 && (b - x).abs() < 1e-10),
                "{met:?}"
            );
        }
    }

    /// An edge that only touches a rail is answered within a small budget: at most the one
    /// contact, at the touch (PF7469: the search for a crossing there did not end).
    #[test]
    fn an_edge_touching_a_rail_ends_its_search() {
        for met in on_a_foot(1.0) {
            assert!(
                matches!(met.as_deref(), Ok([] | [_]))
                    && met.iter().flatten().all(|x| x.abs() < 1e-5),
                "{met:?}"
            );
        }
    }

    /// Where the rails leave a place open, a reading on the face stands only if it is in that
    /// place, at a proved crossing, or at an end of the edge; one of its own is refused.
    #[test]
    fn a_reading_the_rails_do_not_allow_does_not_agree() {
        let plate = block([0.0; 3], [10.0; 3]);
        let e = edge(&plate.0, [5.0, 0.0, 10.0]);
        let ops = Operands {
            a: &plate.0,
            b: &plate.0,
        };
        let hit = |x: f64| {
            let m = Member {
                on: On::Edge {
                    edge: e,
                    t: 0.1 * x,
                },
                point: Point3::new(x, 0.0, 10.0),
            };
            Contact::of(Side::A, m, m, 1e-5, false)
        };
        let ok = |found: &[Contact], met: &[Contact], open: &[Place]| {
            let rails = Railed {
                met: met.iter().map(placed).collect(),
                open: open.to_vec(),
                ..Railed::default()
            };
            agrees(ops, Side::A, e, found, &[], &rails)
        };
        let place = |crossed| Place {
            at: Point3::new(4.0, 0.0, 10.0),
            over: Extent1d::new(0.4 - 1e-6, 0.4 + 1e-6).unwrap_or_else(|| unreachable!()),
            wide: 1e-5,
            reach: 1e-5,
            crossed,
        };
        let open = [place(false)];
        assert!(ok(&[hit(4.0)], &[], &open));
        assert!(ok(&[], &[], &open));
        assert!(ok(&[hit(0.0), hit(4.0), hit(7.0)], &[hit(7.0)], &open));
        assert!(!ok(&[hit(4.0024)], &[], &open), "off the open place");
        assert!(!ok(&[hit(4.0)], &[hit(7.0)], &open), "a proved one missing");
        assert!(ok(&[hit(4.0)], &[], &[place(true)]));
        assert!(!ok(&[], &[], &[place(true)]), "a crossing not placed");
        // two crossings 1.6 reaches apart have a contact each; 0.8 apart one serves both
        let met = [hit(7.0 - 8e-6), hit(7.0 + 8e-6)];
        assert!(!ok(&[hit(7.0)], &met, &[]), "one contact for two places");
        assert!(ok(&[hit(7.0), hit(7.0 + 9e-6)], &met, &[]));
        assert!(ok(&[hit(7.0)], &[hit(7.0 - 4e-6), hit(7.0 + 4e-6)], &[]));
        // a rail elsewhere with twice the reach lends them none of it, met or left open there
        let wide = |x: f64| Contact {
            reach: 2e-5,
            ..hit(x)
        };
        let far = Place {
            reach: 2e-5,
            ..place(false)
        };
        let [one, two] = met;
        for met in [[one, two, wide(2.0)], [wide(2.0), one, two]] {
            assert!(!ok(&[hit(2.0), hit(7.0)], &met, &[far]), "a reach borrowed");
            assert!(ok(&[hit(2.0), one, two], &met, &[far]));
        }
        // nor does a crossing of that rail beside one of this: both rails have to allow it
        for met in [[wide(7.0 - 8e-6), two], [two, wide(7.0 - 8e-6)]] {
            assert!(!ok(&[hit(7.0)], &met, &[]), "one rail's reach for both");
        }
        assert!(ok(&[hit(7.0)], &[wide(7.0 - 8e-6), wide(7.0 + 8e-6)], &[]));
        // the wide one reaches both contacts, the narrow one the first alone
        let met = [wide(7.0), hit(7.0 + 1.2e-5)];
        assert!(ok(&[hit(7.0 + 4e-6), hit(7.0 - 1.5e-5)], &met, &[]));
        // two placed 9.8e-6 apart, each known to 3e-7 either way, may be 1.04e-5 apart: a contact
        // each. Known to 5e-8 they are within the reach wherever they are, and one serves both
        let pair = |known: f64| {
            [-4.9e-6, 4.9e-6].map(|off| {
                let x = 7.0 + off;
                Crossed {
                    contact: hit(x),
                    over: Extent1d::new(0.1 * (x - known), 0.1 * (x + known))
                        .unwrap_or_else(|| unreachable!()),
                }
            })
        };
        let served = |found: &[Contact], known: f64| {
            let [low, high] = pair(known);
            let [first, second] = [[low, high], [high, low]].map(|met| {
                let rails = Railed {
                    met: met.to_vec(),
                    open: vec![place(false)],
                    ..Railed::default()
                };
                agrees(ops, Side::A, e, found, &[], &rails)
            });
            assert_eq!(first, second, "{known}");
            first
        };
        assert!(!served(&[hit(7.0)], 3e-7), "one contact for two places");
        assert!(served(&[hit(7.0 - 5.1e-6), hit(7.0 + 5.1e-6)], 3e-7));
        assert!(served(&[hit(7.0)], 5e-8));
        // how far it may lie from where it is placed gives it no contact farther than the reach
        // from there, though one that an open place beside it accounts for
        let far = 7.0 + 1.51e-5;
        let beside = Place {
            at: Point3::new(far, 0.0, 10.0),
            ..place(false)
        };
        for met in [pair(3e-7), pair(3e-7).map(|m| placed(&m.contact))] {
            let alone = Railed {
                met: vec![met[1]],
                open: vec![beside],
                ..Railed::default()
            };
            assert!(
                !agrees(ops, Side::A, e, &[hit(far)], &[], &alone),
                "off its crossing"
            );
            assert!(agrees(ops, Side::A, e, &[met[1].contact], &[], &alone));
        }
    }

    /// A crossing known to a point of the edge of side `A`.
    fn placed(contact: &Contact) -> Crossed {
        let On::Edge { t, .. } = contact.members[0].on else {
            unreachable!()
        };
        Crossed {
            contact: *contact,
            over: Extent1d::new(t, t).unwrap_or_else(|| unreachable!()),
        }
    }

    /// Where an edge runs along a rail its other crossings are still asked for, and a run only
    /// near the rail stands only where the face says the edge lies on it.
    #[test]
    fn a_run_along_a_rail_answers_for_itself_alone() {
        let plate = block([0.0; 3], [10.0; 3]);
        let e = edge(&plate.0, [5.0, 0.0, 10.0]);
        let ops = Operands {
            a: &plate.0,
            b: &plate.0,
        };
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap_or_else(|| unreachable!());
        let hit = |x: f64| {
            let m = Member {
                on: On::Edge {
                    edge: e,
                    t: 0.1 * x,
                },
                point: Point3::new(x, 0.0, 10.0),
            };
            Contact::of(Side::A, m, m, 1e-5, false)
        };
        let span = |a: f64, b: f64| Span {
            side: Side::A,
            edge: e,
            face: plate.1.top,
            t: ext(a, b),
            ranged: false,
            read: 1e-5,
            stub: 1e-5,
            bridged: None,
        };
        let ok = |found: &[Contact], spans: &[Span], met: &[Contact], shared: bool| {
            let rails = Railed {
                met: met.iter().map(placed).collect(),
                runs: vec![Run {
                    sure: Some(ext(0.2, 0.5)),
                    over: ext(0.2, 0.5),
                    reach: 1e-5,
                    shared,
                }],
                ..Railed::default()
            };
            agrees(ops, Side::A, e, found, spans, &rails)
        };
        assert!(ok(&[], &[], &[], true));
        assert!(!ok(&[], &[], &[], false), "near alone is not on");
        assert!(ok(&[], &[span(0.1999, 0.5)], &[], false));
        assert!(ok(&[], &[span(0.2, 0.3), span(0.3, 0.5)], &[], false));
        assert!(
            !ok(&[], &[span(0.2, 0.3), span(0.31, 0.5)], &[], false),
            "a gap between the spans"
        );
        for shared in [true, false] {
            let on = [span(0.2, 0.5)];
            assert!(!ok(&[], &on, &[hit(7.0)], shared), "a crossing lost");
            assert!(ok(&[hit(7.0)], &on, &[hit(7.0)], shared));
            assert!(ok(&[hit(2.0)], &on, &[hit(3.0)], shared), "on the run");
            assert!(!ok(&[hit(8.0)], &on, &[], shared), "off the rails");
            assert!(
                !ok(&[], &[span(0.2, 0.5), span(0.7, 0.8)], &[], shared),
                "a span off the rails"
            );
            // a face near the edge past the rail's run does not answer for a crossing there
            for past in [
                vec![span(0.2, 0.8)],
                vec![span(0.2, 0.5), span(0.5, 0.8)],
                vec![span(0.2, 0.6), span(0.6, 0.8)],
            ] {
                assert!(!ok(&[], &past, &[hit(7.0)], shared), "{past:?}");
                assert!(ok(&[hit(7.0)], &past, &[hit(7.0)], shared), "{past:?}");
                // on the run, at its end, and one place with its end for the reach, no farther
                for (x, held) in [
                    (3.0, true),
                    (5.0, true),
                    (5.0 + 8e-6, true),
                    (5.0 + 2e-5, false),
                ] {
                    assert_eq!(ok(&[], &past, &[hit(x)], shared), held, "{x} {past:?}");
                }
            }
        }
        // a rail not read excuses a span, no crossing of the one that is
        let unread = |found: &[Contact], spans: &[Span]| {
            let rails = Railed {
                met: vec![placed(&hit(7.0))],
                unread: true,
                ..Railed::default()
            };
            agrees(ops, Side::A, e, found, spans, &rails)
        };
        assert!(!unread(&[], &[]));
        assert!(!unread(&[], &[span(0.6, 0.8)]), "a crossing waived");
        assert!(unread(&[hit(7.0)], &[span(0.6, 0.8)]));
        // a gap in the spans is judged by the reach of the run it is in, not of another
        let gap = |near: f64, far: f64, shared: bool| {
            let run = |a: f64, b: f64, reach: f64| Run {
                sure: Some(ext(a, b)),
                over: ext(a, b),
                reach,
                shared,
            };
            let mut runs = vec![run(0.2, 0.5, near), run(0.7, 0.8, far)];
            let spans = [span(0.2, 0.3), span(0.3 + 1.6e-6, 0.5), span(0.7, 0.8)];
            [(); 2].map(|()| {
                runs.reverse();
                let rails = Railed {
                    runs: runs.clone(),
                    ..Railed::default()
                };
                agrees(ops, Side::A, e, &[], &spans, &rails)
            })
        };
        assert_eq!(gap(1e-5, 2e-5, false), [false; 2], "a reach borrowed");
        assert_eq!(gap(2e-5, 1e-5, false), [true; 2]);
        // a run left at the tolerance is asked for all over what it may cover
        let rails = |over: Extent1d| Railed {
            runs: vec![Run {
                sure: Some(ext(0.2, 0.5)),
                over,
                reach: 1e-5,
                shared: false,
            }],
            ..Railed::default()
        };
        let spans = [span(0.2, 0.5)];
        let whole = |over| agrees(ops, Side::A, e, &[], &spans, &rails(over));
        assert!(whole(ext(0.2, 0.5)));
        assert!(!whole(ext(0.2, 0.52)), "an end cut short");
    }

    /// A run answers for a crossing past its end only from what is proved to lie on it, and only
    /// where the crossing is within the reach of that wherever in its own place it lies. On a
    /// 10 mm edge a run from 2 ends somewhere in [5, 5 + 2e-6], and the reach is 1e-5.
    #[test]
    fn a_run_answers_for_a_crossing_from_its_proved_end_alone() {
        let plate = block([0.0; 3], [10.0; 3]);
        let e = edge(&plate.0, [5.0, 0.0, 10.0]);
        let ops = Operands {
            a: &plate.0,
            b: &plate.0,
        };
        for reflected in [false, true] {
            let at = |x: f64| if reflected { 10.0 - x } else { x };
            let ext = |x: f64, y: f64| {
                let (t, u) = (0.1 * at(x), 0.1 * at(y));
                Extent1d::new(t.min(u), t.max(u)).unwrap_or_else(|| unreachable!())
            };
            let hit = |x: f64| {
                let m = Member {
                    on: On::Edge {
                        edge: e,
                        t: 0.1 * at(x),
                    },
                    point: Point3::new(at(x), 0.0, 10.0),
                };
                Contact::of(Side::A, m, m, 1e-5, false)
            };
            let span = |x: f64, y: f64| Span {
                side: Side::A,
                edge: e,
                face: plate.1.top,
                t: ext(x, y),
                ranged: false,
                read: 1e-5,
                stub: 1e-5,
                bridged: None,
            };
            let whole = vec![span(2.0, 8.0)];
            let cut = vec![span(2.0, 5.0 + 1e-6), span(5.0 + 1e-6, 8.0)];
            // a crossing at `x`, known to `over`, placed or not, with the run's `sure`
            let ok = |found: &[Contact], sure, x: f64, over: [f64; 2]| {
                let over = ext(over[0], over[1]);
                let answers = [&whole, &cut].map(|spans| {
                    [true, false].map(|placed| {
                        let mut rails = Railed {
                            runs: vec![Run {
                                sure,
                                over: ext(2.0, 5.0 + 2e-6),
                                reach: 1e-5,
                                shared: false,
                            }],
                            ..Railed::default()
                        };
                        if placed {
                            rails.met.push(Crossed {
                                contact: hit(x),
                                over,
                            });
                        } else {
                            rails.open.push(Place {
                                at: hit(x).members[0].point,
                                over,
                                wide: 2e-6,
                                reach: 1e-5,
                                crossed: true,
                            });
                        }
                        agrees(ops, Side::A, e, found, spans, &rails)
                    })
                });
                let [[one, ..], ..] = answers;
                assert_eq!(answers, [[one; 2]; 2], "{x} {over:?} {reflected}");
                one
            };
            let sure = Some(ext(2.0, 5.0));
            // within the reach of the far end of the end's enclosure, and of its middle, but
            // 1.05e-5 from the near one
            let past = 5.0 + 1.05e-5;
            assert!(!ok(&[], sure, past, [past; 2]), "an end taken on trust");
            assert!(ok(&[hit(past)], sure, past, [past; 2]));
            let middle = Some(ext(2.0, 5.0 + 1e-6));
            assert!(ok(&[], middle, past, [past; 2]), "the end is what decides");
            let near = 5.0 + 9e-6;
            assert!(ok(&[], sure, near, [near; 2]));
            // the crossing's own place counts to its far side
            assert!(ok(&[], sure, near, [near - 2e-6, near + 5e-7]));
            assert!(
                !ok(&[], sure, near, [near - 2e-6, near + 2e-6]),
                "a crossing taken to be at the middle of its place"
            );
            // nothing of the run is proved
            assert!(!ok(&[], None, 3.0, [3.0; 2]));
            assert!(ok(&[], sure, 3.0, [3.0; 2]));
        }
    }
}

#[cfg(test)]
#[path = "bent_off_tests.rs"]
mod bent_off_tests;
