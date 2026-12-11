// Written for solidcorex. Apache-2.0.
//! Edge sampling: the points an edge's polyline runs through, as a pure function of the edge
//! (research 72 §6.2, 66 §12.1).
//!
//! The count is the largest of the curve's own need and each adjacent face's need. A maximum
//! is the same in any order, so every face sees the same samples, bit for bit, and the mesh
//! is watertight by construction. The pin's face-order sampling (and Fornjot's face-order
//! cache) is the shape avoided.
//!
//! **The curve's own need** is in closed form for a line and the conics, and from interval
//! enclosures of the first two derivatives for a NURBS curve:
//!
//! - **Circle**, radius `r`: a segment over an angle `h` stays within `2 r sin²(h/4)` of the
//!   arc (the sagitta), each way. The step is `4 asin(sqrt(c / 2r))`.
//! - **Ellipse**, semi-axes `a ≥ b`: the affine image of a unit circle, so every point of the
//!   arc lies within `a (1 − cos(h/2))` of its chord, each way (the circle's pairing, scaled by
//!   at most `a`), tight at the major axis. The tangent turns at most `a/b` per radian of `t`.
//! - **Parabola and hyperbola**: cut at zero and at `±2^k` (parabola) or every whole `±k`
//!   (hyperbola), each piece stepped evenly with `M2 s² / 8`, `M2` the closed-form most of
//!   `C''` across any chord on it (`2F / sqrt(1 + t²)` for a parabola, `a b cosh w / |C'|`
//!   for a hyperbola); the turn, the radius and the speed are closed forms too.
//! - **Line**: no chord error; only the length bounds count.
//! - **NURBS**: split at every distinct knot inside the interval; on each piece, enclosures
//!   of `|C'|` and `|C''|` give `M1 ≥ |C'|`, `m1 ≤ |C'|` and `M2 ≥ |C''|`, and a chord over a
//!   parameter step `s` deviates by at most `M2 s² / 8`. A piece is bisected while that
//!   lowers its count. Neighbours across a knot that need one segment each become one
//!   while the knots' own jumps of `C'` leave it inside the bounds ([`across`]), so a curve
//!   of many short spans is not sampled at each of its knots. A cubic's spans are merged
//!   first where that hardly moves it, the bounds charged the difference ([`nurbs`]).
//!
//! **A face's need** is a longest segment `L_f = 0.8 sqrt(3) sqrt(c (2ρ − c))` (and
//! `angle / κ_f` when a turning bound is set), `ρ = 1/κ_f` the face's least radius of
//! curvature: the curved faces' lattice side, 0.8 of the equilateral side whose enclosing
//! circle is the cap of sag `c` on a sphere of radius `ρ`. The cap's full chord
//! `2 sqrt(c (2ρ − c))` is the limit itself: a triangle on such a segment passes the
//! per-triangle test only once it is obtuse, which took the sphere's seam many refinement
//! rounds (72 §12 row 6, §14.23; TS1 had the second-order `sqrt(8 c / κ_f)`, which a torus
//! equator's own triangles could never meet). A plane, cylinder or cone gives
//! none: developable, its curvature across a segment is at most the curve's own along it
//! (the triangle test there must use the developable bound). A sphere gives `1/r`, a torus
//! `max(1/r, 1/(R − r))`.
//!
//! Every non-line edge has at least two segments and a closed one at least three, so no face
//! closes into a sliver. No conic segment turns by more than a quarter (the pin's
//! `QUARTER_TURN`); a NURBS segment's turn is bounded only when the spec asks for an angle,
//! since its enclosure of the turn is too loose to be a free floor (research 72 §14.15).

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, atan2, cosh, sin, sinh_cosh};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::math::HALF_PI;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, sqrt};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{CurveKind, Surface, SurfaceKind};

use crate::curved::Rules;
use crate::error::{GuideFault, TessDefect, TessError, TessRefusal, TessUnsupported};
use crate::grid::{self, Cells, Grid, Grids, Step};
use crate::ids::{edge_index, face_index};
use crate::spec::{Ask, SpecAsk as _, TessSpec};

/// The most segments one edge may have: what a mesh's `u32` indices leave room for, with
/// the rest of the body beside it.
const MAX_SEGMENTS: f64 = (u32::MAX / 4) as f64;

/// How deep a NURBS knot span is bisected for tighter enclosures: a 4096th of it.
const MAX_DEPTH: u32 = 12;

/// A bisection is kept only when its halves need less than this share of their parent's
/// segments: past that the enclosure is tight, and further halving costs without gain.
const GAIN: f64 = 0.95;

/// A piece needing this many segments or fewer is not bisected. None is spared (PF1807): with
/// the control legs' cone a span the angle asks nothing of may need one or two segments by
/// its loose `|C''|` enclosure alone, where its halves' tighter ones join across the knots
/// into far fewer (a screw thread's helical edges). [`GAIN`] still stops a bisection that
/// does not pay.
// perf: every span is bisected at least once (two more enclosures). With a rational span's
// hull bounds (PF1809) the halves seldom pay, so most spans stop there: SolidCraft's thread
// run-out band plans in 2.37G instructions (test profile), 24.7G with the interval quotient
// rule's enclosures (PF1807), for 9,200 triangles.
const LEAF: f64 = 0.0;

/// The sharpest corner at a knot, in radians, a segment may run across where the spec asks no
/// angle: a sharper one is the curve's shape, and stays a sample however small its chord.
const CORNER: f64 = 0.1;

/// How many times a closed-form count is raised by one before its own check is a defect.
const MAX_BUMPS: u32 = 4;

/// An edge's samples: the parameters strictly between its ends, ascending, and the curve's
/// points at them. Its end vertices are not in it; a polyline runs from the start vertex,
/// through `points`, to the end vertex.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeSamples {
    params: Vec<f64>,
    points: Vec<Point3>,
    chord: Length,
}

impl EdgeSamples {
    /// The parameters, the edge's own (each face's pcurve is evaluated at these).
    #[must_use]
    pub fn params(&self) -> &[f64] {
        &self.params
    }

    /// The curve's points at [`EdgeSamples::params`].
    #[must_use]
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// The proved bound on the distance between the polyline and the curve, each way.
    #[must_use]
    pub const fn chord(&self) -> Length {
        self.chord
    }

    /// The number of segments: one more than the samples.
    #[must_use]
    pub fn segments(&self) -> usize {
        self.params.len() + 1
    }

    fn collapsed() -> Self {
        Self {
            params: Vec::new(),
            points: Vec::new(),
            chord: Length::ZERO,
        }
    }
}

/// The samples of `edge` that hold `spec`, a function of the edge and the surfaces of its
/// faces alone.
///
/// Charges one unit per segment, and one per NURBS enclosure.
///
/// A NURBS face of the edge is read through its proved grid, built over the whole face on
/// every call: on a large lofted skin that is seconds a call. To sample many edges of one
/// body, use one [`EdgeSampler`], which builds each face's grid once (the same samples). Where
/// the points need not meet a face's mesh (a name, a digest, a drawn wire), use
/// [`sample_edge_curve`], which reads no face.
///
/// # Errors
///
/// - [`TessUnsupported::EdgeKind`] for a curve kind with no rule (none of today's).
/// - [`TessUnsupported::FaceKind`] for an adjacent face with no curvature bound.
/// - [`TessUnsupported::NoBound`] for a NURBS edge whose enclosures bound no count.
/// - [`TessRefusal::TooFine`] for more segments than a mesh indexes.
/// - [`TessError::Exhausted`], [`TessError::Cancelled`].
/// - [`TessDefect::Sagitta`] if a closed-form count fails its own check.
pub fn sample_edge(
    edge: Edge<'_>,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, TessError> {
    sample_edge_for(edge, spec, |_| true, None, budget, stop)
}

/// The samples of `edge`'s curve alone that hold `spec`: the chord, the angle and the edge
/// length on the curve, as [`sample_edge`] takes them, but no adjacent face's need (its size,
/// its NURBS lattice's steps, its creases), so no face is read. The pin's `curve_points`
/// (`solidcore-tess` `curve.rs`), which samples a curve by the mesher's edge rules with no
/// face. The points are a function of the curve and its interval alone: they do not move when
/// a face of the edge changes, and they are not a mesh's boundary (a face's triangles may need
/// more points on the edge; [`sample_edge`] gives those).
///
/// Charges one unit per segment, and one per NURBS enclosure.
///
/// # Errors
///
/// - [`TessUnsupported::EdgeKind`] for a curve kind with no rule (none of today's).
/// - [`TessUnsupported::NoBound`] for a NURBS edge whose enclosures bound no count.
/// - [`TessRefusal::TooFine`] for more segments than a mesh indexes.
/// - [`TessError::Exhausted`], [`TessError::Cancelled`].
/// - [`TessDefect::Sagitta`] if a closed-form count fails its own check.
pub fn sample_edge_curve(
    edge: Edge<'_>,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, TessError> {
    sample_edge_for(edge, spec, |_| false, None, budget, stop)
}

/// [`sample_edge`] for many edges of one body under one spec: each NURBS face's grid
/// ([`crate::grid`]) is built when an edge of it first asks and read by its other edges, where
/// [`sample_edge`] builds it again for every edge. The samples are [`sample_edge`]'s.
#[derive(Debug)]
pub struct EdgeSampler<'b> {
    body: &'b Brep,
    spec: TessSpec,
    grids: Grids,
}

impl<'b> EdgeSampler<'b> {
    /// A sampler of `body`'s edges under `spec`.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Resolution`] for a body of another resolution than the spec's.
    pub fn new(body: &'b Brep, spec: &TessSpec) -> Result<Self, TessError> {
        spec.check(body.resolution())?;
        Ok(Self {
            body,
            spec: spec.clone(),
            grids: Grids::proved(body, Cells::OnAsk),
        })
    }

    /// [`sample_edge`] of the body's edge `edge`, charged as there.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::NoEdge`] for an id that is not a live edge; otherwise as
    /// [`sample_edge`].
    pub fn sample(
        &self,
        edge: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<EdgeSamples, TessError> {
        let e = self.body.edge(edge).ok_or_else(|| {
            TessError::Refused(TessRefusal::NoEdge {
                edge: edge_index(edge),
            })
        })?;
        sample_edge_for(e, &self.spec, |_| true, Some(&self.grids), budget, stop)
    }
}

/// [`sample_edge`] for the faces `meshed` keeps: a face it leaves out sets no need.
pub(crate) fn sample_edge_for(
    edge: Edge<'_>,
    spec: &TessSpec,
    meshed: impl Fn(FaceId) -> bool,
    grids: Option<&Grids>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, TessError> {
    stop.check()?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(EdgeSamples::collapsed());
    };
    let id = edge.id();
    let mut face_len = f64::INFINITY;
    let mut param_steps = Vec::new();
    let mut breaks = Vec::new();
    for u in edge.uses().filter(|u| meshed(u.face().id())) {
        match face_need(u.face().surface(), spec) {
            Ok(len) => {
                // A ring torus's parallel or meridian: the turn along it, not the face's
                // tightest (PF1697).
                let along = if let UseGeom::Pcurve { curve, .. } = u.geom() {
                    crate::curved::torus_turn_length(u.face().surface(), spec, curve)
                        .map_or(len, |t| chord_need(u.face().surface(), spec).min(t))
                } else {
                    len
                };
                face_len = face_len.min(along.max(len));
                // A display mesh: the pin's size of the face (`mesher::size::face_size`), so
                // the edge takes the smaller of its two faces' (the pin's `edge_h`) and the
                // face's lattice meets its edges at about its own spacing.
                if let Some(cap) = grids
                    .map(Grids::most)
                    .filter(|m| m.is_finite())
                    .and_then(|most| Rules::of(u.face().surface(), spec).map(|r| r.with_most(most)))
                    .and_then(|r| {
                        let (lo, hi) = crate::curved::v_range(u.face());
                        r.display_cap([lo, hi])
                    })
                {
                    face_len = face_len.min(cap);
                }
            }
            Err(kind) => {
                // A NURBS face: its segments short enough in its scaled `uv` for a triangle
                // on them to pass (crate::grid).
                let own;
                let grid = if let Some(g) = grids {
                    g.of(u.face(), spec)
                } else {
                    own = Grid::of(u.face(), spec, Cells::OnAsk);
                    own.as_ref()
                };
                let grid = grid.ok_or_else(|| {
                    TessError::Unsupported(TessUnsupported::FaceKind {
                        face: face_index(u.face().id()),
                        kind,
                    })
                })?;
                if let UseGeom::Pcurve { curve, interval } = u.geom() {
                    let (lo, hi) = (interval.min(), interval.max());
                    let refused = || {
                        TessError::Unsupported(TessUnsupported::FaceKind {
                            face: face_index(u.face().id()),
                            kind,
                        })
                    };
                    // A cell along the pcurve with no bound (a grid whose cells are bounded
                    // when read, [`Cells::OnAsk`]): the grid bounded whole, as before, which
                    // falls back from a merged net to the face's own or is none.
                    let whole;
                    let (grid, steps) = if let Some(steps) = grid::steps(grid, curve, lo, hi) {
                        (grid, steps)
                    } else {
                        whole = Grid::of(u.face(), spec, Cells::Eager).ok_or_else(refused)?;
                        let steps = grid::steps(&whole, curve, lo, hi).ok_or_else(refused)?;
                        (&whole, steps)
                    };
                    param_steps.extend(steps);
                    // A crossing not proved found could leave a triangle across the
                    // crease, where neither bound is proved: the face is refused here,
                    // before any of it is meshed.
                    let found = grid.crease_params(curve, lo, hi).ok_or_else(refused)?;
                    breaks.extend(found);
                }
            }
        }
    }
    let [start, end] = edge.ends();
    breaks.sort_unstable_by(f64::total_cmp);
    breaks.dedup();
    let need = Need {
        breaks,
        chord: spec.chord().mm(),
        angle: spec.angle(),
        floor: spec.angle_floor().map_or(0.0, Length::mm),
        edge_length: spec.edge_length().map(Length::mm),
        slope: 0.0,
        face_len,
        param_steps,
        least: if start == end { 3 } else { 2 },
        zone: spec.resolution().zone().mm(),
    };

    let (lo, hi) = (interval.min(), interval.max());
    let mut out = samples(id, curve, lo, hi, &need, budget)?;
    if let (Some(a), Some(b)) = (out.points.first(), out.points.last()) {
        let zone = spec.resolution().zone().mm();
        let (a, b) = (*a, *b);
        let on = |v: Point3, p: Point3| (p - v).dot(p - v) <= zone * zone;
        let (v, w) = (edge.start().point(), edge.end().point());
        if on(v, a) || on(w, b) {
            let head = out.points.iter().take_while(|&&p| on(v, p)).count();
            let tail = out.points.iter().rev().take_while(|&&p| on(w, p)).count();
            trim(&mut out, head, tail, need.least, zone);
        }
    }
    if spec.size_field().is_some() {
        grade(curve, lo, hi, &mut out, &spec.ask(), budget, stop)?;
    }
    Ok(out)
}

/// Adds `parameters` to `out` as samples of `edge` (the pin's `insert_parameters`): each one
/// not already a sample or an end of the edge's interval, at the curve's point there, in
/// order. A display guide's station on the edge so becomes a node every face of it shares.
/// Only adds samples, so the chord, angle and edge-length bounds the counts proved still hold
/// ([`grade`]'s argument).
///
/// # Errors
///
/// [`TessRefusal::Guide`] with [`GuideFault::Edge`] for a parameter not finite or outside the
/// edge's interval, or a collapsed edge; [`TessRefusal::TooFine`] for more segments than a
/// mesh indexes.
pub(crate) fn insert_parameters(
    edge: Edge<'_>,
    out: &mut EdgeSamples,
    parameters: &[f64],
) -> Result<(), TessError> {
    let off = TessError::Refused(TessRefusal::Guide {
        guide: None,
        fault: GuideFault::Edge,
    });
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(off);
    };
    let (lo, hi) = (interval.min(), interval.max());
    if parameters
        .iter()
        .any(|t| !t.is_finite() || *t < lo || *t > hi)
    {
        return Err(off);
    }
    let mut extra: Vec<f64> = parameters
        .iter()
        .copied()
        .filter(|t| *t != lo && *t != hi)
        .collect();
    extra.sort_by(f64::total_cmp);
    extra.dedup();
    extra.retain(|t| out.params.binary_search_by(|p| p.total_cmp(t)).is_err());
    if extra.is_empty() {
        return Ok(());
    }
    let count = out.params.len() + extra.len();
    if count as f64 >= MAX_SEGMENTS {
        return Err(TessError::Refused(TessRefusal::TooFine {
            edge: edge_index(edge.id()),
            needed: count as f64,
        }));
    }
    let mut all: Vec<(f64, Point3)> = out
        .params
        .iter()
        .copied()
        .zip(out.points.iter().copied())
        .chain(extra.into_iter().map(|t| (t, curve.point(t))))
        .collect();
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    (out.params, out.points) = all.into_iter().unzip();
    Ok(())
}

/// Drops the first `head` and the last `tail` samples, each within the resolution's `zone` of
/// the edge's own end vertex: the vertex is that point, and a triangle between the two is one
/// of no width (a break at an end a curve only nearly reaches, where the vertex lies off it).
/// Never below `least` segments, and the chord grows by what moving a segment's end to the
/// vertex can add, the zone. Dropped here, on the edge, so each of its faces sees one list.
fn trim(out: &mut EdgeSamples, head: usize, tail: usize, least: u64, zone: f64) {
    let spare = out.params.len().saturating_sub(
        usize::try_from(least)
            .unwrap_or(usize::MAX)
            .saturating_sub(1),
    );
    let head = head.min(spare);
    let tail = tail.min(spare - head);
    if head + tail == 0 {
        return;
    }
    let keep = out.params.len() - tail;
    out.params.truncate(keep);
    out.points.truncate(keep);
    out.params.drain(..head);
    out.points.drain(..head);
    out.chord = out.chord + Length::from_mm(zone);
}

/// Splits `samples`' segments, at the middle of their parameters, until none is longer than
/// the size field asks at its chord's middle (the pin's `bisect_at`). Only adds samples, so
/// the chord, angle and edge-length bounds the counts proved still hold; the counts are
/// unchanged where the field asks for nothing or no less.
fn grade(
    curve: &Curve,
    lo: f64,
    hi: f64,
    out: &mut EdgeSamples,
    ask: &Ask,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    /// A segment halved this often is a billionth of the edge: the zone floor stops it first.
    const DEPTH: u32 = 40;
    let mut params = Vec::with_capacity(out.params.len());
    let mut points = Vec::with_capacity(out.points.len());
    let mut a = (lo, curve.point(lo));
    let ends = out.params.iter().copied().zip(out.points.iter().copied());
    for next in ends.chain([(hi, curve.point(hi))]) {
        halve(
            curve,
            ask,
            a,
            next,
            DEPTH,
            &mut params,
            &mut points,
            budget,
            stop,
        )?;
        a = next;
        if next.0 < hi {
            params.push(next.0);
            points.push(next.1);
        }
    }
    out.params = params;
    out.points = points;
    Ok(())
}

/// Pushes the samples strictly between `a` and `b` that [`grade`] asks.
#[allow(clippy::too_many_arguments)]
fn halve(
    curve: &Curve,
    ask: &Ask,
    (ta, pa): (f64, Point3),
    (tb, pb): (f64, Point3),
    depth: u32,
    params: &mut Vec<f64>,
    points: &mut Vec<Point3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    if depth == 0 || !ask.exceeded_by(pa, pb, 0.0) {
        return Ok(());
    }
    stop.check()?;
    budget.charge(1)?;
    let tm = 0.5 * (ta + tb);
    let m = (tm, curve.point(tm));
    halve(
        curve,
        ask,
        (ta, pa),
        m,
        depth - 1,
        params,
        points,
        budget,
        stop,
    )?;
    params.push(m.0);
    points.push(m.1);
    halve(
        curve,
        ask,
        m,
        (tb, pb),
        depth - 1,
        params,
        points,
        budget,
        stop,
    )
}

/// The least of `steps` over any part of `[lo, hi]`, infinite for none.
fn least_step(steps: &[Step], lo: f64, hi: f64) -> f64 {
    steps
        .iter()
        .filter(|s| s.lo < hi && lo < s.hi)
        .fold(f64::INFINITY, |m, s| m.min(s.most))
}

/// `p` with steps no longer than `steps` allow, to `out` (PF2649). Uniform at the least step
/// anywhere on it, as before, unless cutting it where the steps' intervals end inside it, each
/// part given its share of `p`'s count or more as its own steps ask, needs fewer segments: a
/// face fine only near one end of a long edge asked for its finest step all along it.
///
/// A step's end within `near` of the piece's end or of a cut already made is that cut (PF2856):
/// the steps' intervals are a pcurve's, cut by rounded arithmetic, so one meant to end at a knot
/// can land a few ulps inside the piece that ends there, and a part that short holds two samples
/// at one point, which a planar face's boundary refuses as a duplicate. Dropping such a cut
/// joins the sliver to its neighbour, whose step is the least over both (`least_step` reads
/// every step meeting the part), so every step still holds.
fn stepped(
    id: EdgeId,
    p: Piece,
    steps: &[Step],
    near: f64,
    out: &mut Vec<Piece>,
) -> Result<(), TessError> {
    let len = p.hi - p.lo;
    let n = whole(id, len / least_step(steps, p.lo, p.hi))?;
    if p.count >= n {
        out.push(p);
        return Ok(());
    }
    let mut cuts: Vec<f64> = steps
        .iter()
        .flat_map(|s| [s.lo, s.hi])
        .filter(|&t| p.lo + near < t && t < p.hi - near)
        .collect();
    cuts.sort_unstable_by(f64::total_cmp);
    cuts.dedup_by(|t, kept| *t - *kept <= near);
    let mut parts = Vec::with_capacity(cuts.len() + 1);
    let mut lo = p.lo;
    for hi in cuts.into_iter().chain([p.hi]) {
        let share = whole(id, p.count as f64 * (hi - lo) / len)?;
        let own = whole(id, (hi - lo) / least_step(steps, lo, hi))?;
        parts.push(Piece {
            lo,
            hi,
            count: share.max(own),
            ..p
        });
        lo = hi;
    }
    if parts.iter().map(|q| q.count).sum::<u64>() < n {
        out.extend(parts);
    } else {
        out.push(Piece { count: n, ..p });
    }
    Ok(())
}

/// The samples of `curve` over `[lo, hi]` holding `need`.
fn samples(
    id: EdgeId,
    curve: &Curve,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
) -> Result<EdgeSamples, TessError> {
    let plan = match curve {
        Curve::Line(l) => line(id, l.direction().length() * (hi - lo), lo, hi, need)?,
        Curve::Circle(c) => conic(id, c.radius().mm(), 1.0, lo, hi, need)?,
        Curve::Ellipse(e) => {
            let (x, y) = (e.semi_x().mm(), e.semi_y().mm());
            let (a, b) = if x >= y { (x, y) } else { (y, x) };
            conic(id, a, b / a, lo, hi, need)?
        }
        Curve::Parabola(p) => open_conic(id, Open::Parabola(p.focal().mm()), lo, hi, need)?,
        Curve::Hyperbola(h) => {
            let (a, b) = (h.semi_x().mm(), h.semi_y().mm());
            open_conic(id, Open::Hyperbola(a, b), lo, hi, need)?
        }
        Curve::Nurbs(n) => nurbs(id, n, lo, hi, need, budget)?,
        other => {
            return Err(TessError::Unsupported(TessUnsupported::EdgeKind {
                edge: edge_index(id),
                kind: CurveKind::of(other),
            }));
        }
    };
    let mut plan = plan;
    // A cut within a billionth of the curve's span of a cut already made (another face's
    // crossing, a piece's end) is that cut: two samples there would be one point in `uv`.
    let span = match (plan.pieces.first(), plan.pieces.last()) {
        (Some(a), Some(b)) => b.hi - a.lo,
        _ => 0.0,
    };
    let near = 1e-9 * span;
    if !need.param_steps.is_empty() {
        // More segments than the curve's own need: its chord bound still holds, each step
        // inside one it holds for.
        let mut pieces = Vec::with_capacity(plan.pieces.len());
        for p in plan.pieces {
            stepped(id, p, &need.param_steps, near, &mut pieces)?;
        }
        plan.pieces = pieces;
    }
    // Each break a sample: its piece cut there, each part's count its share, rounded up.
    let mut cut = f64::NEG_INFINITY;
    for &t in &need.breaks {
        if t - cut <= near {
            continue;
        }
        let at = plan
            .pieces
            .iter()
            .position(|p| p.lo + near < t && t < p.hi - near);
        if let Some(k) = at
            && let Some(p) = plan.pieces.get(k).copied()
        {
            let f = (t - p.lo) / (p.hi - p.lo);
            let n = p.count as f64;
            let a = Piece {
                hi: t,
                count: whole(id, n * f)?,
                ..p
            };
            let b = Piece {
                lo: t,
                count: whole(id, n * (1.0 - f))?,
                ..p
            };
            plan.pieces.splice(k..=k, [a, b]);
            cut = t;
        }
    }
    let segments = plan.pieces.iter().map(|p| p.count).sum::<u64>();
    budget.charge(segments)?;
    let mut params = Vec::with_capacity(usize::try_from(segments).unwrap_or(0));
    for (k, p) in plan.pieces.iter().enumerate() {
        if k > 0 {
            params.push(p.lo);
        }
        let n = p.count as f64;
        for i in 1..p.count {
            params.push(p.lo + (p.hi - p.lo) * (i as f64 / n));
        }
    }
    let points = params.iter().map(|&t| curve.point(t)).collect();
    Ok(EdgeSamples {
        params,
        points,
        chord: Length::from_mm(plan.chord),
    })
}

/// The largest face curvature's longest segment: `Err` names a kind with no bound.
fn face_need(surface: &Surface, spec: &TessSpec) -> Result<f64, SurfaceKind> {
    let kappa = match surface {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => return Ok(f64::INFINITY),
        Surface::Sphere(s) => 1.0 / s.radius().mm(),
        Surface::Torus(t) => {
            let (major, minor) = (t.major().mm(), t.minor().mm());
            // A horn torus's tube meets the axis: its parallels' curvature has no bound, but
            // its boundary is the meridian and the pole's line, so the tube's is the one that
            // bounds an edge's segments (the face's own triangles are bounded one by one).
            if t.pole().is_some() {
                1.0 / minor
            } else {
                (1.0 / minor).max(1.0 / (major - minor))
            }
        }
        other => return Err(SurfaceKind::of(other)),
    };
    let rho = 1.0 / kappa;
    let chord = chord_side(rho, spec);
    // The angle where the face's tightest radius sags above its floor (the pin's rule).
    Ok(spec.angle_at(rho).map_or(chord, |a| chord.min(a / kappa)))
}

/// The curved faces' lattice side (`SIDE` of the equilateral side whose enclosing circle the
/// chord allows on a sphere of radius `rho`): a boundary segment no longer leaves a triangle
/// on it room to pass without being obtuse.
fn chord_side(rho: f64, spec: &TessSpec) -> f64 {
    let c = spec.chord().mm().min(rho);
    crate::curved::SIDE * sqrt(3.0) * sqrt(c * (2.0 * rho - c))
}

/// [`face_need`]'s chord side alone, on a ring torus (its tightest radius's): the bound
/// [`crate::curved::torus_turn_length`] is read with.
fn chord_need(surface: &Surface, spec: &TessSpec) -> f64 {
    match surface {
        Surface::Torus(t) => {
            let (major, minor) = (t.major().mm(), t.minor().mm());
            chord_side(minor.min(major - minor), spec)
        }
        _ => f64::INFINITY,
    }
}

/// What one edge's segments must hold.
struct Need {
    chord: f64,
    angle: Option<f64>,
    /// The sag below which `angle` does not bind a conic ([`TessSpec::angle_floor`]); `0.0`
    /// for none. A NURBS edge keeps `angle` everywhere.
    floor: f64,
    edge_length: Option<f64>,
    /// How far `C'` lies from that of the curve the bounds read (a NURBS edge's, its spans
    /// merged).
    slope: f64,
    face_len: f64,
    /// The longest parameter steps a NURBS face's `uv` allows, each over its interval
    /// ([`grid::steps`]); none for no NURBS face.
    param_steps: Vec<Step>,
    /// Parameters that must be samples, ascending: where a pcurve crosses a NURBS face's
    /// crease ([`Grid::crease_params`]).
    breaks: Vec<f64>,
    least: u64,
    /// The resolution's zone: points closer are one.
    zone: f64,
}

/// A run of equal parameter steps.
#[derive(Debug, Clone, Copy)]
struct Piece {
    lo: f64,
    hi: f64,
    count: u64,
    /// The bound on `|C''|` over the piece (a NURBS piece's), or on `C''` across a chord on
    /// it (an open conic's); unused for a circle or an ellipse.
    m2: f64,
    /// The jumps of `C'` at the knots strictly inside, summed ([`Bound::kink`]).
    kink: f64,
}

struct Plan {
    pieces: Vec<Piece>,
    chord: f64,
}

/// `x` segments rounded up, refused past [`MAX_SEGMENTS`].
fn whole(edge: EdgeId, x: f64) -> Result<u64, TessError> {
    if x.is_finite() && x <= MAX_SEGMENTS {
        Ok(x.ceil().max(1.0) as u64)
    } else {
        Err(TessError::Refused(TessRefusal::TooFine {
            edge: edge_index(edge),
            needed: x,
        }))
    }
}

fn line(edge: EdgeId, length: f64, lo: f64, hi: f64, need: &Need) -> Result<Plan, TessError> {
    let by_edge = need.edge_length.map_or(1.0, |l| length / l);
    let count = whole(edge, by_edge.max(length / need.face_len))?;
    Ok(Plan {
        pieces: vec![Piece {
            lo,
            hi,
            count,
            m2: 0.0,
            kink: 0.0,
        }],
        chord: 0.0,
    })
}

/// A circle (`ratio` 1) or ellipse over `[lo, hi]`: `a` the largest radius, `ratio` = `b/a`
/// the least turning factor.
fn conic(
    edge: EdgeId,
    a: f64,
    ratio: f64,
    lo: f64,
    hi: f64,
    need: &Need,
) -> Result<Plan, TessError> {
    let span = hi - lo;
    let mut step = HALF_PI * ratio;
    if need.chord < 2.0 * a {
        step = step.min(4.0 * asin(sqrt(need.chord / (2.0 * a))));
    }
    // The bluntest radius, `a² / b`, sags the most over a turn: the angle binds where it
    // sags above the floor.
    if let Some(angle) = crate::spec::turn_at(need.angle, need.floor, a / ratio) {
        step = step.min(angle * ratio);
    }
    if let Some(l) = need.edge_length {
        step = step.min(l / a);
    }
    step = step.min(need.face_len / a);
    let mut count = whole(edge, span / step)?.max(need.least);
    let sag = |n: u64| {
        let s = sin(span / n as f64 / 4.0);
        2.0 * a * s * s
    };
    let mut bumps = 0;
    while sag(count) > need.chord {
        if bumps == MAX_BUMPS {
            return Err(TessError::Defect(TessDefect::Sagitta {
                edge: edge_index(edge),
            }));
        }
        bumps += 1;
        count += 1;
    }
    Ok(Plan {
        pieces: vec![Piece {
            lo,
            hi,
            count,
            m2: 0.0,
            kink: 0.0,
        }],
        chord: sag(count),
    })
}

/// The sizes of an open conic: a parabola's focal distance `F`, or a hyperbola's semi-axes
/// `a` and `b`.
#[derive(Clone, Copy)]
enum Open {
    Parabola(f64),
    Hyperbola(f64, f64),
}

/// Two ulps' worth: the hyperbolic functions are within an ulp or so of the exact value, so a
/// bound read from them is raised by this much to stay a bound.
const ROUNDING: f64 = 1.0 + 4.0 * f64::EPSILON;

/// What a piece of an open conic of width `w` holds, with `m` the largest `|t|` on it and
/// `n` the least: `[M2, M1, turn, rho]`. `M2` bounds `|C'' · ν|` for `ν` the unit normal of
/// any chord on the piece; `M1` bounds `|C'|`; `turn` the tangent's turn per unit of `t`;
/// `rho` is the bluntest radius of curvature. A chord's `ν` is normal to `C'(τ)` at some `τ`
/// on it (`(C(t1) - C(t0)) · ν = 0` is the integral of `C' · ν`).
///
/// - Parabola `F t² x + 2 F t y`: `C'' = 2 F x` and `C'(τ) ∝ (τ, 1)`, so `C'' · ν = 2 F /
///   sqrt(1 + τ²)`; `|C'| = 2 F sqrt(1 + t²)`; the tangent turns `1/(1 + t²)`; the radius is
///   `2 F (1 + t²)^(3/2)`.
/// - Hyperbola `a cosh t x + b sinh t y`: `C'' = C` and `C'(τ) = (a sinh τ, b cosh τ)`, so
///   `C''(t) · ν = a b cosh(t − τ) / |C'(τ)|`; `|C'|² = a² sinh² t + b² cosh² t`, growing
///   with `|t|`; the turn `a b / |C'|²`; the radius `|C'|³ / (a b)`.
fn open_bounds(open: Open, w: f64, m: f64, n: f64) -> [f64; 4] {
    match open {
        Open::Parabola(f) => {
            let (sm, sn) = (sqrt(1.0 + m * m), sqrt(1.0 + n * n));
            [
                2.0 * f / sn * ROUNDING,
                2.0 * f * sm * ROUNDING,
                1.0 / (sn * sn),
                2.0 * f * sm * sm * sm * ROUNDING,
            ]
        }
        Open::Hyperbola(a, b) => {
            let (sm, cm) = sinh_cosh(m);
            let (sn, cn) = sinh_cosh(n);
            let most = sqrt(a * a * sm * sm + b * b * cm * cm) * ROUNDING;
            let least = sqrt(a * a * sn * sn + b * b * cn * cn) / ROUNDING;
            [
                a * b * cosh(w) / least * ROUNDING,
                most,
                a * b / (least * least) * ROUNDING,
                most * most * most / (a * b) * ROUNDING,
            ]
        }
    }
}

/// Where an open conic over `[lo, hi]` is cut into pieces, each its own step: at zero and,
/// for a parabola, at `±2^k`, for a hyperbola at every whole `±k`, so each piece's bounds
/// are within a factor of about two (`e` for a hyperbola) of their least.
fn open_cuts(open: Open, lo: f64, hi: f64) -> Vec<f64> {
    let m = lo.abs().max(hi.abs());
    let mut at = vec![0.0];
    let mut k = 1.0;
    while k < m && at.len() < 4096 {
        at.push(k);
        at.push(-k);
        k = match open {
            Open::Parabola(_) => 2.0 * k,
            Open::Hyperbola(..) => k + 1.0,
        };
    }
    at.retain(|&t| lo < t && t < hi);
    at.sort_by(f64::total_cmp);
    at
}

/// A parabola or hyperbola over `[lo, hi]`, in closed form: cut by [`open_cuts`], each piece
/// stepped evenly so that no segment turns more than a quarter or than the spec's angle
/// where it sags above the floor, none is longer than the length bounds, and a chord over a
/// step `s` stays within `M2 s² / 8` of the arc each way ([`open_bounds`]): the remainder of
/// linear interpolation across the chord, `C''` weighted by a kernel of mass `s² / 8` at
/// most. Turning less than a quarter, the arc is a graph over its chord, so that distance
/// from the chord's line is its distance from the segment, each way.
fn open_conic(edge: EdgeId, open: Open, lo: f64, hi: f64, need: &Need) -> Result<Plan, TessError> {
    let mut ends = vec![lo];
    // A cut within the zone of an end, along the curve, would be a sample at the end's vertex
    // (PF1714: a hyperbola from a hair before its apex, cut at 0, a sample 3e-16 from its
    // start that a planar face reads as two points at one). Its piece is merged into the next;
    // that piece's bounds read its whole span, so they still hold. `speed` bounds `|C'|` over
    // `[lo, hi]`, so `d speed` bounds the arc within `d` of an end.
    let speed = open_bounds(open, hi - lo, lo.abs().max(hi.abs()), 0.0)[1];
    let apart = |d: f64| d * speed > need.zone;
    ends.extend(
        open_cuts(open, lo, hi)
            .into_iter()
            .filter(|&t| apart(t - lo) && apart(hi - t)),
    );
    ends.push(hi);
    let mut pieces = Vec::with_capacity(ends.len() - 1);
    let mut chord = 0.0f64;
    for w in ends.windows(2) {
        let &[p, q] = w else {
            continue;
        };
        let m = p.abs().max(q.abs());
        let n = if p <= 0.0 && 0.0 <= q {
            0.0
        } else {
            p.abs().min(q.abs())
        };
        let [m2, m1, turn, rho] = open_bounds(open, q - p, m, n);
        // Past `|t| ~ 710` a hyperbola's points overflow: no step holds there.
        if !(m2.is_finite() && m1.is_finite() && turn.is_finite() && rho.is_finite()) {
            return Err(TessError::Refused(TessRefusal::TooFine {
                edge: edge_index(edge),
                needed: f64::INFINITY,
            }));
        }
        let mut step = HALF_PI / turn;
        if m2 > 0.0 {
            step = step.min(sqrt(8.0 * need.chord / m2));
        }
        if let Some(angle) = crate::spec::turn_at(need.angle, need.floor, rho) {
            step = step.min(angle / turn);
        }
        if let Some(l) = need.edge_length {
            step = step.min(l / m1);
        }
        step = step.min(need.face_len / m1);
        let width = q - p;
        let mut count = whole(edge, width / step)?;
        let sag = |c: u64| {
            let s = width / c as f64;
            m2 * s * s / 8.0
        };
        let mut bumps = 0;
        while sag(count) > need.chord {
            if bumps == MAX_BUMPS {
                return Err(TessError::Defect(TessDefect::Sagitta {
                    edge: edge_index(edge),
                }));
            }
            bumps += 1;
            count += 1;
        }
        chord = chord.max(sag(count));
        pieces.push(Piece {
            lo: p,
            hi: q,
            count,
            m2,
            kink: 0.0,
        });
    }
    // The edge's least: the widest piece takes what is short.
    let total: u64 = pieces.iter().map(|p| p.count).sum();
    if total < need.least
        && let Some(p) = pieces
            .iter_mut()
            .max_by(|a, b| (a.hi - a.lo).total_cmp(&(b.hi - b.lo)))
    {
        p.count += need.least - total;
    }
    Ok(Plan { pieces, chord })
}

/// A NURBS curve over `[lo, hi]`: split at its interior knots; each knot span bisected
/// while its derivative enclosures tighten, and the leaves merged back into runs while a run
/// needs no more segments than its parts apart. Inside one knot span the curve is twice
/// differentiable and the chord's `M2 s² / 8` holds; a segment runs over knots only where
/// [`across`] proves it with their jumps.
///
/// A cubic's spans are merged first where that keeps it within a small share of the chord
/// ([`NurbsCurve::coarsened`]), and the bounds read the merged curve: its samples are the
/// curve's own, so a chord is within the merged curve's sag and twice the gap of the curve, a
/// length is longer by the slopes' difference, and two tangents lie at most twice the two
/// curves' tilt further apart.
fn nurbs(
    edge: EdgeId,
    curve: &NurbsCurve<3>,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
) -> Result<Plan, TessError> {
    // The bounds read the same curve with its weights near one: the same to the bit but
    // where huge weights overflow its derivatives' sums (PF1833).
    let near_one = curve.weights_near_one();
    let curve = near_one.as_deref().unwrap_or(curve);
    if let Some(c) = curve.coarsened(grid::MERGE * need.chord) {
        let read = Need {
            chord: need.chord - 2.0 * c.gap,
            slope: c.slope,
            breaks: Vec::new(),
            param_steps: Vec::new(),
            ..*need
        };
        let plan = spans(edge, &c.shape, lo, hi, &read, budget).map(|mut plan| {
            plan.chord += 2.0 * c.gap;
            plan
        });
        // Where the merged curve's tangent may stop, the curve's own bounds can still hold.
        if !matches!(plan, Err(TessError::Unsupported(_))) {
            return plan;
        }
    }
    spans(edge, curve, lo, hi, need, budget)
}

/// [`nurbs`] on `curve`, its own or the merged one.
fn spans(
    edge: EdgeId,
    curve: &NurbsCurve<3>,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
) -> Result<Plan, TessError> {
    let mut cuts = vec![lo];
    for &k in curve.knots() {
        if k > lo && k < hi && cuts.last().is_some_and(|&last| k > last) {
            cuts.push(k);
        }
    }
    cuts.push(hi);
    let still = Still::of(curve);
    let fans = Fans::of(curve);
    let mut runs: Vec<Bound> = Vec::new();
    for w in cuts.windows(2) {
        if let &[a, b] = w {
            let fan = fans.over(a, b);
            let span = enclose(curve, still, fan, a, b, budget)?;
            let merged = merge(grow(curve, still, fan, span, need, 0, budget)?, need);
            // A run with no count keeps none through `across` (it joins only runs of one
            // segment), so the plan is refused below at the first run with no count or too
            // many: refuse it now, with the same answer, before the spans after it are
            // enclosed (PF2649).
            if merged.iter().any(|r| !r.raw(need).is_finite()) {
                for run in runs.iter().chain(&merged) {
                    count(edge, run, need)?;
                }
            }
            runs.extend(merged);
        }
    }
    let mut pieces = across(curve, runs, need, budget)?
        .into_iter()
        .map(|run| {
            count(edge, &run, need).map(|count| Piece {
                lo: run.lo,
                hi: run.hi,
                count,
                m2: run.m2,
                kink: run.kink,
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut total = pieces.iter().map(|p| p.count).sum::<u64>();
    while total < need.least {
        let widest = pieces
            .iter_mut()
            .reduce(|w, p| {
                if (p.hi - p.lo) / p.count as f64 > (w.hi - w.lo) / w.count as f64 {
                    p
                } else {
                    w
                }
            })
            .ok_or_else(|| {
                TessError::Unsupported(TessUnsupported::NoBound {
                    edge: edge_index(edge),
                })
            })?;
        widest.count += 1;
        total += 1;
    }
    if total as f64 > MAX_SEGMENTS {
        return Err(TessError::Refused(TessRefusal::TooFine {
            edge: edge_index(edge),
            needed: total as f64,
        }));
    }
    let chord = pieces
        .iter()
        .map(|p| {
            let s = (p.hi - p.lo) / p.count as f64;
            sag(p.m2, p.kink, s)
        })
        .fold(0.0, f64::max);
    Ok(Plan { pieces, chord })
}

/// The segments `run` needs, rounded up: refused where its bounds give none or too many.
fn count(edge: EdgeId, run: &Bound, need: &Need) -> Result<u64, TessError> {
    let raw = run.raw(need);
    if !raw.is_finite() {
        return Err(TessError::Unsupported(TessUnsupported::NoBound {
            edge: edge_index(edge),
        }));
    }
    whole(edge, raw)
}

/// The most a chord over a parameter step `h` leaves the curve, each way, where `|C''| <= m2`
/// between knots and the jumps of `C'` at the knots inside add to `kink`. The gap `e` between
/// the curve and the chord at the same parameter is zero at both ends and has
/// `e'' = C'' + sum J_k delta(t - k)`, so `e(t) = -∫ G(t, s) C''(s) ds - sum G(t, k) J_k` for
/// the Green's function `G >= 0` of the step, whose integral over `s` is at most `h² / 8` and
/// whose value is at most `h / 4`. Every step inside a step it holds for is within it too.
fn sag(m2: f64, kink: f64, h: f64) -> f64 {
    m2 * h * h / 8.0 + 0.25 * h * kink
}

/// The most of the angle bound a merged curve's tangents may lie from the curve's.
const TILT: f64 = 1.0 / 16.0;

/// How far a merged curve's tangents may lie from the curve's where its speed is at least
/// `speed`, against the angle bound `angle`: `None` where that takes [`TILT`] of it or more.
/// It only grows as `speed` falls.
fn tilt(need: &Need, angle: f64, speed: f64) -> Option<f64> {
    let tilt = need.slope / speed * HALF_PI * ROUNDING;
    (tilt.partial_cmp(&(TILT * angle)) == Some(core::cmp::Ordering::Less)).then_some(tilt)
}

/// Enclosures of a NURBS curve's derivatives over `[lo, hi]`.
#[derive(Debug, Clone, Copy)]
struct Bound {
    lo: f64,
    hi: f64,
    /// `sup |C'|`.
    m1: f64,
    /// `inf |C'|`, 0 where the enclosure holds 0.
    least_speed: f64,
    /// `sup |C''|`.
    m2: f64,
    /// A bound on the rate the unit tangent turns per unit of parameter, `|C' x C''| /
    /// |C'|²` (PF1784): the least of that from the enclosures and `m2 / least_speed`, which
    /// also counts the change of speed; infinite where `least_speed` is 0.
    rate: f64,
    /// A bound on the angle between any two of the curve's tangents over the interval: its
    /// Bezier span's control legs' cone ([`Fans`], PF1807), and where `least_speed` is 0 a
    /// [`Still`] end's cone ([`fan_of`]); infinite where neither holds. Indivisible:
    /// it bounds a segment's turn only by the whole interval's. Over knots ([`across`]) it is
    /// the sum of the parts' turns and the corners between them.
    turn: f64,
    /// The sum of `|C'(k+) - C'(k-)|` over the knots `k` strictly inside, 0 for none. A run
    /// with any is one segment or has no count: the sum bounds the whole run's jumps, not a
    /// part's share.
    kink: f64,
}

impl Bound {
    /// The segments the bounds ask for over the whole interval, unrounded: infinite where
    /// they bound none (an enclosure that is not finite, or a turning bound asked of a speed
    /// that may vanish).
    fn raw(&self, need: &Need) -> f64 {
        let (m1, m2) = (self.m1 + need.slope, self.m2);
        if !(m1.is_finite() && m2.is_finite()) {
            return f64::INFINITY;
        }
        // Each tangent within `tilt` of the curve's own: no bound where that takes much of
        // the angle.
        let angle = match need.angle {
            Some(a) if need.slope > 0.0 => {
                let Some(tilt) = tilt(need, a, self.least_speed) else {
                    return f64::INFINITY;
                };
                Some(a - 2.0 * tilt)
            }
            a => a,
        };
        let h = self.hi - self.lo;
        if self.kink > 0.0 {
            let most = need.face_len.min(need.edge_length.unwrap_or(f64::INFINITY));
            let one = sag(m2, self.kink, h) <= need.chord
                && h * m1 <= most
                && angle.is_none_or(|a| self.turn <= a);
            return if one { 1.0 } else { f64::INFINITY };
        }
        // A tangent turns by at most `|C''| / |C'|` per unit of parameter; where the speed
        // may vanish, the whole interval turns by at most `turn`, so any one segment does.
        let turn = |limit: f64| {
            if m2 == 0.0 || self.turn <= limit {
                0.0
            } else if self.least_speed > 0.0 {
                h * self.rate / limit
            } else if self.turn <= limit {
                0.0
            } else {
                f64::INFINITY
            }
        };
        let mut k = h * sqrt(m2 / (8.0 * need.chord));
        k = k.max(h * m1 / need.face_len);
        if let Some(l) = need.edge_length {
            k = k.max(h * m1 / l);
        }
        if let Some(angle) = angle {
            k = k.max(turn(angle));
        }
        k
    }

    /// Whether no piece of the interval can have a count: the tilt of a merged curve's
    /// tangents ([`Need::slope`]) takes too much of the angle even at the curve's greatest
    /// speed here, `m1`, which bounds every piece's least speed from above (PF2649).
    fn tilt_bars(&self, need: &Need) -> bool {
        match need.angle {
            Some(a) if need.slope > 0.0 => tilt(need, a, self.m1).is_none(),
            _ => false,
        }
    }

    /// The most the tangent turns over the whole interval: `h M2 / m1` where the speed is
    /// bounded away from zero, else [`Self::turn`].
    fn whole_turn(&self) -> f64 {
        if self.kink > 0.0 {
            self.turn
        } else if self.m2 == 0.0 {
            0.0
        } else if self.least_speed > 0.0 {
            ((self.hi - self.lo) * self.rate).min(self.turn)
        } else {
            self.turn
        }
    }

    /// `self` and the next interval `o` as one. Their turns add where the tangent at the
    /// shared parameter is defined (one side's speed bounded away from zero, and `C'`
    /// continuous inside a knot span); two sides that may both stop there could meet at a
    /// cusp, so their join has no turn.
    fn join(self, o: Self) -> Self {
        let turn = if self.least_speed > 0.0 || o.least_speed > 0.0 {
            self.whole_turn() + o.whole_turn()
        } else {
            f64::INFINITY
        };
        Self {
            lo: self.lo,
            hi: o.hi,
            m1: self.m1.max(o.m1),
            least_speed: self.least_speed.min(o.least_speed),
            m2: self.m2.max(o.m2),
            rate: self.rate.max(o.rate),
            turn,
            kink: 0.0,
        }
    }
}

/// The ends of a NURBS curve's domain where `C'` is exactly zero: a clamped end (`p` equal
/// knots) whose first two control points are the same to the bit, since there
/// `C'(U_p) = p (w_1 / w_0) (P_1 − P_0) / (U_{p+1} − U_1)` (and its mirror at the end).
#[derive(Debug, Clone, Copy)]
struct Still {
    start: Option<f64>,
    end: Option<f64>,
}

impl Still {
    fn of(curve: &NurbsCurve<3>) -> Self {
        let p = curve.degree();
        let (k, pts) = (curve.knots(), curve.points());
        let n = pts.len();
        // `p` equal knots where the derivative's own clamping needs them: `U_1..=U_p` at the
        // start, `U_n..U_{n+p}` at the end.
        let clamped = |run: Option<&[f64]>| {
            let run = run?;
            let first = *run.first()?;
            run.iter().all(|&u| u == first).then_some(first)
        };
        let still = |pair: Option<&[[f64; 3]]>| matches!(pair, Some([a, b]) if a == b);
        Self {
            start: clamped(k.get(1..=p)).filter(|_| still(pts.get(..2))),
            end: clamped(k.get(n..n + p)).filter(|_| still(pts.get(n.saturating_sub(2)..))),
        }
    }

    /// Whether `C'` is exactly zero at `t`.
    fn at(self, t: f64) -> bool {
        self.start == Some(t) || self.end == Some(t)
    }
}

/// Each Bezier span of a NURBS curve and the most two of its tangents turn apart (PF1807).
/// With positive weights a rational Bezier span's derivative is a combination with
/// coefficients at least 0 of its control legs `P_j - P_i`, `i < j` (Floater, 1992), so every
/// tangent of the span, and of any piece of it, lies in their cone. Inside the circular cone
/// about the sum of the legs' directions whose half-angle `a` reaches the farthest leg,
/// convex where `a` is under a right angle, two tangents are at most `2 a` apart. A span with
/// a weight not above 0 or a wider cone has none (infinite).
struct Fans {
    /// Each span's `(lo, hi, fan)`.
    spans: Vec<(f64, f64, f64)>,
}

impl Fans {
    fn of(curve: &NurbsCurve<3>) -> Self {
        let mut breaks: Vec<f64> = Vec::new();
        let (lo, hi) = (curve.domain().min(), curve.domain().max());
        for &k in curve.knots() {
            if k >= lo && k <= hi && breaks.last().is_none_or(|&b| k > b) {
                breaks.push(k);
            }
        }
        let spans = scx_nurbs::bezier::bezier_spans(curve).unwrap_or_default();
        if spans.len() + 1 != breaks.len() {
            return Self { spans: Vec::new() };
        }
        let spans = spans
            .iter()
            .zip(breaks.windows(2))
            .filter_map(|(span, w)| match w {
                &[a, b] => Some((a, b, legs_fan(span))),
                _ => None,
            })
            .collect();
        Self { spans }
    }

    /// The fan of the span holding `[lo, hi]`, infinite where none does.
    fn over(&self, lo: f64, hi: f64) -> f64 {
        self.spans
            .iter()
            .find(|&&(a, b, _)| a <= lo && hi <= b)
            .map_or(f64::INFINITY, |s| s.2)
    }
}

/// [`Fans`] of one span's homogeneous control points.
fn legs_fan(span: &[([f64; 3], f64)]) -> f64 {
    let positive = |x: f64| x.partial_cmp(&0.0) == Some(core::cmp::Ordering::Greater);
    if !span.iter().all(|&(_, w)| positive(w)) {
        return f64::INFINITY;
    }
    let points: Vec<Point3> = span
        .iter()
        .map(|&([x, y, z], w)| Point3::new(x / w, y / w, z / w))
        .collect();
    let mut legs = Vec::new();
    for (i, p) in points.iter().enumerate() {
        for q in points.iter().skip(i + 1) {
            let d = *q - *p;
            let l = d.length();
            if l > 0.0 {
                legs.push(d * (1.0 / l));
            }
        }
    }
    let sum = legs
        .iter()
        .fold(scx_num::vector3d::Vec3::ZERO, |acc, &d| acc + d);
    if !positive(sum.length()) {
        return f64::INFINITY;
    }
    let mut most: f64 = 0.0;
    for d in &legs {
        most = most.max(atan2(sum.cross(*d).length(), sum.dot(*d)));
    }
    // Each leg's direction and the angle to it are rounded within far less than this margin.
    let a = most * (1.0 + 64.0 * f64::EPSILON) + 1e-12;
    if a < HALF_PI { 2.0 * a } else { f64::INFINITY }
}

/// The most two tangents turn apart over an interval with a [`Still`] end `t0`, from the box
/// `d2` enclosing `C''` over it: `C'(t) = (t − t0) m(t)`, `m(t)` the mean of `C''` over
/// `[t0, t]` (`C'(t0) = 0`), so in the box; a box clear of the origin puts every tangent's
/// direction (up to one sign over the interval) within `asin(ρ / |c|)` of its centre `c`,
/// `ρ` its half-diagonal. Infinite where the box holds the origin.
fn fan_of(d2: [Ivl; 3]) -> f64 {
    let mut c2 = 0.0;
    let mut r2 = 0.0;
    for x in d2 {
        let c = x.mid();
        let r = round_up((x.hi - c).max(c - x.lo));
        c2 += c * c;
        r2 += r * r;
    }
    // Sums of squares rounded each way, by twice each step's error.
    let (c2, r2) = (round_down(round_down(c2)), round_up(round_up(r2)));
    if !(r2 < c2 && c2.is_finite()) {
        return f64::INFINITY;
    }
    2.0 * asin(round_up(sqrt(round_up(r2 / c2)))) * (1.0 + 16.0 * f64::EPSILON)
}

/// Enclosures of `C'` and `C''` over `[lo, hi]`, inside one knot span: the basis form's, met
/// with the centred forms `C^(k)(m) + C^(k+1)(u) (u - m)` about the middle `m` (the mean value
/// theorem, coordinate by coordinate; the curve is smooth inside a span). The basis form's
/// width shrinks only like the interval with a large constant (each basis term's width times
/// its control point), so on a short piece of a rational arc's span it bounded `|C''|` at
/// about 20 times its most (PF1784); the centred one's width is the interval's times the
/// third derivative's.
fn centred_jet(curve: &NurbsCurve<3>, lo: f64, hi: f64) -> ([Ivl; 3], [Ivl; 3]) {
    let u = Ivl::new(lo, hi);
    let (_, [d1, d2, d3]) = curve.jet_over::<Ivl, 3>(u, Approach::Above);
    let m = 0.5 * lo + 0.5 * hi;
    if !(lo < m && m < hi) {
        return (d1, d2);
    }
    let (_, [e1, e2]) = curve.jet_over::<Ivl, 2>(Ivl::from(m), Approach::Above);
    let dt = u - Ivl::from(m);
    // The two enclosures' common part where they meet; the basis form's alone otherwise (a
    // NaN or an empty meet: never narrower than what holds).
    let meet = |a: Ivl, b: Ivl| {
        let (l, h) = (a.lo.max(b.lo), a.hi.min(b.hi));
        if l <= h { Ivl::new(l, h) } else { a }
    };
    let centred = |d: [Ivl; 3], e: [Ivl; 3], next: [Ivl; 3]| {
        let mut out = d;
        for ((o, e), n) in out.iter_mut().zip(e).zip(next) {
            *o = meet(*o, e + n * dt);
        }
        out
    };
    (centred(d1, e1, d2), centred(d2, e2, d3))
}

/// One enclosure, charged one unit.
fn enclose(
    curve: &NurbsCurve<3>,
    still: Still,
    span_fan: f64,
    lo: f64,
    hi: f64,
    budget: &mut Budget,
) -> Result<Bound, TessError> {
    budget.charge(1)?;
    // A rational piece with no still end: the numerators' Bernstein hulls (PF1809), which
    // close on the span's own values as the piece shrinks (the interval quotient rule's
    // enclosures of a short rational piece stay many times wide), where they bound the speed
    // away from 0. The centred enclosures below are read where they do not (a still end's fan
    // needs the box of `C''`), and for a polynomial piece, whose centred enclosures are close.
    let ends_still = still.at(lo) || still.at(hi);
    let hull = if curve.is_rational() {
        curve.piece_bounds(lo, hi)
    } else {
        None
    };
    if !ends_still
        && let Some(b) = hull
        && b.speed.lo > 0.0
    {
        let least_speed = b.speed.lo;
        return Ok(Bound {
            lo,
            hi,
            m1: b.speed.hi,
            least_speed,
            m2: b.bend,
            rate: b
                .turn_rate
                .min(b.bend / least_speed * (1.0 + 8.0 * f64::EPSILON)),
            turn: span_fan,
            kink: 0.0,
        });
    }
    let (d1, d2) = centred_jet(curve, lo, hi);
    let speed = scx_num::vector3d::Vec3::new(d1[0], d1[1], d1[2]).norm();
    let bend = scx_num::vector3d::Vec3::new(d2[0], d2[1], d2[2]).norm();
    let nan_to_inf = |x: f64| if x.is_nan() { f64::INFINITY } else { x };
    let least_speed = if speed.lo > 0.0 { speed.lo } else { 0.0 };
    // The unit tangent `T = C' / |C'|` has `T' = (C'' - (C''.T) T) / |C'|`, of length
    // `|C' x C''| / |C'|²`: per unit of parameter it turns at most that, and at most
    // `|C''| / |C'|`, which also counts the change of speed (PF1784).
    let rate = if least_speed > 0.0 {
        let cross = scx_num::vector3d::Vec3::new(
            d1[1] * d2[2] - d1[2] * d2[1],
            d1[2] * d2[0] - d1[0] * d2[2],
            d1[0] * d2[1] - d1[1] * d2[0],
        )
        .norm();
        let by_cross = nan_to_inf(cross.hi) / (least_speed * least_speed);
        let by_bend = nan_to_inf(bend.hi) / least_speed;
        by_cross.min(by_bend) * (1.0 + 8.0 * f64::EPSILON)
    } else {
        f64::INFINITY
    };
    let turn = if least_speed == 0.0 && ends_still {
        fan_of(d2).min(span_fan)
    } else {
        span_fan
    };
    let mut out = Bound {
        lo,
        hi,
        m1: nan_to_inf(speed.hi),
        least_speed,
        m2: nan_to_inf(bend.hi),
        rate,
        turn,
        kink: 0.0,
    };
    // Each bound the less of the two where the hulls hold too.
    if let Some(b) = hull {
        out.m1 = out.m1.min(b.speed.hi);
        out.m2 = out.m2.min(b.bend);
        out.least_speed = out.least_speed.max(b.speed.lo);
        out.rate = if out.least_speed > 0.0 {
            let by_bend = out.m2 / out.least_speed * (1.0 + 8.0 * f64::EPSILON);
            out.rate.min(b.turn_rate).min(by_bend)
        } else {
            f64::INFINITY
        };
    }
    Ok(out)
}

/// `own` as leaves: bisected while its halves need clearly fewer segments, down to
/// [`MAX_DEPTH`], and not once it is [`LEAF`] segments or less wide.
fn grow(
    curve: &NurbsCurve<3>,
    still: Still,
    fan: f64,
    own: Bound,
    need: &Need,
    depth: u32,
    budget: &mut Budget,
) -> Result<Vec<Bound>, TessError> {
    let raw = own.raw(need);
    let mid = 0.5 * (own.lo + own.hi);
    // no half can do better where the merged curve's tilt bars every piece (PF2649)
    if depth == MAX_DEPTH || raw <= LEAF || !(own.lo < mid && mid < own.hi) || own.tilt_bars(need) {
        return Ok(vec![own]);
    }
    let left = enclose(curve, still, fan, own.lo, mid, budget)?;
    let right = enclose(curve, still, fan, mid, own.hi, budget)?;
    // An infinite own count always splits; a finite one only for a clear gain (an infinite
    // half keeps the parent). `raw` is never NaN: its enclosures are finite or it is
    // infinite.
    if raw.is_finite() && left.raw(need) + right.raw(need) >= GAIN * raw {
        return Ok(vec![own]);
    }
    let mut leaves = grow(curve, still, fan, left, need, depth + 1, budget)?;
    leaves.extend(grow(curve, still, fan, right, need, depth + 1, budget)?);
    Ok(leaves)
}

/// Adjacent leaves joined, left to right, while the joined run needs no more segments than
/// the run and the next leaf apart.
fn merge(leaves: Vec<Bound>, need: &Need) -> Vec<Bound> {
    let mut runs: Vec<Bound> = Vec::with_capacity(leaves.len());
    for leaf in leaves {
        match runs.last_mut() {
            Some(run) => {
                let joined = run.join(leaf);
                if joined.raw(need).ceil() <= run.raw(need).ceil() + leaf.raw(need).ceil() {
                    *run = joined;
                } else {
                    runs.push(leaf);
                }
            }
            None => runs.push(leaf),
        }
    }
    runs
}

/// Runs of neighbouring knot spans joined, left to right, while the joined run is one segment
/// inside every bound ([`sag`]): only runs of one segment each are tried, so a curve bent
/// enough to need more inside its spans keeps the samples it had.
fn across(
    curve: &NurbsCurve<3>,
    runs: Vec<Bound>,
    need: &Need,
    budget: &mut Budget,
) -> Result<Vec<Bound>, TessError> {
    let mut out: Vec<Bound> = Vec::with_capacity(runs.len());
    for next in runs {
        if let Some(run) = out.last_mut()
            && run.raw(need) <= 1.0
            && next.raw(need) <= 1.0
            && let Some(joined) = over_knot(curve, *run, next, need, budget)?
        {
            *run = joined;
        } else {
            out.push(next);
        }
    }
    Ok(out)
}

/// `a` and the next run `b` as one segment across the parameter they share, or `None` where
/// the bounds do not hold it. The jump of `C'` there is the largest the enclosures of its two
/// one-sided values allow, so a jump that is zero only to rounding is charged its rounding,
/// and the corner is at most `asin(|J| / |C'|)` (the far tangent's line passes `|J|` or less
/// from the near tangent's tip).
fn over_knot(
    curve: &NurbsCurve<3>,
    a: Bound,
    b: Bound,
    need: &Need,
    budget: &mut Budget,
) -> Result<Option<Bound>, TessError> {
    let most = need.face_len.min(need.edge_length.unwrap_or(f64::INFINITY));
    let (h, m1, m2) = (b.hi - a.lo, a.m1.max(b.m1), a.m2.max(b.m2));
    // what the jump can only add to
    if sag(m2, a.kink + b.kink, h) > need.chord || h * m1 > most {
        return Ok(None);
    }
    budget.charge(2)?;
    let k = Ivl::from(b.lo);
    let side = |s| {
        let (_, [[x, y, z]]) = curve.jet_over::<Ivl, 1>(k, s);
        scx_num::vector3d::Vec3::new(x, y, z)
    };
    let (below, above) = (side(Approach::Below), side(Approach::Above));
    let jump = (above - below).norm().hi;
    let speed = below.norm().lo.max(above.norm().lo);
    let corner = if jump < speed {
        asin(round_up(jump / speed).min(1.0)) * ROUNDING
    } else {
        f64::INFINITY
    };
    if corner > need.angle.unwrap_or(CORNER) {
        return Ok(None);
    }
    let joined = Bound {
        // a jump of exactly zero still marks the run as one over a knot
        kink: round_up(a.kink + b.kink + jump).max(f64::MIN_POSITIVE),
        turn: a.whole_turn() + b.whole_turn() + corner,
        ..a.join(b)
    };
    Ok((joined.raw(need) <= 1.0).then_some(joined))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use std::sync::Arc;

    use scx_curve::{Circle, Ellipse, Hyperbola, Parabola};
    use scx_num::fmath::{atan2, cos, cosh, sinh};
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::{PI, TWO_PI};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;

    use super::*;

    const R2: f64 = core::f64::consts::FRAC_1_SQRT_2;

    fn id() -> EdgeId {
        EdgeId::from_raw(0)
    }

    #[test]
    fn a_spans_control_legs_bound_its_tangents_turn() {
        // A quarter circle as one rational quadratic span (homogeneous points): its tangent
        // turns 90 degrees, and its legs' cone gives that and no more.
        let quarter = [
            ([1.0, 0.0, 0.0], 1.0),
            ([R2, R2, 0.0], R2),
            ([0.0, 1.0, 0.0], 1.0),
        ];
        let fan = legs_fan(&quarter);
        assert!((HALF_PI..=HALF_PI * (1.0 + 1e-9)).contains(&fan), "{fan}");
        // A straight span turns not at all, a repeated point included.
        let line = [([0.0; 3], 1.0), ([0.0; 3], 1.0), ([1.0, 2.0, 3.0], 1.0)];
        assert!(legs_fan(&line) < 1e-9);
        // A half circle with its middle point at infinity (weight 0): no cone is claimed.
        let half = [
            ([1.0, 0.0, 0.0], 1.0),
            ([0.0, 1.0, 0.0], 0.0),
            ([-1.0, 0.0, 0.0], 1.0),
        ];
        assert!(legs_fan(&half).is_infinite());
    }

    fn need(chord: f64, least: u64) -> Need {
        Need {
            chord,
            angle: None,
            floor: 0.0,
            edge_length: None,
            slope: 0.0,
            face_len: f64::INFINITY,
            param_steps: Vec::new(),
            breaks: Vec::new(),
            least,
            zone: 0.0,
        }
    }

    fn frame() -> Frame {
        Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(1.0, 0.2, 0.1),
        )
        .unwrap()
    }

    fn circle(r: f64) -> Curve {
        Curve::Circle(Circle::new(frame(), Length::from_mm(r), Sense::Forward).unwrap())
    }

    fn run(curve: &Curve, lo: f64, hi: f64, need: &Need) -> Result<EdgeSamples, TessError> {
        samples(id(), curve, lo, hi, need, &mut Budget::unlimited())
    }

    /// The polyline through the curve's ends and `s`.
    fn polyline(curve: &Curve, lo: f64, hi: f64, s: &EdgeSamples) -> Vec<Point3> {
        let mut p = vec![curve.point(lo)];
        p.extend_from_slice(s.points());
        p.push(curve.point(hi));
        p
    }

    /// The largest distance from the circle of radius `r` about `o` to a polyline in its
    /// plane, each way: for a chord of a circle, its midpoint's radial gap (exact).
    fn circle_gap(o: Point3, r: f64, poly: &[Point3]) -> f64 {
        poly.windows(2)
            .map(|w| {
                let m = Point3::new(
                    0.5 * (w[0].x + w[1].x),
                    0.5 * (w[0].y + w[1].y),
                    0.5 * (w[0].z + w[1].z),
                );
                r - m.distance(o)
            })
            .fold(0.0, f64::max)
    }

    fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
        let ab = b - a;
        let t = ((p - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
        p.distance(a + ab * t)
    }

    /// The largest distance from the curve over each segment's parameter span to that
    /// segment, by `k` samples per segment: a lower estimate of the true gap, which the
    /// proved bound must not be below.
    fn sampled_gap(curve: &Curve, lo: f64, hi: f64, s: &EdgeSamples, k: usize) -> f64 {
        let mut ts = vec![lo];
        ts.extend_from_slice(s.params());
        ts.push(hi);
        ts.windows(2)
            .map(|w| {
                let (a, b) = (curve.point(w[0]), curve.point(w[1]));
                (1..k)
                    .map(|j| {
                        let t = w[0] + (w[1] - w[0]) * (j as f64 / k as f64);
                        segment_distance(curve.point(t), a, b)
                    })
                    .fold(0.0, f64::max)
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn circle_counts_hold_the_chord_and_one_fewer_would_not() {
        for r in [0.5, 1.0, 10.0, 1000.0] {
            for c in [1e-4, 1e-3, 0.01, 0.1] {
                for span in [PI / 3.0, PI, TWO_PI] {
                    let curve = circle(r);
                    let s = run(&curve, 0.25, 0.25 + span, &need(c, 2)).unwrap();
                    let n = s.segments();
                    let h = span / n as f64;
                    let truth = 2.0 * r * sin(h / 4.0) * sin(h / 4.0);
                    assert_eq!(s.chord().mm(), truth);
                    assert!(truth <= c, "r {r} c {c}: {truth}");
                    let gap = circle_gap(
                        frame().origin(),
                        r,
                        &polyline(&curve, 0.25, 0.25 + span, &s),
                    );
                    assert!(gap <= c * (1.0 + 1e-9) + 1e-12, "r {r} c {c}: gap {gap}");
                    // Minimal: one fewer segment misses the chord, unless a floor set the count.
                    let fewer = span / (n - 1) as f64;
                    let floor = n <= 2 || fewer > HALF_PI * (1.0 + 1e-12);
                    if !floor {
                        let s1 = sin(fewer / 4.0);
                        assert!(
                            2.0 * r * s1 * s1 > c,
                            "r {r} c {c} span {span}: {n} not least"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn a_circle_segment_turns_at_most_a_quarter() {
        let s = run(&circle(1.0), 0.0, TWO_PI, &need(10.0, 3)).unwrap();
        assert_eq!(s.segments(), 4);
        let s = run(&circle(1.0), 0.0, 0.1, &need(10.0, 2)).unwrap();
        assert_eq!(s.segments(), 2);
    }

    #[test]
    fn angle_and_length_bounds_refine_a_circle() {
        let mut n = need(1.0, 2);
        n.angle = Some(0.1);
        assert_eq!(run(&circle(5.0), 0.0, 1.0, &n).unwrap().segments(), 10);
        let mut n = need(1.0, 2);
        n.edge_length = Some(0.5);
        assert_eq!(run(&circle(5.0), 0.0, 1.0, &n).unwrap().segments(), 10);
    }

    #[test]
    fn ellipse_counts_hold_the_chord() {
        for (x, y) in [(5.0, 2.0), (2.0, 5.0), (30.0, 1.0)] {
            let curve = Curve::Ellipse(
                Ellipse::new(
                    frame(),
                    Length::from_mm(x),
                    Length::from_mm(y),
                    Sense::Forward,
                )
                .unwrap(),
            );
            for c in [1e-3, 0.01] {
                let s = run(&curve, 0.0, TWO_PI, &need(c, 3)).unwrap();
                let gap = sampled_gap(&curve, 0.0, TWO_PI, &s, 64);
                assert!(gap <= s.chord().mm() * (1.0 + 1e-9), "{x}x{y} c {c}: {gap}");
                assert!(s.chord().mm() <= c);
                // The bound is the circle of the major radius: tight within the sampling.
                assert!(gap >= 0.5 * s.chord().mm(), "{x}x{y} c {c}: {gap} slack");
            }
        }
    }

    fn rational_circle(r: f64) -> Curve {
        let k = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let p = [
            [r, 0.0],
            [r, r],
            [0.0, r],
            [-r, r],
            [-r, 0.0],
            [-r, -r],
            [0.0, -r],
            [r, -r],
            [r, 0.0],
        ]
        .map(|[x, y]| [x, y, 0.0])
        .to_vec();
        let w = vec![1.0, R2, 1.0, R2, 1.0, R2, 1.0, R2, 1.0];
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, k).unwrap(), p, Some(w)).unwrap(),
        ))
    }

    #[test]
    fn a_rational_circle_holds_the_chord_against_the_exact_circle() {
        for r in [1.0, 10.0, 100.0] {
            for c in [1e-3, 0.01] {
                let curve = rational_circle(r);
                let s = run(&curve, 0.0, 4.0, &need(c, 3)).unwrap();
                assert!(s.chord().mm() <= c);
                let gap = circle_gap(Point3::ORIGIN, r, &polyline(&curve, 0.0, 4.0, &s));
                assert!(gap <= s.chord().mm() * (1.0 + 1e-9), "r {r} c {c}: {gap}");
                let exact = run(&circle(r), 0.0, TWO_PI, &need(c, 3)).unwrap();
                // The enclosure's overhead against the closed form: `|C''|` holds the
                // parametrisation's own acceleration, not only the curvature (1.2 to 2.1
                // measured, 72 §14.15).
                let ratio = s.segments() as f64 / exact.segments() as f64;
                assert!(
                    ratio < 2.5,
                    "r {r} c {c}: {} vs {}",
                    s.segments(),
                    exact.segments()
                );
            }
        }
    }

    /// A circle of radius `r` as `n` rational quadratic arcs, each its own span between
    /// double knots (a section curve's shape: many short arcs).
    fn arcs_circle(r: f64, n: u32) -> Curve {
        let h = TWO_PI / f64::from(n);
        let mut k = vec![0.0; 3];
        let (mut p, mut w) = (Vec::new(), Vec::new());
        for i in 0..n {
            let a = h * f64::from(i);
            let m = a + 0.5 * h;
            let far = r / cos(0.5 * h);
            p.push([r * cos(a), r * sin(a), 0.0]);
            p.push([far * cos(m), far * sin(m), 0.0]);
            w.extend([1.0, cos(0.5 * h)]);
            if i + 1 < n {
                k.extend([f64::from(i + 1); 2]);
            }
        }
        p.push([r, 0.0, 0.0]);
        w.push(1.0);
        k.extend([f64::from(n); 3]);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, k).unwrap(), p, Some(w)).unwrap(),
        ))
    }

    /// PF1784, PF1807: under an angle bound a circle of many short rational arcs holds the
    /// chord and the angle, and its count is well under the basis form's: over a short piece
    /// of a span that enclosure of `|C''|` is many times its most, and each span's tangents
    /// lie in its control legs' cone.
    #[test]
    fn a_circle_of_short_rational_arcs_under_an_angle_is_counted_near_its_turn() {
        let angle = 20f64.to_radians();
        for (r, n) in [(1.0, 64_u32), (5.0, 256), (100.0, 128)] {
            let curve = arcs_circle(r, n);
            let Curve::Nurbs(c) = &curve else {
                panic!("nurbs")
            };
            let mut nd = need(r, 3);
            nd.angle = Some(angle);
            let s = run(&curve, 0.0, f64::from(n), &nd).unwrap();
            let gap = circle_gap(Point3::ORIGIN, r, &polyline(&curve, 0.0, f64::from(n), &s));
            assert!(gap <= s.chord().mm() * (1.0 + 1e-9), "r {r}: {gap}");
            let turn = sampled_turn(c, 0.0, f64::from(n), &s);
            assert!(turn <= angle, "r {r}: {turn} over {}", s.segments());
            // Each short arc turns 360/n degrees, far under the angle: its control legs'
            // cone holds every tangent of it (PF1807), and the angle asks no cut. The chord
            // still takes a few a span, as a rational span's `|C''|` enclosure stays loose
            // (PF1809). The basis form alone asked for 14 a span here, the turning rate on
            // centred enclosures about 5.4.
            assert!(
                s.segments() <= 4 * n as usize,
                "r {r}: {} segments over {n} arcs",
                s.segments()
            );
        }
    }

    fn cubic() -> Curve {
        let k = vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0];
        let p = vec![
            [0.0, 0.0, 0.0],
            [3.0, 5.0, 1.0],
            [6.0, -4.0, 2.0],
            [9.0, 2.0, -1.0],
            [12.0, 0.0, 0.0],
        ];
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, k).unwrap(), p, None).unwrap(),
        ))
    }

    #[test]
    fn a_cubic_holds_the_chord_by_dense_sampling() {
        let curve = cubic();
        for c in [1e-3, 0.01, 0.1] {
            let s = run(&curve, 0.0, 1.0, &need(c, 2)).unwrap();
            assert!(s.chord().mm() <= c);
            let gap = sampled_gap(&curve, 0.0, 1.0, &s, 64);
            assert!(gap <= s.chord().mm() * (1.0 + 1e-9), "c {c}: {gap}");
            // The interior knot is a sample.
            assert!(s.params().contains(&0.4));
            assert!(s.params().windows(2).all(|w| w[0] < w[1]));
        }
    }

    /// The polyline through `p`, each leg one unit of parameter.
    fn legs(p: Vec<[f64; 3]>) -> Curve {
        let n = p.len() - 1;
        let mut k: Vec<f64> = (0..=n).map(|i| i as f64).collect();
        k.insert(0, 0.0);
        k.push(n as f64);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(1, k).unwrap(), p, None).unwrap(),
        ))
    }

    /// The knots a segment runs over, as the corners the polyline turns at, may be many: the
    /// chord holds by dense sampling with each corner a sample of it, and the count is the
    /// arc's, not the knots' (row PF728).
    #[test]
    fn a_segment_over_many_knots_holds_the_chord() {
        let (r, n) = (10.0, 400);
        let on = |i: i32| {
            let (s, c) = scx_num::fmath::sin_cos(2.0 * f64::from(i) / f64::from(n));
            [r * c, r * s, 0.0]
        };
        let curve = legs((0..=n).map(on).collect());
        for c in [1e-3, 0.01, 0.1] {
            let s = run(&curve, 0.0, f64::from(n), &need(c, 2)).unwrap();
            assert!(s.chord().mm() <= c);
            let gap = sampled_gap(&curve, 0.0, f64::from(n), &s, 840);
            assert!(gap <= s.chord().mm() * (1.0 + 1e-9), "c {c}: {gap}");
            // an arc's own count, and the room the corners' sum leaves (a factor sqrt 2)
            let arc = 2.0 / sqrt(8.0 * c / r);
            assert!(s.segments() as f64 <= 1.6 * arc + 2.0, "{}", s.segments());
        }
        // an angle a segment may turn by is held over the corners too
        let turn = Need {
            angle: Some(0.021),
            ..need(1.0, 2)
        };
        let s = run(&curve, 0.0, f64::from(n), &turn).unwrap();
        let mut ts = vec![0.0];
        ts.extend_from_slice(s.params());
        ts.push(f64::from(n));
        // k legs turn at k - 1 corners of 0.005 each
        assert!(
            ts.windows(2).all(|w| w[1] - w[0] <= 5.0),
            "{:?}",
            s.params()
        );
    }

    /// A corner sharper than [`CORNER`], or than the angle asked, is a sample at any chord.
    #[test]
    fn a_real_corner_stays_a_sample() {
        let bent = |turn: f64| {
            let (s, c) = scx_num::fmath::sin_cos(turn);
            legs(vec![
                [0.0; 3],
                [1e-3, 0.0, 0.0],
                [1e-3 * (1.0 + c), 1e-3 * s, 0.0],
            ])
        };
        let at = |turn: f64, angle: Option<f64>| {
            let need = Need {
                angle,
                ..need(1.0, 1)
            };
            run(&bent(turn), 0.0, 2.0, &need).unwrap().params().to_vec()
        };
        assert_eq!(at(0.11, None), [1.0]);
        assert_eq!(at(3.0, None), [1.0]);
        assert!(at(0.09, None).is_empty());
        assert_eq!(at(0.09, Some(0.08)), [1.0]);
        assert!(at(0.11, Some(0.12)).is_empty());
    }

    /// Two legs on one line whose difference is zero only to rounding: the knot goes, and its
    /// jump is charged what the enclosures of the two derivatives leave open, not zero.
    #[test]
    fn a_jump_of_rounding_is_charged() {
        let line = legs(vec![[0.0; 3], [0.1, 0.7, -0.3], [0.2, 1.4, -0.6]]);
        let s = run(&line, 0.0, 2.0, &need(1e-3, 1)).unwrap();
        assert!(s.params().is_empty());
        let chord = s.chord().mm();
        assert!(chord > 0.0 && chord < 1e-14, "{chord:e}");
    }

    /// A closed cubic: a hexagon of control points, the first repeated as the last, so the
    /// curve leaves and returns to one point with a corner of its own there.
    fn closed_cubic() -> Curve {
        let k = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
        let p = vec![
            [10.0, 0.0, 0.0],
            [5.0, 8.0, 1.0],
            [-5.0, 8.0, 0.0],
            [-10.0, 0.0, -1.0],
            [-5.0, -8.0, 0.0],
            [5.0, -8.0, 2.0],
            [10.0, 0.0, 0.0],
        ];
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, k).unwrap(), p, None).unwrap(),
        ))
    }

    /// The pin's closed-spline tests (`a_closed_curve_starts_from_four_segments`, a closed
    /// curve's points close on themselves and sag within tolerance across the seam), stated on
    /// the exact curve: the polyline of a closed edge starts and ends on one point, however
    /// coarse the chord it still has the segments of a polygon with area, and every segment,
    /// the first and last at the seam among them, stays within the stated chord of its arc.
    #[test]
    fn a_closed_spline_holds_the_chord_across_its_seam() {
        let curve = closed_cubic();
        assert_eq!(curve.point(0.0), curve.point(4.0));
        // A chord past the curve's size: the floor of three segments, a polygon with area.
        let coarse = run(&curve, 0.0, 4.0, &need(100.0, 3)).unwrap();
        assert!(coarse.segments() >= 3, "{} segments", coarse.segments());
        for c in [0.5, 0.05, 0.005] {
            let s = run(&curve, 0.0, 4.0, &need(c, 3)).unwrap();
            assert!(s.chord().mm() <= c);
            let poly = polyline(&curve, 0.0, 4.0, &s);
            assert_eq!(poly.first(), poly.last(), "the polyline closes on itself");
            let gap = sampled_gap(&curve, 0.0, 4.0, &s, 64);
            assert!(gap <= s.chord().mm() * (1.0 + 1e-9), "c {c}: {gap}");
            // Each of the interior knots is a sample, so no segment spans a corner of the
            // parametrisation.
            for k in [1.0, 2.0, 3.0] {
                assert!(s.params().contains(&k), "knot {k} missing at {c}");
            }
        }
    }

    /// A spline whose control points lie on one line is that line: no chord, however fine,
    /// asks for more segments than the floor, and every sample lies on the line (the pin
    /// samples it as one chord; the floor here is two segments, a count, not a sag).
    #[test]
    fn a_straight_spline_needs_no_more_however_fine_the_chord() {
        let k = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let p = vec![[0.0; 3], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
        let line = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, k).unwrap(), p, None).unwrap(),
        ));
        let counts: Vec<usize> = [0.1, 1e-3, 1e-9]
            .iter()
            .map(|&c| {
                let s = run(&line, 0.0, 1.0, &need(c, 2)).unwrap();
                assert!(sampled_gap(&line, 0.0, 1.0, &s, 16) <= 1e-12, "chord {c}");
                s.segments()
            })
            .collect();
        assert!(
            counts.windows(2).all(|w| w[0] == w[1]) && counts[0] <= 2,
            "{counts:?}"
        );
    }

    fn planar_cubic(p: [[f64; 2]; 4]) -> (Curve, Arc<NurbsCurve<3>>) {
        let k = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let pts = p.iter().map(|q| [q[0], q[1], 0.0]).collect();
        let n = Arc::new(NurbsCurve::new(KnotVector::new(3, k).unwrap(), pts, None).unwrap());
        (Curve::Nurbs(Arc::clone(&n)), n)
    }

    /// The most two tangents of one segment turn apart, by dense sampling of `C'` (a
    /// still end's direction taken just inside it).
    fn sampled_turn(n: &NurbsCurve<3>, lo: f64, hi: f64, s: &EdgeSamples) -> f64 {
        let mut ts = vec![lo];
        ts.extend_from_slice(s.params());
        ts.push(hi);
        let mut most: f64 = 0.0;
        for w in ts.windows(2) {
            let dirs: Vec<(f64, f64)> = (0..=16)
                .map(|i| {
                    let t = w[0] + (w[1] - w[0]) * f64::from(i) / 16.0;
                    let t = t.clamp(lo + 1e-12, hi - 1e-12);
                    let [_, d] = n.derivs::<2>(t, Approach::Above).unwrap();
                    (d[0], d[1])
                })
                .collect();
            for (i, a) in dirs.iter().enumerate() {
                for b in &dirs[i + 1..] {
                    most = most.max(atan2(a.0 * b.1 - a.1 * b.0, a.0 * b.0 + a.1 * b.1).abs());
                }
            }
        }
        most
    }

    #[test]
    fn a_stationary_nurbs_end_bounds_the_chord_and_a_turn() {
        // A cubic whose speed vanishes at its start (`P0 = P1`): the chord's `M2` needs no
        // speed; the turn near the start is the cone of `C''` there, since `C'(0) = 0`.
        let (curve, n) = planar_cubic([[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]);
        let s = run(&curve, 0.0, 1.0, &need(0.01, 2)).unwrap();
        assert!(sampled_gap(&curve, 0.0, 1.0, &s, 64) <= s.chord().mm() * (1.0 + 1e-9));
        for angle in [0.5, 0.2, 0.05] {
            let mut nd = need(0.01, 2);
            nd.angle = Some(angle);
            let s = run(&curve, 0.0, 1.0, &nd).unwrap();
            let turn = sampled_turn(&n, 0.0, 1.0, &s);
            assert!(turn <= angle, "{angle}: {turn} over {}", s.segments());
            assert!(sampled_gap(&curve, 0.0, 1.0, &s, 64) <= s.chord().mm() * (1.0 + 1e-9));
        }
        // Mirrored: still at its end.
        let (curve, n) = planar_cubic([[1.0, 1.0], [1.0, 0.0], [0.0, 0.0], [0.0, 0.0]]);
        let mut nd = need(0.01, 2);
        nd.angle = Some(0.2);
        let s = run(&curve, 0.0, 1.0, &nd).unwrap();
        assert!(sampled_turn(&n, 0.0, 1.0, &s) <= 0.2);
    }

    #[test]
    fn a_nurbs_cusp_has_no_turning_bound() {
        // `C'(1/3) = 0` inside the span, the tangent reversing there: no count bounds a
        // segment's turn across it, so a turning bound is refused as before.
        let (curve, _) = planar_cubic([[1.0, -1.0], [-1.0, 2.0], [0.0, -4.0], [4.0, 8.0]]);
        assert!(run(&curve, 0.0, 1.0, &need(0.01, 2)).is_ok());
        let mut nd = need(0.01, 2);
        nd.angle = Some(0.2);
        let e = run(&curve, 0.0, 1.0, &nd).unwrap_err();
        assert_eq!(
            e,
            TessError::Unsupported(TessUnsupported::NoBound {
                edge: edge_index(id())
            })
        );
        // Still at a start whose `C''` vanishes too (`P0 = P1 = P2`): no cone from the still
        // end, but its control legs all lie one way (PF1807), so it is the straight segment
        // it is and holds any angle in one piece.
        let (curve, n) = planar_cubic([[0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [1.0, 1.0]]);
        let s = run(&curve, 0.0, 1.0, &nd).unwrap();
        assert!(sampled_turn(&n, 0.0, 1.0, &s) <= 0.2);
    }

    #[test]
    fn a_count_past_the_index_space_is_refused() {
        let e = run(&circle(1e12), 0.0, TWO_PI, &need(1e-9, 3)).unwrap_err();
        assert!(
            matches!(e, TessError::Refused(TessRefusal::TooFine { .. })),
            "{e}"
        );
    }

    fn parabola(f: f64) -> Curve {
        Curve::Parabola(Parabola::new(frame(), Length::from_mm(f), Sense::Forward).unwrap())
    }

    fn hyperbola(a: f64, b: f64) -> Curve {
        Curve::Hyperbola(
            Hyperbola::new(
                frame(),
                Length::from_mm(a),
                Length::from_mm(b),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// A curve's tangent in its own frame, in closed form.
    type Tangent = Box<dyn Fn(f64) -> (f64, f64)>;

    /// Open conics, their spans, and their tangents.
    fn open_cases() -> Vec<(String, Curve, f64, f64, Tangent)> {
        let mut out: Vec<(String, Curve, f64, f64, Tangent)> = Vec::new();
        for f in [0.5, 5.0] {
            for (lo, hi) in [(-3.0, 7.0), (2.0, 40.0), (-0.25, 0.5)] {
                out.push((
                    format!("parabola {f} [{lo}, {hi}]"),
                    parabola(f),
                    lo,
                    hi,
                    Box::new(move |t| (2.0 * f * t, 2.0 * f)),
                ));
            }
        }
        for (a, b) in [(2.0, 1.0), (1.0, 3.0)] {
            for (lo, hi) in [(-2.0, 3.0), (0.5, 6.0), (-0.1, 0.2)] {
                out.push((
                    format!("hyperbola {a}x{b} [{lo}, {hi}]"),
                    hyperbola(a, b),
                    lo,
                    hi,
                    Box::new(move |t| (a * sinh(t), b * cosh(t))),
                ));
            }
        }
        out
    }

    /// The most the tangent turns over one segment: the angle between its ends' tangents
    /// (an open conic turns one way, by less than a half turn).
    fn most_turn(s: &EdgeSamples, lo: f64, hi: f64, tangent: &dyn Fn(f64) -> (f64, f64)) -> f64 {
        let mut ts = vec![lo];
        ts.extend_from_slice(s.params());
        ts.push(hi);
        ts.windows(2)
            .map(|w| {
                let ((x0, y0), (x1, y1)) = (tangent(w[0]), tangent(w[1]));
                atan2(x0 * y1 - y0 * x1, x0 * x1 + y0 * y1).abs()
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn open_conics_hold_the_chord() {
        for (name, curve, lo, hi, tangent) in open_cases() {
            for c in [1e-3, 0.01, 10.0] {
                let s = run(&curve, lo, hi, &need(c, 2)).unwrap();
                assert!(s.segments() >= 2, "{name} c {c}");
                let gap = sampled_gap(&curve, lo, hi, &s, 64);
                assert!(gap <= s.chord().mm() * (1.0 + 1e-9), "{name} c {c}: {gap}");
                assert!(s.chord().mm() <= c, "{name} c {c}");
                // No segment turns more than a quarter.
                let turn = most_turn(&s, lo, hi, tangent.as_ref());
                assert!(turn <= HALF_PI * (1.0 + 1e-12), "{name} c {c}: {turn}");
                // Within a factor of the sampled gap where the chord binds: the closed form
                // is tight (for a parabola, exact at each step's middle along the axis).
                if c < 0.1 {
                    assert!(gap >= 0.2 * s.chord().mm(), "{name} c {c}: {gap} slack");
                }
            }
        }
    }

    #[test]
    fn open_conics_hold_an_angle_and_a_length() {
        for (name, curve, lo, hi, tangent) in open_cases() {
            let mut n = need(10.0, 2);
            n.angle = Some(0.2);
            let s = run(&curve, lo, hi, &n).unwrap();
            let turn = most_turn(&s, lo, hi, tangent.as_ref());
            assert!(turn <= 0.2 * (1.0 + 1e-12), "{name}: {turn}");
            let mut n = need(10.0, 2);
            n.edge_length = Some(0.5);
            let s = run(&curve, lo, hi, &n).unwrap();
            let p = polyline(&curve, lo, hi, &s);
            for w in p.windows(2) {
                assert!(w[0].distance(w[1]) <= 0.5, "{name}");
            }
        }
    }

    #[test]
    fn a_hyperbola_past_overflow_is_too_fine() {
        let e = run(&hyperbola(1.0, 1.0), 0.0, 800.0, &need(0.01, 2)).unwrap_err();
        assert!(
            matches!(e, TessError::Refused(TessRefusal::TooFine { .. })),
            "{e}"
        );
    }

    #[test]
    fn trimmed_samples_keep_the_least_segments_and_widen_the_chord() {
        // (head, tail, least) on five samples, and which of them stay.
        for (head, tail, least, kept) in [
            (0, 0, 1, 0..5),
            (1, 0, 1, 1..5),
            (0, 2, 1, 0..3),
            (1, 1, 1, 1..4),
            (5, 5, 1, 5..5),
            (2, 2, 4, 2..5),
            (1, 1, 6, 0..5),
        ] {
            let params: Vec<f64> = (1..6).map(f64::from).collect();
            let points: Vec<Point3> = params.iter().map(|&t| Point3::new(t, 0., 0.)).collect();
            let mut s = EdgeSamples {
                chord: Length::from_mm(0.25),
                params: params.clone(),
                points: points.clone(),
            };
            trim(&mut s, head, tail, least, 1e-6);
            let label = format!("{head} {tail} {least}");
            assert_eq!(s.params, params[kept.clone()], "{label}");
            assert_eq!(s.points, points[kept.clone()], "{label}");
            let grown = if kept.len() < 5 { 0.25 + 1e-6 } else { 0.25 };
            assert!((s.chord.mm() - grown).abs() < 1e-15, "{label}");
        }
    }

    #[test]
    fn a_line_is_one_segment_unless_a_length_asks() {
        let curve =
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(2.0, 0.0, 0.0)).unwrap());
        let s = run(&curve, 0.0, 5.0, &need(0.01, 2)).unwrap();
        assert_eq!((s.segments(), s.chord()), (1, Length::ZERO));
        let mut n = need(0.01, 2);
        n.edge_length = Some(3.0);
        assert_eq!(run(&curve, 0.0, 5.0, &n).unwrap().segments(), 4);
        let mut n = need(0.01, 2);
        n.face_len = 2.5;
        assert_eq!(run(&curve, 0.0, 5.0, &n).unwrap().segments(), 4);
    }

    #[test]
    fn the_budget_is_charged_per_segment_and_per_enclosure() {
        let mut b = Budget::new(1000);
        let s = samples(id(), &circle(10.0), 0.0, TWO_PI, &need(0.01, 3), &mut b).unwrap();
        assert_eq!(b.used(), s.segments() as u64);
        let mut b = Budget::new(5);
        let e = samples(id(), &circle(10.0), 0.0, TWO_PI, &need(0.01, 3), &mut b).unwrap_err();
        assert_eq!(e, TessError::Exhausted { limit: 5 });
        let mut b = Budget::new(3);
        let e = samples(id(), &cubic(), 0.0, 1.0, &need(1e-3, 2), &mut b).unwrap_err();
        assert_eq!(e, TessError::Exhausted { limit: 3 });
    }

    #[test]
    fn a_merged_curve_whose_tilt_bars_every_piece_is_refused_after_one_enclosure() {
        // A merged curve's tangents may lie so far from the curve's that even its greatest
        // speed leaves no angle: no piece of any span can have a count, so the first span is
        // read once and the plan refused, not halved to the depth limit span by span
        // (PF2649).
        let Curve::Nurbs(n) = cubic() else {
            unreachable!()
        };
        let mut nd = need(1e-3, 2);
        nd.angle = Some(0.2);
        nd.slope = 1e6;
        let mut b = Budget::new(1 << 20);
        let Err(e) = spans(id(), &n, 0.0, 1.0, &nd, &mut b) else {
            panic!("a barred tilt has no plan")
        };
        assert_eq!(
            e,
            TessError::Unsupported(TessUnsupported::NoBound {
                edge: edge_index(id())
            })
        );
        assert_eq!(b.used(), 1);
        // A small tilt still bounds the angle, and the plan is the one with no tilt or more.
        nd.slope = 1e-9;
        let mut b = Budget::new(1 << 20);
        let tilted = spans(id(), &n, 0.0, 1.0, &nd, &mut b).unwrap();
        nd.slope = 0.0;
        let mut b = Budget::new(1 << 20);
        let plain = spans(id(), &n, 0.0, 1.0, &nd, &mut b).unwrap();
        let total = |p: &Plan| p.pieces.iter().map(|q| q.count).sum::<u64>();
        assert!(total(&tilted) >= total(&plain));
    }

    #[test]
    fn a_step_fine_only_near_the_ends_cuts_the_piece_there_and_holds_every_step() {
        // A face's grid fine only in the first and last sixteenth of the edge (PF2649): the
        // piece is cut where the steps' intervals end, every segment is within the step over
        // its own part and within the piece's own step, and there are far fewer segments than
        // the least step all along would give.
        let p = Piece {
            lo: 0.0,
            hi: 16.0,
            count: 4,
            m2: 0.0,
            kink: 0.0,
        };
        let steps: Vec<Step> = (0..16)
            .map(|k| Step {
                lo: f64::from(k),
                hi: f64::from(k + 1),
                most: if k == 0 || k == 15 { 1e-3 } else { 0.5 },
            })
            .collect();
        let mut out = Vec::new();
        stepped(id(), p, &steps, 0.0, &mut out).unwrap();
        assert_eq!(out.first().unwrap().lo, p.lo);
        assert_eq!(out.last().unwrap().hi, p.hi);
        for w in out.windows(2) {
            assert_eq!(w[0].hi, w[1].lo);
        }
        let own = (p.hi - p.lo) / p.count as f64;
        for q in &out {
            let h = (q.hi - q.lo) / q.count as f64;
            assert!(h <= least_step(&steps, q.lo, q.hi) && h <= own, "{q:?}");
        }
        let total: u64 = out.iter().map(|q| q.count).sum();
        assert_eq!(total, 2 * 1000 + 14 * 2);
        // Steps alike all along: the piece stays one, at the least of them.
        let even: Vec<Step> = steps.iter().map(|s| Step { most: 0.5, ..*s }).collect();
        let mut out = Vec::new();
        stepped(id(), p, &even, 0.0, &mut out).unwrap();
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].count, 32);
    }

    #[test]
    fn a_step_ending_a_rounding_inside_the_piece_cuts_no_sliver() {
        // PF2856: a pcurve's step meant to end at the knot where the piece ends lands a few
        // ulps inside it (8.999999999999995 against 9.000000000000004 on SolidCraft's joined
        // spline wall), and a part that short put two samples at one point. Within `near` of
        // the piece's end, or of another cut, a step's end is no cut; every part still holds
        // every step that meets it.
        let p = Piece {
            lo: 8.0,
            hi: 9.000_000_000_000_004,
            count: 2,
            m2: 0.0,
            kink: 0.0,
        };
        let steps = [
            Step {
                lo: 8.0,
                hi: 8.5,
                most: 1e-2,
            },
            Step {
                lo: 8.5,
                hi: 8.5 + 1e-15,
                most: 0.25,
            },
            Step {
                lo: 8.5 + 1e-15,
                hi: 8.999_999_999_999_995,
                most: 0.25,
            },
            Step {
                lo: 8.999_999_999_999_995,
                hi: 10.0,
                most: 0.25,
            },
        ];
        let near = 1e-9 * 16.0;
        let mut out = Vec::new();
        stepped(id(), p, &steps, near, &mut out).unwrap();
        assert_eq!(out.first().unwrap().lo, p.lo);
        assert_eq!(out.last().unwrap().hi, p.hi);
        for w in out.windows(2) {
            assert_eq!(w[0].hi, w[1].lo);
        }
        for q in &out {
            assert!(q.hi - q.lo > near, "a sliver: {q:?}");
            let h = (q.hi - q.lo) / q.count as f64;
            assert!(h <= least_step(&steps, q.lo, q.hi), "{q:?}");
        }
        // Without the allowance the same steps cut both slivers.
        let mut out = Vec::new();
        stepped(id(), p, &steps, 0.0, &mut out).unwrap();
        assert!(out.iter().any(|q| q.hi - q.lo < 1e-13));
    }

    #[test]
    fn a_face_need_is_the_same_in_either_order() {
        use scx_surface::{Plane, Sphere, Torus};
        let spec = TessSpec::new(Length::from_mm(0.01), scx_num::units::Resolution::DEFAULT)
            .unwrap()
            .with_angle(0.3)
            .unwrap();
        let surfaces = [
            Surface::Plane(Plane::new(frame())),
            Surface::Sphere(Sphere::new(frame(), Length::from_mm(4.0), Sense::Forward).unwrap()),
            Surface::Torus(
                Torus::new(
                    frame(),
                    Length::from_mm(10.0),
                    Length::from_mm(3.0),
                    Sense::Forward,
                )
                .unwrap(),
            ),
        ];
        let fold = |order: &[usize]| {
            order
                .iter()
                .map(|&i| face_need(&surfaces[i], &spec).unwrap())
                .fold(f64::INFINITY, f64::min)
        };
        let all = fold(&[0, 1, 2]);
        for order in [[0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            assert_eq!(fold(&order).to_bits(), all.to_bits());
        }
        // The torus's meridian bounds it: 1/r = 1/3 against 1/(R - r) = 1/7 and the sphere's
        // 1/4; the angle bound 0.3 * 3 = 0.9 is above 2 sqrt(0.01 (6 - 0.01)) = 0.49.
        assert_eq!(all, 0.8 * sqrt(3.0) * sqrt(0.01 * (2.0 * 3.0 - 0.01)));
    }
}
