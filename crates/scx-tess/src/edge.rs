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
//! its tube's: a hole narrower than the tube bends tighter round the axis, but the face bounds
//! that apart ([`crate::curved::torus_line_length`]), and cuts a side it finds too long. A whole
//! thin ring's two seams each take their own circle's step in a proved mesh
//! ([`crate::curved::RingGrid`]).
//!
//! Every non-line edge has at least two segments and a closed one at least three, so no face
//! closes into a sliver: but an open edge with no point found apart from both its vertices by
//! the resolution is one segment, and named ([`EdgeSamples::is_short`]), and a closed one with
//! no loop is refused ([`TessRefusal::LoopTooSmall`]).
//!
//! No conic segment turns by more than a quarter (the pin's `QUARTER_TURN`); a NURBS segment's turn is bounded only when the spec asks for an angle,
//! since its enclosure of the turn is too loose to be a free floor (research 72 §14.15).

use core::cmp::Reverse;
use core::convert::Infallible;
use std::collections::BinaryHeap;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, BoundSite, Owed, Proofs};
use scx_num::eft::two_sum_error;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{asin, atan2, cosh, sin, sinh_cosh};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::math::HALF_PI;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, sqrt};
use scx_nurbs::piece_bounds::BezierPiece;
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{CurveKind, Surface, SurfaceKind};

use crate::curved::{Rules, tighter_round_axis};
use crate::error::{CurveSampleError, GuideFault, TessError, TessRefusal, TessUnsupported};
use crate::grid::{self, Cells, Grid, Grids, Step};
use crate::ids::{edge_index, face_index};
use crate::spec::{Ask, PlanarFaces, SpecAsk as _, TessSpec};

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
    /// The edge chord's bound site's mark ([`Basis::Deferred`] of
    /// [`Owed::SampledEdgeChord`]) where its sampled arm took the samples; `None` where
    /// [`EdgeSamples::chord`] is a proved bound.
    basis: Option<Basis>,
    /// See [`EdgeSamples::is_short`].
    short: bool,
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

    /// The proved bound on the distance between the polyline and the curve, each way. (Under
    /// [`Proofs::Defer`] and [`Proofs::Sample`] a display plan, [`sample_edge_curve`] and
    /// [`sample_curve`] sample a NURBS curve, where this is the largest sag measured, not a bound: [`EdgeSamples::owed`] says so, and a plan
    /// names the edge ([`crate::PlanStats::sampled_edges`]).)
    #[must_use]
    pub const fn chord(&self) -> Length {
        self.chord
    }

    /// The proof [`EdgeSamples::chord`] still owes: [`Owed::SampledEdgeChord`] where the
    /// samples were taken by the sag measured at points of the curve (under [`Proofs::Defer`]
    /// and [`Proofs::Sample`]), so the chord is measured, not proved; `None` where it is a proved
    /// bound.
    #[must_use]
    pub fn owed(&self) -> Option<Owed> {
        self.basis.and_then(|b| b.owes())
    }

    /// The basis [`EdgeSamples::chord`] has where it is not a proved bound: the edge chord's
    /// bound site's mark ([`Basis::Deferred`] of [`Owed::SampledEdgeChord`]).
    #[must_use]
    pub const fn basis(&self) -> Option<Basis> {
        self.basis
    }

    /// Whether an open edge is one segment, where it has two at the least, because the bounded
    /// search for a point of its curve apart from both its vertices by the resolution's zone
    /// found none. (A closed edge left without a loop by this is refused,
    /// [`TessRefusal::LoopTooSmall`].) The samples still hold [`EdgeSamples::chord`]. A plan
    /// names the edge ([`crate::PlanStats::short_edges`]).
    #[must_use]
    pub const fn is_short(&self) -> bool {
        self.short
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
            basis: None,
            short: false,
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
/// - [`TessUnsupported::NoBound`] for an edge with no proved count.
/// - [`TessRefusal::TooFine`] for more segments than a mesh indexes.
/// - [`TessError::Exhausted`], [`TessError::Cancelled`].
/// - [`TessDefect::Sagitta`] if a closed-form count fails its own check.
pub fn sample_edge(
    edge: Edge<'_>,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, TessError> {
    sample_edge_for(
        edge,
        spec,
        |_| true,
        None,
        Proofs::Prove,
        None,
        budget,
        stop,
    )
}

/// The samples of `edge`'s curve alone that hold `spec`: the chord, the angle and the edge
/// length on the curve, as [`sample_edge`] takes them, but no adjacent face's need (its size,
/// its NURBS lattice's steps, its creases), so no face is read. The pin's `curve_points`
/// (`solidcore-tess` `curve.rs`), which samples a curve by the mesher's edge rules with no
/// face. The points are a function of the curve and its interval alone: they do not move when
/// a face of the edge changes, and they are not a mesh's boundary (a face's triangles may need
/// more points on the edge; [`sample_edge`] gives those).
///
/// **Proofs.** Under [`Proofs::Prove`] the chord is proved, as [`sample_edge`]'s. Under
/// [`Proofs::Defer`] and [`Proofs::Sample`] the edge is sampled the pin's way, as a display
/// plan's there (a drawn curve's chord sets only how finely it is drawn; [`Proofs::Prove`]'s
/// samples of the same edge discharge it): bisected until the sag measured at each segment's quarter
/// points and middle holds the chord (`solidcore_tess::curve::curve_points` through
/// `mesher::edges::bisect`), with no enclosure of the curve; its [`EdgeSamples::chord`] is the
/// sag measured and [`EdgeSamples::owed`] names [`Owed::SampledEdgeChord`]. A conic is
/// bisected so too, and a line is one segment (no face sets it a size), as the pin's
/// (PF4335).
///
/// Charges one unit per segment, and one per NURBS enclosure (one per segment checked under
/// Sample).
///
/// # Errors
///
/// - [`TessUnsupported::EdgeKind`] for a curve kind with no rule (none of today's).
/// - [`TessUnsupported::NoBound`] for an edge with no proved count.
/// - [`TessRefusal::TooFine`] for more segments than a mesh indexes.
/// - [`TessError::Exhausted`], [`TessError::Cancelled`].
/// - [`TessDefect::Sagitta`] if a closed-form count fails its own check.
pub fn sample_edge_curve(
    edge: Edge<'_>,
    spec: &TessSpec,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, TessError> {
    // The pin samples a free curve's points (`curve_points`): the curve is bisected as the pin
    // does where `proofs` takes the edge chord's bound site (`samples`).
    sample_edge_for(edge, spec, |_| false, None, proofs, None, budget, stop)
}

/// The samples of a free curve, one that bounds no face and is no edge of a body (a wire, a
/// sketch line, a curve being modelled): `curve` over `interval`, by [`sample_edge_curve`]'s
/// rules with no face and no vertex (the pin's `curve_points`, `solidcore-tess` `curve.rs`).
/// Each chord holds `spec`'s chord, and its angle and edge length where it asks them; a curve
/// whose ends lie within the chord of each other is closed, and is sampled as a closed edge is
/// (at least three segments; four to start from under the sampled arm, as the pin starts); an
/// open one may be one segment (the pin's: no face needs a point inside it, as an edge's two
/// faces do). A
/// size field is not read (a free curve has no place in the body it grades). The samples are
/// the parameters strictly inside `interval` and the points there, as an edge's: a polyline
/// runs from `curve`'s point at the interval's start, through them, to its point at the end.
/// An interval of no width has none.
///
/// **Proofs.** As [`sample_edge_curve`]'s: under [`Proofs::Prove`] the chord is proved; under
/// [`Proofs::Defer`] and [`Proofs::Sample`] the curve is bisected the pin's way (a line is
/// one segment) and [`EdgeSamples::owed`] names [`Owed::SampledEdgeChord`].
///
/// Charges one unit per segment, and one per NURBS enclosure (one per segment checked under
/// Sample).
///
/// # Errors
///
/// - [`CurveSampleError::CurveKind`] for a curve kind with no rule (none of today's).
/// - [`CurveSampleError::NoBound`] for a curve with no proved count.
/// - [`CurveSampleError::TooFine`] for more segments than a mesh indexes.
/// - [`CurveSampleError::Exhausted`], [`CurveSampleError::Cancelled`].
/// - [`CurveSampleError::Sagitta`] if a closed-form count fails its own check.
pub fn sample_curve(
    curve: &Curve,
    interval: Extent1d,
    spec: &TessSpec,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, CurveSampleError> {
    stop.check()?;
    let (lo, hi) = (interval.min(), interval.max());
    if lo >= hi {
        return Ok(EdgeSamples::collapsed());
    }
    let chord = spec.chord().mm();
    // The pin's closed curve: its ends within the chord (`curve_points`).
    let closed = curve.point(lo).distance(curve.point(hi)) <= chord;
    let need = Need {
        edges: proofs,
        breaks: Vec::new(),
        chord,
        angle: spec.angle(),
        floor: spec.angle_floor().map_or(0.0, Length::mm),
        edge_length: spec.edge_length().map(Length::mm),
        slope: 0.0,
        face_len: f64::INFINITY,
        bend_len: f64::INFINITY,
        pin_len: f64::INFINITY,
        param_steps: Vec::new(),
        least: if closed { 3 } else { 1 },
        zone: spec.resolution().zone().mm(),
    };
    samples(curve, lo, hi, &need, budget, stop)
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
        sample_edge_for(
            e,
            &self.spec,
            |_| true,
            Some(&self.grids),
            Proofs::Prove,
            None,
            budget,
            stop,
        )
    }
}

/// [`sample_edge`] for the faces `meshed` keeps: a face it leaves out sets no need. `edges`
/// is the mode the curve is held to the chord under: proved, or, where it takes the bound
/// site `SampledEdgeChord`, sampled the pin's way ([`sampled::bisected`], a line
/// [`sampled::even`]); a plan passes its
/// grids' ([`Grids::edges`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn sample_edge_for(
    edge: Edge<'_>,
    spec: &TessSpec,
    meshed: impl Fn(FaceId) -> bool,
    grids: Option<&Grids>,
    edges: Proofs,
    previous: Option<(&mut crate::DisplayCache, usize)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, TessError> {
    stop.check()?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(EdgeSamples::collapsed());
    };
    let id = edge.id();
    let mut previous = previous;
    let mut face_len = f64::INFINITY;
    let mut bend_len = f64::INFINITY;
    // The pin's `edge_h`: the smaller pin size of the edge's faces (a plane none).
    let mut pin_len = f64::INFINITY;
    let mut section = false;
    let mut param_steps = Vec::new();
    let mut breaks = Vec::new();
    // A plane sets no length limit (face_need), has no curved display
    // rule and needs no grid. Skip its loop search even on a rim shared
    // with a curved face, which can still set a limit.
    for u in edge.uses_on(|f| meshed(f.id()) && !matches!(f.surface(), Surface::Plane(_))) {
        // A whole thin torus of a proved mesh has a different chord step on each seam. Applying
        // the tube's isotropic face size here would oversample every parallel (#657). A display
        // mesh keeps the pin's size, which reads the two directions apart already.
        if !grids.is_some_and(|g| g.most().is_finite())
            && let Some(arc) = crate::curved::RingGrid::of(u.face(), spec)
                .and_then(|grid| grid.length(curve, u.geom()))
        {
            face_len = face_len.min(arc);
            continue;
        }
        match face_need(u.face().surface(), spec) {
            Ok(len) => {
                // A ring torus's parallel or meridian: the turn along it, not the face's
                // tightest (PF1697), which on a torus tighter round its axis than its tube may
                // be the faster.
                let along = if let UseGeom::Pcurve { curve, .. } = u.geom() {
                    crate::curved::torus_line_length(u.face().surface(), spec, curve)
                        .map_or(len, |t| chord_need(u.face().surface(), spec).min(t))
                } else {
                    len
                };
                let apart =
                    matches!(u.face().surface(), Surface::Torus(t) if tighter_round_axis(t));
                face_len = face_len.min(if apart { along } else { along.max(len) });
                // The Sample arm's segments on the face: no longer than the side across its
                // sharpest bend (the display cap before its stretch along a straight direction
                // and its floor from the body's size). A sampled edge running round a small
                // cylinder's axis otherwise leaves two of its segments a sliver whose long side
                // sags past the chord on the face, and no point inside mends it (PF3519, a
                // fillet's r5 edge on an r3 corner's cylinder).
                // perf: worked out under every mode though only the sampled arm reads it (the
                // fork decides inside `samples`); closed form, no change measured on the
                // fuselage's Prove plan (88 ph2-tess slice 4).
                if grids.is_some()
                    && matches!(curve, Curve::Nurbs(_))
                    && let Some(side) = Rules::of(u.face().surface(), spec).and_then(|r| {
                        let (lo, hi) = crate::curved::v_range(u.face());
                        r.bend_side([lo, hi])
                    })
                {
                    bend_len = bend_len.min(side);
                }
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
                    pin_len = pin_len.min(cap);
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
                if let Some(size) = grid.display_size() {
                    pin_len = pin_len.min(size);
                }
                if let UseGeom::Pcurve { curve, interval } = u.geom() {
                    let (lo, hi) = (interval.min(), interval.max());
                    section |= matches!(curve, scx_curve::Curve2::Line(l) if l.direction().x == 0.0)
                        && crate::curved::positive_round(u.face().surface());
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
                    let steps = if let Some((cache, _)) = previous.as_mut() {
                        cache
                            .wires
                            .trims
                            .steps((u.face().id(), id), grid, curve, lo, hi)
                    } else {
                        grid::steps(grid, curve, lo, hi)
                    };
                    let (grid, steps) = if let Some(steps) = steps {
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
    // An edge between compact faces on a plane takes no size (the pin's `flat_kept`).
    let whole = spec.faces().planar == PlanarFaces::Compact
        && edge.uses().next().is_some()
        && edge
            .uses()
            .all(|u| matches!(u.face().surface(), Surface::Plane(_)));
    breaks.sort_unstable_by(f64::total_cmp);
    breaks.dedup();
    let need = Need {
        edges,
        breaks,
        chord: spec.chord().mm(),
        angle: spec.angle(),
        floor: spec.angle_floor().map_or(0.0, Length::mm),
        edge_length: spec.edge_length().filter(|_| !whole).map(Length::mm),
        slope: 0.0,
        face_len,
        bend_len,
        pin_len,
        param_steps,
        least: if start == end { 3 } else { 2 },
        zone: spec.resolution().zone().mm(),
    };

    let (lo, hi) = (interval.min(), interval.max());
    let mut wires = previous
        .as_mut()
        .map(|(cache, _)| std::mem::take(&mut cache.wires));
    let sampled = samples_with(
        curve,
        lo,
        hi,
        &need,
        budget,
        stop,
        wires.as_mut().map(|w| (w, id)),
        |params| {
            let (cache, rank) = previous.as_mut()?;
            cache.edge_points(edge, *rank, params)
        },
    );
    if let Some((cache, _)) = previous {
        cache.wires = wires.unwrap_or_default();
    }
    let mut out = sampled.map_err(|e| e.on_edge(edge_index(id)))?;
    if spec.size_field().is_some() {
        let ends = out.params.iter().copied().zip(out.points.iter().copied());
        (out.params, out.points) =
            grade(|t| curve.point(t), lo, hi, ends, &spec.ask(), budget, stop)?;
    }
    // Last, on the list as every face of the edge gets it: the size field's halvings too are at
    // parameters' middles, which a curve slow at its end can put at the vertex.
    let ends = Ends {
        at: [edge.start().point(), edge.end().point()],
        over: [lo, hi],
        zone: need.zone,
    };
    if section
        && start != end
        && edges == Proofs::Prove
        && need.floor == 0.0
        && let Some(angle) = need.angle
        && let Some(chord) = section_end_chord(curve, &ends, &out, angle)
    {
        out.chord = chord;
        return Ok(out);
    }
    if clear_ends(&mut out, &ends, need.least, |t| curve.point(t)) {
        Ok(out)
    } else {
        Err(TessError::Refused(TessRefusal::LoopTooSmall {
            edge: edge_index(id),
        }))
    }
}

/// How near two parameters of `curve` over `[lo, hi]` are one place of it but for rounding:
/// within some tens of units in the last place of the interval's larger end, as a parameter
/// read back off a chart through a circle's angle (a tangent and its inverse) is, and no more
/// than `zone` apart along the curve, by its largest speed anywhere there. An edge whose
/// parameter is far from its origin, where a rounding is a real length, has only equal
/// parameters one place.
pub(crate) fn station_slack(curve: &Curve, lo: f64, hi: f64, zone: f64) -> f64 {
    let [d] = curve.enclose_jet_over(lo, hi).d;
    let speed = grid::norm([d.x, d.y, d.z]);
    rounding(lo, hi, STATION_ULPS, speed, zone)
}

/// [`station_slack`]'s units in the last place.
const STATION_ULPS: f64 = 256.0;

/// `ulps` units in the last place of the larger end of `[lo, hi]`, or as far as `most` mm is at
/// the speed `speed` where that is less; 0 for a speed with no bound.
pub(crate) fn rounding(lo: f64, hi: f64, ulps: f64, speed: f64, most: f64) -> f64 {
    if !speed.is_finite() {
        return 0.0;
    }
    // Under the quotient by its own rounding and the speed's few.
    let reach = most / speed * (1.0 - 16.0 * f64::EPSILON);
    (ulps * f64::EPSILON * lo.abs().max(hi.abs())).min(reach)
}

/// How near a place of an edge is a station's ([`place_of`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Beside {
    /// In parameter: [`station_slack`].
    pub(crate) slack: f64,
    /// In space, of a vertex: the resolution's zone.
    pub(crate) zone: f64,
}

/// Which place of an edge the station at parameter `at`, whose point is `p`, is: `0` its start
/// vertex, `k` its sample `k - 1` of `params`, one past the last sample its end vertex; `None`
/// where it is a place of its own. `place(k)` is place `k`'s point.
///
/// It is the nearer in parameter of the two places either side of it, where that is within the
/// slack; or one of the two that is the same point, a vertex within the zone, as
/// [`clear_ends`] takes a sample there to be the vertex, a sample to the bit. (On a curve that
/// is slow or stands still, parameters far apart are one point.)
pub(crate) fn place_of(
    (at, p): (f64, Point3),
    [lo, hi]: [f64; 2],
    params: &[f64],
    place: impl Fn(usize) -> Option<Point3>,
    near: Beside,
) -> Option<usize> {
    let k = params.partition_point(|s| *s < at);
    let before = k.checked_sub(1).and_then(|i| params.get(i));
    let (below, above) = (
        at - before.copied().unwrap_or(lo),
        params.get(k).copied().unwrap_or(hi) - at,
    );
    // The nearer first; of two as near, the later.
    let two = if below < above {
        [(k, below), (k + 1, above)]
    } else {
        [(k + 1, above), (k, below)]
    };
    let [(first, off), _] = two;
    if off <= near.slack {
        return Some(first);
    }
    two.into_iter().map(|(k, _)| k).find(|&k| {
        let vertex = k == 0 || k > params.len();
        place(k).is_some_and(|q| {
            let d = (p - q).dot(p - q);
            d == 0.0 || (vertex && d <= near.zone * near.zone)
        })
    })
}

/// Adds `parameters` to `out` as samples of `edge` (the pin's `insert_parameters`): each one
/// not already a sample or an end of the edge's interval, at the curve's point there, in
/// order. One within [`station_slack`] of an end, a sample or one just added is that one,
/// as the segment between would have no length. A display guide's station on the edge so has a
/// node every face of it shares. Only adds samples, so the chord, angle and edge-length bounds
/// the counts proved still hold ([`grade`]'s argument).
///
/// One at the same point as the vertex or the sample beside it is that one too ([`place_of`]):
/// a second point there would undo [`clear_ends`].
///
/// # Errors
///
/// [`TessRefusal::Guide`] with [`GuideFault::Edge`] for a parameter whose place another taken in
/// with it left it without, not finite or outside the
/// edge's interval, or a collapsed edge; [`TessRefusal::TooFine`] for more segments than a
/// mesh indexes.
pub(crate) fn insert_parameters(
    edge: Edge<'_>,
    out: &mut EdgeSamples,
    parameters: &[f64],
    zone: f64,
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
    let ends = Ends {
        at: [edge.start().point(), edge.end().point()],
        over: [lo, hi],
        zone,
    };
    let slack = station_slack(curve, lo, hi, zone);
    if !insert(out, &ends, slack, parameters, |t| curve.point(t)) {
        return Err(off);
    }
    let count = out.params.len();
    if count as f64 >= MAX_SEGMENTS {
        return Err(TessError::Refused(TessRefusal::TooFine {
            edge: edge_index(edge.id()),
            needed: count as f64,
        }));
    }
    Ok(())
}

/// [`insert_parameters`] on an edge's `ends`: whether every parameter has its place in the
/// final list ([`place_of`]).
fn insert(
    out: &mut EdgeSamples,
    ends: &Ends,
    slack: f64,
    parameters: &[f64],
    point: impl Fn(f64) -> Point3,
) -> bool {
    let near = Beside {
        slack,
        zone: ends.zone,
    };
    let [start, end] = ends.at;
    let find = |params: &[f64], points: &[Point3], t: f64, p: Point3| {
        let place = |k: usize| match k.checked_sub(1) {
            None => Some(start),
            Some(i) => points.get(i).copied().or(Some(end)),
        };
        place_of((t, p), ends.over, params, place, near)
    };
    let mut asked: Vec<(f64, Point3)> = parameters.iter().map(|&t| (t, point(t))).collect();
    asked.sort_by(|a, b| a.0.total_cmp(&b.0));
    for &(t, p) in &asked {
        if find(&out.params, &out.points, t, p).is_none() {
            let at = out.params.partition_point(|s| *s < t);
            out.params.insert(at, t);
            out.points.insert(at, p);
            out.short = false;
        }
    }
    asked
        .iter()
        .all(|&(t, p)| find(&out.params, &out.points, t, p).is_some())
}

/// A small end section of a varying round can turn past the requested angle inside
/// the vertex zone (#701). Keep its proved subdivision on both faces only when the
/// turn calls for it and we can bound the displacement of every point within the
/// zone. Otherwise `clear_ends` handles the edge as usual.
fn section_end_chord(
    curve: &Curve,
    ends: &Ends,
    samples: &EdgeSamples,
    angle: f64,
) -> Option<Length> {
    let ([a, b], [lo, hi]) = (ends.at, ends.over);
    let near = |p: Point3, v: Point3| p.distance(v) <= ends.zone;
    let points = samples.points.iter().zip(&samples.params);
    let turns = |t, side, at: Option<(&Point3, &f64)>| {
        at.is_some_and(|(_, &u)| {
            let [d] = curve.jet::<1>(t, side).d;
            let [e] = curve.jet::<1>(u, side).d;
            d.angle_between(e).is_ok_and(|x| x > angle)
        })
    };
    let head = points.clone().take_while(|&(&p, _)| near(p, a)).last();
    let tail = points
        .clone()
        .rev()
        .take_while(|&(&p, _)| near(p, b))
        .last();
    if !turns(lo, Approach::Above, head) && !turns(hi, Approach::Below, tail) {
        return None;
    }

    // Enclose C(t) - p directly. Far from the origin C(t) rounded to a point can
    // equal p even when the gap exceeds the sag. For a rational rim use the
    // stored homogeneous coordinates, subtracting the weighted p in the sum.
    let gap = |t: f64, p: Point3| {
        let t = Ivl::from(t);
        let delta = match curve {
            Curve::Nurbs(n) => n.point_less(t, Approach::Above, p.to_array()).into(),
            _ => curve.point_about(t, p),
        };
        let d = delta.norm();
        (d.is_finite() && d.hi <= ends.zone).then_some(d.hi)
    };
    let (front, back) = (gap(lo, a)?, gap(hi, b)?);
    if samples.points.first()?.distance(a) <= front || samples.points.last()?.distance(b) <= back {
        return None;
    }
    // Along each chord the displacement interpolates its two endpoint
    // displacements, so their maximum covers the whole segment in both directions.
    let mut worst = front.max(back);
    for (&p, &t) in points {
        worst = worst.max(gap(t, p)?);
    }
    let chord = round_up(samples.chord.mm() + worst);
    chord.is_finite().then_some(Length::from_mm(chord))
}

/// An edge's ends, for [`clear_ends`].
struct Ends {
    /// The start and end vertices' points, one point for a closed edge.
    at: [Point3; 2],
    /// The edge's parameter interval.
    over: [f64; 2],
    /// The resolution's.
    zone: f64,
}

/// Drops the samples at each end of `out` that lie within the zone of the end's vertex: the
/// vertex is that point, and a triangle between the two is one of no width (a break at an end a
/// curve only nearly reaches, where the vertex lies off it), or two points at one place, which no
/// face triangulates (a knot just inside the end of a piece of a curve, where the piece beside it
/// ends on the knot itself: PF7205).
///
/// Where that leaves fewer than `least` segments, new samples take their place, at middles of
/// the intervals `out` had between two places that are left, halved again as needed, the widest
/// first; never within a dropped group, whose way back to the vertex no segment would follow. A
/// new sample stands past the zone from both vertices and from the samples beside it: equal
/// steps of the parameter say nothing of that on a curve slow at its end. Where the bounded
/// search finds none, an open edge stays one segment and says so ([`EdgeSamples::is_short`]).
///
/// A closed edge repaired here must stay a loop ([`is_loop`]): one or two segments out and back
/// bound no face, nor do three on one line. Where the search leaves it none, it keeps the samples
/// it had, less those at one point with the one before, if they are a loop: a small loop, all of
/// it about the zone from its vertex. Its chord is the one it had, grown by the farthest a sample
/// left out lies from the one it is taken for. Else the answer is false, and `out` is no loop. A
/// list with no sample at a vertex is left as it is, and not asked whether it is a loop.
///
/// The chord: each interval of `out` that joins two places left is still a segment, its ends
/// moved to a vertex by at most the zone, which the chord grows by; the curve within a dropped
/// group is within the chord of samples at the vertex. A new sample splits one of those
/// intervals, so a proved bound, which falls with the step, holds on both parts. A measured one
/// ([`EdgeSamples::basis`]) says nothing of a part: the parts are measured where the sampled arm
/// measures a segment, at its quarter points and middle.
///
/// Done here, on the edge, so each of its faces sees one list.
fn clear_ends(
    out: &mut EdgeSamples,
    ends: &Ends,
    least: u64,
    point: impl Fn(f64) -> Point3,
) -> bool {
    /// The most points looked at for the samples to put in, two at the most.
    const LOOKS: usize = 128;
    let ([start, end], [lo, hi], zone) = (ends.at, ends.over, ends.zone);
    let on = |v: Point3, p: Point3| (p - v).dot(p - v) <= zone * zone;
    let len = out.params.len();
    let head = out.points.iter().take_while(|p| on(start, **p)).count();
    let tail = out.points.iter().rev().take_while(|p| on(end, **p));
    let tail = tail.count().min(len - head);
    if head + tail == 0 {
        return true;
    }
    // An open edge is asked two segments, a closed one three.
    let closed = least > 2;
    let had = closed.then(|| out.clone());
    // The edge's own places, by parameter: the intervals the chord was read over.
    let mut stations = Vec::with_capacity(len + 2);
    stations.push(lo);
    stations.extend_from_slice(&out.params);
    stations.push(hi);
    out.params.truncate(len - tail);
    out.points.truncate(len - tail);
    out.params.drain(..head);
    out.points.drain(..head);
    out.chord = out.chord + Length::from_mm(zone);
    let want = usize::try_from(least).unwrap_or(usize::MAX);
    let done = |points: &[Point3]| points.len() + 1 >= want && (!closed || is_loop(start, points));
    if done(&out.points) {
        return true;
    }
    // The intervals between two places left: from the last sample at the start to the first at
    // the end.
    let mut parts: Vec<(f64, f64)> = stations
        .windows(2)
        .skip(head)
        .take(len + 1 - tail - head)
        .filter_map(|w| match *w {
            [a, b] => Some((a, b)),
            _ => None,
        })
        .collect();
    let mut put = Vec::new();
    for _ in 0..LOOKS {
        // The first of the widest.
        let widest = parts
            .iter()
            .enumerate()
            .reduce(|w, p| if p.1.1 - p.1.0 > w.1.1 - w.1.0 { p } else { w });
        let Some((k, &(a, b))) = widest else {
            break;
        };
        parts.swap_remove(k);
        let t = 0.5 * (a + b);
        if !(a < t && t < b) {
            continue;
        }
        parts.extend([(a, t), (t, b)]);
        let p = point(t);
        let at = out.params.partition_point(|s| *s < t);
        let before = at.checked_sub(1).and_then(|k| out.points.get(k));
        let beside = [before, out.points.get(at)];
        // Not a number is not apart.
        let apart = |q: &Point3| (p - *q).dot(p - *q) > zone * zone;
        if ends
            .at
            .iter()
            .chain(beside.into_iter().flatten())
            .all(apart)
        {
            out.params.insert(at, t);
            out.points.insert(at, p);
            if done(&out.points) {
                put.push(t);
                break;
            }
            if out.params.len() + 1 >= want {
                // The last one wanted, and still no loop: another place for it.
                out.params.remove(at);
                out.points.remove(at);
            } else {
                put.push(t);
            }
        }
    }
    if !done(&out.points) {
        let Some(mut small) = had else {
            out.short = true;
            return true;
        };
        let far = small.points.iter().map(|p| (*p - start).dot(*p - start));
        let least = LOOP_LEAST * far.fold(0.0, f64::max);
        // How far a sample moves to be `q`: `None` where it is apart from it.
        let moves = |p: Point3, q: Point3| {
            let d = (p - q).dot(p - q);
            (d <= least).then(|| {
                if d > 0.0 {
                    round_up(sqrt(round_up(d)))
                } else {
                    0.0
                }
            })
        };
        let (mut last, mut to_last) = (start, 0.0_f64);
        let mut kept: Vec<(f64, Point3)> = Vec::with_capacity(len);
        for (&t, &p) in small.params.iter().zip(&small.points) {
            if let Some(d) = moves(p, last) {
                to_last = to_last.max(d);
            } else {
                kept.push((t, p));
                last = p;
            }
        }
        // The run before the end is the end, and with it what was moved to that run.
        let mut to_end = 0.0_f64;
        while let Some(d) = kept.last().and_then(|&(_, p)| moves(p, end)) {
            to_end = to_end.max(d);
            kept.pop();
        }
        let moved = to_last + to_end;
        if moved > 0.0 {
            small.chord = Length::from_mm(round_up(small.chord.mm() + round_up(moved)));
        }
        (small.params, small.points) = kept.into_iter().unzip();
        let whole = is_loop(start, &small.points);
        *out = small;
        return whole;
    }
    if out.basis.is_none() {
        return true;
    }
    stations.extend_from_slice(&put);
    stations.sort_unstable_by(f64::total_cmp);
    for w in stations.windows(2) {
        let &[a, b] = w else { continue };
        if !put.contains(&a) && !put.contains(&b) {
            continue;
        }
        let (pa, pb) = (point(a), point(b));
        for f in [0.25, 0.5, 0.75] {
            let off = scx_num::line::distance_to_segment(point(a + f * (b - a)), pa, pb);
            out.chord = out.chord.max(Length::from_mm(off + zone));
        }
    }
    true
}

/// The square of [`crate::face::LEAST_HEIGHT`], for [`is_loop`].
const LOOP_LEAST: f64 = crate::face::LEAST_HEIGHT * crate::face::LEAST_HEIGHT;

/// Whether the closed polyline from `at` through `points` and back is a loop: the points beside
/// each other apart, none back at `at` on the way (two loops, not one), and some triangle on `at` as high over its longest side as a face's
/// triangulation takes ([`crate::face::LEAST_HEIGHT`]).
fn is_loop(at: Point3, points: &[Point3]) -> bool {
    let square = |v: scx_num::vector3d::Vec3| v.dot(v);
    let longest = points.iter().map(|p| square(*p - at)).fold(0.0, f64::max);
    let ring = || core::iter::once(at).chain(points.iter().copied());
    let apart = ring()
        .zip(ring().skip(1).chain([at]))
        .all(|(p, q)| square(q - p) > LOOP_LEAST * longest);
    let Some(far) = points
        .iter()
        .find(|p| square(**p - at) >= longest)
        .map(|p| *p - at)
    else {
        return false;
    };
    let once = points
        .iter()
        .all(|p| square(*p - at) > LOOP_LEAST * longest);
    // Twice a triangle's area is its height times its side.
    let wide = |p: &Point3| square(far.cross(*p - at)) > LOOP_LEAST * longest * longest;
    apart && once && points.iter().any(wide)
}

/// Splits `samples`' segments, at the middle of their parameters, until none is longer than
/// the size field asks at its chord's middle (the pin's `bisect_at`). Only adds samples, so
/// the chord, angle and edge-length bounds the counts proved still hold; the counts are
/// unchanged where the field asks for nothing or no less.
pub(crate) fn grade(
    point: impl Fn(f64) -> Point3,
    lo: f64,
    hi: f64,
    ends: impl ExactSizeIterator<Item = (f64, Point3)>,
    ask: &Ask,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<f64>, Vec<Point3>), TessError> {
    /// A segment halved this often is a billionth of the edge: the zone floor stops it first.
    const DEPTH: u32 = 40;
    let mut params = Vec::with_capacity(ends.len());
    let mut points = Vec::with_capacity(ends.len());
    let mut a = (lo, point(lo));
    for next in ends.chain([(hi, point(hi))]) {
        stop.check()?;
        halve(
            &point,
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
    Ok((params, points))
}

/// Pushes the samples strictly between `a` and `b` that [`grade`] asks.
#[allow(clippy::too_many_arguments)]
fn halve(
    point: &impl Fn(f64) -> Point3,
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
    let m = (tm, point(tm));
    halve(
        point,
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
        point,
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

/// `steps` as neighbours in order, cut at every end of theirs: over each the least of the steps
/// that hold there, infinite where none does. Several faces' steps overlap; here each place is
/// read once.
fn cells(
    steps: &[Step],
    poll: &mut impl FnMut() -> Result<(), CurveSampleError>,
) -> Result<Vec<Step>, CurveSampleError> {
    let mut order = steps.to_vec();
    order.sort_unstable_by(|a, b| a.lo.total_cmp(&b.lo));
    let mut ends: Vec<f64> = steps.iter().flat_map(|s| [s.lo, s.hi]).collect();
    ends.sort_unstable_by(f64::total_cmp);
    ends.dedup();
    let mut coming = order.into_iter().peekable();
    // The steps begun and, at the top, not over, the least first. A step is no less than 0, where
    // the bits are in the numbers' order.
    let mut open = BinaryHeap::new();
    let mut out = Vec::with_capacity(ends.len());
    for w in ends.windows(2) {
        let &[lo, hi] = w else {
            continue;
        };
        poll()?;
        while let Some(s) = coming.next_if(|s| s.lo <= lo) {
            open.push(Reverse((s.most.max(0.0).to_bits(), s.hi.to_bits())));
        }
        while open
            .peek()
            .is_some_and(|Reverse((_, end))| f64::from_bits(*end) <= lo)
        {
            open.pop();
        }
        let most = open
            .peek()
            .map_or(f64::INFINITY, |Reverse((most, _))| f64::from_bits(*most));
        out.push(Step { lo, hi, most });
    }
    Ok(out)
}

/// `p` with steps no longer than `cells` ([`cells`]) allow, to `out` (PF2649), each part with the
/// least of them over it ([`Piece::most`]). Uniform at the least step
/// anywhere on it, as before, unless cutting it where the steps' intervals end inside it, each
/// part given its share of `p`'s count or more as its own steps ask, needs fewer segments: a
/// face fine only near one end of a long edge asked for its finest step all along it.
///
/// A step's end within `near` of the piece's end or of a cut already made is that cut (PF2856):
/// the steps' intervals are a pcurve's, cut by rounded arithmetic, so one meant to end at a knot
/// can land a few ulps inside the piece that ends there, and a part that short holds two samples
/// at one point, which a planar face's boundary refuses as a duplicate. Dropping such a cut
/// joins the sliver to its neighbour, whose step is the least over both (every cell meeting the
/// part is read), so every step still holds.
///
/// A cell is read twice for a piece at most, and once more for each cut inside it; pieces that lie
/// in order share no cell but the one they meet in. So the work of an edge grows with its pieces
/// and its cells together, not with their product.
fn stepped(
    p: Piece,
    cells: &[Step],
    near: f64,
    out: &mut Vec<Piece>,
    poll: &mut impl FnMut() -> Result<(), CurveSampleError>,
) -> Result<(), CurveSampleError> {
    let len = p.hi - p.lo;
    let from = cells.partition_point(|c| c.hi <= p.lo);
    let (mut upto, mut most) = (from, f64::INFINITY);
    while let Some(c) = cells.get(upto).filter(|c| c.lo < p.hi) {
        poll()?;
        most = most.min(c.most);
        upto += 1;
    }
    let n = whole(len / most)?;
    if p.count >= n {
        out.push(Piece { most, ..p });
        return Ok(());
    }
    let over = cells.get(from..upto).unwrap_or_default();
    // In order, as the cells are.
    let mut cuts: Vec<f64> = over
        .iter()
        .flat_map(|c| [c.lo, c.hi])
        .filter(|&t| p.lo + near < t && t < p.hi - near)
        .collect();
    cuts.dedup_by(|t, kept| *t - *kept <= near);
    let mut parts = Vec::with_capacity(cuts.len() + 1);
    let mut lo = p.lo;
    let mut left = over.iter().peekable();
    for hi in cuts.into_iter().chain([p.hi]) {
        let share = whole(p.count as f64 * (hi - lo) / len)?;
        let mut own = f64::INFINITY;
        while let Some(c) = left.peek().filter(|c| c.lo < hi) {
            poll()?;
            own = own.min(c.most);
            if c.hi > hi {
                break;
            }
            left.next();
        }
        parts.push(Piece {
            lo,
            hi,
            count: share.max(whole((hi - lo) / own)?),
            most: own,
            ..p
        });
        lo = hi;
    }
    if parts.iter().map(|q| q.count).sum::<u64>() < n {
        out.extend(parts);
    } else {
        out.push(Piece {
            count: n,
            most,
            ..p
        });
    }
    Ok(())
}

/// The samples of `curve` over `[lo, hi]` holding `need`.
fn samples(
    curve: &Curve,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeSamples, CurveSampleError> {
    samples_with(curve, lo, hi, need, budget, stop, None, |_| None)
}

#[allow(clippy::too_many_arguments)]
fn samples_with(
    curve: &Curve,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
    stop: &Stop,
    memo: Option<(&mut Wires, EdgeId)>,
    previous: impl FnOnce(&[f64]) -> Option<Vec<Point3>>,
) -> Result<EdgeSamples, CurveSampleError> {
    // The edge chord's bound site (PF3519, PF3773, PF4335): the closed forms and the NURBS
    // enclosures prove the chord, or, where the mode takes the site, the pin's sampling
    // measures it (`solidcore_tess::mesher::edges::sample_edge_sized`): a line divided evenly
    // by its faces' size, any other curve bisected.
    if !matches!(
        curve,
        Curve::Line(_)
            | Curve::Circle(_)
            | Curve::Ellipse(_)
            | Curve::Parabola(_)
            | Curve::Hyperbola(_)
            | Curve::Nurbs(_)
    ) {
        return Err(CurveSampleError::CurveKind {
            kind: CurveKind::of(curve),
        });
    }
    let est = need.edges.fork_bound(
        BoundSite::SampledEdgeChord,
        budget,
        (),
        |budget, ()| Ok::<_, Infallible>(proved(curve, lo, hi, need, budget, memo)),
        |budget, lic, ()| sampled::edge(lic, curve, lo, hi, need, budget),
    );
    let est = match est {
        Ok(est) => est,
        Err(never) => match never {},
    };
    let (plan, stamp) = est.into_parts();
    let basis = stamp.into_basis();
    let plan = plan?;
    let (params, worst) = placed(plan.pieces, need, budget, &mut || Ok(stop.check()?))?;
    let points = if params.is_empty() {
        Vec::new()
    } else {
        match previous(&params) {
            Some(points) => points,
            None => params
                .iter()
                .map(|&t| stop.check().map(|()| curve.point(t)))
                .collect::<Result<_, _>>()?,
        }
    };
    Ok(EdgeSamples {
        params,
        points,
        chord: Length::from_mm(plan.chord.max(worst)),
        basis,
        short: false,
    })
}

/// The parameters of a plan's `pieces`, which lie in order, once the faces' steps and breaks
/// have cut them, and the most any step leaves the curve ([`emitted`]).
///
/// Charges a unit a face's step and a break before it reads them, and polls before each thing it
/// reads; the work grows with the two and the segments together.
fn placed(
    mut pieces: Vec<Piece>,
    need: &Need,
    budget: &mut Budget,
    poll: &mut impl FnMut() -> Result<(), CurveSampleError>,
) -> Result<(Vec<f64>, f64), CurveSampleError> {
    budget.charge((need.param_steps.len() + need.breaks.len()) as u64)?;
    // A cut within a billionth of the curve's span of a cut already made (another face's
    // crossing, a piece's end) is that cut: two samples there would be one point in `uv`.
    let span = match (pieces.first(), pieces.last()) {
        (Some(a), Some(b)) => b.hi - a.lo,
        _ => 0.0,
    };
    let near = 1e-9 * span;
    if !need.param_steps.is_empty() {
        // More segments than the curve's own need: its chord bound still holds, each step
        // inside one it holds for.
        let cells = cells(&need.param_steps, poll)?;
        let mut out = Vec::with_capacity(pieces.len());
        for p in pieces {
            poll()?;
            stepped(p, &cells, near, &mut out, poll)?;
        }
        pieces = out;
    }
    if !need.breaks.is_empty() {
        pieces = broken(pieces, &need.breaks, near, poll)?;
    }
    emitted(&pieces, budget, poll)
}

/// `pieces` with each of `breaks` a sample: its piece cut there, each part's count its share,
/// rounded up. Both lie in order, and are read once.
fn broken(
    pieces: Vec<Piece>,
    breaks: &[f64],
    near: f64,
    poll: &mut impl FnMut() -> Result<(), CurveSampleError>,
) -> Result<Vec<Piece>, CurveSampleError> {
    let mut out = Vec::with_capacity(pieces.len() + breaks.len());
    let mut left = breaks.iter().copied().peekable();
    let mut cut = f64::NEG_INFINITY;
    for mut p in pieces {
        poll()?;
        while let Some(t) = left.next_if(|&t| t - cut <= near || t < p.hi - near) {
            poll()?;
            if t - cut <= near || t <= p.lo + near {
                continue;
            }
            let f = (t - p.lo) / (p.hi - p.lo);
            let n = p.count as f64;
            out.push(Piece {
                hi: t,
                count: whole(n * f)?,
                ..p
            });
            p = Piece {
                lo: t,
                count: whole(n * (1.0 - f))?,
                ..p
            };
            cut = t;
        }
        out.push(p);
    }
    Ok(out)
}

/// The Prove arm of the edge chord's bound site: each kind's count by its closed form, a
/// NURBS curve's by its enclosures.
fn proved(
    curve: &Curve,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
    memo: Option<(&mut Wires, EdgeId)>,
) -> Result<Plan, CurveSampleError> {
    match curve {
        Curve::Line(l) => line(l.direction().length() * (hi - lo), lo, hi, need),
        Curve::Circle(c) => conic(c.radius().mm(), c.radius().mm(), lo, hi, need),
        Curve::Ellipse(e) => {
            let (x, y) = (e.semi_x().mm(), e.semi_y().mm());
            conic(x, y, lo, hi, need)
        }
        Curve::Parabola(p) => open_conic(Open::Parabola(p.focal().mm()), lo, hi, need),
        Curve::Hyperbola(h) => {
            let (a, b) = (h.semi_x().mm(), h.semi_y().mm());
            open_conic(Open::Hyperbola(a, b), lo, hi, need)
        }
        Curve::Nurbs(n) => nurbs(n, lo, hi, need, budget, memo),
        other => Err(CurveSampleError::CurveKind {
            kind: CurveKind::of(other),
        }),
    }
}

/// The longest segment of an edge by its face's curvature: `Err` names a kind with no bound.
fn face_need(surface: &Surface, spec: &TessSpec) -> Result<f64, SurfaceKind> {
    let kappa = match surface {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => return Ok(f64::INFINITY),
        Surface::Sphere(s) => 1.0 / s.radius().mm(),
        // Round the axis a torus may bend tighter than its tube ([`tighter_round_axis`]), at a
        // pole without bound: that bend is bounded at each triangle's own ring, and a parallel's
        // segments by theirs ([`crate::curved::torus_line_length`]).
        Surface::Torus(t) => 1.0 / t.minor().mm(),
        other => return Err(SurfaceKind::of(other)),
    };
    let rho = 1.0 / kappa;
    let chord = chord_side(rho, spec);
    // The turning bound at the face's tightest radius.
    Ok(spec.angle_at(rho).map_or(chord, |a| chord.min(a / kappa)))
}

/// The curved faces' lattice side (`SIDE` of the equilateral side whose enclosing circle the
/// chord allows on a sphere of radius `rho`): a boundary segment no longer leaves a triangle
/// on it room to pass without being obtuse.
pub(crate) fn chord_side(rho: f64, spec: &TessSpec) -> f64 {
    let c = spec.chord().mm().min(rho);
    crate::curved::SIDE * sqrt(3.0) * sqrt(c * (2.0 * rho - c))
}

/// [`face_need`]'s chord side alone, on a ring torus (its tube's): the bound
/// [`crate::curved::torus_line_length`] is read with.
fn chord_need(surface: &Surface, spec: &TessSpec) -> f64 {
    match surface {
        Surface::Torus(t) => chord_side(t.minor().mm(), spec),
        _ => f64::INFINITY,
    }
}

/// What one edge's segments must hold.
struct Need {
    /// The mode the curve is held to the chord under: by its closed form or enclosures
    /// ([`proved`]) or, where it takes the bound site `SampledEdgeChord`, by the sag measured
    /// ([`sampled::bisected`]; a line divided by its faces' size, [`sampled::even`]).
    edges: Proofs,
    chord: f64,
    angle: Option<f64>,
    /// The sag no segment is divided under for `angle` ([`TessSpec::angle_floor`]); `0.0`
    /// for none. A NURBS edge keeps `angle` everywhere.
    floor: f64,
    edge_length: Option<f64>,
    /// How far `C'` lies from that of the curve the bounds read (a NURBS edge's, its spans
    /// merged).
    slope: f64,
    face_len: f64,
    /// The longest a Sample arm's segment may be ([`sampled::bisected`]): the side across its sampled
    /// faces' sharpest bends ([`Rules::bend_side`]); infinite for none, and on the other arms.
    bend_len: f64,
    /// The longest a Sample arm's segment may be by its faces' sizes (the pin's `edge_h` in
    /// `mesher::prepare`: the smaller of its faces' `mesher::size::face_size`, a plane's
    /// none): a sampled grid's [`Grid::display_size`], an analytic face's
    /// [`Rules::display_cap`]. Infinite for none (a free curve, an edge between planes, a
    /// proved plan).
    pin_len: f64,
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

impl Need {
    /// The longest a Sample arm's segment may be ([`sampled`]): the pin's `edge_h`
    /// ([`Need::pin_len`]), the side across a sampled face's sharpest bend (PF3519,
    /// [`Need::bend_len`]) and the spec's edge length where it asks one.
    fn sampled_len(&self) -> f64 {
        self.pin_len
            .min(self.bend_len)
            .min(self.edge_length.unwrap_or(f64::INFINITY))
    }
}

/// Deepest bisection of one segment by [`sampled::bisected`] (the pin's `mesher::edges::MAX_DEPTH`).
const SAMPLED_DEPTH: u32 = 24;

/// Most segments [`sampled::bisected`] makes of one edge (the pin's `mesher::edges::MAX_EDGE_NODES`).
const SAMPLED_SEGMENTS: usize = 20_000;

/// The most of its curve's turn one sampled segment may span: a quarter turn, with the pin's
/// rounding room (`mesher::edges::QUARTER_TURN`).
const QUARTER_TURN: f64 = HALF_PI * (1.0 + 1e-9);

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
    /// What each step is held to once its parameters are rounded ([`emitted`]). `None` for a
    /// sampled piece, which claims nothing.
    hold: Option<Hold>,
    /// The longest step the faces allow anywhere on the piece ([`stepped`]), infinite for none.
    /// A part cut off it keeps it.
    most: f64,
}

/// The limits a step of a piece keeps, and the bounds they are read by.
#[derive(Debug, Clone, Copy)]
struct Hold {
    /// The most the sag may be ([`sag`]).
    chord: f64,
    /// What a merged curve adds to the sag.
    gap: f64,
    /// A circle's radius or an ellipse's larger semi-axis, by which a step's sag is read, its
    /// parameter an angle; `None` for the other kinds ([`sag`]).
    arc: Option<f64>,
    /// Whether one segment more is tried before a step over is halved. Not on a closed form:
    /// its samples stay where the pin's are ([`halvings`]), with the halves between them.
    more: bool,
    /// The most a step times `speed` may be.
    len: f64,
    speed: f64,
    /// The most a step times `rate` may be.
    angle: f64,
    rate: f64,
}

impl Piece {
    /// Where the `i`-th of `n` equal steps ends, as rounded.
    fn end(&self, i: u64, n: u64) -> f64 {
        if i == n {
            self.hi
        } else {
            self.lo + (self.hi - self.lo) * (i as f64 / n as f64)
        }
    }

    /// The most a step `w` wide leaves the curve, where it keeps every limit of the piece.
    fn held(&self, h: &Hold, w: f64) -> Option<f64> {
        let sag = h
            .arc
            .map_or_else(|| sag(self.m2, self.kink, w), |a| arc_sag(a, w));
        (sag <= h.chord && w * h.speed <= h.len && w * h.rate <= h.angle && w <= self.most)
            .then_some(sag + h.gap)
    }

    /// `n` equal steps: their parameters strictly inside to `params`, and the most any leaves the
    /// curve; `None`, and `params` as it was, where one is over as rounded.
    fn even(
        &self,
        h: &Hold,
        n: u64,
        params: &mut Vec<f64>,
        poll: &mut impl FnMut() -> Result<(), CurveSampleError>,
    ) -> Result<Option<f64>, CurveSampleError> {
        let from = params.len();
        let (mut a, mut worst) = (self.lo, 0.0_f64);
        for i in 1..=n {
            poll()?;
            let b = self.end(i, n);
            let Some(off) = self.held(h, width(a, b)).filter(|_| a < b) else {
                params.truncate(from);
                return Ok(None);
            };
            worst = worst.max(off);
            if i < n {
                params.push(b);
            }
            a = b;
        }
        Ok(Some(worst))
    }

    /// The piece's own equal steps, each that is over as rounded halved until its parts hold;
    /// else as [`Self::even`].
    fn halved(
        &self,
        h: &Hold,
        params: &mut Vec<f64>,
        budget: &mut Budget,
        poll: &mut impl FnMut() -> Result<(), CurveSampleError>,
    ) -> Result<f64, CurveSampleError> {
        let (mut a, mut worst) = (self.lo, 0.0_f64);
        let mut stack = Vec::new();
        for i in 1..=self.count {
            stack.push(self.end(i, self.count));
            while let Some(&b) = stack.last() {
                poll()?;
                if let Some(off) = self.held(h, width(a, b)) {
                    if a < b {
                        worst = worst.max(off);
                        if b < self.hi {
                            params.push(b);
                        }
                    }
                    a = b;
                    stack.pop();
                    continue;
                }
                let m = a + 0.5 * (b - a);
                if !(a < m && m < b) {
                    return Err(CurveSampleError::NoBound);
                }
                budget.charge(1)?;
                stack.push(m);
            }
        }
        Ok(worst)
    }
}

/// The room a closed form's length and turn limits are held with: the pin's for a quarter turn
/// ([`QUARTER_TURN`]). Its equal steps often meet one of them exactly (a quarter arc in two at 45
/// degrees), and would otherwise be halved for their last digit. The chord has none.
const EVEN: f64 = 1.0 + 1e-9;

impl Hold {
    /// What the steps of a closed form keep: the chord, the lengths at the speed `speed`, and no
    /// step over `turn`.
    fn closed(need: &Need, arc: Option<f64>, speed: f64, turn: f64) -> Self {
        let len = need.face_len.min(need.edge_length.unwrap_or(f64::INFINITY));
        Self {
            chord: need.chord,
            gap: 0.0,
            arc,
            more: false,
            len: len * EVEN,
            speed,
            angle: turn * EVEN,
            rate: 1.0,
        }
    }
}

/// How far a step `w` of a circle of radius `a` leaves it, or at most of an ellipse whose larger
/// semi-axis that is.
fn arc_sag(a: f64, w: f64) -> f64 {
    let s = sin(w / 4.0);
    2.0 * a * s * s
}

/// `b - a`, rounded up where it is not exact.
fn width(a: f64, b: f64) -> f64 {
    let w = b - a;
    if two_sum_error(b, -a, w) > 0.0 {
        w.next_up()
    } else {
        w
    }
}

/// The parameters strictly inside `pieces`, in order, and the most any step between two
/// neighbours leaves the curve, 0 where no piece says ([`Piece::hold`]).
///
/// A piece's count is priced at its equal step, and its parameters are rounded one by one: on
/// an interval a few roundings wide a step can come out far wider than that. So each step is
/// held to the piece's limits as it came out. Where one is over, a NURBS piece takes one segment
/// more; where that is not enough, and on the closed forms at once, each step over is halved.
///
/// Charges a unit a step before it is laid, again for each further try, and polls before each.
///
/// # Errors
///
/// [`CurveSampleError::NoBound`] where a step is over and no number lies inside it.
fn emitted(
    pieces: &[Piece],
    budget: &mut Budget,
    poll: &mut impl FnMut() -> Result<(), CurveSampleError>,
) -> Result<(Vec<f64>, f64), CurveSampleError> {
    let segments = pieces.iter().map(|p| p.count).sum::<u64>();
    budget.charge(segments)?;
    let mut params = Vec::with_capacity(usize::try_from(segments).unwrap_or(0));
    let mut worst = 0.0_f64;
    for (k, p) in pieces.iter().enumerate() {
        if k > 0 {
            params.push(p.lo);
        }
        let Some(h) = &p.hold else {
            for i in 1..p.count {
                poll()?;
                params.push(p.end(i, p.count));
            }
            continue;
        };
        let mut laid = p.even(h, p.count, &mut params, poll)?;
        if laid.is_none() && h.more {
            budget.charge(p.count + 1)?;
            laid = p.even(h, p.count + 1, &mut params, poll)?;
        }
        let off = if let Some(off) = laid {
            off
        } else {
            budget.charge(p.count)?;
            p.halved(h, &mut params, budget, poll)?
        };
        worst = worst.max(off);
    }
    Ok((params, worst))
}

struct Plan {
    pieces: Vec<Piece>,
    chord: f64,
}

/// `x` segments rounded up, refused past [`MAX_SEGMENTS`].
fn whole(x: f64) -> Result<u64, CurveSampleError> {
    if x.is_finite() && x <= MAX_SEGMENTS {
        Ok(x.ceil().max(1.0) as u64)
    } else {
        Err(CurveSampleError::TooFine { needed: x })
    }
}

fn line(length: f64, lo: f64, hi: f64, need: &Need) -> Result<Plan, CurveSampleError> {
    let by_edge = need.edge_length.map_or(1.0, |l| length / l);
    let count = whole(by_edge.max(length / need.face_len))?;
    Ok(Plan {
        pieces: vec![Piece {
            lo,
            hi,
            count,
            m2: 0.0,
            kink: 0.0,
            hold: Some(Hold::closed(need, None, length / (hi - lo), f64::INFINITY)),
            most: f64::INFINITY,
        }],
        chord: 0.0,
    })
}

/// A circle or ellipse with semi-axes `x` and `y` over `[lo, hi]`. The
/// larger semi-axis bounds the chord error even on a short trim.
fn conic(x: f64, y: f64, lo: f64, hi: f64, need: &Need) -> Result<Plan, CurveSampleError> {
    let a = x.max(y);
    let ratio = x.min(y) / a;
    let span = hi - lo;
    let mut step = HALF_PI * ratio;
    let mut speed = a;
    // On a short trim near the tip of a long ellipse the fastest
    // turn lasts for only a small fraction of the run. Enclose the
    // dot product of *any two* tangents over this run in the ellipse's
    // own frame. A positive lower bound proves the quarter turn rule
    // over the entire arc. The upper bound encloses squared speed.
    if ratio < 1.0 && span < HALF_PI && span > step {
        use scx_num::trig::Trig;
        let (sin, cos) = Ivl::new(lo, hi).sin_cos();
        let u = sin * Ivl::from(x);
        let v = cos * Ivl::from(y);
        let dot = u * u + v * v;
        if dot.lo > 0.0 {
            step = HALF_PI;
        }
        speed = speed.min(dot.sqrt().hi);
    }
    // The bluntest radius, `a² / b`, sags the most over a turn: the floor widens the bound the
    // least there.
    if let Some(angle) = crate::spec::turn_at(need.angle, need.floor, a / ratio) {
        step = step.min(angle * ratio);
    }
    let turn = step;
    if need.chord < 2.0 * a {
        step = step.min(4.0 * asin(sqrt(need.chord / (2.0 * a))));
    }
    if let Some(l) = need.edge_length {
        step = step.min(l / speed);
    }
    step = step.min(need.face_len / speed);
    let mut count = whole(span / step)?.max(need.least);
    let sag = |n: u64| arc_sag(a, span / n as f64);
    let mut bumps = 0;
    while sag(count) > need.chord {
        if bumps == MAX_BUMPS {
            return Err(CurveSampleError::Sagitta);
        }
        bumps += 1;
        count += 1;
    }
    // perf: up to twice the closed-form count's segments on a conic edge (about 1.4 times on
    // average), and the triangles of the faces beside it with them: the pin's count (PF4652).
    let count = halvings(count, need.least)?;
    Ok(Plan {
        pieces: vec![Piece {
            lo,
            hi,
            count,
            m2: 0.0,
            kink: 0.0,
            hold: Some(Hold::closed(need, Some(a), speed, turn)),
            most: f64::INFINITY,
        }],
        chord: sag(count),
    })
}

/// `count` raised to the pin's count for a conic (PF4652): the pin bisects every curved edge
/// (`solidcore_tess::mesher::edges::bisect_at`) from `initial` equal parameter steps, four on a
/// closed edge and one on an open one, so its samples lie on the steps `initial · 2^k` divide
/// the interval into. A conic's closed-form count, `count`, is raised to the least such
/// `initial · 2^k` (`least` three or more: a closed edge). The samples then fall where the
/// pin's do: an open arc's middle and a closed circle's quarter points are samples, so an
/// edge's mesh reaches the extremes the pin's reaches (a screw's side in a drawing view).
/// More segments only, each a whole number of the proved ones' steps or less: the chord,
/// angle and length bounds `count` holds still hold.
fn halvings(count: u64, least: u64) -> Result<u64, CurveSampleError> {
    let initial: u64 = if least >= 3 { 4 } else { 1 };
    let steps = count.div_ceil(initial).next_power_of_two();
    whole(initial as f64 * steps as f64)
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
/// ([`TessSpec::angle_floor`] widening it), none is longer than the length bounds, and a chord over a
/// step `s` stays within `M2 s² / 8` of the arc each way ([`open_bounds`]): the remainder of
/// linear interpolation across the chord, `C''` weighted by a kernel of mass `s² / 8` at
/// most. Turning less than a quarter, the arc is a graph over its chord, so that distance
/// from the chord's line is its distance from the segment, each way.
fn open_conic(open: Open, lo: f64, hi: f64, need: &Need) -> Result<Plan, CurveSampleError> {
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
            return Err(CurveSampleError::TooFine {
                needed: f64::INFINITY,
            });
        }
        let mut step = HALF_PI / turn;
        if let Some(angle) = crate::spec::turn_at(need.angle, need.floor, rho) {
            step = step.min(angle / turn);
        }
        let hold = Hold::closed(need, None, m1, step);
        if m2 > 0.0 {
            step = step.min(sqrt(8.0 * need.chord / m2));
        }
        if let Some(l) = need.edge_length {
            step = step.min(l / m1);
        }
        step = step.min(need.face_len / m1);
        let width = q - p;
        let mut count = whole(width / step)?;
        let sag = |c: u64| {
            let s = width / c as f64;
            m2 * s * s / 8.0
        };
        let mut bumps = 0;
        while sag(count) > need.chord {
            if bumps == MAX_BUMPS {
                return Err(CurveSampleError::Sagitta);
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
            hold: Some(hold),
            most: f64::INFINITY,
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
    owner: &std::sync::Arc<NurbsCurve<3>>,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
    memo: Option<(&mut Wires, EdgeId)>,
) -> Result<Plan, CurveSampleError> {
    // The bounds read the same curve with its weights near one: the same to the bit but
    // where huge weights overflow its derivatives' sums (PF1833).
    let curve = owner.as_ref();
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
        let plan = spans(&c.shape, lo, hi, &read, budget).map(|mut plan| {
            plan.chord += 2.0 * c.gap;
            for h in plan.pieces.iter_mut().filter_map(|p| p.hold.as_mut()) {
                h.gap = 2.0 * c.gap;
            }
            plan
        });
        // Where the merged curve's tangent may stop, the curve's own bounds can still hold.
        if !matches!(plan, Err(CurveSampleError::NoBound)) {
            return plan;
        }
    }
    if let Some((wires, id)) = memo
        && budget.limit() == u64::MAX
    {
        if curve.points().len() > 256 {
            return spans(curve, lo, hi, need, budget);
        }

        let mut replay = Replay::for_edge(owner, wires.prior.get(&id).map(AsRef::as_ref));
        let plan = spans_cached(curve, lo, hi, need, budget, Some(&mut replay))?;
        replay
            .new
            .bounds
            .sort_unstable_by_key(|(f, x)| (x.lo.to_bits(), x.hi.to_bits(), *f));
        wires.put(id, std::sync::Arc::new(replay.new));
        return Ok(plan);
    }
    spans(curve, lo, hi, need, budget)
}

/// [`nurbs`] on `curve`, its own or the merged one.
fn spans(
    curve: &NurbsCurve<3>,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
) -> Result<Plan, CurveSampleError> {
    spans_cached(curve, lo, hi, need, budget, None)
}

// Geometric derivative enclosures depend on the immutable curve and
// interval, not the requested chord. Keep one generation. Weak ownership
// guards against allocation reuse without retaining old control nets.
// Splitting, merging and the allowance test always run on the new spec.
#[derive(Debug)]
struct Runs {
    owner: std::sync::Weak<NurbsCurve<3>>,
    bounds: Vec<(u64, Bound)>,
}
type Book = std::collections::BTreeMap<EdgeId, std::sync::Arc<Runs>>;
#[derive(Default, Debug, Clone)]
pub(crate) struct Wires {
    trims: grid::Trims,
    prior: std::sync::Arc<Book>,
    next: Book,
    used: usize,
}
impl Wires {
    pub(crate) fn advance(&mut self) {
        self.trims.advance();
        self.prior = std::sync::Arc::new(std::mem::take(&mut self.next));
        self.used = 0;
    }
    fn put(&mut self, id: EdgeId, item: std::sync::Arc<Runs>) {
        let cost = item.bounds.len() + 1;
        if cost + self.used <= 32768 && !item.bounds.is_empty() {
            self.used += cost;
            self.next.insert(id, item);
        }
    }
}

struct Replay<'a> {
    old: Option<&'a Runs>,
    new: Runs,
    cubic: Option<Box<CubicSpan>>,
}
impl<'a> Replay<'a> {
    fn for_edge(owner: &std::sync::Arc<NurbsCurve<3>>, prior: Option<&'a Runs>) -> Self {
        let owner = std::sync::Arc::downgrade(owner);
        let old = prior.filter(|x| x.owner.ptr_eq(&owner));
        Self {
            old,
            new: Runs {
                owner,
                bounds: vec![],
            },
            cubic: None,
        }
    }
    fn lookup(&mut self, a: f64, b: f64, fan: u64) -> Option<Bound> {
        let old = self.old?;
        let idx = old
            .bounds
            .binary_search_by_key(&(a.to_bits(), b.to_bits(), fan), |(f, x)| {
                (x.lo.to_bits(), x.hi.to_bits(), *f)
            })
            .ok()?;

        Some(old.bounds.get(idx)?.1)
    }
}
fn spans_cached(
    curve: &NurbsCurve<3>,
    lo: f64,
    hi: f64,
    need: &Need,
    budget: &mut Budget,
    mut memo: Option<&mut Replay>,
) -> Result<Plan, CurveSampleError> {
    let mut cuts = vec![lo];
    for &k in curve.knots() {
        if k > lo && k < hi && cuts.last().is_some_and(|&last| k > last) {
            cuts.push(k);
        }
    }
    cuts.push(hi);
    let still = Still::of(curve);
    // The control fan only bounds the optional turning limit.
    // Preserve the usual C' jump and corner tests at knots. The
    // sampled bisection route requests its own initial fans.
    let fans = need.angle.map(|_| Fans::of(curve));
    let mut runs: Vec<Bound> = Vec::new();
    for w in cuts.windows(2) {
        if let &[a, b] = w {
            let fan = fans.as_ref().map_or(f64::INFINITY, |s| s.over(a, b));
            let multiple = memo
                .as_deref_mut()
                .and_then(|r| r.prepare_cubic(curve, a, b))
                .is_some_and(|s| s.needs_multiple(b - a, need));
            #[cfg(test)]
            if multiple {
                assert!(quick_span(curve, a, b, fan).is_none_or(|q| q.raw(need) > 1.));
            }
            if !multiple
                && let Some(q) = quick_span(curve, a, b, fan)
                && q.raw(need) <= 1.0
            {
                budget.charge(1)?;
                runs.push(q);
                continue;
            }
            // Below degree 3 `C''` is constant on a span: its centred enclosure is its value,
            // and the hulls add nothing but their cost.
            // perf: where the centred bounds already stop the halving, the hulls are cost
            // alone: a blossom a span and a few interval sums a half. Display mesh, release,
            // instructions:u: a fluted wall's 144 cubic edges (case 4542) 0.452G -> 0.556G
            // under Defer (the pin 0.281G), with the same mesh; 71 bodies 23.1G -> 5.5G.
            let piece = (curve.degree() > 2)
                .then(|| curve.bezier_piece(a, b))
                .flatten();
            let span = hulled(
                enclose(&mut memo, curve, still, fan, a, b, budget)?,
                piece.as_ref(),
            );
            let merged = merge(
                grow(&mut memo, curve, still, fan, (span, piece), need, 0, budget)?,
                need,
            );
            // A run with no count keeps none through `across` (it joins only runs of one
            // segment), so the plan is refused below at the first run with no count or too
            // many: refuse it now, with the same answer, before the spans after it are
            // enclosed (PF2649).
            if merged.iter().any(|r| !r.raw(need).is_finite()) {
                for run in runs.iter().chain(&merged) {
                    count(run, need)?;
                }
            }
            runs.extend(merged);
        }
    }
    let mut pieces = across(curve, runs, need, budget)?
        .into_iter()
        .map(|run| {
            count(&run, need).map(|count| Piece {
                lo: run.lo,
                hi: run.hi,
                count,
                m2: run.m2,
                kink: run.kink,
                hold: Some(run.hold(need)),
                most: f64::INFINITY,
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
            .ok_or(CurveSampleError::NoBound)?;
        widest.count += 1;
        total += 1;
    }
    if total as f64 > MAX_SEGMENTS {
        return Err(CurveSampleError::TooFine {
            needed: total as f64,
        });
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
fn count(run: &Bound, need: &Need) -> Result<u64, CurveSampleError> {
    let raw = run.raw(need);
    if !raw.is_finite() {
        return Err(CurveSampleError::NoBound);
    }
    whole(raw)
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

    /// What each step of the interval is held to, where [`Self::raw`] gives it a count.
    fn hold(&self, need: &Need) -> Hold {
        let angle = need.angle.map_or(f64::INFINITY, |a| {
            if need.slope > 0.0 {
                a - 2.0 * tilt(need, a, self.least_speed).unwrap_or(0.0)
            } else {
                a
            }
        });
        // The whole interval turns by no more, so any step does.
        let turns = self.kink > 0.0 || self.m2 == 0.0 || self.turn <= angle;
        Hold {
            chord: need.chord,
            gap: 0.0,
            arc: None,
            more: true,
            len: need.face_len.min(need.edge_length.unwrap_or(f64::INFINITY)),
            speed: self.m1 + need.slope,
            angle,
            rate: if turns { 0.0 } else { self.rate },
        }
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
#[derive(Debug)]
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
    memo: &mut Option<&mut Replay>,
    curve: &NurbsCurve<3>,
    still: Still,
    fan: f64,
    lo: f64,
    hi: f64,
    budget: &mut Budget,
) -> Result<Bound, CurveSampleError> {
    budget.charge(1)?;
    let Some(r) = memo.as_deref_mut() else {
        return Ok(enclosed(curve, still, fan, lo, hi));
    };
    let bound = r.lookup(lo, hi, fan.to_bits()).unwrap_or_else(|| {
        if !still.at(lo)
            && !still.at(hi)
            && let Some(bound) = r.cubic(curve, lo, hi, fan)
        {
            #[cfg(test)]
            assert_bound_eq(bound, enclosed(curve, still, fan, lo, hi));
            return bound;
        }
        enclosed(curve, still, fan, lo, hi)
    });
    if r.new.bounds.len() < 1024 {
        r.new.bounds.push((fan.to_bits(), bound));
    }
    Ok(bound)
}
fn enclosed(curve: &NurbsCurve<3>, still: Still, span_fan: f64, lo: f64, hi: f64) -> Bound {
    // A rational piece with no still end: the numerators' Bernstein hulls (PF1809), which
    // close on the span's own values as the piece shrinks (the interval quotient rule's
    // enclosures of a short rational piece stay many times wide), where they bound the speed
    // away from 0. The centred enclosures below are read where they do not (a still end's fan
    // needs the box of `C''`), and for a polynomial piece, whose hulls [`grow`] meets them
    // with ([`hulled`]).
    let ends_still = still.at(lo) || still.at(hi);
    if !ends_still && let Some(bound) = equal_weight_bound(curve, lo, hi, span_fan) {
        return bound;
    }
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
        return Bound {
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
        };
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
    out
}

/// `own`, a polynomial piece's bounds met with its Bernstein hulls': each the less of its
/// centred one and the hulls' ([`BezierPiece::bounds`]); `own` as it is with no `piece` (a
/// rational piece, whose enclosure already reads its hulls, [`enclose`]).
///
/// A polynomial's centred `|C''|` carries a width that shrinks only with the square of the
/// piece: on a straight or nearly straight span the width alone asked for halving down to
/// [`MAX_DEPTH`] (8191 enclosures a span, a G2 swept cut's straight rails), where the hull of
/// `C''` is near its own value at once (PF3791). The hulls of a half are its parent's split
/// by de Casteljau's algorithm ([`BezierPiece::split_at`]), so each costs a few interval
/// sums, not a blossom.
fn hulled(own: Bound, piece: Option<&BezierPiece>) -> Bound {
    let Some(b) = piece.and_then(BezierPiece::bounds) else {
        return own;
    };
    let mut out = own;
    out.m1 = out.m1.min(b.speed.hi);
    out.m2 = out.m2.min(b.bend);
    out.least_speed = out.least_speed.max(b.speed.lo);
    out.rate = if out.least_speed > 0.0 {
        out.rate
            .min(out.m2 / out.least_speed * (1.0 + 8.0 * f64::EPSILON))
    } else {
        f64::INFINITY
    };
    out
}

/// Can the two halves be proved to miss the gain threshold before
/// enclosing them? Both include `mid`, interior to a single knot span.
/// Each upper bound on speed and bend must therefore cover the values
/// at that point. A limit on turn can only raise either count. Use
/// the two actual widths and the operation order of [`Bound::raw`].
fn halves_too_costly(curve: &NurbsCurve<3>, own: &Bound, need: &Need, mid: f64, raw: f64) -> bool {
    if !raw.is_finite() {
        return false;
    }
    let length = need.face_len.min(need.edge_length.unwrap_or(f64::INFINITY));
    let floor = |speed: f64, bend: f64| {
        let chord = sqrt(bend / (8.0 * need.chord));
        let span = |h: f64| (h * (speed + need.slope) / length).max(h * chord);
        span(mid - own.lo) + span(own.hi - mid)
    };
    // A lower speed bound on the parent applies to both halves.
    if floor(own.least_speed, 0.) >= GAIN * raw {
        return true;
    }
    let (_, d) = curve.jet_over::<Ivl, 2>(Ivl::from(mid), Approach::Above);
    let [speed, bend] = d.map(|[x, y, z]| scx_num::vector3d::Vec3::new(x, y, z).norm().lo);
    speed.is_finite() && bend.is_finite() && floor(speed, bend) >= GAIN * raw
}

/// `own` as leaves: bisected while its halves need clearly fewer segments, down to
/// [`MAX_DEPTH`], and not once it is [`LEAF`] segments or less wide. A polynomial piece comes
/// with its Bernstein coefficients, its bounds met with them ([`hulled`]), and so do its
/// halves.
fn grow(
    memo: &mut Option<&mut Replay>,
    curve: &NurbsCurve<3>,
    still: Still,
    fan: f64,
    (own, piece): (Bound, Option<BezierPiece>),
    need: &Need,
    depth: u32,
    budget: &mut Budget,
) -> Result<Vec<Bound>, CurveSampleError> {
    let raw = own.raw(need);
    let mid = 0.5 * (own.lo + own.hi);
    // no half can do better where the merged curve's tilt bars every piece (PF2649)
    if depth == MAX_DEPTH || raw <= LEAF || !(own.lo < mid && mid < own.hi) || own.tilt_bars(need) {
        return Ok(vec![own]);
    }
    if halves_too_costly(curve, &own, need, mid, raw) {
        // Preserve the charge and first exhausted unit of the two probes.
        budget.charge(1)?;
        budget.charge(1)?;
        return Ok(vec![own]);
    }
    let (lp, rp) = piece
        .and_then(|p| p.split_at(mid))
        .map_or((None, None), |(l, r)| (Some(l), Some(r)));
    let left = hulled(
        enclose(memo, curve, still, fan, own.lo, mid, budget)?,
        lp.as_ref(),
    );
    let right = hulled(
        enclose(memo, curve, still, fan, mid, own.hi, budget)?,
        rp.as_ref(),
    );
    // An infinite own count always splits; a finite one only for a clear gain (an infinite
    // half keeps the parent). `raw` is never NaN: its enclosures are finite or it is
    // infinite.
    if raw.is_finite() && left.raw(need) + right.raw(need) >= GAIN * raw {
        return Ok(vec![own]);
    }
    let mut leaves = grow(memo, curve, still, fan, (left, lp), need, depth + 1, budget)?;
    leaves.extend(grow(
        memo,
        curve,
        still,
        fan,
        (right, rp),
        need,
        depth + 1,
        budget,
    )?);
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
) -> Result<Vec<Bound>, CurveSampleError> {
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
) -> Result<Option<Bound>, CurveSampleError> {
    let most = need.face_len.min(need.edge_length.unwrap_or(f64::INFINITY));
    let (h, m1, m2) = (b.hi - a.lo, a.m1.max(b.m1), a.m2.max(b.m2));
    // what the jump can only add to
    if sag(m2, a.kink + b.kink, h) > need.chord || h * m1 > most {
        return Ok(None);
    }
    budget.charge(2)?;
    let knots = curve.knots();
    let multiplicity = knots.partition_point(|&x| x <= b.lo) - knots.partition_point(|&x| x < b.lo);
    if multiplicity < curve.degree() && a.least_speed > 0. && b.least_speed > 0. {
        let joined = Bound {
            kink: round_up(a.kink + b.kink).max(f64::MIN_POSITIVE),
            turn: a.whole_turn() + b.whole_turn(),
            ..a.join(b)
        };
        return Ok((joined.raw(need) <= 1.).then_some(joined));
    }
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

/// How many equal parameter segments the Sample arm's bisection ([`sampled::bisected`]) starts
/// a NURBS `curve` over `[lo, hi]` from (PF5279): its tangent's turn there, bounded by the
/// fans ([`Fans`]) of the Bezier spans it crosses, in quarter turns ([`QUARTER_TURN`]),
/// rounded up; 1 where that is a quarter turn or less, or where a span's fan is unbounded
/// (the pin's start then, as before). The pin's bisection keeps each segment to a quarter turn
/// by the turn between its two half chords, which reads none where the segment spans whole
/// turns: a helix 16 turns long has its quarter points and middle on the ruling through its
/// ends, so its one chord, along the axis, is kept (SolidCraft's M3 thread, its edge four
/// chords along the hole). The pin's bodies cut a helix at each turn's seam; scx's do not.
/// Segments that each turn about a quarter at most cannot so line up.
fn quarter_turns(curve: &NurbsCurve<3>, lo: f64, hi: f64) -> u32 {
    // perf: PF5279, the spans' fans are read for every sampled NURBS edge: SolidCraft's M5
    // countersunk tapped plate's check plan takes 51.2M instructions for 44.1M (5.6M of it the
    // fans); the M3 plate's 78.3M, for 3.37G refusing three faces before.
    let turn: f64 = Fans::of(curve)
        .spans
        .iter()
        .filter(|&&(a, b, _)| b > lo && a < hi)
        .map(|s| s.2)
        .sum();
    let n = (turn / QUARTER_TURN).ceil();
    if n.is_finite() && n > 1.0 {
        n.min((SAMPLED_SEGMENTS - 1) as f64) as u32
    } else {
        1
    }
}

/// The sampled arm of the edge chord's bound site (`BoundSite::SampledEdgeChord`, rows PF3519,
/// PF3773 and PF4335).
mod sampled {
    use core::convert::Infallible;

    use scx_curve::Curve;
    use scx_num::budget::Budget;
    use scx_num::cert::{Licence, Unproved};
    use scx_num::fmath::{atan, tan};
    use scx_num::vector3d::Point3;

    use super::{Need, Piece, Plan, QUARTER_TURN, SAMPLED_DEPTH, SAMPLED_SEGMENTS};
    use crate::error::CurveSampleError;

    /// The Sample arm of the edge chord's bound site (PF4335): a line divided evenly
    /// ([`even`]), any other curve bisected ([`bisected`]), as the pin's
    /// `solidcore_tess::mesher::edges::sample_edge_sized`.
    pub(super) fn edge(
        lic: &Licence<'_>,
        curve: &Curve,
        lo: f64,
        hi: f64,
        need: &Need,
        budget: &mut Budget,
    ) -> Result<Unproved<Result<Plan, CurveSampleError>>, Infallible> {
        match curve {
            Curve::Line(l) => Ok(even(lic, l.direction().length() * (hi - lo), lo, hi, need)),
            _ => bisected(lic, curve, lo, hi, need, budget),
        }
    }

    /// The Sample arm of a line's samples (PF4335,
    /// [`Owed::SampledEdgeChord`](scx_num::cert::Owed::SampledEdgeChord)): the pin's
    /// `solidcore_tess::mesher::edges::sample_edge_sized` on a line, `length` divided evenly
    /// into segments no longer than [`Need::sampled_len`], one where nothing bounds them, and
    /// no more than the pin's cap ([`SAMPLED_SEGMENTS`] less one: the pin clamps, it does not
    /// refuse). A line has no chord error, so nothing is owed on its sag; what is owed is the
    /// faces' size the segments keep, the pin's and not a proved one.
    pub(super) fn even(
        lic: &Licence<'_>,
        length: f64,
        lo: f64,
        hi: f64,
        need: &Need,
    ) -> Unproved<Result<Plan, CurveSampleError>> {
        let most = (SAMPLED_SEGMENTS - 1) as f64;
        let n = (length / need.sampled_len()).ceil();
        // `n` is NaN or below one for a line of no length or no bound: one segment.
        let count = if n >= 1.0 { n.min(most) as u64 } else { 1 };
        lic.unproved(Ok(Plan {
            pieces: vec![Piece {
                lo,
                hi,
                count,
                m2: 0.0,
                kink: 0.0,
                hold: None,
                most: f64::INFINITY,
            }],
            chord: 0.0,
        }))
    }

    /// The Sample arm of a curved edge's samples (PF3519, PF4335: every curve kind but the
    /// line, [`even`]; [`Owed::SampledEdgeChord`](scx_num::cert::Owed::SampledEdgeChord)): the
    /// pin's `solidcore_tess::mesher::edges::bisect_at`. From equal segments (four on a closed curve, as
    /// the pin's; two on an open edge, scx's floor for an edge; one on an open free curve, as the
    /// pin's `curve_points`), each is halved at the middle of its
    /// parameters (a circle's or ellipse's in the pin's own: [`PinConic`], PF4723), depth first, until its chord is within the chord of the curve at its quarter
    /// points and middle, no longer than `need`'s face and edge lengths, turns no more than the
    /// angle where it sags above the angle's floor, and spans at most a quarter turn (its two half
    /// chords' turn, doubled). The lengths are [`Need::sampled_len`], the pin's `edge_h`, not
    /// the proved face need. Past [`SAMPLED_DEPTH`] halvings or [`SAMPLED_SEGMENTS`] segments a
    /// segment is kept as it is (the pin's caps). The curve between the points read is not looked
    /// at: the plan's chord is the largest sag measured, not a bound. Every segment is its own
    /// piece, so a NURBS face's steps and creases still cut it ([`samples`]).
    ///
    /// Charges one unit per segment checked. Its `Result` is the fork's arm shape; the
    /// refusal it may give (the budget's) rides inside the unproved value.
    #[allow(clippy::unnecessary_wraps)]
    pub(super) fn bisected(
        lic: &Licence<'_>,
        curve: &Curve,
        lo: f64,
        hi: f64,
        need: &Need,
        budget: &mut Budget,
    ) -> Result<Unproved<Result<Plan, CurveSampleError>>, Infallible> {
        let plan = (|| -> Result<Plan, CurveSampleError> {
            #[derive(Clone, Copy)]
            struct Seg {
                a: f64,
                b: f64,
                pa: Point3,
                pb: Point3,
                mid: Option<Point3>,
                depth: u32,
            }
            // The pin's start: four on a closed curve, one on an open free one; two on an open
            // edge, scx's floor for an edge.
            let initial: u32 = match need.least {
                0 | 1 => 1,
                2 => 2,
                _ => 4,
            };
            // The pin's quarter-turn rule from the start (PF5279): a NURBS curve turning
            // through more starts from as many equal segments as its spans' fans give it
            // quarter turns ([`super::quarter_turns`]).
            let initial = match curve {
                Curve::Nurbs(n) => initial.max(super::quarter_turns(n, lo, hi)),
                _ => initial,
            };
            let longest = need.sampled_len();
            // Segments are halved in the pin's parameter: a conic's rational one (each piece
            // `0..1` of the whole edge), any other curve's own.
            let conic = PinConic::of(lic, curve, lo, hi, initial == 4);
            let (s_lo, s_hi) = if conic.is_some() {
                (0.0, 1.0)
            } else {
                (lo, hi)
            };
            let at = |s: f64| conic.as_ref().map_or(s, |c| c.param(lic, s));
            let point = |s: f64| curve.point(at(s));
            let t_at = |i: u32| s_lo + (s_hi - s_lo) * f64::from(i) / f64::from(initial);
            let mut stack: Vec<Seg> = Vec::with_capacity(64);
            let mut pb = curve.point(hi);
            for i in (0..initial).rev() {
                let a = t_at(i);
                let pa = if i == 0 { curve.point(lo) } else { point(a) };
                stack.push(Seg {
                    a,
                    b: if i + 1 == initial { s_hi } else { t_at(i + 1) },
                    pa,
                    pb,
                    mid: None,
                    depth: 0,
                });
                pb = pa;
            }
            // A segment read: whether it holds, its sag, its middle's parameter and the
            // curve's points at its middle and quarters.
            let judge = |sg: &Seg| {
                let Seg { a, b, pa, pb, .. } = *sg;
                let m = 0.5 * (a + b);
                let pm = sg.mid.unwrap_or_else(|| point(m));
                let (q1, q3) = (point(a + 0.25 * (b - a)), point(a + 0.75 * (b - a)));
                let sag = [q1, pm, q3]
                    .iter()
                    .map(|&q| scx_num::line::distance_to_segment(q, pa, pb))
                    .fold(0.0, f64::max);
                // A half chord of no length turns nothing: the pin's `mesher::edges::turn` (not a
                // retry, the value the pin gives there).
                let bend = 2.0 * (pm - pa).angle_between(pb - pm).unwrap_or(0.0);
                // The pin's rounding room on the longest side.
                let short = pa.distance(pb) <= longest * (1.0 + 1e-9);
                let straight = need
                    .angle
                    .is_none_or(|angle| !(sag > need.floor && bend > angle));
                let fine = short && straight && bend <= QUARTER_TURN && sag <= need.chord;
                (fine || sg.depth >= SAMPLED_DEPTH, sag, m, pm, q1, q3)
            };
            let halves = |sg: &Seg, m: f64, pm: Point3, q1: Point3, q3: Point3| {
                let depth = sg.depth + 1;
                [
                    Seg {
                        a: sg.a,
                        b: m,
                        pa: sg.pa,
                        pb: pm,
                        mid: Some(q1),
                        depth,
                    },
                    Seg {
                        a: m,
                        b: sg.b,
                        pa: pm,
                        pb: sg.pb,
                        mid: Some(q3),
                        depth,
                    },
                ]
            };
            let piece = |sg: &Seg| Piece {
                lo: at(sg.a),
                hi: at(sg.b),
                count: 1,
                m2: 0.0,
                kink: 0.0,
                hold: None,
                most: f64::INFINITY,
            };
            let mut pieces: Vec<Piece> = Vec::new();
            let mut worst: f64 = 0.0;
            let start: Vec<Seg> = stack.iter().rev().copied().collect();
            while let Some(sg) = stack.pop() {
                if pieces.len() + stack.len() >= SAMPLED_SEGMENTS {
                    // perf: an edge asking more than the cap's segments is bisected again, level
                    // by level.
                    pieces.clear();
                    worst = levels(lic, start, &judge, &halves, &piece, &mut pieces, budget)?;
                    break;
                }
                budget.charge(1)?;
                let (fine, sag, m, pm, q1, q3) = judge(&sg);
                if fine {
                    worst = worst.max(sag);
                    pieces.push(piece(&sg));
                } else {
                    let [l, r] = halves(&sg, m, pm, q1, q3);
                    stack.push(r);
                    stack.push(l);
                }
            }
            Ok(Plan {
                pieces,
                chord: worst,
            })
        })();
        Ok(lic.unproved(plan))
    }

    /// A circle's or ellipse's edge as the pin holds it (PF4723): the rational quadratic arcs of
    /// its kernel's conic (`nurbs::crv_common::quadratic_arc_tol`), from the edge's start, of
    /// equal turn: four on a closed edge, else one under 91 degrees, two under 181, three under
    /// 271 and four past that (`conic_data`), on equal knot spans of `0..1`. On such an arc of
    /// turn `delta` the parameter `s` lies at `delta / 2 + 2 atan(tan(delta / 4) (2 s - 1))`
    /// from its start (the weights `1, cos(delta / 2), 1`). The pin halves an edge's segments in
    /// this parameter (`mesher::edges::bisect_at`), so a circle's segments are longer near the
    /// arcs' joints than at their middles (a closed r10 circle at chord 0.0462: 56, not 64).
    /// An ellipse's arcs are its circle's scaled (`AngleType::Circle`): the same in its own
    /// angle. Every other curve: none, halved in its own parameter.
    #[derive(Clone, Copy)]
    struct PinConic {
        lo: f64,
        hi: f64,
        arcs: f64,
        delta: f64,
        tan_quarter: f64,
    }

    impl PinConic {
        fn of(_lic: &Licence<'_>, curve: &Curve, lo: f64, hi: f64, closed: bool) -> Option<Self> {
            if !matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                return None;
            }
            let sweep = hi - lo;
            if !(sweep.is_finite() && sweep > 0.0) {
                return None;
            }
            let degrees = sweep.to_degrees();
            let arcs: u32 = if closed || degrees >= 271.0 {
                4
            } else if degrees >= 181.0 {
                3
            } else if degrees >= 91.0 {
                2
            } else {
                1
            };
            let delta = sweep / f64::from(arcs);
            Some(Self {
                lo,
                hi,
                arcs: f64::from(arcs),
                delta,
                tan_quarter: tan(0.25 * delta),
            })
        }

        /// The curve's own parameter (its angle) at the pin's `s` in `0..1`; the ends exactly.
        /// Under the Sample arm's licence.
        fn param(&self, _lic: &Licence<'_>, s: f64) -> f64 {
            if s <= 0.0 {
                return self.lo;
            }
            if s >= 1.0 {
                return self.hi;
            }
            let x = s * self.arcs;
            let k = x.floor().min(self.arcs - 1.0);
            let t = x - k;
            self.lo + self.delta * (k + 0.5) + 2.0 * atan(self.tan_quarter * (2.0 * t - 1.0))
        }
    }

    /// [`bisected`]'s segments for an edge that asks more than [`SAMPLED_SEGMENTS`]: every
    /// segment failing is halved a level at a time, and at the level that would pass the cap
    /// the room left goes to failing segments evenly spaced along the edge; a segment left
    /// unhalved is kept as it is. Depth first, the pin's bisection (`mesher::edges::bisect_at`)
    /// gives the cap's segments to the edge's start and keeps the rest of it as the few long
    /// segments left on its stack (PF4324; docs/12 `divide-cap-starves-the-range-end`). The
    /// largest sag measured. Under the licence of [`bisected`].
    fn levels<S, J, H, P>(
        _lic: &Licence<'_>,
        start: Vec<S>,
        judge: &J,
        halves: &H,
        piece: &P,
        pieces: &mut Vec<Piece>,
        budget: &mut Budget,
    ) -> Result<f64, CurveSampleError>
    where
        J: Fn(&S) -> (bool, f64, f64, Point3, Point3, Point3),
        H: Fn(&S, f64, Point3, Point3, Point3) -> [S; 2],
        P: Fn(&S) -> Piece,
    {
        // Each segment, and its sag where it holds or is kept.
        let mut segs: Vec<(S, Option<f64>)> = start.into_iter().map(|s| (s, None)).collect();
        loop {
            let mut split = Vec::new();
            for (i, (sg, done)) in segs.iter_mut().enumerate() {
                if done.is_some() {
                    continue;
                }
                budget.charge(1)?;
                let (fine, sag, m, pm, q1, q3) = judge(sg);
                if fine {
                    *done = Some(sag);
                } else {
                    split.push((i, sag, m, pm, q1, q3));
                }
            }
            let room = SAMPLED_SEGMENTS.saturating_sub(segs.len());
            if split.is_empty() || room == 0 {
                for (i, sag, ..) in split {
                    if let Some((_, done)) = segs.get_mut(i) {
                        *done = Some(sag);
                    }
                }
                break;
            }
            let n = split.len();
            let take: Vec<_> = if n <= room {
                split
            } else {
                (0..room)
                    .filter_map(|k| split.get(k * n / room).copied())
                    .collect()
            };
            let mut next = Vec::with_capacity(segs.len() + take.len());
            let mut t = take.into_iter().peekable();
            for (i, (sg, done)) in segs.into_iter().enumerate() {
                match t.peek() {
                    Some(&(j, _, m, pm, q1, q3)) if j == i => {
                        t.next();
                        let [l, r] = halves(&sg, m, pm, q1, q3);
                        next.push((l, None));
                        next.push((r, None));
                    }
                    _ => next.push((sg, done)),
                }
            }
            segs = next;
        }
        let mut worst: f64 = 0.0;
        for (sg, sag) in &segs {
            worst = worst.max(sag.unwrap_or(0.0));
            pieces.push(piece(sg));
        }
        Ok(worst)
    }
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
            edges: Proofs::Prove,
            chord,
            angle: None,
            floor: 0.0,
            edge_length: None,
            slope: 0.0,
            face_len: f64::INFINITY,
            bend_len: f64::INFINITY,
            pin_len: f64::INFINITY,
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

    fn run(curve: &Curve, lo: f64, hi: f64, need: &Need) -> Result<EdgeSamples, CurveSampleError> {
        samples(curve, lo, hi, need, &mut Budget::unlimited(), &Stop::new())
    }

    /// The polyline through the curve's ends and `s`.
    fn polyline(curve: &Curve, lo: f64, hi: f64, s: &EdgeSamples) -> Vec<Point3> {
        let mut p = vec![curve.point(lo)];
        p.extend_from_slice(s.points());
        p.push(curve.point(hi));
        p
    }

    fn small_section(curve: &Curve, hi: f64) -> (Ends, EdgeSamples) {
        let need = Need {
            angle: Some(0.04),
            zone: 1e-5,
            ..need(1e-5, 2)
        };
        let ends = Ends {
            at: [curve.point(0.0), curve.point(hi)],
            over: [0.0, hi],
            zone: need.zone,
        };
        (ends, run(curve, 0.0, hi, &need).unwrap())
    }

    /// A quarter circle about `(x, 0, 0)` of radius 512.375 * 2^-22, a small end section whose
    /// first samples lie inside the vertex zone, sampled as `sample_edge_for` does: the
    /// chord it states, and the polyline from vertex to vertex.
    fn small_end_section(x: f64) -> (f64, Vec<Point3>) {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let r = Length::from_mm(SMALL_END);
        let curve = Curve::Circle(Circle::new(at, r, Sense::Forward).unwrap());
        let (ends, mut s) = small_section(&curve, HALF_PI);
        if let Some(chord) = section_end_chord(&curve, &ends, &s, 0.04) {
            s.chord = chord;
        } else {
            assert!(clear_ends(&mut s, &ends, 2, |t| curve.point(t)));
        }
        (s.chord.mm(), polyline(&curve, 0.0, HALF_PI, &s))
    }

    /// 512.375 steps of the doubles from 2^30 to 2^31.
    const SMALL_END: f64 = 512.375 / 4_194_304.0;

    /// The circle starts at `x + SMALL_END`, and every point of the polyline has its `x` at or
    /// under some `most`, so the start is `SMALL_END - (most - x)` or more from the polyline.
    /// Both differences are exact.
    fn start_past_polyline(x: f64, polyline: &[Point3]) -> f64 {
        let most = polyline.iter().map(|p| p.x).fold(f64::MIN, f64::max);
        SMALL_END - (most - x)
    }

    #[test]
    fn a_small_end_section_near_the_origin_is_within_its_chord() {
        let (chord, polyline) = small_end_section(0.0);
        assert!(start_past_polyline(0.0, &polyline) <= chord);
        assert!(circle_gap(Point3::ORIGIN, SMALL_END, &polyline) <= chord + 1e-18);
    }

    /// At 2^30 the start's `x` rounds down by 0.375 of a step, 8.94e-8, on the vertex and on
    /// the evaluated curve alike.
    #[test]
    fn a_small_end_section_far_out_is_within_its_chord() {
        let x = 1_073_741_824.0;
        let (chord, polyline) = small_end_section(x);
        let past = start_past_polyline(x, &polyline);
        assert!(past <= chord, "the start is {past:e} off, stated {chord:e}");
    }

    /// At 2^30 a radius of 514 steps fits at the start. At the middle the two
    /// offsets in steps are 363 and less than 363.5. Their squared sum is less
    /// than 513.75 squared, so this sample alone is over a quarter step inside.
    #[test]
    fn the_chord_covers_rounding_at_an_interior_sample() {
        let step = 1.0 / 4_194_304.0;
        let o = Point3::new(1_073_741_824.0, 0.0, 0.0);
        let at = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let r = Length::from_mm(514.0 * step);
        let curve = Curve::Circle(Circle::new(at, r, Sense::Forward).unwrap());
        let (ends, s) = small_section(&curve, HALF_PI);
        let mid = s.points[s.points.len() / 2];
        assert!(mid.distance(o) < r.mm() - 0.25 * step);
        assert!(s.chord.mm() < 0.25 * step);
        let chord = section_end_chord(&curve, &ends, &s, 0.04).unwrap();
        assert!(chord.mm() >= 0.25 * step);
    }

    #[test]
    fn a_rational_section_charges_the_stored_vertex_and_checks_every_sample() {
        let curve = rational_circle(SMALL_END);
        let (mut ends, mut s) = small_section(&curve, 1.0);
        ends.at[1].z = 1e-7;
        let chord = section_end_chord(&curve, &ends, &s, 0.04).unwrap();
        let moved = ends.at[1].distance(curve.point(1.0));
        assert!(chord.mm() >= s.chord.mm() + moved);

        let middle = s.points.len() / 2;
        s.points[middle].z = 2.0 * ends.zone;
        assert!(section_end_chord(&curve, &ends, &s, 0.04).is_none());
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
                    // A step is wider than the equal one by its ends' rounding at most: a few
                    // units in the last place of the larger end, twice as much in the sag.
                    let room = 16.0 * f64::EPSILON * (0.25 + span) / h;
                    let said = s.chord().mm();
                    assert!(
                        truth <= said && said <= truth * (1.0 + room),
                        "{said} {truth}"
                    );
                    assert!(truth <= c, "r {r} c {c}: {truth}");
                    let gap = circle_gap(
                        frame().origin(),
                        r,
                        &polyline(&curve, 0.25, 0.25 + span, &s),
                    );
                    assert!(gap <= c * (1.0 + 1e-9) + 1e-12, "r {r} c {c}: gap {gap}");
                    // The pin's count (PF4652): a power of two, and half as many miss the
                    // chord, unless a floor set the count.
                    assert!(n.is_power_of_two(), "r {r} c {c} span {span}: {n}");
                    let fewer = span / (n / 2) as f64;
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

    /// An arc of 0.28125 radians whose parameter is far from its origin, where neighbouring
    /// numbers are 1/32 apart: four equal steps come out as 2, 2, 3 and 2 of them, and the third
    /// left the circle by 0.01098 mm where 0.008 was asked for and 0.00618 said (#3253's review).
    #[test]
    fn a_far_arcs_steps_are_held_to_the_chord_as_rounded() {
        let far = 140_737_488_355_328.0;
        for (lo, widths) in [
            (0.0, vec![0.070_312_5; 4]),
            (far, vec![0.0625, 0.0625, 0.0625, 0.03125, 0.0625]),
            (-far - 0.28125, vec![]),
        ] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let curve =
                    Curve::Circle(Circle::new(frame(), Length::from_mm(10.0), sense).unwrap());
                let hi = lo + 0.28125;
                let s = run(&curve, lo, hi, &need(0.008, 1)).unwrap();
                let mut ts = vec![lo];
                ts.extend_from_slice(s.params());
                ts.push(hi);
                let steps: Vec<f64> = ts.windows(2).map(|w| w[1] - w[0]).collect();
                assert!(widths.is_empty() || steps == widths, "{steps:?}");
                let gap = circle_gap(frame().origin(), 10.0, &polyline(&curve, lo, hi, &s));
                assert!(gap <= s.chord().mm() + 1e-12, "{gap} over {:?}", s.chord());
                assert!(s.chord().mm() <= 0.008 && s.owed().is_none());
            }
        }
    }

    /// Every closed form's limits on steps a few roundings wide: each holds, or is refused where
    /// no number lies inside a step over it.
    #[test]
    fn closed_forms_hold_each_limit_on_steps_a_few_roundings_wide() {
        let line = Curve::Line(scx_curve::Line::new(frame().origin(), Vec3::X).unwrap());
        let ellipse = Curve::Ellipse(
            Ellipse::new(
                frame(),
                Length::from_mm(10.0),
                Length::from_mm(6.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let far = 140_737_488_355_328.0;
        let near = 1_048_576.0;
        // The curve, its start, its speed there or a little under, and its turn.
        let cases = [
            (line, far, 1.0, 0.0),
            (circle(10.0), far, 10.0, 1.0),
            (ellipse, far, 6.0, 1.0 / 0.6),
            (parabola(5.0), near, 10.0 * near, 0.0),
            (hyperbola(2.0, 1.0), 20.0, 0.99 * 2.0 * cosh(20.0), 0.0),
        ];
        for (curve, lo, speed, rate) in cases {
            let unit = f64::next_up(lo) - lo;
            for units in 2..40_u32 {
                let hi = lo + f64::from(units) * unit;
                for most in [1.0_f64, 1.5, 2.5, 3.2] {
                    let mut asked = vec![];
                    let mut n = need(1e9, 1);
                    n.edge_length = Some(most * unit * speed);
                    asked.push(n);
                    let mut n = need(1e9, 1);
                    n.face_len = most * unit * speed;
                    asked.push(n);
                    if rate > 0.0 {
                        let mut n = need(1e9, 1);
                        n.angle = Some(most * unit * rate);
                        asked.push(n);
                    }
                    for n in asked {
                        let s = match run(&curve, lo, hi, &n) {
                            Ok(s) => s,
                            Err(e) => {
                                // The bounds are over the speed given here by less than half.
                                assert_eq!(e, CurveSampleError::NoBound);
                                assert!(most < 2.0, "{curve:?} {units} {most}");
                                continue;
                            }
                        };
                        let mut a = lo;
                        for &b in s.params().iter().chain([&hi]) {
                            assert!(a < b && b - a <= most * unit, "{curve:?} {units} {most}");
                            a = b;
                        }
                    }
                }
            }
        }
    }

    /// Limits that equal steps meet exactly are met: none is halved for a last digit.
    #[test]
    fn closed_forms_keep_an_even_count_that_meets_its_limit() {
        for turns in 0..40 {
            let lo = 0.1 * f64::from(turns);
            let mut n = need(10.0, 1);
            n.angle = Some(HALF_PI / 2.0);
            let s = run(&circle(3.0), lo, lo + HALF_PI, &n).unwrap();
            assert!(s.segments() == 2 || s.segments() == 4, "{}", s.segments());
            let s = run(&circle(3.0), 0.0, TWO_PI, &n).unwrap();
            assert_eq!(s.segments(), 8);
            let mut n = need(0.01, 1);
            n.edge_length = Some(0.5);
            let line = Curve::Line(scx_curve::Line::new(frame().origin(), Vec3::X).unwrap());
            let s = run(&line, lo, lo + 10.0, &n).unwrap();
            assert!(s.segments() == 20 || s.segments() == 21, "{}", s.segments());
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
        // Ten steps by the bound, sixteen by the pin's halvings (PF4652).
        assert_eq!(run(&circle(5.0), 0.0, 1.0, &n).unwrap().segments(), 16);
        let mut n = need(1.0, 2);
        n.edge_length = Some(0.5);
        assert_eq!(run(&circle(5.0), 0.0, 1.0, &n).unwrap().segments(), 16);
    }

    /// Ellipses of any flatness down to 1e-6, trimmed beside, across and away from their tips,
    /// from many turns off as well: every segment holds the chord stated, the turn and the
    /// lengths asked, and none is longer than a quarter turn.
    #[test]
    fn random_ellipse_trims_hold_what_was_asked() {
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut draw = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1_u64 << 53) as f64
        };
        let ten = |x: f64| scx_num::fmath::powf(10.0, x);
        let mut short = 0;
        for i in 0..6000 {
            let long = ten(draw() * 5.0 - 1.0);
            let ratio = ten(-6.0 * draw());
            let (x, y) = if i % 2 == 0 {
                (long, long * ratio)
            } else {
                (long * ratio, long)
            };
            let sense = if draw() < 0.5 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let curve = Curve::Ellipse(
                Ellipse::new(frame(), Length::from_mm(x), Length::from_mm(y), sense).unwrap(),
            );
            let width = 1.7 * ten(-7.0 * draw());
            let tip = ((draw() * 12.0).floor() - 6.0) * HALF_PI;
            let lo = tip - width * [0.0, 1.0, draw(), -draw()][i % 4];
            let hi = lo + width;
            let mut ask = need(ten(-4.0 * draw()), 1);
            ask.angle = (draw() < 0.3).then(|| 0.05 + 1.4 * draw());
            ask.edge_length = (draw() < 0.3).then(|| long * ten(-2.0 * draw()));
            ask.face_len = long * ten(-2.0 * draw());
            // A flat ellipse under a small angle asks for more than any trim here needs.
            let Ok(s) = run(&curve, lo, hi, &ask) else {
                continue;
            };
            if s.segments() > 2000 {
                continue;
            }
            short += usize::from(hi - lo < HALF_PI && hi - lo > HALF_PI * ratio);
            let slack = 1e-12 * long;
            assert!(s.chord().mm() <= ask.chord, "{i}");
            assert!(
                sampled_gap(&curve, lo, hi, &s, 8) <= s.chord().mm() + slack,
                "{i}"
            );
            let mut ts = vec![lo];
            ts.extend_from_slice(s.params());
            ts.push(hi);
            let run = |t: f64| (x * sin(t), y * cos(t));
            for w in ts.windows(2) {
                let ((a, b), (c, d)) = (run(w[0]), run(w[1]));
                let turn = atan2((a * d - b * c).abs(), a * c + b * d);
                assert!(turn <= ask.angle.unwrap_or(HALF_PI) + 1e-7, "{i}: {turn}");
                let length = curve.point(w[0]).distance(curve.point(w[1]));
                let most = ask.edge_length.unwrap_or(f64::INFINITY).min(ask.face_len);
                assert!(length <= most * (1.0 + 1e-9) + slack, "{i}: {length}");
            }
        }
        assert!(short > 500, "{short}");
    }

    #[test]
    fn a_short_ellipse_trim_uses_its_own_speed_and_turn() {
        // The tip of a long ellipse cut by a plane almost parallel to
        // a cylinder's axis. The two axes and both senses give the
        // same bounds. A trim straddling the tip can turn over 90 degrees.
        for (x, y, tip) in [(10000., 0.5, PI), (0.5, 10000., HALF_PI)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let curve = Curve::Ellipse(
                    Ellipse::new(frame(), Length::from_mm(x), Length::from_mm(y), sense).unwrap(),
                );
                for (lo, hi) in [(tip, tip + 0.063), (tip - 0.063, tip)] {
                    let mut ask = need(0.034, 2);
                    ask.face_len = 2.;
                    let s = run(&curve, lo, hi, &ask).unwrap();
                    assert!(s.segments() <= 32);
                    assert!(s.chord().mm() <= ask.chord);
                    assert!(sampled_gap(&curve, lo, hi, &s, 32) <= s.chord().mm());
                    assert!(
                        polyline(&curve, lo, hi, &s)
                            .windows(2)
                            .all(|p| p[0].distance(p[1]) <= ask.face_len)
                    );
                }
                for (lo, hi, angle) in
                    [(tip - 0.012, tip + 0.014, HALF_PI), (tip, tip + 0.003, 0.2)]
                {
                    let mut ask = need(0.034, 2);
                    ask.angle = Some(angle);
                    ask.edge_length = Some(0.3);
                    let s = run(&curve, lo, hi, &ask).unwrap();
                    let mut ts = vec![lo];
                    ts.extend_from_slice(s.params());
                    ts.push(hi);
                    let tangent = |t| curve.jet::<1>(t, Approach::Above).d[0];
                    for w in ts.windows(2) {
                        assert!(tangent(w[0]).angle_between(tangent(w[1])).unwrap() <= angle);
                        assert!(curve.point(w[0]).distance(curve.point(w[1])) <= 0.3);
                    }
                }
            }
        }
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

    #[test]
    fn skipping_a_split_agrees_with_enclosing_both_halves() {
        let mut decisions = [0; 2];
        for weights in [None, Some(vec![1., 0.96, 1.04, 1.])] {
            let curve = NurbsCurve::new(
                KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap(),
                vec![[0., 0., 0.], [1., 0., 0.], [2., 1., 0.], [3., 3., 0.]],
                weights,
            )
            .unwrap();
            let still = Still::of(&curve);
            let mut budget = Budget::unlimited();
            let mut bound = |a, b| {
                hulled(
                    enclose(&curve, still, f64::INFINITY, a, b, &mut budget).unwrap(),
                    curve.bezier_piece(a, b).as_ref(),
                )
            };
            for (a, b) in [(0., 1.), (0.13, 0.17), (0.72, 0.74), (0.91, 1.)] {
                let mid = 0.5 * (a + b);
                let parent = bound(a, b);
                let halves = [bound(a, mid), bound(mid, b)];
                for length in [None, Some(0.01)] {
                    let mut request = need(1e-3, 1);
                    request.edge_length = length;
                    let raw = parent.raw(&request);
                    if halves_too_costly(&curve, &parent, &request, mid, raw) {
                        decisions[0] += 1;
                        assert!(halves.iter().map(|h| h.raw(&request)).sum::<f64>() >= GAIN * raw);
                    } else {
                        decisions[1] += 1;
                    }
                }
            }
        }
        assert!(decisions.into_iter().all(|n| n > 0));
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

    #[test]
    fn a_straight_quintic_is_bounded_by_its_hull_not_halved_to_the_depth() {
        // Evenly spaced control points: `C'' = 0`. The centred enclosures' width alone asked
        // for halving to the depth limit (8191 enclosures); the hull of `C''` bounds it at
        // once (PF3791), and the plan holds the chord.
        let k: Vec<f64> = [0.0; 6].into_iter().chain([1.0; 6]).collect();
        let p = (0..6)
            .map(|i| [2.0 * f64::from(i), f64::from(i), 0.0])
            .collect();
        let n = NurbsCurve::new(KnotVector::new(5, k).unwrap(), p, None).unwrap();
        let mut b = Budget::new(1 << 20);
        let plan = spans(&n, 0.0, 1.0, &need(1e-3, 1), &mut b).unwrap();
        assert!(b.used() <= 3, "{} enclosures", b.used());
        assert_eq!(plan.pieces.iter().map(|q| q.count).sum::<u64>(), 1);
        let line = Curve::Nurbs(Arc::new(n));
        let s = run(&line, 0.0, 1.0, &need(1e-3, 1)).unwrap();
        assert!(sampled_gap(&line, 0.0, 1.0, &s, 64) <= 1e-12);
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
        assert_eq!(e, CurveSampleError::NoBound);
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
        assert!(matches!(e, CurveSampleError::TooFine { .. }), "{e}");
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
        assert!(matches!(e, CurveSampleError::TooFine { .. }), "{e}");
    }

    /// The point at `t` of the polyline through `nodes`, each at its parameter: a degree-one
    /// net, its speed another on each side of a node.
    fn along(nodes: &[(f64, [f64; 2])], t: f64) -> Point3 {
        let k = nodes
            .partition_point(|n| n.0 <= t)
            .clamp(1, nodes.len() - 1);
        let ((a, p), (b, q)) = (nodes[k - 1], nodes[k]);
        let f = (t - a) / (b - a);
        let mix = |i: usize| p[i] + f * (q[i] - p[i]);
        Point3::new(mix(0), mix(1), 0.)
    }

    /// `at` samples of the polyline `nodes` cleared at its ends, whose vertices are `ends`.
    fn cleared(
        nodes: &[(f64, [f64; 2])],
        ends: [[f64; 2]; 2],
        at: &[f64],
        least: u64,
    ) -> EdgeSamples {
        let mut s = EdgeSamples {
            chord: Length::from_mm(0.25),
            params: at.to_vec(),
            points: at.iter().map(|&t| along(nodes, t)).collect(),
            basis: None,
            short: false,
        };
        let ends = Ends {
            at: ends.map(|[x, y]| Point3::new(x, y, 0.)),
            over: [nodes[0].0, nodes[nodes.len() - 1].0],
            zone: 1e-5,
        };
        assert!(clear_ends(&mut s, &ends, least, |t| along(nodes, t)));
        s
    }

    /// `nodes` run the other way over the same interval, `[0, 1]`.
    fn backward(nodes: &[(f64, [f64; 2])]) -> Vec<(f64, [f64; 2])> {
        nodes.iter().rev().map(|&(t, p)| (1.0 - t, p)).collect()
    }

    #[test]
    fn a_sample_at_a_vertex_gives_way_to_one_apart_from_it() {
        // (what, the curve, its vertices, its samples, the samples after)
        type Case<'a> = (&'a str, Vec<(f64, [f64; 2])>, [f64; 2], Vec<f64>, Vec<f64>);
        const S: f64 = 5e-6; // half the zone
        let on = |x: f64| [x, 0.0];
        let cases: Vec<Case<'_>> = vec![
            (
                "away from both",
                vec![(0., on(0.)), (1., on(1.))],
                [0., 1.],
                vec![0.5],
                vec![0.5],
            ),
            // The middle of the whole is the sample dropped.
            (
                "slow start",
                vec![(0., on(0.)), (0.5, on(S)), (1., on(1.))],
                [0., 1.],
                vec![0.5],
                vec![0.75],
            ),
            (
                "slow both",
                vec![(0., on(0.)), (0.6, on(S)), (0.7, on(1. - S)), (1., on(1.))],
                [0., 1.],
                vec![0.6, 0.7],
                vec![0.65],
            ),
            // The curve starts off its vertex, and the sample is the vertex itself.
            (
                "on the vertex",
                vec![(0., on(-S)), (0.5, on(0.)), (1., on(1.))],
                [0., 1.],
                vec![0.5],
                vec![0.75],
            ),
            // 0.75 and 0.875 are in the zone still.
            (
                "slow past the middle",
                vec![(0., on(0.)), (0.9, on(9e-6)), (1., on(1.))],
                [0., 1.],
                vec![0.5],
                vec![0.9375],
            ),
        ];
        for (what, nodes, [v, w], at, want) in cases {
            for reversed in [false, true] {
                let what = format!("{what}, reversed {reversed}");
                let turned = |t: &[f64]| t.iter().rev().map(|t| 1.0 - t).collect::<Vec<_>>();
                let s = if reversed {
                    cleared(&backward(&nodes), [on(w), on(v)], &turned(&at), 2)
                } else {
                    cleared(&nodes, [on(v), on(w)], &at, 2)
                };
                let want = if reversed {
                    turned(&want)
                } else {
                    want.clone()
                };
                assert_eq!(s.params.len(), want.len(), "{what}: {:?}", s.params);
                for (a, b) in s.params.iter().zip(&want) {
                    assert!((a - b).abs() < 1e-12, "{what}: {:?}", s.params);
                }
                assert!(!s.is_short(), "{what}");
                let moved = if what.starts_with("away") {
                    0.25
                } else {
                    0.25 + 1e-5
                };
                assert!((s.chord.mm() - moved).abs() < 1e-15, "{what}");
            }
        }
    }

    #[test]
    fn a_closed_edge_with_a_slow_start_keeps_three_segments_apart() {
        let corners = [[0., 0.], [5e-6, 0.], [1., 0.], [0., 1.], [0., 0.]];
        let nodes: Vec<_> = [0., 0.5, 0.7, 0.85, 1.].into_iter().zip(corners).collect();
        for (nodes, at) in [(nodes.clone(), [0.5, 0.7]), (backward(&nodes), [0.3, 0.5])] {
            let s = cleared(&nodes, [[0., 0.]; 2], &at, 3);
            assert_eq!(s.segments(), 3, "{:?}", s.params);
            assert!(!s.is_short());
            assert!(s.params.is_sorted_by(|a, b| a < b), "{:?}", s.params);
            let mut ring = vec![Point3::ORIGIN];
            ring.extend_from_slice(s.points());
            for (i, p) in ring.iter().enumerate() {
                for q in &ring[..i] {
                    assert!(p.distance(*q) > 1e-5, "{:?}", s.points());
                }
            }
        }
    }

    #[test]
    fn an_edge_with_no_point_apart_from_its_vertices_says_so() {
        // 1.5 zones long: every point of it is within the zone of an end.
        let nodes = [(0., [0., 0.]), (1., [1.5e-5, 0.])];
        let s = cleared(&nodes, [[0., 0.], [1.5e-5, 0.]], &[0.5], 2);
        assert!(s.is_short() && s.params.is_empty(), "{s:?}");
    }

    /// The closed polyline through `corners` (in zones), its parameters even, and its samples
    /// at them cleared; whether that is a loop.
    fn looped(corners: &[[f64; 2]]) -> (EdgeSamples, bool) {
        const ZONE: f64 = 1e-5;
        let n = (corners.len() - 1) as f64;
        let nodes: Vec<_> = (0..)
            .zip(corners)
            .map(|(k, c)| (f64::from(k) / n, c.map(|x| x * ZONE)))
            .collect();
        let params: Vec<f64> = nodes[1..corners.len() - 1].iter().map(|n| n.0).collect();
        let mut s = EdgeSamples {
            chord: Length::ZERO,
            points: params.iter().map(|&t| along(&nodes, t)).collect(),
            params,
            basis: None,
            short: false,
        };
        let ends = Ends {
            at: [along(&nodes, 0.); 2],
            over: [0., 1.],
            zone: ZONE,
        };
        let whole = clear_ends(&mut s, &ends, 3, |t| along(&nodes, t));
        (s, whole)
    }

    #[test]
    fn a_small_closed_edge_stays_a_loop_or_is_refused() {
        // Both corners near the vertex are in its zone, and every point of the two sides left
        // is within the zone of the far one: nothing to put in, so it keeps the corners it had.
        let diamond = [[0., 0.], [0.8, 0.55], [1.6, 0.], [0.8, -0.55], [0., 0.]];
        let (s, whole) = looped(&diamond);
        assert!(whole && !s.is_short(), "{s:?}");
        assert_eq!(s.params(), [0.25, 0.5, 0.75]);
        assert_eq!(s.chord(), Length::ZERO);
        // The same with a corner's point given twice: once.
        let twice = [
            diamond[0], diamond[1], diamond[1], diamond[2], diamond[3], diamond[4],
        ];
        let (s, whole) = looped(&twice);
        assert!(whole, "{s:?}");
        assert_eq!(s.params().len(), 3, "{s:?}");
        assert_eq!(s.chord(), Length::ZERO);
        // The second of the two moved by 1e-9 zones: still one place, the move in the chord.
        let mut moved = twice;
        moved[2] = [0.8, 0.550_000_001];
        let (s, whole) = looped(&moved);
        assert!(whole, "{s:?}");
        assert_eq!(s.params().len(), 3, "{s:?}");
        let off = (moved[2][1] - moved[1][1]) * 1e-5;
        let chord = s.chord().mm();
        assert!(chord > 0.999 * off && chord < 1.001 * off, "{s:?}");
        // Back at its vertex half way: two loops, not one.
        let eight = [
            [0., 0.],
            [0.8, 0.3],
            [0.3, 0.8],
            [0., 0.],
            [-0.8, 0.3],
            [-0.3, 0.8],
            [0., 0.],
        ];
        let (s, whole) = looped(&eight);
        assert!(!whole, "{s:?}");
        // The same with places enough left once the sample near its start is dropped.
        let eight = [
            [0., 0.],
            [0.1, 0.],
            [2., 0.],
            [0., 2.],
            [0., 0.],
            [-2., 0.],
            [0., -2.],
            [0., 0.],
        ];
        let (s, whole) = looped(&eight);
        assert!(!whole, "{s:?}");
        // Out and back along one line is no loop, short or long, nor is standing still.
        for x in [0.8, 100.] {
            let (s, whole) = looped(&[[0., 0.], [0.5, 0.], [x, 0.], [0.5, 0.], [0., 0.]]);
            assert!(!whole, "{x}: {s:?}");
        }
        let (s, whole) = looped(&[[0., 0.]; 5]);
        assert!(!whole, "{s:?}");
    }

    #[test]
    fn a_station_at_a_vertex_is_the_vertex() {
        const S: f64 = 5e-6;
        // The curve starts off its vertex and is at it half way; its one sample was there.
        let nodes = vec![(0., [-S, 0.]), (0.5, [0., 0.]), (1., [1., 0.])];
        for reversed in [false, true] {
            let run = if reversed {
                backward(&nodes)
            } else {
                nodes.clone()
            };
            let at = if reversed {
                [[1., 0.], [0., 0.]]
            } else {
                [[0., 0.], [1., 0.]]
            };
            let ends = Ends {
                at: at.map(|[x, y]| Point3::new(x, y, 0.)),
                over: [0., 1.],
                zone: 1e-5,
            };
            let near = Beside {
                slack: 1e-13,
                zone: ends.zone,
            };
            let mut s = cleared(&run, at, &[0.5], 2);
            let before = s.clone();
            // The vertex the station is, and one of its own past the sample there.
            let (vertex, own) = if reversed { (2, 0.125) } else { (0, 0.875) };
            assert!(insert(&mut s, &ends, 1e-13, &[0.5], |t| along(&run, t)));
            assert_eq!(s, before, "reversed {reversed}");
            assert!(insert(&mut s, &ends, 1e-13, &[own, 0.5], |t| along(
                &run, t
            )));
            assert_eq!(s.params().len(), 2, "{s:?}");
            // The guide's lookup, by the same rule on the final list: the vertex, one later
            // along a reversed curve, whose list has grown before it.
            let vertex = if vertex == 0 { 0 } else { s.params().len() + 1 };
            let place = |k: usize| match k {
                0 => Some(ends.at[0]),
                k => s.points().get(k - 1).copied().or(Some(ends.at[1])),
            };
            let found = place_of((0.5, along(&run, 0.5)), ends.over, s.params(), place, near);
            assert_eq!(found, Some(vertex), "reversed {reversed}");
            let mut line = vec![ends.at[0]];
            line.extend_from_slice(s.points());
            line.push(ends.at[1]);
            assert!(
                line.windows(2).all(|w| w[0].distance(w[1]) > ends.zone),
                "{line:?}"
            );
        }
    }

    #[test]
    fn a_station_makes_a_short_edge_no_longer_short() {
        // In the start's zone but for the last millionth of the parameter, which the bounded
        // search never looks at.
        let nodes = [(0., [0., 0.]), (1. - 1e-6, [1e-6, 0.]), (1., [1., 0.])];
        let mut s = cleared(&nodes, [[0., 0.], [1., 0.]], &[0.5], 2);
        assert!(s.is_short(), "{s:?}");
        let ends = Ends {
            at: [Point3::ORIGIN, Point3::new(1., 0., 0.)],
            over: [0., 1.],
            zone: 1e-5,
        };
        let on = |t: f64| along(&nodes, t);
        assert!(insert(&mut s, &ends, 1e-13, &[0.5], on));
        assert!(s.is_short() && s.params.is_empty(), "{s:?}");
        assert!(insert(&mut s, &ends, 1e-13, &[1. - 5e-7], on));
        assert!(!s.is_short() && s.params.len() == 1, "{s:?}");
    }

    #[test]
    fn a_measured_chord_is_measured_again_on_the_parts_of_a_split() {
        // A corner between the sample at the vertex and the end: as if measured at 0.
        let nodes = [
            (0., [0., 0.]),
            (0.5, [5e-6, 0.]),
            (0.6, [1., 1.]),
            (1., [2., 0.]),
        ];
        let mut s = cleared(&nodes, [[0., 0.], [2., 0.]], &[], 2);
        s.chord = Length::ZERO;
        s.params = vec![0.5];
        s.points = vec![along(&nodes, 0.5)];
        s.basis = Some(Basis::Sampled {
            owed: Owed::SampledEdgeChord,
        });
        let ends = Ends {
            at: [Point3::ORIGIN, Point3::new(2., 0., 0.)],
            over: [0., 1.],
            zone: 1e-5,
        };
        assert!(clear_ends(&mut s, &ends, 2, |t| along(&nodes, t)));
        assert_eq!(s.params, [0.75]);
        assert!(s.chord.mm() > 0.1, "{:?}", s.chord);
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
        let s = samples(
            &circle(10.0),
            0.0,
            TWO_PI,
            &need(0.01, 3),
            &mut b,
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(b.used(), s.segments() as u64);
        let mut b = Budget::new(5);
        let e = samples(
            &circle(10.0),
            0.0,
            TWO_PI,
            &need(0.01, 3),
            &mut b,
            &Stop::new(),
        )
        .unwrap_err();
        assert_eq!(e, CurveSampleError::Exhausted { limit: 5 });
        let mut b = Budget::new(3);
        let e = samples(&cubic(), 0.0, 1.0, &need(1e-3, 2), &mut b, &Stop::new()).unwrap_err();
        assert_eq!(e, CurveSampleError::Exhausted { limit: 3 });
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
        let Err(e) = spans(&n, 0.0, 1.0, &nd, &mut b) else {
            panic!("a barred tilt has no plan")
        };
        assert_eq!(e, CurveSampleError::NoBound);
        assert_eq!(b.used(), 1);
        // A small tilt still bounds the angle, and the plan is the one with no tilt or more.
        nd.slope = 1e-9;
        let mut b = Budget::new(1 << 20);
        let tilted = spans(&n, 0.0, 1.0, &nd, &mut b).unwrap();
        nd.slope = 0.0;
        let mut b = Budget::new(1 << 20);
        let plain = spans(&n, 0.0, 1.0, &nd, &mut b).unwrap();
        let total = |p: &Plan| p.pieces.iter().map(|q| q.count).sum::<u64>();
        assert!(total(&tilted) >= total(&plain));
    }

    /// The least of `steps` over any part of `[lo, hi]`, read one by one: what [`cells`] and
    /// [`stepped`] must come to.
    fn least_step(steps: &[Step], lo: f64, hi: f64) -> f64 {
        steps
            .iter()
            .filter(|s| s.lo < hi && lo < s.hi)
            .fold(f64::INFINITY, |m, s| m.min(s.most))
    }

    fn cut_by(
        p: Piece,
        steps: &[Step],
        near: f64,
        out: &mut Vec<Piece>,
    ) -> Result<(), CurveSampleError> {
        let mut poll = || Ok(());
        stepped(p, &cells(steps, &mut poll)?, near, out, &mut poll)
    }

    /// Steps of several faces, overlapping, in any order and with gaps: every part has the least
    /// step of all that meet it.
    #[test]
    fn a_part_has_the_least_step_of_every_face_over_it() {
        let mut seed = 7_u64;
        let mut next = |n: u64| {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 33) % n
        };
        let mut cut = 0;
        for _ in 0..400 {
            let mut steps: Vec<Step> = (0..=next(12))
                .map(|_| {
                    let lo = next(60) as f64 / 4.0;
                    Step {
                        lo,
                        hi: lo + (1 + next(20)) as f64 / 4.0,
                        most: (1 + next(40)) as f64 / 64.0,
                    }
                })
                .collect();
            let lo = next(20) as f64 / 8.0;
            let p = Piece {
                lo,
                hi: lo + (1 + next(100)) as f64 / 8.0,
                count: 1 + next(6),
                m2: 0.0,
                kink: 0.0,
                hold: None,
                most: f64::INFINITY,
            };
            let mut out = Vec::new();
            cut_by(p, &steps, 0.0, &mut out).unwrap();
            cut += usize::from(out.len() > 1);
            assert_eq!((out[0].lo, out[out.len() - 1].hi), (p.lo, p.hi));
            for q in &out {
                let most = least_step(&steps, q.lo, q.hi);
                assert_eq!(q.most, most, "{q:?} of {steps:?}");
                assert!((q.hi - q.lo) / q.count as f64 <= most);
            }
            steps.reverse();
            let mut back = Vec::new();
            cut_by(p, &steps, 0.0, &mut back).unwrap();
            assert_eq!(format!("{out:?}"), format!("{back:?}"));
        }
        assert!(cut > 50, "{cut}");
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
            hold: None,
            most: f64::INFINITY,
        };
        let steps: Vec<Step> = (0..16)
            .map(|k| Step {
                lo: f64::from(k),
                hi: f64::from(k + 1),
                most: if k == 0 || k == 15 { 1e-3 } else { 0.5 },
            })
            .collect();
        let mut out = Vec::new();
        cut_by(p, &steps, 0.0, &mut out).unwrap();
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
        cut_by(p, &even, 0.0, &mut out).unwrap();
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
            hold: None,
            most: f64::INFINITY,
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
        cut_by(p, &steps, near, &mut out).unwrap();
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
        cut_by(p, &steps, 0.0, &mut out).unwrap();
        assert!(out.iter().any(|q| q.hi - q.lo < 1e-13));
    }

    /// The work of placing `n` segments under `n` face steps, by how the two lie: the pieces, the
    /// steps and the breaks.
    fn crowded(shape: u32, n: u32) -> (Vec<Piece>, Need) {
        let m = f64::from(n);
        let piece = |lo: f64, hi: f64, count: u64| Piece {
            lo,
            hi,
            count,
            m2: 1.0,
            kink: 0.0,
            hold: Some(Hold {
                chord: 0.01,
                gap: 0.0,
                arc: None,
                more: true,
                len: 1.0,
                speed: m,
                angle: f64::INFINITY,
                rate: 0.0,
            }),
            most: f64::INFINITY,
        };
        let step = |lo: f64, hi: f64, most: f64| Step { lo, hi, most };
        let at = |i: u32| f64::from(i) / m;
        let even = |most: f64| (0..n).map(move |i| step(at(i), at(i + 1), most));
        let whole = vec![piece(0.0, 1.0, u64::from(n))];
        let (pieces, steps, breaks) = match shape {
            // One piece whose own count is enough.
            0 => (whole, even(1.0 / m).collect(), vec![]),
            // Cut at every other step, two faces' steps one over the other.
            1 => {
                let fine = |i: u32| if i.is_multiple_of(2) { 0.1 } else { 1.0 } / m;
                let steps = (0..n).map(|i| step(at(i), at(i + 1), fine(i)));
                (whole, steps.chain(even(0.5 / m)).collect(), vec![])
            }
            // As many pieces as steps, and a break in each.
            2 => (
                (0..n).map(|i| piece(at(i), at(i + 1), 1)).collect(),
                even(0.5 / m).collect(),
                (0..n).map(|i| (f64::from(i) + 0.4) / m).collect(),
            ),
            // Every step of one face over the whole edge.
            3 => (
                whole,
                (0..n).map(|_| step(0.0, 1.0, 0.5 / m)).collect(),
                vec![],
            ),
            // So few numbers inside that the equal steps are over, then one more, then halved.
            _ => {
                let end = 1.0 + 1.5 * m * f64::EPSILON;
                let mut p = piece(1.0, end, u64::from(n));
                if let Some(h) = &mut p.hold {
                    h.len = 1.0;
                    h.speed = 1.0 / (1.5 * f64::EPSILON);
                }
                (vec![p], vec![step(1.0, end, 1.0)], vec![])
            }
        };
        let need = Need {
            param_steps: steps,
            breaks,
            ..need(0.01, 2)
        };
        (pieces, need)
    }

    /// The charge grows as the input does, four times for four times as much, and what is read
    /// is no more than a few times the charge. It grows by four and a little, not sixteen: a try
    /// ends at its first step over, and where that is depends on the rounding.
    #[test]
    fn placing_reads_each_face_step_a_few_times_and_charges_for_it() {
        for shape in 0..5 {
            let run = |n: u32| {
                let (pieces, need) = crowded(shape, n);
                let (mut seen, mut budget) = (0_u64, Budget::unlimited());
                let (params, _) = placed(pieces, &need, &mut budget, &mut || {
                    seen += 1;
                    Ok(())
                })
                .unwrap();
                assert!(params.windows(2).all(|w| w[0] < w[1]), "shape {shape}");
                (seen, budget.used())
            };
            let (few, many) = (run(1024), run(4096));
            assert!(many.0 <= 5 * few.0, "shape {shape}: {few:?} {many:?}");
            assert!(many.1 <= 4 * few.1 + 64, "shape {shape}: {few:?} {many:?}");
            assert!(many.0 <= 4 * many.1, "shape {shape}: {many:?}");
        }
    }

    /// A stop seen at any read ends the placing as a stop, the further tries included; an exact
    /// grant is enough and one unit less runs out.
    #[test]
    fn a_stop_or_a_short_grant_while_placing_comes_out_as_itself() {
        for shape in 0..5 {
            let run = |grant: u64, until: u64| {
                let (pieces, need) = crowded(shape, 16);
                let (mut seen, mut budget) = (0_u64, Budget::new(grant));
                let got = placed(pieces, &need, &mut budget, &mut || {
                    seen += 1;
                    if seen > until {
                        Err(CurveSampleError::Cancelled)
                    } else {
                        Ok(())
                    }
                });
                (got.map(|(p, _)| p), seen, budget.used())
            };
            let (all, seen, used) = run(u64::MAX, u64::MAX);
            for until in 0..seen {
                let (got, _, _) = run(u64::MAX, until);
                assert_eq!(got, Err(CurveSampleError::Cancelled), "shape {shape}");
            }
            assert_eq!(run(used, seen).0, all);
            for grant in 0..used {
                let (got, _, _) = run(grant, u64::MAX);
                assert_eq!(got, Err(CurveSampleError::Exhausted { limit: grant }));
            }
        }
        let stop = Stop::new();
        stop.set();
        let (_, need) = crowded(0, 16);
        let got = samples(&cubic(), 0.0, 1.0, &need, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(CurveSampleError::Cancelled)), "{got:?}");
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

    fn sampled_need(chord: f64, least: u64) -> Need {
        Need {
            edges: Proofs::Sample,
            ..need(chord, least)
        }
    }

    /// The pin's `circle_edges_are_within_tolerance_and_end_on_vertices` (`solidcore-tess`
    /// `mesher/edges.rs`), on the Sample arm (PF4335): a whole circle of radius 10, its faces
    /// setting no size, is bisected from four quarters as the pin's, every chord's middle
    /// within the chord of the circle; the polyline starts and ends on the curve's own points.
    /// The halving is in the pin's rational parameter (PF4723, `PinConic`), so the counts are
    /// the pin's: 56 at SolidCraft's chord for a round bar of span 46.2 (each quarter 12
    /// segments of a sixteenth and the two at its ends of an eighth, read off the pin's mesh),
    /// and 32, 128 and 256 at 0.1, 0.01 and 0.001. A line with no size is one segment.
    #[test]
    fn a_sampled_circle_is_bisected_as_the_pins_within_the_chord() {
        let o = Point3::new(1.0, -2.0, 3.0);
        for (tol, pin) in [
            (0.1, 32),
            (0.01, 128),
            (0.001, 256),
            (0.046_207_431_275_754_725, 56),
        ] {
            let s = run(&circle(10.0), 0.0, TWO_PI, &sampled_need(tol, 3)).unwrap();
            let poly = polyline(&circle(10.0), 0.0, TWO_PI, &s);
            assert!(circle_gap(o, 10.0, &poly) <= tol * 1.0001, "at {tol}");
            assert_eq!(s.owed(), Some(Owed::SampledEdgeChord));
            assert_eq!(s.segments(), pin, "at {tol}");
        }
        let curve =
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(2.0, 0.0, 0.0)).unwrap());
        let s = run(&curve, 0.0, 5.0, &sampled_need(0.01, 2)).unwrap();
        assert_eq!((s.segments(), s.owed()), (1, Some(Owed::SampledEdgeChord)));
    }

    /// PF4652 (SolidCraft's `the_assembly_sheets_views_keep_what_they_show_through_the_model`):
    /// the Prove arm's conic count is the pin's, four times a power of two round a whole circle
    /// and a power of two along an open arc, so the arc's middle and the circle's quarter
    /// points are samples, as the pin's bisection makes them. A screw of radius 3 at
    /// SolidCraft's display chord reaches its side's extreme within 0.01 mm (the closed form's
    /// 26 segments miss it by 0.019 mm from SolidCraft's seam angle 0.6131); an open arc
    /// symmetric about its middle has the middle as a sample.
    #[test]
    fn a_proved_conic_takes_the_pins_count() {
        let o = Point3::new(1.0, -2.0, 3.0);
        for tol in [0.1, 0.0219, 0.01, 0.001] {
            let s = run(&circle(3.0), 0.0, TWO_PI, &need(tol, 3)).unwrap();
            let n = s.segments();
            assert!(
                n.is_multiple_of(4) && (n / 4).is_power_of_two(),
                "{n} at {tol}"
            );
            let k = (0_u32..30)
                .find(|&k| 3.0 * (1.0 - cos(PI / f64::from(4_u32 << k))) <= tol)
                .unwrap();
            assert_eq!(n, 4_usize << k, "at {tol}");
            let poly = polyline(&circle(3.0), 0.0, TWO_PI, &s);
            assert!(circle_gap(o, 3.0, &poly) <= tol * 1.0001, "at {tol}");
        }
        // SolidCraft's screw: its seam at 0.6131 radians, its far side at pi from the frame's x.
        let seam = 0.6131;
        let s = run(&circle(3.0), seam, seam + TWO_PI, &need(0.0219, 3)).unwrap();
        let far = s
            .params()
            .iter()
            .map(|&t| 3.0 * (1.0 - cos(t - PI)))
            .fold(f64::INFINITY, f64::min);
        assert!(far < 0.01, "{far} with {} segments", s.segments());
        // An open arc symmetric about its middle: the middle is a sample.
        let (lo, hi) = (-1.266, 1.266);
        let s = run(&circle(10.0), lo, hi, &need(0.0279, 2)).unwrap();
        assert!(s.segments().is_power_of_two(), "{}", s.segments());
        assert!(
            s.params().iter().any(|&t| t.abs() < 1e-12),
            "{:?}",
            s.params()
        );
    }

    /// The pin's `edges_are_split_to_the_side_length_and_turn` (`solidcore-tess`
    /// `mesher/edges.rs`), on the Sample arm (PF4335): under the faces' size 1.2 (the pin's
    /// `edge_h`) a 5 mm line is five equal segments and a circle's chords are no longer;
    /// under a loose chord a 30 degree angle keeps at least twelve round a whole circle. The
    /// Prove arm does not read the pin's size.
    #[test]
    fn a_sampled_edge_is_split_to_its_faces_size_and_turn() {
        let sized = Need {
            pin_len: 1.2,
            ..sampled_need(1.0, 2)
        };
        let curve =
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(2.0, 0.0, 0.0)).unwrap());
        let s = run(&curve, 0.0, 2.5, &sized).unwrap();
        assert_eq!(s.segments(), 5);
        let poly = polyline(&curve, 0.0, 2.5, &s);
        assert!(
            poly.windows(2)
                .all(|w| (w[0].distance(w[1]) - 1.0).abs() < 1e-12)
        );
        let s = run(&circle(10.0), 0.0, TWO_PI, &Need { least: 3, ..sized }).unwrap();
        let poly = polyline(&circle(10.0), 0.0, TWO_PI, &s);
        assert!(poly.windows(2).all(|w| w[0].distance(w[1]) <= 1.2 + 1e-9));
        let thirty = Need {
            angle: Some(PI / 6.0),
            ..sampled_need(5.0, 3)
        };
        assert!(run(&circle(10.0), 0.0, TWO_PI, &thirty).unwrap().segments() >= 12);
        let proved = Need {
            pin_len: 1.2,
            ..need(1.0, 2)
        };
        let s = run(&curve, 0.0, 2.5, &proved).unwrap();
        assert_eq!((s.segments(), s.owed()), (1, None));
    }

    /// A helix of `turns` turns of radius `r` rising `pitch` a turn about the z axis, as one
    /// NURBS curve of rational quadratic quarter arcs (each arc's middle control point at the
    /// height between its ends), its parameter one a quarter.
    fn helix(r: f64, pitch: f64, turns: usize) -> Curve {
        let quarters = 4 * turns;
        let mut k = vec![0.0; 3];
        for i in 1..quarters {
            k.extend([i as f64; 2]);
        }
        k.extend([quarters as f64; 3]);
        let (mut p, mut w) = (Vec::new(), Vec::new());
        for i in 0..quarters {
            let (x, y) = [(r, 0.0), (0.0, r), (-r, 0.0), (0.0, -r)][i % 4];
            let z = pitch * i as f64 / 4.0;
            p.push([x, y, z]);
            p.push([x - y, x + y, z + pitch / 8.0]);
            w.extend([1.0, R2]);
        }
        p.push([r, 0.0, pitch * turns as f64]);
        w.push(1.0);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, k).unwrap(), p, Some(w)).unwrap(),
        ))
    }

    /// PF5279 (SolidCraft's countersunk M3 hole with a modelled thread): an edge along a helix of
    /// a whole number of turns times four is sampled within the chord on the Sample arm. The
    /// pin's bisection reads the sag and the turn at a segment's quarter points and middle,
    /// which on such a helix all lie on the ruling through its ends: it kept the thread's
    /// 16-turn edge (r 1.5, pitch 0.5) as four chords along the axis, 3 mm off the curve at a
    /// chord of 0.41 (the check plan's, SolidCraft's plate 34 x 20 x 12), and its faces no
    /// longer meshed. Started at a quarter turn a segment, every point of the curve (read at
    /// 64 a turn) lies within the chord of the polyline, each segment turns at most a quarter
    /// about the axis, and the measured sag is within the chord. A helix of 3 turns, which the
    /// pin's start already sampled, stays within it too.
    #[test]
    fn a_sampled_helix_of_whole_turns_is_held_to_the_chord() {
        let (r, pitch, chord) = (1.5, 0.5, 0.41);
        for turns in [16, 4, 3] {
            let curve = helix(r, pitch, turns);
            let hi = (4 * turns) as f64;
            let s = run(&curve, 0.0, hi, &sampled_need(chord, 2)).unwrap();
            assert!(s.chord().mm() <= chord, "{turns} turns: {:?}", s.chord());
            let poly = polyline(&curve, 0.0, hi, &s);
            for w in poly.windows(2) {
                let turn = atan2(
                    w[0].x * w[1].y - w[0].y * w[1].x,
                    w[0].x * w[1].x + w[0].y * w[1].y,
                );
                assert!(
                    turn.abs() <= HALF_PI * (1.0 + 1e-9),
                    "{turns} turns: a segment turns {turn}"
                );
            }
            let reads = 64 * turns;
            let far = (0..=reads)
                .map(|i| {
                    let q = curve.point(hi * i as f64 / reads as f64);
                    poly.windows(2)
                        .map(|w| scx_num::line::distance_to_segment(q, w[0], w[1]))
                        .fold(f64::INFINITY, f64::min)
                })
                .fold(0.0, f64::max);
            assert!(
                far <= chord,
                "{turns} turns: a point of the curve {far} from the polyline"
            );
        }
    }

    /// The pin's `curve_points` test (`solidcore-tess` `curve.rs`), on the Sample arm: a
    /// quarter of a rational circle sampled at three chords keeps every point on the circle
    /// and every chord's middle within the chord; the measured sag it reports is the largest
    /// at the points read, so within the chord. More segments than the closed form's need
    /// only where the pin's quarter-point test asks them.
    #[test]
    fn a_sampled_circle_sags_within_the_chord() {
        let quarter = rational_circle(10.0);
        for c in [0.1, 0.01, 0.001] {
            let s = run(&quarter, 0.0, 1.0, &sampled_need(c, 2)).unwrap();
            assert!(s.chord().mm() <= c, "{c}: {:?}", s.chord());
            let poly = polyline(&quarter, 0.0, 1.0, &s);
            for p in &poly {
                assert!((p.distance(Point3::ORIGIN) - 10.0).abs() < 1e-9);
            }
            assert!(circle_gap(Point3::ORIGIN, 10.0, &poly) <= c * 1.0001, "{c}");
            assert!(s.params().windows(2).all(|w| w[0] < w[1]));
            let exact = run(&circle(10.0), 0.0, HALF_PI, &need(c, 2)).unwrap();
            assert!(s.segments() <= 2 * exact.segments(), "{c}");
        }
    }

    /// The pin's straight-spline test: a straight spline is its fewest segments however fine
    /// the chord (two, scx's floor for a curve, where the pin's open curve starts whole), and a
    /// closed curve starts from four (the pin's `a_closed_curve_starts_from_four_segments`).
    #[test]
    fn a_sampled_straight_spline_is_two_and_a_closed_curve_four() {
        let k = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let p = vec![[0.0; 3], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
        let line = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, k).unwrap(), p, None).unwrap(),
        ));
        for c in [0.1, 1e-9] {
            let s = run(&line, 0.0, 1.0, &sampled_need(c, 2)).unwrap();
            assert_eq!(s.segments(), 2, "{c}");
            assert_eq!(s.chord(), Length::ZERO);
        }
        let s = run(&rational_circle(10.0), 0.0, 4.0, &sampled_need(100.0, 3)).unwrap();
        assert_eq!(s.segments(), 4);
    }

    /// The Sample arm keeps the spec's angle and the faces' longest side, as the pin's
    /// `bisect_at` does, the side across a face's bend, and its quarter-turn floor where no
    /// angle is asked; a NURBS face's crease is still a sample.
    #[test]
    fn a_sampled_edge_keeps_the_angle_the_length_and_the_breaks() {
        let curve = rational_circle(10.0);
        let turn = |s: &EdgeSamples| {
            let poly = polyline(&curve, 0.0, 4.0, s);
            poly.windows(3)
                .map(|w| {
                    let (u, v) = (w[1] - w[0], w[2] - w[1]);
                    atan2(u.cross(v).length(), u.dot(v))
                })
                .fold(0.0, f64::max)
        };
        // A huge chord: only the quarter turn binds (four segments, each turning a quarter).
        let loose = run(&curve, 0.0, 4.0, &sampled_need(100.0, 3)).unwrap();
        assert!(turn(&loose) <= HALF_PI * (1.0 + 1e-6));
        let angled = Need {
            angle: Some(0.2),
            ..sampled_need(100.0, 3)
        };
        let s = run(&curve, 0.0, 4.0, &angled).unwrap();
        assert!(turn(&s) <= 0.2 + 1e-9, "{}", turn(&s));
        let short = Need {
            pin_len: 1.0,
            ..sampled_need(100.0, 3)
        };
        let s = run(&curve, 0.0, 4.0, &short).unwrap();
        let poly = polyline(&curve, 0.0, 4.0, &s);
        assert!(poly.windows(2).all(|w| w[0].distance(w[1]) <= 1.0 + 1e-9));
        // The side across a sampled face's bend binds the same way (PF3519's slivers).
        let bent = Need {
            bend_len: 0.5,
            ..sampled_need(100.0, 3)
        };
        let s = run(&curve, 0.0, 4.0, &bent).unwrap();
        let poly = polyline(&curve, 0.0, 4.0, &s);
        assert!(poly.windows(2).all(|w| w[0].distance(w[1]) <= 0.5 + 1e-9));
        let broken = Need {
            breaks: vec![1.3],
            ..sampled_need(100.0, 3)
        };
        assert!(
            run(&curve, 0.0, 4.0, &broken)
                .unwrap()
                .params()
                .contains(&1.3)
        );
    }
}

/// Bound all three derivatives (including order zero) by local B-spline
/// control hulls. Differentiate homogeneous controls before taking hulls.
/// The derivative basis over any one positive span is nonnegative and
/// sums to one, including the limits from within the span.
fn quick_span(c: &NurbsCurve<3>, lo: f64, hi: f64, turn: f64) -> Option<Bound> {
    let k = c.knots();
    let p = c.degree();
    if !(3..=16).contains(&p) {
        return None;
    }
    let i = k.partition_point(|&x| x <= lo).checked_sub(1)?;
    if i < p || hi > *k.get(i + 1)? || lo >= hi {
        return None;
    }
    let base = i - p;
    let origin = *c.points().get(base)?;
    let zero = Ivl::from(0.);
    let mut row = [[zero; 4]; 17];
    for (j, a) in row.iter_mut().take(p + 1).enumerate() {
        let r = j + base;
        let w = Ivl::from(match c.weights() {
            Some(v) => *v.get(r)?,
            None => 1.,
        });
        for d in 0..3 {
            let o = Ivl::from(*origin.get(d)?);
            let pt = w * (Ivl::from(*c.points().get(r)?.get(d)?) - o);
            *a.get_mut(d)? = if let Some(h) = c.weighted_points() {
                pt.hull(Ivl::from(*h.get(r)?.get(d)?) - w * o)
            } else {
                pt
            };
        }
        a[3] = w;
    }
    let hull = |s: &[[Ivl; 4]]| {
        s.iter().copied().reduce(|a, b| {
            [
                a[0].hull(b[0]),
                a[1].hull(b[1]),
                a[2].hull(b[2]),
                a[3].hull(b[3]),
            ]
        })
    };
    let a = hull(row.get(..=p)?)?;
    if a[3].lo <= 0. {
        return None;
    }
    let mut derivative = |j: usize| {
        let n = p + 1 - j;
        for l in 0..n {
            let r = base + l;
            let h = Ivl::from(*k.get(r + p + 1)?) - Ivl::from(*k.get(r + j)?);
            if h.lo <= 0. {
                return None;
            }
            let mul = Ivl::from(n as f64) / h;
            let b = *row.get(l + 1)?;
            for (x, y) in row.get_mut(l)?.iter_mut().zip(b) {
                *x = mul * (y - *x);
            }
        }
        hull(row.get(..n)?)
    };
    let b = derivative(1)?;
    let d = derivative(2)?;
    let mut first = [zero; 3];
    let mut second = [zero; 3];
    for l in 0..3 {
        let at = *a.get(l)? / a[3];
        let u = (*b.get(l)? - b[3] * at) / a[3];
        *first.get_mut(l)? = u;
        *second.get_mut(l)? = (*d.get(l)? - d[3] * at - Ivl::from(2.) * b[3] * u) / a[3];
    }
    let norm = |[x, y, z]: [Ivl; 3]| scx_num::vector3d::Vec3::new(x, y, z).norm();
    let m2 = norm(second).hi;
    let speed = norm(first);
    if !(speed.lo > 0. && speed.hi.is_finite() && m2.is_finite()) {
        return None;
    }
    Some(Bound {
        lo,
        hi,
        m1: speed.hi,
        least_speed: speed.lo,
        m2,
        rate: round_up(m2 / speed.lo),
        turn,
        kink: 0.,
    })
}

// If the active weights on this span are identical, the denominator
// is exactly constant by partition of unity. Both the Euclidean data
// and the dehomogenized stored numerators must be enclosed. Bound
// the two polynomial derivatives on this subinterval using their
// local B-spline controls, without forming rational products.
fn equal_weight_bound(curve: &NurbsCurve<3>, lo: f64, hi: f64, turn: f64) -> Option<Bound> {
    use scx_num::vector3d::Vec3;
    let weights = curve.weights()?;
    let p = curve.degree();
    if !(2..=8).contains(&p) || lo.partial_cmp(&hi) != Some(std::cmp::Ordering::Less) {
        return None;
    }
    let knots = curve.knots();
    let span = knots.partition_point(|&x| x <= lo).checked_sub(1)?;
    let first = span.checked_sub(p)?;
    if hi > *knots.get(span + 1)? {
        return None;
    }
    let w = *weights.get(first)?;
    if !(w > 0. && w.is_finite() && weights.get(first..=span)?.iter().all(|&x| x == w)) {
        return None;
    }
    let w = Ivl::from(w);
    let z = Ivl::from(0.);
    let mut row = [Vec3::new(z, z, z); 9];
    let h = curve.weighted_points()?;
    for (j, point) in row.get_mut(..=p)?.iter_mut().enumerate() {
        let a = *curve.points().get(first + j)?;
        let b = *h.get(first + j)?;
        let at = |x, y| Ivl::from(x).hull(Ivl::from(y) / w);
        *point = Vec3::new(at(a[0], b[0]), at(a[1], b[1]), at(a[2], b[2]));
    }
    let mut limits = [z; 2];
    for order in 1..=2 {
        let degree = p - order;
        for i in 0..=degree {
            let width = Ivl::from(*knots.get(first + i + p + 1)?)
                - Ivl::from(*knots.get(first + i + order)?);
            if width.lo <= 0. {
                return None;
            }
            *row.get_mut(i)? =
                (*row.get(i + 1)? - *row.get(i)?) * (Ivl::from((degree + 1) as f64) / width);
        }
        let mut upper = 0_f64;
        let mut hull = None;
        // The derivative knot vector omits 'order' end knots on
        // either side. Its active controls start at the same index.
        for k in 0..=degree {
            let mut work = row;
            for r in 1..=degree {
                let x = if r <= degree - k { lo } else { hi };
                for i in (r..=degree).rev() {
                    let a = *knots.get(first + order + i)?;
                    let b = *knots.get(first + i + p + 1 - r)?;
                    if a.partial_cmp(&b) != Some(std::cmp::Ordering::Less) {
                        return None;
                    }
                    if x == b {
                        continue;
                    }
                    if x == a {
                        *work.get_mut(i)? = *work.get(i - 1)?;
                        continue;
                    }
                    let (a, b, x) = (Ivl::from(a), Ivl::from(b), Ivl::from(x));
                    *work.get_mut(i)? =
                        (*work.get(i - 1)? * (b - x) + *work.get(i)? * (x - a)) / (b - a);
                }
            }
            let v = *work.get(degree)?;
            let length = v.norm();
            if !length.is_finite() {
                return None;
            }
            upper = upper.max(length.hi);
            hull = Some(hull.map_or(v, |c: Vec3<Ivl>| {
                Vec3::new(c.x.hull(v.x), c.y.hull(v.y), c.z.hull(v.z))
            }));
        }
        let lower = hull?.norm().lo;
        if !(lower.is_finite() && lower <= upper) {
            return None;
        }
        *limits.get_mut(order - 1)? = Ivl::new(lower, upper);
    }
    let [speed, bend] = limits;
    if speed.lo <= 0. {
        return None;
    }
    Some(Bound {
        lo,
        hi,
        m1: speed.hi,
        least_speed: speed.lo,
        m2: bend.hi,
        rate: (bend / speed).hi,
        turn,
        kink: 0.,
    })
}

// The first derivative of an equal-weight cubic is quadratic and the
// second is linear. A bisection visits both end blossoms repeatedly.
// Keep the derivative controls once per knot span, and the two levels
// of each endpoint's blossom for its two children. Every operation
// below follows the scalar interval evaluation in equal_weight_bound.
type Derivative = scx_num::vector3d::Vec3<Ivl>;

#[derive(Clone, Copy)]
struct CubicAt {
    t: f64,
    row: [Derivative; 2],
    speed: Derivative,
    bend: Derivative,
}

struct CubicSpan {
    knots: [f64; 4],
    first: [Derivative; 3],
    second: [Derivative; 2],
    recent: [Option<CubicAt>; 4],
    cursor: usize,
}

impl CubicSpan {
    fn new(curve: &NurbsCurve<3>, lo: f64, hi: f64) -> Option<Self> {
        if curve.degree() != 3 || lo.partial_cmp(&hi) != Some(std::cmp::Ordering::Less) {
            return None;
        }
        let knots = curve.knots();
        let k = knots.partition_point(|&x| x <= lo).checked_sub(1)?;
        let i = k.checked_sub(3)?;
        if hi > *knots.get(k + 1)? {
            return None;
        }
        let weights = curve.weights()?.get(i..=k)?;
        let w = *weights.first()?;
        if !(w > 0. && w.is_finite() && weights.iter().all(|&x| x == w)) {
            return None;
        }
        let w = Ivl::from(w);
        let xyz = curve.points().get(i..=k)?;
        let numerator = curve.weighted_points()?.get(i..=k)?;
        let point = |j: usize| {
            let (x, n) = (*xyz.get(j)?, *numerator.get(j)?);
            let at = |x, n| Ivl::from(x).hull(Ivl::from(n) / w);
            Some(Derivative::new(
                at(x[0], n[0]),
                at(x[1], n[1]),
                at(x[2], n[2]),
            ))
        };
        let row = [point(0)?, point(1)?, point(2)?, point(3)?];
        let derivative = |data: &[Derivative], order: usize, j: usize| {
            let width = Ivl::from(*knots.get(i + j + 4)?) - Ivl::from(*knots.get(i + j + order)?);
            if width.lo <= 0. {
                return None;
            }
            Some((*data.get(j + 1)? - *data.get(j)?) * (Ivl::from((4 - order) as f64) / width))
        };
        let first = [
            derivative(&row, 1, 0)?,
            derivative(&row, 1, 1)?,
            derivative(&row, 1, 2)?,
        ];
        let second = [derivative(&first, 2, 0)?, derivative(&first, 2, 1)?];
        let knots = [
            *knots.get(k - 1)?,
            *knots.get(k)?,
            *knots.get(k + 1)?,
            *knots.get(k + 2)?,
        ];
        Some(Self {
            knots,
            first,
            second,
            recent: [None; 4],
            cursor: 0,
        })
    }

    fn interpolate(u: Derivative, v: Derivative, a: f64, b: f64, t: f64) -> Option<Derivative> {
        if a.partial_cmp(&b) != Some(std::cmp::Ordering::Less) {
            return None;
        }
        if t == b {
            return Some(v);
        }
        if t == a {
            return Some(u);
        }
        let (a, b, t) = (Ivl::from(a), Ivl::from(b), Ivl::from(t));
        Some((u * (b - t) + v * (t - a)) / (b - a))
    }

    fn endpoint(&mut self, t: f64) -> Option<CubicAt> {
        for p in self.recent.iter().flatten() {
            if p.t.to_bits() == t.to_bits() {
                return Some(*p);
            }
        }
        let [a, b, c, d] = self.knots;
        let [x, y, z] = self.first;
        let row = [
            Self::interpolate(x, y, a, c, t)?,
            Self::interpolate(y, z, b, d, t)?,
        ];
        let speed = Self::interpolate(row[0], row[1], b, c, t)?;
        let bend = Self::interpolate(self.second[0], self.second[1], b, c, t)?;
        let result = CubicAt {
            t,
            row,
            speed,
            bend,
        };
        *self.recent.get_mut(self.cursor)? = Some(result);
        self.cursor = (self.cursor + 1) % self.recent.len();
        Some(result)
    }

    fn range<const N: usize>(data: [Derivative; N]) -> Option<Ivl> {
        let mut upper = 0_f64;
        let mut hull = None;
        for v in data {
            let length = v.norm();
            if !length.is_finite() {
                return None;
            }
            upper = upper.max(length.hi);
            hull = Some(hull.map_or(v, |c: Derivative| {
                Derivative::new(c.x.hull(v.x), c.y.hull(v.y), c.z.hull(v.z))
            }));
        }
        let lower = hull?.norm().lo;
        (lower.is_finite() && lower <= upper).then(|| Ivl::new(lower, upper))
    }

    fn bound(&mut self, lo: f64, hi: f64, turn: f64) -> Option<Bound> {
        let [_, b, c, _] = self.knots;
        if !(b <= lo && lo < hi && hi <= c) {
            return None;
        }
        let left = self.endpoint(lo)?;
        let right = self.endpoint(hi)?;
        let middle = Self::interpolate(left.row[0], left.row[1], b, c, hi)?;
        let speed = Self::range([left.speed, middle, right.speed])?;
        let bend = Self::range([left.bend, right.bend])?;
        if speed.lo <= 0. {
            return None;
        }
        Some(Bound {
            lo,
            hi,
            m1: speed.hi,
            least_speed: speed.lo,
            m2: bend.hi,
            rate: (bend / speed).hi,
            turn,
            kink: 0.,
        })
    }
}

impl Replay<'_> {
    fn prepare_cubic(&mut self, curve: &NurbsCurve<3>, lo: f64, hi: f64) -> Option<&mut CubicSpan> {
        if curve.degree() != 3 || !curve.is_rational() {
            return None;
        }
        if self
            .cubic
            .as_ref()
            .is_none_or(|span| !(span.knots[1] <= lo && hi <= span.knots[2]))
        {
            let next = CubicSpan::new(curve, lo, hi)?;
            if let Some(span) = self.cubic.as_deref_mut() {
                *span = next;
            } else {
                self.cubic = Some(Box::new(next));
            }
        }
        self.cubic.as_deref_mut()
    }

    fn cubic(&mut self, curve: &NurbsCurve<3>, lo: f64, hi: f64, turn: f64) -> Option<Bound> {
        self.prepare_cubic(curve, lo, hi)?.bound(lo, hi, turn)
    }
}

#[cfg(test)]
fn assert_bound_eq(a: Bound, b: Bound) {
    let bits = |x: Bound| {
        [
            x.lo,
            x.hi,
            x.m1,
            x.least_speed,
            x.m2,
            x.rate,
            x.turn,
            x.kink,
        ]
        .map(f64::to_bits)
    };
    assert_eq!(bits(a), bits(b), "{a:?} {b:?}");
}

#[cfg(test)]
mod equal_cubic_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs::KnotVector;
    use std::sync::Arc;

    #[test]
    fn subdivision_keeps_all_equal_weight_interval_bounds_bit_for_bit() {
        let mut matched = 0;
        for knots in [
            vec![0., 0., 0., 0., 1., 1., 1., 1.],
            vec![-3., -3., -3., -3., 0., 0., 0.25, 1., 1., 1., 1.],
            vec![
                0., 0., 0., 0., 0.25, 0.25, 0.25, 0.25001, 0.25001, 0.88, 1., 1., 1., 1.,
            ],
            vec![0., 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.],
        ] {
            let count = knots.len() - 4;
            for shift in [0., -220500., 268435456.] {
                for scale in [0.0025, -1., 12.25] {
                    let points: Vec<_> = (0..count)
                        .map(|i| {
                            let j = i as f64;
                            [shift + scale * j, shift - scale * j * j, scale / (1. + j)]
                        })
                        .collect();
                    for weight in [0.134, 1., 23.625] {
                        let curve = Arc::new(
                            NurbsCurve::new(
                                KnotVector::new(3, knots.clone()).unwrap(),
                                points.clone(),
                                Some(vec![weight; count]),
                            )
                            .unwrap(),
                        );
                        let mut memo = Replay::for_edge(&curve, None);
                        for (i, pair) in knots[3..=count].windows(2).enumerate() {
                            let [a, b] = [pair[0], pair[1]];
                            if a == b {
                                continue;
                            }
                            for n in [1, 2, 4, 8, 16, 5, 3, 1] {
                                let at = |j| {
                                    if j == n {
                                        b
                                    } else {
                                        a + (b - a) * f64::from(j) / f64::from(n)
                                    }
                                };
                                for j in 0..n {
                                    let (lo, hi) = (at(j), at(j + 1));
                                    let turn = if i % 2 == 0 { f64::INFINITY } else { 0.375 };
                                    let ordinary = equal_weight_bound(&curve, lo, hi, turn);
                                    let shared = memo.cubic(&curve, lo, hi, turn);
                                    assert_eq!(shared.is_some(), ordinary.is_some());
                                    if let (Some(a), Some(b)) = (shared, ordinary) {
                                        assert_bound_eq(a, b);
                                        matched += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(matched > 5000);
    }

    /// The bounds a span is taken by at once ([`quick_span`], [`equal_weight_bound`]) and the
    /// segments joined over a knot the tangent runs through ([`over_knot`]), against points of
    /// the curve alone: its secants, its second differences and its distance from each chord.
    #[test]
    fn quick_bounds_and_joined_knots_hold_the_curve_itself() {
        let need = |chord| Need {
            edges: Proofs::Prove,
            chord,
            angle: None,
            floor: 0.0,
            edge_length: None,
            slope: 0.0,
            face_len: f64::INFINITY,
            bend_len: f64::INFINITY,
            pin_len: f64::INFINITY,
            param_steps: Vec::new(),
            breaks: Vec::new(),
            least: 1,
            zone: 0.0,
        };
        let on = |c: &NurbsCurve<3>, t: f64| {
            let [x, y, z] = c.point(t, Approach::Below).unwrap();
            scx_num::vector3d::Vec3::new(x, y, z)
        };
        let far = |c: &NurbsCurve<3>, lo: f64, hi: f64| {
            let (p, q) = (on(c, lo), on(c, hi));
            (1..32)
                .map(|i| {
                    let x = f64::from(i) / 32.0;
                    (on(c, lo + (hi - lo) * x) - (p + (q - p) * x)).length()
                })
                .fold(0.0, f64::max)
        };
        let (mut quick, mut equal, mut joined) = (0, 0, 0);
        for p in 3..=5_usize {
            // Even spans, uneven ones, and knots of multiplicity two: `C'` is continuous.
            // The gentle ones take one segment over their knots.
            for (inner, bend) in [
                (vec![0.25, 0.5, 0.75], 1.0),
                (vec![0.02, 0.4, 0.41, 0.9], 1.0),
                (vec![0.3, 0.3, 0.6, 0.6], 1.0),
                (vec![0.25, 0.5, 0.75], 0.01),
                (vec![0.02, 0.4, 0.41, 0.9], 0.01),
                (vec![0.3, 0.3, 0.6, 0.6], 0.01),
            ] {
                let ends = |x| std::iter::repeat_n(x, p + 1);
                let knots: Vec<f64> = ends(0.0).chain(inner).chain(ends(1.0)).collect();
                let n = knots.len() - p - 1;
                let points: Vec<_> = (0..n)
                    .map(|i| {
                        let x = i as f64;
                        let along = knots[i + 1..=i + p].iter().sum::<f64>() / p as f64;
                        let [y, z] = [(x * x * 0.7) % 2.0, (x * 1.3) % 1.0];
                        [10.0 * along, bend * y, bend * z]
                    })
                    .collect();
                let uneven = (0..n).map(|i| 1.0 + 0.4 * (i % 3) as f64).collect();
                for weights in [None, Some(vec![2.5; n]), Some(uneven)] {
                    let c = NurbsCurve::new(
                        KnotVector::new(p, knots.clone()).unwrap(),
                        points.clone(),
                        weights,
                    )
                    .unwrap();
                    for w in knots.windows(2).filter(|w| w[0] < w[1]) {
                        for (x, y) in [(0.0, 1.0), (0.0, 0.5), (0.3, 0.45), (0.9, 1.0)] {
                            let at = |x: f64| w[0] + (w[1] - w[0]) * x;
                            let (lo, hi) = (at(x), if y < 1.0 { at(y) } else { w[1] });
                            let q = quick_span(&c, lo, hi, f64::INFINITY);
                            let e = equal_weight_bound(&c, lo, hi, f64::INFINITY);
                            quick += usize::from(q.is_some());
                            equal += usize::from(e.is_some());
                            for b in q.into_iter().chain(e) {
                                assert!(far(&c, lo, hi) <= sag(b.m2, 0.0, hi - lo) + 1e-12);
                                let h = (hi - lo) / 16.0;
                                for i in 0..15 {
                                    let [r, s, t] =
                                        [0, 1, 2].map(|k| on(&c, lo + h * f64::from(i + k)));
                                    let secant = (s - r).length();
                                    assert!(secant <= b.m1 * h + 1e-12);
                                    assert!(secant >= b.least_speed * h - 1e-12);
                                    assert!(((t - s) - (s - r)).length() <= b.m2 * h * h + 1e-12);
                                }
                            }
                        }
                    }
                    for chord in [0.5, 0.05, 1e-3] {
                        let mut budget = Budget::unlimited();
                        let plan = spans(&c, 0.0, 1.0, &need(chord), &mut budget).unwrap();
                        joined += plan.pieces.iter().filter(|p| p.kink > 0.0).count();
                        let (params, worst) =
                            emitted(&plan.pieces, &mut budget, &mut || Ok(())).unwrap();
                        assert!(worst <= chord);
                        let mut lo = 0.0;
                        for hi in params.into_iter().chain([1.0]) {
                            let off = far(&c, lo, hi);
                            assert!(off <= plan.chord.max(worst) + 1e-12, "{off} over {chord}");
                            lo = hi;
                        }
                    }
                }
            }
        }
        assert!(
            quick > 50 && equal > 50 && joined > 5,
            "{quick} {equal} {joined}"
        );
    }

    /// The parabola `x = 12u`, `y = 2h u (1 - u)` over a knot interval from 1 that is `parts`
    /// roundings wide, and where it ends.
    fn tiny(h: f64, parts: f64) -> (Arc<NurbsCurve<3>>, f64) {
        let end = 1.0 + parts * f64::EPSILON;
        let knots = KnotVector::new(2, vec![1.0, 1.0, 1.0, end, end, end]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [6.0, h, 0.0], [12.0, 0.0, 0.0]];
        let curve = NurbsCurve::new(knots, points, Some(vec![1.0; 3])).unwrap();
        (Arc::new(curve), end)
    }

    fn proved_samples(
        curve: Arc<NurbsCurve<3>>,
        end: f64,
        chord: f64,
    ) -> Result<EdgeSamples, CurveSampleError> {
        sample_curve(
            &Curve::Nurbs(curve),
            Extent1d::new(1.0, end).unwrap(),
            &TessSpec::new(Length::from_mm(chord), scx_num::units::Resolution::DEFAULT).unwrap(),
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// Sixteen roundings in the whole interval: three equal steps come out as 5, 6 and 5 of
    /// them, and the middle one left the curve by 0.01266 mm where 0.01 was asked for and said
    /// to be proved (#3253's review).
    #[test]
    fn a_step_its_rounding_widens_is_held_to_the_chord() {
        for (h, chord) in [
            (0.179_999_999_999_999_2, 0.01),
            (1.0, 0.055_555_555_555_555_8),
        ] {
            let (curve, end) = tiny(h, 16.0);
            let s = proved_samples(curve, end, chord).unwrap();
            let parts: Vec<_> = s.params.iter().map(|t| (t - 1.0) / (end - 1.0)).collect();
            assert_eq!(parts, [0.25, 0.5, 0.75]);
            // `h / 2` times the square of a step's share of the interval.
            let real = h / 32.0;
            assert!(s.chord.mm() <= chord && real <= s.chord.mm() * (1.0 + 1e-12));
            assert!(s.owed().is_none());
        }
    }

    /// Two neighbouring numbers: the curve asks for segments no parameter can cut, so nothing
    /// is said of it.
    #[test]
    fn a_step_no_number_cuts_is_not_proved() {
        let (curve, end) = tiny(0.18, 1.0);
        assert_eq!(end, 1.0_f64.next_up());
        let got = proved_samples(curve, end, 0.01);
        assert!(matches!(got, Err(CurveSampleError::NoBound)), "{got:?}");
    }

    /// The steps a face asks for and the cuts at its breaks are rounded too: each limit holds
    /// for each step that comes out, and an exact grant is the charge.
    #[test]
    fn steps_cut_for_a_face_hold_every_limit_as_rounded() {
        let unit = f64::EPSILON;
        let end = 1.0 + 64.0 * unit;
        let any = Hold {
            chord: f64::INFINITY,
            gap: 0.0,
            arc: None,
            more: true,
            len: f64::INFINITY,
            speed: 0.0,
            angle: f64::INFINITY,
            rate: 0.0,
        };
        let w = 64.0 * unit / 9.0;
        let m2 = 1.0 / (unit * unit);
        let sagged = Hold {
            chord: m2 * w * w / 8.0,
            ..any
        };
        let long = Hold {
            len: w,
            speed: 1.0,
            ..any
        };
        let turned = Hold {
            angle: w,
            rate: 1.0,
            ..any
        };
        for (hold, most) in [
            (sagged, f64::INFINITY),
            (long, f64::INFINITY),
            (turned, f64::INFINITY),
            (any, w),
        ] {
            let piece = |lo, hi, count| Piece {
                lo,
                hi,
                count,
                m2,
                kink: 0.0,
                hold: Some(hold),
                most,
            };
            // Whole, and cut at a break 23 roundings in.
            let at = 1.0 + 23.0 * unit;
            for pieces in [
                vec![piece(1.0, end, 9)],
                vec![piece(1.0, at, 4), piece(at, end, 6)],
            ] {
                let mut spent = Budget::unlimited();
                let (params, _) = emitted(&pieces, &mut spent, &mut || Ok(())).unwrap();
                let mut a = 1.0;
                for &b in params.iter().chain([&end]) {
                    assert!(a < b && b - a <= w, "{} over {w}", b - a);
                    a = b;
                }
                assert!(pieces.len() == 1 || params.contains(&at));
                let used = spent.used();
                let granted = |units| emitted(&pieces, &mut Budget::new(units), &mut || Ok(()));
                assert!(granted(used).is_ok());
                let short = granted(used - 1);
                assert!(
                    matches!(short, Err(CurveSampleError::Exhausted { .. })),
                    "{short:?}"
                );
            }
        }
    }

    #[test]
    fn clipped_cubic_rejects_only_the_full_control_hull_under_tight_limits() {
        let mut need = Need {
            edges: Proofs::Prove,
            chord: f64::INFINITY,
            angle: None,
            floor: 0.0,
            edge_length: None,
            slope: 0.0,
            face_len: f64::INFINITY,
            bend_len: f64::INFINITY,
            pin_len: f64::INFINITY,
            param_steps: Vec::new(),
            breaks: Vec::new(),
            least: 1,
            zone: 0.0,
        };
        let mut counts = [0; 3];
        for shift in [0., -3.25, 16.] {
            for weight in [0.134, 1., 23.625] {
                let k = KnotVector::new(
                    3,
                    [0., 0., 0., 0., 1., 1., 1., 1.].map(|x| x + shift).to_vec(),
                )
                .unwrap();
                // The middle derivative control has x=89.97. On [0,0.001]
                // even the speed is below 3.01. The shortcut only excludes
                // the coarse quick_span hull, never the clipped curve.
                let curve = NurbsCurve::new(
                    k,
                    vec![[0., 0., 0.], [0.01, 1., 0.], [30., 2., 0.], [30.01, 3., 0.]],
                    Some(vec![weight; 4]),
                )
                .unwrap();
                let span = CubicSpan::new(&curve, shift, shift + 1.).unwrap();
                for [a, b] in [
                    [0., 0.001],
                    [0.999, 1.],
                    [0.015, 0.037],
                    [0.25, 0.75],
                    [0.5, 0.5_f64.next_up() + 1e-8],
                ] {
                    let (lo, hi) = (a + shift, b + shift);
                    let h = hi - lo;
                    let q = quick_span(&curve, lo, hi, f64::INFINITY).unwrap();
                    assert!(q.m1 >= 89.96);
                    let length = h * q.m1;
                    let chord = h * h * q.m2 / 8.;
                    for (category, bound) in [length, length, chord].into_iter().enumerate() {
                        for value in [
                            0.25 * bound,
                            bound.next_down(),
                            bound,
                            bound.next_up(),
                            2. * bound,
                            f64::INFINITY,
                        ] {
                            need.edge_length = (category == 0).then_some(value);
                            need.face_len = if category == 1 { value } else { f64::INFINITY };
                            need.chord = if category == 2 { value } else { f64::INFINITY };
                            let reject = span.needs_multiple(h, &need);
                            if reject {
                                assert!(q.raw(&need) > 1.);
                                counts[category] += 1;
                            }
                            if value >= 2. * bound {
                                assert!(q.raw(&need) <= 1.);
                                assert!(!reject);
                            }
                        }
                    }
                }
            }
        }
        assert!(counts.into_iter().all(|count| count >= 45));
    }

    #[test]
    fn span_must_not_leak_into_a_nonconstant_weight_neighbour() {
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.]).unwrap();
        let pts = vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [1.5, 2., 0.],
            [2., 2., 1.],
            [2., 3., 1.],
        ];
        let weights = vec![1., 1., 1., 1., 1_f64.next_up()];
        let curve = Arc::new(NurbsCurve::new(k, pts, Some(weights)).unwrap());
        let mut memo = Replay::for_edge(&curve, None);
        assert!(memo.cubic(&curve, 0., 0.5, 0.).is_some());
        assert!(memo.cubic(&curve, 0.25, 0.75, 0.).is_none());
        assert!(memo.cubic(&curve, 0.5, 0.51, 0.).is_none());
        assert!(memo.cubic(&curve, 0.2, 0.2, 0.).is_none());
        let left = memo.cubic(&curve, 0.125, 0.5, 0.).unwrap();
        assert_bound_eq(left, equal_weight_bound(&curve, 0.125, 0.5, 0.).unwrap());
    }
}

// quick_span bounds the hull of all derivative controls. With constant
// weights the denominator derivatives are zero. The same Euclidean
// derivative controls are inside both enclosures (the origin shift
// cancels). The minimum absolute coordinate of any one such control
// bounds that hull's maximum norm from below. If even this partial
// lower bound excludes the single-segment path, run ordinary subdivision.
impl CubicSpan {
    fn needs_multiple(&self, h: f64, need: &Need) -> bool {
        let lower = |rows: &[Derivative]| {
            rows.iter()
                .fold(0_f64, |v, r| v.max(r.x.mig()).max(r.y.mig()).max(r.z.mig()))
        };
        let bend = lower(&self.second);
        if bend.is_finite() && need.chord > 0. && h * sqrt(bend / (8. * need.chord)) > 1. {
            return true;
        }
        let length = need.face_len.min(need.edge_length.unwrap_or(f64::INFINITY));
        let speed = lower(&self.first);
        speed.is_finite() && need.slope >= 0. && length > 0. && h * speed / length > 1.
    }
}
