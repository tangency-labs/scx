// Written for solidcorex. Apache-2.0.
//! A face developed: its loops' pcurves laid flat by its chart (the exact class,
//! [`develop_face`]), or walked on a B-spline surface certified flat (the certified class,
//! [`develop_certified_face`]); and two images of one edge proved one curve ([`same_image`])
//! (ported from the pin's `develop/face.rs`).
//!
//! Each pcurve is decided from its data. On a plane the flat is the parameters, so every
//! pcurve is its own image. On a cylinder a straight pcurve along `u` or `v` is a line, and on
//! a cone one along `u` an arc about the flat's origin and one along `v` a line through it.
//! Any other pcurve on a cylinder or a cone is certified Hermite spans within `target`,
//! developed on the surface's exact NURBS image (the same uv) from the chart's point and
//! heading at its start. The pin's cylinder parameter is its angle, under which its chart is
//! linear and maps every pcurve exactly; scx's is the arcs parameter (the angle is `2 atan` of
//! a linear `tau`), under which only the iso lines are lines and no exact image of another
//! pcurve exists, so those are spans, each within `target` of the exact image (ruling for
//! slice 8).
//!
//! | pin (`develop/face.rs`) | here |
//! |---|---|
//! | `FlatEdge::{Seg { seg: Seg2, ends }, Curve, Spans}` | [`FlatEdge::{Line, Arc, Curve, Spans}`](FlatEdge): only lines and arcs are the exact class, so `Seg2`'s other kinds are unrepresentable |
//! | `FlatFace` | [`FlatFace`] |
//! | `along` | [`along`], through [`NurbsCurve::reversed`] (knots negated, exact) |
//! | `FlatEdge::{ends, bound, moved, mirrored}` | the same; `moved` refuses [`FaceRefusal`] |
//! | `FlatFace::{moved, mirrored, bound}` | the same |
//! | `develop_face`, `flat_edge`, `straight`, `closed` | [`develop_face`] and private helpers; the chart's `segment` is `iso_segment` here, its `point_bound` [`FaceChart::point_bound`] |
//! | `develop_certified_face` | [`develop_certified_face`], refusing with [`WalkRefusal`] |
//! | `same_image` and `reversed_edge`, `end_samples`, `over_disc`, `arcs_agree`, `arc_against_line`, `control_samples`, `compare`, `dist_to_segment`, `same_knots`, `against_line` | [`same_image`] and private helpers of the same names; `is_line` is a match |
//! | `flip`, `flip_vec`, `grow`, `control_growth`, `grow_vector`, `mirror_seg`, `mirror_curve`, `flat_ends`, `clamped` | private helpers; `flat_ends` is [`FlatEdge::ends`], `clamped` is [`KnotVector::is_clamped`](scx_nurbs::KnotVector::is_clamped) |
//! | `spiral::develop_cone_edge` (a cone's non-iso pcurve as Hermite spans) | `straight_spans` for a straight pcurve on a cylinder or a cone, in closed form over the arcs angle (PF1873); any other pcurve through `spline_edge` |
//! | `no_image`, `apart` (`SolidError` builders) | [`FaceRefusal::NoExactImage`], [`FaceRefusal::ImagesApart`] |
//!
//! An arc here is its centre, its two end points and its sense (scx-planar's arc), not the
//! pin's radius and angles: its moved rounding is that of the three points it stores, and
//! [`same_image`] reads its radius, start angle and signed sweep from them, its data error
//! `(3 + pi)` times its end bound (see `arc_data_bound`). It sweeps less than a turn, so the
//! pin's arc of extra turns has no counterpart.
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §4-2;
//! D. Fuchs and S. Tabachnikov, *More on paperfolding*, Amer. Math. Monthly 106 (1999);
//! N. J. Higham, *Accuracy and Stability of Numerical Algorithms* (2002), §3.1 (`γ_n`).

use core::f64::consts::TAU;
use core::fmt;

use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, AngleWave2, OnChart};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::motion2::Rigid2;
use scx_num::trig::Ranged;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{Approach, NurbsCurve};
use scx_planar::Segment;

use crate::face_chart::{ChartRefusal, FaceChart, Kind, angle_rounding};
use crate::spline_edge::{EdgeRefusal, FlatSpan, Pose, read_edge, turn};
use crate::spline_flat::{FlatRefusal, SplineFlat, certify_flat};
use crate::spline_walk::{WalkRefusal, walk_face};
use crate::uncertainty::{Uncertainty, l1, moved_pcurve};

/// A flat edge: a line or an arc of the exact class, a pcurve's image by a linear chart, or
/// Hermite spans of the certified class. Each exact kind carries the proved bound of its two
/// ends' rounding, `[start, end]`.
#[derive(Clone, Debug, PartialEq)]
pub enum FlatEdge {
    /// A line.
    Line {
        /// Its start.
        start: Point2,
        /// Its end.
        end: Point2,
        /// The bound of each end's rounding, `[start, end]`.
        ends: [f64; 2],
    },
    /// A circular arc from `start` to `end` about `centre`, counter-clockwise for
    /// [`Sense::Forward`].
    Arc {
        /// Its centre.
        centre: Point2,
        /// Its start.
        start: Point2,
        /// Its end.
        end: Point2,
        /// Its turning sense.
        sense: Sense,
        /// The bound of each end's rounding, `[start, end]`; each also bounds the centre's.
        ends: [f64; 2],
    },
    /// The image of a pcurve by a linear chart.
    Curve {
        /// The image curve.
        curve: NurbsCurve<2>,
        /// The bound of each end's rounding, `[start, end]`.
        ends: [f64; 2],
        /// The largest bound of any control point's rounding.
        points: f64,
    },
    /// Cubic Hermite spans of the certified class, each within its own `bound` of the
    /// developed edge; `bound` the largest.
    Spans {
        /// The spans in parameter order.
        spans: Vec<FlatSpan>,
        /// The largest span bound.
        bound: f64,
    },
}

/// A developed face: for each loop, its edges' images in order, in the flat frame.
#[derive(Clone, Debug, PartialEq)]
pub struct FlatFace {
    /// The loops, in the face's order.
    pub loops: Vec<Vec<FlatEdge>>,
}

/// Why a face is not developed, or a flat edge or face not moved or without ends.
#[derive(Clone, Debug, PartialEq)]
pub enum FaceRefusal {
    /// An edge has no ends: a curve on unclamped knots, or spans with none.
    NoExactImage,
    /// A moved control point overflows.
    NotFinite,
    /// A face with no loop, or a loop with no edge.
    NoLoops,
    /// Loop `index` does not close in the flat: an edge's end lies `gap` from the next
    /// edge's start, past the two ends' bounds.
    LoopOpen {
        /// The loop.
        index: usize,
        /// The gap.
        gap: f64,
    },
    /// The chart refuses a point (a cone's apex, a point behind it).
    Chart(ChartRefusal),
    /// The surface has no exact NURBS image over the pcurve's box (a pcurve past a turn).
    NoNurbsImage,
    /// The surface's NURBS image over the pcurve's box is not certified flat.
    NotFlat(FlatRefusal),
    /// The pcurve's spans refuse ([`read_edge`] and its development).
    Edge(EdgeRefusal),
    /// Two images of one edge lie `gap` apart at a compared point, past the `allowed` of
    /// their bounds, the faces' placement uncertainties and the rounding.
    ImagesApart {
        /// The gap.
        gap: f64,
        /// What the bounds allow.
        allowed: f64,
    },
}

impl fmt::Display for FaceRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoExactImage => f.write_str("a flat edge has no exact ends"),
            Self::NotFinite => f.write_str("a moved flat edge is not finite"),
            Self::NoLoops => f.write_str("a face with no loop, or a loop with no edge"),
            Self::LoopOpen { index, gap } => {
                write!(f, "loop {index} does not close in the flat (gap {gap})")
            }
            Self::Chart(c) => write!(f, "the chart refuses: {c}"),
            Self::NoNurbsImage => f.write_str("the surface has no NURBS image over the pcurve"),
            Self::NotFlat(r) => write!(f, "the surface is not certified flat: {r}"),
            Self::Edge(e) => write!(f, "the edge's spans refuse: {e}"),
            Self::ImagesApart { gap, allowed } => {
                write!(f, "two images of one edge lie {gap} apart, past {allowed}")
            }
        }
    }
}

impl std::error::Error for FaceRefusal {}

impl From<ChartRefusal> for FaceRefusal {
    fn from(r: ChartRefusal) -> Self {
        Self::Chart(r)
    }
}

/// The pcurve run with its loop: itself for a forward use; for a backward one its controls
/// reversed and its knots negated in reverse order, each exact.
#[must_use]
pub fn along(c: &NurbsCurve<2>, forward: bool) -> NurbsCurve<2> {
    if forward { c.clone() } else { c.reversed() }
}

/// A use's pcurve as [`develop_face`] reads it, run with its loop: a NURBS curve, or an
/// angle line (`AngleLine2`, a line in angle and height) between two of its parameters. The
/// angle line has no NURBS form in the arcs uv when its height moves with its angle (a helix
/// on a cylinder, PF1916), but a cylinder's chart is linear in the angle, so its image there
/// is the line between its ends' (the pin's radians uv made it a straight pcurve).
#[derive(Clone, Debug, PartialEq)]
pub enum UvPiece {
    /// A NURBS pcurve.
    Nurbs(NurbsCurve<2>),
    /// An angle line run from its parameter `run[0]` to `run[1]`.
    Angle {
        /// The angle line.
        line: AngleLine2,
        /// Its parameters at the use's start and end.
        run: [f64; 2],
    },
    /// An angle wave (a plane's oblique section of a cylinder, on the cylinder) run from its
    /// parameter `run[0]` to `run[1]`.
    Wave {
        /// The angle wave.
        wave: AngleWave2,
        /// Its parameters at the use's start and end.
        run: [f64; 2],
    },
    /// A 3-D curve through its surface's chart inverse (an `OnChart` pcurve) run from its
    /// parameter `run[0]` to `run[1]`: laid flat through the 3-D curve itself, as the flat
    /// image is a function of the point (PF1923).
    OnChart {
        /// The pcurve.
        on: Arc<OnChart>,
        /// Its parameters at the use's start and end.
        run: [f64; 2],
    },
}

impl From<NurbsCurve<2>> for UvPiece {
    fn from(c: NurbsCurve<2>) -> Self {
        Self::Nurbs(c)
    }
}

impl UvPiece {
    /// The piece run the other way for a backward use ([`along`] for a NURBS one; an angle
    /// line's run swapped), each exact.
    #[must_use]
    pub fn along(&self, forward: bool) -> Self {
        match self {
            Self::Nurbs(c) => Self::Nurbs(along(c, forward)),
            Self::Angle { line, run: [a, b] } => Self::Angle {
                line: *line,
                run: if forward { [*a, *b] } else { [*b, *a] },
            },
            Self::Wave { wave, run: [a, b] } => Self::Wave {
                wave: *wave,
                run: if forward { [*a, *b] } else { [*b, *a] },
            },
            Self::OnChart { on, run: [a, b] } => Self::OnChart {
                on: Arc::clone(on),
                run: if forward { [*a, *b] } else { [*b, *a] },
            },
        }
    }
}

/// The reflection `(x, y) -> (x, -y)` of a point.
fn flip(p: Point2) -> Point2 {
    Point2::new(p.x, -p.y)
}

/// The reflection of a vector.
fn flip_vec(v: Vec2) -> Vec2 {
    Vec2::new(v.x, -v.y)
}

/// The rounding a point gains under a rigid motion: two products, a sum and the shift per
/// coordinate.
fn grow(m: &Rigid2, p: Point2) -> f64 {
    let s = m.shift();
    gamma(4) * (p.x.abs() + p.y.abs() + s.x.abs() + s.y.abs())
}

/// The largest rounding a rigid motion adds to a control point of `c`; a rational one's also
/// carries the division by its weight.
fn control_growth(m: &Rigid2, c: &NurbsCurve<2>) -> f64 {
    let rational = c.weights().is_some();
    c.points()
        .iter()
        .map(|&[x, y]| {
            let p = Point2::new(x, y);
            let own = if rational {
                gamma(1) * l1(m.point(p))
            } else {
                0.0
            };
            grow(m, p) + own
        })
        .fold(0.0, f64::max)
}

/// The rounding a rigid motion adds to the rate `d`, `gamma(4)` of its components' sizes.
fn grow_vector(d: Vec2) -> f64 {
    gamma(4) * (d.x.abs() + d.y.abs())
}

/// The end control points of a curve on clamped knots.
fn curve_ends(c: &NurbsCurve<2>) -> Option<[Point2; 2]> {
    if !c.knot_vector().is_clamped() {
        return None;
    }
    match (c.points().first(), c.points().last()) {
        (Some(&[x0, y0]), Some(&[x1, y1])) => Some([Point2::new(x0, y0), Point2::new(x1, y1)]),
        _ => None,
    }
}

impl FlatEdge {
    /// The two ends' images and their proved rounding bounds.
    ///
    /// # Errors
    ///
    /// [`FaceRefusal::NoExactImage`] for a curve on unclamped knots or spans with none.
    pub fn ends(&self) -> Result<([Point2; 2], [f64; 2]), FaceRefusal> {
        match self {
            Self::Line { start, end, ends }
            | Self::Arc {
                start, end, ends, ..
            } => Ok(([*start, *end], *ends)),
            Self::Curve { curve, ends, .. } => curve_ends(curve)
                .map(|p| (p, *ends))
                .ok_or(FaceRefusal::NoExactImage),
            Self::Spans { spans, bound } => match (spans.first(), spans.last()) {
                (Some(first), Some(last)) => Ok(([first.p[0], last.p[1]], [*bound, *bound])),
                _ => Err(FaceRefusal::NoExactImage),
            },
        }
    }

    /// The largest proved rounding bound of the edge's ends, or its largest span bound.
    #[must_use]
    pub fn bound(&self) -> f64 {
        match self {
            Self::Line { ends: [a, b], .. }
            | Self::Arc { ends: [a, b], .. }
            | Self::Curve { ends: [a, b], .. } => a.max(*b),
            Self::Spans { bound, .. } => *bound,
        }
    }

    /// The line or arc as a planar segment; `None` for a curve or spans.
    #[must_use]
    pub fn segment(&self) -> Option<Segment> {
        match *self {
            Self::Line { start, end, .. } => Some(Segment::Line { start, end }),
            Self::Arc {
                centre,
                start,
                end,
                sense,
                ..
            } => Some(Segment::Arc {
                centre,
                start,
                end,
                sense,
            }),
            Self::Curve { .. } | Self::Spans { .. } => None,
        }
    }

    /// The edge carried by a rigid motion, its ends' bounds grown by the rounding the motion
    /// adds.
    ///
    /// # Errors
    ///
    /// [`FaceRefusal::NoExactImage`] for an edge with no ends ([`FlatEdge::ends`]);
    /// [`FaceRefusal::NotFinite`] where a moved control point overflows.
    pub fn moved(&self, m: &Rigid2) -> Result<Self, FaceRefusal> {
        let ([a, b], [ea, eb]) = self.ends()?;
        Ok(match self {
            Self::Line { start, end, .. } => Self::Line {
                start: m.point(*start),
                end: m.point(*end),
                ends: [ea + grow(m, a), eb + grow(m, b)],
            },
            Self::Arc {
                centre,
                start,
                end,
                sense,
                ..
            } => {
                let c = grow(m, *centre);
                Self::Arc {
                    centre: m.point(*centre),
                    start: m.point(*start),
                    end: m.point(*end),
                    sense: *sense,
                    ends: [ea + grow(m, a).max(c), eb + grow(m, b).max(c)],
                }
            }
            Self::Curve { curve, points, .. } => Self::Curve {
                curve: moved_pcurve(m, curve).ok_or(FaceRefusal::NotFinite)?,
                ends: [ea + grow(m, a), eb + grow(m, b)],
                points: points + control_growth(m, curve),
            },
            Self::Spans { spans, .. } => {
                let spans: Vec<FlatSpan> = spans
                    .iter()
                    .map(|sp| {
                        let FlatSpan {
                            t,
                            p: [p0, p1],
                            d: [d0, d1],
                            bound,
                        } = *sp;
                        FlatSpan {
                            t,
                            p: [m.point(p0), m.point(p1)],
                            d: [m.vector(d0), m.vector(d1)],
                            bound: bound
                                + grow(m, p0).max(grow(m, p1))
                                + (t[1] - t[0]) * grow_vector(d0).max(grow_vector(d1)),
                        }
                    })
                    .collect();
                let bound = spans.iter().map(|s| s.bound).fold(0.0, f64::max);
                Self::Spans { spans, bound }
            }
        })
    }

    /// The edge's image under the reflection `(x, y) -> (x, -y)`: an arc turns the other way,
    /// a curve's knots are kept; bounds and parameters kept (negation is exact).
    #[must_use]
    pub fn mirrored(&self) -> Self {
        match self {
            Self::Line { start, end, ends } => Self::Line {
                start: flip(*start),
                end: flip(*end),
                ends: *ends,
            },
            Self::Arc {
                centre,
                start,
                end,
                sense,
                ends,
            } => Self::Arc {
                centre: flip(*centre),
                start: flip(*start),
                end: flip(*end),
                sense: sense.reversed(),
                ends: *ends,
            },
            Self::Curve {
                curve,
                ends,
                points,
            } => Self::Curve {
                curve: mirror_curve(curve),
                ends: *ends,
                points: *points,
            },
            Self::Spans { spans, bound } => Self::Spans {
                spans: spans
                    .iter()
                    .map(|sp| FlatSpan {
                        t: sp.t,
                        p: sp.p.map(flip),
                        d: sp.d.map(flip_vec),
                        bound: sp.bound,
                    })
                    .collect(),
                bound: *bound,
            },
        }
    }
}

/// A pcurve under the reflection `(u, v) -> (u, -v)`, controls (and weighted controls) negated
/// in v; the knots and weights kept. Negation is exact, so the curve stays valid.
fn mirror_curve(c: &NurbsCurve<2>) -> NurbsCurve<2> {
    let kv = c.knot_vector().clone();
    let flipped = |ps: &[[f64; 2]]| ps.iter().map(|&[x, y]| [x, -y]).collect::<Vec<_>>();
    let mirrored = match (c.weighted_points(), c.weights()) {
        (Some(wp), Some(w)) => NurbsCurve::from_homogeneous(kv, flipped(wp), w.to_vec()),
        _ => NurbsCurve::new(kv, flipped(c.points()), None),
    };
    // The knots, the counts and the weights are the valid curve's own and every control is
    // finite (negated), so the construction cannot refuse; keep the curve if it ever did.
    mirrored.unwrap_or_else(|_| c.clone())
}

impl FlatFace {
    /// The face carried by a rigid motion, edge by edge; loops and their order kept.
    ///
    /// # Errors
    ///
    /// As [`FlatEdge::moved`].
    pub fn moved(&self, m: &Rigid2) -> Result<Self, FaceRefusal> {
        Ok(Self {
            loops: self
                .loops
                .iter()
                .map(|lp| lp.iter().map(|e| e.moved(m)).collect::<Result<Vec<_>, _>>())
                .collect::<Result<Vec<_>, _>>()?,
        })
    }

    /// The face's image under the reflection `(x, y) -> (x, -y)`, edge by edge.
    #[must_use]
    pub fn mirrored(&self) -> Self {
        Self {
            loops: self
                .loops
                .iter()
                .map(|lp| lp.iter().map(FlatEdge::mirrored).collect())
                .collect(),
        }
    }

    /// The largest rounding bound over every edge; `0` for a face with no edge.
    #[must_use]
    pub fn bound(&self) -> f64 {
        self.loops
            .iter()
            .flatten()
            .map(FlatEdge::bound)
            .fold(0.0, f64::max)
    }
}

/// Every loop of a face on `flat`, a B-spline surface certified to lie flat, developed at
/// `depth` (the certified class): each edge as spans within `target`, walked from the first
/// loop's first edge, whose start is the flat's origin and whose heading is `+x`.
///
/// # Errors
///
/// The walk's refusals ([`walk_face`]).
pub fn develop_certified_face(
    flat: &SplineFlat<'_>,
    depth: f64,
    loops: &[Vec<NurbsCurve<2>>],
    target: f64,
) -> Result<FlatFace, WalkRefusal> {
    let start = Pose {
        point: [Ivl::from(0.0), Ivl::from(0.0)],
        direction: [Ivl::from(1.0), Ivl::from(0.0)],
    };
    let walked = walk_face(flat, depth, loops, &start, target)?;
    Ok(FlatFace {
        loops: walked
            .loops
            .into_iter()
            .map(|l| {
                l.edges
                    .into_iter()
                    .map(|e| FlatEdge::Spans {
                        spans: e.spans,
                        bound: e.bound,
                    })
                    .collect()
            })
            .collect(),
    })
}

/// Every loop of a face developed by its chart. Each pcurve is decided from its data: on a
/// plane every pcurve is its own image (the flat is the parameters), a straight one a line;
/// on a cylinder a straight pcurve along `u` or `v` is a line, and on a cone one along `u` an
/// arc about the flat's origin and one along `v` a line through it; any other pcurve on a
/// cylinder or a cone develops as certified Hermite spans within `target`, through
/// [`read_edge`] on the surface's exact NURBS image over the pcurve's box (the same uv), from
/// the chart's point and heading at its start. Each loop must close in the flat.
///
/// The pin's cylinder chart is linear in its angle parameter, so it maps any pcurve exactly;
/// scx's cylinder parameter is the arcs parameter, under which only the two iso directions
/// are lines, so the others are spans here, each within `target` of the exact image.
///
/// # Errors
/// [`FaceRefusal::NoLoops`]; [`FaceRefusal::Chart`] for a point the chart refuses;
/// [`FaceRefusal::NoExactImage`] for a curved pcurve on unclamped knots;
/// [`FaceRefusal::NoNurbsImage`], [`FaceRefusal::NotFlat`] and [`FaceRefusal::Edge`] for a
/// pcurve whose spans are not had; [`FaceRefusal::LoopOpen`].
pub fn develop_face(
    chart: &FaceChart,
    loops: &[Vec<UvPiece>],
    target: f64,
) -> Result<FlatFace, FaceRefusal> {
    if loops.is_empty() || loops.iter().any(Vec::is_empty) {
        return Err(FaceRefusal::NoLoops);
    }
    let loops = loops
        .iter()
        .map(|lp| {
            lp.iter()
                .map(|c| flat_edge(chart, c, target))
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    for (index, lp) in loops.iter().enumerate() {
        closed(index, lp)?;
    }
    Ok(FlatFace { loops })
}

/// The flat image of one pcurve ([`develop_face`]).
fn flat_edge(chart: &FaceChart, c: &UvPiece, target: f64) -> Result<FlatEdge, FaceRefusal> {
    match c {
        UvPiece::Nurbs(c) => nurbs_edge(chart, c, target),
        UvPiece::Angle { .. } | UvPiece::Wave { .. } => angle_edge(chart, c, target),
        UvPiece::OnChart { on, run } => on_chart_edge(chart, on, *run, target),
    }
}

/// The flat image of an angle line or an angle wave run over `run` (PF1916). On a cylinder
/// whose angle is `u` on the curve's own arcs, an angle line is the line between its ends'
/// images: the chart is linear in the angle and the line's height affine in it; each end is
/// the pcurve's at its parameter (on the arc inside the run at a break, as
/// [`develop_face`]'s other ends), bounded by the chart's point rounding. An angle line on a
/// cone (a spiral in the flat) and an angle wave on a cylinder (a sinusoid in the flat) are
/// certified Hermite spans of their closed-form images ([`curve_in_angle`]). A run may pass a
/// turn (the angle is continuous across turns). Anything else is
/// [`FaceRefusal::NoExactImage`].
fn angle_edge(chart: &FaceChart, c: &UvPiece, target: f64) -> Result<FlatEdge, FaceRefusal> {
    let (arcs, [a, b]) = match c {
        UvPiece::Angle { line, run } if line.axis() == AngleAxis::U => (line.arcs(), *run),
        UvPiece::Wave { wave, run } => (wave.arcs(), *run),
        _ => return Err(FaceRefusal::NoExactImage),
    };
    let on_turn = chart.arcs() == Some(arcs) && arcs.is_turn();
    // Any finite run: the angle is continuous across the arcs' turns, so a run past a turn
    // lies flat past the circumference (a helical strip), as the pin's straight radians
    // pcurve does.
    let within = a.is_finite() && b.is_finite() && a != b;
    if !(on_turn && within) {
        return Err(FaceRefusal::NoExactImage);
    }
    match (chart.kind(), c) {
        (Kind::Cylinder, UvPiece::Angle { line, .. }) => {
            let (inside_a, inside_b) = if a < b {
                (Approach::Above, Approach::Below)
            } else {
                (Approach::Below, Approach::Above)
            };
            let (p, q) = (
                line.jet::<0>(a, inside_a).point,
                line.jet::<0>(b, inside_b).point,
            );
            Ok(FlatEdge::Line {
                start: chart.point(p)?,
                end: chart.point(q)?,
                ends: [chart.point_bound(p)?, chart.point_bound(q)?],
            })
        }
        (Kind::Cone, UvPiece::Angle { .. }) | (Kind::Cylinder, UvPiece::Wave { .. }) => {
            curve_in_angle(chart, c, [a, b], target)
        }
        _ => Err(FaceRefusal::NoExactImage),
    }
}

/// A pcurve's height at a parameter: its value, its rate, and their roundings
/// ([`curve_in_angle`]).
type Height = Box<dyn Fn(f64) -> (f64, f64, f64, f64)>;

/// The certified Hermite spans of an angle line on a cone or an angle wave on a cylinder
/// over `[a, b]` ([`angle_edge`]), on `s = |t - a|`. Its angle is `start + sense t`, put on
/// the chart's turn by the whole turns between it and the chart's angle at `a` (`Arcs::angle`
/// of the pcurve's `u` there); its height is the line's `other + rate t` or the wave's
/// `mean + c cos t + d sin t`. Each node's point and rate come from the chart in the angle
/// ([`FaceChart::angle_jet`]), the fourth derivative's bound in closed form
/// ([`FaceChart::angle_fourth`]: the height's derivatives are the rate (a line) or at most
/// `hypot(c, d)` (a wave)).
fn curve_in_angle(
    chart: &FaceChart,
    c: &UvPiece,
    [a, b]: [f64; 2],
    target: f64,
) -> Result<FlatEdge, FaceRefusal> {
    let arcs = chart.arcs().ok_or(FaceRefusal::NoExactImage)?;
    let (start, sense, u_at_a) = match c {
        UvPiece::Angle { line, .. } => (line.start(), line.sense(), line.point(a).x),
        UvPiece::Wave { wave, .. } => (wave.start(), wave.sense(), wave.point(a).x),
        UvPiece::Nurbs(_) | UvPiece::OnChart { .. } => return Err(FaceRefusal::NoExactImage),
    };
    let sign = sense.sign();
    let raw = start + sign * a;
    let turns = ((arcs.angle(u_at_a) - raw) / TAU).round();
    let off = TAU * turns;
    if !off.is_finite() {
        return Err(FaceRefusal::NotFinite);
    }
    let dir = if b > a { 1.0 } else { -1.0 };
    let len = (b - a).abs();
    // height, its rate in t and its rounding, and the bounds on its derivatives one to four
    let (height, v_most): (Height, [f64; 4]) = match c {
        UvPiece::Angle { line, .. } => {
            let (o, r) = (line.other(), line.rate());
            (
                Box::new(move |t: f64| {
                    let v = o + r * t;
                    (v, r, gamma(2) * (o.abs() + (r * t).abs()), 0.0)
                }),
                [r.abs(), 0.0, 0.0, 0.0],
            )
        }
        UvPiece::Wave { wave, .. } => {
            let mean = wave.mean();
            let (cc, ds) = wave.amplitudes();
            let amp = scx_num::fmath::hypot(cc, ds) * (1.0 + gamma(4));
            (
                Box::new(move |t: f64| {
                    let (sn, cs) = scx_num::fmath::sin_cos(t);
                    let v = mean + cc * cs + ds * sn;
                    let v1 = -cc * sn + ds * cs;
                    (
                        v,
                        v1,
                        gamma(8) * (mean.abs() + cc.abs() + ds.abs()),
                        gamma(4) * (cc.abs() + ds.abs()),
                    )
                }),
                [amp; 4],
            )
        }
        UvPiece::Nurbs(_) | UvPiece::OnChart { .. } => return Err(FaceRefusal::NoExactImage),
    };
    // the flat radius at most its larger end's on a cone (affine in the height, which a line
    // runs monotonically); a wave is taken on a cylinder only
    let rho_most = match c {
        UvPiece::Angle { .. } => {
            let (va, ..) = height(a);
            let (vb, ..) = height(b);
            let r = |v: f64| chart.flat_radius(v).map(|r| r.unwrap_or(0.0));
            r(va)?.max(r(vb)?) * (1.0 + gamma(8))
        }
        _ => 0.0,
    };
    let fourth = chart
        .angle_fourth([1.0, 0.0, 0.0, 0.0], v_most, rho_most)
        .ok_or(FaceRefusal::NoExactImage)?;
    let at = |s: f64, _: Approach| -> Result<(Point2, f64, Vec2, f64), FaceRefusal> {
        let t = if s == len { b } else { a + dir * s };
        let phi = start + sign * t + off;
        let dphi = gamma(2) * (start.abs() + t.abs() + off.abs());
        let (v, v1, dv, dv1) = height(t);
        let j = chart
            .angle_jet((phi, dphi), (v, dv), ((dir * sign, 0.0), (dir * v1, dv1)))?
            .ok_or(FaceRefusal::NoExactImage)?;
        // the parameter's own rounding (a product and a sum) carried by the rate
        let ds = gamma(2) * (a.abs() + s) * (j.rate.x.abs() + j.rate.y.abs());
        Ok((j.point, j.point_bound + ds, j.rate, j.rate_bound))
    };
    hermite_spans(&[[0.0, len]], fourth, target, at)
}

/// An interval's middle and a bound on its distance from every number in it.
fn mid_rad(x: Ivl) -> (f64, f64) {
    let m = x.mid();
    (m, scx_num::interval::round_up((x.hi - m).max(m - x.lo)))
}

/// The certified Hermite spans of an `OnChart` pcurve run over `[a, b]` (PF1923), on
/// `s = |t - a|`: the flat image is a function of the 3-D point (a plane's `(x, y)`, a
/// cylinder's `(n phi, z)`, a cone's `rho(z) e^(-i sin phi)` in the chart's local axes, `phi`
/// the polar angle of `(x, y)`), so it is taken through the 3-D curve's jet in those axes
/// ([`OnChart::local_jet_over`]) in interval arithmetic, not through the uv.
///
/// - Each node: the angle `phi` from the pcurve's own lifted `u` (`Arcs::angle`, its
///   enclosure's width carried by the arcs' rate bound), the height and the rates from the
///   3-D jet's enclosure at the node, `phi' = (x y' - y x') / (x^2 + y^2)`
///   ([`FaceChart::angle_jet`]).
/// - The fourth derivative over each span: the 3-D jet's enclosure over the span to order
///   four; `phi'` as a Taylor series quotient (`phi^(k + 1) = k! q_k`), and
///   [`FaceChart::angle_fourth`] (Faa di Bruno). A span whose enclosure meets the axis has no
///   finite bound and is halved ([`adaptive_spans`]).
/// - The pieces: the 3-D curve's knots inside the run, where it may stop being smooth.
///
/// The chart's frame may be another than the face's: a body moved keeps the pcurve in the frame
/// it was made in (row PF7850), and only the curve's place in that frame is read. A pcurve on a
/// chart of another kind or size than the face's surface's is [`FaceRefusal::NoExactImage`].
fn on_chart_edge(
    chart: &FaceChart,
    on: &OnChart,
    [a, b]: [f64; 2],
    target: f64,
) -> Result<FlatEdge, FaceRefusal> {
    if chart.surface().chart().map(|c| c.kind()) != Some(on.chart().kind()) {
        return Err(FaceRefusal::NoExactImage);
    }
    if !(a.is_finite() && b.is_finite() && a != b && target > 0.0) {
        return Err(FaceRefusal::NotFinite);
    }
    let dir = if b > a { 1.0 } else { -1.0 };
    let len = (b - a).abs();
    let (lo, hi) = (a.min(b), a.max(b));
    // the parameter on the 3-D curve's side of `s`, and the side there
    let t_of = |s: f64| if s == len { b } else { a + dir * s };
    let side_of = |side: Approach| match (dir > 0.0, side) {
        (true, x) => x,
        (false, Approach::Above) => Approach::Below,
        (false, Approach::Below) => Approach::Above,
    };
    let mut cuts = vec![0.0];
    if let Some((knots, _)) = on.knots() {
        let mut inner: Vec<f64> = knots
            .iter()
            .filter(|&&k| k > lo && k < hi)
            .map(|&k| (k - a).abs())
            .collect();
        inner.sort_by(f64::total_cmp);
        inner.dedup();
        cuts.extend(inner);
    }
    cuts.push(len);
    let pieces: Vec<[f64; 2]> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .map(|(&p, &q)| [p, q])
        .collect();
    let arcs = chart.arcs();
    // `|d phi / du|` at most the arcs' rate bound ([`Arcs::rates_most`])
    let angle_rate = arcs.map_or(0.0, |r: Arcs| r.rates_most()[0]);
    let at = |s: f64, side: Approach| -> Result<(Point2, f64, Vec2, f64), FaceRefusal> {
        let t = t_of(s);
        let side = side_of(side);
        let j = on.local_jet_over::<Ivl, 1>(Ivl::from(t), side);
        let (x, y, z) = (j.point.x, j.point.y, j.point.z);
        let [d] = j.d;
        let Some(arcs) = arcs else {
            // a plane: the flat is the local (x, y)
            let ((px, rx), (py, ry)) = (mid_rad(x), mid_rad(y));
            let ((dx, rdx), (dy, rdy)) = (mid_rad(d.x), mid_rad(d.y));
            let pad = 1.0 + gamma(2);
            let bounds = [(rx + ry) * pad, (rdx + rdy) * pad];
            if !bounds.iter().all(|b| b.is_finite()) {
                return Err(FaceRefusal::NotFinite);
            }
            return Ok((
                Point2::new(px, py),
                bounds[0],
                Vec2::new(dir * dx, dir * dy),
                bounds[1],
            ));
        };
        let u = on.jet_over::<Ivl, 0>(Ivl::from(t), side).point.x;
        let (um, ur) = mid_rad(u);
        let phi = arcs.angle(um);
        let dphi = (angle_rounding(phi) + angle_rate * ur) * (1.0 + gamma(2));
        let phi1 = (x * d.y - y * d.x) / (x.sqr() + y.sqr());
        let ((p1, dp1), (v, dv), (v1, dv1)) = (mid_rad(phi1), mid_rad(z), mid_rad(d.z));
        let jet = chart
            .angle_jet((phi, dphi), (v, dv), ((dir * p1, dp1), (dir * v1, dv1)))?
            .ok_or(FaceRefusal::NoExactImage)?;
        Ok((jet.point, jet.point_bound, jet.rate, jet.rate_bound))
    };
    let fourth = |s0: f64, s1: f64| -> f64 {
        let (t0, t1) = (t_of(s0), t_of(s1));
        let box_t = Ivl::new(t0.min(t1), t0.max(t1));
        let j = on.local_jet_over::<Ivl, 4>(box_t, Approach::Above);
        let bound = if arcs.is_none() {
            let [.., d4] = j.d;
            (d4.x.mag() + d4.y.mag()) * (1.0 + gamma(2))
        } else {
            let phi_most = angle_derivatives(&j);
            let v_most = j.d.map(|d| d.z.mag());
            // a cone's flat radius is affine in the height: its larger end's
            let rho = |v: f64| chart.flat_radius(v).map(|r| r.unwrap_or(0.0));
            let (zl, zh) = (j.point.z.lo, j.point.z.hi);
            let rho_most = match (rho(zl), rho(zh)) {
                (Ok(p), Ok(q)) => p.max(q) * (1.0 + gamma(8)),
                _ => f64::INFINITY,
            };
            chart
                .angle_fourth(phi_most, v_most, rho_most)
                .unwrap_or(f64::INFINITY)
        };
        if bound.is_nan() { f64::INFINITY } else { bound }
    };
    adaptive_spans(&pieces, &fourth, target, at)
}

/// Bounds on the sizes of the polar angle's derivatives one to four along a curve whose
/// local jet (to order four) is `j`, in interval arithmetic: `phi' = n / d` with
/// `n = x y' - y x'` and `d = x^2 + y^2`, the quotient's Taylor series
/// `q_k = (n_k - sum_{j = 1..k} d_j q_(k - j)) / d_0` from the series of `x` and `y`
/// (`x_k = x^(k) / k!`), and `phi^(k + 1) = k! q_k`. Infinite where `d` may be 0.
fn angle_derivatives(j: &scx_num::jet::CurveJet<4, Ivl>) -> [f64; 4] {
    const FACT: [f64; 5] = [1.0, 1.0, 2.0, 6.0, 24.0];
    let zero = Ivl::from(0.0);
    let at = |s: &[Ivl], i: usize| s.get(i).copied().unwrap_or(zero);
    let series = |pick: fn(scx_num::vector3d::Vec3<Ivl>) -> Ivl, p: Ivl| -> [Ivl; 5] {
        core::array::from_fn(|k| match k.checked_sub(1).and_then(|i| j.d.get(i)) {
            None => p,
            Some(d) => pick(*d) / Ivl::from(FACT.get(k).copied().unwrap_or(1.0)),
        })
    };
    let xs = series(|v| v.x, j.point.x);
    let ys = series(|v| v.y, j.point.y);
    // the series of x' and y'
    let xp: [Ivl; 4] = core::array::from_fn(|k| at(&xs, k + 1) * Ivl::from((k + 1) as f64));
    let yp: [Ivl; 4] = core::array::from_fn(|k| at(&ys, k + 1) * Ivl::from((k + 1) as f64));
    let n: [Ivl; 4] = core::array::from_fn(|k| {
        (0..=k).fold(zero, |acc, i| {
            acc + at(&xs, i) * at(&yp, k - i) - at(&ys, i) * at(&xp, k - i)
        })
    });
    let d: [Ivl; 4] = core::array::from_fn(|k| {
        if k == 0 {
            at(&xs, 0).sqr() + at(&ys, 0).sqr()
        } else {
            (0..=k).fold(zero, |acc, i| {
                acc + at(&xs, i) * at(&xs, k - i) + at(&ys, i) * at(&ys, k - i)
            })
        }
    });
    let mut q = [zero; 4];
    for k in 0..4 {
        let acc = (1..=k).fold(at(&n, k), |acc, i| acc - at(&d, i) * at(&q, k - i));
        if let Some(slot) = q.get_mut(k) {
            *slot = acc / at(&d, 0);
        }
    }
    let pad = 1.0 + gamma(2);
    core::array::from_fn(|k| at(&q, k).mag() * FACT.get(k).copied().unwrap_or(1.0) * pad)
}

/// The flat image of one NURBS pcurve ([`develop_face`]).
fn nurbs_edge(chart: &FaceChart, c: &NurbsCurve<2>, target: f64) -> Result<FlatEdge, FaceRefusal> {
    if let Some([a, b]) = straight(c)
        && let Some(edge) = iso_segment(chart, a, b)?
    {
        return Ok(edge);
    }
    if chart.kind() != Kind::Plane
        && let Some(ends) = straight(c)
    {
        return straight_spans(chart, c, ends, target);
    }
    if chart.kind() == Kind::Plane {
        curve_ends(c).ok_or(FaceRefusal::NoExactImage)?;
        return Ok(FlatEdge::Curve {
            curve: c.clone(),
            ends: [0.0, 0.0],
            points: 0.0,
        });
    }
    spans(chart, c, target)
}

/// The two ends of a straight parameter segment, a degree-1 curve with two control points;
/// `None` for any other pcurve.
fn straight(c: &NurbsCurve<2>) -> Option<[Point2; 2]> {
    match c.points() {
        [[x0, y0], [x1, y1]] if c.knot_vector().degree() == 1 && c.weights().is_none() => {
            Some([Point2::new(*x0, *y0), Point2::new(*x1, *y1)])
        }
        _ => None,
    }
}

/// The exact image of the parameter segment `a`-`b` where the chart keeps it one: any line
/// on a plane, an iso line on a cylinder, a ruling (one `u`) or a parallel (one `v`) on a
/// cone; `None` otherwise. A parallel's arc runs short of a full turn (a full one is spans).
fn iso_segment(chart: &FaceChart, a: Point2, b: Point2) -> Result<Option<FlatEdge>, FaceRefusal> {
    let kind = chart.kind();
    let line = |chart: &FaceChart| -> Result<FlatEdge, ChartRefusal> {
        Ok(FlatEdge::Line {
            start: chart.point(a)?,
            end: chart.point(b)?,
            ends: [chart.point_bound(a)?, chart.point_bound(b)?],
        })
    };
    let edge = match kind {
        Kind::Plane => Some(line(chart)?),
        Kind::Cylinder if a.x == b.x || a.y == b.y => Some(line(chart)?),
        Kind::Cone if a.x == b.x => Some(line(chart)?),
        Kind::Cone if a.y == b.y => {
            let arcs = scx_surface::Cone::arcs();
            let sweep = arcs.angle(b.x) - arcs.angle(a.x);
            let (start, end) = (chart.point(a)?, chart.point(b)?);
            // A sweep within its rounding of a full turn or past it has no arc of two ends.
            if sweep.abs() >= TAU * (1.0 - gamma(8)) || start == end {
                None
            } else {
                // The flat angle is -sin(half-angle) times the arcs angle, so the arc turns
                // counter-clockwise where that product grows.
                let turning = -chart_sin(chart) * sweep;
                Some(FlatEdge::Arc {
                    centre: Point2::new(0.0, 0.0),
                    start,
                    end,
                    sense: if turning > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    ends: [chart.point_bound(a)?, chart.point_bound(b)?],
                })
            }
        }
        Kind::Cylinder | Kind::Cone => None,
    };
    Ok(edge)
}

/// `sin` of a cone chart's half-angle; 0 off a cone.
fn chart_sin(chart: &FaceChart) -> f64 {
    match chart.surface() {
        scx_surface::Surface::Cone(c) => scx_num::fmath::sin(c.half_angle()),
        _ => 0.0,
    }
}

/// The most spans one straight pcurve is cut into before its development is refused.
const MAX_STRAIGHT_SPANS: usize = 1 << 14;

/// A straight pcurve on a cylinder or a cone developed as cubic Hermite spans in closed form
/// (PF1873; the pin's `spiral::develop_cone_edge`, there on a cone whose `u` is its angle).
/// The image's fourth derivative is bounded over the whole segment
/// ([`FaceChart::straight_bounds`]), so the span length that meets `target` is read off the
/// Hermite remainder `h^4 / 384 max|F^(4)|` (Birkhoff and Priver 1967); the segment is cut at
/// the arcs' breaks (where the angle is `C1` only) and evenly between them. Each span's
/// bound is the remainder, its ends' rounding (the larger point bound, the rates' bounds
/// times `4 h / 27`, the parameter's rounding through the chart's Lipschitz constants) and
/// the cubic's own evaluation; a span past `target` halves the step, up to
/// `MAX_STRAIGHT_SPANS`.
fn straight_spans(
    chart: &FaceChart,
    c: &NurbsCurve<2>,
    [a, b]: [Point2; 2],
    target: f64,
) -> Result<FlatEdge, FaceRefusal> {
    let domain = c.domain();
    let (t0, t1) = (domain.min(), domain.max());
    let len = t1 - t0;
    if !(len.is_finite() && len > 0.0 && target > 0.0) {
        return Err(FaceRefusal::NotFinite);
    }
    let duv = [(b.x - a.x) / len, (b.y - a.y) / len];
    let [fourth, lu, lv] = chart
        .straight_bounds(a, b, duv)
        .ok_or(FaceRefusal::NoExactImage)?;
    let uv = |t: f64| {
        let s = ((t - t0) / len).clamp(0.0, 1.0);
        Point2::new(a.x + (b.x - a.x) * s, a.y + (b.y - a.y) * s)
    };
    // The parameter point's rounding (a division, a difference, a product and a sum each
    // way), carried by the chart's Lipschitz constants.
    let uv_rounding = gamma(5) * (lu * (a.x.abs() + b.x.abs()) + lv * (a.y.abs() + b.y.abs()));
    // The cuts: the arcs' breaks in u, mapped to t, between the ends.
    let mut cuts = vec![t0];
    if a.x != b.x {
        let (lo, hi) = (a.x.min(b.x), a.x.max(b.x));
        let breaks = chart
            .arcs()
            .and_then(|arcs| arcs.breaks(lo, hi))
            .ok_or(FaceRefusal::NotFinite)?;
        let mut ts: Vec<f64> = breaks
            .iter()
            .map(|&u| t0 + (u - a.x) / (b.x - a.x) * len)
            .filter(|&t| t > t0 && t < t1)
            .collect();
        ts.sort_by(f64::total_cmp);
        cuts.extend(ts);
    }
    cuts.push(t1);
    let pieces: Vec<[f64; 2]> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .map(|(&p, &q)| [p, q])
        .collect();
    let at = |t: f64, _: Approach| -> Result<(Point2, f64, Vec2, f64), FaceRefusal> {
        let q = uv(t);
        let p = chart.point(q)?;
        let pb = chart.point_bound(q)? + uv_rounding;
        let (d, db) = chart.rate(q, duv)?.ok_or(FaceRefusal::NoExactImage)?;
        Ok((p, pb, d, db))
    };
    hermite_spans(&pieces, fourth, target, at)
}

/// Cubic Hermite spans of a flat image over `pieces` (each a parameter range the image is
/// smooth over), from its point and rate at each node (`at`: point, its rounding bound,
/// rate, its rounding bound; from `Above` at a piece's start and `Below` at its end) and
/// `fourth`, a bound on its fourth derivative over every piece: the step that
/// meets half the `target` is read off the Hermite remainder `h^4 / 384 max|F^(4)|`
/// (Birkhoff and Priver 1967), each span's bound the remainder, its ends' rounding (the
/// larger point bound, the rates' bounds times `4 h / 27`) and the cubic's own evaluation;
/// a level past `target` halves the step, up to `MAX_STRAIGHT_SPANS` per piece
/// ([`straight_spans`], [`angle_edge`]). Not a retry: the step is refined by the stated
/// bound until it is met.
fn hermite_spans(
    pieces: &[[f64; 2]],
    fourth: f64,
    target: f64,
    at: impl Fn(f64, Approach) -> Result<(Point2, f64, Vec2, f64), FaceRefusal>,
) -> Result<FlatEdge, FaceRefusal> {
    // The first step count from the remainder with half the target.
    let steps_for = |h: f64| -> f64 {
        if fourth > 0.0 {
            (h * scx_num::fmath::powf(fourth / (384.0 * 0.5 * target), 0.25))
                .ceil()
                .max(1.0)
        } else {
            1.0
        }
    };
    let mut scale = 1usize;
    loop {
        let mut spans = Vec::new();
        let mut worst = 0.0_f64;
        for &[p0, p1] in pieces {
            let n = steps_for(p1 - p0) * scale as f64;
            if n.is_nan() || n > MAX_STRAIGHT_SPANS as f64 {
                return Err(FaceRefusal::Edge(EdgeRefusal::NotCertified {
                    t: [p0, p1],
                    bound: worst,
                    target,
                }));
            }
            let n = n as usize;
            let node = |i: usize| {
                if i == n {
                    p1
                } else {
                    p0 + (p1 - p0) * (i as f64 / n as f64)
                }
            };
            let mut prev = at(node(0), Approach::Above)?;
            for i in 1..=n {
                let (ta, tb) = (node(i - 1), node(i));
                let next = at(
                    tb,
                    if i == n {
                        Approach::Below
                    } else {
                        Approach::Above
                    },
                )?;
                let h = tb - ta;
                let bound = span_bound(h, fourth, prev, next);
                let ((pa, _, da, _), (pb, _, db, _)) = (prev, next);
                worst = worst.max(bound);
                spans.push(FlatSpan {
                    t: [ta, tb],
                    p: [pa, pb],
                    d: [da, db],
                    bound,
                });
                prev = next;
            }
        }
        if worst <= target {
            return Ok(FlatEdge::Spans {
                spans,
                bound: worst,
            });
        }
        scale *= 2;
    }
}

/// A cubic Hermite span's bound ([`hermite_spans`]): the remainder `h^4 / 384 fourth`, its
/// ends' rounding (the larger point bound, the rates' bounds times `4 h / 27`) and the
/// cubic's own evaluation.
fn span_bound(
    h: f64,
    fourth: f64,
    (pa, pba, da, dba): (Point2, f64, Vec2, f64),
    (pb, pbb, db, dbb): (Point2, f64, Vec2, f64),
) -> f64 {
    let remainder = h * h * h * h / 384.0 * fourth;
    let size = l1(pa) + l1(pb) + h * (l1(da.to_point()) + l1(db.to_point()));
    (remainder + pba.max(pbb) + 4.0 / 27.0 * h * (dba + dbb) + gamma(16) * size) * (1.0 + gamma(4))
}

/// Cubic Hermite spans of a flat image over `pieces`, as [`hermite_spans`], with a bound on
/// the fourth derivative over each span (`fourth(ta, tb)`, an enclosure that tightens as the
/// span shrinks): each piece starts as one span and a span past `target` is halved, its
/// halves bounded on their own, up to `MAX_STRAIGHT_SPANS` per piece ([`on_chart_edge`]).
/// Not a retry: adaptive subdivision by the stated bound until it is met.
fn adaptive_spans(
    pieces: &[[f64; 2]],
    fourth: &dyn Fn(f64, f64) -> f64,
    target: f64,
    at: impl Fn(f64, Approach) -> Result<(Point2, f64, Vec2, f64), FaceRefusal>,
) -> Result<FlatEdge, FaceRefusal> {
    let mut spans = Vec::new();
    let mut worst = 0.0_f64;
    for &[p0, p1] in pieces {
        let mut count = 1usize;
        // the spans still to bound, the leftmost last
        let mut todo = vec![(p0, at(p0, Approach::Above)?, p1, at(p1, Approach::Below)?)];
        while let Some((ta, a, tb, b)) = todo.pop() {
            let h = tb - ta;
            let bound = span_bound(h, fourth(ta, tb), a, b);
            if bound <= target {
                worst = worst.max(bound);
                spans.push(FlatSpan {
                    t: [ta, tb],
                    p: [a.0, b.0],
                    d: [a.2, b.2],
                    bound,
                });
                continue;
            }
            let mid = ta + 0.5 * h;
            if count >= MAX_STRAIGHT_SPANS || !(mid > ta && mid < tb) {
                return Err(FaceRefusal::Edge(EdgeRefusal::NotCertified {
                    t: [p0, p1],
                    bound,
                    target,
                }));
            }
            count += 1;
            let m = at(mid, Approach::Above)?;
            todo.push((mid, m, tb, b));
            todo.push((ta, a, mid, m));
        }
    }
    Ok(FlatEdge::Spans {
        spans,
        bound: worst,
    })
}

/// A pcurve on a cylinder or a cone developed as certified Hermite spans within `target`.
fn spans(chart: &FaceChart, c: &NurbsCurve<2>, target: f64) -> Result<FlatEdge, FaceRefusal> {
    let [start, _] = curve_ends(c).ok_or(FaceRefusal::NoExactImage)?;
    let domain = c.domain();
    let range = [domain.min(), domain.max()];
    // The pcurve lies in its controls' box (positive weights); the box is widened a little
    // so the pcurve's ends lie inside the image's domain, not on its edges (a box flat in
    // one direction has no image), which only adds surface the pcurve does not reach.
    let hull = Extent2d::hull(c.points().iter().map(|&[x, y]| Point2::new(x, y)))
        .ok_or(FaceRefusal::NotFinite)?;
    let pad = |lo: f64, hi: f64| {
        let d = 1e-6 * (1.0 + lo.abs().max(hi.abs()) + (hi - lo));
        [lo - d, hi + d]
    };
    let [v0, v1] = pad(hull.y_min(), hull.y_max());
    // A pcurve of a whole turn has no room for the widening in u: its image is over the box.
    let image = |[u0, u1]: [f64; 2]| {
        let over = Extent2d::from_bounds(u0, v0, u1, v1)?;
        chart.surface().to_nurbs(&over).ok().map(|s| (s, [u0, u1]))
    };
    let (surface, [u0, u1]) = image(pad(hull.x_min(), hull.x_max()))
        .or_else(|| image([hull.x_min(), hull.x_max()]))
        .ok_or(FaceRefusal::NoNurbsImage)?;
    let flat = certify_flat(&surface, [[u0, u1], [v0, v1]]).map_err(FaceRefusal::NotFlat)?;
    let on = read_edge(&flat, chart.depth(), c, range).map_err(FaceRefusal::Edge)?;
    let [first, _] = on.frames().map_err(FaceRefusal::Edge)?;
    let (ruling, flat_ruling) = chart.ruling(start).ok_or(FaceRefusal::NoExactImage)?;
    let p = chart.point(start).map_err(FaceRefusal::Chart)?;
    let r = chart.point_bound(start).map_err(FaceRefusal::Chart)?;
    let widen = |x: f64| Ivl::from(x) + Ivl::new(-r, r);
    let pose = Pose {
        point: [widen(p.x), widen(p.y)],
        direction: flat_ruling,
    }
    .turned(turn(ruling, first.tangent, first.normal));
    let developed = on.develop(&pose, target).map_err(FaceRefusal::Edge)?;
    Ok(FlatEdge::Spans {
        spans: developed.spans,
        bound: developed.bound,
    })
}

/// A point of an image and the proved bound of its own rounding.
type Sample = (Point2, f64);

fn apart(gap: f64, allowed: f64) -> FaceRefusal {
    FaceRefusal::ImagesApart { gap, allowed }
}

/// The edge run the other way, bit for bit (negation is exact, so no rounding is added).
fn reversed_edge(e: &FlatEdge) -> FlatEdge {
    match e {
        FlatEdge::Line {
            start,
            end,
            ends: [a, b],
        } => FlatEdge::Line {
            start: *end,
            end: *start,
            ends: [*b, *a],
        },
        FlatEdge::Arc {
            centre,
            start,
            end,
            sense,
            ends: [a, b],
        } => FlatEdge::Arc {
            centre: *centre,
            start: *end,
            end: *start,
            sense: sense.reversed(),
            ends: [*b, *a],
        },
        FlatEdge::Curve {
            curve,
            ends: [a, b],
            points,
        } => FlatEdge::Curve {
            curve: along(curve, false),
            ends: [*b, *a],
            points: *points,
        },
        FlatEdge::Spans { spans, bound } => FlatEdge::Spans {
            spans: spans
                .iter()
                .rev()
                .map(|sp| FlatSpan {
                    t: [-sp.t[1], -sp.t[0]],
                    p: [sp.p[1], sp.p[0]],
                    d: [-sp.d[1], -sp.d[0]],
                    bound: sp.bound,
                })
                .collect(),
            bound: *bound,
        },
    }
}

/// The two ends of an image with their bounds.
fn end_samples(e: &FlatEdge) -> Result<Vec<Sample>, FaceRefusal> {
    let ([a, b], [ea, eb]) = e.ends()?;
    Ok(vec![(a, ea), (b, eb)])
}

/// The most a placement uncertainty moves any point of the disc about `centre` of `radius`.
fn over_disc(u: &Uncertainty, centre: Point2, radius: f64) -> f64 {
    // The lever's product with the radius and the sum.
    u.at(centre) + u.lever * radius * (1.0 + gamma(2))
}

/// An arc's radius (its start's distance from its centre), its start angle and its signed
/// sweep (in `(0, 2 pi]`, negative for a clockwise arc; an arc whose ends coincide is a
/// whole turn), and its data bound: the larger end bound, which also bounds the centre's.
struct ArcData {
    centre: Point2,
    radius: f64,
    start: f64,
    sweep: f64,
    bound: f64,
    /// The l1 sizes of the three points, for the rounding of the angles.
    size: f64,
}

fn arc_data(e: &FlatEdge) -> Option<ArcData> {
    let FlatEdge::Arc {
        centre,
        start,
        end,
        sense,
        ends,
    } = e
    else {
        return None;
    };
    let (a, b) = (*start - *centre, *end - *centre);
    let start_angle = scx_num::fmath::atan2(a.y, a.x);
    let end_angle = scx_num::fmath::atan2(b.y, b.x);
    let tau = TAU;
    let ccw = (end_angle - start_angle).rem_euclid(tau);
    let ccw = if ccw == 0.0 { tau } else { ccw };
    let sweep = match sense {
        Sense::Forward => ccw,
        Sense::Reversed => ccw - tau,
    };
    Some(ArcData {
        centre: *centre,
        radius: a.length(),
        start: start_angle,
        sweep: if sweep == 0.0 { -tau } else { sweep },
        bound: ends[0].max(ends[1]),
        size: l1(*centre) + l1(*start) + l1(*end),
    })
}

/// How far an arc's points may move with its data: the centre within `bound`, the radius
/// (the start's distance) within `2 bound`, and the start and end angles times the radius
/// within `(pi / 2) 2 bound` (a chord of `2 bound` at most, `|e(a) - e(b)| >= (2 / pi) |a - b|`
/// for `|a - b| <= pi`): `(3 + pi) bound`.
fn arc_data_bound(d: &ArcData) -> f64 {
    (3.0 + core::f64::consts::PI) * d.bound
}

/// Two arcs one curve: at one parameter `s` in [0, 1] their points are
/// `ca + ra e(θa(s))` and `cb + rb e(θb(s))`, at most `|Δc| + |Δr| + rb |Δθ(s)|` apart
/// (`|e(α) − e(β)| ≤ |α − β|`), with `Δθ` linear in `s`, so largest at an end. The start
/// angles are compared modulo a turn. scx's arc is its centre, ends and sense, so its radius,
/// start angle and signed sweep are read from them ([`arc_data`]), and its data error is
/// [`arc_data_bound`] where the pin's (radius and angles stored) is its larger end bound.
fn arcs_agree(
    a: &FlatEdge,
    ua: &Uncertainty,
    b: &FlatEdge,
    ub: &Uncertainty,
) -> Result<(), FaceRefusal> {
    let (Some(da), Some(db)) = (arc_data(a), arc_data(b)) else {
        return Err(FaceRefusal::NoExactImage);
    };
    let turn = TAU;
    let k = ((da.start - db.start) / turn).round();
    let d0 = da.start - db.start - k * turn;
    let d1 = d0 + (da.sweep - db.sweep);
    let gap = (da.centre - db.centre).length()
        + (da.radius - db.radius).abs()
        + db.radius * d0.abs().max(d1.abs());
    // The centres' difference and length (three), the radii's (two differences, a length and
    // a difference), the correctly rounded atan2 of rounded differences (relative to each
    // radius, its points' sizes), and the angles' sums, the turn's division, product and
    // difference, the sum and the product.
    let atan = |d: &ArcData| gamma(3) * d.size / d.radius;
    let rounding = gamma(3) * (l1(da.centre) + l1(db.centre))
        + gamma(4) * (da.radius + db.radius)
        + db.radius * (atan(&da) + atan(&db))
        + gamma(8)
            * db.radius
            * (da.start.abs()
                + db.start.abs()
                + da.sweep.abs()
                + db.sweep.abs()
                + (k * turn).abs())
        + gamma(3) * gap;
    let allowed = arc_data_bound(&da)
        + arc_data_bound(&db)
        + over_disc(ua, da.centre, da.radius)
        + over_disc(ub, db.centre, db.radius)
        + rounding;
    if gap <= allowed {
        Ok(())
    } else {
        Err(apart(gap, allowed))
    }
}

/// An arc and a line one curve: the ends matched, and the arc within its sagitta
/// `2 r sin²(sweep/4)` of its chord (a minor arc; a major one lies within `2r`), which the
/// arc's data error (the chord's ends and its points each move, [`arc_data_bound`] twice) must
/// cover, since the true curve is the line.
fn arc_against_line(
    arc: &FlatEdge,
    ua: &Uncertainty,
    line: &FlatEdge,
    ul: &Uncertainty,
) -> Result<(), FaceRefusal> {
    let d = arc_data(arc).ok_or(FaceRefusal::NoExactImage)?;
    let sagitta = if d.sweep.abs() <= core::f64::consts::PI {
        let s = scx_num::fmath::sin(d.sweep / 4.0);
        2.0 * d.radius * s * s
    } else {
        2.0 * d.radius
    };
    compare(&end_samples(arc)?, ua, &end_samples(line)?, ul)?;
    // The quarter, the sine, its square, the two products, and the sweep's own rounding
    // (atan2 of rounded differences) carried by the radius.
    let allowed =
        2.0 * arc_data_bound(&d) + gamma(6) * sagitta + gamma(3) * d.size * (1.0 + gamma(1));
    if sagitta <= allowed {
        Ok(())
    } else {
        Err(apart(sagitta, allowed))
    }
}

/// The control points of a curve or the Bézier points of spans, each with its bound.
fn control_samples(e: &FlatEdge) -> Result<Vec<Sample>, FaceRefusal> {
    match e {
        FlatEdge::Curve {
            curve,
            points: bound,
            ..
        } => {
            let rational = curve.weights().is_some();
            Ok(curve
                .points()
                .iter()
                .map(|&[x, y]| {
                    let p = Point2::new(x, y);
                    // A rational curve's point is its weighted point divided by its weight.
                    let own = if rational { gamma(1) * l1(p) } else { 0.0 };
                    (p, *bound + own)
                })
                .collect())
        }
        FlatEdge::Spans { spans, .. } => {
            let mut out = Vec::with_capacity(4 * spans.len());
            for sp in spans {
                let Segment::Cubic { start, c1, c2, end } = sp.bezier() else {
                    return Err(FaceRefusal::NoExactImage);
                };
                let h = (sp.t[1] - sp.t[0]).abs();
                // The difference, the division by 3, the product and the sum.
                let hull = |p: Point2, d: Vec2| gamma(4) * (l1(p) + (d.x.abs() + d.y.abs()) * h);
                out.push((start, sp.bound));
                out.push((c1, sp.bound + hull(start, sp.d[0])));
                out.push((c2, sp.bound + hull(end, sp.d[1])));
                out.push((end, sp.bound));
            }
            Ok(out)
        }
        FlatEdge::Line { .. } | FlatEdge::Arc { .. } => Err(FaceRefusal::NoExactImage),
    }
}

/// The samples of `a` against those of `b`, pairwise: each within both bounds, both placement
/// uncertainties and the difference's rounding.
fn compare(
    a: &[Sample],
    ua: &Uncertainty,
    b: &[Sample],
    ub: &Uncertainty,
) -> Result<(), FaceRefusal> {
    if a.len() != b.len() {
        return Err(FaceRefusal::NoExactImage);
    }
    for (&(p, ep), &(q, eq)) in a.iter().zip(b) {
        let gap = (p - q).length();
        let allowed = ep + eq + ua.at(p) + ub.at(q) + gamma(3) * (l1(p) + l1(q));
        if gap.is_nan() || allowed.is_nan() || gap > allowed {
            return Err(apart(gap, allowed));
        }
    }
    Ok(())
}

/// The distance of `q` from the segment `[a, b]`, and the segment's point nearest it.
fn dist_to_segment(q: Point2, a: Point2, b: Point2) -> (f64, Point2) {
    let d = b - a;
    let l2 = d.dot(d);
    if l2.is_nan() || l2 <= 0.0 {
        return ((q - a).length(), a);
    }
    let s = ((q - a).dot(d) / l2).clamp(0.0, 1.0);
    let foot = a + d * s;
    ((q - foot).length(), foot)
}

/// Two curves lie on one knot vector (to the bit), with as many controls and, rational, equal
/// positive weights.
fn same_knots(a: &NurbsCurve<2>, b: &NurbsCurve<2>) -> Result<(), FaceRefusal> {
    let bits = |k: &[f64]| k.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let weights = match (a.weights(), b.weights()) {
        (None, None) => true,
        (Some(wa), Some(wb)) => {
            wa.len() == wb.len()
                && wa
                    .iter()
                    .zip(wb)
                    .all(|(x, y)| x.to_bits() == y.to_bits() && *x > 0.0)
        }
        _ => false,
    };
    let same = a.knot_vector().degree() == b.knot_vector().degree()
        && bits(a.knots()) == bits(b.knots())
        && a.points().len() == b.points().len()
        && weights;
    if same {
        Ok(())
    } else {
        Err(FaceRefusal::NoExactImage)
    }
}

/// A curve's or spans' control points against a line: every one within the allowance of the
/// segment, and the ends matched.
fn against_line(
    c: &FlatEdge,
    uc: &Uncertainty,
    line: &FlatEdge,
    ul: &Uncertainty,
) -> Result<(), FaceRefusal> {
    compare(&end_samples(c)?, uc, &end_samples(line)?, ul)?;
    let ([a, b], [ea, eb]) = line.ends()?;
    let line_bound = ea.max(eb);
    for (q, own) in control_samples(c)? {
        let (gap, foot) = dist_to_segment(q, a, b);
        // The projection's five roundings, the foot's two and the distance's two.
        let allowed =
            own + line_bound + uc.at(q) + ul.at(foot) + gamma(9) * (l1(q) + 2.0 * (l1(a) + l1(b)));
        if gap.is_nan() || allowed.is_nan() || gap > allowed {
            return Err(apart(gap, allowed));
        }
    }
    Ok(())
}

/// Proves two images of one edge one curve where they lie: `b` runs along `a`, or against it
/// when `reversed`; `ua` and `ub` are the placement uncertainties of the faces they belong to.
/// By the kinds of the two images:
/// - line against line: the two ends (the difference of two segments is largest at an end);
/// - arc against arc: their data, centre, radius and angles (see `arcs_agree`);
/// - arc against line: the ends, and the arc's sagitta within the arc's own data error;
/// - curve against curve on one knot vector (equal positive weights if rational): the control
///   points pairwise, whose largest distance bounds the curves';
/// - spans against spans on the same parameter ranges: their Bézier points pairwise;
/// - curve or spans against a line: every control point within the allowance of the
///   segment (the curve lies in the hull of its control points), and the ends matched.
///
/// Two developable faces lie edge to edge along a shared edge only where its geodesic
/// curvature agrees on both (D. Fuchs and S. Tabachnikov, *More on paperfolding*, Amer. Math.
/// Monthly 106 (1999)); images that differ there are the faces' disagreeing.
///
/// # Errors
/// [`FaceRefusal::NoExactImage`] for any other pair, curves on different knots or weights, or
/// an unclamped curve; [`FaceRefusal::ImagesApart`] at the first compared point past what the
/// bounds, the uncertainties and the rounding allow.
pub fn same_image(
    a: &FlatEdge,
    ua: &Uncertainty,
    b: &FlatEdge,
    ub: &Uncertainty,
    reversed: bool,
) -> Result<(), FaceRefusal> {
    let b = if reversed {
        reversed_edge(b)
    } else {
        b.clone()
    };
    match (a, &b) {
        (FlatEdge::Line { .. }, FlatEdge::Line { .. }) => {
            compare(&end_samples(a)?, ua, &end_samples(&b)?, ub)
        }
        (FlatEdge::Arc { .. }, FlatEdge::Arc { .. }) => arcs_agree(a, ua, &b, ub),
        (FlatEdge::Arc { .. }, line @ FlatEdge::Line { .. }) => arc_against_line(a, ua, line, ub),
        (line @ FlatEdge::Line { .. }, FlatEdge::Arc { .. }) => arc_against_line(&b, ub, line, ua),
        (FlatEdge::Curve { curve: ca, .. }, FlatEdge::Curve { curve: cb, .. }) => {
            same_knots(ca, cb)?;
            compare(&end_samples(a)?, ua, &end_samples(&b)?, ub)?;
            compare(&control_samples(a)?, ua, &control_samples(&b)?, ub)
        }
        (FlatEdge::Spans { spans: sa, .. }, FlatEdge::Spans { spans: sb, .. }) => {
            let same = sa.len() == sb.len()
                && sa.iter().zip(sb).all(|(x, y)| {
                    x.t[0].to_bits() == y.t[0].to_bits() && x.t[1].to_bits() == y.t[1].to_bits()
                });
            if !same {
                return Err(FaceRefusal::NoExactImage);
            }
            compare(&control_samples(a)?, ua, &control_samples(&b)?, ub)
        }
        (FlatEdge::Curve { .. } | FlatEdge::Spans { .. }, line @ FlatEdge::Line { .. }) => {
            against_line(a, ua, line, ub)
        }
        (line @ FlatEdge::Line { .. }, FlatEdge::Curve { .. } | FlatEdge::Spans { .. }) => {
            against_line(&b, ub, line, ua)
        }
        _ => Err(FaceRefusal::NoExactImage),
    }
}

/// The loop closes in the flat: each edge's end is the next edge's start (the last edge's to
/// the first's) within the two ends' bounds.
fn closed(index: usize, lp: &[FlatEdge]) -> Result<(), FaceRefusal> {
    let ends = lp
        .iter()
        .map(FlatEdge::ends)
        .collect::<Result<Vec<_>, _>>()?;
    for (([_, end], [_, eb]), ([start, _], [sb, _])) in ends.iter().zip(ends.iter().cycle().skip(1))
    {
        let gap = (*end - *start).length();
        if gap.is_nan() || gap > eb + sb {
            return Err(FaceRefusal::LoopOpen { index, gap });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_PI_2, PI};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::{Approach, KnotVector};
    use scx_surface::{Cone, Cylinder, Plane, Surface};

    fn cyl(radius: f64, sense: Sense) -> Surface {
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(radius), sense).unwrap())
    }

    fn cone(radius: f64, half_angle: f64) -> Surface {
        Surface::Cone(
            Cone::new(
                Frame::WORLD,
                Length::from_mm(radius),
                half_angle,
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// [`develop_face`] of NURBS pcurves.
    fn dev(
        chart: &FaceChart,
        loops: &[Vec<NurbsCurve<2>>],
        target: f64,
    ) -> Result<FlatFace, FaceRefusal> {
        let loops: Vec<Vec<UvPiece>> = loops
            .iter()
            .map(|l| l.iter().cloned().map(UvPiece::from).collect())
            .collect();
        develop_face(chart, &loops, target)
    }

    fn seg(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
        line_curve(a, b)
    }

    /// The loop of a parameter rectangle, counter-clockwise.
    fn rect(u0: f64, u1: f64, v0: f64, v1: f64) -> Vec<NurbsCurve<2>> {
        vec![
            seg([u0, v0], [u1, v0]),
            seg([u1, v0], [u1, v1]),
            seg([u1, v1], [u0, v1]),
            seg([u0, v1], [u0, v0]),
        ]
    }

    fn near(p: Point2, q: [f64; 2], within: f64) -> bool {
        (p - Point2::new(q[0], q[1])).length() <= within
    }

    fn gap_of(r: Result<(), FaceRefusal>) -> f64 {
        match r {
            Err(FaceRefusal::ImagesApart { gap, .. }) => gap,
            other => panic!("{other:?}"),
        }
    }

    fn arc_edge(
        centre: [f64; 2],
        start: [f64; 2],
        end: [f64; 2],
        sense: Sense,
        e: f64,
    ) -> FlatEdge {
        FlatEdge::Arc {
            centre: Point2::new(centre[0], centre[1]),
            start: Point2::new(start[0], start[1]),
            end: Point2::new(end[0], end[1]),
            sense,
            ends: [e, e],
        }
    }

    fn line_edge(a: [f64; 2], b: [f64; 2], e: f64) -> FlatEdge {
        FlatEdge::Line {
            start: Point2::new(a[0], a[1]),
            end: Point2::new(b[0], b[1]),
            ends: [e, e],
        }
    }

    // The pin's images_with_one_chord_are_one_curve_only_as_one_arc: on the chord (0,0)-(2,0)
    // the half circle above is 1 from the line and 2 pi from the half circle below (in angle
    // times radius); run back it is itself.
    #[test]
    fn images_with_one_chord_are_one_curve_only_as_one_arc() {
        let n = &Uncertainty::NONE;
        let line = line_edge([0.0, 0.0], [2.0, 0.0], 1e-15);
        let over = arc_edge([1.0, 0.0], [0.0, 0.0], [2.0, 0.0], Sense::Reversed, 1e-15);
        let under = arc_edge([1.0, 0.0], [0.0, 0.0], [2.0, 0.0], Sense::Forward, 1e-15);
        let back = arc_edge([1.0, 0.0], [2.0, 0.0], [0.0, 0.0], Sense::Forward, 1e-15);
        assert!((gap_of(same_image(&line, n, &over, n, false)) - 1.0).abs() <= 1e-12);
        assert!((gap_of(same_image(&over, n, &under, n, false)) - 2.0 * PI).abs() <= 1e-12);
        same_image(&over, n, &back, n, true).unwrap();
        same_image(&line, n, &line, n, false).unwrap();
        let shifted = line_edge([0.0, 0.0], [2.0, 1e-3], 1e-15);
        assert!(gap_of(same_image(&line, n, &shifted, n, false)) >= 1e-3);
        let curve = FlatEdge::Curve {
            curve: line_curve([0.0, 0.0], [2.0, 0.0]),
            ends: [0.0, 0.0],
            points: 0.0,
        };
        same_image(&line, n, &curve, n, false).unwrap();
        same_image(&curve, n, &line, n, false).unwrap();
        assert_eq!(
            same_image(&over, n, &curve, n, false),
            Err(FaceRefusal::NoExactImage)
        );
    }

    // The pin's curves_on_one_knot_vector_are_one_curve_by_their_control_points.
    #[test]
    fn curves_on_one_knot_vector_are_one_curve_by_their_control_points() {
        let n = &Uncertainty::NONE;
        let make = |end: f64, mid: f64| FlatEdge::Curve {
            curve: NurbsCurve::new(
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, end, end, end, end]).unwrap(),
                vec![[0.0, 0.0], [1.0, 1.0 + mid], [2.0, -1.0], [3.0, 0.0]],
                None,
            )
            .unwrap(),
            ends: [1e-15; 2],
            points: 1e-15,
        };
        let a = make(1.0, 0.0);
        same_image(&a, n, &a, n, false).unwrap();
        assert!((gap_of(same_image(&a, n, &make(1.0, 1e-3), n, false)) - 1e-3).abs() <= 1e-12);
        same_image(&a, n, &reversed_edge(&a), n, true).unwrap();
        assert_eq!(
            same_image(&a, n, &make(2.0, 0.0), n, false),
            Err(FaceRefusal::NoExactImage)
        );
    }

    // The pin's spans_on_one_node_set_are_one_curve_by_their_hull.
    #[test]
    fn spans_on_one_node_set_are_one_curve_by_their_hull() {
        let n = &Uncertainty::NONE;
        let one = Vec2::new(1.0, 0.0);
        let spans = |t: [[f64; 2]; 2], d0: Vec2| FlatEdge::Spans {
            spans: vec![
                FlatSpan {
                    t: t[0],
                    p: [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
                    d: [d0, one],
                    bound: 1e-12,
                },
                FlatSpan {
                    t: t[1],
                    p: [Point2::new(1.0, 0.0), Point2::new(2.0, 0.0)],
                    d: [one, one],
                    bound: 1e-12,
                },
            ],
            bound: 1e-12,
        };
        let a = spans([[0.0, 1.0], [1.0, 2.0]], one);
        let line = line_edge([0.0, 0.0], [2.0, 0.0], 0.0);
        same_image(&a, n, &a, n, false).unwrap();
        same_image(&a, n, &reversed_edge(&a), n, true).unwrap();
        same_image(&a, n, &line, n, false).unwrap();
        same_image(&line, n, &a, n, false).unwrap();
        let bent = spans([[0.0, 1.0], [1.0, 2.0]], Vec2::new(1.0, 0.3));
        assert!((gap_of(same_image(&bent, n, &line, n, false)) - 0.1).abs() <= 1e-12);
        assert_eq!(
            same_image(&a, n, &spans([[0.0, 0.5], [0.5, 2.0]], one), n, false),
            Err(FaceRefusal::NoExactImage)
        );
    }

    // The pin's an_unclamped_spline_against_a_line_is_refused.
    #[test]
    fn an_unclamped_spline_against_a_line_is_refused() {
        let n = &Uncertainty::NONE;
        let line = line_edge([0.0, 0.0], [3.0, 0.0], 0.0);
        let uniform = FlatEdge::Curve {
            curve: NurbsCurve::new(
                KnotVector::new(3, (0..8).map(f64::from).collect()).unwrap(),
                vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]],
                None,
            )
            .unwrap(),
            ends: [0.0; 2],
            points: 0.0,
        };
        assert_eq!(
            same_image(&uniform, n, &line, n, false),
            Err(FaceRefusal::NoExactImage)
        );
        assert_eq!(uniform.ends(), Err(FaceRefusal::NoExactImage));
        assert_eq!(
            uniform.moved(&Rigid2::IDENTITY),
            Err(FaceRefusal::NoExactImage)
        );
    }

    // The pin's an_arc_against_a_line_meets_each_allowance_on_its_own: an arc on its line's
    // ends whose sagitta passes twice its data bound is apart.
    #[test]
    fn an_arc_against_a_line_meets_each_allowance_on_its_own() {
        let n = &Uncertainty::NONE;
        let (e, sagitta) = (1e-4, 3e-3);
        let radius = (1.0 + sagitta * sagitta) / (2.0 * sagitta);
        let below = radius - sagitta;
        let arc = arc_edge([1.0, -below], [0.0, 0.0], [2.0, 0.0], Sense::Reversed, e);
        let line = line_edge([0.0, 0.0], [2.0, 0.0], e);
        let gap = gap_of(same_image(&arc, n, &line, n, false));
        assert!((gap - sagitta).abs() <= 1e-9, "{gap}");
        // Within twice its data bound it is the line.
        let loose = arc_edge([1.0, -below], [0.0, 0.0], [2.0, 0.0], Sense::Reversed, 1e-3);
        same_image(
            &loose,
            n,
            &line_edge([0.0, 0.0], [2.0, 0.0], 1e-3),
            n,
            false,
        )
        .unwrap();
    }

    // The pin's arcs_are_compared_by_their_data: the two ways round between one pair of ends
    // differ by a whole turn of angle. (The pin's arc of two more turns has no scx arc: an arc
    // is its centre, ends and sense, so it sweeps less than a turn.)
    #[test]
    fn arcs_are_compared_by_their_data() {
        let n = &Uncertainty::NONE;
        let (c, s) = (
            scx_num::fmath::cos(0.75 * PI),
            scx_num::fmath::sin(0.75 * PI),
        );
        let a = arc_edge([0.0, 0.0], [-c, -s], [c, s], Sense::Forward, 1e-9);
        let a = match a {
            FlatEdge::Arc {
                centre,
                start,
                sense,
                ends,
                ..
            } => FlatEdge::Arc {
                centre,
                start,
                end: Point2::new(c, -s),
                sense,
                ends,
            },
            other => other,
        };
        let b = match &a {
            FlatEdge::Arc {
                centre,
                start,
                end,
                ends,
                ..
            } => FlatEdge::Arc {
                centre: *centre,
                start: *start,
                end: *end,
                sense: Sense::Reversed,
                ends: *ends,
            },
            other => other.clone(),
        };
        assert!((gap_of(same_image(&a, n, &b, n, false)) - 2.0 * PI).abs() <= 1e-12);
        same_image(&a, n, &a, n, false).unwrap();
    }

    // The pin's a_cylinders_rectangle_lies_flat_as_its_unrolled_rectangle: a quarter of a
    // cylinder of radius 10 unrolls to the rectangle 5 pi by 5, and at depth 1 to 5.5 pi by 5
    // (the pin checks the area; here the corners, each within its bound).
    #[test]
    fn a_cylinders_rectangle_lies_flat_as_its_unrolled_rectangle() {
        let s = cyl(10.0, Sense::Forward);
        let Surface::Cylinder(c) = &s else {
            unreachable!()
        };
        let u1 = c.arcs().parameter(FRAC_PI_2);
        for (depth, width) in [(0.0, 5.0 * PI), (1.0, 5.5 * PI)] {
            let chart = FaceChart::of(&s, depth).unwrap();
            let flat = dev(&chart, &[rect(0.0, u1, 0.0, 5.0)], 1e-6).unwrap();
            let [edges] = flat.loops.as_slice() else {
                panic!("not one loop");
            };
            let want = [[0.0, 0.0], [width, 0.0], [width, 5.0], [0.0, 5.0]];
            for (e, w) in edges.iter().zip(want) {
                assert!(matches!(e, FlatEdge::Line { .. }), "{e:?}");
                let ([a, _], [ea, _]) = e.ends().unwrap();
                assert!(near(a, w, ea + 1e-13 * width), "{a:?} vs {w:?}");
            }
        }
    }

    // The pin's a_cones_band_lies_flat_as_a_sector_of_an_annulus: two parallels are arcs about
    // the flat's origin at the radii (r + v tan a) / sin a, two rulings lines, and the sector
    // spans pi/2 sin a.
    #[test]
    fn a_cones_band_lies_flat_as_a_sector_of_an_annulus() {
        let chart = FaceChart::of(&cone(1.0, 0.4), 0.0).unwrap();
        let u1 = Cone::arcs().parameter(FRAC_PI_2);
        let flat = dev(&chart, &[rect(0.0, u1, 0.0, 2.0)], 1e-6).unwrap();
        let edges = &flat.loops[0];
        let arcs: Vec<bool> = edges
            .iter()
            .map(|e| matches!(e, FlatEdge::Arc { .. }))
            .collect();
        assert_eq!(arcs, vec![true, false, true, false]);
        let sin = scx_num::fmath::sin(0.4);
        let rho0 = 1.0 / sin;
        let rho1 = (1.0 + 2.0 * scx_num::fmath::tan(0.4)) / sin;
        let ([a, b], [ea, eb]) = edges[0].ends().unwrap();
        assert!((a.to_vec().length() - rho0).abs() <= ea + 1e-13);
        assert!((b.to_vec().length() - rho0).abs() <= eb + 1e-13);
        let turned = scx_num::fmath::atan2(b.y, b.x) - scx_num::fmath::atan2(a.y, a.x);
        assert!((turned + FRAC_PI_2 * sin).abs() <= 1e-13, "{turned}");
        let FlatEdge::Arc { sense, .. } = edges[0] else {
            unreachable!()
        };
        assert_eq!(sense, Sense::Reversed);
        let ([c, _], [ec, _]) = edges[2].ends().unwrap();
        assert!((c.to_vec().length() - rho1).abs() <= ec + 1e-13);
    }

    // The pin's a_cones_band_at_inexact_parameters_closes_in_the_flat.
    #[test]
    fn a_cones_band_at_inexact_parameters_closes_in_the_flat() {
        let chart = FaceChart::of(&cone(1.0, 0.4), 0.0).unwrap();
        let flat = dev(&chart, &[rect(0.1, 0.9, 0.2, 0.8)], 1e-6).unwrap();
        assert_eq!(flat.loops.len(), 1);
    }

    // The pin's a_ruling_to_the_apex_ends_at_the_flat_origin: a ruling to the apex ends at the
    // flat's origin exactly; a depth past the apex is refused.
    #[test]
    fn a_ruling_to_the_apex_ends_at_the_flat_origin() {
        let s = cone(0.0, 0.4);
        let chart = FaceChart::of(&s, 0.0).unwrap();
        let flat = dev(
            &chart,
            &[vec![
                seg([0.3, 2.0], [0.3, 0.0]),
                seg([0.3, 0.0], [0.3, 2.0]),
            ]],
            1e-6,
        )
        .unwrap();
        let ([_, b], _) = flat.loops[0][0].ends().unwrap();
        assert_eq!(b, Point2::new(0.0, 0.0));
        let past = FaceChart::of(&s, -0.1).unwrap();
        assert!(matches!(
            dev(&past, &[vec![seg([0.3, 2.0], [0.3, 0.0])]], 1e-6),
            Err(FaceRefusal::Chart(ChartRefusal::PastApex { .. }))
        ));
    }

    // The pin's a_planes_spline_edge_maps_by_its_controls: a plane's flat is its parameters, so
    // a quadratic edge is itself and a straight one a line.
    #[test]
    fn a_planes_spline_edge_maps_by_its_controls() {
        let chart = FaceChart::of(&Surface::Plane(Plane::new(Frame::WORLD)), 0.0).unwrap();
        let spline = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]],
            None,
        )
        .unwrap();
        let flat = dev(
            &chart,
            &[vec![spline.clone(), seg([2.0, 0.0], [0.0, 0.0])]],
            1e-6,
        )
        .unwrap();
        let [e0, e1] = flat.loops[0].as_slice() else {
            panic!("not two edges");
        };
        assert_eq!(
            e0,
            &FlatEdge::Curve {
                curve: spline,
                ends: [0.0, 0.0],
                points: 0.0
            }
        );
        assert_eq!(
            e1,
            &FlatEdge::Line {
                start: Point2::new(2.0, 0.0),
                end: Point2::new(0.0, 0.0),
                ends: [0.0, 0.0]
            }
        );
    }

    // The pin's a_cones_face_with_a_spiral_edge_lies_flat: the parallel is an arc, the ruling a
    // line, and the spiral's spans start at the line's end and end at the arc's start.
    #[test]
    fn a_cones_face_with_a_spiral_edge_lies_flat() {
        let chart = FaceChart::of(&cone(1.0, 0.4), 0.0).unwrap();
        // The pin's u is the angle in radians; scx's is the arcs parameter of that angle.
        let u = Cone::arcs().parameter(1.0);
        let boundary = vec![
            seg([0.0, 0.0], [u, 0.0]),
            seg([u, 0.0], [u, 1.0]),
            seg([u, 1.0], [0.0, 0.0]),
        ];
        let flat = dev(&chart, &[boundary], 1e-6).unwrap();
        let [arc, line, spans @ FlatEdge::Spans { bound, .. }] = flat.loops[0].as_slice() else {
            panic!("not an arc, a line and spans: {:?}", flat.loops);
        };
        assert!(matches!(arc, FlatEdge::Arc { .. }));
        assert!(*bound <= 1e-6);
        let ([s0, s1], _) = spans.ends().unwrap();
        let ([a0, _], [ea, _]) = arc.ends().unwrap();
        let ([_, l1], [_, el]) = line.ends().unwrap();
        assert!((s0 - l1).length() <= bound + el);
        assert!((s1 - a0).length() <= bound + ea);
        // Every span within its bound of the closed form at its ends and middle.
        let FlatEdge::Spans { spans: parts, .. } = spans else {
            unreachable!()
        };
        let spiral = seg([u, 1.0], [0.0, 0.0]);
        for sp in parts {
            for t in [sp.t[0], 0.5 * (sp.t[0] + sp.t[1]), sp.t[1]] {
                let [pu, pv] = spiral.point(t, Approach::Above).unwrap();
                let q = Point2::new(pu, pv);
                let want = chart.point(q).unwrap();
                let slack = sp.bound + chart.point_bound(q).unwrap() + 1e-12;
                assert!((sp.point(t) - want).length() <= slack, "at {t}");
            }
        }
    }

    // The pin's a_face_with_no_boundary_is_refused_no_loop and _empty_loop.
    #[test]
    fn a_face_with_no_boundary_is_refused() {
        let chart = FaceChart::of(&cyl(10.0, Sense::Forward), 0.0).unwrap();
        assert_eq!(dev(&chart, &[], 1e-6), Err(FaceRefusal::NoLoops));
        assert_eq!(
            dev(&chart, &[rect(0.0, 1.0, 0.0, 5.0), vec![]], 1e-6),
            Err(FaceRefusal::NoLoops)
        );
    }

    // The pin's a_cylinders_band_round_its_seam_is_refused_open: one parallel round the seam is
    // a line of the turn's length in the flat, whose end is not its start.
    #[test]
    fn a_cylinders_band_round_its_seam_is_refused_open() {
        let s = cyl(10.0, Sense::Forward);
        let Surface::Cylinder(c) = &s else {
            unreachable!()
        };
        let period = c.arcs().length();
        let chart = FaceChart::of(&s, 0.0).unwrap();
        let seam = vec![
            vec![seg([0.0, 0.0], [period, 0.0])],
            vec![seg([period, 5.0], [0.0, 5.0])],
        ];
        assert!(matches!(
            dev(&chart, &seam, 1e-6),
            Err(FaceRefusal::LoopOpen { index: 0, .. })
        ));
    }

    // Closed form (ruling for slice 8): a sloped pcurve on a cylinder of radius 10, at depth 0
    // and 1 and both senses, develops as spans each within its bound of the exact image
    // (rho angle(u(t)), v(t)), rho = r + sense depth; the bound within target. No pcurve in
    // scx's arcs uv is an exact helix (the angle is 2 atan of a linear tau), so the exact
    // image here is the closed form, checked at every span's ends and middle.
    #[test]
    fn a_sloped_pcurve_on_a_cylinder_develops_within_target_of_its_closed_form() {
        for sense in [Sense::Forward, Sense::Reversed] {
            for depth in [0.0, 1.0] {
                let s = cyl(10.0, sense);
                let Surface::Cylinder(c) = &s else {
                    unreachable!()
                };
                let arcs = c.arcs();
                let rho = 10.0 + sense.sign() * depth;
                let (a, b) = ([0.3, 0.5], [arcs.parameter(2.5), 4.0]);
                let chart = FaceChart::of(&s, depth).unwrap();
                // A straight pcurve (the closed-form spans, PF1873) and a quadratic one (the
                // spans through spline_edge on the NURBS image).
                let quad = NurbsCurve::new(
                    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                    vec![a, [0.5 * (a[0] + b[0]), 3.5], b],
                    None,
                )
                .unwrap();
                for pc in [seg(a, b), quad] {
                    let FlatEdge::Spans { spans, bound } = nurbs_edge(&chart, &pc, 1e-6).unwrap()
                    else {
                        panic!("a sloped pcurve on a cylinder is spans");
                    };
                    assert!(bound <= 1e-6);
                    for sp in &spans {
                        for t in [sp.t[0], 0.5 * (sp.t[0] + sp.t[1]), sp.t[1]] {
                            let [u, v] = pc.point(t, Approach::Above).unwrap();
                            let want = [rho * arcs.angle(u), v];
                            let slack =
                                sp.bound + chart.point_bound(Point2::new(u, v)).unwrap() + 1e-12;
                            assert!(near(sp.point(t), want, slack), "{sense:?} {depth} at {t}");
                        }
                    }
                }
            }
        }
    }

    /// The helix `angle t, height 2 t` on the cylinder `c`, run over `run`.
    fn helix(c: &Cylinder, run: [f64; 2]) -> UvPiece {
        let line = AngleLine2::new(c.arcs(), AngleAxis::U, 0.0, Sense::Forward, 0.0, 2.0).unwrap();
        UvPiece::Angle { line, run }
    }

    // PF1916: a helix on a cylinder is a line in its flat (the chart is linear in the angle):
    // the triangle under one turn's arc of 1 rad and rise 2 lies flat as the right triangle of
    // legs `r` and 2, its slant the helix's length `hypot(r, 2)` (truth: the cylinder's
    // isometry onto the plane, do Carmo §4-2).
    #[test]
    fn a_helix_on_a_cylinder_lies_flat_as_a_line() {
        for (r, depth) in [(3.0, 0.0), (3.0, 0.5), (10.0, -1.0)] {
            let s = cyl(r, Sense::Forward);
            let Surface::Cylinder(c) = &s else {
                unreachable!()
            };
            let chart = FaceChart::of(&s, depth).unwrap();
            let u1 = c.arcs().parameter(1.0);
            let lp = vec![
                helix(c, [0.0, 1.0]),
                line_curve([u1, 2.0], [u1, 0.0]).into(),
                line_curve([u1, 0.0], [0.0, 0.0]).into(),
            ];
            let flat = develop_face(&chart, &[lp], 1e-9).unwrap();
            let FlatEdge::Line { start, end, ends } = flat.loops[0][0] else {
                panic!("not a line: {:?}", flat.loops[0][0]);
            };
            let rn = r + depth;
            assert!(
                (start - Point2::new(0.0, 0.0)).length() <= 1e-14,
                "{start:?}"
            );
            assert!((end - Point2::new(rn, 2.0)).length() <= 1e-12, "{end:?}");
            assert!(ends.iter().all(|b| *b < 1e-12));
            assert!(((end - start).length() - scx_num::fmath::hypot(rn, 2.0)).abs() <= 1e-12);
            // run backwards with its loop, the same line reversed
            let back = develop_face(
                &chart,
                &[vec![
                    line_curve([0.0, 0.0], [u1, 0.0]).into(),
                    line_curve([u1, 0.0], [u1, 2.0]).into(),
                    helix(c, [0.0, 1.0]).along(false),
                ]],
                1e-9,
            )
            .unwrap();
            let FlatEdge::Line {
                start: b0, end: b1, ..
            } = back.loops[0][2]
            else {
                panic!("not a line");
            };
            assert_eq!((b0, b1), (end, start));
        }
    }

    // A helix run past a turn lies flat past the circumference: the line from `(0, 0)` to
    // `(r t, 2 t)` for the angle `t` it runs (the cylinder's isometry, do Carmo §4-2), both
    // ways along.
    #[test]
    fn a_helix_past_a_turn_lies_flat_past_the_circumference() {
        let s = cyl(3.0, Sense::Forward);
        let Surface::Cylinder(c) = &s else {
            unreachable!()
        };
        let chart = FaceChart::of(&s, 0.0).unwrap();
        for (run, want) in [
            ([0.0, 7.0], [Point2::new(0.0, 0.0), Point2::new(21.0, 14.0)]),
            (
                [15.0, -1.0],
                [Point2::new(45.0, 30.0), Point2::new(-3.0, -2.0)],
            ),
        ] {
            let edge = flat_edge(&chart, &helix(c, run), 1e-9).unwrap();
            let FlatEdge::Line { start, end, ends } = edge else {
                panic!("not a line: {edge:?}");
            };
            assert!((start - want[0]).length() <= ends[0] + 1e-13, "{start:?}");
            assert!((end - want[1]).length() <= ends[1] + 1e-13, "{end:?}");
        }
    }

    // PF1916: an angle wave on a cone has no closed-form fourth-derivative bound here: it
    // stays refused by name.
    #[test]
    fn a_wave_off_a_cylinder_is_refused() {
        let cone_chart = FaceChart::of(&cone(1.0, 0.4), 0.0).unwrap();
        let wave = AngleWave2::new(Cone::arcs(), 0.3, Sense::Forward, 1.5, -0.25, 0.75).unwrap();
        assert_eq!(
            develop_face(
                &cone_chart,
                &[vec![UvPiece::Wave {
                    wave,
                    run: [0.0, 1.0]
                }]],
                1e-9
            ),
            Err(FaceRefusal::NoExactImage)
        );
    }

    /// Every span of `edge` within its bound (and 1e-12 of slack) of `want` at the span's ends
    /// and middle.
    fn spans_follow(edge: &FlatEdge, target: f64, want: impl Fn(f64) -> Point2) {
        let FlatEdge::Spans { spans, bound } = edge else {
            panic!("not spans: {edge:?}");
        };
        assert!(*bound <= target, "{bound}");
        for sp in spans {
            for s in [sp.t[0], 0.5 * (sp.t[0] + sp.t[1]), sp.t[1]] {
                let d = (sp.point(s) - want(s)).length();
                assert!(d <= sp.bound + 1e-12, "at {s}: {d} past {}", sp.bound);
            }
        }
    }

    // PF1916: a helix on a cone (angle `t`, height `v = 0.5 t`) lies flat as its spiral, the
    // cone's development in closed form: radius `(r0 + slope v) / sin(half angle)` from the
    // apex, polar angle `-sin(half angle) t` (truth: the cone's isometry onto a plane sector,
    // do Carmo §4-2), from both ends.
    #[test]
    fn a_helix_on_a_cone_lies_flat_as_its_spiral() {
        let s = cone(1.0, 0.4);
        let Surface::Cone(k) = &s else { unreachable!() };
        let chart = FaceChart::of(&s, 0.0).unwrap();
        let (slope, sin) = (k.slope(), scx_num::fmath::sin_cos(0.4).0);
        let spiral = |t: f64| {
            let rho = (1.0 + slope * 0.5 * t) / sin;
            let (sn, cs) = scx_num::fmath::sin_cos(-sin * t);
            Point2::new(rho * cs, rho * sn)
        };
        let line =
            AngleLine2::new(Cone::arcs(), AngleAxis::U, 0.0, Sense::Forward, 0.0, 0.5).unwrap();
        for [a, b] in [[0.0, 1.0_f64], [0.5, 3.0], [2.0, 0.25]] {
            let piece = UvPiece::Angle { line, run: [a, b] };
            let edge = angle_edge(&chart, &piece, 1e-9).unwrap();
            let dir = if b > a { 1.0 } else { -1.0 };
            spans_follow(&edge, 1e-9, |s| spiral(a + dir * s));
            let ([p, q], _) = edge.ends().unwrap();
            assert!((p - spiral(a)).length() <= 1e-9 && (q - spiral(b)).length() <= 1e-9);
        }
    }

    // PF1916: an angle wave on a cylinder (an oblique section's pcurve) lies flat as its
    // sinusoid: `x = neutral (start + t)`, `y = mean + c cos t + d sin t` (truth: the
    // cylinder's isometry onto the plane, do Carmo §4-2), at depths in and out.
    #[test]
    fn an_angle_wave_on_a_cylinder_lies_flat_as_its_sinusoid() {
        for (r, depth) in [(3.0, 0.0), (3.0, 0.5), (10.0, -1.0)] {
            let s = cyl(r, Sense::Forward);
            let Surface::Cylinder(c) = &s else {
                unreachable!()
            };
            let chart = FaceChart::of(&s, depth).unwrap();
            let rn = r + depth;
            let wave = AngleWave2::new(c.arcs(), 0.3, Sense::Forward, 1.5, -0.25, 0.75).unwrap();
            let sinusoid = |t: f64| {
                let (sn, cs) = scx_num::fmath::sin_cos(t);
                Point2::new(rn * (0.3 + t), 1.5 - 0.25 * cs + 0.75 * sn)
            };
            for [a, b] in [[0.0, 2.0], [1.0, 5.5]] {
                let piece = UvPiece::Wave { wave, run: [a, b] };
                let edge = angle_edge(&chart, &piece, 1e-9).unwrap();
                spans_follow(&edge, 1e-9, |s| sinusoid(a + s));
            }
        }
    }

    /// A tilted frame off the origin, for the `OnChart` tests.
    fn tilted() -> Frame {
        Frame::new(
            scx_num::vector3d::Point3::new(1.0, -2.0, 0.5),
            scx_num::vector3d::Vec3::new(0.3, -0.2, 1.0),
            scx_num::vector3d::Vec3::new(1.0, 0.4, 0.0),
        )
        .unwrap()
    }

    /// The point `(a, b, c)` in `f`'s axes.
    fn in_frame(f: &Frame, [a, b, c]: [f64; 3]) -> scx_num::vector3d::Point3 {
        f.origin() + *f.x() * a + *f.y() * b + *f.z() * c
    }

    /// The direction `(a, b, c)` in `f`'s axes.
    fn dir_in(f: &Frame, [a, b, c]: [f64; 3]) -> scx_num::vector3d::Vec3 {
        *f.x() * a + *f.y() * b + *f.z() * c
    }

    /// `curve` through `surface`'s chart over `[t0, t1]`, its reference the chart's principal
    /// uv at the ends (the tests keep the angle inside one turn's copy).
    fn on_chart(curve: scx_curve::Curve, surface: &Surface, [t0, t1]: [f64; 2]) -> UvPiece {
        let chart = surface.chart().unwrap();
        let reference = [
            chart.inverse(curve.point(t0)),
            chart.inverse(curve.point(t1)),
        ];
        let on = OnChart::new(
            curve,
            chart,
            scx_num::extent1d::Extent1d::new(t0, t1).unwrap(),
            reference,
        )
        .unwrap();
        UvPiece::OnChart {
            on: Arc::new(on),
            run: [t0, t1],
        }
    }

    /// Each node of `edge` (an `OnChart` piece's spans) at the chart's flat point of the
    /// pcurve's uv there, within the two bounds: the uv route and the 3-D route agree.
    fn nodes_on_uv(chart: &FaceChart, piece: &UvPiece, edge: &FlatEdge) {
        let (UvPiece::OnChart { on, run: [a, b] }, FlatEdge::Spans { spans, .. }) = (piece, edge)
        else {
            panic!("not an OnChart piece's spans");
        };
        let dir = if b > a { 1.0 } else { -1.0 };
        for sp in spans {
            let t = a + dir * sp.t[0];
            let uv = on.point(t);
            let d = (chart.point(uv).unwrap() - sp.p[0]).length();
            assert!(
                d <= sp.bound + chart.point_bound(uv).unwrap() + 1e-12,
                "{t}: {d}"
            );
        }
    }

    // PF1923: an oblique section of a cylinder (an ellipse about a tilted frame), as an
    // `OnChart` pcurve, lies flat as its sinusoid `(n t, h + k r cos t)` (n the neutral radius;
    // the height's sign the sense's), the cylinder's isometry onto the plane (do Carmo §4-2),
    // both ways along and at depths in and out.
    #[test]
    fn an_on_chart_section_of_a_cylinder_lies_flat_as_its_sinusoid() {
        let f = tilted();
        let (r, h, k) = (2.0, 0.5, 0.75);
        let n = (1.0f64 + k * k).sqrt();
        let ef = Frame::new(
            in_frame(&f, [0.0, 0.0, h]),
            dir_in(&f, [-k, 0.0, 1.0]),
            dir_in(&f, [1.0, 0.0, k]),
        )
        .unwrap();
        let e = scx_curve::Curve::Ellipse(
            scx_curve::Ellipse::new(
                ef,
                Length::from_mm(r * n),
                Length::from_mm(r),
                Sense::Forward,
            )
            .unwrap(),
        );
        for sense in [Sense::Forward, Sense::Reversed] {
            let s = Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), sense).unwrap());
            for depth in [0.0, 0.3, -0.4] {
                let chart = FaceChart::of(&s, depth).unwrap();
                let rn = r + sense.sign() * depth;
                let sinusoid = |t: f64| {
                    let c = scx_num::fmath::cos(t);
                    Point2::new(rn * t, sense.sign() * (h + k * r * c))
                };
                for [a, b] in [[0.2, 1.4_f64], [1.3, 0.1]] {
                    let piece = on_chart(e.clone(), &s, [a.min(b), a.max(b)]).along(a < b);
                    let edge = flat_edge(&chart, &piece, 1e-9).unwrap();
                    let dir = if b > a { 1.0 } else { -1.0 };
                    spans_follow(&edge, 1e-9, |q| sinusoid(a + dir * q));
                    nodes_on_uv(&chart, &piece, &edge);
                }
            }
        }
    }

    // PF1923: a circle about a cone's axis, as an `OnChart` pcurve, lies flat as the arc of
    // radius `rho = (r0 + slope h) / sin(half angle)` about the flat apex, its polar angle
    // `-sin(half angle) t` (the cone's isometry onto a plane sector, do Carmo §4-2).
    #[test]
    fn an_on_chart_circle_on_a_cone_lies_flat_as_its_arc() {
        let s = cone(1.0, 0.4);
        let Surface::Cone(k) = &s else { unreachable!() };
        let (slope, sin) = (k.slope(), scx_num::fmath::sin_cos(0.4).0);
        let h = 0.8;
        let rh = 1.0 + slope * h;
        let cf = Frame::new(
            scx_num::vector3d::Point3::new(0.0, 0.0, h),
            scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = scx_curve::Curve::Circle(
            scx_curve::Circle::new(cf, Length::from_mm(rh), Sense::Forward).unwrap(),
        );
        let chart = FaceChart::of(&s, 0.0).unwrap();
        let arc = |t: f64| {
            let rho = rh / sin;
            let (sn, cs) = scx_num::fmath::sin_cos(-sin * t);
            Point2::new(rho * cs, rho * sn)
        };
        for [a, b] in [[0.1, 1.5_f64], [1.2, 0.3]] {
            let piece = on_chart(c.clone(), &s, [a.min(b), a.max(b)]).along(a < b);
            let edge = flat_edge(&chart, &piece, 1e-9).unwrap();
            let dir = if b > a { 1.0 } else { -1.0 };
            spans_follow(&edge, 1e-9, |q| arc(a + dir * q));
            nodes_on_uv(&chart, &piece, &edge);
        }
    }

    // PF1923: a cubic NURBS curve near a cone with a kink (a triple interior knot) and a
    // rise, as an `OnChart` pcurve: every span follows the development of its 3-D point
    // (`rho(z) e^(-i sin(a) phi)`, `phi` the polar angle, the cone's isometry), the kink a
    // span end, on both senses.
    #[test]
    fn an_on_chart_nurbs_curve_on_a_cone_lies_flat_through_its_kink() {
        use scx_num::vector3d::Point3;
        let pts = [
            [1.3, 0.2, 0.1],
            [1.2, 0.6, 0.3],
            [1.0, 0.9, 0.2],
            [0.8, 1.1, 0.5],
            [0.5, 1.3, 0.7],
            [0.2, 1.5, 0.6],
            [0.1, 1.6, 0.9],
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
        let nurbs =
            NurbsCurve::<3>::new(KnotVector::new(3, knots).unwrap(), pts.to_vec(), None).unwrap();
        let curve = scx_curve::Curve::Nurbs(Arc::new(nurbs));
        for sense in [Sense::Forward, Sense::Reversed] {
            let s =
                Surface::Cone(Cone::new(Frame::WORLD, Length::from_mm(1.0), 0.4, sense).unwrap());
            let Surface::Cone(k) = &s else { unreachable!() };
            let (slope, (sin, cos)) = (k.slope(), scx_num::fmath::sin_cos(0.4));
            let depth = 0.05;
            let chart = FaceChart::of(&s, depth).unwrap();
            let sg = sense.sign();
            let flat = |t: f64| {
                let p: Point3 = curve.point(t);
                let (phi, v) = (scx_num::fmath::atan2(p.y, p.x), sg * p.z);
                let rho = (1.0 + slope * v + sg * cos * depth) / sin.abs();
                let (sn, cs) = scx_num::fmath::sin_cos(-sin * phi);
                Point2::new(rho * cs, rho * sn)
            };
            for [a, b] in [[0.0, 1.0_f64], [0.9, 0.2]] {
                let piece = on_chart(curve.clone(), &s, [a.min(b), a.max(b)]).along(a < b);
                let edge = flat_edge(&chart, &piece, 1e-9).unwrap();
                let dir = if b > a { 1.0 } else { -1.0 };
                spans_follow(&edge, 1e-9, |q| flat(a + dir * q));
                nodes_on_uv(&chart, &piece, &edge);
                let FlatEdge::Spans { spans, .. } = &edge else {
                    unreachable!()
                };
                let kink = (0.5 - a).abs();
                assert!(
                    spans.iter().any(|sp| sp.t[1] == kink),
                    "no span ends at the kink"
                );
            }
        }
    }

    // PF1923: on a plane the flat is the plane's own coordinates, so an `OnChart` ellipse on
    // a tilted plane lies flat as the ellipse `(c + a cos t, b sin t)` in them.
    #[test]
    fn an_on_chart_ellipse_on_a_plane_lies_flat_as_itself() {
        let f = tilted();
        let s = Surface::Plane(Plane::new(f));
        let ef = Frame::new(in_frame(&f, [0.7, 0.0, 0.0]), *f.z(), *f.x()).unwrap();
        let e = scx_curve::Curve::Ellipse(
            scx_curve::Ellipse::new(
                ef,
                Length::from_mm(3.0),
                Length::from_mm(1.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let chart = FaceChart::of(&s, 0.0).unwrap();
        let want = |t: f64| {
            let (sn, cs) = scx_num::fmath::sin_cos(t);
            Point2::new(0.7 + 3.0 * cs, 1.5 * sn)
        };
        for [a, b] in [[0.0, 2.5_f64], [4.0, 1.0]] {
            let piece = on_chart(e.clone(), &s, [a.min(b), a.max(b)]).along(a < b);
            let edge = flat_edge(&chart, &piece, 1e-9).unwrap();
            let dir = if b > a { 1.0 } else { -1.0 };
            spans_follow(&edge, 1e-9, |q| want(a + dir * q));
        }
    }

    // PF1923: a pcurve whose chart is not its face's surface's is refused, not laid by the
    // wrong chart.
    #[test]
    fn an_on_chart_pcurve_on_another_chart_is_refused() {
        let line = scx_curve::Curve::Line(
            scx_curve::Line::new(
                scx_num::vector3d::Point3::new(2.0, 0.0, 0.0),
                scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
        );
        let piece = on_chart(line, &cyl(2.0, Sense::Forward), [0.0, 1.0]);
        let chart = FaceChart::of(&cyl(3.0, Sense::Forward), 0.0).unwrap();
        assert_eq!(
            flat_edge(&chart, &piece, 1e-9),
            Err(FaceRefusal::NoExactImage)
        );
    }

    // PF7850: a body moved keeps an `OnChart` pcurve in the frame it was made in. The face lies
    // flat all the same, bit for bit as before the move, after a turn and shift and after a
    // mirror: it was refused.
    #[test]
    fn a_moved_faces_on_chart_section_lies_flat_as_before() {
        use scx_num::math::Affine;
        use scx_num::vector3d::{Point3, Vec3};
        let f = tilted();
        let ef = Frame::new(
            in_frame(&f, [0.0, 0.0, 0.5]),
            dir_in(&f, [-0.75, 0.0, 1.0]),
            dir_in(&f, [1.0, 0.0, 0.75]),
        )
        .unwrap();
        let (long, short) = (Length::from_mm(2.5), Length::from_mm(2.0));
        let e = scx_curve::Ellipse::new(ef, long, short, Sense::Forward).unwrap();
        let s = Surface::Cylinder(Cylinder::new(f, short, Sense::Forward).unwrap());
        let piece = on_chart(scx_curve::Curve::Ellipse(e), &s, [0.2, 1.4]);
        let still = flat_edge(&FaceChart::of(&s, 0.0).unwrap(), &piece, 1e-9).unwrap();
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, -0.5), 0.9).unwrap();
        let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(0.3, -1.0, 0.8)).unwrap();
        for a in [
            Affine::translation(Vec3::new(40.0, -7.0, 3.0)) * turn,
            mirror,
        ] {
            let (moved, _) = s.transformed(&a).unwrap();
            let chart = FaceChart::of(&moved, 0.0).unwrap();
            assert_eq!(flat_edge(&chart, &piece, 1e-9).unwrap(), still);
        }
    }

    fn line_curve(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![a, b],
            None,
        )
        .unwrap()
    }

    fn quarter_turn_shift() -> Rigid2 {
        Rigid2::new(FRAC_PI_2, Vec2::new(10.0, -3.0)).unwrap()
    }

    // The pin's a_backward_use_runs_its_pcurve_the_other_way: a backward use reverses the
    // controls and negates the knots; a forward one keeps the curve; twice back is the curve.
    #[test]
    fn a_backward_use_runs_its_pcurve_the_other_way() {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 2.0], [2.0, 0.5], [3.0, 1.0]],
            None,
        )
        .unwrap();
        assert_eq!(along(&c, true), c);
        let back = along(&c, false);
        assert_eq!(
            back.points(),
            &[[3.0, 1.0], [2.0, 0.5], [1.0, 2.0], [0.0, 0.0]]
        );
        assert_eq!(back.knots(), &[-1.0, -1.0, -1.0, -0.5, 0.0, 0.0, 0.0]);
        assert_eq!(along(&back, false), c);
    }

    // The pin's a_flat_edge_moves_with_its_ends: a line, an arc and a curve keep their ends'
    // images under the motion, and the bounds grow by at least the motion's rounding.
    #[test]
    fn a_flat_edge_moves_with_its_ends() {
        let m = quarter_turn_shift();
        let line = FlatEdge::Line {
            start: Point2::new(1.0, 0.0),
            end: Point2::new(4.0, 2.0),
            ends: [1e-15, 2e-15],
        };
        let arc = FlatEdge::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(2.0, 0.0),
            end: Point2::new(0.0, 2.0),
            sense: Sense::Forward,
            ends: [0.0, 0.0],
        };
        let curve = FlatEdge::Curve {
            curve: line_curve([1.0, 1.0], [5.0, -2.0]),
            ends: [0.0, 0.0],
            points: 0.0,
        };
        for e in [line, arc, curve] {
            let ([a, b], [ea, eb]) = e.ends().unwrap();
            let moved = e.moved(&m).unwrap();
            let ([ma, mb], [fa, fb]) = moved.ends().unwrap();
            let near = |p: Point2, q: Point2| (p - q).length() <= 1e-13;
            assert!(near(ma, m.point(a)) && near(mb, m.point(b)));
            assert!(fa >= ea + grow(&m, a) && fb >= eb + grow(&m, b));
            assert!(moved.bound() >= e.bound());
        }
    }

    // The pin's a_moved_span_bound_carries_the_rate_rounding: a span's moved bound carries the
    // rounding of both its ends and its rates over its parameter length.
    #[test]
    fn a_moved_span_bound_carries_the_rate_rounding() {
        let m = quarter_turn_shift();
        let span = FlatSpan {
            t: [0.0, 2.0],
            p: [Point2::new(0.0, 0.0), Point2::new(3.0, 0.0)],
            d: [Vec2::new(1.5, 0.0), Vec2::new(1.5, 0.0)],
            bound: 1e-9,
        };
        let e = FlatEdge::Spans {
            spans: vec![span],
            bound: 1e-9,
        };
        let FlatEdge::Spans { spans, bound } = e.moved(&m).unwrap() else {
            panic!("spans stay spans");
        };
        let want =
            1e-9 + grow(&m, span.p[0]).max(grow(&m, span.p[1])) + 2.0 * grow_vector(span.d[0]);
        assert_eq!(spans[0].bound, want);
        assert_eq!(bound, want);
    }

    // A mirror twice is the edge back, bit for bit, and turns an arc the other way.
    #[test]
    fn a_mirror_twice_is_the_edge() {
        let arc = FlatEdge::Arc {
            centre: Point2::new(1.0, 1.0),
            start: Point2::new(3.0, 1.0),
            end: Point2::new(1.0, 3.0),
            sense: Sense::Forward,
            ends: [1e-15, 1e-15],
        };
        let FlatEdge::Arc { sense, end, .. } = arc.mirrored() else {
            panic!("an arc stays an arc");
        };
        assert_eq!(sense, Sense::Reversed);
        assert_eq!(end, Point2::new(1.0, -3.0));
        assert_eq!(arc.mirrored().mirrored(), arc);
        let curve = FlatEdge::Curve {
            curve: line_curve([1.0, 1.0], [5.0, -2.0]),
            ends: [0.0, 0.0],
            points: 0.0,
        };
        assert_eq!(curve.mirrored().mirrored(), curve);
        let face = FlatFace {
            loops: vec![vec![arc, curve]],
        };
        assert_eq!(face.mirrored().mirrored(), face);
        assert_eq!(face.bound(), 1e-15);
    }

    // An edge with no ends refuses to move: spans with none, a curve on unclamped knots.
    #[test]
    fn an_edge_with_no_ends_is_refused() {
        let empty = FlatEdge::Spans {
            spans: Vec::new(),
            bound: 0.0,
        };
        assert_eq!(empty.ends(), Err(FaceRefusal::NoExactImage));
        let open = FlatEdge::Curve {
            curve: NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 1.0, 2.0, 3.0]).unwrap(),
                vec![[0.0, 0.0], [1.0, 1.0]],
                None,
            )
            .unwrap(),
            ends: [0.0, 0.0],
            points: 0.0,
        };
        assert_eq!(
            open.moved(&quarter_turn_shift()),
            Err(FaceRefusal::NoExactImage)
        );
    }
}
