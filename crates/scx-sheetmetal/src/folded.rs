// Written for solidcorex. Apache-2.0.
//! A flat region folded back onto its surface: the inverse of the development for the exact
//! class (ported from the pin's `develop/fold.rs`, its `fold_point`, `flat_frame` and
//! `fold_face`).
//!
//! A flat point `p` of a chart placed by a rigid motion `M`, mirrored by `R (x, y) = (x, -y)` or
//! not (`p = M(R^m(chart))`, as [`crate::laid`]), folds to the chart's lift of
//! `param(R^m M^-1 p)` at the depth asked. A mirrored flat's loops wind the other way about the
//! surface's natural normal, so a folded face reverses them and is used against that normal. A
//! plane's flat lies on one frame in space ([`flat_frame`]). On a cylinder a flat line folds to
//! a ruling when its angle span is within the tolerance, and to a parallel when its height span
//! is; any other line folds to a helix. The fold of a cylinder's chart is the bend about the
//! cylinder's axis whose neutral layer is the chart's ([`ChartBend`]): a chart point lies in
//! the bend's frame in the plane at the folded radius, and the bend takes it to its lift. A
//! slanted line's image is the bend's helix (`scx_surface::Bend::helix_image`), whose edge is
//! the bend's certified fit of it within half the tolerance (`VolumeMap::image_curve`); a body
//! folded whole is the bend of the flat sheet (`crate::fold_region`). An arc is not a circle of
//! the surface and is refused here ([`FoldRefusal::NoExactImage`]). A developable's offset has
//! the same rulings, so the fold at a depth is the same construction on the coaxial cylinder.
//!
//! | pin (`develop/fold.rs`) | here |
//! |---|---|
//! | `FoldedEdge { curve: eval::Curve, interval, vertices: [u32; 2], forward, bound }` | [`FoldedEdge`], the curve scx-curve's (`Line` over `[0, 1]`, `Circle` over angles), indices `usize` |
//! | `FoldedFace { surface, domain, vertices, edges, loops, forward }` | [`FoldedFace`]; `domain` in the folded cylinder's own parameters (its arcs' `u`, height `v`) |
//! | `fold_point`, `flat_frame`, `fold_face` | [`fold_point`], [`flat_frame`], [`fold_face`] refusing with [`FoldRefusal`] |
//! | `mirror`, `fail` | private `mirror`; the refusal typed |
//! | loops of `Seg2` | loops of [`Segment`] |
//!
//! The pin's cylinder is always outward; an scx-surface cylinder's [`Sense`] moves the folded
//! radius by `sense at`. Angles and heights are the chart's own (`x / neutral`, `y`), so the
//! rounding bounds are the pin's.
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §4-2;
//! H. Pottmann, J. Wallner, *Computational Line Geometry* (2001), §6.1; N. J. Higham,
//! *Accuracy and Stability of Numerical Algorithms* (2002), §3.1 (`γ_n`).

use core::f64::consts::{PI, TAU};
use core::fmt;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::motion2::Rigid2;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Bend, CurveImage, CurveNot, Cylinder, Surface, VolumeMap};

use crate::face_chart::{ChartRefusal, FaceChart};

/// One edge of a folded face: its curve, its interval on it, its two vertices (at the
/// interval's start and end), whether its loop runs along it, and the proved distance of the
/// flat edge's fold from it.
#[derive(Clone, Debug, PartialEq)]
pub struct FoldedEdge {
    /// The edge's curve on the surface.
    pub curve: Curve,
    /// The edge's interval on `curve`.
    pub interval: [f64; 2],
    /// The vertex indices at the interval's start and end.
    pub vertices: [usize; 2],
    /// Whether the loop runs along the curve's direction.
    pub forward: bool,
    /// The proved distance of the flat edge's fold from `curve`.
    pub bound: f64,
}

/// A flat region folded onto its surface: the surface at the depth asked, the parameter box of
/// the loops, the vertices, the edges, each loop as indices into `edges`, in order (outer
/// counter-clockwise about the surface's natural normal), and the side the flat's `+z` folds to.
#[derive(Clone, Debug, PartialEq)]
pub struct FoldedFace {
    /// The surface at the depth asked.
    pub surface: Surface,
    /// The parameter box of the loops on `surface`, `[[u min, u max], [v min, v max]]`.
    pub domain: [[f64; 2]; 2],
    /// The vertices.
    pub vertices: Vec<Point3>,
    /// The edges.
    pub edges: Vec<FoldedEdge>,
    /// Each loop as indices into `edges`, in order.
    pub loops: Vec<Vec<usize>>,
    /// Whether the flat's `+z` side folds to the surface's natural normal side (false for a
    /// mirrored flat: the face is used against its surface's normal).
    pub forward: bool,
}

/// Why a flat region or point is not folded.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FoldRefusal {
    /// A point, the depth or the tolerance is not finite, or the tolerance is not above 0.
    NotFinite,
    /// No loops, or an empty one.
    NoLoops,
    /// [`flat_frame`] of a surface that is no plane.
    NotExactClass,
    /// A segment that folds to no exact curve: not a line, a line neither ruling nor parallel,
    /// a region round the whole cylinder, or a surface that is no cylinder.
    NoExactImage,
    /// The depth takes the cylinder onto or past its axis.
    NeutralRadius {
        /// The radius at the depth.
        radius: f64,
    },
    /// A join opens past half the tolerance on the folded cylinder.
    VertexGap {
        /// The loop.
        loop_index: usize,
        /// The edge after the join.
        edge: usize,
        /// The gap's bound.
        gap: f64,
    },
    /// An edge with no length.
    EdgeNoLength,
    /// The chart refused.
    Chart(ChartRefusal),
    /// The helix a slanted line folds to is not fitted within half the tolerance.
    Helix(CurveNot),
}

impl fmt::Display for FoldRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a point, the depth or the tolerance is not finite"),
            Self::NoLoops => f.write_str("no loops, or an empty one"),
            Self::NotExactClass => f.write_str("the surface is no plane"),
            Self::NoExactImage => f.write_str("a segment folds to no exact curve"),
            Self::NeutralRadius { radius } => {
                write!(f, "the depth takes the cylinder's radius to {radius}")
            }
            Self::VertexGap {
                loop_index,
                edge,
                gap,
            } => write!(f, "loop {loop_index} opens {gap} before edge {edge}"),
            Self::EdgeNoLength => f.write_str("an edge has no length"),
            Self::Chart(c) => write!(f, "{c}"),
            Self::Helix(c) => {
                f.write_str("the helix of a slanted line is not fitted within half the tolerance")?;
                match c {
                    CurveNot::Unproven { bound, .. } => write!(f, ": its fit's bound is {bound}"),
                    CurveNot::Fit(e) => write!(f, ": {e}"),
                    CurveNot::MeetsAxis => f.write_str(": it meets the bend's axis"),
                    CurveNot::OutsideDomain => f.write_str(": it leaves the bend's domain"),
                    _ => Ok(()),
                }
            }
        }
    }
}

impl core::error::Error for FoldRefusal {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Chart(c) => Some(c),
            _ => None,
        }
    }
}

impl From<ChartRefusal> for FoldRefusal {
    fn from(c: ChartRefusal) -> Self {
        Self::Chart(c)
    }
}

/// `R`: the mirror `(x, y) -> (x, -y)` when `mirrored`.
pub(crate) fn mirror(p: Point2, mirrored: bool) -> Point2 {
    if mirrored { Point2::new(p.x, -p.y) } else { p }
}

/// The fold of a cylinder's chart onto the coaxial cylinder of radius `r_at`, as a volume
/// map: the bend about the cylinder's axis whose neutral layer is the chart's (at `neutral`
/// from the axis), its frame's x at the chart angle `mid`. A chart point `(x, y)` (angle
/// `x / neutral`, height `y` along the axis times the cylinder's sense) lies in the bend's
/// frame at `(r_at, x - neutral mid, sense y)`, and the bend takes it to the cylinder point
/// at that angle and height: [`fold_point`]'s lift. The bend is one to one where
/// `|x / neutral - mid| <= pi`.
pub(crate) struct ChartBend {
    /// The bend.
    pub(crate) map: VolumeMap,
    frame: Frame,
    sense: f64,
    neutral: f64,
    r_at: f64,
    mid: f64,
}

impl ChartBend {
    /// The fold of `cylinder`'s chart of neutral radius `neutral` onto radius `r_at`, about the
    /// chart angle `mid`.
    ///
    /// # Errors
    /// [`FoldRefusal::NeutralRadius`] for a radius not above 0; [`FoldRefusal::NotFinite`] for
    /// an angle that gives no frame.
    pub(crate) fn new(
        cylinder: &Cylinder,
        neutral: f64,
        r_at: f64,
        mid: f64,
    ) -> Result<Self, FoldRefusal> {
        if r_at.is_nan() || r_at <= 0.0 {
            return Err(FoldRefusal::NeutralRadius { radius: r_at });
        }
        let f = cylinder.frame();
        let (s, c) = fmath::sin_cos(mid);
        let x = f.x().as_vec() * c + f.y().as_vec() * s;
        let frame = Frame::new(f.origin(), f.z().as_vec(), x).ok_or(FoldRefusal::NotFinite)?;
        let bend = Bend::new(frame, Length::from_mm(neutral))
            .map_err(|_| FoldRefusal::NeutralRadius { radius: neutral })?;
        Ok(Self {
            map: VolumeMap::Bend(bend),
            frame,
            sense: cylinder.sense().sign(),
            neutral,
            r_at,
            mid,
        })
    }

    /// The chart angle a bend about the chart angles `[lo, hi]` turns its frame's x to: none
    /// where they lie within half a turn of the cylinder's own x, so the folded cylinder keeps
    /// the laid one's frame; else their middle, which carries any span under a whole turn
    /// within the bend's domain.
    pub(crate) fn mid_for(lo: f64, hi: f64) -> f64 {
        if -PI <= lo && hi <= PI {
            0.0
        } else {
            0.5 * (lo + hi)
        }
    }

    /// The point of the bend's frame that chart point `c` lies at.
    pub(crate) fn local(&self, c: Point2) -> Point3 {
        let f = &self.frame;
        f.origin()
            + f.x().as_vec() * self.r_at
            + f.y().as_vec() * (c.x - self.neutral * self.mid)
            + f.z().as_vec() * (self.sense * c.y)
    }

    /// The direction of the bend's frame that chart direction `d` runs along.
    pub(crate) fn along(&self, d: Vec2) -> Vec3 {
        let f = &self.frame;
        f.y().as_vec() * d.x + f.z().as_vec() * (self.sense * d.y)
    }
}

/// The point of the surface `at` along its natural normal that the flat point `p` of `chart`,
/// placed by `placement` (`mirrored` or not), folds to.
///
/// # Errors
/// [`FoldRefusal::NotFinite`] for a non-finite input; the chart's refusals.
pub fn fold_point(
    chart: &FaceChart,
    placement: &Rigid2,
    mirrored: bool,
    p: Point2,
    at: f64,
) -> Result<Point3, FoldRefusal> {
    if !(p.x.is_finite() && p.y.is_finite() && at.is_finite()) {
        return Err(FoldRefusal::NotFinite);
    }
    let uv = chart.param(mirror(placement.inverse().point(p), mirrored), 0.0)?;
    Ok(chart.lift(uv, at)?)
}

/// The frame in space that a plane's flat lies on at depth `at`: a segment of the flat is
/// placed by it exactly. A mirrored flat's frame has its normal against the plane's.
///
/// # Errors
/// [`FoldRefusal::NotExactClass`] unless the chart's surface is a plane;
/// [`FoldRefusal::NotFinite`].
pub fn flat_frame(
    chart: &FaceChart,
    placement: &Rigid2,
    mirrored: bool,
    at: f64,
) -> Result<Frame, FoldRefusal> {
    if !matches!(chart.surface(), Surface::Plane(_)) {
        return Err(FoldRefusal::NotExactClass);
    }
    let o = fold_point(chart, placement, mirrored, Point2::ORIGIN, at)?;
    let px = fold_point(chart, placement, mirrored, Point2::new(1.0, 0.0), at)?;
    let py = fold_point(chart, placement, mirrored, Point2::new(0.0, 1.0), at)?;
    // The chart is an isometry and the placement rigid: both differences are unit and square to
    // rounding.
    let (x, y) = (px - o, py - o);
    Frame::new(o, x.cross(y), x).ok_or(FoldRefusal::NotFinite)
}

/// The loops of a flat region (outer counter-clockwise in the flat) on a cylinder chart, placed
/// by `placement` and `mirrored` or not, folded onto the cylinder at depth `at`: each edge a
/// ruling or a parallel within half the `tolerance` (the convention of an exact pcurve), or
/// else the bend's certified fit of its helix within half of it ([`ChartBend`]), and each join
/// within half of it in space.
///
/// # Errors
/// [`FoldRefusal::NotFinite`], [`FoldRefusal::NoLoops`], [`FoldRefusal::NeutralRadius`],
/// [`FoldRefusal::VertexGap`], [`FoldRefusal::EdgeNoLength`]; [`FoldRefusal::NoExactImage`]
/// for a surface that is no cylinder, a segment that is no line, or a region round the whole
/// cylinder; [`FoldRefusal::Helix`] where a helix's fit does not come within half the
/// tolerance (its budget or stop among them). A mirrored loop's edges are counted in its
/// reversed order.
#[allow(clippy::too_many_arguments)]
pub fn fold_face(
    chart: &FaceChart,
    placement: &Rigid2,
    mirrored: bool,
    loops: &[Vec<Segment>],
    at: f64,
    tolerance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FoldedFace, FoldRefusal> {
    if !(at.is_finite() && tolerance.is_finite() && tolerance > 0.0) {
        return Err(FoldRefusal::NotFinite);
    }
    if loops.is_empty() || loops.iter().any(Vec::is_empty) {
        return Err(FoldRefusal::NoLoops);
    }
    let Surface::Cylinder(cylinder) = chart.surface() else {
        return Err(FoldRefusal::NoExactImage);
    };
    let (radius, sense) = (cylinder.radius().mm(), cylinder.sense().sign());
    // The chart's neutral radius, as `FaceChart::of` takes it (proved above 0 there).
    let neutral = radius + sense * chart.depth();
    let r_at = radius + sense * at;
    if r_at.is_nan() || r_at <= 0.0 {
        return Err(FoldRefusal::NeutralRadius { radius: r_at });
    }
    let folded = Cylinder::new(*cylinder.frame(), Length::from_mm(r_at), cylinder.sense())
        .map_err(|_| FoldRefusal::NeutralRadius { radius: r_at })?;
    let frame = cylinder.frame();
    let (o, x, y) = (frame.origin(), *frame.x(), *frame.y());
    let z = *frame.z() * sense;
    // The chart's angle and height of a chart point, as the pin's `param`.
    let angle_height = |p: Point2| (p.x / neutral, p.y);
    let lift = |(phi, v): (f64, f64)| {
        let (s, c) = fmath::sin_cos(phi);
        o + z * v + (x * c + y * s) * r_at
    };
    let inv = placement.inverse();
    // The chart's own lines; a mirrored flat's loops reversed, to wind as the unmirrored do.
    let chart_loops: Vec<Vec<[Point2; 2]>> = loops
        .iter()
        .map(|segs| {
            let to_chart = |s: &Segment| {
                let Segment::Line { start, end } = *s else {
                    return None;
                };
                let (a, b) = (
                    mirror(inv.point(start), mirrored),
                    mirror(inv.point(end), mirrored),
                );
                Some(if mirrored { [b, a] } else { [a, b] })
            };
            let mapped: Option<Vec<[Point2; 2]>> = if mirrored {
                segs.iter().rev().map(to_chart).collect()
            } else {
                segs.iter().map(to_chart).collect()
            };
            mapped.ok_or(FoldRefusal::NoExactImage)
        })
        .collect::<Result<_, _>>()?;
    for p in chart_loops.iter().flatten().flatten() {
        if !(p.x.is_finite() && p.y.is_finite()) {
            return Err(FoldRefusal::NotFinite);
        }
    }
    let half = tolerance / 2.0;
    // The angle's division, the difference, the product with `r_at` and the comparison's
    // halving.
    let g = 1.0 + gamma(4);
    // A join's: the division, the difference, the product with `r_at`, the sum and the halving.
    let g_join = 1.0 + gamma(5);

    let mut vertices: Vec<Point3> = Vec::new();
    let mut edges: Vec<FoldedEdge> = Vec::new();
    let mut out_loops: Vec<Vec<usize>> = Vec::new();
    let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (li, segs) in chart_loops.iter().enumerate() {
        let n = segs.len();
        let base = vertices.len();
        let mut list: Vec<usize> = Vec::new();
        for (i, &[a, b]) in segs.iter().enumerate() {
            let next = if i + 1 < n { i + 1 } else { 0 };
            let a_next = segs.get(next).map_or(a, |s| s[0]);
            let (ua, va) = angle_height(a);
            let (ub, vb) = angle_height(b);
            // The edge ends at `lift(b)`, the next starts at `lift(a_next)`: their distance on
            // the cylinder of `r_at` is at most the arc plus the height between them.
            let (un, vn) = angle_height(a_next);
            let gap = (r_at * (ub - un).abs() + (vb - vn).abs()) * g_join;
            if gap.is_nan() || gap > half {
                return Err(FoldRefusal::VertexGap {
                    loop_index: li,
                    edge: next,
                    gap,
                });
            }
            let (du, dv) = (ub - ua, vb - va);
            let start = lift((ua, va));
            let end = lift((ub, vb));
            vertices.push(start);
            u_lo = u_lo.min(ua);
            u_hi = u_hi.max(ua);
            v_lo = v_lo.min(va);
            v_hi = v_hi.max(va);
            let (s, e) = (base + i, base + next);
            let edge = if du == 0.0 && dv == 0.0 {
                return Err(FoldRefusal::EdgeNoLength);
            } else if r_at * du.abs() * g <= half {
                FoldedEdge {
                    curve: Curve::Line(
                        Line::through(start, end).map_err(|_| FoldRefusal::EdgeNoLength)?,
                    ),
                    interval: [0.0, 1.0],
                    vertices: [s, e],
                    forward: true,
                    bound: r_at * du.abs() * g,
                }
            } else if dv.abs() * g <= half && du.abs() < TAU {
                let forward = ub > ua;
                // The parallel at height `va`, its angle from the frame's x toward its y.
                let centre = Frame::new(o + z * va, *frame.z(), x).ok_or(FoldRefusal::NotFinite)?;
                let circle = Circle::new(centre, Length::from_mm(r_at), Sense::Forward)
                    .map_err(|_| FoldRefusal::NeutralRadius { radius: r_at })?;
                FoldedEdge {
                    curve: Curve::Circle(circle),
                    interval: [ua.min(ub), ua.max(ub)],
                    // A record edge's vertices stand at its interval's min and max.
                    vertices: if forward { [s, e] } else { [e, s] },
                    forward,
                    bound: dv.abs() * g,
                }
            } else if du.abs() < TAU {
                let mid = ChartBend::mid_for(ua.min(ub), ua.max(ub));
                let fold = ChartBend::new(cylinder, neutral, r_at, mid)?;
                let line = Line::through(fold.local(a), fold.local(b))
                    .map_err(|_| FoldRefusal::EdgeNoLength)?;
                let span = Extent1d::new(0.0, 1.0).ok_or(FoldRefusal::NotFinite)?;
                let fit = match fold
                    .map
                    .image_curve(&Curve::Line(line), span, half, budget, stop)
                {
                    Ok(CurveImage::Fitted(fit)) => fit,
                    Ok(_) => return Err(FoldRefusal::NoExactImage),
                    Err(e) => return Err(FoldRefusal::Helix(e)),
                };
                FoldedEdge {
                    curve: fit.curve,
                    interval: [fit.over.min(), fit.over.max()],
                    vertices: [s, e],
                    forward: true,
                    bound: fit.bound,
                }
            } else {
                return Err(FoldRefusal::NoExactImage);
            };
            list.push(edges.len());
            edges.push(edge);
        }
        out_loops.push(list);
    }
    if u_hi - u_lo >= TAU {
        return Err(FoldRefusal::NoExactImage);
    }
    let arcs = folded.arcs();
    Ok(FoldedFace {
        surface: Surface::Cylinder(folded),
        domain: [[arcs.parameter(u_lo), arcs.parameter(u_hi)], [v_lo, v_hi]],
        vertices,
        edges,
        loops: out_loops,
        forward: !mirrored,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_PI_2, PI};
    use scx_surface::Plane;

    /// The pin's bend: a cylinder of radius 5 about the axis through (0, 20, 5) along -y, its
    /// frame's x along -z and its y along x.
    fn bend() -> Surface {
        let frame = Frame::new(
            Point3::new(0.0, 20.0, 5.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap())
    }

    fn rect(x1: f64, y1: f64) -> Vec<Segment> {
        let p = [
            Point2::new(0.0, 0.0),
            Point2::new(x1, 0.0),
            Point2::new(x1, y1),
            Point2::new(0.0, y1),
        ];
        (0..4)
            .map(|i| Segment::Line {
                start: p[i],
                end: p[(i + 1) % 4],
            })
            .collect()
    }

    fn near(a: Point3, b: [f64; 3]) -> bool {
        (a.x - b[0]).abs() <= 1e-12 && (a.y - b[1]).abs() <= 1e-12 && (a.z - b[2]).abs() <= 1e-12
    }

    fn quarter(chart: &FaceChart, at: f64, mirrored: bool) -> Result<FoldedFace, FoldRefusal> {
        fold_face(
            chart,
            &Rigid2::IDENTITY,
            mirrored,
            &[rect(5.5 * FRAC_PI_2, 20.0)],
            at,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// A flat rectangle of the neutral width folds onto a quarter cylinder: two parallels, two
    /// rulings.
    #[test]
    fn a_flat_rectangle_folds_onto_a_quarter_cylinder() {
        let chart = FaceChart::of(&bend(), 0.5).unwrap();
        let f = quarter(&chart, 0.0, false).unwrap();
        assert_eq!(f.surface, bend());
        let Surface::Cylinder(c) = &f.surface else {
            panic!()
        };
        let d = f.domain;
        assert!(d[0][0].abs() <= 1e-12 && (c.arcs().angle(d[0][1]) - FRAC_PI_2).abs() <= 1e-12);
        assert!(d[1][0].abs() <= 1e-12 && (d[1][1] - 20.0).abs() <= 1e-12);
        assert_eq!(f.loops, vec![vec![0, 1, 2, 3]]);
        let want = [
            [0.0, 20.0, 0.0],
            [5.0, 20.0, 5.0],
            [5.0, 0.0, 5.0],
            [0.0, 0.0, 0.0],
        ];
        assert_eq!(f.vertices.len(), 4);
        for (v, w) in f.vertices.iter().zip(want) {
            assert!(near(*v, w), "{v:?} {w:?}");
        }
        let e = &f.edges;
        match &e[0].curve {
            Curve::Circle(c) => assert_eq!(c.radius().mm(), 5.0),
            c => panic!("{c:?}"),
        }
        assert!(e[0].forward && e[0].vertices == [0, 1]);
        assert!(e[0].interval[0].abs() <= 1e-12 && (e[0].interval[1] - FRAC_PI_2).abs() <= 1e-12);
        assert!(matches!(e[1].curve, Curve::Line(_)) && e[1].vertices == [1, 2]);
        match &e[2].curve {
            Curve::Circle(c) => assert!(near(c.frame().origin(), [0.0, 0.0, 5.0])),
            c => panic!("{c:?}"),
        }
        assert!(!e[2].forward && e[2].vertices == [3, 2]);
        assert!(matches!(e[3].curve, Curve::Line(_)) && e[3].vertices == [3, 0]);
        assert!(e.iter().all(|e| e.bound <= 1e-12));
        // Each circle edge's ends are its vertices.
        for e in e {
            let Curve::Circle(c) = &e.curve else { continue };
            for (t, v) in e.interval.iter().zip(e.vertices) {
                let p = c.point(*t);
                assert!((p - f.vertices[v]).length() <= 1e-12, "{p:?}");
            }
        }
    }

    /// A fold at a depth lies on the coaxial cylinder of radius R + at; a depth to the axis is
    /// refused.
    #[test]
    fn a_fold_at_a_depth_is_the_coaxial_cylinder() {
        let chart = FaceChart::of(&bend(), 0.5).unwrap();
        let f = quarter(&chart, 1.0, false).unwrap();
        assert!(matches!(&f.surface, Surface::Cylinder(c) if c.radius().mm() == 6.0));
        assert!(near(f.vertices[1], [6.0, 20.0, 5.0]));
        assert_eq!(
            quarter(&chart, -5.0, false),
            Err(FoldRefusal::NeutralRadius { radius: 0.0 })
        );
    }

    /// A flat placed by a motion folds where the motion puts it.
    #[test]
    fn a_placed_flat_folds_where_its_placement_puts_it() {
        let chart = FaceChart::of(&bend(), 0.5).unwrap();
        let pl = Rigid2::IDENTITY.shifted(Vec2::new(30.0, 0.0));
        let l: Vec<Segment> = rect(5.5 * FRAC_PI_2, 20.0)
            .iter()
            .map(|s| match *s {
                Segment::Line { start, end } => Segment::Line {
                    start: pl.point(start),
                    end: pl.point(end),
                },
                _ => unreachable!(),
            })
            .collect();
        let f = fold_face(
            &chart,
            &pl,
            false,
            &[l],
            0.0,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let want = [
            [0.0, 20.0, 0.0],
            [5.0, 20.0, 5.0],
            [5.0, 0.0, 5.0],
            [0.0, 0.0, 0.0],
        ];
        for (v, w) in f.vertices.iter().zip(want) {
            assert!(near(*v, w), "{v:?} {w:?}");
        }
        let p = fold_point(&chart, &pl, false, Point2::new(30.0, 0.0), 0.0).unwrap();
        assert!(near(p, [0.0, 20.0, 0.0]));
    }

    /// A slanted line across half the bend (angle pi, rise 12 on the neutral radius 5.5)
    /// folds at depths 0, 0.5 and 1 to the helix of radius `5 + at` about the bend's axis,
    /// `o + z 12 t + (x cos(pi (1 - t)) + y sin(pi (1 - t))) (5 + at)`: the edge is a certified
    /// fit within half the tolerance of it, its ends the triangle's corners.
    #[test]
    fn a_slanted_line_folds_to_its_helix_within_half_the_tolerance() {
        let chart = FaceChart::of(&bend(), 0.5).unwrap();
        let Surface::Cylinder(c) = bend() else {
            unreachable!()
        };
        let (o, x, y, z) = (
            c.frame().origin(),
            c.frame().x().as_vec(),
            c.frame().y().as_vec(),
            c.frame().z().as_vec(),
        );
        let w = 5.5 * PI;
        let line = |a: (f64, f64), b: (f64, f64)| Segment::Line {
            start: Point2::new(a.0, a.1),
            end: Point2::new(b.0, b.1),
        };
        let tri = vec![
            line((0.0, 0.0), (w, 0.0)),
            line((w, 0.0), (0.0, 12.0)),
            line((0.0, 12.0), (0.0, 0.0)),
        ];
        let tol = 1e-6;
        for at in [0.0, 0.5, 1.0] {
            let r = 5.0 + at;
            let helix = |t: f64| {
                let (sn, cs) = fmath::sin_cos(PI * (1.0 - t));
                o + z * (12.0 * t) + (x * cs + y * sn) * r
            };
            let f = fold_face(
                &chart,
                &Rigid2::IDENTITY,
                false,
                core::slice::from_ref(&tri),
                at,
                tol,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(matches!(f.edges[0].curve, Curve::Circle(_)));
            assert!(matches!(f.edges[2].curve, Curve::Line(_)));
            let e = &f.edges[1];
            assert!(matches!(e.curve, Curve::Nurbs(_)), "{:?}", e.curve);
            assert!(e.bound <= tol / 2.0, "at {at}: {}", e.bound);
            assert_eq!(e.interval, [0.0, 1.0]);
            // the closed form's own rounding, for a point of size 25
            let slack = 1e-13;
            for k in 0..=1000 {
                let t = f64::from(k) / 1000.0;
                let off = e.curve.point(t).distance(helix(t));
                assert!(
                    off <= e.bound + slack,
                    "at {at}, t {t}: {off} > {}",
                    e.bound
                );
            }
            assert!(f.vertices[1].distance(helix(0.0)) <= slack);
            assert!(f.vertices[2].distance(helix(1.0)) <= slack);
        }
    }

    /// An arc and a plane chart are not folded here.
    #[test]
    fn an_arc_and_a_plane_chart_are_refused() {
        let chart = FaceChart::of(&bend(), 0.5).unwrap();
        let id = Rigid2::IDENTITY;
        let circle = Segment::circle(Point2::ORIGIN, 1.0, Sense::Forward);
        assert_eq!(
            fold_face(
                &chart,
                &id,
                false,
                &[vec![circle]],
                0.0,
                1e-6,
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(FoldRefusal::NoExactImage)
        );
        let pc = FaceChart::of(&Surface::Plane(Plane::new(Frame::WORLD)), 0.0).unwrap();
        assert_eq!(
            fold_face(
                &pc,
                &id,
                false,
                &[rect(1.0, 1.0)],
                0.0,
                1e-6,
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(FoldRefusal::NoExactImage)
        );
    }

    /// A plane's flat frame is its frame in space at the depth; a cylinder has none.
    #[test]
    fn a_planes_flat_frame_is_its_frame_in_space() {
        let frame = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let chart = FaceChart::of(&Surface::Plane(Plane::new(frame)), 0.0).unwrap();
        let f = flat_frame(&chart, &Rigid2::IDENTITY, false, 0.5).unwrap();
        assert!(near(f.origin(), [1.5, 2.0, 3.0]));
        assert!(near(f.x().to_point(), [0.0, 1.0, 0.0]));
        assert!(near(f.y().to_point(), [0.0, 0.0, 1.0]));
        let turned = Rigid2::new(FRAC_PI_2, Vec2::ZERO).unwrap();
        let f = flat_frame(&chart, &turned, false, 0.5).unwrap();
        assert!(near(f.x().to_point(), [0.0, 0.0, -1.0]));
        assert!(near(f.y().to_point(), [0.0, 1.0, 0.0]));
        let cyl = FaceChart::of(&bend(), 0.5).unwrap();
        assert_eq!(
            flat_frame(&cyl, &Rigid2::IDENTITY, false, 0.0),
            Err(FoldRefusal::NotExactClass)
        );
    }

    /// A loop whose last segment stops short of its first start is a vertex gap before edge 0.
    #[test]
    fn an_open_loop_is_a_vertex_gap() {
        let chart = FaceChart::of(&bend(), 0.5).unwrap();
        let mut l = rect(5.5 * FRAC_PI_2, 20.0);
        l[3] = Segment::Line {
            start: Point2::new(0.0, 20.0),
            end: Point2::new(0.0, 0.1),
        };
        assert!(matches!(
            fold_face(
                &chart,
                &Rigid2::IDENTITY,
                false,
                &[l],
                0.0,
                1e-6,
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(FoldRefusal::VertexGap {
                loop_index: 0,
                edge: 0,
                ..
            })
        ));
    }

    /// A join within half the tolerance in the flat of a thin neutral chart opens past it on
    /// the cylinder folded at another depth: the gap is measured in space.
    #[test]
    fn a_join_is_measured_on_the_folded_cylinder() {
        let chart = FaceChart::of(&bend(), -4.999).unwrap();
        let mut l = rect(0.001 * FRAC_PI_2, 1.0);
        l[0] = Segment::Line {
            start: Point2::new(2.5e-7, 0.0),
            end: Point2::new(0.001 * FRAC_PI_2, 0.0),
        };
        // 2.5e-7 in the flat is 2.5e-4 of angle, about 1.25e-3 on the cylinder of radius 5.
        let r = fold_face(
            &chart,
            &Rigid2::IDENTITY,
            false,
            &[l],
            0.0,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(r, Err(FoldRefusal::VertexGap { loop_index: 0, edge: 0, gap }) if gap > 1e-3),
            "{r:?}"
        );
    }

    /// A mirrored flat folds onto the chart's mirror image, its loop reversed to wind about the
    /// natural normal, the face used against that normal.
    #[test]
    fn a_mirrored_flat_folds_reversed_against_the_normal() {
        let chart = FaceChart::of(&bend(), 0.5).unwrap();
        let w = 5.5 * FRAC_PI_2;
        let f = quarter(&chart, 0.0, true).unwrap();
        assert!(!f.forward);
        let Surface::Cylinder(c) = &f.surface else {
            panic!()
        };
        let d = f.domain;
        assert!(d[0][0].abs() <= 1e-12 && (c.arcs().angle(d[0][1]) - FRAC_PI_2).abs() <= 1e-12);
        assert!((d[1][0] + 20.0).abs() <= 1e-12 && d[1][1].abs() <= 1e-12);
        let want = [
            [0.0, 20.0, 0.0],
            [0.0, 40.0, 0.0],
            [5.0, 40.0, 5.0],
            [5.0, 20.0, 5.0],
        ];
        assert_eq!(f.vertices.len(), 4);
        for (v, w) in f.vertices.iter().zip(want) {
            assert!(near(*v, w), "{v:?} {w:?}");
        }
        let p = fold_point(&chart, &Rigid2::IDENTITY, true, Point2::new(w, 20.0), 0.0).unwrap();
        assert!(near(p, [5.0, 40.0, 5.0]));
    }
}
