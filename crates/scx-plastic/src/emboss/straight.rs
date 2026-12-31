// Written for solidcorex. Apache-2.0.
//! An opening of a wall whose sides all run straight one way (PF9031): the way, and its section.
//!
//! A drilled hole goes on through raised text in its own direction, whatever holds its side: a stored
//! cylinder, the planes of a square hole, the flats and rounds of a slot, or a net. Thickened with the
//! wall its side would stand square to the wall instead, and on a round wall that flares: 31/30 of the
//! width over 1 mm on a radius of 30.
//!
//! That a side runs along the way is proved from its stored numbers ([`drift`]): an enclosure of how far it
//! leaves the way over the length it is carried on. One that is not proved within the resolution is not
//! straight. Nothing is recognized: a net goes on as its own profile swept, not as the cylinder it
//! may lie on.

use std::sync::Arc;

use core::f64::consts::TAU;

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::{Circle, Curve, CurveError, Line, Part as CurvePart};
use scx_make::loft::{LoftRules, loft_capped};
use scx_make::{MakeError, PatchSide, Span, extrude_arcs_joined};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Definition, Surface};

use super::opening::walk;

/// Edges one after another, each with the face across it and whether it is walked from its start.
pub(super) type Chain<'b> = Vec<(Edge<'b>, FaceId, bool)>;

/// One side of an opening's section, on the plane `z = 0` of its frame.
#[derive(Debug, Clone)]
enum Part {
    /// A plane's.
    Line([Point2; 2]),
    /// A cylinder's.
    Arc {
        centre: Point2,
        radius: f64,
        ends: [Point2; 2],
        sense: Sense,
    },
    /// A net's own profile.
    Net(Arc<NurbsCurve<3>>),
}

/// The section of an opening whose sides all run along `frame`'s z.
#[derive(Debug, Clone)]
pub(super) struct Section {
    /// Its origin is a point of the opening's rim.
    pub(super) frame: Frame,
    parts: Vec<Part>,
}

/// The ways the sides `by` of an opening could all run: those of the first that has any, else that of
/// the line in which two of its planes meet best. A flat net has two. They are only candidates ([`drift`]).
pub(super) fn ways(body: &Brep, by: &[FaceId]) -> Vec<Vec3> {
    let mut flats: Vec<Vec3> = Vec::new();
    let unit = |v: Vec3| v.normalized().map(Vec3::from);
    for f in by.iter().filter_map(|&f| body.face(f)) {
        match f.surface() {
            Surface::Cylinder(c) => return vec![c.frame().z().into()],
            Surface::Plane(p) => flats.push(p.frame().z().into()),
            Surface::Nurbs(n) => {
                return [ParamAxis::V, ParamAxis::U]
                    .into_iter()
                    .filter_map(|axis| unit(ruling(n, axis)?))
                    .collect();
            }
            Surface::Procedural(p) => match p.definition() {
                Definition::Extrusion(e) => return unit(e.along()).into_iter().collect(),
                _ => return Vec::new(),
            },
            _ => return Vec::new(),
        }
    }
    let first = flats.first().copied().unwrap_or(Vec3::Z);
    flats
        .iter()
        .map(|n| first.cross(*n))
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .and_then(unit)
        .into_iter()
        .collect()
}

/// A bound on how far lines along `a` and along `way` through one point part over `reach`.
pub(super) fn drift_of(a: Vec3, way: Vec3, reach: f64) -> Option<f64> {
    let bound = (aside(a, way) * Ivl::from(reach)).hi;
    bound.is_finite().then_some(bound)
}

/// A bound on how far the surface `s`, met anywhere on it and carried on by `reach` along `way`, leaves the
/// surface itself run on; `None` where it is not shown to be straight.
pub(super) fn drift(s: &Surface, way: Vec3, reach: f64) -> Option<f64> {
    let far = Ivl::from(reach);
    let bound = match s {
        Surface::Plane(p) => {
            let n = held(p.frame().z().into());
            (n.dot(held(way)) * far / (n.norm() * held(way).norm())).mag()
        }
        Surface::Cylinder(c) => (aside(c.frame().z().into(), way) * far).hi,
        Surface::Nurbs(n) => [ParamAxis::V, ParamAxis::U]
            .into_iter()
            .filter_map(|axis| spread(n, axis, way, reach))
            .min_by(f64::total_cmp)?,
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => (aside(e.along(), way) * far).hi,
            _ => return None,
        },
        _ => return None,
    };
    bound.is_finite().then_some(bound)
}

/// Whether `s` is ruled by lines that leave a flat wall of normal `n`: over `reach` one rises more than `zone`.
/// The side of a rounded edge is not: it is ruled along the wall, or not at all.
///
/// A net is read only where it has two controls along the ruling, and by its first row: one of a higher degree there is
/// not seen to leave the wall, though it may (PF9381).
pub(super) fn leaves(s: &Surface, n: Vec3, reach: f64, zone: f64) -> bool {
    let rises = |v: Vec3| v.dot(n).abs() * reach > zone * v.length();
    match s {
        Surface::Plane(p) => n.cross(p.frame().z().into()).length() * reach > zone,
        Surface::Cylinder(c) => rises(c.frame().z().into()),
        Surface::Cone(c) => rises(c.frame().z().into()),
        Surface::Nurbs(net) => [ParamAxis::V, ParamAxis::U]
            .into_iter()
            .filter(|&axis| counts(net, axis).0 == 2)
            .filter_map(|axis| ruling(net, axis))
            .any(rises),
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => rises(e.along()),
            _ => false,
        },
        _ => false,
    }
}

fn held(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The sine of the angle between `v` and `way`.
fn aside(v: Vec3, way: Vec3) -> Ivl {
    held(v).cross(held(way)).norm() / (held(v).norm() * held(way).norm())
}

/// `net`'s control point `at` along `axis` and `row` across it, and its weight. The surface is made of the stored
/// numerators, so the point is enclosed from those.
fn control(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    at: usize,
    row: usize,
) -> Option<(Vec3<Ivl>, f64)> {
    let (i, j) = match axis {
        ParamAxis::U => (at, row),
        ParamAxis::V => (row, at),
    };
    let (Some(over), Some(weights)) = (net.weighted_points(), net.weights()) else {
        let [x, y, z] = *net.points().get(i, j)?;
        return Some((held(Vec3::new(x, y, z)), 1.0));
    };
    let ([x, y, z], w) = (*over.get(i, j)?, *weights.get(i, j)?);
    Some((held(Vec3::new(x, y, z)).map(|c| c / Ivl::from(w)), w))
}

/// How many control points `net` has along `axis` and across it.
fn counts(net: &NurbsSurface<3>, axis: ParamAxis) -> (usize, usize) {
    let (rows, cols) = (net.points().nrows(), net.points().ncols());
    match axis {
        ParamAxis::U => (rows, cols),
        ParamAxis::V => (cols, rows),
    }
}

/// From the first control point of `net`'s first row along `axis` to its last.
fn ruling(net: &NurbsSurface<3>, axis: ParamAxis) -> Option<Vec3> {
    let (long, _) = counts(net, axis);
    let step = control(net, axis, long.checked_sub(1)?, 0)?.0 - control(net, axis, 0, 0)?.0;
    Some(step.map(Ivl::mid))
}

/// The weights a side is read with: past these a numerator can lose its last places.
const WEIGHTS: core::ops::RangeInclusive<f64> = 1e-30..=1e30;

/// A bound on how far `net`, carried on by `reach` along `way`, leaves the sweep along `way` of any one of its own
/// lines across `axis`. `None` where a row along `axis` has two weights or does not run on.
///
/// With one weight along each row, the net at a point is a mean of its rows' control points in which the
/// place along `axis` only chooses among a row's own. So seen along `way` two points at one place across lie
/// within twice the most by which a control point leaves its row's first. Past its end the net has no points:
/// there the way itself is off by no more than that same distance over the length of the shortest row.
fn spread(net: &NurbsSurface<3>, axis: ParamAxis, way: Vec3, reach: f64) -> Option<f64> {
    let (long, rows) = counts(net, axis);
    let along = held(way);
    let mut most = 0.0_f64;
    let mut shortest = f64::INFINITY;
    for row in 0..rows {
        let (first, weight) = control(net, axis, 0, row)?;
        if !WEIGHTS.contains(&weight) {
            return None;
        }
        for at in 1..long {
            let (p, w) = control(net, axis, at, row)?;
            if w != weight {
                return None;
            }
            let step = p - first;
            most = most.max((step.cross(along).norm() / along.norm()).hi);
            if at + 1 == long {
                let run = step.dot(along) / along.norm();
                shortest = shortest.min(run.lo.max(-run.hi));
            }
        }
    }
    let most = Ivl::from(most);
    let bound = (most * Ivl::from(2.0) + most * Ivl::from(reach) / Ivl::from(shortest)).hi;
    (shortest > 0.0 && bound.is_finite()).then_some(bound)
}

impl Section {
    /// The section across `way` of the opening the closed run of edges `rim` goes round, `by` the face of the
    /// opening's side at an edge, its frame's x along `x`. `None` where a side's image is not read.
    pub(super) fn of(
        body: &Brep,
        rim: &[(EdgeId, FaceId)],
        (way, x): (Vec3, Vec3),
        zone: f64,
    ) -> Option<Self> {
        let first = body.edge(rim.first()?.0)?;
        let frame = Frame::new(first.start().point(), way, x)?;
        let mut parts = Vec::new();
        for (e, by, ahead) in walk(body, rim)? {
            parts.extend(images(body, e, by, ahead, &frame, zone)?);
        }
        Some(Self { frame, parts })
    }

    /// The section across `way` of an opening that runs out through the wall's ends: each of `chains` a stretch
    /// of its rim from one end to another, and between them it is closed past the ends, by the step to there
    /// from the chain's last point.
    pub(super) fn open(
        body: &Brep,
        chains: &[(Chain<'_>, Vec3)],
        (way, x): (Vec3, Vec3),
        zone: f64,
    ) -> Option<Self> {
        let ends = |&(e, _, ahead): &(Edge<'_>, FaceId, bool)| {
            let (a, b) = (e.start().point(), e.end().point());
            if ahead { [a, b] } else { [b, a] }
        };
        let frame = Frame::new(ends(chains.first()?.0.first()?)[0], way, x)?;
        let (x, y) = (Vec3::from(frame.x()), Vec3::from(frame.y()));
        let flat = |p: Point3| {
            let w = p - frame.origin();
            Point2::new(w.dot(x), w.dot(y))
        };
        let mut parts = Vec::new();
        for (k, (chain, past)) in chains.iter().enumerate() {
            for &(e, by, ahead) in chain {
                parts.extend(images(body, e, by, ahead, &frame, zone)?);
            }
            let (next, _) = chains.get((k + 1) % chains.len())?;
            let (from, to) = (ends(chain.last()?)[1], ends(next.first()?)[0]);
            let corners = [from, from + *past, to + *past, to].map(flat);
            parts.extend(corners.windows(2).filter_map(|w| match w {
                [a, b] => Some(Part::Line([*a, *b])),
                _ => None,
            }));
        }
        Some(Self { frame, parts })
    }

    /// The least and greatest x and y of it, or a little past them.
    pub(super) fn extent(&self) -> [[f64; 2]; 2] {
        let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        let mut take = |x: f64, y: f64| {
            for (o, v) in out.iter_mut().zip([x, y]) {
                *o = [o[0].min(v), o[1].max(v)];
            }
        };
        for part in &self.parts {
            match part {
                Part::Line(ends) => {
                    for p in ends {
                        take(p.x, p.y);
                    }
                }
                Part::Arc {
                    centre,
                    radius,
                    ends,
                    sense,
                } => {
                    for p in ends {
                        take(p.x, p.y);
                    }
                    let (from, turn) = turned(*centre, *ends, *sense);
                    for quarter in 0..4_u8 {
                        let a = f64::from(quarter) * 0.25 * TAU;
                        if (a - from).rem_euclid(TAU) <= turn {
                            let (s, c) = fmath::sin_cos(a);
                            take(centre.x + radius * c, centre.y + radius * s);
                        }
                    }
                }
                // a curve lies in its control points' hull
                Part::Net(c) => {
                    for p in c.points() {
                        take(p[0], p[1]);
                    }
                }
            }
        }
        out
    }

    /// The solid it sweeps along the way, from `lo` to `hi` from its plane. With a net among its sides it is
    /// lofted straight between its curves at the two ends, so that a net's side is that net's profile
    /// swept: a region would read it as an arc where it lies within the resolution of one.
    pub(super) fn swept(&self, lo: f64, hi: f64, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
        if let Some(segments) = self.segments() {
            let region = Region::new(segments, Vec::new(), cx.doc.resolution())?;
            let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
            return Ok(extrude_arcs_joined(&region, &[], &self.frame, span, cx)?.body);
        }
        let ends = [self.sides(lo)?, self.sides(hi)?];
        Ok(loft_capped(&ends, 1, LoftRules::as_saved(), cx)?.body)
    }

    /// Its segments, where it has no net.
    fn segments(&self) -> Option<Vec<Segment>> {
        self.parts
            .iter()
            .map(|p| match p {
                Part::Line([a, b]) => Some(Segment::line(*a, *b)),
                Part::Arc {
                    centre,
                    radius,
                    ends: [a, b],
                    sense,
                } if a == b => Segment::circle_seamed_at(*centre, *radius, *a, *sense),
                Part::Arc {
                    centre,
                    ends: [a, b],
                    sense,
                    ..
                } => Some(Segment::arc(*centre, *a, *b, *sense)),
                Part::Net(_) => None,
            })
            .collect()
    }

    /// Its curves in space, `up` along the way from its plane.
    fn sides(&self, up: f64) -> Result<Vec<PatchSide>, MakeError> {
        let f = &self.frame;
        let (x, y, z) = (Vec3::from(f.x()), Vec3::from(f.y()), Vec3::from(f.z()));
        let base = f.origin() + z * up;
        let place = |p: Point2| base + x * p.x + y * p.y;
        let flat = || CurveError::NotFinite(CurvePart::Origin);
        let over = |to: f64| Extent1d::new(0.0, to).ok_or_else(flat);
        let side = |p: &Part| -> Result<PatchSide, CurveError> {
            Ok(match p {
                Part::Line([a, b]) => {
                    let (a, b) = (place(*a), place(*b));
                    PatchSide::new(Curve::Line(Line::new(a, b - a)?), over(1.0)?)
                }
                Part::Arc {
                    centre,
                    radius,
                    ends,
                    sense,
                } => {
                    let (_, turn) = turned(*centre, *ends, *sense);
                    let to = place(ends[0]) - place(*centre);
                    let on = Frame::new(place(*centre), z * sense.sign(), to).ok_or_else(flat)?;
                    let c = Circle::new(on, Length::from_mm(*radius), Sense::Forward)?;
                    PatchSide::new(Curve::Circle(c), over(turn)?)
                }
                Part::Net(c) => {
                    let points = c.points().iter().map(|p| {
                        let q = place(Point2::new(p[0], p[1]));
                        [q.x, q.y, q.z]
                    });
                    let weights = c.weights().map(<[f64]>::to_vec);
                    let c = NurbsCurve::new(c.knot_vector().clone(), points.collect(), weights)
                        .map_err(CurveError::Nurbs)?;
                    let over = c.domain();
                    PatchSide::new(Curve::Nurbs(Arc::new(c)), over)
                }
            })
        };
        self.parts
            .iter()
            .map(|p| side(p).map_err(MakeError::from))
            .collect()
    }
}

/// The angle an arc's least angle is at and the turn it takes the way of its sense: all round where its
/// ends are one point.
fn turned(centre: Point2, [a, b]: [Point2; 2], sense: Sense) -> (f64, f64) {
    if a == b {
        return (0.0, TAU);
    }
    let angle = |p: Point2| fmath::atan2(p.y - centre.y, p.x - centre.x);
    let turn = ((angle(b) - angle(a)) * sense.sign()).rem_euclid(TAU);
    match sense {
        Sense::Forward => (angle(a), turn),
        Sense::Reversed => (angle(b), turn),
    }
}

/// The image across `frame`'s z of the side `by` of an opening along the edge `e` of its rim, from the
/// edge's start (`ahead`) or its end.
fn images(
    body: &Brep,
    e: Edge<'_>,
    by: FaceId,
    ahead: bool,
    frame: &Frame,
    zone: f64,
) -> Option<Vec<Part>> {
    let (x, y) = (Vec3::from(frame.x()), Vec3::from(frame.y()));
    let flat = |p: Point3| {
        let w = p - frame.origin();
        Point2::new(w.dot(x), w.dot(y))
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Some(Vec::new());
    };
    let mut ends = [flat(e.start().point()), flat(e.end().point())];
    if !ahead {
        ends.reverse();
    }
    let surface = body.face(by)?.surface();
    match surface {
        Surface::Plane(_) => return Some(vec![Part::Line(ends)]),
        Surface::Cylinder(c) => {
            // the point of its axis beside the edge: over a long way back to its origin a lean would tell
            let (o, a) = (c.frame().origin(), Vec3::from(c.frame().z()));
            let centre = flat(o + a * (e.start().point() - o).dot(a));
            let through = flat(curve.point(0.5 * (interval.min() + interval.max())));
            // counter-clockwise from the first end, whichever of the middle and the other end comes first
            let to = |p: Point2| turned(centre, [ends[0], p], Sense::Forward).1;
            let sense = if to(through) <= to(ends[1]) {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            return Some(vec![Part::Arc {
                centre,
                radius: c.radius().mm(),
                ends,
                sense,
            }]);
        }
        _ => {}
    }
    // How the side's own parameters run along the edge.
    let mut uses = e.uses().filter(|u| u.face().id() == by);
    let (Some(on), None) = (uses.next(), uses.next()) else {
        return None;
    };
    let UseGeom::Pcurve { curve, interval } = &on.record().geom else {
        return None;
    };
    let uv = [interval.min(), interval.max()].map(|t| curve.point(t));
    let way = Vec3::from(frame.z());
    let axis = match surface {
        Surface::Nurbs(n) => {
            [ParamAxis::V, ParamAxis::U]
                .into_iter()
                .filter_map(|axis| Some((spread(n, axis, way, 1.0)?, axis)))
                .min_by(|a, b| a.0.total_cmp(&b.0))?
                .1
        }
        _ => ParamAxis::V,
    };
    let [across, along]: [fn(Point2) -> f64; 2] = match axis {
        ParamAxis::V => [|p| p.x, |p| p.y],
        ParamAxis::U => [|p| p.y, |p| p.x],
    };
    let (d_across, d_along) = match (axis, surface.domain()) {
        (ParamAxis::V, d) => (d.u, d.v),
        (ParamAxis::U, d) => (d.v, d.u),
    };
    let long = match d_along {
        ParamDomain::Bounded(d) => d,
        _ => Extent1d::new(along(uv[0]), along(uv[0]) + 1.0)?,
    };
    let (from, to) = (across(uv[0]), across(uv[1]));
    // The side's profile over `over`, on the frame's plane.
    let profile = |over: Extent1d| -> Option<NurbsCurve<3>> {
        let box_ = match axis {
            ParamAxis::V => Extent2d::from_intervals(over, long),
            ParamAxis::U => Extent2d::from_intervals(long, over),
        };
        let net = surface.to_nurbs(&box_).ok()?;
        let end = match axis {
            ParamAxis::V => net.domain().y_min(),
            ParamAxis::U => net.domain().x_min(),
        };
        let line = net.iso(axis, end).ok()?;
        let laid = line.points().iter().map(|p| {
            let q = flat(Point3::new(p[0], p[1], p[2]));
            [q.x, q.y, 0.0]
        });
        let weights = line.weights().map(<[f64]>::to_vec);
        NurbsCurve::new(line.knot_vector().clone(), laid.collect(), weights).ok()
    };
    // Whether a piece of it is all within the resolution of its first point: the curve lies in the hull of
    // its control points.
    let scrap = |c: &NurbsCurve<3>| {
        let mut at = c.points().iter().map(|p| Point2::new(p[0], p[1]));
        at.next()
            .is_none_or(|first| at.all(|p| p.distance(first) <= zone))
    };
    // An end just off a knot of the net is that knot, where all of the piece between is a scrap: it would be
    // a side of no length.
    let at_knot = |t: f64| {
        let Surface::Nurbs(n) = surface else {
            return t;
        };
        let knots = n.knots(match axis {
            ParamAxis::V => ParamAxis::U,
            ParamAxis::U => ParamAxis::V,
        });
        let near = knots
            .iter()
            .copied()
            .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()));
        near.filter(|&k| {
            k != t
                && Extent1d::new(k.min(t), k.max(t))
                    .and_then(profile)
                    .is_some_and(|c| scrap(&c))
        })
        .unwrap_or(t)
    };
    let mut out = Vec::new();
    for over in within(d_across, from.min(to), from.max(to))? {
        let Some(over) =
            Extent1d::new(at_knot(over.min()), at_knot(over.max())).filter(|e| e.min() < e.max())
        else {
            continue;
        };
        let c = profile(over)?;
        if !scrap(&c) {
            out.push(c);
        }
    }
    // each piece runs up its parameter; the walk may run down it
    if (from > to) == ahead {
        out = out.iter().rev().map(NurbsCurve::reversed).collect();
    }
    Some(out.into_iter().map(|c| Part::Net(Arc::new(c))).collect())
}

/// `lo` to `hi` in pieces that lie in the domain `d`, those past a period's end taken back by it.
fn within(d: ParamDomain, lo: f64, hi: f64) -> Option<Vec<Extent1d>> {
    let (from, period) = match d {
        ParamDomain::Bounded(e) => {
            return Extent1d::new(lo.max(e.min()), hi.min(e.max())).map(|e| vec![e]);
        }
        ParamDomain::Periodic { period, base, .. } => (base, period),
        _ => return Extent1d::new(lo, hi).map(|e| vec![e]),
    };
    let lap = ((lo - from) / period).floor() * period;
    let (lo, hi) = (lo - lap, hi - lap);
    let end = from + period;
    if hi <= end {
        return Extent1d::new(lo, hi).map(|e| vec![e]);
    }
    let parts = [(lo, end), (from, (hi - period).min(lo))];
    let parts = parts.into_iter().filter(|(a, b)| a < b);
    parts.map(|(a, b)| Extent1d::new(a, b)).collect()
}
