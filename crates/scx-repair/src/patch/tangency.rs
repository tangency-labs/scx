// Written for solidcorex. Apache-2.0.
//! The tangent planes across an edge between a patch and its neighbour: sampled, then
//! proved by interval enclosures of both faces' normals over the edge's pcurves, as MK11
//! proves its inner joins.

use core::cmp::Ordering;

use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_make::{G1_ANGLE, Tangency};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::{KeptSide, Surface};

use crate::error::{RepairDefect, RepairError};

/// Stations sampled along the edge.
const STATIONS: usize = 9;
/// How many times a piece is halved before its enclosure is given up.
const MAX_DEPTH: u32 = 10;

/// One face's side of the edge.
struct Side<'a> {
    surface: &'a Surface,
    pcurve: &'a Curve2,
    /// The edge's interval and the sense its loop runs it in, for the side of a knot it is on.
    over: Extent1d,
    sense: Sense,
    /// `+1` or `-1`: the surface's normal turned to agree with the other face's across
    /// the edge (the faces use it in opposite senses when their normals agree).
    sign: f64,
    /// The exact NURBS image over the pcurve's box, `None` where it could not be made.
    net: Option<NurbsSurface<3>>,
}

/// The tangency across `edge` between `faces` (the patch's first); `None` for a collapsed
/// edge. Each sampled station is free; each enclosed piece, and each half of a piece the box
/// of a pcurve needed cut ([`uv_box`]), is one unit of `budget` and polls `stop`.
pub(super) fn across(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Tangency>, RepairError> {
    let defect = || RepairError::Defect(RepairDefect::Draft);
    let mut found: Vec<(&Surface, &Curve2, Extent1d, Sense)> = Vec::with_capacity(2);
    for f in faces {
        let face = body.face(f).ok_or_else(defect)?;
        let rec = face.record();
        let Some(u) = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .find(|u| u.edge == edge)
        else {
            return Err(defect());
        };
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Ok(None);
        };
        found.push((&rec.surface, curve, *interval, u.sense));
    }
    let [(s0, c0, interval, e0), (s1, c1, over1, e1)] = found.as_slice() else {
        return Err(defect());
    };
    let (t0, t1) = (interval.min(), interval.max());
    let sides = [
        Side::new(s0, (c0, *interval, *e0), 1.0, [t0, t1], budget, stop)?,
        Side::new(
            s1,
            (c1, *over1, *e1),
            if e0 == e1 { -1.0 } else { 1.0 },
            [t0, t1],
            budget,
            stop,
        )?,
    ];
    tangency(&sides, t0, t1, budget, stop).map(Some)
}

/// The angle between the two `sides` over the edge's `[t0, t1]`, sampled, then proved
/// ([`across`]).
fn tangency(
    sides: &[Side<'_>; 2],
    t0: f64,
    t1: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Tangency, RepairError> {
    let mut sampled = 0.0_f64;
    for k in 0..STATIONS {
        #[allow(clippy::cast_precision_loss)]
        let t = t0 + (t1 - t0) * (k as f64 / (STATIONS - 1) as f64);
        let (Some(p), Some(q)) = (sides[0].normal(t), sides[1].normal(t)) else {
            return Ok(Tangency::Unproven { sampled });
        };
        sampled = sampled.max(scx_num::fmath::atan2(p.cross(q).length(), p.dot(q)));
    }
    if sampled > G1_ANGLE {
        return Ok(Tangency::Unproven { sampled });
    }
    let mut pieces = pieces(t0, t1);
    let (mut proved, mut open) = (0.0_f64, false);
    while let Some((a, b, depth)) = pieces.pop() {
        step(budget, stop)?;
        let m = 0.5 * (a + b);
        match enclosed(sides, a, b) {
            Some(angle) if angle <= G1_ANGLE => proved = proved.max(angle),
            _ if depth < MAX_DEPTH && a < m && m < b => {
                pieces.push((m, b, depth + 1));
                pieces.push((a, m, depth + 1));
            }
            _ => open = true,
        }
    }
    Ok(if open {
        Tangency::Unproven { sampled }
    } else {
        Tangency::Within { angle: proved }
    })
}

/// One piece's work: a unit of `budget`, and `stop` polled.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), RepairError> {
    budget
        .charge(1)
        .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
    if stop.is_set() {
        return Err(RepairError::Cancelled);
    }
    Ok(())
}

impl<'a> Side<'a> {
    /// The side of `surface` along `pcurve` over `[t0, t1]`; an error only where the work ran
    /// out or was cancelled ([`uv_box`]).
    fn new(
        surface: &'a Surface,
        (pcurve, over, sense): (&'a Curve2, Extent1d, Sense),
        sign: f64,
        [t0, t1]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, RepairError> {
        let net = match surface {
            Surface::Nurbs(n) => Some((**n).clone()),
            s => uv_box(pcurve, t0, t1, budget, stop)?
                .and_then(|b| b.expanded(1e-9 * (1.0 + b.max_dimension())))
                .and_then(|b| s.to_nurbs(&b).ok()),
        };
        Ok(Self {
            surface,
            pcurve,
            over,
            sense,
            sign,
            net,
        })
    }

    /// The oriented unit normal at the edge's parameter `t`.
    fn normal(&self, t: f64) -> Option<Vec3> {
        let uv = self.pcurve.point(t);
        // The face's own side: where its partials are degenerate the station has no normal and
        // the tangency is unproven (PF1227: the side below was tried after it).
        let side = KeptSide::at(self.surface, self.pcurve, self.over, self.sense, t, 1).ok()?;
        Some(side.normal(self.surface, uv)? * self.sign)
    }

    /// The oriented normal `N = S_u x S_v` enclosed over the edge's `[a, b]`, with its
    /// rate `dN/dt` along the edge there where the surface is `C^1` over the piece's box
    /// (no knot line crossed below it: then `N(t)` is continuous along the edge and the
    /// rate bounds its change, the mean-value form [`enclosed`] reads); `None` where the
    /// normal cannot be enclosed, or where its sign against the sampled normal is not one.
    fn normal_over(&self, a: f64, b: f64) -> Option<(Vec3<Ivl>, Option<Vec3<Ivl>>)> {
        let net = self.net.as_ref()?;
        let jet = self.pcurve.enclose_jet_over(a, b);
        let uv = jet.point;
        let d = net.domain();
        let clamp = |x: Ivl, lo: f64, hi: f64| {
            let (l, h) = (x.lo.max(lo), x.hi.min(hi));
            (l <= h).then(|| Ivl::new(l, h))
        };
        let u = clamp(uv.x, d.min().x, d.max().x)?;
        let v = clamp(uv.y, d.min().y, d.max().y)?;
        let j = net.partials_over::<2>([u, v], 0, About::Middle).ok()?;
        let at = |i: usize, k: usize| j.get(i, k).map(Vec3::from_array);
        let (su, sv) = (at(1, 0)?, at(0, 1)?);
        let n = su.cross(sv);
        let s = self.normal(0.5 * (a + b))?;
        let along = n.dot(Vec3::new(Ivl::from(s.x), Ivl::from(s.y), Ivl::from(s.z)));
        let sign = if along.lo > 0.0 {
            1.0
        } else if along.hi < 0.0 {
            -1.0
        } else {
            return None;
        };
        let sign = Ivl::from(sign);
        // The rate where the uv box crosses no knot line below C^1: the surface's first
        // partials, so N, are continuous over it. Chosen from the knots before anything is
        // enclosed: not a fallback.
        let rate = (c1_over(net, ParamAxis::U, u) && c1_over(net, ParamAxis::V, v))
            .then(|| {
                let (suu, suv, svv) = (at(2, 0)?, at(1, 1)?, at(0, 2)?);
                let [du, dv] = [jet.d[0].x, jet.d[0].y];
                let d_su = suu.map(|c| c * du) + suv.map(|c| c * dv);
                let d_sv = suv.map(|c| c * du) + svv.map(|c| c * dv);
                Some((d_su.cross(sv) + su.cross(d_sv)).map(|c| c * sign))
            })
            .flatten();
        Some((n.map(|c| c * sign), rate))
    }

    /// The oriented normal `S_u x S_v` enclosed at the edge's `t`.
    fn normal_at(&self, t: f64) -> Option<Vec3<Ivl>> {
        let net = self.net.as_ref()?;
        let uv = self.pcurve.point_over(Ivl::from(t));
        let d = net.domain();
        let clamp = |x: Ivl, lo: f64, hi: f64| {
            let (l, h) = (x.lo.max(lo), x.hi.min(hi));
            (l <= h).then(|| Ivl::new(l, h))
        };
        let u = clamp(uv.x, d.min().x, d.max().x)?;
        let v = clamp(uv.y, d.min().y, d.max().y)?;
        let j = net.partials_over::<1>([u, v], 0, About::Middle).ok()?;
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let n = Vec3::from_array(su).cross(Vec3::from_array(sv));
        let s = self.normal(t)?;
        let along = n.dot(Vec3::new(Ivl::from(s.x), Ivl::from(s.y), Ivl::from(s.z)));
        let sign = if along.lo > 0.0 {
            1.0
        } else if along.hi < 0.0 {
            -1.0
        } else {
            return None;
        };
        Some(n.map(|c| c * Ivl::from(sign)))
    }
}

/// Whether `net` is `C^1` across every knot line strictly inside `t` along `axis` (its
/// degree less the knot's multiplicity at least one).
fn c1_over(net: &NurbsSurface<3>, axis: ParamAxis, t: Ivl) -> bool {
    let kv = net.knot_vector(axis);
    let p = net.degree(axis);
    kv.knots()
        .iter()
        .filter(|&&x| t.lo < x && x < t.hi)
        .all(|&x| p.saturating_sub(kv.multiplicity(x)) >= 1)
}

/// The box of a pcurve over `[t0, t1]`, the union of its enclosures over its first
/// [`pieces`]: a rational pcurve's weight enclosed over its whole span can hold zero (a
/// line's `(1 - t) + t` over `[0, 1]` is enclosed as `[0, 2]`). A piece whose enclosure is
/// not finite is halved, each up to [`MAX_DEPTH`] times (row PF8920): a curve read on a
/// cylinder's or a cone's chart has none while its enclosure in space holds the axis, and that
/// enclosure widens with the curve's degree. `None` where a piece is still not finite then.
/// Each half is one unit of `budget` and polls `stop`: out of either is an error, never `None`.
fn uv_box(
    pcurve: &Curve2,
    t0: f64,
    t1: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, RepairError> {
    let mut out: Option<(Ivl, Ivl)> = None;
    let mut pieces = pieces(t0, t1);
    while let Some((a, b, depth)) = pieces.pop() {
        if depth > 0 {
            step(budget, stop)?;
        }
        let p = pcurve.point_over(Ivl::new(a, b));
        if !(p.x.is_finite() && p.y.is_finite()) {
            let m = 0.5 * (a + b);
            if depth == MAX_DEPTH || !(a < m && m < b) {
                return Ok(None);
            }
            pieces.extend([(m, b, depth + 1), (a, m, depth + 1)]);
            continue;
        }
        out = Some(out.map_or((p.x, p.y), |(x, y)| (x.hull(p.x), y.hull(p.y))));
    }
    Ok(out.and_then(|(x, y)| {
        Extent2d::from_corners(Point2::new(x.lo, y.lo), Point2::new(x.hi, y.hi))
    }))
}

/// `[t0, t1]` cut at its quarters, none halved yet, the first last. Each cut is computed once
/// and ends one piece and begins the next, so no parameter lies between two; a piece of no
/// length is left out, but a whole of none is one piece.
fn pieces(t0: f64, t1: f64) -> Vec<(f64, f64, u32)> {
    let m = f64::midpoint(t0, t1);
    let cuts = [t0, f64::midpoint(t0, m), m, f64::midpoint(m, t1), t1];
    let mut out: Vec<_> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .filter(|(a, b)| a < b)
        .map(|(&a, &b)| (a, b, 0))
        .collect();
    out.reverse();
    if out.is_empty() {
        out.push((t0, t1, 0));
    }
    out
}

/// A bound of the angle between the two faces' oriented normals at each `t` of the edge's
/// `[a, b]`; `None` where the enclosures do not prove it below a right angle.
///
/// Two bounds of `|p x q| / (|p| |q|)`, the sine, the better taken (both hold):
/// - over the piece, `p` and `q` each enclosed over all of it, so it also holds every
///   turn of either face along the piece (first order in the piece's length);
/// - where both normals' rates along the edge are enclosed (both surfaces `C^1` over the
///   piece), the mean-value form `g(t) in g(m) + g'([a, b]) ([a, b] - m)` of
///   `g = p x q` at the middle `m`, `g' = p' x q + p x q'`: the faces' common turn along a
///   tangent join cancels at `m`, so it narrows as the piece's length squared.
fn enclosed(sides: &[Side<'_>; 2], a: f64, b: f64) -> Option<f64> {
    let (p, dp) = sides[0].normal_over(a, b)?;
    let (q, dq) = sides[1].normal_over(a, b)?;
    if p.dot(q).lo.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let (np, nq) = (p.norm(), q.norm());
    let den = np * nq;
    let cross = p.cross(q).norm();
    if !(den.lo > 0.0 && cross.is_finite()) {
        return None;
    }
    let mut top = cross.hi;
    if let (Some(dp), Some(dq)) = (dp, dq) {
        let m = 0.5 * (a + b);
        if let (Some(pm), Some(qm)) = (sides[0].normal_at(m), sides[1].normal_at(m)) {
            let rate = dp.cross(q) + p.cross(dq);
            let reach = Ivl::new(a, a) - Ivl::from(m);
            let reach = reach.hull(Ivl::new(b, b) - Ivl::from(m));
            let g = pm.cross(qm) + rate.map(|c| c * reach);
            let mv = g.norm();
            if mv.is_finite() {
                top = top.min(mv.hi);
            }
        }
    }
    let sine = (Ivl::new(top, top) / den).hi;
    if sine.partial_cmp(&1.0) != Some(Ordering::Less) {
        return None;
    }
    Some(scx_num::fmath::asin(sine) * (1.0 + 1e-12) + f64::MIN_POSITIVE)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use super::{MAX_DEPTH, Side, enclosed, pieces, tangency, uv_box};
    use crate::error::RepairError;
    use scx_curve::{Curve, Curve2, Line, Line2, OnChart};
    use scx_make::{G1_ANGLE, Tangency};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cone, Cylinder, Surface};

    const R: f64 = 5.0;

    fn upright() -> Frame {
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
    }

    fn cylinder() -> Surface {
        Surface::Cylinder(Cylinder::new(upright(), Length::from_mm(R), Sense::Forward).unwrap())
    }

    /// `curve` over `[0, 1]` read on `on`'s chart.
    fn read_on(on: &Surface, curve: Curve) -> Curve2 {
        let chart = on.chart().unwrap();
        let ends = [0.0, 1.0].map(|t| chart.inverse(curve.point(t)));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        OnChart::new(curve, chart, over, ends).unwrap().into()
    }

    /// The quarter circle of radius [`R`] about z from `(R, 0, 0)`, exact, raised to degree 9:
    /// the degree of a corner fill's border.
    fn quarter() -> Curve {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[R, 0.0, 0.0], [R, R, 0.0], [0.0, R, 0.0]];
        let weights = vec![1.0, 0.5_f64.sqrt(), 1.0];
        let arc = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        Curve::Nurbs(Arc::new(arc.elevate(7).unwrap()))
    }

    /// The box of `on` over `[0, 1]`, or what stopped it, within `limit` units of work.
    fn boxed(on: &Curve2, limit: u64) -> Result<Option<Extent2d>, RepairError> {
        uv_box(on, 0.0, 1.0, &mut Budget::new(limit), &Stop::new())
    }

    fn whole() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }

    fn side<'a>(surface: &'a Surface, pcurve: &'a Curve2) -> Side<'a> {
        let mut budget = Budget::unlimited();
        Side::new(
            surface,
            (pcurve, whole(), Sense::Forward),
            1.0,
            [0.0, 1.0],
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    /// The tangency along [`quarter`] of the cylinder to the cone through it that leans by
    /// `lean`: their normals are `lean` apart at every point.
    fn beside_a_cone(lean: f64) -> Tangency {
        let wall = cylinder();
        let cone =
            Surface::Cone(Cone::new(upright(), Length::from_mm(R), lean, Sense::Forward).unwrap());
        let on = [&wall, &cone].map(|s| read_on(s, quarter()));
        let sides = [side(&wall, &on[0]), side(&cone, &on[1])];
        tangency(&sides, 0.0, 1.0, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// Row `PF8920`: a degree 9 edge on a cylinder. Its enclosure over a first piece has no
    /// finite angle, so the wall had no net and no such join was ever proved. The bound is
    /// never under the true angle.
    #[test]
    fn a_join_along_a_high_degree_edge_on_a_cylinder_is_proved() {
        let on = read_on(&cylinder(), quarter());
        let first = on.point_over(Ivl::new(0.0, 0.25));
        assert!(!first.x.is_finite(), "{first:?}");
        let b = boxed(&on, 1000).unwrap().unwrap();
        let end = R * core::f64::consts::FRAC_PI_2;
        assert!(b.min().x <= 0.0 && b.max().x >= end, "{b:?}");
        // wider than the path (a piece's angle is enclosed loosely), but under a turn
        assert!(b.max().x - b.min().x < 4.0 * end, "{b:?}");
        for share in [0.1, 0.5, 0.9] {
            let lean = share * G1_ANGLE;
            match beside_a_cone(lean) {
                Tangency::Within { angle } => {
                    assert!((lean..=G1_ANGLE).contains(&angle), "{lean}: {angle}");
                }
                other @ Tangency::Unproven { .. } => panic!("{lean}: {other:?}"),
            }
        }
    }

    /// A real miss along the same edge stays one: just over the angle, and far over it.
    #[test]
    fn a_miss_along_a_high_degree_edge_on_a_cylinder_is_not_proved() {
        for lean in [G1_ANGLE * (1.0 + 1e-6), 2.0 * G1_ANGLE, 0.1] {
            match beside_a_cone(lean) {
                Tangency::Unproven { sampled } => {
                    assert!((sampled - lean).abs() < 1e-9, "{lean}: {sampled}");
                }
                other @ Tangency::Within { .. } => panic!("{lean}: {other:?}"),
            }
        }
    }

    /// A curve through the axis has no box however short its pieces: the halving ends.
    #[test]
    fn a_curve_through_the_axis_has_no_box() {
        let line = Line::new(Point3::new(-1.0 / 3.0, 0.0, 0.0), Vec3::X).unwrap();
        let on = read_on(&cylinder(), Curve::Line(line));
        assert_eq!(boxed(&on, 1000).unwrap(), None);
        // the piece about the axis, at the least length tried
        let least = 0.25 / f64::from(1_u32 << MAX_DEPTH);
        let at = 1.0 / 3.0;
        assert!(
            !on.point_over(Ivl::new(at - least, at + least))
                .x
                .is_finite()
        );
    }

    /// A search for the box that runs out of work, or is cancelled, says so: it is not a curve
    /// with no box. The first piece is cut at once, and a unit pays for one half.
    #[test]
    fn a_box_search_out_of_work_or_cancelled_is_an_error() {
        let on = read_on(&cylinder(), quarter());
        let wall = cylinder();
        for limit in [0, 1] {
            let got = boxed(&on, limit);
            assert!(matches!(got, Err(RepairError::Exhausted { .. })), "{got:?}");
            let mut budget = Budget::new(limit);
            let got = Side::new(
                &wall,
                (&on, whole(), Sense::Forward),
                1.0,
                [0.0, 1.0],
                &mut budget,
                &Stop::new(),
            );
            assert!(matches!(got.err(), Some(RepairError::Exhausted { .. })));
        }
        let stop = Stop::new();
        stop.set();
        let got = uv_box(&on, 0.0, 1.0, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(RepairError::Cancelled)), "{got:?}");
        // a line on the chart has its box at once, and pays nothing
        let line = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
        assert!(boxed(&line, 0).unwrap().is_some());
    }

    /// The first pieces share their ends. Over `[-0.3, 0.1]` a grid of `t0 + k step` ends its
    /// third piece at 2.8e-17 and begins its fourth at 5.6e-17; this pcurve has a peak of
    /// height 1 between the two.
    #[test]
    fn the_first_pieces_leave_no_gap() {
        let (t0, t1) = (-0.3, 0.1);
        let knots = KnotVector::new(1, vec![t0, t0, 3.5e-17, 4e-17, 4.5e-17, t1, t1]).unwrap();
        let points = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 1.0], [3.0, 0.0], [4.0, 0.0]];
        let on = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        assert_eq!(on.point(4e-17), Point2::new(2.0, 1.0));
        let b = uv_box(&on, t0, t1, &mut Budget::unlimited(), &Stop::new());
        let b = b.unwrap().unwrap();
        assert!(b.max().y >= 1.0, "{b:?}");
        for (t0, t1) in [(t0, t1), (0.0, 1.0), (1.0, 1.0 + f64::EPSILON), (2.0, 2.0)] {
            let mut cut = pieces(t0, t1);
            cut.reverse();
            assert_eq!((cut[0].0, cut[cut.len() - 1].1), (t0, t1));
            assert!(cut.windows(2).all(|w| w[0].1 == w[1].0), "{cut:?}");
        }
    }

    /// SD142: two faces on one cylinder of radius 10 meet along a circle (`v = 5`, `u` the
    /// angle). Over a piece turning 0.2 radian the two normals agree at each point: the
    /// bound over the piece holds the turn (about 0.2), the mean-value form a hundredth of
    /// it, narrowing as the piece's length squared, so a join on a curved wall is proved
    /// with few pieces.
    #[test]
    fn a_join_along_a_turning_wall_is_bounded_by_the_normals_at_each_point() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let wall =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
        let pcurve = Curve2::Line(Line2::new(Point2::new(0.0, 5.0), Vec2::new(1.0, 0.0)).unwrap());
        let sides = [side(&wall, &pcurve), side(&wall, &pcurve)];
        let whole = enclosed(&sides, 0.4, 0.6).unwrap();
        assert!(whole < 0.01 * 0.2, "{whole}");
        // Second order: half the piece, about a quarter of the bound.
        let half = enclosed(&sides, 0.45, 0.55).unwrap();
        assert!(half < 0.3 * whole, "{half} {whole}");
    }
}
