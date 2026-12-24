// Written for solidcorex. Apache-2.0.
//! Open the vanishing ends of a wall between two cuts. The supporting
//! surfaces and the stroke stay fixed. Trim the two fans back to
//! their own vertices. Along a straight contact, replace the shared
//! four-fin edge by one generator for each side of the opening.
//!
//! No accuracy is raised. Each shortened end must stand within the
//! zone of its new vertex, both in space and lifted from its chart.
//! The two tips of a point contact fit in two strips of length s and
//! width 2 zones. Count both sides for the area bound. Along a rail
//! the strips run its length plus the two ends, on both walls.

use super::{Kept, Side};
use crate::error::{BooleanDefect, BooleanError};
use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, Origin, UseGeom, VertexId,
    VertexRecord,
    op::{Removal, Removed, Warning, WarningKind},
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    frame::Sense,
    interval::Ivl,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_surface::{Aim, Surface, pcurve_edge_gap};
use std::collections::{BTreeMap, BTreeSet};

type End = (EdgeId, usize);

#[derive(Clone, Copy)]
struct Tip {
    end: End,
    t: f64,
    rate: f64,
    direction: Vec3,
    bend: f64,
}

impl Tip {
    fn read(d: &Draft, end: End) -> Option<Self> {
        let e = d.edge(end.0)?;
        let EdgeShape::Curve { curve, interval } = e.shape()? else {
            return None;
        };
        let (t, sign, side) = if end.1 == 0 {
            (interval.min(), 1., Approach::Above)
        } else {
            (interval.max(), -1., Approach::Below)
        };
        let [a, b] = curve.jet::<2>(t, side).d;
        let rate = sign / a.length();
        let direction = a * rate;
        let bend = b.length() * rate * rate;
        (bend.is_finite() && direction.length() > 0.).then_some(Self {
            end,
            t,
            rate,
            direction,
            bend,
        })
    }
}

struct Corner {
    v: VertexId,
    p: Point3,
    axis: Vec3,
    tips: Vec<Tip>,
}

impl Corner {
    fn read(d: &Draft, v: VertexId, ends: &[End], axis: Option<Vec3>) -> Option<Self> {
        let tips = ends
            .iter()
            .map(|&end| Tip::read(d, end))
            .collect::<Option<Vec<_>>>()?;
        let axis = axis.or_else(|| tips.iter().find(|t| t.bend == 0.).map(|t| t.direction))?;
        Some(Self {
            v,
            p: d.vertex(v)?.point(),
            axis,
            tips,
        })
    }
}

struct Cut {
    end: End,
    t: f64,
    side: usize,
}

struct Opening {
    v: VertexId,
    points: [Point3; 2],
    cuts: Vec<Cut>,
}

impl Corner {
    // A distance along the common tangent. Taylor's remainder over each
    // trimmed span, including its initial position and tangent error, must
    // fit inside the existing resolution. Two opposite ends use the same
    // distance even when the curvatures at the caps differ.
    fn trim(&self, d: &Draft, s: f64, zone: f64) -> Option<Opening> {
        let points = [self.p + self.axis * s, self.p - self.axis * s];
        let mut cuts = Vec::new();
        for tip in &self.tips {
            let e = d.edge(tip.end.0)?;
            let EdgeShape::Curve { curve, interval } = e.shape()? else {
                return None;
            };
            let cosine = tip.direction.dot(self.axis);
            let side = usize::from(cosine < 0.);
            let target = *points.get(side)?;
            // A scaled vertex can stand well along the tangent from
            // the analytic rim. Measure each run from its own curve,
            // not from that vertex. The linear part's transverse miss
            // is bounded by its two end misses (convexity).
            let start = curve.point(tip.t);
            let from = start - self.p;
            let along = from.dot(self.axis);
            let shift = target - start;
            let run = tip.direction.dot(shift);
            if !(run > 0. && along.abs() < s) {
                return None;
            }
            let dt = tip.rate * run;
            let t = tip.t + dt;
            if !(t > interval.min() && t < interval.max()) {
                return None;
            }
            let whole = Ivl::new(t.min(tip.t), t.max(tip.t));
            let a = curve.enclose_derivs_over::<2>(whole).d[1].norm().hi;
            let miss = (from - self.axis * along)
                .length()
                .max((tip.direction * run - shift).length());
            let error = miss + 0.5 * a * dt * dt;
            if !(error < zone
                && scx_surface::vertex_curve_gap(target, curve, t)
                    .ok()?
                    .upper()
                    < zone)
            {
                return None;
            }
            for fin in e.fins() {
                let face = d.face(fin.face)?;
                let u = face
                    .uses()
                    .find(|u| u.record().edge == tip.end.0 && u.sense() == fin.sense)?;
                let lifted = face.surface().point(profile(u.record(), t)?);
                if (lifted - target).length() >= zone {
                    return None;
                }
            }
            cuts.push(Cut {
                end: tip.end,
                t,
                side,
            });
        }
        Some(Opening {
            v: self.v,
            points,
            cuts,
        })
    }
}

fn end(u: &EdgeUse, after: bool) -> End {
    (u.edge, usize::from(after == (u.sense == Sense::Forward)))
}

fn around(d: &Draft, f: FaceId, e: EdgeId, sense: Sense) -> Option<[&EdgeUse; 2]> {
    for l in &d.face(f)?.record().loops {
        let us = &l.uses;
        if let Some(i) = us.iter().position(|u| u.edge == e && u.sense == sense) {
            let prev = us.get((i + us.len() - 1) % us.len())?;
            let next = us.get((i + 1) % us.len())?;
            return Some([prev, next]);
        }
    }
    None
}

impl Opening {
    fn cut(&self, end: End) -> Option<&Cut> {
        self.cuts.iter().find(|c| c.end == end)
    }
    // Each surviving corner has its own closed fan, read from consecutive
    // uses, including both ends of a single circular edge.
    fn connected(&self, d: &Draft, rail: Option<EdgeId>) -> Option<()> {
        for c in &self.cuts {
            let edge = d.edge(c.end.0)?;
            if edge.fins().len() != 2 {
                return None;
            }
            for fin in edge.fins() {
                let [before, after] = around(d, fin.face, c.end.0, fin.sense)?;
                let neighbor = if (c.end.1 == 0) == (fin.sense == Sense::Forward) {
                    end(before, true)
                } else {
                    end(after, false)
                };
                if Some(neighbor.0) != rail && self.cut(neighbor)?.side != c.side {
                    return None;
                }
            }
        }
        Some(())
    }
    fn apply(&self, d: &mut Draft) -> Option<[VertexId; 2]> {
        let [p, q] = self.points;
        // Both points are new. The old vertex may have a wider reach
        // carried through a scale. All incident ends have just been
        // bounded against the document zone at the new parameters.
        *d.vertex_mut(self.v)? = VertexRecord::new(p);
        let next = d.add_vertex(VertexRecord::new(q)).ok()?;
        d.derive(next, Origin::Vertex(self.v)).ok()?;
        let ids = [self.v, next];
        for c in &self.cuts {
            let (id, i) = c.end;
            let e = d.edge_mut(id)?;
            let EdgeShape::Curve { interval, .. } = &mut e.shape else {
                return None;
            };
            *interval = if i == 0 {
                Extent1d::new(c.t, interval.max())
            } else {
                Extent1d::new(interval.min(), c.t)
            }?;
            *e.ends.get_mut(i)? = *ids.get(c.side)?;
            let range = *interval;
            let fs = d
                .edge(id)?
                .fins()
                .map(|fin| fin.face)
                .collect::<BTreeSet<_>>();
            for f in fs {
                for u in d.face_mut(f)?.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == id
                        && let UseGeom::Pcurve { interval, .. } = &mut u.geom
                    {
                        *interval = range;
                    }
                }
            }
        }
        Some(ids)
    }
}

fn extent(corners: &[&Corner], zone: f64) -> Option<(f64, bool)> {
    let k = corners
        .iter()
        .flat_map(|c| &c.tips)
        .map(|t| t.bend)
        .fold(0., f64::max);
    if k == 0. {
        // A sharp corner has no curvature scale. At distance s along
        // the tool plane the normal gap to a straight side is s sin(a).
        // Keep the centre clear of both new vertex balls (s > zone)
        // and the gap below the zone. Use the middle of that interval.
        let sine = corners
            .iter()
            .flat_map(|c| {
                c.tips
                    .iter()
                    .map(|tip| tip.direction.cross(c.axis).length())
            })
            .fold(0., f64::max);
        let width = 0.5 * (zone + zone / sine);
        return (width.is_finite() && width > zone).then_some((width, true));
    }
    let s = scx_num::vector3d::sqrt(zone / k);
    (s > zone).then_some((s, false))
}

fn record(d: &mut Draft, w: &mut Vec<Warning>, v: VertexId, area: f64, zone: f64) {
    let how = Removal::Opened;
    d.note_removed(Removed {
        how,
        area,
        bound: area * zone,
    });
    w.push(Warning {
        entity: Entity::Vertex(v),
        kind: WarningKind::FeatureRemoved { how },
    });
}

fn point(d: &Draft, v: VertexId, ends: &[End], zone: f64) -> Option<(Opening, f64)> {
    if ends.len() != 6 {
        return None;
    }
    let c = Corner::read(d, v, ends, None)?;
    let mut straight = 0;
    for &(id, _) in ends {
        match d.edge(id)?.shape()? {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => straight += 1,
            EdgeShape::Curve {
                curve:
                    Curve::Circle(_) | Curve::Hyperbola(_) | Curve::Ellipse(_) | Curve::Parabola(_),
                ..
            } => {}
            _ => return None,
        }
    }
    if straight != 2 {
        return None;
    }
    let (s, sharp) = extent(&[&c], zone)?;
    if sharp {
        return None;
    }
    let o = c.trim(d, s, zone)?;
    if o.cuts.iter().filter(|x| x.side == 0).count() != 3 {
        return None;
    }
    o.connected(d, None)?;
    Some((o, 8. * s * zone))
}

fn profile(u: &EdgeUse, t: f64) -> Option<Point2> {
    let UseGeom::Pcurve { curve, .. } = &u.geom else {
        return None;
    };
    Some(curve.point(t))
}

struct Strip {
    id: EdgeId,
    one: Opening,
    two: Opening,
    lines: [Curve; 2],
    range: Extent1d,
    uses: Vec<(scx_brep::Fin, usize, Curve2)>,
    area: f64,
}

// A long straight contact must not hide a bulge between the two
// caps. On a plane or a cylinder the generators are straight. On a
// spline require a translated row of poles with unchanged weights,
// so the departure at the cap holds throughout the extrusion.
fn straight_wall(surface: &Surface, along: Vec3) -> bool {
    match surface {
        Surface::Plane(_) => true,
        Surface::Cylinder(c) => {
            c.frame().z().as_vec().cross(along).length()
                <= crate::guard::coordinate_rounding(along.length())
        }
        Surface::Nurbs(n) => {
            let p = n.points();
            let test = |swap: bool| {
                let (count, width) = if swap {
                    (p.ncols(), p.nrows())
                } else {
                    (p.nrows(), p.ncols())
                };
                if width != 2 {
                    return false;
                }
                let mut previous = None;
                for i in 0..count {
                    let at = |j| if swap { (j, i) } else { (i, j) };
                    let ((u, v), (r, s)) = (at(0), at(1));
                    if n.weights().is_some_and(|w| w.get(u, v) != w.get(r, s)) {
                        return false;
                    }
                    let (Some(&a), Some(&b)) = (p.get(u, v), p.get(r, s)) else {
                        return false;
                    };
                    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
                    let motion = b - a;
                    let rounding = crate::guard::coords_rounding(
                        (a - Point3::ORIGIN).length(),
                        (b - Point3::ORIGIN).length(),
                    );
                    if motion.cross(along).length() > rounding * along.length()
                        || previous.is_some_and(|last: Vec3| (last - motion).length() > rounding)
                    {
                        return false;
                    }
                    previous = Some(motion);
                }
                true
            };
            test(false) || test(true)
        }
        _ => false,
    }
}

// A straight contact has two pairs of fins. The pieces of the tool
// plane stay on that plane. At each cap the other two faces end at
// their own trim parameters. Prove the gap along each whole generator.
fn rail(
    d: &Draft,
    id: EdgeId,
    ends: &BTreeMap<VertexId, Vec<End>>,
    zone: f64,
    kept: &BTreeMap<FaceId, Kept>,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Strip> {
    let edge = d.edge(id)?;
    let [v, q] = edge.ends();
    let mut cutter = edge.fins().filter_map(|f| {
        kept.get(&f.face)
            .filter(|k| k.side == Side::B)
            .map(|k| (f.face, k.of))
    });
    let (first, of) = cutter.next()?;
    let (second, other) = cutter.next()?;
    if first == second || of != other || cutter.next().is_some() {
        return None;
    }
    let Surface::Plane(plane) = d.face(first)?.surface() else {
        return None;
    };
    let normal = plane.frame().z().as_vec();
    let delta = d.vertex(q)?.point() - d.vertex(v)?.point();
    // Use the analytic generator. Subtracting endpoints far from
    // the origin loses direction bits even for a true extrusion.
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    } = edge.shape()?
    else {
        return None;
    };
    let along = line.direction();
    for fin in edge.fins() {
        if !straight_wall(d.face(fin.face)?.surface(), along) {
            return None;
        }
    }
    let axis = normal.cross(along).normalized()?.as_vec();
    let read = |v| {
        let rest: Vec<_> = ends
            .get(&v)?
            .iter()
            .copied()
            .filter(|x| x.0 != id)
            .collect();
        if rest.len() != 4 {
            return None;
        }
        Corner::read(d, v, &rest, Some(axis))
    };
    let a = read(v)?;
    let b = read(q)?;
    let (s, _) = extent(&[&a, &b], zone)?;
    let one = a.trim(d, s, zone)?;
    let two = b.trim(d, s, zone)?;
    one.connected(d, Some(id))?;
    two.connected(d, Some(id))?;
    let range = Extent1d::new(0., 1.)?;
    let line = |side: usize| {
        Line::through(*one.points.get(side)?, *two.points.get(side)?)
            .ok()
            .map(Curve::Line)
    };
    let lines = [line(0)?, line(1)?];
    let mut uses = Vec::new();
    let mut counts = [0; 2];
    for fin in edge.fins() {
        let [prev, next] = around(d, fin.face, id, fin.sense)?;
        let (x, y) = (end(prev, true), end(next, false));
        let (i, j, first, last) = if fin.sense == Sense::Forward {
            (x, y, prev, next)
        } else {
            (y, x, next, prev)
        };
        let c = one.cut(i)?;
        let z = two.cut(j)?;
        if c.side != z.side {
            return None;
        }
        let uv = Curve2::Line(Line2::through(profile(first, c.t)?, profile(last, z.t)?).ok()?);
        let gap = pcurve_edge_gap(
            d.face(fin.face)?.surface(),
            &uv,
            lines.get(c.side)?,
            &range,
            Aim::near(zone),
            budget,
            stop,
        )
        .ok()?;
        if gap.upper() > zone {
            return None;
        }
        uses.push((fin, c.side, uv));
        *counts.get_mut(c.side)? += 1;
    }
    if counts != [2, 2] {
        return None;
    }
    Some(Strip {
        id,
        one,
        two,
        lines,
        range,
        uses,
        area: 4. * s * (delta.length() + 4. * zone),
    })
}

impl Strip {
    fn apply(self, d: &mut Draft) -> Option<()> {
        let Self {
            id,
            one,
            two,
            lines,
            range,
            uses,
            ..
        } = self;
        let a = one.apply(d)?;
        let b = two.apply(d)?;
        let [first, second] = lines;
        let geom = |curve, ends| {
            EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: range,
                },
                ends,
            )
        };
        *d.edge_mut(id)? = geom(first, [a[0], b[0]]);
        let other = d.add_edge(geom(second, [a[1], b[1]])).ok()?;
        d.derive(other, Origin::Edge(id)).ok()?;
        for (fin, side, uv) in uses {
            d.edit_face(fin.face, |face| {
                let u = face
                    .loops
                    .iter_mut()
                    .flat_map(|l| &mut l.uses)
                    .find(|u| u.edge == id && u.sense == fin.sense)?;
                *u = EdgeUse::new(
                    *[id, other].get(side)?,
                    fin.sense,
                    UseGeom::Pcurve {
                        curve: uv,
                        interval: range,
                    },
                );
                Some(())
            })??;
        }

        Some(())
    }
}

/// Only visit repeated vertices of a cutter plane. The two pieces can
/// belong to one face (the cut opens only one end of a cavity).
pub(super) fn open(
    d: &mut Draft,
    kept: &BTreeMap<FaceId, Kept>,
    zone: f64,
    w: &mut Vec<Warning>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut seen = BTreeSet::new();
    let mut candidates = BTreeSet::new();
    for (&f, k) in kept {
        if k.side != Side::B {
            continue;
        }
        let Some(face) = d.face(f) else { continue };
        if !matches!(face.surface(), Surface::Plane(_)) {
            continue;
        }
        for u in face.uses() {
            budget.charge(1)?;
            if let Some(v) = u.start()
                && !seen.insert((k.of, v.id()))
            {
                candidates.insert(v.id());
            }
        }
    }
    if candidates.is_empty() {
        return Ok(());
    }
    let mut ends = BTreeMap::<VertexId, Vec<End>>::new();
    let mut rails = Vec::new();
    for e in d.edges() {
        budget.charge(1)?;
        let vs = e.ends();
        if e.fins().len() == 4
            && vs.iter().all(|v| candidates.contains(v))
            && matches!(
                e.shape(),
                Some(EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                })
            )
        {
            rails.push(e.id());
        }
        for (i, v) in vs.into_iter().enumerate() {
            if candidates.contains(&v) {
                ends.entry(v).or_default().push((e.id(), i));
            }
        }
    }
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    for id in rails {
        stop.check()?;
        let strip = rail(d, id, &ends, zone, kept, budget, stop);
        budget.charge(1)?;
        stop.check()?;
        if let Some(strip) = strip {
            let (v, area) = (strip.one.v, strip.area);
            strip.apply(d).ok_or_else(defect)?;
            record(d, w, v, area, zone);
        }
    }
    for (&v, es) in &ends {
        if es.len() == 6 {
            stop.check()?;
            if let Some((corner, area)) = point(d, v, es, zone) {
                corner.apply(d).ok_or_else(defect)?;
                record(d, w, v, area, zone);
            }
        }
    }
    Ok(())
}
