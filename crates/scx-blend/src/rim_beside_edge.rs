// Written for solidcorex. Apache-2.0.
//! A hole's rim and a straight edge beside it on one flat, blended in one call (issue 3356).
//!
//! The wall between the hole and the edge is thinner than the two blends together, so their bands
//! cross on the flat, or one contact line has no flat left beside the other's edge. Both blends are
//! still there on each side of the thin place, and what one call asks for is the part less both
//! regions: neither blend is rolled onto the other, so the picks' order says nothing. The crease trim
//! takes the two regions ([`crate::crease`]), each made on the part as it was given, the rim's a whole
//! turn wherever the seam is.
//!
//! **When** ([`read`]). Told from the part and the sizes, before a plan is made and whichever is
//! picked first:
//!
//! - two edges are asked and nothing else: a whole circle between the flat and a cylinder, and a
//!   line between the flat and another plane, both walls square to the flat, both edges convex;
//! - each is a circular round or a chamfer of equal distances, so on a square wall the band on the
//!   flat and the band on the wall are as wide as the size;
//! - the hole stands clear of the edge (more than the zone), and their bands overlap;
//! - the edge's band ends short of the hole's axis, and the rim's band ends short of both ends of the
//!   edge: past the thin place there is flat between the two again;
//! - no other edge of the flat is in either band, and both walls go down past the larger size, so the
//!   flat and the two walls have no other edge that either region reaches.
//!
//! That says nothing of the part's other faces. A pocket from below whose roof stands higher than a blend
//! goes down enters its region without an edge on any of the three; the Boolean cuts it as it cuts any
//! face.
//!
//! Anything else is planned as any blend is.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::flat::Halt;
use crate::on_edge::walk;
use crate::{BlendAsk, Chamfer, InsertError, PlanError, Size};

/// A hole's rim and the straight edge beside it whose blends cross ([`read`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RimBesideEdge {
    /// The hole's rim.
    pub(crate) rim: EdgeId,
    /// The straight edge.
    pub(crate) edge: EdgeId,
    /// The flat both bound.
    pub(crate) face: FaceId,
    /// Where the two contact lines cross on the flat, or the middle of the thin place where the one
    /// is past the other.
    pub(crate) at: Point3,
}

impl RimBesideEdge {
    /// Whether `asks` are of these two edges and nothing else.
    pub(crate) fn asked(&self, asks: &[BlendAsk]) -> bool {
        let mut edges = asks.iter().flat_map(|a| a.edges.iter().copied());
        let two = [edges.next(), edges.next(), edges.next()];
        two == [Some(self.rim), Some(self.edge), None]
            || two == [Some(self.edge), Some(self.rim), None]
    }
}

/// One of the two picks: its edge, its wall and how wide its band is on the flat and on the wall.
struct Pick {
    edge: EdgeId,
    wall: FaceId,
    size: f64,
}

/// The hole's circle, and which of the two picks it is.
struct Hole {
    pick: usize,
    centre: Point3,
    radius: f64,
}

/// The straight edge: its start, unit direction and length.
struct Side {
    start: Point3,
    dir: Vec3,
    len: f64,
}

/// The size of a circular round or an equal chamfer.
fn size(ask: &BlendAsk) -> Option<f64> {
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(r.mm()),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some(d.mm()),
        _ => None,
    }
}

/// The pair `asks` are, or `None` ([the module](self)). Every edge looked at is charged, and
/// every pole of a spline among them.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn read(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<RimBesideEdge>, InsertError> {
    let mut picks = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |&e| (e, a)));
    let (Some(a), Some(b), None) = (picks.next(), picks.next(), picks.next()) else {
        return Ok(None);
    };
    let zone = cx.doc.resolution().zone().mm();
    let tol = cx.doc.resolution().approx().mm();
    let Some((hole, side)) = shapes(body, [a.0, b.0], tol, budget, cx.stop)? else {
        return Ok(None);
    };
    // the rim first, however the two were picked
    let [rim, line] = if hole.pick == 0 { [a, b] } else { [b, a] };
    let (Some(f), Some(g)) = (body.edge_face_pair(rim.0), body.edge_face_pair(line.0)) else {
        return Ok(None);
    };
    let Some(face) = f.into_iter().find(|x| g.contains(x)) else {
        return Ok(None);
    };
    let pick = |(edge, ask): (EdgeId, &BlendAsk), pair: [FaceId; 2]| {
        let wall = pair.into_iter().find(|&x| x != face)?;
        Some(Pick {
            edge,
            wall,
            size: size(ask)?,
        })
    };
    let (Some(rim), Some(line)) = (pick(rim, f), pick(line, g)) else {
        return Ok(None);
    };
    let surface = |f| body.face(f).map(scx_brep::Face::surface);
    let (Some(Surface::Plane(flat)), Some(Surface::Cylinder(bore)), Some(Surface::Plane(wall))) =
        (surface(face), surface(rim.wall), surface(line.wall))
    else {
        return Ok(None);
    };
    let top = *flat.frame();
    let n = Vec3::from(top.z());
    let deep = rim.size.max(line.size);
    let square = n.cross(Vec3::from(bore.frame().z())).length() * deep <= zone
        && n.dot(Vec3::from(wall.frame().z())).abs() * deep <= zone;
    // across the thin place, from the hole's axis to the edge
    let along = (hole.centre - side.start).dot(side.dir);
    let foot = side.start + side.dir * along;
    let far = (foot - hole.centre).length();
    let thin = far - hole.radius;
    let reach = hole.radius + rim.size;
    if !square
        || thin <= zone
        || thin >= rim.size + line.size - zone
        || line.size >= far - zone
        || along <= reach + zone
        || along >= side.len - reach - zone
    {
        return Ok(None);
    }
    for pick in [&rim, &line] {
        match crate::plan::convex(body, pick.edge, pick.size, budget, cx.stop) {
            Ok(true) => {}
            Ok(false) => return Ok(None),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(e) => return Err(InsertError::Plan(e)),
        }
    }
    let clear = Clear {
        body,
        picks: [&rim, &line],
        top: &top,
        zone,
    };
    if !clear.flat(face, (&hole, reach), &side, budget, cx.stop)?
        || !clear.walls(deep, budget, cx.stop)?
    {
        return Ok(None);
    }
    // the contact lines cross where the rim's circle on the flat is the edge's size off the edge
    let half = reach * reach - (far - line.size) * (far - line.size);
    let across = (hole.centre - foot) * (line.size / far);
    let at = if half > 0.0 {
        foot + across + side.dir * half.sqrt()
    } else {
        foot + (hole.centre - foot) * (0.5 * thin / far)
    };
    Ok(Some(RimBesideEdge {
        rim: rim.edge,
        edge: line.edge,
        face,
        at,
    }))
}

/// Whether `curve` over `interval` is straight within `tol`, each pole of a spline paid for before it is
/// read ([`Curve::line_within_paid`]).
fn straight(
    curve: &Curve,
    interval: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let line = curve.line_within_paid(interval, tol, || walk(1, budget, stop))?;
    Ok(line.is_some())
}

/// The whole circle among `picked`, with its place, and the line that is the other.
fn shapes(
    body: &Brep,
    picked: [EdgeId; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Hole, Side)>, Halt> {
    let circle = |pick: usize, e: EdgeId| {
        let e = body.edge(e)?;
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } if e.start().id() == e.end().id() => Some(Hole {
                pick,
                centre: c.frame().origin(),
                radius: c.radius().mm(),
            }),
            _ => None,
        }
    };
    let [a, b] = picked;
    let (hole, other) = match (circle(0, a), circle(1, b)) {
        (Some(hole), None) => (hole, b),
        (None, Some(hole)) => (hole, a),
        _ => return Ok(None),
    };
    let Some(e) = body.edge(other) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    if !straight(curve, *interval, tol, budget, stop)? {
        return Ok(None);
    }
    let (p, q) = (e.start().point(), e.end().point());
    Ok((q - p).normalized().map(|dir| {
        let side = Side {
            start: p,
            dir: dir.into(),
            len: (q - p).length(),
        };
        (hole, side)
    }))
}

/// What the two regions must not meet.
struct Clear<'a> {
    body: &'a Brep,
    picks: [&'a Pick; 2],
    /// The flat's frame.
    top: &'a Frame,
    zone: f64,
}

impl Clear<'_> {
    /// Whether no other edge of the flat `face` is in the rim's band, `reach` from the hole's axis,
    /// or in the edge's. The edges at the straight edge's own ends are in its band, and end it.
    fn flat(
        &self,
        face: FaceId,
        (hole, reach): (&Hole, f64),
        side: &Side,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(flat) = self.body.face(face) else {
            return Ok(false);
        };
        let [_, line] = self.picks;
        let ends = self.ends(line.edge);
        // off the edge, over the flat
        let Some(inward) = toward(hole.centre, side) else {
            return Ok(false);
        };
        for e in flat.uses().map(scx_brep::Use::edge) {
            stop.check()?;
            budget.charge(1)?;
            if self.picks.iter().any(|p| p.edge == e.id()) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(false);
            };
            // the nearest of a line or a circle to the hole's axis; no other curve is read
            let near = if straight(curve, *interval, self.zone, budget, stop)? {
                let (p, q) = (e.start().point(), e.end().point());
                let v = q - p;
                let t = ((hole.centre - p).dot(v) / v.dot(v)).clamp(0.0, 1.0);
                (hole.centre - (p + v * t)).length()
            } else if let Curve::Circle(c) = curve {
                let apart = (c.frame().origin() - hole.centre).length();
                (apart - c.radius().mm()).abs()
            } else {
                return Ok(false);
            };
            if near <= reach + self.zone {
                return Ok(false);
            }
            if e.ends().iter().any(|v| ends.contains(v)) {
                continue;
            }
            let low = heights(curve, e, side.start, inward, self.zone, budget, stop)?;
            if low.is_none_or(|[least, _]| least <= line.size + self.zone) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether both walls go down from the flat more than `deep`, but for the picks, their ends and
    /// the seam.
    fn walls(&self, deep: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        for pick in self.picks {
            let Some(wall) = self.body.face(pick.wall) else {
                return Ok(false);
            };
            let ends = self.ends(pick.edge);
            for e in wall.uses().map(scx_brep::Use::edge) {
                stop.check()?;
                budget.charge(1)?;
                let seam = (self.body.edge_face_pair(e.id())).is_some_and(|[f, g]| f == g);
                if e.id() == pick.edge || seam {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return Ok(false);
                };
                let from = self.top.origin();
                let z = self.top.z();
                let Some([least, most]) = heights(curve, e, from, z, self.zone, budget, stop)?
                else {
                    return Ok(false);
                };
                // an edge down from the pick's own end: how far it goes is what the wall is deep there
                let past = if e.ends().iter().any(|v| ends.contains(v)) {
                    straight(curve, *interval, self.zone, budget, stop)?
                        && least.abs().max(most.abs()) > deep + self.zone
                } else {
                    least > deep + self.zone || most < -deep - self.zone
                };
                if !past {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The ends of `edge`.
    fn ends(&self, edge: EdgeId) -> Vec<VertexId> {
        let edge = self.body.edge(edge);
        edge.map_or_else(Vec::new, |e| e.ends().to_vec())
    }
}

/// The unit direction from the line of `side` to `p`, square to it.
fn toward(p: Point3, side: &Side) -> Option<UnitVec3> {
    let v = p - side.start;
    (v - side.dir * v.dot(side.dir)).normalized()
}

/// The least and the most height of `e`'s curve over the plane through `from` square to `z`.
fn heights(
    curve: &Curve,
    e: scx_brep::Edge<'_>,
    from: Point3,
    z: UnitVec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, InsertError> {
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return Ok(None);
    };
    match curve.heights_over(*interval, from, z, zone, budget, stop) {
        Ok(Some(h)) => Ok(Some([h.least.lo, h.most.hi])),
        Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(InsertError::Stopped),
        Ok(None) | Err(_) => Ok(None),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, EdgeId, EdgeShape};
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::blend::Section;

    use super::{RimBesideEdge, read};
    use crate::{BlendAsk, InsertError, Size};

    const POLES: usize = 5000;

    /// The block 40 x 30 x 5 with a hole of radius 5 a wall of 0.5 from its front.
    fn part(doc: Document) -> Brep {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let size = [mm(40.0), mm(30.0), mm(5.0)];
        let block = scx_make::block(&at(0.0, 0.0, 0.0), size, &mut cx)
            .unwrap()
            .body;
        let post = scx_make::cylinder(&at(20.0, 5.5, -1.0), mm(5.0), mm(7.0), &mut cx);
        let op = scx_boolean::BooleanOp::Subtract;
        scx_boolean::boolean(&block, &post.unwrap().body, op, &mut cx)
            .unwrap()
            .body
    }

    /// The edge with its middle at `p`.
    fn edge_at(body: &Brep, p: [f64; 3]) -> EdgeId {
        let p = Point3::new(p[0], p[1], p[2]);
        let at = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).distance(p) < 1e-9,
            EdgeShape::Collapsed => false,
        };
        body.edges().find(at).unwrap().id()
    }

    /// `body` with the straight `edge` written as a chain of [`POLES`] poles, the last before its end
    /// `off` out of line.
    fn chained(body: &Brep, edge: EdgeId, off: f64, doc: Document) -> Brep {
        let e = body.edge(edge).unwrap();
        let (p, q) = (e.start().point(), e.end().point());
        let EdgeShape::Curve { interval, .. } = *e.shape() else {
            unreachable!("a straight edge");
        };
        let last = (POLES - 1) as f64;
        let mut points: Vec<[f64; 3]> = (0..POLES)
            .map(|i| p + (q - p) * (i as f64 / last))
            .map(|p| [p.x, p.y, p.z])
            .collect();
        points[POLES - 2] = points[POLES - 2].map(|x| x + off);
        let at = |i: usize| match i {
            0 => interval.min(),
            _ if i == POLES - 1 => interval.max(),
            _ => interval.min() + interval.length() * (i as f64 / last),
        };
        let mut knots = vec![interval.min()];
        knots.extend((0..POLES).map(at));
        knots.push(interval.max());
        let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        // over the line's own parameters, so the faces' curves stand as they are
        let mut draft = body.edit();
        draft.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
            interval,
            curve: Curve::Nurbs(Arc::new(line)),
        };
        draft.finish(&doc).unwrap().0
    }

    /// The pick, a further edge of the flat and one down the wall, each a long spline that leaves its line
    /// at the last pole before its end: every pole is paid for before it is read, so a short grant ends
    /// the read inside it, and a stop at its first pole.
    #[test]
    fn a_long_spline_is_paid_for_pole_by_pole() {
        let doc = Document::default();
        let plain = part(doc);
        let front = edge_at(&plain, [20.0, 0.0, 5.0]);
        let rim = plain
            .edges()
            .find(|e| e.start().id() == e.end().id() && e.start().point().z > 4.0);
        let rim = rim.unwrap().id();
        let asked = |body: &Brep, limit: u64, stopped: bool| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            if stopped {
                stop.set();
            }
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = |e| BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(0.5)),
                section: Section::Circle,
            };
            let mut budget = Budget::new(limit);
            let got = read(body, &[ask(rim), ask(front)], &mut budget, &cx);
            (got, budget.used())
        };
        let (got, once) = asked(&plain, u64::MAX, false);
        assert!(matches!(got, Ok(Some(RimBesideEdge { edge, .. })) if edge == front));
        let poles = POLES as u64;
        for at in [[20.0, 0.0, 5.0], [20.0, 30.0, 5.0], [0.0, 0.0, 2.5]] {
            let edge = edge_at(&plain, at);
            let bent = chained(&plain, edge, 1e-3, doc);
            let (got, used) = asked(&bent, u64::MAX, false);
            assert!(matches!(got, Ok(None)), "{at:?}: {got:?}");
            assert!(used >= poles - 1, "{at:?}: {used}");
            // half the spline short: its poles are the last thing read before the pair is declined
            let short = used - poles / 2;
            let (got, used) = asked(&bent, short, false);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{at:?}: {got:?}"
            );
            assert_eq!(used, short + 1, "{at:?}");
            let (got, used) = asked(&bent, u64::MAX, true);
            assert!(matches!(got, Err(InsertError::Stopped)), "{at:?}: {got:?}");
            assert!(used <= once + 2, "{at:?}: {used}");
        }
    }
}
