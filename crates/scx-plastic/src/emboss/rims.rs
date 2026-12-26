// Written for solidcorex. Apache-2.0.
//! Which of the faces beside the wall a cut of a profile runs along (PF6541, PF6657).
//!
//! A side of the slab, or a hole carried on through it, can stand along several of the wall's edges
//! with another face of the body across each: a bore in two halves, a block's side in two faces. The
//! side is one face, so a cut keeps every edge of it by lineage ([`super::clip`]), and which of them the
//! cut really runs along is read here from its shape. The side is ruled, by the wall's normals or along
//! the bore, so the rulings at the ends of those edges part it into one stretch for each edge.
//!
//! The reading is to the resolution, in plain floating point but for the bound on how far a piece of the
//! cut bends away: a stretch no longer than the resolution past a ruling is not named, and one that the
//! numbers cannot part is an error, not left out.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, closest_to_point, outward_normal_near};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use scx_surface::Surface;

use super::footprint::Unread;
use super::wrap;

/// How the slab's side goes on from one of the wall's edges.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Rule {
    /// Along the wall's normals, this one all over a flat wall.
    Square(Option<Vec3>),
    /// Along the axis of the bore the edge is on: a point of it and its direction.
    Bore(Point3, Vec3),
    /// Along this way: the side of an opening of another section.
    Along(Vec3),
    /// On the cone of this apex about this axis.
    Cone(Point3, Vec3),
}

/// An edge of the wall.
#[derive(Debug, Clone, Copy)]
pub(super) struct Rim {
    /// The face of the body across it.
    pub(super) by: FaceId,
    /// The wall's face at it.
    pub(super) wall: FaceId,
    /// How the slab's side goes on from it.
    pub(super) rule: Rule,
}

/// The wall's edges, by their ids in the body the slab was made from.
pub(super) type Rims = BTreeMap<EdgeId, Rim>;

/// The edges `edges` of a wall, `flat` its plane where it is flat, that `within` holds one face of.
pub(super) fn read<'a>(
    edges: impl Iterator<Item = Edge<'a>>,
    within: &BTreeSet<FaceId>,
    flat: Option<&Frame>,
) -> Rims {
    let rule = Rule::Square(flat.map(|on| Vec3::from(on.z())));
    edges
        .filter_map(|e| {
            let of = |inside: bool| {
                e.fins()
                    .map(|f| f.face)
                    .find(|f| within.contains(f) == inside)
            };
            let (wall, by) = (of(true)?, of(false)?);
            Some((e.id(), Rim { by, wall, rule }))
        })
        .collect()
}

/// The faces of `body` that `cut` runs along, each with a point of it there: `cut` is on a side of the slab
/// along those of `body`'s edges `edges`. A stretch no longer than `tol` past the end of an edge is not one.
///
/// # Errors
///
/// [`Unread::Unsettled`] where a longer stretch is not told to be along one of the edges.
pub(super) fn cutters(
    cut: Face<'_>,
    edges: &BTreeSet<EdgeId>,
    rims: &Rims,
    body: &Brep,
    tol: f64,
    cx: &Cx<'_>,
) -> Result<BTreeMap<FaceId, Point3>, Unread> {
    let mut out = BTreeMap::new();
    let mut groups: Vec<(Rule, Vec<(EdgeId, Rim)>)> = Vec::new();
    for (&e, rim) in edges.iter().filter_map(|e| rims.get_key_value(e)) {
        match groups.iter_mut().find(|(rule, _)| *rule == rim.rule) {
            Some((_, of)) => of.push((e, *rim)),
            None => groups.push((rim.rule, vec![(e, *rim)])),
        }
    }
    let mut budget = cx.budget();
    for (rule, of) in groups {
        let by: BTreeSet<FaceId> = of.iter().map(|(_, r)| r.by).collect();
        let at = || {
            cut.inner_point()
                .or_else(|| cut.uses().find_map(|u| middle(u.edge())))
        };
        if by.len() > 1 {
            let side = Side { body, rule, of };
            for (by, at) in side.stretches(cut, tol, &mut budget, cx.stop)? {
                out.entry(by).or_insert(at);
            }
        } else if let (Some(&by), Some(at)) = (by.first(), at()) {
            out.entry(by).or_insert(at);
        }
    }
    Ok(out)
}

/// A side of the slab along several edges.
struct Side<'a> {
    body: &'a Brep,
    rule: Rule,
    of: Vec<(EdgeId, Rim)>,
}

impl Side<'_> {
    /// The faces across the edges `cut` runs along, each with the middle of the longest piece of the
    /// cut's own boundary found there. Every ruling that passes through the cut meets its boundary, so
    /// the boundary runs along just the edges the cut does.
    fn stretches(
        &self,
        cut: Face<'_>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeMap<FaceId, Point3>, Unread> {
        let ends = self.ends(budget, stop)?;
        let mut found: BTreeMap<FaceId, (f64, Point3)> = BTreeMap::new();
        for u in cut.uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            let span = (interval.min(), interval.max());
            for (at, long) in clear_pieces(curve, span, &ends, tol, budget, stop)? {
                let by = self.across(at, budget, stop)?.ok_or(Unread::Unsettled)?;
                let best = found.entry(by).or_insert((long, at));
                if long > best.0 {
                    *best = (long, at);
                }
            }
        }
        Ok(found.into_iter().map(|(by, (_, at))| (by, at)).collect())
    }

    /// The rulings where the edges of this side end, but for those between two with one face across: a
    /// point of each and its direction, of length 1.
    fn ends(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<(Point3, Vec3)>, BodyqError> {
        let mut at: BTreeMap<VertexId, (Point3, Vec<Rim>)> = BTreeMap::new();
        for &(e, rim) in &self.of {
            let Some(e) = self.body.edge(e) else { continue };
            for v in [e.start(), e.end()] {
                at.entry(v.id())
                    .or_insert_with(|| (v.point(), Vec::new()))
                    .1
                    .push(rim);
            }
        }
        let mut out = Vec::new();
        for (p, by) in at.into_values() {
            if let [a, b] = by[..]
                && a.by == b.by
            {
                continue;
            }
            let along = match self.rule {
                Rule::Bore(_, a) | Rule::Along(a) => Some(a),
                Rule::Cone(apex, _) => Some(p - apex),
                Rule::Square(Some(n)) => Some(n),
                Rule::Square(None) => match by.first() {
                    Some(r) => outward_normal_near(self.body, r.wall, p, budget, stop)?,
                    None => None,
                },
            };
            // Where the wall has no normal its side has no ruling: a pole is no end of an edge's stretch.
            out.extend(along.and_then(Vec3::normalized).map(|a| (p, a.into())));
        }
        Ok(out)
    }

    /// The edge nearest to `at`.
    fn nearest(
        &self,
        at: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<EdgeId>, BodyqError> {
        let edges: Vec<EdgeId> = self.of.iter().map(|(e, _)| *e).collect();
        let near = closest_to_point(self.body, &[], &edges, at, budget, stop)?;
        Ok(near.and_then(|n| match n.member {
            Entity::Edge(e) => Some(e),
            _ => None,
        }))
    }

    /// The face across the edge whose stretch of the side `at` is in.
    fn across(
        &self,
        at: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, BodyqError> {
        let edge = match self.rule {
            // A point's nearest on the wall is the foot of its ruling.
            Rule::Square(_) => self.nearest(at, budget, stop)?,
            // Back along the way to the wall, the point is on the rim.
            Rule::Along(way) => {
                let wall = self.of.first().and_then(|(_, r)| self.body.face(r.wall));
                match wall.and_then(|w| landed(w, way, at)) {
                    Some(foot) => self.nearest(foot, budget, stop)?,
                    None => None,
                }
            }
            // The rim goes round the bore once, one way: an edge has the turn from its start to its end
            // that its middle is in. Where two edges with one face across meet, rounding can put `at` just
            // outside both: the nearest is taken.
            Rule::Bore(foot, axis) | Rule::Cone(foot, axis) => self
                .of
                .iter()
                .filter_map(|&(e, _)| {
                    let out = turn_from(self.body.edge(e)?, (foot, axis), at)?;
                    Some((out, e))
                })
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|(_, e)| e),
        };
        Ok(edge.and_then(|e| self.of.iter().find(|(of, _)| *of == e).map(|(_, r)| r.by)))
    }
}

/// Where the line through `at` along `way` meets the plane or cylinder of `wall` nearest to `at`.
fn landed(wall: Face<'_>, way: Vec3, at: Point3) -> Option<Point3> {
    let by = match wall.surface() {
        Surface::Plane(p) => {
            let n = Vec3::from(p.frame().z());
            (p.frame().origin() - at).dot(n) / way.dot(n)
        }
        Surface::Cylinder(c) => {
            let axis = Vec3::from(c.frame().z());
            let square = |v: Vec3| v - axis * v.dot(axis);
            let (w, d) = (square(at - c.frame().origin()), square(way));
            let r = c.radius().mm();
            // |w + s d| = r, its root of the lesser size in the form that does not cancel
            let (a, b, k) = (d.dot(d), w.dot(d), w.dot(w) - r * r);
            let root = b * b - a * k;
            if root < 0.0 {
                return None;
            }
            -k / (b + root.sqrt().copysign(b))
        }
        _ => return None,
    };
    by.is_finite().then(|| at + way * by)
}

/// The angle round the axis from `at` to the turn `e` takes; none where `at` is in it.
fn turn_from(e: Edge<'_>, (foot, axis): (Point3, Vec3), at: Point3) -> Option<f64> {
    if e.start().id() == e.end().id() {
        return Some(0.0);
    }
    let from = |p: Point3| {
        let w = p - foot;
        w - axis * (w.dot(axis) / axis.dot(axis))
    };
    let x = from(e.start().point());
    let y = axis.cross(x) / axis.length();
    let turn = |p: Point3| {
        let w = from(p);
        fmath::atan2(w.dot(y), w.dot(x)).rem_euclid(TAU)
    };
    Some(outside(turn(at), turn(e.end().point()), turn(middle(e)?)))
}

/// How far the angle `at` is outside the turn from 0 to `end` that `through` is in, all in `[0, tau]`.
fn outside(at: f64, end: f64, through: f64) -> f64 {
    if (at <= end) == (through <= end) {
        0.0
    } else if at > end {
        (at - end).min(TAU - at)
    } else {
        at.min(end - at)
    }
}

/// The pieces of `curve` over `span` that meet none of the rulings `ends`, each by its middle and its
/// length; what is within `tol` of a ruling is left out.
///
/// # Errors
///
/// [`Unread::Unsettled`] where a piece that is neither is too short in the parameter to cut: it can be
/// longer than `tol`.
fn clear_pieces(
    curve: &Curve,
    span: (f64, f64),
    ends: &[(Point3, Vec3)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Point3, f64)>, Unread> {
    let mut out = Vec::new();
    let mut open = vec![span];
    while let Some((lo, hi)) = open.pop() {
        budget.charge(1)?;
        stop.check()?;
        let mid = 0.5 * (lo + hi);
        match Parted::of(curve, (lo, hi), ends, tol) {
            Parted::Clear => {
                let at = curve.point(mid);
                let long = (curve.point(hi) - at).length() + (at - curve.point(lo)).length();
                out.push((at, long));
            }
            Parted::Open if mid > lo && mid < hi => open.extend([(mid, hi), (lo, mid)]),
            Parted::Open => return Err(Unread::Unsettled),
            Parted::Within => {}
        }
    }
    Ok(out)
}

/// How a piece of a cut's boundary lies to the rulings that part the side.
enum Parted {
    /// It meets none of them.
    Clear,
    /// All of it is within the resolution of one.
    Within,
    /// Neither is known.
    Open,
}

impl Parted {
    fn of(curve: &Curve, (lo, hi): (f64, f64), ends: &[(Point3, Vec3)], tol: f64) -> Self {
        let at = curve.point(0.5 * (lo + hi));
        let rate = curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d[0];
        let mut clear = true;
        for &(p, along) in ends {
            let far = (at - p).cross(along).length();
            let sway = rate.cross(Vec3::new(along.x, along.y, along.z).map(Ivl::from));
            // no point of the piece is further than this from its middle, seen along the ruling
            let sway = 0.5 * (hi - lo) * sway.norm_squared().hi.max(0.0).sqrt();
            if far + sway <= tol {
                return Self::Within;
            }
            clear &= far > sway;
        }
        if clear { Self::Clear } else { Self::Open }
    }
}

/// The middle of an edge.
pub(super) fn middle(e: Edge<'_>) -> Option<Point3> {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(0.5 * (interval.min() + interval.max())))
        }
        EdgeShape::Collapsed => None,
    }
}

/// The rule of an edge of the wall on the bore `by`.
pub(super) fn bore(body: &Brep, by: FaceId) -> Option<Rule> {
    let (o, a, _, _) = wrap::cylinder_of(body, by)?;
    Some(Rule::Bore(o, a))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line;

    const TOL: f64 = 1e-5;

    /// A line along x is parted by an upright at x = 0: each side of it is a stretch, and not what is within
    /// the tolerance of it. Where the parameter is too large to cut a piece any shorter, nothing is said.
    #[test]
    fn a_stretch_that_cannot_be_parted_is_not_left_out() {
        let parted = |from: f64, span: (f64, f64)| {
            let line = Line::new(Point3::new(-from, 0.0, 0.0), Vec3::X).unwrap();
            clear_pieces(
                &Curve::Line(line),
                span,
                &[(Point3::new(0.0, 0.0, 5.0), Vec3::Z)],
                TOL,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        let sides = |span| {
            let of = parted(0.0, span).unwrap();
            (
                of.iter().filter(|(at, _)| at.x < 0.0).count() > 0,
                of.iter().filter(|(at, _)| at.x > 0.0).count() > 0,
            )
        };
        assert_eq!(sides((-1.0, 2.0)), (true, true));
        assert_eq!(sides((-1.0, 0.5 * TOL)), (true, false));
        assert_eq!(sides((-0.5 * TOL, 0.5 * TOL)), (false, false));
        // the numbers about 1e17 are 16 apart
        assert_eq!(
            parted(1e17, (1e17 - 32.0, 1e17 + 32.0)),
            Err(Unread::Unsettled)
        );
    }

    #[test]
    fn an_angle_just_past_a_turn_is_nearest_it() {
        // the turn from 0 to 1, and the rest of it the other way
        for (at, end, through, want) in [
            (0.5, 1.0, 0.5, 0.0),
            (1.0 + 1e-12, 1.0, 0.5, 1e-12),
            (TAU - 1e-12, 1.0, 0.5, 1e-12),
            (3.0, 1.0, 2.0, 0.0),
            (1.0 - 1e-12, 1.0, 2.0, 1e-12),
            (1e-12, 1.0, 2.0, 1e-12),
        ] {
            assert!((outside(at, end, through) - want).abs() < 1e-14, "{at}");
        }
    }
}
