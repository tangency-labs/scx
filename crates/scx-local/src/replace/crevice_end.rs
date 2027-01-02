// Written for solidcorex. Apache-2.0.
//! The edge at the end of a closed crevice (#3608).
//!
//! A union closes the crevice beside two walls that touch, and where the walls end in one plane
//! (the tops of two bosses) a short arc of one of them, or after a later cut the chord across the
//! crevice, parts the two ends' faces. Its two faces are
//! one plane and have no section, but the wall it runs along has one with that plane: where the
//! wall moves, or both faces together, the edge is that section between its new ends. It places no
//! vertex: the walls' other edges do, and its two faces count there as the one plane they are.
//!
//! Two faces that the change moves apart would leave a step at the edge ([`super::step`] builds none
//! there): refused, naming both ([`super::ReplaceRefusal::GapEndsPart`]).

use std::collections::BTreeSet;

use scx_brep::{EdgeId, EdgeShape, Face, FaceId};
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::Work;
use super::flip::plane;
use crate::crevice::Halted;
use crate::error::LocalError;

/// The two faces of an edge at a crevice's end and the wall it runs along.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct CreviceEnd {
    pub(super) faces: [FaceId; 2],
    pub(super) wall: FaceId,
    /// Whether the two faces are one plane after the change too.
    pub(super) together: bool,
}

/// Where `p` goes on `s`, a plane or a cylinder, by the shortest way.
fn foot(s: &Surface, p: Point3) -> Option<Point3> {
    match s {
        Surface::Plane(k) => {
            let (o, n) = (k.frame().origin(), k.frame().z().as_vec());
            Some(p - n * (p - o).dot(n))
        }
        Surface::Cylinder(k) => {
            let (w, z) = (p - k.frame().origin(), k.frame().z().as_vec());
            let out = w - z * w.dot(z);
            let r = out.length();
            (r > 0.0).then(|| p + out * (k.radius().mm() / r - 1.0))
        }
        _ => None,
    }
}

impl Work<'_, '_> {
    /// `e` as the edge at a closed crevice's end, its two faces one plane before the change
    /// (module docs). Each edge round its ends is paid for before it is read.
    pub(super) fn crevice_end(&mut self, e: EdgeId) -> Result<Option<CreviceEnd>, LocalError> {
        // a comparison of two planes, as the walk over the edges round it makes of their faces
        let Some((faces, at, together)) = self.in_one_plane(e) else {
            return Ok(None);
        };
        let (body, zone) = (self.body, self.res.zone().mm());
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        // the walls round both ends
        let mut round = [BTreeSet::new(), BTreeSet::new()];
        for (v, round) in [edge.start(), edge.end()].into_iter().zip(&mut round) {
            for x in v.edges() {
                self.pay_one()?;
                round.extend(x.fins().map(|f| f.face).filter(|f| !faces.contains(f)));
            }
        }
        let [first, last] = round;
        let surface = |f: FaceId| body.face(f).map(Face::surface);
        // a wall in two pieces, one at either end, is one
        let at_last =
            |f: FaceId| last.contains(&f) || last.iter().any(|&g| surface(g) == surface(f));
        let mut walls: Vec<FaceId> = Vec::new();
        for &f in &first {
            for _ in &last {
                self.pay_one()?;
            }
            if at_last(f) {
                walls.push(f);
            }
        }
        // Two of them touch beside the edge: from its middle to the one, and on to the other, is no
        // farther than the resolution. A cut that no gap ends in (a user's, across a boss's top) has
        // one wall at both its ends, or two that cross.
        let near = |f: FaceId, p: Point3| foot(surface(f)?, p);
        let apart = zone + rounding_of_copies((at[1] - Point3::ORIGIN).length()).mm();
        let mut best: Option<(f64, FaceId)> = None;
        for &f in &walls {
            for &g in walls.iter().filter(|&&g| g != f) {
                self.pay_one()?;
                let Some(on) = near(f, at[1]) else {
                    continue;
                };
                let touch = near(g, on).is_some_and(|q| q.distance(on) <= apart);
                let same = surface(f) == surface(g);
                let far = on.distance(at[1]);
                if touch && !same && best.is_none_or(|(d, _)| far < d) {
                    best = Some((far, f));
                }
            }
        }
        Ok(best.map(|(_, wall)| CreviceEnd {
            faces,
            wall,
            together,
        }))
    }

    /// One unit, before what it pays for.
    fn pay_one(&mut self) -> Result<(), Halted> {
        self.stop.check()?;
        Ok(self.budget.charge(1)?)
    }

    /// The two faces of `e` where they are one plane before the change, the edge's first point, middle
    /// and last, and whether they are one after it.
    fn in_one_plane(&self, e: EdgeId) -> Option<([FaceId; 2], [Point3; 3], bool)> {
        let edge = self.body.edge(e)?;
        let mut fins = edge.fins().map(|f| f.face);
        let (a, b, None) = (fins.next()?, fins.next()?, fins.next()) else {
            return None;
        };
        if a == b {
            return None;
        }
        let was = |f: FaceId| plane(self.body.face(f)?.surface());
        let now = |f: FaceId| plane(self.surface(f)?);
        let (old, new) = ([was(a)?, was(b)?], [now(a)?, now(b)?]);
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let at = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        let ends = [at[0], at[2]];
        // the old ends, gone with the first face's plane
        let gone = ends.map(|p| p - new[0].1 * (p - new[0].0).dot(new[0].1));
        let together = self.one_plane(new[0], new[1], gone);
        (self.one_plane(old[0], old[1], ends)).then_some(([a, b], at, together))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use std::collections::BTreeMap;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_testkit::bodies::made;

    use super::super::reach_extent_tests::beside_open;
    use super::*;

    /// A plate with two bosses of radius 3 that touch, and the edge between their tops.
    fn touching() -> (Brep, EdgeId) {
        let doc = Document::default();
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let size = [20.0, 20.0, 2.0].map(Length::from_mm);
        let mut body = made::block(&at(-10.0, -10.0, -2.0), size, &doc)
            .unwrap()
            .body;
        for x in [-3.0, 3.0] {
            let [r, h] = [3.0, 6.0].map(Length::from_mm);
            let boss = made::cylinder(&at(x, 0.0, -1.0), r, h, &doc).unwrap().body;
            let mut plain = PlainCx::new();
            let one = boolean(&body, &boss, BooleanOp::Union, &mut plain.cx(&doc));
            body = one.unwrap().body;
        }
        let flat = |f: FaceId| plane(body.face(f).unwrap().surface()).is_some();
        let between: Vec<EdgeId> = (body.edges())
            .filter(|e| e.start().point().z > 4.0 && e.fins().all(|f| flat(f.face)))
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(between.len(), 1);
        let e = between.into_iter().next().unwrap();
        (body, e)
    }

    /// What is read of the edge `e` with a grant of `units`, and what it took.
    fn read(
        (body, e): &(Brep, EdgeId),
        units: u64,
        stop: &Stop,
    ) -> (Result<Option<CreviceEnd>, ErrorKind>, u64) {
        let mut budget = Budget::new(units);
        let first = body.faces().next().unwrap().id();
        let mut work = beside_open(body, BTreeMap::new(), first, &mut budget, stop);
        let end = work.crevice_end(*e).map_err(|e| e.kind());
        (end, budget.used())
    }

    #[test]
    fn nothing_is_read_without_a_grant_or_past_a_stop() {
        let part = touching();
        let (end, all) = read(&part, u64::MAX, &Stop::new());
        let end = end.unwrap().unwrap();
        assert!(end.together && end.faces[0] != end.faces[1]);
        for units in 0..all {
            let (short, _) = read(&part, units, &Stop::new());
            assert_eq!(short, Err(ErrorKind::Exhausted), "{units} of {all}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(read(&part, u64::MAX, &stop), (Err(ErrorKind::Cancelled), 0));
    }
}
