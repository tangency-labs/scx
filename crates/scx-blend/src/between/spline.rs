// Written for solidcorex. Apache-2.0.
//! Sides with spline walls. A copy of a cylinder, a cone or a plane is read as what it copies
//! ([`copies`]), beside another copy or beside a wall stored as itself, so that the same shape gets
//! the same round however it is stored. For two curved profiles the offsets
//! in a section give the centres. Each contact runs along an entire ruling, so its
//! distance can be bounded without interpolating between sampled stations.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_surface::Surface;

use super::lid::Work;
use super::{Asked, BetweenAsk, BetweenError, Filled};
use crate::flat;

mod profile;

/// The filling between sides of which at least one face is a net. `None` where the sides are neither
/// copies of walls stored as themselves nor all nets: then the net is no wall.
pub(super) fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Filled>, BetweenError> {
    let before = budget.uncounted();
    let read = copies(body, sides, budget, cx);
    cx.scratch
        .note_charged(budget.uncounted().saturating_sub(before));
    if let Some((on, changes)) = read? {
        // No asked face is a net now. The rewrite kept their ids.
        let mut done = super::fill_as_asked(&on, sides, gap, asks, budget, cx)?;
        let mut work = Work {
            budget,
            stop: cx.stop,
        };
        done.changes = super::then(changes, done.changes, &done.body, &mut work)?;
        return Ok(Some(done));
    }
    if !sides.iter().flatten().all(|&f| is_net(body, f)) {
        return Ok(None);
    }
    // Beside any other net the free side is the ball's arc.
    super::rolled_only(gap, asks)?;
    // A law is a height along two cylinders.
    if let Some(a) = gap.iter().find(|a| a.from.is_some()) {
        return Err(BetweenError::SizeKind { ask: a.ask });
    }
    let before = budget.uncounted();
    let done = profile::fill(body, sides, gap, asks, budget, cx);
    cx.scratch
        .note_charged(budget.uncounted().saturating_sub(before));
    done.map(Some)
}

/// Whether `face` lies on a net.
pub(super) fn is_net(body: &Brep, face: FaceId) -> bool {
    body.face(face)
        .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// Pays `units` before a walk over as many control points, edges or fins, on the operation's
/// one budget, and polls the stop.
fn paid(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BetweenError> {
    stop.check()?;
    budget.charge(units as u64).map_err(BetweenError::Exhausted)
}

/// The control points of an edge's curve.
fn poles(shape: &EdgeShape) -> usize {
    match shape {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => n.points().len(),
        _ => 0,
    }
}

/// Pays for one walk over a face: its surface's control points, and for each of its uses
/// the edge, its fins and the control points of its curve and its image.
fn face_paid(face: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), BetweenError> {
    let net = match face.surface() {
        Surface::Nurbs(net) => net.points().points().len(),
        _ => 0,
    };
    paid(1 + net, budget, stop)?;
    for u in face.uses() {
        let edge = u.edge();
        let image = match u.geom() {
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(n),
                ..
            } => n.points().len(),
            _ => 0,
        };
        let units = 1 + edge.fins().len() + poles(edge.shape()) + image;
        paid(units, budget, stop)?;
    }
    Ok(())
}

/// Put only proved cylinders, cones and planes, and the planar ends across their edges, on their
/// analytic surfaces. A NURBS twin can have nets on the plate and caps too. `None` where an asked
/// face is a net of another shape, or stored as a surface no wall is.
fn copies(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, scx_brep::Changes)>, BetweenError> {
    // no copy is read as its cylinder then
    if !cx.promotes() {
        return Ok(None);
    }
    let asked: BTreeSet<_> = sides.iter().flatten().copied().collect();
    let mut ends = BTreeSet::new();
    let mut with = Vec::new();
    let read = |face: FaceId, budget: &mut Budget| {
        // its cover, its fit, its edges' check and the faces across them
        face_paid(
            body.face(face).ok_or(BetweenError::NoFace { face })?,
            budget,
            cx.stop,
        )?;
        let s = flat::straight_surface(body, face, budget, cx).map_err(|why| match why {
            flat::Halt::Exhausted(e) => BetweenError::Exhausted(e),
            flat::Halt::Stopped => BetweenError::Stopped,
        })?;
        cx.stop.check()?;
        // An edge check can also decline a replacement on a spent budget.
        budget.charge(0).map_err(BetweenError::Exhausted)?;
        Ok::<_, BetweenError>(s)
    };
    for &face in &asked {
        let stored = body.face(face).ok_or(BetweenError::NoFace { face })?;
        match stored.surface() {
            Surface::Nurbs(_) => {
                let Some(s @ (Surface::Cylinder(_) | Surface::Cone(_) | Surface::Plane(_))) =
                    read(face, budget)?
                else {
                    return Ok(None);
                };
                with.push((face, s));
            }
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Plane(_) => {
                face_paid(stored, budget, cx.stop)?;
            }
            _ => return Ok(None),
        }
        for u in stored.uses() {
            ends.extend(u.edge().fins().map(|fin| fin.face));
        }
    }
    for &face in ends.difference(&asked) {
        if let Some(s @ Surface::Plane(_)) = read(face, budget)? {
            with.push((face, s));
        }
    }
    match flat::put_on_under(body, &with, budget, cx) {
        Ok(done) => Ok(Some(done)),
        Err(scx_local::LocalError::Stopped) => Err(BetweenError::Stopped),
        Err(_) if budget.used() >= budget.limit() => Err(BetweenError::Exhausted(Exhausted {
            limit: budget.limit(),
        })),
        Err(_) => Err(BetweenError::Definition),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    /// A block with one curved wall. A stop that is set, or a grant of one unit, ends the call at
    /// the wall's first payment, whether it is first tried as a copy of a cylinder or not.
    #[test]
    fn a_stop_or_a_short_grant_ends_either_reading_at_its_first_payment() {
        let doc = Document::default();
        let at = |x: f64, y: f64| Point2::new(x, y);
        let rim = Segment::bezier(&[
            at(9.0, -3.0),
            at(0.0, -1.5),
            at(-3.0, 0.0),
            at(0.0, 1.5),
            at(9.0, 3.0),
        ])
        .unwrap()
        .reversed();
        let outer = vec![
            rim,
            Segment::line(rim.end(), at(20.0, -3.0)),
            Segment::line(at(20.0, -3.0), at(20.0, 3.0)),
            Segment::line(at(20.0, 3.0), rim.start()),
        ];
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(5.0));
        let clear = Stop::new();
        let set = Stop::new();
        set.set();
        let mut scratch = Scratch::new();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &clear, &NoTrace);
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
            .unwrap()
            .body;
        let curved = |f: &Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
        let wall = body.faces().find(curved).unwrap().id();
        let other = body.faces().find(|f| !curved(f)).unwrap().id();
        for plain in [true, false] {
            let settings = Settings::new().with_geometry_promotion_disabled(plain);
            let mut read = |limit: u64, stop: &Stop| {
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let mut budget = Budget::new(limit);
                // only a pair of nets is read as profiles
                let sides = [vec![wall], vec![if plain { wall } else { other }]];
                let done = fill(&body, &sides, &[], &[], &mut budget, &mut cx);
                (done.map(|_| ()), budget.used())
            };
            let (stopped, used) = read(u64::MAX, &set);
            assert!(matches!(stopped, Err(BetweenError::Stopped)), "{plain}");
            assert_eq!(used, 0);
            // The wall and its ten control points. As a copy, the flat face comes first: itself,
            // and then the rim, its two fins and its points.
            let (short, used) = read(1, &clear);
            assert!(matches!(short, Err(BetweenError::Exhausted(_))), "{plain}");
            assert_eq!(used, if plain { 11 } else { 14 });
        }
    }
}
