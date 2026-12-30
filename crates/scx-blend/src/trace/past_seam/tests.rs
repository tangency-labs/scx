// Written for solidcorex. Apache-2.0.
//! Where a spine run on past its edge crosses a seam, and which crossings keep the run's spine.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::Document;
use scx_brep::EdgeId;
use scx_curve::{Curve2, Line, Line2};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Plane;
use scx_surface::blend::Side;
use scx_testkit::bodies::made;

use super::*;

/// A reading of the seam at 0.55 that has no foot over `unread`.
fn read(unread: [f64; 2]) -> impl FnMut(f64) -> Result<Option<f64>, TraceError> {
    move |t| Ok((!(unread[0]..=unread[1]).contains(&t)).then_some(0.55 - t))
}

#[test]
fn a_place_not_read_does_not_move_the_crossing() {
    let clear = crossing([0.0, 1.0], read([2.0, 3.0])).unwrap();
    assert!(
        matches!(clear, Crossed::At(t) if (t - 0.55).abs() < 1e-15),
        "{clear:?}"
    );
    // the crossing itself lies where nothing is read
    let lost = crossing([0.0, 1.0], read([0.4, 0.6])).unwrap();
    assert!(
        matches!(lost, Crossed::Unread(t) if (0.4..=0.6).contains(&t)),
        "{lost:?}"
    );
    // a first halving that is not read, the crossing past it
    let bracket = [35.0 / 64.0, 36.0 / 64.0];
    let mid = f64::midpoint(bracket[0], bracket[1]);
    let lost = crossing([0.0, 1.0], read([mid - 1e-4, mid + 1e-4])).unwrap();
    assert_eq!(lost, Crossed::Unread(mid));
    // read on one side alone
    assert_eq!(crossing([0.0, 1.0], read([0.5, 1.0])).unwrap(), Crossed::No);
}

/// A block over x from -5 to 5 with an edge along x at y = z = 0, as drawn or as nets.
fn block(nets: bool) -> (Brep, EdgeId, [FaceId; 2]) {
    let at = Frame::new(Point3::new(-5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let size = [10.0, 10.0, 10.0].map(Length::from_mm);
    let drawn = made::block(&at, size, &Document::default()).unwrap().body;
    let low = drawn.bounding_box().unwrap().min();
    let body = if nets {
        scx_bodyq::nurbs_twin(&drawn, &[]).unwrap().body
    } else {
        drawn
    };
    let on = |e: &scx_brep::Edge<'_>| match e.shape() {
        scx_brep::EdgeShape::Curve { curve, interval } => {
            let q = curve.point(interval.mid());
            q.x.abs() < 1e-3 && (q.y - low.y).abs() < 1e-3 && (q.z - low.z).abs() < 1e-3
        }
        scx_brep::EdgeShape::Collapsed => false,
    };
    let e = body.edges().find(on).unwrap();
    let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    (body.clone(), e.id(), [faces[0], faces[1]])
}

/// The spine along that edge up to `x`, on from there by its tangent line leaning `lean` off the walls.
fn spine(at: Point3, x: f64, lean: f64) -> Spine {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![[at.x, at.y, at.z], [x, at.y, at.z]];
    let own = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let on = Line::new(
        Point3::new(x, at.y, at.z),
        Vec3::new(1.0, -lean, -lean) * (x - at.x),
    );
    Spine::from(own)
        .joined(true, 1.0, Curve::Line(on.unwrap()), 0.0, true, 1e-6)
        .unwrap()
}

/// The crossing of that spine, ended at `x`, with a seam 0.5 past there, the next wall `gap` off the
/// spine, so that no curve goes on from the crossing where that is not nothing.
fn past(nets: bool, x: f64, lean: f64, gap: f64) -> Result<Option<f64>, TraceError> {
    let (body, e, faces) = block(nets);
    let scx_brep::EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
        panic!("a collapsed edge");
    };
    let mid = curve.point(interval.mid());
    let start = Point3::new(-4.0, mid.y, mid.z);
    let spine = spine(start, x, lean);
    let rail = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
    let flat = |z: f64, n: Vec3| {
        let at = Frame::new(Point3::new(0.0, mid.y, mid.z + z), n, Vec3::X).unwrap();
        Support::new(
            Arc::new(Surface::Plane(Plane::new(at))),
            Side::Front,
            rail.clone(),
        )
    };
    let old = flat(0.0, Vec3::Z);
    let seam = Line::new(Point3::new(x + 0.5, mid.y, mid.z), Vec3::Y).unwrap();
    let lead = RolledOff {
        surface: old.shared().clone(),
        seam: Curve::Line(seam),
        span: [0.0, 1.0],
        // into the wall is z cross y, down x
        fin: Sense::Forward,
        seed: Point2::ORIGIN,
        on: [None; 2],
        vertex: None,
        before: None,
    };
    let (onto, kept) = (flat(gap, Vec3::Z), flat(0.0, Vec3::Y));
    let got = over(
        &body,
        &e.into(),
        &spine,
        (1, 1.0, 1.0 + 1.0 / (x - start.x)),
        &lead,
        faces,
        [&onto, &kept],
        [Point2::ORIGIN; 2],
        1e-5,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    Ok(got.map(|(on, t)| on.point(t).x))
}

/// The seam is crossed at a known place and the next wall is not there: the piece is refused whatever
/// its walls are stored as, and goes on from there where the wall is.
#[test]
fn a_known_crossing_not_followed_on_is_refused_on_nets_too() {
    for nets in [false, true] {
        let on = past(nets, 1.0, 0.0, 0.0).unwrap();
        assert!(on.is_some_and(|x| (x - 1.5).abs() < 1e-9), "{nets}: {on:?}");
        let lost = past(nets, 1.0, 0.0, 3.0);
        assert!(
            matches!(lost, Err(TraceError::SeamCrossing { .. })),
            "{nets}: {lost:?}"
        );
    }
}

/// Only a spine that went off its walls where a net of them ends keeps the run's: not one that ends
/// inside the nets, nor one still on them, nor one on drawn walls.
#[test]
fn a_spine_off_its_walls_past_a_nets_end_keeps_the_runs() {
    assert_eq!(past(true, 5.0, 0.01, 3.0), Ok(None));
    for (nets, x, lean) in [(true, 1.0, 0.01), (true, 5.0, 0.0), (false, 5.0, 0.01)] {
        let got = past(nets, x, lean, 3.0);
        assert!(
            matches!(got, Err(TraceError::SeamCrossing { .. })),
            "{nets} {x} {lean}: {got:?}"
        );
    }
}

/// A square tube round y, from its corner at the origin along x first: at its far cut a step on along it
/// goes over the end of a net that has one, and round where the net says it closes.
#[test]
fn a_step_over_the_cut_of_a_closed_net_leaves_nothing() {
    let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)];
    let points = (corners.iter())
        .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(5, 2, points).unwrap(),
        None,
    );
    let open = n.unwrap();
    let round = open.clone().with_period(ParamAxis::U).unwrap();
    // the last side runs down z; across the tube is y, whose ends both have
    let (far, near) = (Point2::new(4.0, 0.5), Point2::new(0.0, 0.5));
    let side = Point2::new(0.5, 1.0);
    for (net, ends) in [(open, true), (round, false)] {
        let s = Surface::Nurbs(Arc::new(net.clone()));
        let out = |foot, by| leaves(&s, &net, foot, by);
        assert_eq!(out(far, -Vec3::Z * 0.1), ends);
        assert_eq!(out(near, -Vec3::X * 0.1), ends);
        assert!(!out(far, Vec3::Z * 0.1) && !out(near, Vec3::X * 0.1));
        assert!(out(side, Vec3::Y * 0.1));
    }
}
