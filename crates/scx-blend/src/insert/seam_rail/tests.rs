// Written for solidcorex. Apache-2.0.
//! What reaches a seam's reader of a rail that is a line of the support's own net (issue 3647).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::super::{Reach, vertex_reach};
use super::*;
use scx_brep::seam::{SeamEdge, seam_edges};
use scx_brep::{Brep, Document};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Surface, pcurve_of};
use scx_testkit::bodies::net_tube;
use std::sync::Arc;

/// The fit's tolerance.
const TOL: f64 = 5e-6;

/// A tube 1 high over a square of side 2 rounded by four parabolas, its height the net's `v`.
pub(in crate::insert) fn tube() -> (Brep, NurbsSurface<3>) {
    let c = [[1.0, -1.0], [1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0]];
    let mid = |k: usize| [0, 1].map(|x| 0.5 * (c[k % 4][x] + c[(k + 1) % 4][x]));
    let ring = (0..4)
        .flat_map(|k| [mid(k), c[(k + 1) % 4]])
        .chain([mid(0)]);
    let points = ring
        .flat_map(|[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let net = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        None,
    )
    .unwrap()
    .with_periods();
    let cap = |z: f64, out: Vec3| Frame::new(Point3::new(0.0, 0.0, z), out, Vec3::X).unwrap();
    let doc = Document::default();
    let caps = [cap(0.0, -Vec3::Z), cap(1.0, Vec3::Z)];
    let body = net_tube(&net, caps, &doc).unwrap().finish(&doc).unwrap().0;
    (body, net)
}

/// The rail the support's contact at height `contact` and a finer fit at height `fit` give, as
/// `net_rails` states it: a closed form with 0 for its gap.
fn rail(body: &Brep, net: &NurbsSurface<3>, contact: f64, fit: f64) -> FaceRail {
    let over = Extent1d::new(0.0, 4.0).unwrap();
    let mut row = net.iso(ParamAxis::V, fit).unwrap();
    for k in 0..4 {
        for part in [0.25, 0.5, 0.75] {
            row = row.insert_knot(f64::from(k) + part, 1).unwrap();
        }
    }
    let ends = [over.min(), over.max()].map(|u| Point2::new(u, contact));
    let mut free = |_| Ok::<(), ()>(());
    let line = crate::rail_line::beside(net, &row, over, ends, TOL, &mut free);
    let curve = Curve::Nurbs(Arc::new(line.unwrap().unwrap()));
    let wall = Surface::Nurbs(Arc::new(net.clone()));
    let on = pcurve_of(&curve, &wall, over, body.resolution()).unwrap();
    let is_wall = |s: &Surface| matches!(s, Surface::Nurbs(_));
    FaceRail {
        face: body.faces().find(|f| is_wall(f.surface())).unwrap().id(),
        curve,
        over,
        on_blend: on.clone(),
        on_support: on,
        closed_form: true,
        bound: Some(0.0),
        pole: false,
    }
}

fn seam(body: &Brep, r: &FaceRail) -> SeamEdge {
    let zone = body.resolution().zone().mm();
    let found = seam_edges(&body.edit(), r.face(), zone).unwrap();
    assert_eq!(found.len(), 1);
    found.into_iter().next().unwrap()
}

fn read(r: &FaceRail) -> OnWall<'_> {
    OnWall {
        curve: r.curve(),
        pcurve: r.on_support(),
        over: r.over(),
        gap: stated(r, false, false),
        held: [None; 2],
    }
}

/// The contact 3e-6 above the wall's side and the fit 7e-6: the line lies at the contact, its pcurve on
/// the side, and the 0 stated is 3e-6. With the contact on the side and the fit 4e-6 above it the line is
/// the side itself.
#[test]
fn a_gap_nobody_measured_is_measured_before_a_seam_is_read() {
    let (body, net) = tube();
    for (contact, fit, gap) in [(3e-6, 7e-6, 3e-6), (0.0, 4e-6, 0.0)] {
        let r = rail(&body, &net, contact, fit);
        let s = seam(&body, &r);
        assert_eq!(r.on_support().point(1.3).y, 0.0);
        assert!((r.curve().point(1.3).z - contact).abs() < 1e-15);
        let mut on = read(&r);
        assert_eq!(on.gap, Bound::Unknown);
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let first = s.piece.meets(&on, &mut all, &stop).unwrap();
        assert!(matches!(first, Met::Undecided(_)), "{first:?}");
        let mut own = Budget::new(1 << 20);
        let again = measured(&s.piece, &mut on, &mut own, &stop).unwrap();
        assert!(again.is_some());
        let Bound::Proved(got) = on.gap else {
            unreachable!("{:?}", on.gap)
        };
        assert!(
            got >= gap - 1e-15 && got < gap + 1e-6,
            "{got:e} for {gap:e}"
        );

        // on what it took it comes out the same, on one unit less it has run out
        let took = own.used();
        let mut on = read(&r);
        let same = measured(&s.piece, &mut on, &mut Budget::new(took), &stop).unwrap();
        assert_eq!(same, again);
        let mut on = read(&r);
        let short = measured(&s.piece, &mut on, &mut Budget::new(took - 1), &stop);
        assert_eq!(short, Err(Unread::Exhausted));
        let halted = Stop::new();
        halted.set();
        let mut on = read(&r);
        let ended = measured(&s.piece, &mut on, &mut all, &halted);
        assert_eq!(ended, Err(Unread::Stopped));
    }
}

/// A 0 is a measure where the rail isn't a closed form or its face is an exact round, and what a sampled
/// face states is sampled.
#[test]
fn only_a_closed_form_s_zero_on_a_net_is_no_measure() {
    let (body, net) = tube();
    let mut r = rail(&body, &net, 3e-6, 7e-6);
    assert_eq!(stated(&r, false, false), Bound::Unknown);
    assert_eq!(stated(&r, false, true), Bound::Proved(0.0));
    assert_eq!(stated(&r, true, false), Bound::Sampled(0.0));
    r.closed_form = false;
    assert_eq!(stated(&r, false, false), Bound::Proved(0.0));
    (r.closed_form, r.bound) = (true, Some(4e-6));
    assert_eq!(stated(&r, false, false), Bound::Proved(4e-6));
    r.bound = None;
    assert_eq!(stated(&r, false, false), Bound::Unknown);
}

/// How near a rolled-on piece's end and another rail's are one vertex no longer grows by the round's
/// distance from the wall's line: the other's reach 2e-5, the insert's whole reach 3e-5.
#[test]
fn a_rolled_on_end_reaches_by_the_walls_gap_alone() {
    let one = |gap: f64, d: f64, whole: f64| {
        Reach::Local(vertex_reach(TOL, gap).min(whole)).holds(d, Some(2e-5), whole)
    };
    for (d, now, before) in [
        (1.9e-5, true, true),
        (2.2e-5, false, true),
        (2.5e-5, false, false),
    ] {
        assert_eq!(
            (one(0.0, d, 3e-5), one(4e-6, d, 3e-5)),
            (now, before),
            "{d}"
        );
        // and where the whole reach is 2e-5 the two are the same
        assert_eq!(one(0.0, d, 2e-5), one(4e-6, d, 2e-5), "{d}");
    }
}
