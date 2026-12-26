// Written for solidcorex. Apache-2.0.

//! Row `PF7913`: what a still ball's run on a net adds to the reach its new vertices are one
//! within. The part is the bare plate of `tests/strip_beside_round.rs`: a cubic side rounded by
//! 2, whose round is under Prove a net to 6e-8 of the canal it stands for, and the end's tangent
//! chain rounded by 2 too, whose ball stands still along the end arc.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::closed::{NET_SHARE, REACH_SHARE};
use crate::insert::{Reach, vertex_reach};
use crate::{BlendAsk, Size, blend, plan};

/// The edge of `b` whose middle is nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let off = |shape: &EdgeShape| match shape {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - p).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| off(a.shape()).total_cmp(&off(b.shape())))
        .unwrap()
        .id()
}

/// The net's distance from the ball, many times the share the rest of a closed form's
/// bound may add, is all in the reach: two rail ends that far apart and a hair less than the
/// four tolerances more are one vertex, a hair past the whole reach two, and so against a
/// vertex an exact run made.
#[test]
fn a_net_s_distance_from_the_ball_is_in_the_reach_of_its_vertices() {
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(38.0, 0.0)),
        Segment::line(p(38.0, 0.0), p(38.0, 20.0)),
        Segment::cubic(p(38.0, 20.0), p(26.0, 29.0), p(13.0, 29.0), p(0.0, 29.0)),
        Segment::line(p(0.0, 29.0), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let plate = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let ask = |edges| {
        [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }]
    };
    // the cubic's middle: (38 + 3 * 26 + 3 * 13) / 8, (20 + 7 * 29) / 8
    let side = edge_at(&plate, [19.375, 27.875, 10.0]);
    let rounded = blend(&plate, &ask(vec![side]), &mut plain.cx(&doc))
        .unwrap()
        .done
        .body;
    let q = 2.0 - 2.0_f64.sqrt();
    let end = vec![
        edge_at(&rounded, [38.0, 8.75, 10.0]),
        edge_at(&rounded, [38.0, 20.0 - q / 0.8, 10.0 - q]),
        edge_at(&rounded, [38.0, 20.0, 4.0]),
    ];
    let tolerance = Length::from_mm(5e-6);
    let tol = tolerance.mm();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let made = plan(&rounded, &ask(end), tolerance, &mut budget, &stop).unwrap();
    let runs = made.chains()[0].trace().unwrap().runs();
    let on_net: Vec<_> = runs
        .iter()
        .filter(|r| r.closed().is_some_and(|c| c.fit > 0.0))
        .collect();
    let [run] = on_net[..] else {
        panic!("{} runs on a net", on_net.len());
    };
    let (fit, cap) = (run.closed().unwrap().fit, REACH_SHARE * tol);
    assert!(fit > 10.0 * cap, "the distance {fit:e} is no test");
    assert!(run.bound() <= NET_SHARE * tol, "{:e}", run.bound());
    let one = run.one_point(tol);
    assert!(one >= 4.0 * tol + fit && one <= 4.0 * tol + fit + cap + 1e-19);
    let exact = vertex_reach(tol, 0.0);
    let hair = 1e-3 * fit;
    for other in [one, exact] {
        let is_one = |d: f64| Reach::Local(one).holds(d, Some(other), 1.0);
        assert!(is_one(4.0 * tol + 0.5 * fit), "within the net's distance");
        assert!(is_one(one - hair));
        assert!(!is_one(one + hair));
    }
    // two exact runs' ends that far apart are two
    assert!(!Reach::Local(exact).holds(4.0 * tol + 0.5 * fit, Some(exact), 1.0));
}
