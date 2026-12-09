// Written for solidcorex. Apache-2.0.
//! Joins onto an edge two faces already bound (row PF2215): a sheet whose long edges lie on
//! one edge of each of two blocks is stitched to both, each of those edges left with three
//! fins in radial order (`Draft::order_fins`), the sheet's shell one with the blocks' outer
//! shells. A sheet lying along a block's face past the edge gives no proved order and stays
//! pending; a sheet inside a block's material meets another region and is refused.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{EdgePending, StitchError, StitchRefusal, StitchUnsupported, Want, stitch};
use scx_surface::Surface;
use scx_testkit::bodies::made;

/// The block `[0, 40] x [y, y + 10] x [z, z + 10]`.
fn block(y: f64, z: f64) -> Brep {
    let frame = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [40.0, 10.0, 10.0].map(Length::from_mm);
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

/// One NURBS face over `x` in `[0, 40]` (degree 1 in `u`), its section the Bezier curve of
/// the `(y, z)` points `ctl` (degree `ctl.len() - 1` in `v`).
fn strip(ctl: &[(f64, f64)]) -> Brep {
    let deg = ctl.len() - 1;
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut vk = vec![0.0; deg + 1];
    vk.extend(vec![1.0; deg + 1]);
    let v = KnotVector::new(deg, vk).unwrap();
    let points = [0.0, 40.0]
        .iter()
        .flat_map(|&x| ctl.iter().map(move |&(y, z)| [x, y, z]))
        .collect();
    let n = NurbsSurface::new(u, v, Net::new(2, ctl.len(), points).unwrap(), None).unwrap();
    let on = Surface::Nurbs(Arc::new(n.clone()));
    let loops = box_loops(&n.domain()).unwrap();
    iso_sheet(
        &on,
        &n,
        loops,
        true,
        &mut scx_num::budget::Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

/// The blend: from block A's edge `y = 10, z = 10` tangent to its top, to block B's edge
/// `y = 20, z = 15` tangent to its top.
fn blend() -> Brep {
    strip(&[(10.0, 10.0), (13.5, 10.0), (16.5, 15.0), (20.0, 15.0)])
}

fn run(bodies: &[&Brep]) -> Result<scx_stitch::Stitched, StitchError> {
    let doc = Document::default();
    stitch(bodies, Want::Closed, &mut PlainCx::new().cx(&doc))
}

/// The midpoints of the edges of more than two fins, each with its fin count.
fn radial_edges(b: &Brep) -> Vec<([f64; 3], usize)> {
    let mut out: Vec<([f64; 3], usize)> = b
        .edges()
        .filter(|e| e.fins().len() > 2)
        .map(|e| {
            let scx_brep::EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                panic!("a joined edge has a curve");
            };
            let p = curve.point(interval.mid());
            ([p.x, p.y, p.z], e.fins().len())
        })
        .collect();
    out.sort_by(|a, b| a.0[1].total_cmp(&b.0[1]));
    out
}

#[test]
fn a_blend_sheet_on_two_block_edges_joins_both_with_three_fins() {
    let (a, b, s) = (block(0.0, 0.0), block(20.0, 5.0), blend());
    for order in [[&a, &b, &s], [&s, &a, &b], [&b, &s, &a]] {
        let got = run(&order).unwrap();
        let body = &got.done.body;
        assert_eq!(body.faces().count(), 13);
        // Two solid regions and the outside, which one shell bounds: both blocks' outer
        // sides and the sheet's two.
        assert_eq!(body.regions().filter(|r| !r.is_outside()).count(), 2);
        assert_eq!(body.shells().count(), 3);
        let edges = radial_edges(body);
        assert_eq!(edges.len(), 2, "{edges:?}");
        for ((p, fins), want) in edges.iter().zip([[20.0, 10.0, 10.0], [20.0, 20.0, 15.0]]) {
            assert_eq!(*fins, 3);
            assert!(
                p.iter().zip(want).all(|(x, w)| (x - w).abs() < 1e-9),
                "{p:?}"
            );
        }
        // Only the two long edges: the sheet's ends at x = 0 and 40 stay open.
        assert_eq!(got.report.joined.len(), 2, "{:?}", got.report.joined);
        let doc = Document::default();
        let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    }
}

#[test]
fn a_sheet_along_a_block_face_past_its_edge_has_no_proved_order() {
    // The strip y in [5, 10] on block A's top: it and the top leave the edge y = 10 alike.
    let (a, s) = (block(0.0, 0.0), strip(&[(5.0, 10.0), (10.0, 10.0)]));
    match run(&[&a, &s]) {
        Err(StitchError::Unsupported(StitchUnsupported::Edges {
            why: EdgePending::Radial,
            ..
        })) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_sheet_inside_a_block_between_its_edges_meets_its_material() {
    // The diagonal from the edge y = 10, z = 10 to the edge y = 0, z = 0, inside block A.
    let (a, s) = (block(0.0, 0.0), strip(&[(10.0, 10.0), (0.0, 0.0)]));
    match run(&[&a, &s]) {
        Err(StitchError::Refused(StitchRefusal::RegionsMeet { .. })) => {}
        other => panic!("{other:?}"),
    }
}
