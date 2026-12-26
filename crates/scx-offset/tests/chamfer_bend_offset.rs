// Written for solidcorex. Apache-2.0.
//! Row `PF7141`: offsets of a chamfer's face that bends over a joint of its edge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const SLANT: f64 = (22.266243 - 17.733757) / 60.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The pin's cut bar: a 40 x 6 bar rounded 1 along its four long edges, 40 long along y,
/// its end cut by the plane y = 20 + slope x.
fn cut_bar(slope: f64) -> Brep {
    let doc = Document::default();
    let profile = vec![
        Segment::line(q(-19.0, 0.0), q(19.0, 0.0)),
        Segment::arc(q(19.0, 1.0), q(19.0, 0.0), q(20.0, 1.0), Sense::Forward),
        Segment::line(q(20.0, 1.0), q(20.0, 5.0)),
        Segment::arc(q(19.0, 5.0), q(20.0, 5.0), q(19.0, 6.0), Sense::Forward),
        Segment::line(q(19.0, 6.0), q(-19.0, 6.0)),
        Segment::arc(q(-19.0, 5.0), q(-19.0, 6.0), q(-20.0, 5.0), Sense::Forward),
        Segment::line(q(-20.0, 5.0), q(-20.0, 1.0)),
        Segment::arc(q(-19.0, 1.0), q(-20.0, 1.0), q(-19.0, 0.0), Sense::Forward),
    ];
    // local (x, z), extruded from y = 40 down to y = 0
    let frame = Frame::new(
        Point3::new(0.0, 40.0, 0.0),
        -Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let bar = made::extrude(&region, &frame, Span::new(mm(0.0), mm(40.0)), &doc)
        .unwrap()
        .body;
    let c = [
        q(-30.0, -5.0),
        q(30.0, -5.0),
        q(30.0, 20.0 + 30.0 * slope),
        q(-30.0, 20.0 - 30.0 * slope),
    ];
    let cut = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(cut, vec![], doc.resolution()).unwrap();
    let cutter = made::extrude(&region, &Frame::WORLD, Span::new(mm(-5.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&bar, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The end rim's eight edges, in the slanted plane.
fn end_rim(b: &Brep, slope: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()]
                    .into_iter()
                    .all(|t| {
                        let p = curve.point(t);
                        (p.y - 20.0 - slope * p.x).abs() < 1e-9
                    })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn chamfer(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

/// The slanted end's rim chamfered 0.1: where the end's straight edges run into its rounded
/// corners the chamfer opens by 1.96e-5 mm, less than half a degree, and bends over the joint at
/// four of the eight. Each of its faces is offset by itself. By 0.5 to either side
/// it holds the distance at every point, read along the source's normal, and the normal with it.
/// By 0.9 inward the two faces that bend toward that side are refused as folded, by the bend's
/// own reach: the fitted face is what is read, not the blend it was fitted to (whose two pieces
/// can each go 1.2 and part along the joint).
#[test]
fn a_chamfer_that_bends_over_a_joint_offsets_as_far_as_its_bend() {
    let bar = cut_bar(SLANT);
    let ask = [chamfer(end_rim(&bar, SLANT), 0.1)];
    let out = with_cx(|cx| blend(&bar, &ask, cx)).unwrap().done.body;
    let faces: Vec<_> = (out.faces())
        .filter(|f| bar.face(f.id()).is_none() && matches!(f.surface(), Surface::Procedural(_)))
        .collect();
    assert_eq!((out.faces().count(), faces.len()), (18, 6));
    let mut folded = 0;
    for f in &faces {
        let over = f.uv_box().unwrap();
        for h in [-0.9, -0.5, 0.5, 0.9] {
            let got = scx_offset::offset_surface(
                f.surface(),
                mm(h),
                Some(over),
                5e-6,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let moved = match got {
                Ok(o) => o,
                Err(e) => {
                    assert!(h == -0.9 && format!("{e:?}").contains("Fold"), "{h}: {e:?}");
                    folded += 1;
                    continue;
                }
            };
            for i in 0..500 {
                let u = over.min().x + (over.max().x - over.min().x) * f64::from(i) / 500.0;
                for v in [0.1, 0.5, 0.9] {
                    let v = over.min().y + (over.max().y - over.min().y) * v;
                    let at = Point2::new(u, v);
                    let side = [Approach::Above; 2];
                    let n = f.surface().normal(at, side).unwrap().as_vec();
                    let m = moved.surface.normal(moved.map.apply(at), side).unwrap();
                    let gap =
                        moved.surface.point(moved.map.apply(at)) - (f.surface().point(at) + n * h);
                    assert!(gap.length() <= 5e-6, "{h} at {at:?}: {:e}", gap.length());
                    assert!((n - m.as_vec()).length() <= 1e-5, "{h} at {at:?}");
                }
            }
        }
    }
    assert_eq!(folded, 2);
}
