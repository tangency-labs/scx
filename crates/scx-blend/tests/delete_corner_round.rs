// Written for solidcorex. Apache-2.0.
//! Delete Face on the rounds of a pocket corner (PF2808): a triangular pocket's floor edge on
//! its first side rounded R 3, then the upright corner at that side's end rounded R 5 in a
//! second ask, so the corner round runs down onto the floor round, tangent to it.
//!
//! - The corner round deleted: the walls close to their sharp corner and the floor round runs
//!   on to the far wall, ending on it in a quarter of the ellipse the wall cuts from its
//!   cylinder (a band closure, the wall the cap). The truth is the body rounded at the floor
//!   edge alone. The pin refuses this pick ("to remove a tangent chain of rounds, select all
//!   the round faces": its extended-surface rebuild does not enclose the loop); scx builds the
//!   truth (docs/12 `delete-corner-round-of-tangent-chain-refused`).
//! - The floor round deleted: the pin builds it, 174539.0622541749.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::delete_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{got} != {want} ({:e})",
        (got - want).abs() / want.abs()
    );
}

/// The edge of `b` whose middle is nearest `q`.
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - q).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// `b` with the edge nearest `q` rounded at `r`.
fn rounded(b: &Brep, q: [f64; 3], r: f64) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge_at(b, q)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The 80 x 80 x 30 block less the triangular pocket `[(-20,-20), (20,-20), (-20,25)]` from z
/// 10 up, its floor edge on the first side rounded R 3: the truth of the corner round deleted.
fn floor_rounded() -> Brep {
    let doc = Document::default();
    let at = Frame::new(Point3::new(-40.0, -40.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = made::block(&at, [80.0, 80.0, 30.0].map(mm), &doc)
        .unwrap()
        .body;
    let tri = [[-20.0, -20.0], [20.0, -20.0], [-20.0, 25.0]];
    let segs = (0..3)
        .map(|i| {
            let (a, b) = (tri[i], tri[(i + 1) % 3]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let floor = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let pocket = made::extrude(&region, &floor, made::Span::new(mm(0.0), mm(25.0)), &doc)
        .unwrap()
        .body;
    let cut = with_cx(|cx| boolean(&block, &pocket, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    rounded(&cut, [0.0, -20.0, 10.0], 3.0)
}

/// The round of radius `r` (a cylinder) of `b`.
fn round_of(b: &Brep, r: f64) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "rounds of r {r}: {found:?}");
    found[0]
}

/// `b` less `f`: a solid that the Full check finds clean, its volume `want`, `faces` faces.
fn deleted(b: &Brep, f: FaceId, want: f64, faces: usize) {
    let done = with_cx(|cx| delete_faces(b, &[f], cx)).unwrap_or_else(|e| panic!("{f:?}: {e:?}"));
    let full = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
    assert_eq!(full.class, Class::Solid);
    assert!(full.list.is_empty(), "{:?}", full.list);
    assert!(full.undecided.is_empty(), "{:?}", full.undecided);
    close(vol(&done.body), want);
    assert_eq!(done.body.faces().count(), faces);
}

/// PF2808: the corner round deleted gives the body rounded at the floor edge alone (it was a
/// `Defect(Pcurves(Winds))`: the floor round's new end took the three quarters of the ellipse
/// whose middle lies nearer the gap, round the far side of its cylinder).
#[test]
fn a_pocket_corner_round_on_a_floor_round_deleted_gives_the_floor_round_alone() {
    let floor = floor_rounded();
    let both = rounded(&floor, [20.0, -20.0, 20.0], 5.0);
    let want = vol(&floor);
    close(want, 174_076.106_217_098_45);
    deleted(&both, round_of(&both, 5.0), want, floor.faces().count());
}

/// The floor round deleted beside the corner round, as the pin builds it (174539.0622541749,
/// 11 faces).
#[test]
fn a_pocket_floor_round_under_a_corner_round_deleted_matches_the_pin() {
    let both = rounded(&floor_rounded(), [20.0, -20.0, 20.0], 5.0);
    deleted(&both, round_of(&both, 3.0), 174_539.062_254_174_9, 11);
}

/// Clip a radius 7 post about x = -1/4 to x >= -z/8. It meets
/// the block's sloping wall x = z/16 along a chord at z = 0.
fn clipped_post() -> Brep {
    let doc = Document::default();
    let pts = [[-0.625, -10.], [20., -10.], [20., 10.], [0.625, 10.]];
    let segs = pts
        .iter()
        .enumerate()
        .map(|(i, a)| {
            let b = pts[(i + 1) % pts.len()];
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let at = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let block = made::extrude(&region, &at, made::Span::new(mm(-12.), mm(12.)), &doc)
        .unwrap()
        .body;
    let axis = Frame::new(Point3::new(-0.25, 0., -2.), Vec3::Z, Vec3::X).unwrap();
    let post = with_cx(|cx| scx_make::cylinder(&axis, mm(7.), mm(14.), cx))
        .unwrap()
        .body;
    let z = Vec3::new(-0.125, 0., 1.);
    let cut = Frame::new(
        Point3::new(0., -15., 0.) - z * 5.,
        z,
        Vec3::new(1., 0., 0.125),
    )
    .unwrap();
    let side = made::block(&cut, [25., 30., 30.].map(mm), &doc)
        .unwrap()
        .body;
    let clipped = with_cx(|cx| boolean(&post, &side, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&block, &clipped, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// Integrate the circle segment to the right of distance d from
/// the axis. Below z = 0 the post lies entirely within the block.
/// From 0 to 12 add the clipped post, subtracting the portion
/// inside the wall up to the block's top at 10.
fn clipped_post_volume() -> f64 {
    let primitive = |d: f64| {
        let y = (49. - d * d).sqrt();
        49. * (d * scx_num::fmath::acos(d / 7.) - y) + y * y * y / 3.
    };
    let segment =
        |slope: f64, height: f64| (primitive(0.25 + slope * height) - primitive(0.25)) / slope;
    20. * 24. * 20. + segment(-0.125, 12.) - segment(0.0625, 10.)
}

/// The rolling round ends against the cylindrical chord round.
/// Healing their corner must take the short arc across the closed
/// spline's parameter cut. The other arc reverses the repaired loop.
#[test]
fn deleting_two_rounds_on_a_clipped_post_restores_the_solid() {
    let stock = clipped_post();
    let want = clipped_post_volume();
    close(vol(&stock), want);
    for y in [-7., 7.] {
        let ask = BlendAsk {
            edges: vec![edge_at(&stock, [-0.75, y, 6.]), edge_at(&stock, [0.; 3])],
            size: Size::Radius(mm(0.35)),
            section: Section::Circle,
        };
        let both = with_cx(|cx| blend(&stock, &[ask], cx)).unwrap().done.body;
        let pair: Vec<_> = both
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(pair.len(), 2);
        let single = with_cx(|cx| delete_faces(&both, &pair, cx)).unwrap().body;
        assert_eq!(single.faces().count(), 10);
        let full = with_cx(|cx| scx_check::check(&single, cx, Scope::Full)).unwrap();
        assert_eq!(full.class, Class::Solid);
        assert!(full.list.is_empty(), "{:?}", full.list);
        assert!(full.undecided.is_empty(), "{:?}", full.undecided);
        deleted(&single, round_of(&single, 0.35), want, 9);
    }
}
