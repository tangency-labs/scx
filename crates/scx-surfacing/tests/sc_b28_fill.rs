// Written for solidcorex. Apache-2.0.
//! SolidCraft's fill of a rim with a spline side bulging off its plane (batch B28 of row
//! PF3018), restated on [`patch_edges`]. The test names its SolidCraft test and path.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::loft::{Loft, Section, loft};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_repair::Fill;
use scx_surfacing::fill::{PatchSpec, patch_edges};

/// A section in the plane `y = y0`, given as (x, z) points: its frame's x along z, its y along
/// x, so its normal is +y.
fn section(y0: f64, segs: Vec<Segment>) -> Section {
    let f = Frame::new(Point3::new(0.0, y0, 0.0), Vec3::Y, Vec3::Z).unwrap();
    Section::new(f, segs)
}

/// World (x, z) in a [`section`]'s coordinates.
fn xz(x: f64, z: f64) -> Point2 {
    Point2::new(z, x)
}

/// SolidCraft's `a_spline_edge_bulging_out_of_plane_is_never_given_a_flat_face`
/// (`crates/kernel-solidcore/src/fill.rs`), its one-span case: a 20 x 10 rim on z = 0 whose
/// side on y = 0 is a cubic with its second control point raised 1.5 (the walls below it 5
/// deep, here a loft from that side's section to a flat one at y = 10, its top taken off).
/// No plane holds the rim, so the patch is not a plane, and the patched body is a solid
/// clean under the Full check (its rim edges on the patch within tolerance, as SolidCraft
/// holds the peak and the edges to the face). SolidCraft's 64-span case (a narrow bump that
/// may be refused) needs a many-span spline side, which scx's profile segments do not carry:
/// not restated.
#[test]
fn a_spline_edge_bulging_out_of_plane_is_never_given_a_flat_face() {
    let doc = Document::default();
    let side = |top: Segment| {
        vec![
            Segment::line(xz(0.0, -5.0), xz(20.0, -5.0)),
            Segment::line(xz(20.0, -5.0), xz(20.0, 0.0)),
            top,
            Segment::line(xz(0.0, 0.0), xz(0.0, -5.0)),
        ]
    };
    let bump = Segment::Cubic {
        start: xz(20.0, 0.0),
        c1: xz(40.0 / 3.0, 0.0),
        c2: xz(20.0 / 3.0, 1.5),
        end: xz(0.0, 0.0),
    };
    let flat = Segment::line(xz(20.0, 0.0), xz(0.0, 0.0));
    let sections = [section(0.0, side(bump)), section(10.0, side(flat))];
    let solid = loft(&sections, &Loft::new(), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let near = |p: Point3| Extent3d::from_corners(p, p).unwrap();
    let top: Vec<_> = solid
        .faces_meeting(near(Point3::new(10.0, 5.0, 0.0)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1, "{top:?}");
    let open = scx_local::remove_faces(&solid, &top, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    // Picks on the rim: the bump's middle and the other three sides'.
    let rim = [
        Point3::new(10.0, 0.0, 0.5625),
        Point3::new(20.0, 5.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 5.0, 0.0),
    ];
    let patched = patch_edges(
        &open,
        &rim,
        &PatchSpec::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert_ne!(
        patched.hole.fill,
        Fill::Plane,
        "a plane would miss the bulge"
    );
    let body: &Brep = patched.body.solid().unwrap().body.body();
    let report = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
}
