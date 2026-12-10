// Written for solidcorex. Apache-2.0.
//! A bore threaded above a cross hole (row `PF2690`, SolidCraft's
//! `a_hole_open_along_the_thread_is_not_filled_in`, cross-drilled): a 40 mm block with a bore of
//! M12's minor radius, a 4 mm cross hole meeting it 4 mm up, and the M12 x 1.75 groove
//! screw-swept into the bore above z = 10. The bore's wall is one face: the band below the
//! groove, holed by the cross hole, and the crest's helical strip, whose pcurves run on round
//! the cylinder for several turns. Its display plan once put the hole in the copy of the
//! period nearest the middle of that wide outer loop, beside the strip and outside the face,
//! so the band was meshed across the hole and its triangles did not meet the cross hole's
//! along their shared edge. Each segment of that edge's polyline is a side of one triangle of
//! each face, the two the opposite way round.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{TessSpec, display_plan, face_index};
use scx_testkit::bodies::made;

const PITCH: f64 = 1.75;

/// M12's internal minor radius, D1 / 2 = (12 - 1.082532 P) / 2: the bore's crest.
const MINOR: f64 = 5.052_784_714_610_770_5;

/// The cross hole's radius.
const CROSS: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(
        a,
        b,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The 60-degree groove that threads the bore, its flat P/4 wide at radius 6 and its flanks in
/// past the crest, screw-swept 6.5 turns about the z axis from z = 10, out through the top.
fn groove() -> Brep {
    let doc = Document::default();
    let (root, out) = (6.0, MINOR - 0.1);
    let flank = (out - root).abs() * (1.0 / 3.0_f64.sqrt()); // tan 30 degrees
    let (low, high) = (10.0 - PITCH / 8.0, 10.0 + PITCH / 8.0);
    let c = [
        [root, low],
        [out, low - flank],
        [out, high + flank],
        [root, high],
    ];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // The meridian half plane: the region's x is the radius (world x), its y world z.
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
    };
    let motion = Screw {
        pitch: PITCH,
        turns: 6.5,
        law: vec![],
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The block, bored, cross-drilled from its -x side at z = 4, then threaded.
fn threaded() -> Brep {
    let doc = Document::default();
    let up = |o: [f64; 3]| Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    let block = made::block(
        &up([-20.0, -20.0, 0.0]),
        [mm(40.0), mm(40.0), mm(20.0)],
        &doc,
    )
    .unwrap()
    .body;
    let bore = made::cylinder(&up([0.0, 0.0, -1.0]), mm(MINOR), mm(22.0), &doc)
        .unwrap()
        .body;
    let across = Frame::new(Point3::new(-21.0, 0.0, 4.0), Vec3::X, Vec3::Y).unwrap();
    let cross = made::cylinder(&across, mm(CROSS), mm(21.0), &doc)
        .unwrap()
        .body;
    cut(&cut(&cut(&block, &bore), &cross), &groove())
}

/// The faces on a cylinder of `radius`.
fn on_cylinder(b: &Brep, radius: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn a_cross_hole_below_a_threads_crest_strip_is_a_hole_in_its_mesh() {
    let b = threaded();
    let (bore, cross) = (on_cylinder(&b, MINOR), on_cylinder(&b, CROSS));
    assert_eq!((bore.len(), cross.len()), (1, 1), "{bore:?} {cross:?}");
    let spec = TessSpec::new(mm(0.001), Resolution::DEFAULT).unwrap();
    let (plan, _) = display_plan(
        &b,
        &spec,
        scx_num::cert::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(plan.unmeshed.is_empty(), "{:?}", plan.unmeshed);
    let mesh = &plan.mesh;
    let (bore, cross) = (face_index(bore[0]), face_index(cross[0]));
    // Every triangle side of each face, as (from, to).
    let sides = |f| {
        let mut s: Vec<[u32; 2]> = mesh
            .triangles
            .iter()
            .zip(&mesh.face_of)
            .filter(|(_, g)| **g == f)
            .flat_map(|(&[a, b, c], _)| [[a, b], [b, c], [c, a]])
            .collect();
        s.sort_unstable();
        s
    };
    let (on_bore, on_cross) = (sides(bore), sides(cross));
    let count = |s: &[[u32; 2]], k: [u32; 2]| s.iter().filter(|x| **x == k).count();
    // The edge where the cross hole meets the bore: the only one both faces' triangles meet
    // along.
    let shared: Vec<_> = plan
        .edge_faces
        .iter()
        .enumerate()
        .filter(|(_, fs)| fs.contains(&bore) && fs.contains(&cross))
        .map(|(i, _)| i)
        .collect();
    assert_eq!(shared.len(), 1, "{shared:?}");
    let line = mesh
        .edges
        .iter()
        .find(|l| l.edge.index() == shared[0])
        .unwrap();
    assert!(line.points.len() > 8, "{}", line.points.len());
    for w in line.points.windows(2) {
        let (p, q) = (w[0], w[1]);
        let bore_way = (count(&on_bore, [p, q]), count(&on_bore, [q, p]));
        let cross_way = (count(&on_cross, [p, q]), count(&on_cross, [q, p]));
        assert!(
            (bore_way == (1, 0) && cross_way == (0, 1))
                || (bore_way == (0, 1) && cross_way == (1, 0)),
            "segment {p}-{q}: bore {bore_way:?}, cross hole {cross_way:?}"
        );
    }
}
