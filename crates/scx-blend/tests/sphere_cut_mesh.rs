// Written for solidcorex. Apache-2.0.
//! Round an edge up to a spherical cut, then round the curved edge between them.
#![allow(clippy::unwrap_used)]
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, Document, op::PlainCx};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::blend::Section;
use scx_tess::{DisplayCache, TessSpec, display_mesh, display_mesh_cached};

fn rounded(body: &Brep, doc: Document, on: impl Fn(Point3) -> bool, r: f64) -> Brep {
    let edges: Vec<_> = body
        .edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..Default::default()
    };
    blend_with(body, &[ask], &options, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
        .compact()
        .0
}

#[test]
fn round_meeting_a_spherical_cut_keeps_all_patches() {
    let doc = Document::default();
    let stop = Stop::new();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let frame = |x, y, z| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let block = scx_make::block(
        &frame(-10.0, -12.0, -9.0),
        [20.0, 24.0, 18.0].map(Length::from_mm),
        cx,
    )
    .unwrap()
    .body;
    let tool = scx_make::sphere(&frame(6.0, 5.0, 8.0), Length::from_mm(7.0), cx)
        .unwrap()
        .body;
    let stock = boolean(&block, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let a = rounded(
        &stock,
        doc,
        |p| (p.x - 10.0).abs() < 1e-6 && (p.z - 9.0).abs() < 1e-6 && p.y < 0.0,
        1.0,
    );
    let b = rounded(
        &a,
        doc,
        |p| p.x > 8.99 && p.z > 7.99 && p.y > -2.0 && p.y < 0.0,
        0.35,
    );
    let mut cache = DisplayCache::default();
    for delta in [0.04, 0.02, 0.01] {
        let spec = TessSpec::new(Length::from_mm(delta), doc.resolution()).unwrap();
        display_mesh_cached(&a, &spec, &mut cache, &mut Budget::unlimited(), &stop).unwrap();
        let mut work = Budget::unlimited();
        let plain = display_mesh(&b, &spec, &mut work, &stop).unwrap();
        let mut warm = Budget::unlimited();
        let held = display_mesh_cached(&b, &spec, &mut cache, &mut warm, &stop).unwrap();
        assert_eq!(plain, held);
        assert_eq!(work.used(), warm.used());
        assert!(
            plain.1.unmeshed.is_empty(),
            "{delta}: {:?}",
            plain.1.unmeshed
        );
        assert!(b.faces().all(|face| {
            plain
                .0
                .face_of()
                .iter()
                .any(|f| f.index() == face.id().index())
        }));
    }
}
