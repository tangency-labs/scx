// Written for solidcorex. Apache-2.0.
//! The first and last intersection of a beveled end with the stock wall.
use super::*;

fn stock(cx: &mut Cx<'_>) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let q = Point2::new;
    let pts = [
        q(0., 0.),
        q(10., 0.),
        q(10., 16.25),
        q(9.25, 17.),
        q(0., 17.),
    ];
    let edges = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(edges, vec![], cx.doc.resolution()).unwrap();
    let fr = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    scx_make::revolve(&region, &fr, scx_make::Turn::Full, cx)
        .unwrap()
        .body
}

fn rim(b: &Brep) -> (FaceId, FaceId, EdgeId) {
    let cone = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    let cap = b
        .faces()
        .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().origin().z>10.))
        .unwrap();
    let edge = cap
        .uses()
        .find(|u| u.edge().fins().any(|f| f.face == cone))
        .unwrap()
        .edge()
        .id();
    (cap.id(), cone, edge)
}

#[test]
fn a_conical_bevel_can_break_through_and_close_again() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let (cap, cone, edge) = rim(&b);
    let v = valid(&b, cx);
    let shifted = direct::move_faces(&b, &[cone, cap], Motion::Translate(Vec3::X), cx).unwrap();
    no_tool(&shifted.changes);
    let (lid, cut, arc) = rim(&shifted.body);
    assert_eq!(shifted.changes.edges.kept(edge), [arc]);
    assert_eq!(shifted.changes.faces.kept(cap), [lid]);
    assert_eq!(shifted.changes.faces.kept(cone), [cut]);
    // The wall seam may divide the new arc. Only the bevel arc continues the pick.
    let cylinder = wall(&shifted.body);
    let ends = shifted.body.face(lid).unwrap();
    assert!(
        ends.uses()
            .any(|u| u.edge().fins().any(|f| f.face == cylinder))
    );
    assert!(
        ends.uses()
            .all(|u| u.edge().id() == arc || u.edge().fins().any(|f| f.face == cylinder))
    );
    // In polar coordinates about the displaced axis integrate the height
    // min(17,26.25-r) out to the cylinder r = sqrt(100-sin² t)-cos t.
    assert!((valid(&shifted.body, cx) - 5308.00754167549).abs() < 1e-6);
    let back = direct::replace_faces(
        &shifted.body,
        &[
            (lid, b.face(cap).unwrap().surface().clone()),
            (cut, b.face(cone).unwrap().surface().clone()),
        ],
        cx,
    )
    .unwrap();
    no_tool(&back.changes);
    let (lid2, cut2, circle) = rim(&back.body);
    assert_eq!(back.changes.edges.kept(arc), [circle]);
    assert_eq!(back.changes.faces.kept(lid), [lid2]);
    assert_eq!(back.changes.faces.kept(cut), [cut2]);
    assert_eq!(back.body.face(lid2).unwrap().uses().count(), 1);
    assert!((valid(&back.body, cx) - v).abs() < 1e-6);
}
