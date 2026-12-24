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

#[test]
fn the_conical_bevel_can_return_from_a_point_contact() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let b = stock(cx);
    let (cap, cone, edge) = rim(&b);
    let v = valid(&b, cx);
    for by in [Vec3::X * 0.75, Vec3::Y * 0.75] {
        let touch = direct::move_faces(&b, &[cone], Motion::Translate(by), cx).unwrap();
        no_tool(&touch.changes);
        let (lid, cut, circle) = rim(&touch.body);
        assert_eq!(touch.changes.faces.kept(cap), [lid]);
        assert_eq!(touch.changes.edges.kept(edge), [circle]);
        assert!((valid(&touch.body, cx) - 5314.645217323997).abs() < 1e-6);
        let e = touch.body.edge(circle).unwrap();
        assert_eq!(e.start().id(), e.end().id());
        let cylinder = wall(&touch.body);
        assert!(
            e.start()
                .edges()
                .any(|e| e.fins().any(|f| f.face == cylinder))
        );
        let back = direct::move_faces(&touch.body, &[cut], Motion::Translate(-by), cx).unwrap();
        no_tool(&back.changes);
        assert!((valid(&back.body, cx) - v).abs() < 1e-6);
        assert_eq!(back.changes.edges.kept(circle), [rim(&back.body).2]);
    }
}

/// The projected circle has semiaxes 9.999 and 9.0001. A shift
/// almost along the minor axis gives four crossings of the wall.
#[test]
fn an_oblique_rim_can_separate_and_rejoin() {
    use scx_num::{fmath, frame::Sense, vector2d::Point2};
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let q = Point2::new;
    let pts = [q(0., 0.), q(10., 0.), q(10., 20.), q(0., 20.)];
    let edges = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(edges, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let b = scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
        .unwrap()
        .body;
    let z: f64 = 9.0001 / 9.999;
    let y = (1. - z * z).sqrt();
    let targets = b
        .faces()
        .filter_map(|f| {
            let Surface::Plane(plane) = f.surface() else {
                return None;
            };
            let m = Affine::rotation(plane.frame().origin(), Vec3::X, -fmath::acos(z)).unwrap();
            Some((f.id(), f.surface().transformed(&m).unwrap().0))
        })
        .collect::<Vec<_>>();
    let stock = direct::replace_faces(&b, &targets, cx).unwrap().body;
    let frame = Frame::new(Point3::new(0., 0., 20.), Vec3::new(0., y, z), Vec3::X).unwrap();
    let cutter = Surface::Cone(
        scx_surface::Cone::new(
            frame,
            Length::from_mm(9.999),
            -core::f64::consts::FRAC_PI_4,
            Sense::Forward,
        )
        .unwrap(),
    );
    let cut = scx_boolean::split(&stock, &scx_boolean::Tool::Surface(&cutter), cx).unwrap();
    let b = cut.done.body.part(&cut.back, &doc).unwrap().0;
    let (cap, cone, edge) = rim(&b);
    let by = Vec3::new(0.017_452_406_4, 0.999_847_695_2, -0.999_847_695_2 * y / z);
    let forward = direct::move_faces(&b, &[cap, cone], Motion::Translate(by), cx).unwrap();
    no_tool(&forward.changes);
    // Integrate the height removed under the cone out to the
    // cylinder in polar coordinates about the shifted centre.
    assert!((valid(&forward.body, cx) - 6_259.400_853_350_276).abs() < 1e-6);
    let pieces = forward.changes.faces.kept(cone);
    let arcs = forward.changes.edges.kept(edge);
    assert_eq!(pieces.len(), 2);
    assert_eq!(arcs.len(), 2);
    let back = direct::move_faces(&forward.body, &pieces, Motion::Translate(-by), cx).unwrap();
    no_tool(&back.changes);
    let (_, band, circle) = rim(&back.body);
    for piece in pieces {
        assert_eq!(back.changes.faces.kept(piece), [band]);
    }
    for arc in arcs {
        assert_eq!(back.changes.edges.kept(arc), [circle]);
    }
    assert!((valid(&back.body, cx) - valid(&b, cx)).abs() < 1e-6);
}
