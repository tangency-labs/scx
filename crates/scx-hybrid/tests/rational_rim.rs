// Written for solidcorex. Apache-2.0.
//! A rational quarter-ellipse with a closer oblique wall.
use scx_bodyq::{closest_to_point, face_uv};
use scx_brep::{Document, Face, UvSide, op::PlainCx};
use scx_hybrid::native::BrepSolid;
use scx_num::{
    budget::{Budget, Stop},
    frame::{Frame, Sense},
    predicates::angle_dot_sign,
    units::Length,
    vector2d::{Point2, Vec2},
    vector3d::Point3,
};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn explain(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}

#[test]
fn a_rational_wall_curving_toward_the_query_needs_the_stationary_test() -> Result<(), String> {
    let doc = Document::default();
    let a = Point2::new(2., 0.);
    let b = Point2::new(0., 3.);
    let c = Point2::new(0., -2.);
    let section = Region::new(
        vec![
            Segment::ellipse(
                Point2::ORIGIN,
                Vec2::new(2., 0.),
                1.5,
                [a, b],
                Sense::Forward,
            ),
            Segment::line(b, c),
            Segment::line(c, a),
        ],
        vec![],
        doc.resolution(),
    )
    .map_err(explain)?;
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(2.));
    let made = scx_make::extrude(&section, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .map_err(explain)?;
    let solid = BrepSolid::metered_only(made.body).map_err(explain)?;
    let body = solid.body();
    assert_eq!(body.faces().len(), 5);
    let (wall, net) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(net) => Some((f, net)),
            _ => None,
        })
        .ok_or("missing elliptical wall")?;
    assert!(net.weights().is_some());
    assert!(
        wall.net_reach()
            .is_some_and(|uv| uv.is_contained_by(&net.domain(), 0.))
    );

    // Every ellipse point has radius at least 2, so the nearest one
    // is the rim (2,0,1), 1/4 mm away. The caps and x=0 are farther.
    // The projection on x-y=2 is (15/8,-1/8,1), inside that wall.
    let p = Point3::new(1.75, 0., 1.);
    let w = Point3::new(1.875, -0.125, 1.);
    let distance = std::f64::consts::SQRT_2 / 8.;
    let stop = Stop::new();
    let mut work = Budget::new(1_000_000);
    let foot = face_uv(body, wall.id(), p, &mut work, &stop).map_err(explain)?;
    assert_eq!(foot.side, Some(UvSide::Near), "{foot:?}");
    assert!(foot.point.distance(Point3::new(2., 0., 1.)) < 1e-12);
    let faces: Vec<_> = body.faces().map(Face::id).collect();
    let hit = closest_to_point(body, &faces, &[], p, &mut work, &stop)
        .map_err(explain)?
        .ok_or("missing wall witness")?;
    assert!(!hit.exact);
    assert!(hit.point.distance(w) < 1e-12);

    // Neither the face box nor the supporting half-space can exclude
    // this competitor. A control lies strictly on the query side.
    assert!(
        wall.bounding_box()
            .is_some_and(|bx| bx.contains_point(p, 0.))
    );
    assert!(
        net.points()
            .points()
            .iter()
            .any(|&q| angle_dot_sign(hit.point, q.into(), p).is_gt())
    );
    let d = solid
        .query(p.to_array(), &mut work, &stop)
        .map_err(explain)?;
    assert!((d + distance).abs() < 1e-12, "{d}");
    Ok(())
}
