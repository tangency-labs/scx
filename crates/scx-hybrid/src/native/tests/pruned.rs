// Written for solidcorex. Apache-2.0.
//! The face index against the full scan far from the origin, and what a face's box must hold.
use super::*;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::Accuracy;
use std::sync::Arc;

fn blocks(at: f64) -> Result<BrepSolid, Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let mut body: Option<Brep> = None;
    for i in 0..4 {
        let corner = Point3::new(at + 8. * f64::from(i), at, -at);
        let frame = Frame::from_axes(corner, Axis::X, Axis::Z).map_err(|_| Error::Invalid)?;
        let block = scx_make::block(&frame, [Length::from_mm(2.); 3], &mut cx)
            .map_err(|_| Error::Invalid)?
            .body;
        body = Some(match body {
            None => block,
            Some(b) => {
                scx_boolean::boolean(&b, &block, scx_boolean::BooleanOp::Union, &mut cx)
                    .map_err(|_| Error::Defect)?
                    .body
            }
        });
    }
    BrepSolid::metered_only(body.ok_or(Error::Defect)?)
}

/// Bodies at the origin and at 1e5 mm, asked from close by (equal distances among them), from
/// 1e5 mm and from 2^40 mm away, where one step of a distance is wider than the box's margin.
#[test]
fn a_far_query_answers_as_the_full_scan() -> Result<(), Error> {
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    for at in [0., 1e5] {
        let mut solid = blocks(at)?;
        assert!(solid.index.is_some());
        for away in [0., 1e5, 1_099_511_627_776.] {
            for i in 0..12 {
                for turn in [[1., 0., 0.], [0., 1., 0.], [0.6, 0., 0.8], [-1., 1., 1.]] {
                    let [x, y, z] = turn.map(|t| t * away);
                    let p = Point3::new(at + 2.5 * f64::from(i) + x, at + 1. + y, 1. - at + z);
                    let fast = solid.closest_with(p, &mut work, &stop);
                    let tree = solid.index.take();
                    let all = solid.closest_with(p, &mut work, &stop);
                    solid.index = tree;
                    assert_eq!(fast, all, "{p:?}");
                }
            }
        }
    }
    Ok(())
}

/// Three cubes of side 2. A corner of the first, (0, 2, 2), stands `corner` out along x, past
/// that cube's face boxes. Its edges' lines are moved 9e-6 along x. The second cube's near side
/// is at `second`, between the box's end and the corner.
pub(super) fn loose_corner(
    corner: f64,
    second: f64,
    record: Option<f64>,
) -> Result<BrepSolid, Error> {
    let doc = Document::default();
    let cube = |x: f64, y: f64| {
        let frame = Frame::from_axes(Point3::new(x, y, 0.), Axis::X, Axis::Z)
            .map_err(|_| Error::Invalid)?;
        scx_make::block(
            &frame,
            [Length::from_mm(2.); 3],
            &mut PlainCx::new().cx(&doc),
        )
        .map(|m| m.body)
        .map_err(|_| Error::Invalid)
    };
    let first = cube(-2., 0.)?;
    let record = match record {
        None => None,
        Some(mm) => Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).ok_or(Error::Invalid)?,
            basis: Basis::Measured,
        })),
    };
    let at = Point3::new(0., 2., 2.);
    let v = first.vertices().find(|v| v.point() == at);
    let v = v.ok_or(Error::Defect)?.id();
    let mut draft = first.edit();
    for e in first.edges().filter(|e| e.ends().contains(&v)) {
        let edge = draft.edge_mut(e.id()).ok_or(Error::Defect)?;
        if let scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Line(line),
            ..
        } = &mut edge.shape
        {
            let o = line.origin();
            let o = Point3::new(o.x + 9e-6, o.y, o.z);
            *line = scx_curve::Line::new(o, line.direction()).map_err(|_| Error::Defect)?;
        }
        edge.accuracy.clone_from(&record);
    }
    let vertex = draft.vertex_mut(v).ok_or(Error::Defect)?;
    vertex.point = Point3::new(corner, 2., 2.);
    vertex.accuracy = record;
    let (first, _) = draft.finish(&doc).map_err(|_| Error::Defect)?;
    let (second, third) = (cube(second - 2., 6.)?, cube(-100., 0.)?);
    let (all, _) =
        scx_brep::compound(&[&first, &second, &third], &doc).map_err(|_| Error::Defect)?;
    BrepSolid::metered_only(all)
}

/// From 2e7 mm along x the loose corner is the nearest place, and the index finds it as the
/// scan does: within the resolution, and with accuracy records of 0.005 mm.
#[test]
fn a_corner_outside_its_faces_own_boxes_is_not_skipped() -> Result<(), Error> {
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let p = Point3::new(2e7, 2., 2.);
    for (corner, second, record) in [(28e-6, 26e-6, None), (0.0075, 0.00503, Some(0.005))] {
        let mut solid = loose_corner(corner, second, record)?;
        assert!(solid.index.is_some());
        let fast = solid.closest_with(p, &mut work, &stop)?;
        solid.index = None;
        let all = solid.closest_with(p, &mut work, &stop)?;
        assert_eq!(all.point, Point3::new(corner, 2., 2.));
        assert_eq!(fast, all);
    }
    Ok(())
}

/// The block's top as a net that ends short of x = 1, the trim running on over the net's
/// continuation by a straight strip. One within the zone is held by the face's grown box, and
/// one of two zones is refused when the body is finished. This says nothing of a trim that
/// leaves the net only between the places finishing samples.
#[test]
fn a_box_holds_a_face_past_the_end_of_its_net() -> Result<(), Error> {
    use scx_num::extent2d::Extent2d;
    let doc = Document::default();
    let made = scx_make::block(
        &Frame::WORLD,
        [Length::from_mm(1.); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|_| Error::Invalid)?;
    let id = made.faces.top;
    let ending = |end: f64| -> Result<Option<Brep>, Error> {
        let mut draft = made.body.edit();
        let top = draft.face_mut(id).ok_or(Error::Defect)?;
        let uv = Extent2d::from_bounds(0., 0., end, 1.).ok_or(Error::Invalid)?;
        top.surface = top
            .surface
            .to_nurbs(&uv)
            .map_err(|_| Error::Invalid)?
            .into();
        Ok(draft.finish(&doc).ok().map(|(body, _)| body))
    };
    let zone = doc.resolution().zone().mm();
    assert!(ending(1. - 2. * zone)?.is_none());
    let body = ending(1. - 0.9 * zone)?.ok_or(Error::Defect)?;
    let face = body.face(id).ok_or(Error::Defect)?;
    assert!(face.surface_box().ok_or(Error::Defect)?.max().x < 1.);
    assert!(face.bounding_box().ok_or(Error::Defect)?.max().x >= 1.);
    Ok(())
}

/// A ball whose face is a net is not read as a sphere, and gives no wrong distance.
#[test]
fn a_ball_on_a_net_is_not_read_as_a_sphere() -> Result<(), Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let made = scx_make::sphere(&Frame::WORLD, Length::from_mm(2.), &mut plain.cx(&doc))
        .map_err(|_| Error::Invalid)?;
    assert!(Primitive::recognize(&made.body).is_some());
    let id = made.body.faces().next().ok_or(Error::Defect)?.id();
    let uv = made.body.face(id).and_then(Face::uv_box);
    let mut draft = made.body.edit();
    let wall = draft.face_mut(id).ok_or(Error::Defect)?;
    wall.surface = wall
        .surface
        .to_nurbs(&uv.ok_or(Error::Defect)?)
        .map_err(|_| Error::Invalid)?
        .into();
    let (body, _) = draft.finish(&doc).map_err(|_| Error::Defect)?;
    let solid = BrepSolid::metered_only(body)?;
    assert!(solid.primitive.is_none());
    for p in [[0.; 3], [0.5, 0.25, 0.], [3., 0., 1.]] {
        let want = hypot(hypot(p[0], p[1]), p[2]) - 2.;
        match solid.query(p, &mut Budget::new(50_000_000), &Stop::new()) {
            Ok(d) => assert!((d - want).abs() < 1e-9, "{p:?} {d}"),
            Err(Error::Unknown | Error::Unsupported) => (),
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

/// A piece over two copies of a closed net whose end rows are 1e-9 mm apart, the higher one left
/// out where the copies meet. Its own controls all lie at y = 5 or below, but the surface it is
/// read on passes there.
#[test]
fn a_piece_of_a_closed_net_is_not_held_by_its_own_controls() -> Result<(), Error> {
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis::U};
    use std::sync::Arc;
    let ring = [[0., 5.], [0., 0.], [10., 0.], [0., 5. + 1e-9]];
    let points = ring.iter().flat_map(|&[x, y]| [0., 1.].map(|z| [x, y, z]));
    let knots = |k: &[f64]| scx_nurbs::KnotVector::new(1, k.to_vec()).map_err(|_| Error::Invalid);
    let net = Net::new(4, 2, points.collect()).map_err(|_| Error::Invalid)?;
    let whole = NurbsSurface::new(
        knots(&[0., 0., 1., 2., 3., 3.])?,
        knots(&[0., 0., 1., 1.])?,
        net,
        None,
    )
    .and_then(|n| n.with_stated_period(U))
    .map_err(|_| Error::Invalid)?;
    // as a blend cuts it: the second copy's end, where the higher row is stored, is cut away
    let copies = whole.copies_about(U, 0..=1, 1).ok_or(Error::Defect)?;
    let copies = copies.split(U, 4.).map_err(|_| Error::Defect)?.0;
    let (p, w) = (Point3::new(0., 10., 0.5), Point3::new(0., 5., 0.5));
    let stop = Stop::new();
    let beyond =
        |n: &NurbsSurface<3>| support::net_beyond(n, p, w, &mut Budget::unlimited(), &stop);
    assert!(beyond(&copies)?);
    let piece = copies.as_piece_of(Arc::new(whole));
    let surface = scx_surface::Surface::from(piece.clone());
    let uv = scx_num::vector2d::Point2::new(3. - 1e-11, 0.5);
    let at = scx_num::extent2d::Extent2d::from_point(uv).ok_or(Error::Defect)?;
    let near = surface.jet1_over(at).ok_or(Error::Defect)?.p;
    assert!(near.y.lo > 5. && near.x.mag() < 1e-9, "{near:?}");
    assert!(!beyond(&piece)?);
    Ok(())
}

#[test]
fn a_shortlisted_cone_tip_needs_its_own_domain_proof() -> Result<(), Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let cone = scx_make::cone(
        &Frame::WORLD,
        [Length::ZERO, Length::from_mm(3.)],
        Length::from_mm(6.),
        &mut cx,
    )
    .map_err(|_| Error::Invalid)?;
    let joined = scx_boolean::boolean(
        &blocks(100.)?.body,
        &cone.body,
        scx_boolean::BooleanOp::Union,
        &mut cx,
    )
    .map_err(|_| Error::Defect)?;
    let mut solid = BrepSolid::metered_only(joined.body)?;
    let p = Point3::new(0.25, 0., -1.);
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let search = solid.nearest(p, &mut work, &stop)?;
    assert!(!search.hit.exact);
    assert_eq!(search.hit.point, Point3::ORIGIN);
    let Entity::Face(id) = search.hit.member else {
        return Err(Error::Defect);
    };
    let pos = solid.faces.binary_search(&id).map_err(|_| Error::Defect)?;
    let zone = solid.body.resolution().zone().mm();
    let kept = search
        .verification_faces(support::upper(p, &search.hit, zone, 0.))
        .ok_or(Error::Defect)?;
    let place = kept.iter().position(|&k| k == id).ok_or(Error::Defect)?;
    assert_ne!(place, pos);
    // Only the cone's own domain proof can admit its collapsed rim.
    for proved in [false, true] {
        solid.round_domains.fill(!proved);
        *solid.round_domains.get_mut(pos).ok_or(Error::Defect)? = proved;
        assert_eq!(solid.closest_with(p, &mut work, &stop)?.exact, proved);
    }
    solid.round_domains.truncate(pos);
    assert_eq!(
        solid.unresolved_face(p, &search, &mut work, &stop),
        Err(Error::Defect)
    );
    Ok(())
}
