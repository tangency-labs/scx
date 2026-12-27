// Written for solidcorex. Apache-2.0.
use super::*;
use scx_num::{frame::Sense, vector2d::Point2};
use scx_surface::{Cylinder as Wall, Sphere, Surface};

fn scaled(origin: Point3, sign: f64) -> Result<Frame, Error> {
    Frame::from_axes(origin, Axis::X * (1. + sign * 4. * f64::EPSILON), Axis::Z)
        .map_err(|_| Error::Invalid)
}

#[test]
fn a_cylinder_bound_cannot_pass_the_stored_wall() -> Result<(), Error> {
    let radius = Length::from_mm(1_099_511_627_776.);
    for sign in [-1., 1.] {
        let frame = scaled(Point3::ORIGIN, sign)?;
        let wall = Wall::new(frame, radius, Sense::Forward).map_err(|_| Error::Invalid)?;
        let q = wall.point(Point2::new(0., 0.25));
        let p = Point3::new(q.x + sign * 0.25, 0., 0.25);
        let c = scx_bodyq::CylinderFace {
            axis_point: frame.origin(),
            axis: frame.z().as_vec(),
            radius,
            material_toward_axis: true,
        };
        let bound = support::cylinder(c, wall.frame(), p);
        assert_eq!(p.distance(q), 0.25);
        assert!(bound.is_finite() && bound.mig() <= 0.25, "{bound:?}");
    }
    Ok(())
}

#[test]
fn a_sphere_bound_uses_the_stored_equator() -> Result<(), Error> {
    let radius = Length::from_mm(1_073_741_824.);
    for sign in [-1., 1.] {
        let frame = scaled(Point3::ORIGIN, sign)?;
        let s = Sphere::new(frame, radius, Sense::Forward).map_err(|_| Error::Invalid)?;
        let q = s.point(Point2::new(0.5, 0.5));
        let p = Point3::new(-radius.mm() - sign, 0., 0.);
        let bound = support::sphere(&s, p);
        assert!(
            bound.is_finite() && bound.mig() <= p.distance(q),
            "{bound:?}"
        );
    }
    Ok(())
}

#[test]
fn an_exact_meridian_does_not_certify_a_distorted_sphere() -> Result<(), Error> {
    let src = clipped_sphere(false)?;
    let f = src
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .ok_or(Error::Defect)?;
    let Surface::Sphere(s) = f.surface() else {
        return Err(Error::Defect);
    };
    let p = Point3::new(5., 4., 5.);
    let radial = |face, surface, zone| {
        support::radial_edge(
            face,
            surface,
            p,
            zone,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let zone = src.body.resolution().zone().mm();
    assert!(radial(f, s, zone)?);
    let changed = Sphere::new(scaled(s.frame().origin(), 1.)?, s.radius(), s.sense())
        .map_err(|_| Error::Invalid)?;
    let mut draft = src.body.edit();
    draft.face_mut(f.id()).ok_or(Error::Defect)?.surface = Surface::Sphere(changed);
    let (body, _) = draft
        .finish_checking_all(&Document::default())
        .map_err(|_| Error::Defect)?;
    let f = body.face(f.id()).ok_or(Error::Defect)?;
    // Four epsilons of 2 mm are admitted beside a zone of 1e-5 mm, not beside
    // one of 1e-12 mm.
    assert!(radial(f, &changed, zone)?);
    assert!(!radial(f, &changed, 1e-12)?);
    Ok(())
}

#[test]
fn nonorthogonality_alone_changes_the_smallest_sphere_radius() -> Result<(), Error> {
    let e = f64::EPSILON;
    let x = Axis::new(1., 0., 8. * e);
    let f = Frame::from_axes(Point3::ORIGIN, x, Axis::Z).map_err(|_| Error::Invalid)?;
    let s = Sphere::new(f, Length::from_mm(1.), Sense::Forward).map_err(|_| Error::Invalid)?;
    // The rounded squared column lengths are all one. Yet the image of
    // (-1,0,1)/sqrt(2) has squared length 1 - 8e + 32e² < (1 - 3e)².
    let gap = support::sphere(&s, Point3::ORIGIN);
    assert!(gap.is_finite() && gap.mig() <= 1. - 3. * e);
    let exact = Sphere::new(Frame::WORLD, s.radius(), s.sense()).map_err(|_| Error::Invalid)?;
    assert_eq!(support::sphere(&exact, Point3::ORIGIN), Ivl::from(-1.));
    Ok(())
}

#[test]
fn a_medial_tie_can_lie_off_the_centre_or_axis() -> Result<(), Error> {
    let e = f64::EPSILON;
    let a = 1. + 4. * e;
    let zone = e / 2.;
    let radius = Length::from_mm(1.);
    // For the stretched equator and the stretched cylinder section
    // the squared distance along a meridian is 1 + (a²-1)t² - 2aet + e².
    // The minimum at t = ae/(a²-1) lies strictly between 0 and 1,
    // leaving both signs of sqrt(1-t²) as distinct nearest points.
    let sphere = |f| Sphere::new(f, radius, Sense::Forward).map_err(|_| Error::Invalid);
    let p = Point3::new(e, 0., 0.);
    assert!(!support::sphere_isolated(
        &sphere(scaled(Point3::ORIGIN, 1.)?)?,
        p,
        zone
    ));
    assert!(support::sphere_isolated(&sphere(Frame::WORLD)?, p, zone));

    let wall = |frame: &Frame| {
        let c = scx_bodyq::CylinderFace {
            axis_point: frame.origin(),
            axis: frame.z().as_vec(),
            radius,
            material_toward_axis: true,
        };
        support::cylinder_isolated(c, frame, Point3::new(0., e, 2.), zone)
    };
    let frame =
        Frame::from_axes(Point3::ORIGIN, Axis::X, Axis::Z * a).map_err(|_| Error::Invalid)?;
    assert!(!wall(&frame));
    assert!(wall(&Frame::WORLD));
    Ok(())
}
