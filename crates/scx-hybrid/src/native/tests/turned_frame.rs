// Written for solidcorex. Apache-2.0.
//! The same solids in the coordinate frame and turned off it, where the stored axes carry roundings.
use super::*;
use scx_num::{frame::Sense, vector2d::Point2};
use scx_planar::{Region, Segment};

fn turned() -> Result<Frame, Error> {
    Frame::new(
        Point3::new(3., -2., 5.),
        Axis::new(1., 2., 3.),
        Axis::new(1., 0., 0.2),
    )
    .ok_or(Error::Invalid)
}

/// A disc of radius 2 at `major` from the y axis, turned a quarter about it.
fn quarter(major: f64, frame: &Frame) -> Result<BrepSolid, Error> {
    let doc = Document::default();
    let circle = Segment::circle(Point2::new(major, 0.), 2., Sense::Forward);
    let disc =
        Region::new(vec![circle], Vec::new(), doc.resolution()).map_err(|_| Error::Invalid)?;
    let turn = scx_make::Turn::Partial {
        from: 0.,
        to: core::f64::consts::FRAC_PI_2,
    };
    let made = scx_make::revolve(&disc, frame, turn, &mut PlainCx::new().cx(&doc))
        .map_err(|_| Error::Defect)?;
    BrepSolid::metered_only(made.body)
}

#[test]
fn a_turned_quarter_horn_and_ring_answer_as_the_upright_ones() -> Result<(), Error> {
    let stop = Stop::new();
    for major in [2., 5.] {
        for frame in [Frame::WORLD, turned()?] {
            let solid = quarter(major, &frame)?;
            // The quarter turn about +y goes toward -z, so the nearest place is on the first disc's
            // circle. The last two stand on the axis of the turn and beside the tube's circle.
            for [x, y, z] in [
                [3., 0.5, 1.],
                [1.5, 2., 0.75],
                [2., -1., 0.5],
                [-major, 3., 0.],
                [1e-9, 1e-9, 0.25],
            ] {
                let p = frame.to_world(Point3::new(major + x, y, z));
                let mut work = Budget::unlimited();
                let got = solid.query(p.to_array(), &mut work, &stop)?;
                let flat = (hypot(x, y) - 2.).max(0.);
                let want = hypot(flat, z);
                assert!(
                    (got - want).abs() < 1e-12,
                    "{major} {x} {y} {z} {got} {want}"
                );
                // The interior check of a turned ring takes hundreds of units.
                assert!(work.used() < 40, "{major} {x} {y} {z} {}", work.used());
            }
        }
    }
    Ok(())
}

#[test]
fn a_turned_balls_cut_through_its_centre_holds_the_nearest_place() -> Result<(), Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let frame = Frame::new(Point3::ORIGIN, Axis::Z, Axis::new(1., 1., 0.)).ok_or(Error::Invalid)?;
    let ball = scx_make::sphere(&frame, Length::from_mm(2.), &mut cx).map_err(|_| Error::Defect)?;
    let at = Frame::from_axes(Point3::new(-4., 0., -4.), Axis::X, Axis::Z)
        .map_err(|_| Error::Invalid)?;
    let half =
        scx_make::block(&at, [Length::from_mm(8.); 3], &mut cx).map_err(|_| Error::Invalid)?;
    let cut = scx_boolean::boolean(
        &ball.body,
        &half.body,
        scx_boolean::BooleanOp::Intersect,
        &mut cx,
    )
    .map_err(|_| Error::Defect)?;
    let solid = BrepSolid::metered_only(cut.body)?;
    let stop = Stop::new();
    for (x, z) in [(3., 1.), (-2.5, 1.5), (0.25, -3.), (-3., -0.5)] {
        let p = [x, 0., z];
        let got = solid.query(p, &mut Budget::unlimited(), &stop)?;
        assert!((got - (hypot(x, z) - 2.)).abs() < 1e-12, "{p:?} {got}");
    }
    Ok(())
}

#[test]
fn a_large_turned_ring_is_settled_by_its_own_interior() -> Result<(), Error> {
    use scx_surface::Surface;
    // At this size the roundings of the axes are more than the zone admits, so
    // the interior has to be excluded on the stored surface.
    let size = 1e7;
    let frame = turned()?;
    let doc = Document::default();
    let circle = Segment::circle(Point2::new(5. * size, 0.), 2. * size, Sense::Forward);
    let disc =
        Region::new(vec![circle], Vec::new(), doc.resolution()).map_err(|_| Error::Invalid)?;
    let turn = scx_make::Turn::Partial {
        from: 0.,
        to: core::f64::consts::FRAC_PI_2,
    };
    let made = scx_make::revolve(&disc, &frame, turn, &mut PlainCx::new().cx(&doc))
        .map_err(|_| Error::Defect)?;
    let solid = BrepSolid::metered_only(made.body)?;
    let wall = solid
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .ok_or(Error::Defect)?;
    let p = frame.to_world(Point3::new(8. * size, 0.5 * size, size));
    let zone = solid.body.resolution().zone().mm();
    assert!(!round_support(wall.surface(), p, zone));
    let got = solid.query(p.to_array(), &mut Budget::unlimited(), &Stop::new())?;
    let want = hypot(hypot(3., 0.5) - 2., 1.) * size;
    assert!(
        (got - want).abs() < 1e-13 * p.to_vec().length(),
        "{got} {want}"
    );
    Ok(())
}

#[test]
fn a_skewed_balls_seam_ties_with_its_nominal_sphere() -> Result<(), Error> {
    use scx_surface::Sphere;
    let e = f64::EPSILON;
    let frame = Frame::from_axes(Point3::ORIGIN, Axis::new(1., 0., 6. * e), Axis::Z)
        .map_err(|_| Error::Invalid)?;
    let p = Point3::new(0., 1., 0.);
    let ball = |r| Sphere::new(frame, Length::from_mm(r), Sense::Forward);
    let small = ball(2.).map_err(|_| Error::Invalid)?;
    assert!(support::sphere(&small, p).mig() < 1.);
    assert!(support::sphere_beyond(&small, p, 1., 1e-5));
    assert!(!support::sphere_beyond(&small, p, 1_f64.next_up(), 1e-5));
    // A larger one can come nearer by more than is admitted.
    let r = 1_073_741_824.;
    let large = ball(r).map_err(|_| Error::Invalid)?;
    assert!(!support::sphere_beyond(&large, p, r - 1., 1e-5));
    Ok(())
}
