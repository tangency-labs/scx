// Written for solidcorex. Apache-2.0.
use super::*;

fn projection(src: &BrepSolid, p: [f64; 3]) -> Result<Projection, Error> {
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let run = |b: &mut Budget, stop: &Stop| src.projection_at(p.into(), b, stop);
    let result = run(&mut work, &stop)?;
    let Answer::Value(report) = result else {
        return Err(Error::Unknown);
    };
    assert_eq!(run(&mut Budget::new(work.used()), &stop), Ok(result));
    assert_eq!(
        run(&mut Budget::new(work.used() - 1), &stop),
        Err(Error::Limit)
    );
    stop.set();
    assert_eq!(run(&mut Budget::unlimited(), &stop), Err(Error::Cancelled));
    let old = src.closest_with(p.into(), &mut Budget::unlimited(), &Stop::new())?;
    assert_eq!(report.point, old.point);
    assert_eq!(report.distance.mm().abs(), old.distance.mm());
    assert_eq!(Entity::Face(report.face), old.member);
    Ok(report)
}

#[test]
fn a_tilted_cylinder_has_the_same_outward_gradient_on_both_sides() -> Result<(), Error> {
    let frame = Frame::new(
        Point3::new(1., -2., 3.),
        Axis::new(3., 0., 4.),
        Axis::new(0., 1., 0.),
    )
    .ok_or(Error::Invalid)?;
    let src = motor(&frame, 3.)?;
    assert!(src.primitive.is_none());
    let radial = frame.x().as_vec() * 0.6 + frame.y().as_vec() * 0.8;
    let centre = frame.origin() + frame.z().as_vec() * 3.5;
    for d in [-0.375, 0.375] {
        let p = (centre + radial * (3. + d)).to_array();
        let r = projection(&src, p)?;
        assert_eq!(r.feature, Some(Entity::Face(r.face)));
        assert!((r.distance.mm() - d).abs() < 1e-12);
        let ProjectionGradient::Direction(g) = r.gradient else {
            panic!("{r:?}")
        };
        for (a, b) in g.into_iter().zip(radial.to_array()) {
            assert!((a - b).abs() < 1e-12);
        }
    }
    Ok(())
}

fn cube() -> Result<BrepSolid, Error> {
    let made = scx_make::block(
        &Frame::WORLD,
        [Length::from_mm(4.); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    BrepSolid::metered_only(made.body)
}

#[test]
fn a_block_distinguishes_a_tie_from_a_single_edge_or_corner() -> Result<(), Error> {
    let src = cube()?;
    let p = projection(&src, [1., 2., 2.])?;
    assert_eq!(p.gradient, ProjectionGradient::Direction([-1., 0., 0.]));
    let tie = projection(&src, [2., 2., 2.])?;
    let ProjectionGradient::Competing { face, point } = tie.gradient else {
        panic!("{tie:?}")
    };
    assert_ne!(tie.face, face);
    assert_ne!(tie.point, point);
    assert_eq!(point.distance(Point3::new(2., 2., 2.)), 2.);
    let edge = projection(&src, [-1., -1., 2.])?;
    assert!(matches!(edge.feature, Some(Entity::Edge(_))));
    assert_eq!(edge.gradient, ProjectionGradient::Unresolved);
    let corner = projection(&src, [-1.; 3])?;
    assert!(matches!(corner.feature, Some(Entity::Vertex(_))));
    assert_eq!(corner.gradient, ProjectionGradient::Unresolved);
    let on = projection(&src, [0., 2., 2.])?;
    assert_eq!(on.distance.mm(), 0.);
    assert_eq!(on.gradient, ProjectionGradient::Unresolved);
    Ok(())
}

#[test]
fn an_unmatched_feature_keeps_the_signed_witness() -> Result<(), Error> {
    let src = cube()?;
    let p = Point3::new(1., 2., 2.);
    let stop = Stop::new();
    let mut hit = src.closest_with(p, &mut Budget::unlimited(), &stop)?;
    // Simulate a one-ulp difference along the face between the nearest
    // point and its replay. The numerical distance is unchanged.
    hit.point.z = hit.point.z.next_up();
    assert_eq!(p.distance(hit.point), hit.distance.mm());
    let run = |work: &mut Budget| src.project_witness(p, hit, work, &stop);
    let mut work = Budget::unlimited();
    let r = run(&mut work)?;
    assert_eq!(r.point, hit.point);
    assert_eq!(r.distance.mm(), -1.);
    assert_eq!(Entity::Face(r.face), hit.member);
    assert_eq!(r.feature, None);
    assert_eq!(r.gradient, ProjectionGradient::Unresolved);
    assert_eq!(run(&mut Budget::new(work.used())), Ok(r));
    assert_eq!(run(&mut Budget::new(work.used() - 1)), Err(Error::Limit));
    stop.set();
    assert_eq!(run(&mut Budget::unlimited()), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn the_cylinder_axis_cannot_supply_a_radial_direction() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    // A primitive scalar can be known even though the rim search did
    // not settle a specific foot to return at this seam.
    let p = [0., 0., 3.5];
    assert_eq!(src.signed_distance(p)?, -3.);
    assert_eq!(src.normal(p), Err(Error::Unknown));
    assert_eq!(
        src.projection_at(p.into(), &mut Budget::unlimited(), &Stop::new())?,
        Answer::Undecided { node: None }
    );
    Ok(())
}

#[test]
fn clipped_sphere_requires_a_proved_meridian_before_projection_or_normal() -> Result<(), Error> {
    // A ball centred at (4,4,7) with radius 2 cuts a pocket in the block.
    // The nearest point in the equatorial plane is on the retained wall.
    let p = Point3::new(4., 5.5, 7.);
    let stop = Stop::new();
    let full = clipped_sphere(false)?;
    let hit = projection(&full, p.to_array())?;
    assert_eq!(hit.distance.mm(), 0.5);
    assert_eq!(hit.point, Point3::new(4., 6., 7.));
    let inward = [0., -1., 0.];
    assert_eq!(hit.gradient, ProjectionGradient::Direction(inward));
    assert_eq!(
        full.normal_with(p.to_array(), &mut Budget::unlimited(), &stop)?,
        inward
    );

    // The same query cannot rely on a meridian extending past the pole.
    let shifted = clipped_sphere(true)?;
    let project = |b: &mut Budget| shifted.projection_at(p, b, &stop);
    let normal = |b: &mut Budget| shifted.normal_with(p.to_array(), b, &stop);
    let mut work = Budget::new(2);
    assert_eq!(project(&mut work), Err(Error::Unsupported));
    assert_eq!(work.used(), 1);
    assert_eq!(normal(&mut work), Err(Error::Unsupported));
    assert_eq!(work.used(), 2);
    assert_eq!(project(&mut Budget::new(0)), Err(Error::Limit));
    assert_eq!(normal(&mut Budget::new(0)), Err(Error::Limit));
    stop.set();
    assert_eq!(project(&mut work), Err(Error::Cancelled));
    assert_eq!(normal(&mut work), Err(Error::Cancelled));
    assert_eq!(work.used(), 2);
    Ok(())
}
