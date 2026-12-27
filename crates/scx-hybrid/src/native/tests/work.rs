// Written for solidcorex. Apache-2.0.
use super::*;

#[test]
fn typed_distance_distinguishes_uncertainty_and_failure() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let stop = Stop::new();
    let p = Point3::new(4., 0., 3.);
    let mut budget = Budget::new(1);
    assert_eq!(
        src.distance_at(p, &mut budget, &stop)?,
        Answer::Value(Length::from_mm(1.))
    );
    assert_eq!(src.distance_at(p, &mut budget, &stop), Err(Error::Limit));
    let near = Point3::new(0., 3. + src.body().resolution().zone().mm() * 0.25, 3.);
    assert_eq!(
        src.distance_at(near, &mut Budget::unlimited(), &stop)?,
        Answer::Undecided { node: None }
    );
    Ok(())
}

#[test]
fn query_failures_retain_kernel_kind() {
    use scx_bodyq::{BodyqDefect, BodyqRefusal};
    assert_eq!(query_error(BodyqError::Cancelled), Error::Cancelled);
    assert_eq!(
        query_error(BodyqError::Exhausted { limit: 3 }),
        Error::Limit
    );
    assert_eq!(
        query_error(BodyqError::Refused(BodyqRefusal::NotFinite)),
        Error::Refused
    );
    assert_eq!(
        query_error(BodyqError::Defect(BodyqDefect::NoBoundary)),
        Error::Defect
    );
}

#[test]
fn shared_work_through_registered_body_and_clearance() -> Result<(), Error> {
    let motor = BrepSolid::new(motor_body(&Frame::WORLD, 3.)?, 0)?;
    let point = [4., 0., 2.];
    assert_eq!(motor.signed_distance(point), Err(Error::Limit));
    let mut registry = Registry::new();
    registry.insert(4, 2, motor, 0.25)?;
    let provider = registry.resolve(4, 2)?;
    let stop = Stop::new();
    let mut budget = Budget::new(3);
    assert_eq!(provider.sample_with(point, &mut budget, &stop)?, 0.75);
    assert_eq!(
        provider.gradient_with(point, &mut budget, &stop)?,
        [1., 0., 0.]
    );
    assert!(!registry.inside_keepout_with(4, 2, point, &mut budget, &stop)?);
    assert_eq!(budget.used(), 3);
    assert_eq!(
        provider.sample_with(point, &mut budget, &stop),
        Err(Error::Limit)
    );
    assert_eq!(budget.used(), 4);
    stop.set();
    assert_eq!(
        provider.sample_with(point, &mut budget, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(
        provider.gradient_with(point, &mut budget, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(
        registry.inside_keepout_with(4, 2, point, &mut budget, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(budget.used(), 4);
    Ok(())
}

#[test]
fn uncertain_search_still_consumes_caller_work() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let p = [0., 3. + src.body().resolution().zone().mm() * 0.25, 3.];
    let stop = Stop::new();
    let mut total = Budget::unlimited();
    assert_eq!(
        src.signed_distance_with(p, &mut total, &stop),
        Err(Error::Unknown)
    );
    assert!(total.used() > 1);
    let mut short = Budget::new(total.used() - 1);
    assert_eq!(
        src.signed_distance_with(p, &mut short, &stop),
        Err(Error::Limit)
    );
    assert_eq!(short.used(), total.used());
    Ok(())
}

#[test]
fn placed_plan_and_ray_share_native_budget() -> Result<(), Error> {
    use crate::ray::Ray;
    use scx_field::{BatchError, Field};
    let src = BrepSolid::metered_only(motor_body(&Frame::WORLD, 3.)?)?;
    let mut registry = Registry::new();
    let solid = registry
        .insert_brep(11, 1, src)?
        .placed([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]], [10., 0., 0.])?;
    let field = solid.bind(&registry)?;
    let mut budget = Budget::new(10);
    let stop = Stop::new();
    let p = [10., 4., 2.];
    assert_eq!(field.sample_with(p, &mut budget, &stop)?, 1.);
    assert_eq!(field.gradient_with(p, &mut budget, &stop)?, [0., 1., 0.]);
    assert!(
        field
            .bounds_with(Aabb { min: p, max: p }, &mut budget, &stop)?
            .lo
            > 0.
    );
    // Two instructions per call plus one native analytic query each for
    // sample and bounds, and two for the value and derivative.
    assert_eq!(budget.used(), 10);
    let mut short = Budget::new(5);
    assert!(matches!(
        field.batch_with_budget(&[Point3::new(10., 4., 2.); 2], &mut short, &stop),
        Err(BatchError::Exhausted(_))
    ));
    assert_eq!(short.used(), 6);
    let ray = Ray {
        origin: [10., 0., 2.],
        direction: [0., 1., 0.],
    };
    let range = Interval { lo: 0., hi: 4. };
    let mut total = Budget::unlimited();
    let candidates = ray.isolate_with_budget(&field, range, 0.125, &mut total, &stop)?;
    assert_eq!(candidates.len(), 1);
    let mut short = Budget::new(total.used() - 1);
    assert_eq!(
        ray.isolate_with_budget(&field, range, 0.125, &mut short, &stop),
        Err(Error::Limit)
    );
    stop.set();
    assert_eq!(
        ray.isolate_with_budget(&field, range, 0.125, &mut total, &stop),
        Err(Error::Cancelled)
    );
    Ok(())
}

#[test]
fn preview_admission_reaches_native_enclosure() -> Result<(), Error> {
    use scx_field_mesh::{MeshError, Settings};
    let mut registry = Registry::new();
    let src = BrepSolid::metered_only(motor_body(&Frame::WORLD, 3.)?)?;
    let solid = registry.insert_brep(5, 1, src)?;
    let outside = Aabb {
        min: [10.; 3],
        max: [11.; 3],
    };
    let settings = Settings {
        tolerance: 1.,
        max_cells: 100,
    };
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let preview = solid.preview_with_budget(&registry, outside, settings, &mut budget, &stop);
    assert!(preview.is_ok_and(|m| m.triangles.is_empty() && m.visited_cells == 1));
    assert!(budget.used() >= 3);
    let mut short = Budget::new(budget.used() - 1);
    assert!(matches!(
        solid.preview_with_budget(&registry, outside, settings, &mut short, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    stop.set();
    assert!(matches!(
        solid.preview_with_budget(&registry, outside, settings, &mut budget, &stop),
        Err(MeshError::Field(Error::Cancelled))
    ));
    Ok(())
}

#[test]
fn metered_snapshot_refuses_private_work_through_a_bound_field() -> Result<(), Error> {
    use scx_field::Field;

    let src = BrepSolid::metered_only(motor_body(&Frame::WORLD, 3.)?)?;
    let p = [4., 0., 2.];
    let cell = Aabb { min: p, max: p };
    let point = Point3::from(p);
    assert_eq!(src.signed_distance(p), Err(Error::Refused));
    assert_eq!(src.normal(p), Err(Error::Refused));
    assert_eq!(src.distance_range(cell), Err(Error::Refused));
    assert_eq!(src.closest(point), Err(Error::Refused));

    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let hit = src.closest_with(point, &mut budget, &stop)?;
    assert!(hit.exact);
    assert!(budget.used() > 0);
    let mut registry = Registry::new();
    let solid = registry.insert_brep(1, 1, src)?;
    let plan = solid.bind(&registry)?;
    assert_eq!(plan.sample(p), Err(Error::Refused));
    assert_eq!(plan.gradient(p), Err(Error::Refused));
    assert_eq!(plan.bounds(cell), Err(Error::Refused));
    assert_eq!(plan.batch(&[p; 8]), Err(Error::Refused));

    // One external instruction and one analytic distance per point.
    let mut shared = Budget::new(4);
    assert_eq!(plan.sample_with(p, &mut shared, &stop)?, 1.);
    assert_eq!(
        plan.batch_with_budget(&[point], &mut shared, &stop),
        Ok(vec![1.])
    );
    assert_eq!(shared.remaining(), 0);
    assert_eq!(plan.sample_with(p, &mut shared, &stop), Err(Error::Limit));
    stop.set();
    assert_eq!(
        plan.sample_with(p, &mut shared, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(shared.used(), 5);
    Ok(())
}

#[test]
fn native_probe_batch_keeps_near_wall_uncertainty_local() -> Result<(), Box<dyn std::error::Error>>
{
    use scx_field_eval::Sample;
    let motor = BrepSolid::metered_only(motor_body(&Frame::WORLD, 3.)?)?;
    let near = 3. + motor.body().resolution().zone().mm() * 0.25;
    let mut registry = Registry::new();
    let solid = registry.insert_brep(4, 2, motor)?;
    let field = solid.bind(&registry)?;
    let points = [2., near, 4.].map(|x| Point3::new(0., x, 3.));
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    let expected = |value| {
        Answer::Value(Sample {
            value,
            gradient: Answer::Value(Axis::Y),
        })
    };
    assert_eq!(
        field.samples_at(&points, &mut work, &stop)?,
        [
            expected(-1.),
            Answer::Undecided { node: Some(0) },
            expected(1.)
        ]
    );
    let mut separate = Budget::unlimited();
    for p in points {
        field.gradient_at(p, &mut separate, &stop)?;
    }
    assert_eq!(work.used(), separate.used());
    let mut short = Budget::new(work.used() - 1);
    let failure = field.samples_at(&points, &mut short, &stop).err();
    assert_eq!(
        failure.map(|e| (e.point, e.error.cause)),
        Some((Some(2), Error::Limit))
    );
    assert_eq!(short.used(), work.used());
    Ok(())
}

#[test]
fn report_keeps_signed_values_and_names_the_coincident_wall() -> Result<(), Error> {
    let src = BrepSolid::metered_only(motor_body(&Frame::WORLD, 3.)?)?;
    let zone = src.body().resolution().zone().mm();
    let stop = Stop::new();
    for y in [2., 3., 4., 3. - zone / 4., 3. + zone / 4.] {
        let p = Point3::new(0., y, 3.);
        let mut scalar = Budget::unlimited();
        let answer = src.distance_at(p, &mut scalar, &stop)?;
        let mut work = Budget::unlimited();
        let report = src.distance_report_at(p, &mut work, &stop)?;
        let d = y - 3.;
        if d == 0. || d.abs() > zone {
            assert_eq!(answer, Answer::Value(Length::from_mm(d)));
            assert_eq!(report, DistanceReport::Value(Length::from_mm(d)));
            assert_eq!(work.used(), scalar.used());
        } else {
            assert_eq!(answer, Answer::Undecided { node: None });
            let DistanceReport::Undecided {
                limit:
                    DistanceLimit::Sign {
                        member: Some(Entity::Face(id)),
                    },
                range,
            } = report
            else {
                return Err(Error::Defect);
            };
            assert!(cylinder_face(src.body(), id).is_ok());
            assert!(range.lo <= d && d <= range.hi);
            assert!(range.lo < 0. && range.hi > 0. && range.hi - range.lo < 3. * zone);
            assert_eq!(work.used(), scalar.used() + 1);
            assert_eq!(
                src.distance_report_at(p, &mut Budget::new(scalar.used()), &stop),
                Err(Error::Limit)
            );
        }
    }
    Ok(())
}

#[test]
fn overflow_keeps_an_exterior_lower_bound_without_hiding_failures() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let p = Point3::from([f64::MAX; 3]);
    let stop = Stop::new();
    let mut budget = Budget::new(2);
    let DistanceReport::Undecided {
        limit: DistanceLimit::Numerical,
        range,
    } = src.distance_report_at(p, &mut budget, &stop)?
    else {
        return Err(Error::Defect);
    };
    assert!(range.lo > 0. && range.lo.is_finite());
    assert_eq!(range.hi, f64::INFINITY);
    assert_eq!(budget.used(), 2);
    assert_eq!(
        src.distance_report_at(Point3::from([f64::NAN; 3]), &mut budget, &stop),
        Err(Error::Invalid)
    );
    stop.set();
    assert_eq!(
        src.distance_report_at(p, &mut budget, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(budget.used(), 2);
    Ok(())
}
