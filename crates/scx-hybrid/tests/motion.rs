// Written for solidcorex. Apache-2.0.
//! Continuous tool paths, including motion invisible to endpoint tests.
use scx_field::{Error, Field, Sphere, charge};
use scx_hybrid::sweep::motion::{BallPath, Motion, Outcome, Pose, Rates, Reason, Report, ToolBall};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    frame::Frame,
    interval::Ivl,
    units::Length,
    vector3d::{Point3, Vec3},
};

const MM: fn(f64) -> Length = Length::from_mm;
const DOMAIN: [f64; 2] = [0., 1.];

fn path<'a>(
    balls: &'a [ToolBall],
    motion: &'a dyn Motion,
    [a, b]: [f64; 2],
    cap: usize,
) -> Result<BallPath<'a>, Error> {
    BallPath::new(
        balls,
        motion,
        Extent1d::new(a, b).ok_or(Error::Invalid)?,
        cap,
    )
}

fn check(path: &BallPath<'_>, field: &dyn Field) -> Result<Report, Error> {
    path.against_field(
        field,
        MM(0.01),
        5000,
        &mut Budget::new(2_000_000),
        &Stop::new(),
    )
}

// Translate along Z and turn about Z by 2 atan(2t - 1). The tool's
// axis is fixed. Using its rate alone would entirely miss the roll.
struct Rolling;
impl Motion for Rolling {
    fn pose(&self, t: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
        let zero = Ivl::from(0.);
        let one = Ivl::from(1.);
        let t = Ivl::from(t);
        let u = t.mul_ulp(Ivl::from(2.)).sub_ulp(one);
        let uu = u.mul_ulp(u);
        let den = one.add_ulp(uu);
        let c = one.sub_ulp(uu).div_ulp(den);
        let s = u.mul_ulp(Ivl::from(2.)).div_ulp(den);
        let z = t.sub_ulp(Ivl::from(0.5));
        let mid = |x: Ivl| x.lo.midpoint(x.hi);
        let frame = Frame::new(
            Point3::new(0., 0., mid(z)),
            Vec3::Z,
            Vec3::new(mid(c), mid(s), 0.),
        )
        .ok_or(Error::Invalid)?;
        Pose::enclosing(
            frame,
            [zero, zero, z],
            [[c, s, zero], [zero.sub_ulp(s), c, zero], [zero, zero, one]],
        )
    }
    fn rates(&self, _: Extent1d, _: &mut Budget, _: &Stop) -> Result<Rates, Error> {
        // d(2 atan(2t - 1))/dt = 4/(1+(2t - 1)^2).
        Ok(Rates {
            translation: 1.,
            rotation: 4.,
        })
    }
}

#[test]
fn endpoint_and_midpoint_poses_all_miss_a_rolling_ball_collision() -> Result<(), Error> {
    let tool = [
        ToolBall::new(Vec3::ZERO, MM(0.125))?,
        ToolBall::new(Vec3::new(2., 0., 0.), MM(0.25))?,
    ];
    // At t = 1/4, the exact second centre is (6/5, -8/5, -1/4).
    let target = Sphere {
        center: [1.2, -1.6, -0.25],
        radius: 0.25,
    };
    for t in [0., 0.5, 1.] {
        let pose = check(&path(&tool, &Rolling, [t, t], 1)?, &target)?;
        assert_eq!(pose.outcome, Outcome::Separated);
    }
    // The expanded parent volume meets the target. That alone cannot
    // establish overlap. Both child intervals must fit the time cap.
    for cap in [1, 2] {
        let report = check(&path(&tool, &Rolling, DOMAIN, cap)?, &target)?;
        assert_eq!(report.spans, 1);
        assert!(matches!(
            report.outcome,
            Outcome::Unresolved {
                ball: 1,
                reason: Reason::Field,
                ..
            }
        ));
    }
    let full = path(&tool, &Rolling, DOMAIN, 3)?;
    let report = check(&full, &target)?;
    let Outcome::Overlap {
        ball,
        at,
        witness: Some(witness),
    } = report.outcome
    else {
        return Err(Error::Defect);
    };
    assert_eq!((report.spans, ball, at), (2, 1, 0.25));
    for x in [witness.min[0], witness.max[0]] {
        for y in [witness.min[1], witness.max[1]] {
            for z in [witness.min[2], witness.max[2]] {
                let sq = |v: f64| v * v;
                assert!(sq(x - 1.2) + sq(y + 1.6) + sq(z + 0.25) < 0.25 * 0.25);
            }
        }
    }
    // The same model stays in x >= -0.25 throughout.
    let away = Sphere {
        center: [-2., 0., 0.],
        radius: 0.25,
    };
    let report = check(&path(&tool, &Rolling, DOMAIN, 63)?, &away)?;
    assert_eq!(report.outcome, Outcome::Separated);
    assert!(report.spans > 1);
    Ok(())
}

struct Fixed {
    pose: Pose,
    rates: Rates,
}
impl Motion for Fixed {
    fn pose(&self, _: f64, budget: &mut Budget, stop: &Stop) -> Result<Pose, Error> {
        charge(budget, stop, 3)?;
        Ok(self.pose)
    }
    fn rates(&self, _: Extent1d, budget: &mut Budget, stop: &Stop) -> Result<Rates, Error> {
        charge(budget, stop, 2)?;
        Ok(self.rates)
    }
}
fn fixed(x: f64) -> Result<Fixed, Error> {
    let frame =
        Frame::from_axes(Point3::new(x, 0., 0.), Vec3::X, Vec3::Z).map_err(|_| Error::Invalid)?;
    Ok(Fixed {
        pose: Pose {
            frame,
            origin_error: MM(0.),
            basis_error: 0.,
        },
        rates: Rates {
            translation: 0.,
            rotation: 0.,
        },
    })
}

#[test]
fn error_can_erase_either_an_apparent_hit_or_apparent_clearance() -> Result<(), Error> {
    let target = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    let tool = [ToolBall::new(Vec3::new(2., 0., 0.), MM(0.25))?];
    for x in [1.2, 1.25, 1.3] {
        let mut m = fixed(x - 2.)?;
        let run = |m: &Fixed| check(&path(&tool, m, DOMAIN, 9)?, &target);
        match run(&m)?.outcome {
            Outcome::Separated => assert!(x > 1.25),
            Outcome::Overlap { .. } => assert!(x < 1.25),
            Outcome::Unresolved { .. } => assert_eq!(x, 1.25),
            _ => return Err(Error::Defect),
        }
        m.pose.origin_error = MM(0.06);
        assert!(matches!(run(&m)?.outcome, Outcome::Unresolved { .. }));
        m.pose.origin_error = Length::ZERO;
        m.pose.basis_error = 0.03;
        assert!(matches!(run(&m)?.outcome, Outcome::Unresolved { .. }));
    }
    Ok(())
}

#[test]
fn one_ulp_time_span_must_cover_the_farther_endpoint() -> Result<(), Error> {
    // For t in [1, next_up(1)], x = (t - 1) * 2^52 travels exactly
    // one mm. The only possible sampled midpoint rounds to an endpoint.
    struct Short;
    impl Motion for Short {
        fn pose(&self, t: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
            Ok(fixed((t - 1.) / f64::EPSILON)?.pose)
        }
        fn rates(&self, _: Extent1d, _: &mut Budget, _: &Stop) -> Result<Rates, Error> {
            Ok(Rates {
                translation: 1. / f64::EPSILON,
                rotation: 0.,
            })
        }
    }
    let tool = [ToolBall::new(Vec3::ZERO, MM(0.125))?];
    let target = Sphere {
        center: [1., 0., 0.],
        radius: 0.125,
    };
    let report = check(&path(&tool, &Short, [1., 1_f64.next_up()], 31)?, &target)?;
    assert_eq!(report.spans, 1);
    assert!(matches!(report.outcome, Outcome::Unresolved { .. }));
    Ok(())
}

#[test]
fn budget_covers_callbacks_and_every_ball() -> Result<(), Error> {
    let m = fixed(0.)?;
    let tool = [ToolBall::new(Vec3::ZERO, MM(0.125))?; 3];
    let target = Sphere {
        center: [4., 0., 0.],
        radius: 1.,
    };
    let path = path(&tool, &m, DOMAIN, 1)?;
    let stop = Stop::new();
    let run = |work: &mut Budget| path.against_field(&target, MM(0.125), 1, work, &stop);
    // Pose and rate dispatch plus their work, then one ball, one cell,
    // one capsule and one field enclosure per ball.
    let mut work = Budget::new(2 + 3 + 2 + 3 * 4);
    let report = run(&mut work)?;
    assert_eq!(report.outcome, Outcome::Separated);
    assert_eq!(work.remaining(), 0);
    assert_eq!(run(&mut Budget::new(work.used())), Ok(report));
    assert_eq!(run(&mut Budget::new(work.used() - 1)), Err(Error::Limit));
    stop.set();
    assert_eq!(run(&mut work), Err(Error::Cancelled));
    assert_eq!(work.used(), 19);
    Ok(())
}

struct NoBounds;
impl Field for NoBounds {
    fn sample(&self, _: [f64; 3]) -> Result<f64, Error> {
        Err(Error::Defect)
    }
}

#[test]
fn missing_field_evidence_and_callback_failures_survive() -> Result<(), Error> {
    struct Fail(Error);
    impl Motion for Fail {
        fn pose(&self, _: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
            Ok(fixed(0.)?.pose)
        }
        fn rates(&self, _: Extent1d, _: &mut Budget, stop: &Stop) -> Result<Rates, Error> {
            stop.set();
            Err(self.0)
        }
    }
    let tool = [ToolBall::new(Vec3::ZERO, MM(0.125))?];
    let run = |m: &dyn Motion| {
        path(&tool, m, DOMAIN, 1)?.against_field(
            &NoBounds,
            MM(0.01),
            1,
            &mut Budget::new(100),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(&fixed(0.)?)?.outcome,
        Outcome::Unresolved {
            reason: Reason::Field,
            ..
        }
    ));
    assert_eq!(run(&Fail(Error::Unknown)), Err(Error::Cancelled));
    assert_eq!(run(&Fail(Error::Defect)), Err(Error::Defect));
    Ok(())
}

#[test]
fn reject_invalid_and_unbounded_inputs() -> Result<(), Error> {
    let tool = [ToolBall::new(Vec3::ZERO, MM(0.125))?];
    let target = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    let run = |m: &Fixed| check(&path(&tool, m, DOMAIN, 1)?, &target);
    assert!(matches!(
        path(&[], &Rolling, DOMAIN, 1),
        Err(Error::Invalid)
    ));
    assert!(matches!(
        path(&tool, &Rolling, DOMAIN, 0),
        Err(Error::Invalid)
    ));
    for bad in [-1., f64::INFINITY, f64::NAN] {
        assert!(matches!(
            ToolBall::new(Vec3::ZERO, MM(bad)),
            Err(Error::Invalid)
        ));
        let mut m = fixed(0.)?;
        m.rates.rotation = bad;
        assert_eq!(run(&m), Err(Error::Invalid));
        let mut m = fixed(0.)?;
        m.rates.translation = bad;
        assert_eq!(run(&m), Err(Error::Invalid));
        let mut m = fixed(0.)?;
        m.pose.origin_error = MM(bad);
        assert_eq!(run(&m), Err(Error::Invalid));
        let mut m = fixed(0.)?;
        m.pose.basis_error = bad;
        assert_eq!(run(&m), Err(Error::Invalid));
    }
    let mut m = fixed(0.)?;
    m.pose.origin_error = MM(f64::MAX);
    assert_eq!(run(&m), Err(Error::Unknown));
    Ok(())
}

#[test]
fn a_signed_primitive_enclosure_proves_a_point_of_overlap() -> Result<(), Error> {
    use scx_brep::{Document, op::PlainCx};
    use scx_hybrid::native::BrepSolid;

    let doc = Document::default();
    let mut plain = PlainCx::with_budget(100_000);
    let mut cx = plain.cx(&doc);
    let shape = scx_make::sphere(&Frame::WORLD, MM(1.), &mut cx).map_err(|_| Error::Defect)?;
    let checked = scx_check::contract_with_budget(
        &shape.body,
        &mut cx,
        scx_check::Contacts::Manifold,
        &mut Budget::new(100_000),
    )
    .map_err(|_| Error::Defect)?;
    let body = BrepSolid::metered_only(checked.into_body())?;
    let tool = [ToolBall::new(Vec3::ZERO, MM(0.25))?];
    let run = |pass: &Fixed| {
        path(&tool, pass, [0., 0.], 1)?.against_brep(&body, &mut Budget::new(100_000), &Stop::new())
    };
    let mut pose = fixed(0.875)?;
    let Outcome::Overlap {
        ball,
        at,
        witness: Some(witness),
    } = run(&pose)?.outcome
    else {
        return Err(Error::Defect);
    };
    assert_eq!((ball, at), (0, 0.));
    assert_eq!(witness.min, [0.875, 0., 0.]);
    assert_eq!(witness.min, witness.max);

    // The nominal centre is in material, but the true ball could be
    // outside. At tangency with zero error the boundary cannot be excluded.
    pose.pose.origin_error = MM(0.5);
    for test in [pose, fixed(1.25)?] {
        assert!(matches!(
            run(&test)?.outcome,
            Outcome::Unresolved {
                reason: Reason::Boundary(_),
                ..
            }
        ));
    }
    assert_eq!(run(&fixed(1.5)?)?.outcome, Outcome::Separated);

    // The centre is outside the solid but within a radius of its
    // boundary. No common interior point was located.
    let mut grazing = fixed(1.125)?;
    assert_eq!(
        run(&grazing)?.outcome,
        Outcome::Overlap {
            ball: 0,
            at: 0.,
            witness: None
        }
    );
    // A valid pose error can erase that overlap. The travel and error
    // padding of the enclosing ball cannot supply evidence for a hit.
    grazing.pose.origin_error = MM(0.1875);
    assert!(matches!(run(&grazing)?.outcome, Outcome::Unresolved { .. }));

    // The whole ball fits inside the primitive's box. Its nominal
    // centre has a strictly positive signed-distance lower bound.
    let mut corner = fixed(0.)?;
    corner.pose.frame = Frame::from_axes(Point3::new(0.7, 0.7, 0.7), Vec3::X, Vec3::Z)
        .map_err(|_| Error::Defect)?;
    let small = [ToolBall::new(Vec3::ZERO, MM(0.0625))?];
    let corner_report = path(&small, &corner, [0., 0.], 1)?.against_brep(
        &body,
        &mut Budget::new(100_000),
        &Stop::new(),
    )?;
    assert_eq!(corner_report.outcome, Outcome::Separated);
    Ok(())
}

#[test]
fn the_transformed_centre_can_fall_between_representable_points() -> Result<(), Error> {
    let origin = 9_007_199_254_740_992.;
    let m = fixed(origin)?;
    let tool = [ToolBall::new(Vec3::X, MM(0.25))?];
    let target = Sphere {
        center: [origin, 0., 0.],
        radius: 0.25,
    };
    // The intended tool centre is origin + 1, yet this addition
    // rounds to origin. A witness at the rounded point would be false.
    assert_eq!(origin + 1., origin);
    let report = check(&path(&tool, &m, DOMAIN, 1)?, &target)?;
    assert!(matches!(report.outcome, Outcome::Unresolved { .. }));
    Ok(())
}

#[test]
fn enclosing_pose_checks_columns_and_interval_order() -> Result<(), Error> {
    let zero = Ivl::from(0.);
    let one = Ivl::from(1.);
    let origin = [Ivl::new(-3., 0.), Ivl::new(0., 4.), zero];
    // True frame can be the half-turn about X.
    let mut columns = [
        [one, zero, zero],
        [zero, Ivl::from(-1.), zero],
        [zero, zero, Ivl::from(-1.)],
    ];
    let pose = Pose::enclosing(Frame::WORLD, origin, columns)?;
    assert!(pose.origin_error.mm() >= 5.);
    assert!(pose.basis_error >= 2.);
    columns[1][1] = Ivl::new(1., -1.);
    assert!(matches!(
        Pose::enclosing(Frame::WORLD, origin, columns),
        Err(Error::Invalid)
    ));
    Ok(())
}

#[test]
fn inconsistent_child_poses_are_rejected_only_beyond_both_errors() -> Result<(), Error> {
    struct Shift {
        roll: bool,
        uncertain: bool,
    }
    impl Motion for Shift {
        fn pose(&self, t: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
            let parent = t == 0.5;
            let shift = if self.roll {
                0.
            } else if parent {
                0.125
            } else {
                -0.125
            };
            let x = if self.roll && !parent {
                Vec3::Y
            } else {
                Vec3::X
            };
            let frame = Frame::from_axes(Point3::new(shift, shift, 0.), x, Vec3::Z)
                .map_err(|_| Error::Defect)?;
            Ok(Pose {
                frame,
                origin_error: MM(if self.uncertain { 0.1875 } else { 0. }),
                basis_error: if self.uncertain { 0.8 } else { 0. },
            })
        }
        fn rates(&self, _: Extent1d, _: &mut Budget, _: &Stop) -> Result<Rates, Error> {
            // At dt=1/4 the translation allowance is 0.3. The two
            // coordinates each move 0.25, but their norm exceeds it.
            Ok(Rates {
                translation: 1.2,
                rotation: 0.,
            })
        }
    }
    let tool = [ToolBall::new(Vec3::ZERO, MM(0.25))?];
    for roll in [false, true] {
        let run = |uncertain, cap, work: &mut Budget| {
            path(&tool, &Shift { roll, uncertain }, DOMAIN, cap)?.against_field(
                &NoBounds,
                MM(0.1),
                1,
                work,
                &Stop::new(),
            )
        };
        // No comparison is possible without a child midpoint.
        let mut work = Budget::unlimited();
        assert!(matches!(
            run(false, 1, &mut work)?.outcome,
            Outcome::Unresolved { .. }
        ));
        assert_eq!(run(false, 3, &mut work), Err(Error::Invalid));
        // With these uncertainties a stationary pose is possible.
        // The true origin could be zero and the roll 45 degrees.
        let mut work = Budget::unlimited();
        let report = run(true, 3, &mut work)?;
        assert_eq!(report.spans, 3);
        assert!(matches!(report.outcome, Outcome::Unresolved { .. }));
        assert_eq!(run(true, 3, &mut Budget::new(work.used())), Ok(report));
        assert_eq!(
            run(true, 3, &mut Budget::new(work.used() - 1)),
            Err(Error::Limit)
        );
    }
    Ok(())
}

#[test]
fn a_clipped_procedural_cap_blocks_the_distance_fallback() -> Result<(), Error> {
    use scx_brep::{Document, op::PlainCx};
    use scx_hybrid::native::BrepSolid;
    use scx_surface::{Extrusion, Generator, Procedural};

    let doc = Document::default();
    let block = scx_make::block(&Frame::WORLD, [MM(1.); 3], &mut PlainCx::new().cx(&doc))
        .map_err(|_| Error::Defect)?;
    let id = block.faces.top;
    // Keep the same surface x=u, y=v, z=1 and all the original trims.
    // Shortening the extrusion's domain clips the box used at the top.
    let with_top = |end| {
        let mut draft = block.body.edit();
        let face = draft.face_mut(id).ok_or(Error::Defect)?;
        let generator = Generator::Line {
            origin: Point3::new(0., 0., 1.),
            direction: Vec3::X,
        };
        let span = |v| Extent1d::new(0., v).ok_or(Error::Invalid);
        let top = Extrusion::from_generator(&generator, span(1.)?, Vec3::Y, span(end)?)
            .map_err(|_| Error::Defect)?;
        face.surface = Procedural::new(top).map_err(|_| Error::Defect)?.into();
        let (body, _) = draft.finish(&doc).map_err(|_| Error::Defect)?;
        BrepSolid::metered_only(body)
    };
    let tool = [ToolBall::new(Vec3::ZERO, MM(2.))?];
    let mut pose = fixed(0.)?;
    let p = Point3::new(0.5, 0.5, 0.5);
    pose.pose.frame = Frame::from_axes(p, Vec3::X, Vec3::Z).map_err(|_| Error::Defect)?;
    let path = path(&tool, &pose, [0., 0.], 1)?;
    let stop = Stop::new();
    let full = with_top(1.)?;
    let mut work = Budget::unlimited();
    let hit = path.against_brep(&full, &mut work, &stop)?;
    assert!(matches!(hit.outcome, Outcome::Overlap { .. }));
    let clipped = with_top(1. - 1e-6)?;
    let cap = clipped.body().face(id).ok_or(Error::Defect)?;
    assert!(cap.uv_box().ok_or(Error::Defect)?.y_max() < 1.);
    assert!(cap.surface_box().ok_or(Error::Defect)?.y_max() < 1.);
    let mut work = Budget::unlimited();
    let refused = path.against_brep(&clipped, &mut work, &stop)?;
    assert!(matches!(
        refused.outcome,
        Outcome::Unresolved {
            reason: Reason::Boundary(_),
            ..
        }
    ));
    assert_eq!(
        path.against_brep(&clipped, &mut Budget::new(work.used() - 1), &stop),
        Err(Error::Limit)
    );
    Ok(())
}
