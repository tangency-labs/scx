// Written for solidcorex. Apache-2.0.
//! End-to-end distance regression for a STEP solid with rational caps.
use scx_brep::{Document, op::PlainCx};
use scx_hybrid::native::{BrepSolid, DistanceLimit, DistanceReport};
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};

fn explain(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}

fn saddle() -> Result<BrepSolid, String> {
    // Two biquadratic 3 by 3 nets sampled from z=xy and z=xy-0.75.
    // Each centre weight is 1.5. Unit perimeter weights keep the wall
    // boundaries straight while the rational interiors change.
    import(include_str!("data/rational-saddle.step"))
}

fn import(step: &str) -> Result<BrepSolid, String> {
    let parsed = scx_p21::parse(step).map_err(explain)?;
    assert!(parsed.warnings.is_empty());
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let mut options = scx_step::ReadOptions::default();
    options.closed_models = scx_step::ClosedModels::Surfaces;
    let imported = scx_step::import(&parsed.exchange, &options, &mut cx).map_err(explain)?;
    let [part] = imported.built.as_slice() else {
        return Err("expected one saddle".into());
    };
    assert!(part.findings.is_clean());
    assert_eq!(part.kind, scx_step::SolidOrSheet::Solid);
    let checked = scx_check::contract_with_budget(
        &part.body,
        &mut cx,
        scx_check::Contacts::Manifold,
        &mut Budget::new(10_000_000),
    )
    .map_err(explain)?;
    let solid = BrepSolid::metered_only(checked.into_body()).map_err(explain)?;
    let caps = solid
        .body()
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Nurbs(n) if n.weights().is_some()))
        .count();
    assert_eq!(caps, 2);
    Ok(solid)
}

#[test]
fn straight_wall_distances_survive_rational_step_import() -> Result<(), String> {
    let solid = saddle()?;
    let stop = Stop::new();
    // The orthogonal projection lies on the wall. Both caps stay in
    // [1, 2]², so no other point of the solid can be closer.
    for p in [
        [0.75, 1.5, 1.25],
        [1.5, 0.75, 1.25],
        [2.25, 1.5, 2.75],
        [1.5, 2.25, 2.75],
        // The projection is shared by a planar wall and a rational cap.
        [0.75, 1.5, 1.5],
        [0.75, 1.5, 0.75],
    ] {
        let d = solid
            .query(p, &mut Budget::new(50_000), &stop)
            .map_err(explain)?;
        assert_eq!(d.to_bits(), 0.25_f64.to_bits(), "{p:?}");
    }
    Ok(())
}

#[test]
fn near_cap_foot_does_not_hide_the_closer_inside_wall() -> Result<(), String> {
    let solid = saddle()?;
    let stop = Stop::new();
    // The upper cap foot is near its y=1 trim. The query is on the
    // material side so its wall witness cannot separate the cap hull.
    let p = [1.5, 1.03125, 1.25];
    let mut budget = Budget::new(50_000);
    let d = solid.query(p, &mut budget, &stop).map_err(explain)?;
    assert_eq!(d.to_bits(), (-0.03125_f64).to_bits());
    assert_eq!(
        solid.query(p, &mut Budget::new(budget.used() - 1), &stop),
        Err(scx_field::Error::Limit)
    );
    // Even a resolved minimum cannot settle the sign in the coincidence band.
    let almost_on = [1.5, 1_f64.next_up(), 1.25];
    assert_eq!(
        solid.query(almost_on, &mut Budget::new(50_000), &stop),
        Err(scx_field::Error::Unknown)
    );
    let mut work = Budget::new(50_000);
    let report = solid
        .distance_report_at(Point3::from(almost_on), &mut work, &stop)
        .map_err(explain)?;
    let DistanceReport::Undecided {
        limit:
            DistanceLimit::Sign {
                member: Some(scx_brep::Entity::Face(face)),
            },
        range,
    } = report
    else {
        return Err(format!("expected a wall coincidence, got {report:?}"));
    };
    assert!(scx_bodyq::outward_plane(solid.body(), face).is_ok());
    // The y=1 wall is one representable step outside this point.
    let distance = 1. - almost_on[1];
    assert!(range.lo <= distance && distance <= range.hi);
    assert!(range.lo < 0. && range.hi > 0.);
    // A box enclosing a single interior wall point rules out the
    // millimetre-scale upper bound from the entire wall.
    let zone = solid.body().resolution().zone().mm();
    assert!(range.lo <= -zone && range.hi >= zone);
    assert!(range.lo > -2. * zone && range.hi < 2. * zone);
    assert_eq!(
        solid.distance_report_at(
            Point3::from(almost_on),
            &mut Budget::new(work.used() - 1),
            &stop
        ),
        Err(scx_field::Error::Limit)
    );
    Ok(())
}

#[test]
fn a_rational_cap_with_a_full_multiplicity_knot_keeps_the_inside_wall() -> Result<(), String> {
    // Reuse the same 3 by 3 nets but make each cap degree one in
    // u with two spans. The perimeter still traces the same lines.
    let step = include_str!("data/rational-saddle.step")
        .replace("B_SPLINE_SURFACE(2,2,", "B_SPLINE_SURFACE(1,2,")
        .replace(
            "B_SPLINE_SURFACE_WITH_KNOTS((3,3),(3,3),(0.,1.),",
            "B_SPLINE_SURFACE_WITH_KNOTS((2,1,2),(3,3),(0.,0.5,1.),",
        );
    assert_eq!(step.matches("B_SPLINE_SURFACE(1,2,").count(), 2);
    let solid = import(&step)?;
    // In the closed 1/32 ball, z >= x on the top net and
    // z <= x + 2(y - 1) - 3/4 on the bottom net exclude both
    // caps by their control points. The nearest wall is y=1.
    let p = [1.5, 1.03125, 1.25];
    let mut work = Budget::new(50_000);
    let stop = Stop::new();
    let d = solid.query(p, &mut work, &stop).map_err(explain)?;
    assert_eq!(d.to_bits(), (-0.03125_f64).to_bits());
    assert_eq!(
        solid.query(p, &mut Budget::new(work.used() - 1), &stop),
        Err(scx_field::Error::Limit)
    );
    Ok(())
}

#[test]
fn a_continuous_sweep_can_pass_inside_the_global_box() -> Result<(), String> {
    use scx_hybrid::sweep::{BallSweep, Separation};
    use scx_num::{units::Length, vector3d::Point3};
    let solid = saddle()?;
    let stop = Stop::new();
    let sweep = |x0, x1, z| {
        BallSweep::new(
            Point3::new(x0, 1.5, z),
            Point3::new(x1, 1.5, z),
            Length::from_mm(0.0625),
        )
        .map_err(explain)
    };
    // Both endpoints outside. The top at y=1.5 reaches z=3 at x=2.
    // The enclosing body box extends up to z=4.
    let mut work = Budget::unlimited();
    let clear = sweep(0.75, 2.25, 3.25)?;
    assert_eq!(
        clear
            .against_brep(&solid, &mut work, &stop)
            .map_err(explain)?,
        Separation::Separated
    );
    let used = work.used();
    assert_eq!(
        clear.against_brep(&solid, &mut Budget::new(used - 1), &stop),
        Err(scx_field::Error::Limit)
    );
    assert_eq!(
        clear.against_brep(&solid, &mut Budget::new(used), &stop),
        Ok(Separation::Separated)
    );
    // The same endpoints in XY also span material at z=1.875.
    for z in [1.875, 3.] {
        assert!(matches!(
            sweep(2.25, 0.75, z)?.against_brep(&solid, &mut work, &stop),
            Ok(Separation::Unresolved(_))
        ));
    }
    assert_eq!(
        sweep(1.4, 1.6, 1.875)?.against_brep(&solid, &mut work, &stop),
        Ok(Separation::NoExteriorAnchor)
    );
    stop.set();
    assert_eq!(
        clear.against_brep(&solid, &mut work, &stop),
        Err(scx_field::Error::Cancelled)
    );
    Ok(())
}

#[test]
fn moving_cover_can_use_an_exterior_anchor_from_another_span() -> Result<(), String> {
    use scx_field::Error;
    use scx_hybrid::sweep::motion::{BallPath, Motion, Outcome, Pose, Rates, ToolBall};
    use scx_num::{
        extent1d::Extent1d,
        frame::Frame,
        interval::Ivl,
        units::Length,
        vector3d::{Point3, Vec3},
    };

    struct Pass(f64);
    impl Motion for Pass {
        fn pose(&self, t: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
            let x = Ivl::from(t)
                .mul_ulp(Ivl::from(1.5))
                .add_ulp(Ivl::from(0.75));
            let origin = Point3::new(x.lo.midpoint(x.hi), 1.5, self.0);
            let frame = Frame::from_axes(origin, Vec3::X, Vec3::Z).map_err(|_| Error::Invalid)?;
            Ok(Pose {
                frame,
                origin_error: Length::from_mm(x.sub_ulp(Ivl::from(origin.x)).mag()),
                basis_error: 0.,
            })
        }
        fn rates(&self, _: Extent1d, _: &mut Budget, _: &Stop) -> Result<Rates, Error> {
            Ok(Rates {
                translation: 1.5,
                rotation: 0.,
            })
        }
    }

    let solid = saddle()?;
    let stop = Stop::new();
    let ball = |x, z| ToolBall::new(Vec3::new(x, 0., z), Length::from_mm(0.0625)).map_err(explain);
    let tool = [ball(0., 0.)?, ball(0., 0.25)?];
    let domain = Extent1d::new(0., 1.).ok_or("domain")?;
    let run = |height, work: &mut Budget| {
        BallPath::new(&tool, &Pass(height), domain, 127)?.against_brep(&solid, work, &stop)
    };
    // The entire move is the translation checked above. No individual
    // midpoint inside the body's box establishes exterior membership.
    let mut work = Budget::unlimited();
    let clear = run(3.25, &mut work).map_err(explain)?;
    assert_eq!(clear.outcome, Outcome::Separated);
    assert!(clear.spans > 1 && work.used() < 25_000);
    assert_eq!(run(3.25, &mut Budget::new(work.used())), Ok(clear));
    assert_eq!(
        run(3.25, &mut Budget::new(work.used() - 1)),
        Err(Error::Limit)
    );
    // The nonprimitive STEP saddle has rational caps at z=1.5 and
    // z=2.25 on this vertical. Both face boxes contain the centre.
    // The cheap enclosure cannot prove a hit. Classification bounds
    // signed distance above by zero, strictly below the inner radius.
    let p = Point3::new(1.5, 1.5, 1.875);
    let cell = scx_field::Aabb {
        min: p.to_array(),
        max: p.to_array(),
    };
    let mut probe = Budget::unlimited();
    let coarse = scx_hybrid::NativeSolid::distance_range_with(&solid, cell, &mut probe, &stop)
        .map_err(explain)?;
    assert!(coarse.hi > 0.0625);
    let mut probe = Budget::unlimited();
    let refined = solid
        .distance_bounds_at(p, &mut probe, &stop)
        .map_err(explain)?;
    assert_eq!(refined.hi, 0.);
    let mut work = Budget::unlimited();
    let hit = run(1.875, &mut work).map_err(explain)?;
    assert!(work.used() > probe.used() && work.used() < 25_000);
    assert_eq!(hit.spans, 1);
    assert_eq!(
        hit.outcome,
        Outcome::Overlap {
            ball: 0,
            at: 0.5,
            witness: None
        }
    );
    assert_eq!(run(1.875, &mut Budget::new(work.used())), Ok(hit));
    assert_eq!(
        run(1.875, &mut Budget::new(work.used() - 1)),
        Err(Error::Limit)
    );

    let at = Extent1d::point(0.5).ok_or("pose")?;
    // The centre (1.03125, 1.5, 3.25) lies inside the body box. The
    // ball itself reaches out through its low-x side and misses the cap.
    let near = [ball(-0.46875, 0.)?];
    let bounds = solid.spatial_bounds();
    assert!(bounds.min[0] < 1.03125 && bounds.min[0] > 0.96875);
    let reach = BallPath::new(&near, &Pass(3.25), at, 1)
        .map_err(explain)?
        .against_brep(&solid, &mut work, &stop)
        .map_err(explain)?;
    assert_eq!(reach.outcome, Outcome::Separated);

    // Two disconnected stationary balls. One is outside the box, the
    // other entirely inside material. Neither meets the boundary.
    let tool = [ball(-1., 0.)?, ball(0., 0.)?];
    let stationary = |work: &mut Budget| {
        BallPath::new(&tool, &Pass(1.875), at, 1)?.against_brep(&solid, work, &stop)
    };
    let mut work = Budget::unlimited();
    let trapped = stationary(&mut work).map_err(explain)?;
    assert_eq!(
        trapped.outcome,
        Outcome::Overlap {
            ball: 1,
            at: 0.5,
            witness: None
        }
    );
    assert_eq!(stationary(&mut Budget::new(work.used())), Ok(trapped));
    assert_eq!(
        stationary(&mut Budget::new(work.used() - 1)),
        Err(Error::Limit)
    );
    stop.set();
    assert_eq!(run(3.25, &mut work), Err(Error::Cancelled));
    Ok(())
}
