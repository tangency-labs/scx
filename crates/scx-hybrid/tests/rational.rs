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
    let report = solid
        .distance_report_at(Point3::from(almost_on), &mut Budget::new(50_000), &stop)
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
