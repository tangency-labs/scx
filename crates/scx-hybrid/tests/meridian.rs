// Written for solidcorex. Apache-2.0.
//! Imported pocket and cavity walls. Compare the distances around the
//! retained spherical seam with the analytic reference in the same frame.
use scx_brep::{Document, op::PlainCx};
use scx_field::Error;
use scx_hybrid::native::BrepSolid;
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_step::write::{Body, WriteOptions, write_bodies};

fn round_trip(z: f64, radius: f64, height: f64) -> Result<BrepSolid, Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(20_000_000);
    let mut cx = plain.cx(&doc);
    let block = scx_make::block(
        &Frame::WORLD,
        [12., 12., height].map(Length::from_mm),
        &mut cx,
    )
    .map_err(|_| Error::Defect)?;
    let at =
        Frame::from_axes(Point3::new(6., 6., z), Vec3::X, Vec3::Z).map_err(|_| Error::Invalid)?;
    let cutter =
        scx_make::sphere(&at, Length::from_mm(radius), &mut cx).map_err(|_| Error::Defect)?;
    let cut = scx_boolean::boolean(
        &block.body,
        &cutter.body,
        scx_boolean::BooleanOp::Subtract,
        &mut cx,
    )
    .map_err(|_| Error::Defect)?;
    let text = write_bodies(
        "Pocket",
        &[Body::new("Block", &cut.body)],
        &WriteOptions::default(),
        &mut cx,
    )
    .map_err(|_| Error::Defect)?
    .into_parts()
    .0
    .text;
    let exchange = scx_p21::parse(&text).map_err(|_| Error::Defect)?.exchange;
    let mut imported = scx_step::import(&exchange, &scx_step::ReadOptions::default(), &mut cx)
        .map_err(|_| Error::Defect)?;
    assert!(imported.unbuilt.is_empty() && imported.built.len() == 1);
    let part = imported.built.pop().ok_or(Error::Defect)?;
    assert!(part.findings.is_clean());
    BrepSolid::metered_only(part.body)
}

#[test]
fn a_decimal_pocket_retains_the_zero_endpoint_of_the_meridian() -> Result<(), Error> {
    // The stored pole is at 2.0. Computing the gap via the centre and
    // radius instead can give a slightly smaller lower endpoint.
    let solid = round_trip(2.2, 0.2, 2.25)?;
    let stop = Stop::new();
    for z in [2.025, 2.125] {
        let p = [6., 6., z];
        let mut work = Budget::unlimited();
        let hit = solid.closest_with(Point3::from(p), &mut work, &stop)?;
        assert!(hit.exact);
        assert_eq!(hit.point, Point3::new(6., 6., 2.));
        let mut spent = Budget::unlimited();
        let d = solid.query(p, &mut spent, &stop)?;
        assert!((d - (z - 2.)).abs() < 1e-14);
        assert_eq!(solid.query(p, &mut Budget::new(spent.used()), &stop)?, d);
        assert_eq!(
            solid.query(p, &mut Budget::new(spent.used() - 1), &stop),
            Err(Error::Limit)
        );
    }
    Ok(())
}

#[test]
fn imported_spherical_walls_resolve_the_retained_meridian() -> Result<(), Error> {
    let mut work = Budget::new(1_000_000);
    let stop = Stop::new();
    // At these positions the nearest spherical foot is present and no
    // planar wall can beat it. At the centre all radial directions tie.
    for (center, radius, heights) in [(4., 1.5, -2..=2), (7., 2.5, -3..=0)] {
        let solid = round_trip(center, radius, 8.)?;
        for z in heights {
            let z = f64::from(z);
            for (x, y) in [
                (0., 0.),
                (0.4, 0.5),
                (0.5, -0.25),
                (-0.75, 0.25),
                (1., 0.),
                (0., -1.),
            ] {
                let p = [6. + x, 6. + y, center + z];
                let want = radius - (x * x + y * y + z * z).sqrt();
                let got = solid.query(p, &mut work, &stop)?;
                assert!(
                    (got - want).abs() < 1e-10,
                    "{p:?}, got {got}, expected {want}"
                );
            }
        }
        let seam = [7., 6., center - 1.];
        let mut exact = Budget::unlimited();
        let d = solid.query(seam, &mut exact, &stop)?;
        assert_eq!(solid.query(seam, &mut Budget::new(exact.used()), &stop)?, d);
        assert_eq!(
            solid.query(seam, &mut Budget::new(exact.used() - 1), &stop),
            Err(Error::Limit)
        );
        let cancelled = Stop::new();
        cancelled.set();
        assert_eq!(
            solid.query(seam, &mut work, &cancelled),
            Err(Error::Cancelled)
        );
    }
    Ok(())
}

#[test]
fn an_enclosed_void_is_not_an_exterior_anchor() -> Result<(), Error> {
    use scx_hybrid::sweep::{BallSweep, Separation};
    let solid = round_trip(4., 1.5, 8.)?;
    let stop = Stop::new();
    let mut work = Budget::new(1_000_000);
    let mut path = |points: &[Point3]| {
        BallSweep::path_against_brep(points, Length::from_mm(0.25), &solid, &mut work, &stop)
    };
    let centre = Point3::new(6., 6., 4.);
    let inside_void = Point3::new(6., 6., 4.5);
    // Both centres are clear of material but inside the body's outer box.
    assert_eq!(path(&[centre, inside_void])?, Separation::NoExteriorAnchor);
    // The bore example is open. Here the same approach crosses a wall.
    let above = Point3::new(6., 6., 10.);
    assert!(matches!(
        path(&[above, inside_void, centre])?,
        Separation::Unresolved(_)
    ));
    assert_eq!(
        path(&[above, Point3::new(7., 6., 10.)])?,
        Separation::Separated
    );
    Ok(())
}

fn imported_ball(text: &str) -> Result<BrepSolid, Error> {
    let exchange = scx_p21::parse(text).map_err(|_| Error::Defect)?.exchange;
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(20_000_000);
    let mut cx = plain.cx(&doc);
    let mut import = scx_step::import(&exchange, &scx_step::ReadOptions::default(), &mut cx)
        .map_err(|_| Error::Defect)?;
    assert!(import.unbuilt.is_empty() && import.built.len() == 1);
    let part = import.built.pop().ok_or(Error::Defect)?;
    assert!(part.findings.is_clean());
    BrepSolid::metered_only(part.body)
}

// The spherical seam starts at asin(3/5) and ends at a stored zero
// latitude parameter. Its exact angular sum crosses the pole by less
// than one ulp. The same full circle, at z = 3, bounds the flat lid.
fn truncated_ball() -> Result<BrepSolid, Error> {
    let text = include_str!(
        "../../scx-difftest/tests/data/sc-calls/step/fa50e5e56ab5d9ec95f8a4aae90624d2e45828e27dff79d25edbd653930c1bea.step"
    );
    imported_ball(text)
}

#[test]
fn a_subdivided_spherical_trim_leaves_the_flat_as_the_nearest_face() -> Result<(), Error> {
    let solid = imported_ball(include_str!(
        "../../scx-step/tests/data/ball_two_flats_seam_runs_on_to_a_pole.step"
    ))?;
    // The retained unit ball lies between parallel cuts. The cap of radius
    // r is at height sqrt(1 - r*r) along n. The projected point lies inside
    // that disk, so its plane distance is attained.
    let p = [-1., 0., 1.];
    let h = 0.7435226802606485 + 0.5798944957419776;
    let r = 0.8279239644406157;
    assert!(2. - h * h < r * r);
    let want = h - (1_f64 - r * r).sqrt();
    let got = solid.query(p, &mut Budget::unlimited(), &Stop::new())?;
    assert!((got - want).abs() < 1e-12);
    Ok(())
}

#[test]
fn an_unpaired_seam_cannot_use_the_reflected_strip() -> Result<(), Error> {
    // The STEP import leaves the collapsed edge exactly on the pole.
    // The seam crossing alone does not establish a covered point domain.
    let solid = truncated_ball()?;
    let p = [-0.007962861886828449, -4.001179683242493, 3.006370289509462];
    assert_eq!(
        solid.query(p, &mut Budget::unlimited(), &Stop::new()),
        Err(Error::Unknown)
    );
    Ok(())
}

// Give the imported seam a collapsed edge on the same side of the
// pole as the overrun. Recheck the edited body before sampling it.
fn paired_pole() -> Result<BrepSolid, Error> {
    use scx_brep::{EdgeShape, UseGeom};
    use scx_curve::{Curve2, Line2};
    let body = truncated_ball()?.body().clone();
    let doc = Document::with_resolution(body.resolution());
    let (face, edge) = body
        .faces()
        .find_map(|f| {
            f.uses()
                .find(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
                .map(|u| (f.id(), u.edge().id()))
        })
        .ok_or(Error::Defect)?;
    let mut draft = body.into_draft();
    draft
        .edit_face(face, |record| {
            let u = record
                .loops
                .iter_mut()
                .flat_map(|l| &mut l.uses)
                .find(|u| u.edge == edge)
                .ok_or(Error::Defect)?;
            let UseGeom::Pcurve {
                curve: Curve2::Line(line),
                ..
            } = &mut u.geom
            else {
                return Err(Error::Defect);
            };
            let mut origin = line.origin();
            assert_eq!(origin.y, 0.);
            origin.y = -f64::EPSILON;
            *line = Line2::new(origin, line.direction()).map_err(|_| Error::Defect)?;
            Ok(())
        })
        .ok_or(Error::Defect)??;
    let body = draft.finish(&doc).map_err(|_| Error::Defect)?.0;
    let mut plain = PlainCx::with_budget(20_000_000);
    scx_check::contract(&body, &mut plain.cx(&doc), scx_check::Contacts::Manifold)
        .map_err(|_| Error::Defect)?;
    BrepSolid::metered_only(body)
}

#[test]
fn a_decisive_whole_sphere_gap_keeps_its_original_work_limit() -> Result<(), Error> {
    let solid = paired_pole()?;
    let p = [
        -3.9946914254087815,
        -0.008257782697450474,
        3.0021234298364874,
    ];
    // A direct projection on the lid already wins at this point. The
    // pole check must not add another walk over the rim.
    let d = solid.query(p, &mut Budget::new(11), &Stop::new())?;
    let [_, _, z] = p;
    assert_eq!(d, z - 3.);
    Ok(())
}

#[test]
fn the_reflected_pole_strip_cannot_beat_a_distant_lid_rim() -> Result<(), Error> {
    let solid = paired_pole()?;
    // Outside the lid disk and above it. The radial foot lies on the
    // removed cap, so the closest point belongs to the radius-four rim.
    let p = [-0.007962861886828449, -4.001179683242493, 3.006370289509462];
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let d = solid.query(p, &mut work, &stop)?;
    let [x, y, z] = p;
    let want = scx_num::fmath::hypot(scx_num::fmath::hypot(x, y) - 4., z - 3.);
    assert!((d - want).abs() < 1e-12);
    let query = |limit| solid.query(p, &mut Budget::new(limit), &stop);
    assert_eq!(query(work.used()), Ok(d));
    assert_eq!(query(work.used() - 1), Err(Error::Limit));
    stop.set();
    assert_eq!(query(0), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn a_proved_meridian_keeps_cell_refinement_after_step_import() -> Result<(), Error> {
    use scx_field::Aabb;

    // The distant pocket's meridian ends on a pole. Its exact endpoint
    // proof permits refinement near three equally close planar faces.
    let solid = round_trip(7., 2.5, 8.)?;
    let cell = Aabb {
        min: [0.875; 3],
        max: [1.125; 3],
    };
    let range = solid
        .cell_report(cell, &mut Budget::unlimited(), &Stop::new())?
        .range;
    assert!(
        range.lo <= -1.125 && range.hi >= -0.875 && range.hi < -0.87,
        "{range:?}"
    );
    Ok(())
}

#[test]
fn a_proved_pole_allows_distant_exclusion_and_interior_refinement() -> Result<(), Error> {
    use scx_hybrid::sweep::{
        BallSweep, Separation,
        motion::{BallPath, Motion, Outcome, Pose, Rates, ToolBall},
    };
    use scx_num::extent1d::Extent1d;

    struct Still(Frame);
    impl Motion for Still {
        fn pose(&self, _: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
            Ok(Pose {
                frame: self.0,
                origin_error: Length::ZERO,
                basis_error: 0.,
            })
        }
        fn rates(&self, _: Extent1d, _: &mut Budget, _: &Stop) -> Result<Rates, Error> {
            Err(Error::Defect)
        }
    }

    let body = round_trip(7., 2.5, 8.)?;
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    // The meridian terminates exactly on a pole. The kernel proves
    // its latitude stays in range, so a distant capsule clears it.
    let far = Point3::new(6., 6., 20.);
    let radius = Length::from_mm(1.125);
    assert_eq!(
        BallSweep::new(far, far, radius)?.against_brep(&body, &mut work, &stop)?,
        Separation::Separated
    );
    let p = Point3::new(1., 1., 1.);
    let frame = Frame::from_axes(p, Vec3::X, Vec3::Z).map_err(|_| Error::Defect)?;
    // In the block corner the enclosing ball meets the walls. The
    // same meridian proof permits point refinement for overlap.
    assert!(body.distance_bounds_at(p, &mut work, &stop)?.hi < 0.);
    let tool = [ToolBall::new(Vec3::ZERO, radius)?];
    let pose = Extent1d::point(0.).ok_or(Error::Invalid)?;
    let still = Still(frame);
    let path = BallPath::new(&tool, &still, pose, 1)?;
    let mut motion_work = Budget::unlimited();
    let report = path.against_brep(&body, &mut motion_work, &stop)?;
    assert!(
        matches!(
            report.outcome,
            Outcome::Overlap {
                ball: 0,
                at: 0.,
                witness: Some(_)
            }
        ),
        "{report:?}"
    );
    let run = |n| path.against_brep(&body, &mut Budget::new(n), &stop);
    assert_eq!(run(motion_work.used()), Ok(report));
    assert_eq!(run(motion_work.used() - 1), Err(Error::Limit));
    stop.set();
    assert_eq!(run(motion_work.used()), Err(Error::Cancelled));
    Ok(())
}
