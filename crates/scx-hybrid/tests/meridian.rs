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

#[test]
fn overlap_does_not_depend_on_a_later_unverified_face_box() -> Result<(), Error> {
    use scx_hybrid::sweep::{
        BallSweep, Separation,
        motion::{BallPath, Motion, Outcome, Pose, Rates, Reason, ToolBall},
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
    let sphere = body
        .body()
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
        .ok_or(Error::Defect)?;
    // The imported meridian enclosure runs past a pole. The face
    // box covers only part of the sphere and cannot exclude even a
    // distant capsule under the sweep's trim checks.
    let far = Point3::new(6., 6., 20.);
    let radius = Length::from_mm(1.125);
    assert_eq!(
        BallSweep::new(far, far, radius)?.against_brep(&body, &mut work, &stop)?,
        Separation::Unresolved(sphere.id())
    );
    let p = Point3::new(1., 1., 1.);
    let frame = Frame::from_axes(p, Vec3::X, Vec3::Z).map_err(|_| Error::Defect)?;
    // The point report rejects the same unverified trim. Motion
    // preserves its own first failed exclusion on this snapshot.
    assert_eq!(
        body.distance_bounds_at(p, &mut Budget::new(1), &stop),
        Err(Error::Unsupported)
    );
    let tool = [ToolBall::new(Vec3::ZERO, radius)?];
    let pose = Extent1d::point(0.).ok_or(Error::Invalid)?;
    let still = Still(frame);
    let path = BallPath::new(&tool, &still, pose, 1)?;
    let mut motion_work = Budget::unlimited();
    let report = path.against_brep(&body, &mut motion_work, &stop)?;
    // The first failed exclusion is a different, earlier face. Refining
    // only that face would still ask distance_bounds_at about every box.
    let Outcome::Unresolved {
        reason: Reason::Boundary(face),
        ..
    } = report.outcome
    else {
        return Err(Error::Defect);
    };
    assert_ne!(face, sphere.id());
    let run = |n| path.against_brep(&body, &mut Budget::new(n), &stop);
    assert_eq!(run(motion_work.used()), Ok(report));
    assert_eq!(run(motion_work.used() - 1), Err(Error::Limit));
    stop.set();
    assert_eq!(run(motion_work.used()), Err(Error::Cancelled));
    Ok(())
}
