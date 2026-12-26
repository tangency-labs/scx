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
fn a_spherical_pocket_with_an_unproved_pole_cannot_certify_a_cell() -> Result<(), Error> {
    use scx_field::Aabb;

    // This STEP pocket is valid, but its meridian enclosure crosses
    // a pole. Even a cell next to a different face needs a proof for
    // every box before it can exclude rivals or infer the sign.
    let solid = round_trip(7., 2.5, 8.)?;
    let cell = Aabb {
        min: [0.9; 3],
        max: [1.1; 3],
    };
    let stop = Stop::new();
    let mut work = Budget::new(1);
    assert_eq!(
        solid.cell_report(cell, &mut work, &stop),
        Err(Error::Unsupported)
    );
    assert_eq!(work.used(), 1);
    assert_eq!(solid.cell_report(cell, &mut work, &stop), Err(Error::Limit));
    let invalid = Aabb {
        min: cell.max,
        max: cell.min,
    };
    let mut work = Budget::new(1);
    assert_eq!(
        solid.cell_report(invalid, &mut work, &stop),
        Err(Error::Invalid)
    );
    stop.set();
    assert_eq!(
        solid.cell_report(cell, &mut work, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(work.used(), 0);
    Ok(())
}
