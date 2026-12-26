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

fn round_trip(z: f64, radius: f64) -> Result<BrepSolid, Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(20_000_000);
    let mut cx = plain.cx(&doc);
    let block = scx_make::block(&Frame::WORLD, [12., 12., 8.].map(Length::from_mm), &mut cx)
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
fn imported_spherical_walls_resolve_the_retained_meridian() -> Result<(), Error> {
    let mut work = Budget::new(1_000_000);
    let stop = Stop::new();
    // At these positions the nearest spherical foot is present and no
    // planar wall can beat it. At the centre all radial directions tie.
    for (center, radius, heights) in [(4., 1.5, -2..=2), (7., 2.5, -3..=0)] {
        let solid = round_trip(center, radius)?;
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
fn a_decisive_whole_sphere_gap_keeps_its_original_work_limit() -> Result<(), Error> {
    let solid = truncated_ball()?;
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
    let solid = truncated_ball()?;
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
