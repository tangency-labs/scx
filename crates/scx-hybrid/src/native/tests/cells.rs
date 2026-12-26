// Written for solidcorex. Apache-2.0.
use super::{indexed::drilled_plate, *};

fn cube(center: Vec3, half: f64) -> Aabb {
    Aabb {
        min: center.map(|p| p - half),
        max: center.map(|p| p + half),
    }
}

fn report(src: &BrepSolid, cell: Aabb) -> Result<CellReport, Error> {
    let stop = Stop::new();
    let old = src.distance_range_with(cell, &mut Budget::new(1), &stop)?;
    let answer = src.cell_report(cell, &mut Budget::unlimited(), &stop)?;
    let range = answer.range;
    assert!(old.lo <= range.lo && range.lo <= range.hi && range.hi <= old.hi);
    Ok(answer)
}

#[test]
fn a_projected_cap_can_certify_both_sides_and_a_crossing() -> Result<(), Error> {
    let src = drilled_plate()?;
    let zone = src.body().resolution().zone().mm();
    let check = |answer: CellReport, d: f64| -> Result<(), Error> {
        let pad = answer.padding.ok_or(Error::Defect)?.mm();
        assert!(zone <= pad && pad <= zone.next_up());
        let range = answer.range;
        assert!(d - 0.125 - 2. * zone <= range.lo && range.lo <= d - 0.125);
        assert!(d + 0.125 <= range.hi && range.hi <= d + 0.125 + 2. * zone);
        Ok(())
    };
    for z in [6.5, 7., 7.5] {
        let cell = cube([8., 8., z], 0.125);
        check(report(&src, cell)?, z - 7.)?;
    }
    check(report(&src, cube([0.25, 8., 3.], 0.125))?, -0.25)?;
    // The resolution pad cannot certify a zero-width point, or assign
    // a side to a probe within the coincidence band.
    let point = report(&src, cube([8., 8., 7. + zone / 2.], 0.))?;
    assert!(point.range.hi - point.range.lo >= 2. * zone);
    assert!(point.range.lo < 0. && point.range.hi > zone / 2.);
    Ok(())
}

#[test]
fn a_removed_cap_cannot_supply_a_signed_distance() -> Result<(), Error> {
    let src = drilled_plate()?;
    // In the hole, above the centre line and beside the seam. The
    // nearest point on the infinite cap was removed by the cut.
    for (p, d) in [
        ([4., 4., 6.875], 1.),
        ([4., 4., 7.125], hypot(1., 0.125)),
        ([4.5, 4., 7.], 0.5),
        ([5., 4., 7.], 0.),
        ([4., 4., 3.], 1.),
    ] {
        let answer = report(&src, cube(p, 0.0625))?;
        assert!(
            answer.range.lo <= d && d <= answer.range.hi,
            "{p:?} {answer:?}"
        );
    }
    // At the mouth of the bore, the removed cap's box still competes
    // with the wall. Keep the sign open across that ambiguity.
    let mouth = report(&src, cube([4., 4., 6.875], 0.0625))?;
    assert!(mouth.range.lo <= 0. && mouth.range.hi >= 1.);
    let rim = report(&src, cube([5., 4., 7.], 0.125))?;
    assert!(rim.range.lo < 0. && rim.range.hi > 0.);
    let axis = report(&src, cube([4., 4., 3.], 0.0625))?;
    assert!(axis.range.lo > 0.9 && axis.range.hi >= 1., "{axis:?}");
    Ok(())
}

#[test]
fn radial_projection_keeps_the_bore_orientation_in_each_quarter() -> Result<(), Error> {
    let src = drilled_plate()?;
    for x in [-0.5, 0.5] {
        for y in [-0.5, 0.5] {
            for scale in [1., 1.5] {
                let p = [4. + scale * x, 4. + scale * y, 3.5];
                let cell = cube(p, 0.03125);
                let answer = report(&src, cell)?;
                assert!(answer.range.hi - answer.range.lo < 0.1, "{p:?} {answer:?}");
                for [a, b, _] in [cell.min, cell.max, p] {
                    let d = 1. - hypot(a - 4., b - 4.);
                    assert!(answer.range.lo <= d && d <= answer.range.hi);
                }
            }
        }
    }
    Ok(())
}

fn blocks(starts: &[Vec3]) -> Result<BrepSolid, Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let mut body = None;
    for &start in starts {
        let frame =
            Frame::from_axes(Point3::from(start), Axis::X, Axis::Z).map_err(|_| Error::Invalid)?;
        let next = scx_make::block(&frame, [Length::from_mm(2.); 3], &mut cx)
            .map_err(|_| Error::Invalid)?
            .body;
        body = Some(match body {
            None => next,
            Some(b) => {
                scx_boolean::boolean(&b, &next, scx_boolean::BooleanOp::Union, &mut cx)
                    .map_err(|_| Error::Defect)?
                    .body
            }
        });
    }
    BrepSolid::metered_only(body.ok_or(Error::Defect)?)
}

#[test]
fn a_clear_ray_proves_air_between_separated_components() -> Result<(), Error> {
    let src = blocks(&[[0., 0., 0.], [8., 0., 0.]])?;
    let cell = cube([5., 1., 1.], 0.25);
    let old = src.distance_range_with(cell, &mut Budget::new(1), &Stop::new())?;
    assert!(old.lo < 0.);
    let answer = report(&src, cell)?;
    assert!(answer.range.lo > 2.74 && answer.range.lo <= 2.75);
    assert!(answer.range.hi >= 3.);
    Ok(())
}

#[test]
fn cell_work_is_local_and_never_leaks_a_partial_report() -> Result<(), Error> {
    let src = drilled_plate()?;
    let stop = Stop::new();
    let cell = cube([8., 8., 7.], 0.125);
    // First a retained cap, then the same cap with a second rim
    // search because the projected footprint is in a hole.
    for sample in [cell, cube([4., 4., 7.5], 0.125)] {
        let mut total = Budget::unlimited();
        let answer = src.cell_report(sample, &mut total, &stop)?;
        assert!(total.used() > 1);
        assert_eq!(
            src.cell_report(sample, &mut Budget::new(total.used()), &stop)?,
            answer
        );
        for limit in 0..total.used() {
            assert_eq!(
                src.cell_report(sample, &mut Budget::new(limit), &stop),
                Err(Error::Limit)
            );
        }
    }
    let mut budget = Budget::unlimited();
    assert_eq!(
        src.cell_report(cube([0.; 3], -1.), &mut budget, &stop),
        Err(Error::Invalid)
    );
    assert_eq!(
        src.cell_report(cube([f64::MAX; 3], 0.), &mut budget, &stop),
        Err(Error::Unknown)
    );
    stop.set();
    let used = budget.used();
    assert_eq!(
        src.cell_report(cell, &mut budget, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(budget.used(), used);
    Ok(())
}

// Extrusion of the planar rectangle with 64 disjoint interior disks
// removed. Independent of the B-rep, its trim charts and point queries.
fn plate_distance([x, y, z]: Vec3) -> f64 {
    let extrude = |a: f64, b: f64| a.max(b).min(0.) + hypot(a.max(0.), b.max(0.));
    let rectangle = extrude((x - 32.).abs() - 32., (y - 32.).abs() - 32.);
    let nearest = |a: f64| (a - (4. + 8. * ((a - 4.) / 8.).round().clamp(0., 7.))).abs();
    let holes = 1. - hypot(nearest(x), nearest(y));
    extrude(rectangle.max(holes), (z - 3.5).abs() - 3.5)
}

#[test]
fn whole_cell_ranges_hold_on_a_drilled_plate() -> Result<(), Error> {
    let src = drilled_plate()?;
    let mut tight = 0;
    let mut count = 0;
    for x in [
        -1., 0., 1., 3.25, 3.75, 4., 4.125, 4.75, 5., 6., 8., 32., 65.,
    ] {
        for y in [-1., 1., 3.5, 4., 4.375, 5., 20.25, 24., 64.] {
            for z in [-0.25, 0., 0.75, 3.5, 6., 7., 7.125, 9.] {
                let cell = cube([x, y, z], 0.0625);
                let answer = report(&src, cell)?;
                let range = answer.range;
                count += 1;
                if range.hi - range.lo <= 0.125 * 3_f64.sqrt() {
                    tight += 1;
                }
                let samples = |v: f64| [v - 0.0625, v, v + 0.0625];
                for a in samples(x) {
                    for b in samples(y) {
                        for c in samples(z) {
                            let d = plate_distance([a, b, c]);
                            assert!(
                                range.lo <= d && d <= range.hi,
                                "{range:?} {cell:?} at ({a}, {b}, {c}) d={d}"
                            );
                        }
                    }
                }
            }
        }
    }
    eprintln!("plate cells {tight} of {count} no wider than their diagonal");
    assert!(tight > 0);
    Ok(())
}

#[test]
fn oblique_normal_is_derived_from_the_plane() -> Result<(), Error> {
    let f = Frame::from_axes(Point3::ORIGIN, Axis::X, Axis::new(0., 0.6, 0.8))
        .map_err(|_| Error::Invalid)?;
    let made = scx_make::block(
        &f,
        [Length::from_mm(10.); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let src = BrepSolid::metered_only(made.body)?;
    assert!(src.primitive.is_none());
    for height in [9., 10., 11.] {
        // At local (5,5,height), only the upper plane can be nearest.
        let cell = cube([5., 4. + 0.6 * height, -3. + 0.8 * height], 0.0625);
        let answer = report(&src, cell)?;
        assert!(answer.range.hi - answer.range.lo < 0.18, "{answer:?}");
        for [_, y, z] in [cell.min, cell.max] {
            let d = 0.6 * y + 0.8 * z - 10.;
            assert!(
                answer.range.lo <= d && d <= answer.range.hi,
                "{answer:?} {d}"
            );
        }
    }
    Ok(())
}

#[test]
fn a_trimmed_wall_cannot_claim_the_missing_semicircle() -> Result<(), Error> {
    let src = seat::half_disk()?;
    for p in [
        [0., -5., 6.],
        [4.99, -0.1, 6.],
        [-4., -0.125, 6.],
        [0., 0., 6.],
    ] {
        let answer = report(&src, cube(p, 0.03125))?;
        let d = -p[1];
        assert!(
            answer.range.lo <= d && d <= answer.range.hi,
            "{p:?} {answer:?}"
        );
    }
    let wall = report(&src, cube([0., 4.5, 6.], 0.03125))?;
    assert!(wall.range.lo <= -0.5 && wall.range.hi >= -0.5 && wall.range.hi - wall.range.lo < 0.07);
    Ok(())
}

#[test]
fn a_plane_normal_to_the_diagonal_keeps_its_padding_at_every_scale() -> Result<(), Error> {
    let a = 1. / 2_f64.sqrt();
    let b = 1. / 6_f64.sqrt();
    let c = 1. / 3_f64.sqrt();
    let f = Frame::from_axes(Point3::ORIGIN, Axis::new(a, -a, 0.), Axis::new(c, c, c))
        .map_err(|_| Error::Invalid)?;
    let made = scx_make::block(
        &f,
        [10., 15., 15.].map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let src = BrepSolid::metered_only(made.body)?;
    // Local (5,10,15) lies on the upper face away from every rival box.
    // Its normal (1,1,1)/sqrt(3) spans the whole diagonal of any cube.
    let p = [
        5. * a + 10. * b + 15. * c,
        -5. * a + 10. * b + 15. * c,
        -20. * b + 15. * c,
    ];
    let zone = src.body().resolution().zone().mm();
    for h in [0.125, 0.001, zone / 8., 0.] {
        let answer = report(&src, cube(p, h))?;
        let pad = answer.padding.ok_or(Error::Defect)?.mm();
        assert!(zone <= pad && pad <= zone.next_up());
        let diagonal = 2. * h * 3_f64.sqrt();
        let width = answer.range.hi - answer.range.lo;
        assert!(width > diagonal);
        assert!(
            (width - diagonal - 2. * pad).abs() < 1e-11,
            "{answer:?} h={h}"
        );
    }
    Ok(())
}

#[test]
fn a_cell_between_opposite_caps_has_one_region() -> Result<(), Error> {
    let src = drilled_plate()?;
    // Neither cap wins, no face box meets this cell, and all six axial
    // rays are blocked. The region containing the centre is solid.
    let cell = cube([8., 8., 3.5], 0.125);
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let answer = src.cell_report(cell, &mut work, &stop)?;
    assert!(
        answer.range.lo <= -3.5 && answer.range.hi >= -3.375 && answer.range.hi < -3.37,
        "{answer:?}"
    );
    assert_eq!(
        src.cell_report(cell, &mut Budget::new(work.used() - 1), &stop),
        Err(Error::Limit)
    );
    Ok(())
}

#[test]
fn tied_boxes_on_a_semicylinder_try_the_flat_seat_in_either_order() -> Result<(), Error> {
    let mut src = seat::half_disk()?;
    // Both the wall box and the seat box meet the axis. The seat
    // admits all feet here, while the circular support is 5 mm away.
    let cell = cube([0., 0., 6.], 0.0625);
    let first = report(&src, cell)?;
    src.faces.reverse();
    src.boxes.as_mut().ok_or(Error::Defect)?.reverse();
    let reversed = report(&src, cell)?;
    assert_eq!(first, reversed);
    assert!(first.range.lo <= -0.0625 && first.range.hi >= 0.0625);
    assert!(first.range.hi - first.range.lo < 0.126, "{first:?}");
    Ok(())
}

#[test]
fn distinguish_primitive_margin_from_a_box_only_result() -> Result<(), Error> {
    let primitive = motor(&Frame::WORLD, 2.)?;
    let cell = cube([1., 1., 1.], 0.125);
    assert_eq!(
        report(&primitive, cell)?.padding,
        Some(primitive.body().resolution().zone())
    );
    let mut general = drilled_plate()?;
    general.boxes = None;
    let fallback = general.cell_report(cell, &mut Budget::new(1), &Stop::new())?;
    assert_eq!(fallback.padding, None);
    assert_eq!(
        fallback.range,
        general.distance_range_with(cell, &mut Budget::new(1), &Stop::new())?
    );
    Ok(())
}

#[test]
fn one_region_can_also_prove_air_when_every_axis_is_blocked() -> Result<(), Error> {
    let src = blocks(&[
        [0., 4., 4.],
        [8., 4., 4.],
        [4., 0., 4.],
        [4., 8., 4.],
        [4., 4., 0.],
        [4., 4., 8.],
    ])?;
    // Every axial ray hits a different block, and six facing boxes
    // have equal gap. Only the classifier resolves the sign.
    let answer = report(&src, cube([5.; 3], 0.25))?;
    assert!(
        answer.range.lo > 2.74 && answer.range.lo <= 2.75 && answer.range.hi >= 3.,
        "{answer:?}"
    );
    Ok(())
}

#[test]
fn a_cap_reports_its_recorded_rim_in_the_margin() -> Result<(), Error> {
    use scx_num::{
        cert::{Basis, Recorded},
        units::Accuracy,
    };
    use std::sync::Arc;
    let original = drilled_plate()?;
    let edge = original
        .body()
        .edges()
        .find(|e| e.start().point().z == 7. && e.end().point().z == 7.)
        .ok_or(Error::Defect)?;
    let mut draft = original.body().edit();
    let rim = 0.001;
    draft.edge_mut(edge.id()).ok_or(Error::Defect)?.accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(rim)).ok_or(Error::Invalid)?,
        basis: Basis::Measured,
    }));
    let (body, _) = draft
        .finish(&Document::default())
        .map_err(|_| Error::Defect)?;
    let src = BrepSolid::metered_only(body)?;
    let answer = report(&src, cube([8., 8., 7.], 0.125))?;
    let expected = src.body().resolution().zone().mm() + rim;
    let pad = answer.padding.ok_or(Error::Defect)?.mm();
    assert!(expected <= pad && pad <= expected.next_up(), "{answer:?}");
    assert!(answer.range.lo <= -0.125 - expected && answer.range.hi >= 0.125 + expected);
    Ok(())
}

#[test]
fn a_clipped_procedural_cap_is_refused_before_cell_queries() -> Result<(), String> {
    let full =
        BrepSolid::metered_only(indexed::procedural_cap(10.)?).map_err(|e| format!("{e:?}"))?;
    let centre = [0., 4.9995, 7.9997];
    for half in [0., 0.00005] {
        // The cap is closer than the wall throughout this cube. Shrinking
        // its stated domain hides every foot, with no change to the rim.
        let cell = cube(centre, half);
        let range = report(&full, cell).map_err(|e| format!("{e:?}"))?.range;
        assert!(range.lo <= cell.min[2] - 8. && range.hi >= cell.max[2] - 8.);
    }
    assert!(matches!(
        BrepSolid::metered_only(indexed::procedural_cap(4.999)?),
        Err(Error::Unsupported)
    ));
    Ok(())
}

#[test]
fn an_unproved_meridian_keeps_only_the_whole_sphere_enclosure() -> Result<(), Error> {
    let solid = clipped_sphere(true)?;
    let stop = Stop::new();
    // The meridian starts one representable step beyond a pole. The
    // broad box covers the whole sphere, including its missing top.
    assert!(solid.spatial_bounds().max[2] >= 9.);
    for (z, distance) in [(4., -1.), (6., 1.), (9., 2.)] {
        let cell = cube([4., 4., z], 0.125);
        let mut budget = Budget::new(1);
        let answer = solid.cell_report(cell, &mut budget, &stop)?;
        assert_eq!(budget.used(), 1);
        assert_eq!(answer.padding, None);
        assert_eq!(
            answer.range,
            solid.distance_range_with(cell, &mut Budget::new(1), &stop)?
        );
        assert!(answer.range.lo <= distance && distance <= answer.range.hi);
        assert_eq!(
            solid.cell_report(cell, &mut budget, &stop),
            Err(Error::Limit)
        );
    }
    stop.set();
    assert_eq!(
        solid.cell_report(cube([4.; 3], 0.), &mut Budget::new(1), &stop),
        Err(Error::Cancelled)
    );
    Ok(())
}

#[test]
fn cell_gap_includes_a_corner_outside_the_faces_own_boxes() -> Result<(), Error> {
    for (x, second, record) in [(28e-6, 26e-6, None), (0.0075, 0.00503, Some(0.005))] {
        let solid = pruned::loose_corner(x, second, record)?;
        // The narrow cell misses the wall and the edge boxes. Its centre
        // is the stored vertex, so even a tiny positive gap would be false.
        let cell = cube([x, 2., 2.], 1e-6);
        let range = report(&solid, cell)?.range;
        assert!(range.lo <= 0. && range.hi >= 0., "{range:?}");
    }
    Ok(())
}
