// Written for solidcorex. Apache-2.0.
use super::*;
use crate::{Cylinder, Registry};
use scx_brep::op::PlainCx;
use scx_field::Provider;
use scx_num::{frame::Frame, units::Length, vector3d::Vec3 as Axis};

fn motor_body(frame: &Frame, radius: f64) -> Result<Brep, Error> {
    let made = scx_make::cylinder(
        frame,
        Length::from_mm(radius),
        Length::from_mm(7.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    Ok(made.body)
}

fn motor(frame: &Frame, radius: f64) -> Result<BrepSolid, Error> {
    BrepSolid::new(motor_body(frame, radius)?, 100_000)
}

#[test]
fn native_cylinder_signed_samples_and_clearance() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let oracle = Cylinder::new([0., 0., 3.5], 3., 3.5)?;
    for p in [
        [0., 2., 3.],
        [0., 3., 3.],
        [0., 4., 3.],
        [0., 2., 8.],
        [0., 20., 10.],
        [0., 2., -1.],
        [0., -4., -1.],
    ] {
        assert!(
            (src.signed_distance(p)? - oracle.signed_distance(p)?).abs() < 1e-12,
            "{p:?}"
        );
    }
    // On this cap the kernel's global query alone reports only an upper
    // estimate. The wall's axial extent excludes any nearer interior minimum.
    let hit = src.closest(Point3::new(0., 2., 8.))?;
    assert!(hit.exact);
    assert_eq!(hit.point, Point3::new(0., 2., 7.));
    let mut registry = Registry::new();
    registry.insert(1, 1, src, 0.25)?;
    assert!(registry.resolve(1, 1)?.sample([0., 3.25, 3.])?.abs() < 1e-12);
    assert_eq!(
        registry.inside_keepout(1, 1, [0., 3.25, 3.]),
        Err(Error::Unknown)
    );
    assert_eq!(registry.inside_keepout(1, 1, [0., 20., 3.]), Ok(false));
    Ok(())
}

#[test]
fn rotated_motor_and_revised_geometry() -> Result<(), Error> {
    let frame = Frame::from_axes(
        Point3::new(10., 20., 30.),
        Axis::new(0., 1., 0.),
        Axis::new(1., 0., 0.),
    )
    .map_err(|_| Error::Invalid)?;
    let mut registry = Registry::new();
    let probe = [13., 20., 34.];
    registry.insert(10, 1, motor(&frame, 3.)?, 0.25)?;
    assert!((registry.resolve(10, 1)?.sample(probe)? - 0.75).abs() < 1e-12);
    registry.insert(10, 2, motor(&frame, 4.)?, 0.25)?;
    assert!(matches!(registry.resolve(10, 1), Err(Error::Missing)));
    assert!((registry.resolve(10, 2)?.sample(probe)? + 0.25).abs() < 1e-12);
    Ok(())
}

#[test]
fn cell_bounds_enclose_interior_and_exterior() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let oracle = Cylinder::new([0., 0., 3.5], 3., 3.5)?;
    let [x, y, z] = src.spatial_bounds().max;
    let corner = [x + 3., y + 4., z];
    let diagonal = src.distance_range(Aabb {
        min: corner,
        max: corner,
    })?;
    assert!(diagonal.lo > 4.99 && diagonal.lo <= oracle.signed_distance(corner)?);
    for x in -6..=6 {
        for z in -3..=9 {
            let (x, z) = (f64::from(x), f64::from(z));
            let cell = Aabb {
                min: [x, -2., z],
                max: [x + 1., 2., z + 1.],
            };
            let range = src.distance_range(cell)?;
            for p in [cell.min, cell.max, [x + 0.5, 0., z + 0.5]] {
                let d = oracle.signed_distance(p)?;
                assert!(range.lo <= d && d <= range.hi, "{range:?} at {p:?}");
            }
        }
    }
    assert_eq!(
        src.distance_range(Aabb {
            min: [1.; 3],
            max: [0.; 3]
        }),
        Err(Error::Invalid)
    );
    assert_eq!(
        src.distance_range(Aabb {
            min: [f64::MAX; 3],
            max: [f64::MAX; 3]
        }),
        Err(Error::Unknown)
    );
    Ok(())
}

#[test]
fn a_conical_wall_cannot_hide_a_closer_cap() -> Result<(), Error> {
    let made = scx_make::cone(
        &Frame::WORLD,
        [Length::from_mm(3.), Length::from_mm(2.)],
        Length::from_mm(7.),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let src = BrepSolid::new(made.body, 100_000)?;
    let p = [0., 1., 8.];
    // The first pass alone still has an upper estimate. All of the
    // solid lies below z=7 and (0,1,7) belongs to the top disk.
    let first = closest_to_point(
        &src.body,
        &src.faces,
        &[],
        Point3::from(p),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(query_error)?
    .ok_or(Error::Unknown)?;
    assert!(!first.exact);
    let hit = src.closest(Point3::from(p))?;
    assert!(hit.exact);
    assert!((hit.distance.mm() - 1.).abs() < 1e-12);
    assert!((src.signed_distance(p)? - 1.).abs() < 1e-12);
    Ok(())
}

#[test]
fn refuse_uncertain_or_cancelled_samples() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let p = [0., 2., 3.];
    assert_eq!(
        src.query(p, &mut Budget::new(0), &Stop::new()),
        Err(Error::Limit)
    );
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        src.closest_with(Point3::from(p), &mut Budget::unlimited(), &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(src.signed_distance([f64::NAN; 3]), Err(Error::Invalid));
    let offset = src.body().resolution().zone().mm() * 0.25;
    assert_eq!(
        src.signed_distance([0., 3. + offset, 3.]),
        Err(Error::Unknown)
    );
    Ok(())
}

#[test]
fn missing_face_makes_a_sheet_not_a_solid() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let face = src.body().faces().next().ok_or(Error::Invalid)?;
    let sheet = src
        .body()
        .without_faces(&[face.id()], &Document::default())
        .map_err(|_| Error::Invalid)?;
    assert!(matches!(
        BrepSolid::new(sheet, 100_000),
        Err(Error::Unsupported)
    ));
    assert_eq!(src.body().faces().len(), 3);
    Ok(())
}

#[test]
fn primitive_queries_respect_the_vertex_box_band() -> Result<(), Error> {
    let block = scx_make::block(
        &Frame::WORLD,
        [Length::from_mm(4.); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let block = BrepSolid::new(block.body, 100_000)?;
    let cap = motor(&Frame::WORLD, 3.)?;
    let zone = block.body().resolution().zone().mm();
    let d = 0.8 * zone;
    let stop = Stop::new();
    // Away from a vertex, a gap just over one zone still clears the wall.
    let p = [0., 3. + 1.2 * zone, 3.];
    assert!(cap.query(p, &mut Budget::new(1), &stop)? > 0.);
    assert!(cap.distance_range(Aabb { min: p, max: p })?.lo > 0.);
    for (src, p) in [(block, [-d, 4. + d, 4. + d]), (cap, [3. + d, -d, -d])] {
        // The Euclidean gap clears the zone but the kernel still finds a vertex.
        assert!(src.primitive.as_ref().ok_or(Error::Defect)?.sample(p)? > zone);
        assert!(matches!(
            classify_point(src.body(), p.into(), &mut Budget::unlimited(), &stop),
            Ok(PointClass::On(Entity::Vertex(_)))
        ));
        assert_eq!(src.signed_distance(p), Err(Error::Unknown));
        assert_eq!(src.normal(p), Err(Error::Unknown));
        let range = src.distance_range(Aabb {
            min: p,
            max: [p[0] + 0.05 * zone, p[1], p[2]],
        })?;
        assert!(range.lo <= 0. && range.hi >= 0.);
        let mut refs = Registry::new();
        refs.insert(1, 1, src, 0.)?;
        assert_eq!(refs.inside_keepout(1, 1, p), Err(Error::Unknown));
    }
    Ok(())
}

#[test]
fn sparse_vertex_ids_keep_all_eight_corner_bands() -> Result<(), Error> {
    use scx_brep::EntityKind;

    let doc = Document::default();
    let block = scx_make::block(
        &Frame::WORLD,
        [Length::from_mm(4.); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|_| Error::Invalid)?
    .body;
    // Move one corner past a long run of vacant slots without changing its position.
    let old = block.vertices().next().ok_or(Error::Defect)?.id();
    let mut draft = block.edit();
    let corner = draft.remove_vertex(old).ok_or(Error::Defect)?;
    draft
        .skip(EntityKind::Vertex, 4096)
        .map_err(|_| Error::Limit)?;
    let new = draft.add_vertex(corner).map_err(|_| Error::Limit)?;
    for edge in block.edges() {
        for end in &mut draft.edge_mut(edge.id()).ok_or(Error::Defect)?.ends {
            if *end == old {
                *end = new;
            }
        }
    }
    let (body, _) = draft.finish(&doc).map_err(|_| Error::Defect)?;
    let src = BrepSolid::metered_only(body)?;
    assert!(src.primitive.is_some());
    assert!(new.raw() >= 4096 && src.body().vertex(new).is_some());
    assert_eq!(src.body().vertices().len(), 8);
    let stop = Stop::new();
    let d = 0.8 * src.body().resolution().zone().mm();
    for v in src.body().vertices() {
        let p = v
            .point()
            .to_array()
            .map(|x| if x == 0. { -d } else { x + d });
        let cell = Aabb { min: p, max: p };
        assert!(
            src.distance_range_with(cell, &mut Budget::new(1), &stop)?
                .lo
                <= 0.
        );
        assert_eq!(
            src.query(p, &mut Budget::unlimited(), &stop),
            Err(Error::Unknown)
        );
    }
    assert_eq!(src.query([7., 8., 2.], &mut Budget::new(1), &stop)?, 5.);
    Ok(())
}

#[test]
fn tightening_resolution_rechecks_coincidence() -> Result<(), Error> {
    use scx_num::units::Resolution;
    let coarse = motor(&Frame::WORLD, 3.)?;
    let zone = coarse.body().resolution().zone().mm();
    let p = [0., 3. + zone * 0.25, 3.];
    let tighter = Resolution::new(Length::from_mm(zone / 100.)).ok_or(Error::Invalid)?;
    let (body, _) = coarse
        .body()
        .edit()
        .finish(&Document::with_resolution(tighter))
        .map_err(|_| Error::Invalid)?;
    let fine = BrepSolid::new(body, 100_000)?;
    let mut refs = Registry::new();
    refs.insert(3, 1, coarse, 0.)?;
    assert_eq!(refs.resolve(3, 1)?.sample(p), Err(Error::Unknown));
    refs.insert(3, 2, fine, 0.)?;
    assert!(matches!(refs.resolve(3, 1), Err(Error::Missing)));
    assert!(refs.resolve(3, 2)?.sample(p)? > 0.);
    Ok(())
}

#[test]
fn prune_cylinder_and_block_and_reject_derivative_ties() -> Result<(), Error> {
    let cyl = motor(&Frame::WORLD, 3.)?;
    let range = |src: &BrepSolid, min, max| src.distance_range(Aabb { min, max });
    assert!(range(&cyl, [-1., -1., 2.], [1., 1., 4.])?.hi < -1.);
    assert!(range(&cyl, [2.5, 2.5, 2.], [3., 3., 4.])?.lo > 0.5);
    assert_eq!(cyl.normal([4., 0., 2.])?, [1., 0., 0.]);
    assert_eq!(cyl.normal([0., 0., 3.5]), Err(Error::Unknown));
    let block = scx_make::block(
        &Frame::WORLD,
        [Length::from_mm(4.); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let block = BrepSolid::new(block.body, 100_000)?;
    assert!(range(&block, [1.; 3], [3.; 3])?.hi < -0.99);
    assert_eq!(block.normal([1., 2., 2.])?, [-1., 0., 0.]);
    assert_eq!(block.normal([2.; 3]), Err(Error::Unknown));
    assert_eq!(block.signed_distance([7., 8., 2.])?, 5.);
    Ok(())
}

#[test]
fn native_seam_and_mixed_difference() -> Result<(), Error> {
    use scx_field::{Field, Graph, Node};
    use scx_field_eval::Evaluator;
    let cyl = motor(&Frame::WORLD, 3.)?;
    let seam = cyl.closest(Point3::new(4., 0., 2.))?;
    assert!(seam.exact);
    assert_eq!(seam.point, Point3::new(3., 0., 2.));
    let mut refs = Registry::new();
    refs.insert(1, 1, cyl, 0.25)?;
    let cut = Graph {
        nodes: vec![
            Node::External { id: 1, revision: 1 },
            Node::Sphere {
                center: [0., 0., 3.5],
                radius: 1.,
            },
            Node::Difference(0, 1),
        ],
        root: 2,
    };
    let field = Evaluator::new(&cut, Some(&refs))?;
    assert_eq!(field.sample([4., 0., 2.])?, 0.75);
    assert_eq!(field.gradient([4., 0., 2.])?, [1., 0., 0.]);
    assert!(
        field
            .bounds(Aabb {
                min: [1.5, -0.1, 3.],
                max: [2., 0.1, 4.]
            })?
            .hi
            < 0.
    );
    assert!(
        field
            .bounds(Aabb {
                min: [-0.1, -0.1, 3.4],
                max: [0.1, 0.1, 3.6]
            })?
            .lo
            > 0.
    );
    Ok(())
}

#[test]
fn tilted_wall_is_never_snapped_to_an_axis() -> Result<(), Error> {
    let frame = Frame::new(
        Point3::new(0., 0., 0.),
        Axis::new(1e-7, 0., 1.),
        Axis::new(0., 1., 0.),
    )
    .ok_or(Error::Invalid)?;
    let src = motor(&frame, 3.)?;
    assert!(src.primitive.is_none());
    // The projection follows the actual tilted axis. Its z component
    // stays visible even though the box bound below straddles zero.
    let g = src.normal([4., 0., 2.])?;
    assert!((g[0] - 1.).abs() < 1e-12);
    assert!(g[1].abs() < 1e-12);
    assert!((g[2] + 1e-7).abs() < 1e-12);
    let range = src.distance_range(Aabb {
        min: [-1., -1., 1.],
        max: [1., 1., 2.],
    })?;
    assert!(range.lo < 0. && range.hi > 0.);
    Ok(())
}

mod cells;
mod indexed;
mod projection;
mod pruned;
mod round_frame;
mod seat;
mod turned_frame;
mod work;

#[test]
fn indexed_faces_match_every_full_scan() -> Result<(), Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let mut body = None;
    for i in 0..16 {
        let at = Point3::new(8. * f64::from(i), 0., 0.);
        let frame = Frame::from_axes(at, Axis::X, Axis::Z).map_err(|_| Error::Invalid)?;
        let block = scx_make::block(&frame, [Length::from_mm(2.); 3], &mut cx)
            .map_err(|_| Error::Invalid)?
            .body;
        body = Some(match body {
            None => block,
            Some(b) => {
                scx_boolean::boolean(&b, &block, scx_boolean::BooleanOp::Union, &mut cx)
                    .map_err(|_| Error::Defect)?
                    .body
            }
        });
    }
    let mut source = BrepSolid::metered_only(body.ok_or(Error::Defect)?)?;
    assert_eq!(source.faces.len(), 96);
    assert!(source.index.is_some());
    let stop = Stop::new();
    let mut indexed = Budget::unlimited();
    let mut linear = Budget::unlimited();
    for i in -1..=16 {
        for dx in [0., 1., 2., 5., 7.99] {
            // Face hits, equal-distance faces, equal-distance components,
            // exterior points, and projections onto corners.
            for y in [1., 3.] {
                let p = Point3::new(f64::from(i) * 8. + dx, y, 1.);
                let found = source.closest_with(p, &mut indexed, &stop)?;
                let tree = source.index.take();
                let expected = source.closest_with(p, &mut linear, &stop)?;
                source.index = tree;
                assert_eq!(found, expected, "{p:?}");
            }
        }
    }
    eprintln!(
        "180 native probes on 96 faces, indexed {}, full {}",
        indexed.used(),
        linear.used()
    );
    assert!(indexed.used() < linear.used());
    let p = Point3::new(1., 1., 1.);
    let mut work = Budget::unlimited();
    let hit = source.closest_with(p, &mut work, &stop)?;
    assert_eq!(
        source.closest_with(p, &mut Budget::new(work.used()), &stop)?,
        hit
    );
    for limit in 0..work.used() {
        assert_eq!(
            source.closest_with(p, &mut Budget::new(limit), &stop),
            Err(Error::Limit)
        );
    }
    stop.set();
    assert_eq!(
        source.closest_with(p, &mut work, &stop),
        Err(Error::Cancelled)
    );
    Ok(())
}

#[test]
fn indexed_cylinders_preserve_witnesses_and_classification() -> Result<(), Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let mut body = motor_body(&Frame::WORLD, 1.)?;
    for i in 1..8 {
        let at = Point3::new(12. * f64::from(i), 0., 0.);
        let frame = Frame::from_axes(at, Axis::X, Axis::Z).map_err(|_| Error::Invalid)?;
        let next = motor_body(&frame, 1.)?;
        body = scx_boolean::boolean(&body, &next, scx_boolean::BooleanOp::Union, &mut cx)
            .map_err(|_| Error::Defect)?
            .body;
    }
    let mut solid = BrepSolid::metered_only(body)?;
    assert!(solid.index.is_some());
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let mut resolved = 0;
    for x in [0., 6., 36., 84.] {
        for [y, z] in [
            [0., 3.],
            [0.5, 3.],
            [1., 3.],
            [1.5, 3.],
            [1., 7.],
            [2., 8.],
            [0., -1.],
        ] {
            let p = Point3::new(x, y, z);
            let query = |s: &BrepSolid, w: &mut Budget| {
                (s.closest_with(p, w, &stop), s.query(p.to_array(), w, &stop))
            };
            let fast = query(&solid, &mut work);
            let tree = solid.index.take();
            let all = query(&solid, &mut work);
            solid.index = tree;
            assert_eq!(fast, all, "{p:?}");
            if all.1.is_ok() {
                resolved += 1;
            }
        }
    }
    eprintln!("28 cylindrical probes, {resolved} signed results");
    assert!(resolved > 0);
    Ok(())
}

#[test]
fn a_short_stored_axis_changes_the_spherical_foot() -> Result<(), Error> {
    let x = 1. - 4. * f64::EPSILON;
    let frame = Frame::from_axes(Point3::new(0., 0., 0.), Axis::X * x, Axis::Z)
        .map_err(|_| Error::Invalid)?;
    let r = 1_073_741_824.; // 2^30 mm
    let made = scx_make::sphere(
        &frame,
        Length::from_mm(r),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let solid = BrepSolid::metered_only(made.body)?;
    let p = Point3::new(1. - r, 0., 0.);
    let stop = Stop::new();
    let hit = solid.closest_with(p, &mut Budget::unlimited(), &stop)?;
    assert!(hit.exact);
    assert_eq!(hit.point, Point3::new(-r * x, 0., 0.));
    assert_eq!(hit.distance.mm(), 1. - r * (1. - x));
    let mut work = Budget::unlimited();
    assert_eq!(
        solid.query(p.to_array(), &mut work, &stop)?,
        -hit.distance.mm()
    );
    // Too far off for the round sphere's distance, so the search gives it.
    assert!(!solid.primitive.as_ref().ok_or(Error::Defect)?.samples());
    assert_eq!(
        solid.query(p.to_array(), &mut Budget::new(work.used() - 1), &stop),
        Err(Error::Limit)
    );
    Ok(())
}

#[test]
fn a_rounded_unit_length_cannot_certify_a_cylinder_frame() -> Result<(), Error> {
    let origin = Point3::new(0., 0., 0.);
    // The squared length rounds to one, as does the seam's radius.
    let x = Axis::new(1., 1. / 268_435_456., 0.);
    assert_eq!(x.length_squared(), 1.);
    let frame = Frame::from_axes(origin, x, Axis::Z).map_err(|_| Error::Invalid)?;
    let wall = motor(&frame, 1.)?;
    // Not exact, but at this radius off by less than the body's own accuracy.
    assert!(wall.primitive.as_ref().ok_or(Error::Defect)?.samples());
    let stop = Stop::new();
    let p = [0., 2., 3.];
    let d = wall.query(p, &mut Budget::new(1), &stop)?;
    // Its nominal foot is no proof of the stored one, as it is in an exact frame.
    let certifies = |solid: &BrepSolid| {
        let shape = solid.primitive.as_ref().ok_or(Error::Defect)?;
        Ok::<_, Error>(shape.matches_projection(p, [0., 1., 3.], 1.))
    };
    assert!(!certifies(&wall)?);
    assert!(certifies(&motor(&Frame::WORLD, 1.)?)?);
    assert!((d - 1.).abs() < 1e-12);
    let exact = Frame::from_axes(origin, -Axis::Y, Axis::X).map_err(|_| Error::Invalid)?;
    assert_eq!(
        motor(&exact, 1.)?.query([3., 2., 0.], &mut Budget::new(1), &stop)?,
        1.
    );
    Ok(())
}

/// A sphere of radius `r`, or a cylinder of that radius and 7/3 of it high.
fn round(ball: bool, z: Axis, x: Axis, r: f64) -> Result<(Frame, BrepSolid), Error> {
    let frame = Frame::from_axes(Point3::ORIGIN, x, z).map_err(|_| Error::Invalid)?;
    let (doc, mut cx) = (Document::default(), PlainCx::new());
    let (mut cx, r) = (cx.cx(&doc), Length::from_mm(r));
    let body = if ball {
        scx_make::sphere(&frame, r, &mut cx).map(|m| m.body)
    } else {
        let h = Length::from_mm(r.mm() * 7. / 3.);
        scx_make::cylinder(&frame, r, h, &mut cx).map(|m| m.body)
    };
    let body = body.map_err(|_| Error::Invalid)?;
    Ok((frame, BrepSolid::metered_only(body)?))
}

/// The stored x axis meets the support at `r x`, known exactly, so the distances along it are too:
/// the ranges hold them, and are hardly wider than with an exact frame. A ball's x is made longer
/// or shorter by whole epsilons. A wall's leans by 2^-27, which makes it longer by under half an
/// epsilon.
#[test]
fn a_range_holds_the_exact_distance_along_a_stored_axis() -> Result<(), Error> {
    let stop = Stop::new();
    let lean = 1. / 134_217_728.;
    let long = |k: f64| {
        (
            true,
            Axis::X * (1. + k * f64::EPSILON),
            1. + k * f64::EPSILON,
        )
    };
    for (ball, x, most) in [
        long(-4.),
        long(-1.),
        long(1.),
        long(2.),
        (false, Axis::new(1., lean, 0.), 1. + f64::EPSILON),
    ] {
        for r in [4., 1_048_576., 1_073_741_824.] {
            let (_, solid) = round(ball, Axis::Z, x, r)?;
            assert!(solid.primitive.is_some(), "{x:?} {r}");
            let (_, level) = round(ball, Axis::Z, Axis::X, r)?;
            let zone = solid.body().resolution().zone().mm();
            // At the middle of the wall's height, where the wall is the nearest.
            let up = if ball { 0. } else { r * 7. / 6. };
            for t in [0.75, 1.5, 4.] {
                let [a, b, _] = (x * (t * r)).to_array();
                let p = if ball { [t * r, 0., 0.] } else { [a, b, up] };
                // A ball's distance to the last bit; a wall's between these two.
                let (one, two) = if ball {
                    (t * r - r * most, t * r - r * most)
                } else {
                    ((t - 1.) * r, (t - 1.) * r * most)
                };
                let cell = Aabb { min: p, max: p };
                let got = solid.distance_range_with(cell, &mut Budget::new(1), &stop)?;
                assert!(
                    got.lo <= one.min(two) && one.max(two) <= got.hi,
                    "{x:?} {r} {t}"
                );
                let wide = got.hi - got.lo;
                let same = level.distance_range_with(cell, &mut Budget::new(1), &stop)?;
                let more = wide - (same.hi - same.lo);
                assert!(more < r * 32. * f64::EPSILON, "{x:?} {r} {t}: {more:e}");
                let found = solid.query(p, &mut Budget::unlimited(), &stop);
                if r > 1e9 && found == Err(Error::Unknown) {
                    // The search for the exact foot may stay undecided on the seam.
                    continue;
                }
                let d = found?;
                let near = zone / 1024. + r * 8. * f64::EPSILON;
                assert!((d - one).abs() <= near, "{x:?} {r} {t}: {d}");
                let g = solid.normal_with(p, &mut Budget::unlimited(), &stop)?;
                let want = if ball { [1., 0., 0.] } else { x.to_array() };
                for (u, v) in g.into_iter().zip(want) {
                    assert!((u - v).abs() < 1e-14, "{x:?} {r} {t}: {g:?}");
                }
            }
            // Next to the centre or axis the direction is open.
            let got = solid.normal_with([1e-9, 0., up], &mut Budget::unlimited(), &stop);
            assert_eq!(got, Err(Error::Unknown), "{x:?} {r}");
        }
    }
    Ok(())
}

/// The top and bottom of a body lean by `d` along their stored x, both rising the same way.
fn leaning(body: &Brep, d: f64) -> Result<BrepSolid, Error> {
    let caps: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            scx_surface::Surface::Plane(p) if p.frame().z().as_vec().z != 0. => Some((f.id(), *p)),
            _ => None,
        })
        .collect();
    assert_eq!(caps.len(), 2);
    let mut draft = body.edit();
    for (id, plane) in caps {
        let f = plane.frame();
        let x = f.x().as_vec();
        let up = d.copysign(x.x + x.y);
        let frame = Frame::from_axes(f.origin(), x + Axis::Z * up, f.z().as_vec())
            .map_err(|_| Error::Invalid)?;
        draft.face_mut(id).ok_or(Error::Defect)?.surface = scx_surface::Plane::new(frame).into();
    }
    let (body, _) = draft
        .finish(&Document::default())
        .map_err(|_| Error::Defect)?;
    BrepSolid::metered_only(body)
}

/// Halfway up, the side a plane is on is decided by the lean of its stored x: with 2^-50 both
/// planes rise by more than the query's height over the middle, so the lower is the nearer. The
/// normal alone said the upper.
#[test]
fn a_leaning_cap_never_gives_the_other_caps_direction() -> Result<(), Error> {
    let stop = Stop::new();
    let d = 1. / 1_125_899_906_842_624.; // 2^-50
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let mut cx = plain.cx(&doc);
    let mut bodies = Vec::new();
    for x in [Axis::new(1., 1. / 268_435_456., 0.), Axis::X] {
        let frame = Frame::from_axes(Point3::ORIGIN, x, Axis::Z).map_err(|_| Error::Invalid)?;
        bodies.push((frame, [8., 0.]));
    }
    let turned =
        Frame::new(Point3::ORIGIN, Axis::Z, Axis::new(3., 4., 0.)).ok_or(Error::Invalid)?;
    bodies.push((turned, [4.8, 6.4]));
    let mut made = Vec::new();
    for (frame, at) in bodies {
        let body = scx_make::cylinder(&frame, Length::from_mm(16.), Length::from_mm(7.), &mut cx)
            .map_err(|_| Error::Invalid)?
            .body;
        made.push((body, at));
    }
    let size = [16., 16., 7.].map(Length::from_mm);
    let block = scx_make::block(&Frame::WORLD, size, &mut cx).map_err(|_| Error::Invalid)?;
    made.push((block.body, [12., 12.]));
    for (n, (body, [x, y])) in made.iter().enumerate() {
        let (level, lean) = (leaning(body, 0.)?, leaning(body, d)?);
        for h in [d, 2. * d] {
            for (side, up) in [(1., 3.5 + h), (-1., 3.5 - h)] {
                let p = [*x, *y, up];
                let got = level.normal_with(p, &mut Budget::new(1), &stop)?;
                assert_eq!(got, [0., 0., side], "{n} {h:e}");
                let got = lean.normal_with(p, &mut Budget::unlimited(), &stop);
                let open = got == Err(Error::Unknown);
                assert!(
                    open || got.is_ok_and(|g| g[2] < -0.9),
                    "{n} {h:e} {side}: {got:?}"
                );
            }
        }
        assert!(level.primitive.is_some() && lean.primitive.is_none(), "{n}");
    }
    Ok(())
}

/// A turned round body keeps its distances, its directions and close ranges.
#[test]
fn a_turned_round_body_keeps_its_directions_and_ranges() -> Result<(), Error> {
    let stop = Stop::new();
    let tilt = Frame::new(Point3::ORIGIN, Axis::new(1., 2., 3.), Axis::X).ok_or(Error::Invalid)?;
    let hair =
        Frame::new(Point3::ORIGIN, Axis::Z, Axis::new(1., 1e-9, 0.)).ok_or(Error::Invalid)?;
    let turn = Frame::new(Point3::ORIGIN, Axis::Z, Axis::new(3., 4., 0.)).ok_or(Error::Invalid)?;
    for (name, ball, f) in [
        ("tilted ball", true, tilt),
        ("ball by 1e-9", true, hair),
        ("wall by 1e-9", false, hair),
        ("wall 3-4-5", false, turn),
    ] {
        for r in [3., 1_048_576., 1_073_741_824.] {
            let (frame, solid) = round(ball, f.z().as_vec(), f.x().as_vec(), r)?;
            let h = r * 7. / 3.;
            let (mut value, mut normals, mut units, mut far, mut turned, mut wide) =
                (0, 0, 0, 0_f64, 0_f64, 0_f64);
            for n in 0..729_i32 {
                let at = |k: i32, by: f64| (f64::from(k % 9) - 4.) * r / 2.7 + by * r;
                let up = if ball { 0. } else { h / 2. };
                let q = [at(n, 0.004), at(n / 9, -0.002), at(n / 81, 0.003)];
                let rho = hypot(q[0], q[1]);
                let (side, cap) = (rho - r, q[2].abs() - h / 2.);
                let (truth, want) = if ball {
                    let m = hypot(rho, q[2]);
                    (m - r, q.map(|v| v / m))
                } else {
                    let out = hypot(side.max(0.), cap.max(0.));
                    let (a, b) = if out > 0. {
                        (side.max(0.) / out, cap.max(0.) / out)
                    } else if side > cap {
                        (1., 0.)
                    } else {
                        (0., 1.)
                    };
                    let [x, y, z] = q;
                    let want = [a * x / rho, a * y / rho, b.copysign(z)];
                    (out + side.max(cap).min(0.), want)
                };
                let p = frame
                    .to_world(Point3::new(q[0], q[1], q[2] + up))
                    .to_array();
                let mut work = Budget::unlimited();
                if let Ok(d) = solid.query(p, &mut work, &stop) {
                    value += 1;
                    far = far.max((d - truth).abs() / r);
                }
                units += work.used();
                let e = r / 20.;
                let cell = Aabb {
                    min: p.map(|v| v - e),
                    max: p.map(|v| v + e),
                };
                let got = solid.distance_range_with(cell, &mut Budget::new(1), &stop)?;
                assert!(got.lo <= truth && truth <= got.hi, "{name} {r} {n}");
                wide = wide.max((got.hi - got.lo) / r);
                if let Ok(g) = solid.normal_with(p, &mut Budget::unlimited(), &stop) {
                    normals += 1;
                    let w = frame.dir_to_world(Axis::from(want)).to_array();
                    for (a, b) in g.into_iter().zip(w) {
                        turned = turned.max((a - b).abs());
                    }
                }
            }
            assert_eq!((value, normals), (729, 729), "{name} {r}");
            assert!(far < 1e-14 && turned < 1e-14 && wide < 0.18, "{name} {r}");
            // Off by less than the body's own accuracy, the round shape gives the distance.
            assert_eq!(units == 729, r < 1e9, "{name} {r}: {units}");
        }
    }
    Ok(())
}

#[test]
fn whole_sphere_preserves_medial_ambiguity_but_bounds_the_cell() -> Result<(), Error> {
    let frame =
        Frame::from_axes(Point3::new(8., 2., 1.), Axis::Y, Axis::X).map_err(|_| Error::Invalid)?;
    let sphere = scx_make::sphere(
        &frame,
        Length::from_mm(2.),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let solid = BrepSolid::metered_only(sphere.body)?;
    assert!(solid.primitive.is_some());
    let stop = Stop::new();
    let mut work = Budget::new(20);
    let p = [8., 2., 1.];
    assert_eq!(solid.query(p, &mut Budget::new(1), &stop)?, -2.);
    assert_eq!(solid.query(p, &mut work, &stop)?, -2.);
    assert_eq!(solid.normal_with(p, &mut work, &stop), Err(Error::Unknown));
    assert_eq!(
        solid.normal_with([11., 2., 1.], &mut work, &stop)?,
        [1., 0., 0.]
    );
    let inside = solid.distance_range_with(
        Aabb {
            min: [7.9, 1.9, 0.9],
            max: [8.1, 2.1, 1.1],
        },
        &mut work,
        &stop,
    )?;
    assert!(inside.lo <= -2. && inside.hi < -1.8);
    assert_eq!(
        solid.query(p, &mut Budget::new(0), &stop),
        Err(Error::Limit)
    );
    stop.set();
    assert_eq!(solid.query(p, &mut work, &stop), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn concentric_cavity_is_not_a_solid_ball() -> Result<(), Error> {
    let mut plain = PlainCx::with_budget(50_000_000);
    let doc = Document::default();
    let mut cx = plain.cx(&doc);
    let mut make = |r| {
        scx_make::sphere(&Frame::WORLD, Length::from_mm(r), &mut cx)
            .map(|m| m.body)
            .map_err(|_| Error::Invalid)
    };
    let outer = make(4.)?;
    let inner = make(1.)?;
    let made = scx_boolean::boolean(&outer, &inner, scx_boolean::BooleanOp::Subtract, &mut cx)
        .map_err(|_| Error::Defect)?;
    let solid = BrepSolid::metered_only(made.body)?;
    assert!(solid.primitive.is_none());
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    for (p, want) in [
        ([0.; 3], 1.),
        ([0., 0., 0.5], 0.5),
        ([0., 0., 2.], -1.),
        ([5., 0., 0.], 1.),
    ] {
        let got = solid.query(p, &mut work, &stop);
        assert_eq!(got, Ok(want), "{p:?}");
    }
    Ok(())
}

pub(crate) fn clipped_sphere(shifted: bool) -> Result<BrepSolid, Error> {
    use scx_brep::UseGeom;
    use scx_curve::{AngleAxis, AngleLine2, Curve2};

    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let block = scx_make::block(&Frame::WORLD, [Length::from_mm(8.); 3], &mut cx)
        .map_err(|_| Error::Invalid)?;
    let at =
        Frame::from_axes(Point3::new(4., 4., 7.), Axis::X, Axis::Z).map_err(|_| Error::Invalid)?;
    let sphere = scx_make::sphere(&at, Length::from_mm(2.), &mut cx).map_err(|_| Error::Invalid)?;
    let cut = scx_boolean::boolean(
        &block.body,
        &sphere.body,
        scx_boolean::BooleanOp::Subtract,
        &mut cx,
    )
    .map_err(|_| Error::Defect)?;
    let mut body = cut.body;
    if shifted {
        // Both seam uses still meet the pole to the body's resolution,
        // but their exact latitudes now start one ulp past it.
        let id = body
            .faces()
            .find(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
            .ok_or(Error::Defect)?
            .id();
        let mut draft = body.into_draft();
        draft
            .edit_face(id, |face| {
                for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if let UseGeom::Pcurve {
                        curve: Curve2::AngleLine(line),
                        ..
                    } = &mut u.geom
                        && line.axis() == AngleAxis::V
                    {
                        *line = AngleLine2::new(
                            line.arcs(),
                            line.axis(),
                            line.start().next_down(),
                            line.sense(),
                            line.other(),
                            line.rate(),
                        )
                        .map_err(|_| Error::Invalid)?;
                    }
                }
                Ok::<_, Error>(())
            })
            .ok_or(Error::Defect)??;
        body = draft.finish(&doc).map_err(|_| Error::Defect)?.0;
    }
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Manifold)
        .map_err(|_| Error::Defect)?;
    BrepSolid::metered_only(body)
}

#[test]
fn unproved_meridian_refuses_both_the_witness_and_the_sign() -> Result<(), Error> {
    let solid = clipped_sphere(true)?;
    assert!(!solid.point_domains_proved());
    let p = Point3::new(4., 4., 6.);
    let stop = Stop::new();
    let read = |n| solid.distance_at(p, &mut Budget::new(n), &stop);
    assert_eq!(read(0), Err(Error::Limit));
    assert_eq!(read(1)?, Answer::Undecided { node: None });
    assert_eq!(
        solid.closest_with(p, &mut Budget::new(1), &stop),
        Err(Error::Unknown)
    );
    assert_eq!(
        solid.query(p.to_array(), &mut Budget::new(1), &stop),
        Err(Error::Unknown)
    );
    assert_eq!(
        solid.distance_report_at(p, &mut Budget::new(1), &stop),
        Err(Error::Unsupported)
    );
    assert_eq!(
        solid.distance_bounds_at(p, &mut Budget::new(1), &stop),
        Err(Error::Unsupported)
    );
    let [_, _, z] = solid.spatial_bounds().max;
    assert!(z >= 9.);
    let cell = Aabb {
        min: p.to_array(),
        max: p.to_array(),
    };
    let range = solid.distance_range_with(cell, &mut Budget::new(1), &stop)?;
    assert!(range.lo <= 1. && 1. <= range.hi);
    stop.set();
    assert_eq!(read(0), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn a_bounds_only_probe_cannot_retry_membership_on_the_original_body() -> Result<(), Error> {
    use scx_field::Field;

    let mut registry = Registry::new();
    let solid = registry.insert_brep(1, 1, clipped_sphere(true)?)?;
    let field = solid.bind(&registry)?;
    let p = Point3::new(4., 4., 6.);
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    assert_eq!(
        field.sample_with(p.to_array(), &mut work, &stop),
        Err(Error::Unknown)
    );
    let snapshot = registry.brep(1, 1)?;
    // The raw classifier has no knowledge of the registration refusal.
    let raw = classify_point(snapshot.body(), p, &mut work, &stop).map_err(query_error)?;
    assert!(matches!(raw, PointClass::In(_)));
    let classify = |n| snapshot.classify_at(p, &mut Budget::new(n), &stop);
    assert_eq!(classify(0), Err(Error::Limit));
    assert_eq!(classify(1), Err(Error::Unsupported));
    assert_eq!(
        snapshot.classify_at(p, &mut work, &stop),
        Err(Error::Unsupported)
    );
    stop.set();
    assert_eq!(classify(0), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn clipped_spherical_wall_cannot_supply_its_missing_pole() -> Result<(), Error> {
    let solid = clipped_sphere(false)?;
    assert!(solid.point_domains_proved());
    assert!(solid.primitive.is_none());
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    for (z, d) in [(4., -1.), (6., 1.), (7., 2.)] {
        let p = Point3::new(4., 4., z);
        let got = solid.query(p.to_array(), &mut work, &stop)?;
        assert_eq!(
            solid.distance_at(p, &mut work, &stop)?,
            Answer::Value(Length::from_mm(got))
        );
        assert!((got - d).abs() <= 4. * f64::EPSILON * d.abs());
    }
    // The projection on the retained meridian is a genuine minimum.
    // It lies on the periodic seam, not strictly inside the UV loop.
    for z in [4., 5., 6.] {
        let p = [5., 4., z];
        let got = solid.query(p, &mut work, &stop)?;
        assert!((got - (2. - hypot(1., 7. - z))).abs() < 1e-12);
    }
    // The same great circle extends beyond the pocket. A foot in that
    // missing arc cannot prove a zero or be substituted for the rim.
    let p = [5.2, 4., 8.6];
    let d = solid.query(p, &mut work, &stop)?;
    assert!((d - hypot(3_f64.sqrt() - 1.2, 0.6)).abs() < 1e-10);
    // The rim circle has radius sqrt(3) at z=8. The missing pole
    // at z=9 is 2 mm from it.
    let d = solid.query([4., 4., 9.], &mut work, &stop)?;
    assert!((d - 2.).abs() < 1e-10);
    Ok(())
}

#[test]
fn a_far_conical_wall_cannot_hide_a_sphere_seam() -> Result<(), Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let cone = scx_make::cone(
        &Frame::WORLD,
        [Length::from_mm(3.), Length::from_mm(2.)],
        Length::from_mm(7.),
        &mut cx,
    )
    .map_err(|_| Error::Invalid)?;
    let frame =
        Frame::from_axes(Point3::new(0., 0., 10.), Axis::X, Axis::Z).map_err(|_| Error::Invalid)?;
    let ball =
        scx_make::sphere(&frame, Length::from_mm(2.), &mut cx).map_err(|_| Error::Invalid)?;
    let both = scx_boolean::boolean(
        &cone.body,
        &ball.body,
        scx_boolean::BooleanOp::Union,
        &mut cx,
    )
    .map_err(|_| Error::Defect)?;
    let mut solid = BrepSolid::metered_only(both.body)?;
    let stop = Stop::new();
    for z in [8., 8.5] {
        let mut budget = Budget::unlimited();
        let p = [1., 0., z];
        let target = hypot(1., 10. - z) - 2.;
        let d = solid.query(p, &mut budget, &stop)?;
        assert!((d - target).abs() < 1e-12);
        let run = |limit| solid.query(p, &mut Budget::new(limit), &stop);
        assert_eq!(run(budget.used()), Ok(d));
        assert_eq!(run(budget.used() - 1), Err(Error::Limit));
        let hit = solid.nearest(Point3::from(p), &mut budget, &stop)?;
        assert!(
            solid
                .unresolved_face(Point3::from(p), &hit, &mut budget, &stop)?
                .is_none()
        );
        let cancelled = Stop::new();
        cancelled.set();
        assert_eq!(
            solid.unresolved_face(Point3::from(p), &hit, &mut budget, &cancelled),
            Err(Error::Cancelled)
        );
    }
    // Simulate an inconclusive pole check on the sphere. Even without
    // box pruning the cone can still use its own meridian.
    assert!(solid.index.is_none());
    solid.boxes = None;
    for (face, checked) in solid.body.faces().zip(&mut solid.round_domains) {
        if matches!(face.surface(), scx_surface::Surface::Sphere(_)) {
            *checked = false;
        }
    }
    let got = solid.query([1., 0., 8.], &mut Budget::unlimited(), &stop)?;
    assert!((got - (5_f64.sqrt() - 2.)).abs() < 1e-12);
    // Without either exclusion the conservative result must remain.
    solid.round_domains.fill(false);
    assert_eq!(
        solid.query([1., 0., 8.], &mut Budget::unlimited(), &stop),
        Err(Error::Unknown)
    );
    Ok(())
}

#[test]
fn a_wall_witness_excludes_an_adjacent_polynomial_cap() -> Result<(), Error> {
    // At the wall of the saddle layer the inverted cap foot was classified
    // Near. Its control hull is entirely beyond the plane x = 1.
    let p = Point3::new(0.75, 1.5, 1.25);
    let w = Point3::new(1., 1.5, 1.25);
    let mut net = [[1., 1., 1.], [1., 2., 2.], [2., 1., 2.], [2., 2., 4.]];
    let stop = Stop::new();
    let run = |controls: &[[f64; 3]], limit| {
        support::control_hull(controls, None, p, w, &mut Budget::new(limit), &stop)
    };
    assert!(run(&net, 4)?);
    assert_eq!(run(&net, 3), Err(Error::Limit));
    // A single control nearer by one representable step invalidates the proof.
    net[3][0] = 1_f64.next_down();
    assert!(!run(&net, 4)?);
    assert!(!run(&[], 0)?);
    stop.set();
    assert_eq!(run(&net, 4), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn plane_support_needs_exact_orthogonality_and_the_correct_side() {
    let w = Point3::new(1., 2., 0.);
    let p = Point3::new(1., 2., 1.);
    let check = |q, hit| support::plane_beyond(&Frame::WORLD, q, hit);
    assert!(check(p, w));
    assert!(!check(w, w));
    assert!(!check(Point3::new(1_f64.next_up(), 2., 1.), w));
    assert!(!check(Point3::new(1., 2_f64.next_down(), 1.), w));
    let tiny = f64::from_bits(1);
    assert!(check(p, Point3::new(1., 2., tiny)));
    assert!(!check(p, Point3::new(1., 2., -tiny)));
}

#[test]
fn rational_support_requires_both_control_nets() -> Result<(), Error> {
    let p = Point3::new(0., 1., 0.);
    let w = Point3::new(0.1, 1., 0.);
    let stop = Stop::new();
    let run = |x, h, r: &[f64], limit| {
        support::control_hull(
            &[[x, 1., 0.], [1., 1., 0.]],
            Some((&[[h, 10., 0.], [2., 2., 0.]], r)),
            p,
            w,
            &mut Budget::new(limit),
            &stop,
        )
    };
    let weights = [10., 2.];
    let beyond = 1_f64.next_up();
    assert!(run(0.1, beyond, &weights, 4)?);
    assert_eq!(run(0.1, beyond, &weights, 3), Err(Error::Limit));
    // 1/10 rounds to w.x but lies strictly closer to p.
    assert!(!run(0.1, 1., &weights, 4)?);
    assert!(!run(0.1_f64.next_down(), beyond, &weights, 4)?);
    assert!(!run(0.1, beyond, &[10.], 4)?);
    for r in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(!run(0.1, beyond, &[10., r], 4)?);
    }
    stop.set();
    assert_eq!(run(0.1, beyond, &weights, 4), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn a_tilted_support_rejects_a_rounded_false_tie() -> Result<(), Error> {
    let w = Point3::new(1., 0., 0.);
    let stop = Stop::new();
    let net = [[2., 1., 1.], [2., 1., 2.], [3., 1., 1.], [3., 1., 2.]];
    let test = |p| support::control_hull(&net, None, p, w, &mut Budget::unlimited(), &stop);
    assert!(test(Point3::new(0., 1., 0.))?);
    assert!(!test(Point3::new(f64::from_bits(1), 1., 0.))?);
    assert!(!test(w)?);
    Ok(())
}

#[test]
fn horn_pole_needs_a_meridian_descent() -> Result<(), Error> {
    use scx_num::frame::Sense;
    use scx_surface::{Surface, Torus};
    let r = Length::from_mm(2.);
    let horn = Torus::horn(Frame::WORLD, r, Sense::Forward).map_err(|_| Error::Invalid)?;
    let ring = Torus::new(Frame::WORLD, Length::from_mm(5.), r, Sense::Forward)
        .map_err(|_| Error::Invalid)?;
    let p = Point3::new(1., 0., 0.);
    assert!(round_support(&Surface::Torus(ring), p, 1e-5));
    let horn = Surface::Torus(horn);
    assert!(!round_support(&horn, p, 1e-5));
    assert!(!round_support(&horn, Point3::ORIGIN, 1e-5));
    for z in [-1., 1.] {
        assert!(round_support(&horn, Point3::new(0., 0., z), 1e-5));
    }
    let origin = Point3::new(1., 4., 3.);
    let frame = Frame::from_axes(origin, -Axis::X, Axis::Y).map_err(|_| Error::Invalid)?;
    let horn = Surface::Torus(Torus::horn(frame, r, Sense::Reversed).map_err(|_| Error::Invalid)?);
    assert!(!round_support(&horn, Point3::new(0., 4., 7.), 1e-5));
    assert!(round_support(
        &horn,
        Point3::new(1., 4_f64.next_down(), 3.),
        1e-5
    ));
    Ok(())
}

#[test]
fn a_skew_torus_can_keep_a_closer_point_opposite_the_projected_foot() -> Result<(), Error> {
    use scx_num::{extent2d::Extent2d, frame::Sense, vector2d::Point2};
    use scx_surface::{Inversion, Surface, Torus};
    let major = 1_099_511_627_776.; // 2^40
    let tilt = 8. * f64::EPSILON;
    let x = Axis::new(1., 0., tilt);
    assert_eq!(x.length_squared(), 1.);
    let frame = Frame::from_axes(Point3::ORIGIN, x, Axis::Z).map_err(|_| Error::Invalid)?;
    let r = Length::from_mm(major);
    let lower = Extent2d::from_bounds(-0.5, 0.5, 0.5, 1.).ok_or(Error::Invalid)?;
    let p = Point3::new(major, 0., major * tilt / 4.);
    for torus in [
        Torus::horn(frame, r, Sense::Forward),
        Torus::new(frame, r, Length::from_mm(major / 2.), Sense::Forward),
    ] {
        let t = torus.map_err(|_| Error::Invalid)?;
        // The query has positive axial height, so the projected foot
        // lies above the retained half. Both equators are at least
        // one minor radius away in the xy plane. But the skew lifts
        // the bottom of this meridian strictly closer than either rim.
        assert!(matches!(t.invert(p, Some(&lower)), Inversion::Outside(_)));
        let d = t.point(Point2::new(0., 0.75)).distance(p);
        assert!(d < t.minor().mm());
        let gap = support::torus(&t, p, &mut Budget::new(1), &Stop::new())?;
        assert!(gap.is_finite() && gap.mig() <= d);
        assert!(!round_support(&Surface::Torus(t), p, 1e-5));
    }
    Ok(())
}

fn imported_ring(text: &str) -> Result<BrepSolid, Error> {
    let exchange = scx_p21::parse(text).map_err(|_| Error::Defect)?.exchange;
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(20_000_000);
    let mut cx = plain.cx(&doc);
    let mut import = scx_step::import(&exchange, &scx_step::ReadOptions::default(), &mut cx)
        .map_err(|_| Error::Defect)?;
    assert!(import.unbuilt.is_empty() && import.built.len() == 1);
    let part = import.built.pop().ok_or(Error::Defect)?;
    assert!(part.findings.is_clean());
    scx_check::contract(&part.body, &mut cx, scx_check::Contacts::Manifold)
        .map_err(|_| Error::Defect)?;
    BrepSolid::metered_only(part.body)
}

#[test]
fn a_ring_can_supply_its_own_nearest_rim() -> Result<(), Error> {
    let solid = imported_ring(include_str!(
        "../../../scx-step/tests/data/curve_warnings_block.step"
    ))?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let p = Point3::new(-184.43, -85.381, -6.048);
    let hit = solid.nearest(p, &mut work, &stop)?.hit;
    let Entity::Face(id) = hit.member else {
        return Err(Error::Defect);
    };
    assert!(!hit.exact);
    let face = solid.body.face(id).ok_or(Error::Defect)?;
    assert!(matches!(face.surface(), scx_surface::Surface::Torus(_)));
    // The axes are off by roundings. They are admitted beside this body's zone,
    // not beside one of 1e-12 mm.
    let zone = solid.body.resolution().zone().mm();
    assert!(round_support(face.surface(), p, zone));
    assert!(!round_support(face.surface(), p, 1e-12));
    let foot = face_uv(&solid.body, id, p, &mut work, &stop).map_err(query_error)?;
    assert_eq!(foot.side, Some(UvSide::Outside));

    // The nearest point belongs to the lower circular rim (#93).
    // Its axis is vertical to within 1e-15 in this file.
    let rho = hypot(p.x + 162.3883159281991, p.y + 29.988905739569844);
    let want = hypot(rho - 59.619004054415655, p.z + 6.045196167594998);
    let got = solid.query(p.to_array(), &mut work, &stop)?;
    assert!((got - want).abs() < 1e-12, "{got} {want}");
    Ok(())
}

#[test]
fn the_two_trims_of_a_ring_have_different_stationary_feet() -> Result<(), Error> {
    use scx_bodyq::excludes_interior_minimum;
    let text = include_str!("../../../scx-step/tests/data/b19_torus_patch_and_rest.step");
    let solid = imported_ring(text)?;
    // Together the two trims form the full ring. Only one retains
    // the nearest point, very close to the end of a quarter arc.
    let [x, y, z] = [
        13.837974652296339,
        -0.023633275289696384,
        -0.8077706368792857,
    ];
    let p = Point3::new(x, y, z);
    let want = hypot(hypot(x, y) - 12., z) - 2.;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let got = solid.query(p.to_array(), &mut work, &stop)?;
    assert!((got - want).abs() < 1e-12);
    let run = |n| solid.query(p.to_array(), &mut Budget::new(n), &stop);
    assert_eq!(run(work.used()), Ok(got));
    assert_eq!(run(work.used() - 1), Err(Error::Limit));

    let mut counts = [0; 2];
    for f in solid.body.faces() {
        let side = face_uv(&solid.body, f.id(), p, &mut work, &stop)
            .map_err(query_error)?
            .side;
        assert!(matches!(side, Some(UvSide::Inside | UvSide::Outside)));
        let through = Length::from_mm(want + 1e-8);
        let prove = |work: &mut Budget, stop: &Stop| {
            excludes_interior_minimum(f, p, through, work, stop).map_err(query_error)
        };
        let mut proof = Budget::unlimited();
        let excludes = prove(&mut proof, &stop)?;
        assert_eq!(excludes, side == Some(UvSide::Outside));
        counts[usize::from(excludes)] += 1;
        let short = &mut Budget::new(proof.used() - 1);
        assert_eq!(prove(short, &stop), Err(Error::Limit));
        let cancelled = Stop::new();
        cancelled.set();
        assert_eq!(prove(short, &cancelled), Err(Error::Cancelled));
    }
    assert_eq!(counts, [1, 1]);
    stop.set();
    assert_eq!(run(0), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn removed_azimuth_on_a_quarter_ball_horn_and_ring() -> Result<(), Error> {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    use scx_surface::Surface;
    let doc = Document::default();
    let pt = Point2::new;
    for major in [0., 2., 5.] {
        let c = pt(major, 0.);
        let bottom = pt(major, -2.);
        let top = pt(major, 2.);
        let edges = if major == 0. {
            vec![
                Segment::arc(c, bottom, top, Sense::Forward),
                Segment::line(top, bottom),
            ]
        } else {
            vec![Segment::circle(c, 2., Sense::Forward)]
        };
        let disk = Region::new(edges, Vec::new(), doc.resolution()).map_err(|_| Error::Invalid)?;
        let turn = scx_make::Turn::Partial {
            from: 0.,
            to: core::f64::consts::FRAC_PI_2,
        };
        let made = scx_make::revolve(&disk, &Frame::WORLD, turn, &mut PlainCx::new().cx(&doc))
            .map_err(|_| Error::Defect)?;
        let solid = BrepSolid::metered_only(made.body)?;
        let wall = solid
            .body
            .faces()
            .find(|f| match f.surface() {
                Surface::Sphere(_) => major == 0.,
                Surface::Torus(t) => major == t.major().mm(),
                _ => false,
            })
            .ok_or(Error::Defect)?;
        let stop = Stop::new();
        let mut work = Budget::unlimited();
        // The quarter turn about +y goes toward -z. Orthogonally
        // project into its plane, then project radially to its rim.
        for [x, y, z] in [[3., 0.5, 1.], [1.5, 2., 0.75], [2., -1., 0.5]] {
            let p = Point3::new(major + x, y, z);
            let foot = face_uv(&solid.body, wall.id(), p, &mut work, &stop).map_err(query_error)?;
            assert_eq!(foot.side, Some(UvSide::Outside));
            assert!(!solid.nearest(p, &mut work, &stop)?.hit.exact);
            let want = hypot(hypot(x, y) - 2., z);
            let got = solid.query(p.to_array(), &mut work, &stop)?;
            assert!((got - want).abs() < 1e-12, "{major} {p:?} {got} {want}");
        }
    }
    Ok(())
}

#[test]
fn a_diagonal_tie_on_a_tangent_wall_resolves_the_metered_distance() -> Result<(), Error> {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    let doc = Document::default();
    let p = Point2::new;
    // A radius-five half circle and two tangent lines. The radius to
    // the join at b is (-3,-4), oblique to both coordinate axes.
    let (a, b, c, d) = (p(3., 4.), p(-3., -4.), p(11., -2.), p(5., -10.));
    let section = Region::new(
        vec![
            Segment::line(c, a),
            Segment::arc(Point2::ORIGIN, a, b, Sense::Forward),
            Segment::line(b, d),
            Segment::line(d, c),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .map_err(|_| Error::Invalid)?;
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(16.));
    let made = scx_make::extrude(&section, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .map_err(|_| Error::Defect)?;
    let solid = BrepSolid::metered_only(made.body)?;
    let stop = Stop::new();
    let p = Point3::new(-2.625, -3.5, 8.);
    let hit = solid.nearest(p, &mut Budget::unlimited(), &stop)?.hit;
    assert!(!hit.exact);
    assert_eq!(hit.point, Point3::new(-3., -4., 8.));
    let mut work = Budget::unlimited();
    assert_eq!(solid.query(p.to_array(), &mut work, &stop)?, -0.625);
    let run = |n| solid.query(p.to_array(), &mut Budget::new(n), &stop);
    assert_eq!(run(work.used()), Ok(-0.625));
    assert_eq!(run(work.used() - 1), Err(Error::Limit));
    stop.set();
    assert_eq!(run(work.used()), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn a_cylinder_tie_needs_an_exact_axis_and_a_nonshrinking_basis() -> Result<(), Error> {
    use core::f64::consts::FRAC_1_SQRT_2;
    use scx_num::frame::Sense;
    let make = |a, z| {
        let frame = Frame::from_axes(Point3::new(5.25, 11.25, -0.6), Axis::new(a, a, 0.), z)
            .map_err(|_| Error::Invalid)?;
        scx_surface::Cylinder::new(frame, Length::from_mm(0.5), Sense::Forward)
            .map_err(|_| Error::Invalid)
    };
    let a = FRAC_1_SQRT_2;
    let p = Point3::new(5.25, 11.734375, 0.375);
    let w = Point3::new(5.25, 11.75, 0.375);
    let d = 1. / 64.;
    for z in [Axis::Z, -Axis::Z] {
        let c = make(a, z)?;
        assert!(support::cylinder_tie(&c, p, w, d));
        assert!(!support::cylinder_tie(&c, p, w, d.next_up()));
        let off = Point3::new(p.x.next_up(), p.y, p.z);
        assert!(!support::cylinder_tie(&c, off, w, d));
        let shifted = Point3::new(w.x, w.y, w.z.next_up());
        assert!(!support::cylinder_tie(&c, p, shifted, d));
        assert!(!support::cylinder_tie(&make(a.next_down(), z)?, p, w, d));
    }
    let tilt = Axis::new(f64::EPSILON, -f64::EPSILON, 1.);
    assert!(!support::cylinder_tie(&make(a, tilt)?, p, w, d));
    Ok(())
}

#[test]
fn a_diagonal_cylinder_tie_checks_both_distances_exactly() -> Result<(), Error> {
    use scx_num::frame::Sense;
    let make = |frame, radius| {
        scx_surface::Cylinder::new(frame, Length::from_mm(radius), Sense::Forward)
            .map_err(|_| Error::Invalid)
    };
    // Two 3-4-5 triangles on the same radial line. The stored witness
    // lies exactly on the cylinder. Squaring may underflow or overflow
    // in ordinary arithmetic even though every input is finite.
    for scale in [f64::MIN_POSITIVE, 1., scx_num::fmath::powi(2., 600)] {
        let c = make(Frame::WORLD, 10. * scale)?;
        let p = Point3::new(3. * scale, 4. * scale, 0.);
        let w = Point3::new(6. * scale, 8. * scale, 0.);
        let d = 5. * scale;
        assert!(support::cylinder_tie(&c, p, w, d));
        assert!(!support::cylinder_tie(&c, p, w, d.next_up()));
        let off = Point3::new(w.x, w.y, f64::from_bits(1));
        assert!(!support::cylinder_tie(&c, p, off, d));
    }
    let frame = Frame::from_axes(Point3::ORIGIN, Axis::Y, -Axis::X).map_err(|_| Error::Invalid)?;
    let c = make(frame, 10.)?;
    let p = Point3::new(1., 3., 4.);
    let w = Point3::new(1., 6., 8.);
    assert!(support::cylinder_tie(&c, p, w, 5.));
    // The final squared comparison alone would accept this exterior point.
    let outside = Point3::new(1., 12., 16.);
    let far = Point3::new(1., 15., 20.);
    assert!(!support::cylinder_tie(&c, outside, far, 5.));
    Ok(())
}

#[test]
fn a_cap_foot_ties_the_cylinder_seam() -> Result<(), Error> {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let p = Point2::new;
    // A full turn about y builds the lower cap before the wall. At
    // equal distances the nearest query keeps the first face.
    let section = vec![
        Segment::line(p(0., 0.), p(1., 0.)),
        Segment::line(p(1., 0.), p(1., 2.)),
        Segment::line(p(1., 2.), p(0., 2.)),
        Segment::line(p(0., 2.), p(0., 0.)),
    ];
    let disk = Region::new(section, Vec::new(), doc.resolution()).map_err(|_| Error::Invalid)?;
    let body = scx_make::revolve(
        &disk,
        &Frame::WORLD,
        scx_make::Turn::Full,
        &mut plain.cx(&doc),
    )
    .map_err(|_| Error::Defect)?
    .body;
    let mut solid = BrepSolid::metered_only(body)?;
    // Disable the primitive shortcut to exercise the face proof.
    solid.primitive = None;
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    let wall = solid
        .body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .ok_or(Error::Defect)?;
    let p = Point3::new(0.875, 0.125, 0.);
    let foot = face_uv(&solid.body, wall.id(), p, &mut work, &stop).map_err(query_error)?;
    assert_eq!(foot.side, Some(UvSide::Near));
    let hit = solid.nearest(p, &mut work, &stop)?.hit;
    assert_eq!(hit.point, Point3::new(0.875, 0., 0.));
    assert!(!hit.exact);
    let mut work = Budget::unlimited();
    assert_eq!(solid.query(p.to_array(), &mut work, &stop)?, -0.125);
    assert_eq!(
        solid.query(p.to_array(), &mut Budget::new(work.used() - 1), &stop),
        Err(Error::Limit)
    );
    Ok(())
}

#[test]
fn whole_torus_gap_includes_the_horn_pole_and_the_tube_interior() -> Result<(), Error> {
    use scx_num::frame::Sense;
    use scx_surface::Torus;
    let r = Length::from_mm(2.);
    let ring = Torus::new(Frame::WORLD, Length::from_mm(5.), r, Sense::Forward)
        .map_err(|_| Error::Invalid)?;
    let horn = Torus::horn(Frame::WORLD, r, Sense::Reversed).map_err(|_| Error::Invalid)?;
    let stop = Stop::new();
    let ask = |t, p, work: &mut Budget| support::torus(t, p, work, &stop);
    let mut work = Budget::new(1);
    let centre = ask(&ring, Point3::ORIGIN, &mut work)?;
    assert_eq!(work.used(), 1);
    assert!(centre.lo > 2. && centre.lo <= 3. && centre.hi >= 3.);
    assert_eq!(ask(&ring, Point3::ORIGIN, &mut work), Err(Error::Limit));
    let mut work = Budget::unlimited();
    assert_eq!(ask(&horn, Point3::ORIGIN, &mut work)?.mig(), 0.);
    let above = ask(&horn, Point3::new(0., 0., 10.), &mut work)?;
    let d = hypot(2., 10.) - 2.;
    assert!(above.lo > 6. && above.lo <= d && d <= above.hi);
    let inside = ask(&ring, Point3::new(3., 4., 1.), &mut work)?;
    assert!(inside.lo <= -1. && -1. <= inside.hi && inside.hi < 0.);
    stop.set();
    assert_eq!(ask(&ring, Point3::ORIGIN, &mut work), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn the_torus_gap_accounts_for_the_stored_axes() -> Result<(), Error> {
    use scx_num::{frame::Sense, vector2d::Point2};
    use scx_surface::Torus;
    let big = 1_099_511_627_776.; // 2^40
    let short = 1. - 4. * f64::EPSILON;
    let at = |x, z, uv, p| -> Result<_, Error> {
        let frame = Frame::from_axes(Point3::ORIGIN, x, z).map_err(|_| Error::Invalid)?;
        let t = Torus::new(
            frame,
            Length::from_mm(big),
            Length::from_mm(1.),
            Sense::Forward,
        )
        .map_err(|_| Error::Invalid)?;
        let d = t.point(uv).distance(p);
        let gap = support::torus(&t, p, &mut Budget::new(1), &Stop::new())?;
        assert!(
            gap.is_finite() && gap.mig() > 0.99 && gap.mig() <= d,
            "{x:?} {z:?} {gap:?} {d}"
        );
        Ok(gap)
    };
    // At the inner equator shrinking x by four epsilons moves the wall
    // inward by nearly 1/1024 mm. Shrinking z also shortens y = z cross x.
    let inner = Point2::new(0., 0.5);
    let p = Point3::new(big - 2., 0., 0.);
    let control = at(Axis::X, Axis::Z, inner, p)?;
    let shrunken = at(Axis::X * short, Axis::Z, inner, p)?;
    // A competitor between the two equators is farther only in the
    // shrunken frame. It must not dismiss that frame's closer wall.
    let competitor = 1. - 3. / 4096.;
    assert!(control.lo > competitor && control.hi >= 1.);
    assert!(shrunken.mig() < competitor);
    at(
        Axis::X,
        Axis::Z * short,
        Point2::new(0.25, 0.5),
        Point3::new(0., big - 2., 0.),
    )?;

    // A nonzero axial component is invisible in the rounded length but
    // moves the upper meridian towards a query above it.
    let tilt = 8. * f64::EPSILON;
    let x = Axis::new(1., 0., tilt);
    assert_eq!(x.length_squared(), 1.);
    at(
        x,
        Axis::Z,
        Point2::new(0., 0.25),
        Point3::new(big, 0., 2. + big * tilt),
    )?;
    Ok(())
}

#[test]
fn a_tilted_torus_cannot_improve_a_closer_witness() -> Result<(), Error> {
    use scx_num::frame::Sense;
    use scx_surface::Torus;
    let frame = Frame::new(Point3::new(10., -6., 4.), Axis::new(0., 3., 4.), Axis::X)
        .ok_or(Error::Invalid)?;
    let ring = Torus::new(
        frame,
        Length::from_mm(41.),
        Length::from_mm(2.),
        Sense::Forward,
    )
    .map_err(|_| Error::Invalid)?;
    // The query is 16 mm from the tilted axis and 13 mm below the
    // equator. Its distance to the meridian is sqrt(25² + 13²) - 2.
    let p = Point3::new(-6., -13.8, -6.4);
    let gap = support::torus(&ring, p, &mut Budget::unlimited(), &Stop::new())?;
    let d = hypot(25., 13.) - 2.;
    assert!(gap.lo > 18. && gap.lo <= d && d <= gap.hi && gap.hi < 27.);
    Ok(())
}

#[test]
fn a_torus_foot_on_the_first_meridian_cannot_beat_a_nearer_plane() -> Result<(), Error> {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    use scx_surface::Surface;
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let section = Segment::circle(Point2::new(5., 0.), 2., Sense::Forward);
    let disk =
        Region::new(vec![section], Vec::new(), doc.resolution()).map_err(|_| Error::Invalid)?;
    let turn = scx_make::Turn::Partial {
        from: 0.,
        to: core::f64::consts::FRAC_PI_2,
    };
    let ring = scx_make::revolve(&disk, &Frame::WORLD, turn, &mut cx).map_err(|_| Error::Defect)?;
    let frame =
        Frame::new(Point3::new(-1.25, -0.5, -0.5), Axis::Z, Axis::X).ok_or(Error::Invalid)?;
    let block =
        scx_make::block(&frame, [Length::from_mm(1.); 3], &mut cx).map_err(|_| Error::Invalid)?;
    let body = scx_boolean::boolean(
        &ring.body,
        &block.body,
        scx_boolean::BooleanOp::Union,
        &mut cx,
    )
    .map_err(|_| Error::Defect)?
    .body;
    let solid = BrepSolid::metered_only(body)?;
    let wall = solid
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .ok_or(Error::Defect)?;
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    // The inner equator starts at (3,0,0). The box ends at x=-0.25.
    let p = Point3::new(1., 0., 0.);
    let foot = face_uv(&solid.body, wall.id(), p, &mut work, &stop).map_err(query_error)?;
    assert_eq!(foot.side, Some(UvSide::Near));
    assert!(!solid.nearest(p, &mut work, &stop)?.hit.exact);
    assert_eq!(solid.query(p.to_array(), &mut work, &stop)?, 1.25);
    // Closer by only half the coincidence zone is not enough.
    let x = 1.375 - doc.resolution().zone().mm() / 4.;
    assert_eq!(
        solid.query([x, 0., 0.], &mut work, &stop),
        Err(Error::Unknown)
    );
    Ok(())
}

#[test]
fn a_conical_seam_cannot_hide_the_nearer_cap() -> Result<(), Error> {
    use scx_surface::Surface;
    let doc = Document::default();
    let made = scx_make::cone(
        &Frame::WORLD,
        [Length::from_mm(4.), Length::from_mm(3.)],
        Length::from_mm(5.),
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|_| Error::Invalid)?;
    let solid = BrepSolid::metered_only(made.body)?;
    let wall = solid
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .ok_or(Error::Defect)?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let p = Point3::new(0., 0., 2.);
    let foot = face_uv(&solid.body, wall.id(), p, &mut work, &stop).map_err(query_error)?;
    assert_eq!(foot.side, Some(UvSide::Near));
    let mut used = Budget::unlimited();
    assert_eq!(solid.query(p.to_array(), &mut used, &stop)?, -2.);
    let run = |n| solid.query(p.to_array(), &mut Budget::new(n), &stop);
    assert_eq!(run(used.used()), Ok(-2.));
    assert_eq!(run(used.used() - 1), Err(Error::Limit));
    stop.set();
    assert_eq!(run(used.used()), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn the_cone_bound_includes_the_opposite_nappe() -> Result<(), Error> {
    use scx_num::frame::Sense;
    for sign in [-1., 1.] {
        let c = scx_surface::Cone::new(
            Frame::WORLD,
            Length::from_mm(3.),
            sign * core::f64::consts::FRAC_PI_4,
            Sense::Reversed,
        )
        .map_err(|_| Error::Invalid)?;
        let ask = |p| support::cone(&c, p, &mut Budget::unlimited(), &Stop::new());
        let gap = ask(Point3::new(0., 0., -sign))?;
        assert!(gap.mig() <= 4. / hypot(1., c.slope()));
        assert!(gap.mig() > 2.82);
        let reflected = Point3::new(2., 0., 5. / c.slope());
        assert!(ask(reflected)?.mig() < 1e-13);
        assert!(ask(c.pole().point)?.mig() < 1e-13);
    }
    Ok(())
}

#[test]
fn the_cone_bound_accounts_for_a_short_transverse_axis() -> Result<(), Error> {
    use scx_num::{frame::Sense, vector2d::Point2};
    let r = 1_099_511_627_776.; // 2^40
    let x = Axis::X * (1. - 4. * f64::EPSILON);
    let frame = Frame::from_axes(Point3::ORIGIN, x, Axis::Z).map_err(|_| Error::Invalid)?;
    let cone = scx_surface::Cone::new(frame, Length::from_mm(r), 0.01, Sense::Forward)
        .map_err(|_| Error::Invalid)?;
    // A unit x axis would put the closest point almost 1 mm away.
    // The stored axis brings even the base circle closer by 1/1024 mm.
    let p = Point3::new(r - 1., 0., 0.);
    let d = cone.point(Point2::new(0., 0.)).distance(p);
    let gap = support::cone(&cone, p, &mut Budget::new(1), &Stop::new())?;
    assert!(
        gap.is_finite() && gap.mig() > 0.99 && gap.mig() <= d,
        "{gap:?} {d}"
    );
    Ok(())
}

#[test]
fn a_collapsed_cone_rim_attains_the_supporting_apex() -> Result<(), Error> {
    let doc = Document::default();
    let made = scx_make::cone(
        &Frame::WORLD,
        [Length::from_mm(0.), Length::from_mm(3.)],
        Length::from_mm(6.),
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|_| Error::Invalid)?;
    let mut solid = BrepSolid::metered_only(made.body)?;
    let p = Point3::new(0.25, 0., -1.);
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let hit = solid.nearest(p, &mut work, &stop)?.hit;
    assert!(!hit.exact);
    assert_eq!(hit.point, Point3::ORIGIN);
    let foot = face_uv(&solid.body, made.faces.wall, p, &mut work, &stop).map_err(query_error)?;
    assert_eq!(foot.side, Some(UvSide::Near));
    let mut used = Budget::unlimited();
    assert_eq!(
        solid.query(p.to_array(), &mut used, &stop)?,
        p.distance(Point3::ORIGIN)
    );
    assert_eq!(
        solid.query(p.to_array(), &mut Budget::new(used.used() - 1), &stop),
        Err(Error::Limit)
    );
    solid.round_domains.fill(false);
    assert_eq!(
        solid.query(p.to_array(), &mut work, &stop),
        Err(Error::Unknown)
    );
    Ok(())
}
