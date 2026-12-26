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
    assert_eq!(src.normal([4., 0., 2.]), Err(Error::Unsupported));
    let range = src.distance_range(Aabb {
        min: [-1., -1., 1.],
        max: [1., 1., 2.],
    })?;
    assert!(range.lo < 0. && range.hi > 0.);
    Ok(())
}

mod indexed;
mod pruned;
mod seat;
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
fn ring_shortcut_excludes_a_horn() -> Result<(), Error> {
    use scx_num::frame::Sense;
    use scx_surface::{Surface, Torus};
    let r = Length::from_mm(2.);
    let horn = Torus::horn(Frame::WORLD, r, Sense::Forward).map_err(|_| Error::Invalid)?;
    let ring = Torus::new(Frame::WORLD, Length::from_mm(5.), r, Sense::Forward)
        .map_err(|_| Error::Invalid)?;
    assert!(round_support(&Surface::Torus(ring)));
    assert!(!round_support(&Surface::Torus(horn)));
    Ok(())
}

#[test]
fn removed_azimuth_on_a_quarter_ball_and_a_quarter_ring() -> Result<(), Error> {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    use scx_surface::Surface;
    let doc = Document::default();
    let pt = Point2::new;
    for major in [0., 5.] {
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
                Surface::Torus(_) => major == 5.,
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
