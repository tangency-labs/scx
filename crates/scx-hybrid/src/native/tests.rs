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

#[test]
fn clipped_spherical_wall_cannot_supply_its_missing_pole() -> Result<(), Error> {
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
    let solid = BrepSolid::metered_only(cut.body)?;
    assert!(solid.primitive.is_none());
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    for (z, d) in [(4., -1.), (6., 1.), (7., 2.)] {
        let got = solid.query([4., 4., z], &mut work, &stop)?;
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
        assert!(solid.boundary_minima_checked(Point3::from(p), &hit, &mut budget, &stop)?);
        let cancelled = Stop::new();
        cancelled.set();
        assert_eq!(
            solid.boundary_minima_checked(Point3::from(p), &hit, &mut budget, &cancelled),
            Err(Error::Cancelled)
        );
    }
    // Even without box pruning, a failed pole check on the sphere
    // no longer prevents the cone from using its own meridian.
    assert!(solid.index.is_none());
    solid.boxes = None;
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
fn outside_conic_feet_can_miss_a_closer_arc_point() -> Result<(), Error> {
    use scx_brep::EdgeShape;
    use scx_curve::{Curve, Ellipse, Hyperbola, Parabola};
    use scx_num::{extent1d::Extent1d, frame::Sense};
    let f = Frame::WORLD;
    let sense = Sense::Forward;
    let mm = Length::from_mm;
    let ellipse = Ellipse::new(f, mm(75.), mm(15.), sense).map_err(|_| Error::Invalid)?;
    let parabola = Parabola::new(f, mm(1.), sense).map_err(|_| Error::Invalid)?;
    let hyperbola = Hyperbola::new(f, mm(1.), mm(1.), sense).map_err(|_| Error::Invalid)?;
    for (curve, start, end, middle, p) in [
        (
            Curve::Ellipse(ellipse),
            core::f64::consts::FRAC_PI_2,
            2.3,
            2.,
            Point3::new(-30., -1., 0.),
        ),
        (
            Curve::Parabola(parabola),
            0.75,
            1.25,
            1.,
            Point3::new(3.25, -0.25, 0.),
        ),
        (
            Curve::Hyperbola(hyperbola),
            0.6,
            0.8,
            core::f64::consts::LN_2,
            Point3::new(3.125, -0.375, 0.),
        ),
    ] {
        let interval = Extent1d::new(start, end).ok_or(Error::Invalid)?;
        let d = curve.point(middle).distance(p);
        assert!(d < curve.point(start).distance(p) && d < curve.point(end).distance(p));
        assert!(!covered_edge(&EdgeShape::Curve { curve, interval }, p));
    }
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
            assert!(!solid.nearest(p, &mut work, &stop)?.exact);
            let want = hypot(hypot(x, y) - 2., z);
            let got = solid.query(p.to_array(), &mut work, &stop)?;
            assert!((got - want).abs() < 1e-12, "{major} {p:?} {got} {want}");
        }
    }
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
fn a_tangent_plane_and_half_cylinder_tie_on_their_shared_line() -> Result<(), Error> {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    let doc = Document::default();
    let p = Point2::new;
    let section = Region::new(
        vec![
            Segment::line(p(-2., -1.), p(0., -1.)),
            Segment::arc(p(0., 0.), p(0., -1.), p(0., 1.), Sense::Forward),
            Segment::line(p(0., 1.), p(-2., 1.)),
            Segment::line(p(-2., 1.), p(-2., -1.)),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .map_err(|_| Error::Invalid)?;
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(2.));
    let made = scx_make::extrude(&section, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .map_err(|_| Error::Defect)?;
    let solid = BrepSolid::metered_only(made.body)?;
    let stop = Stop::new();
    let p = Point3::new(0., -0.875, 1.);
    let mut work = Budget::unlimited();
    let initial = solid.nearest(p, &mut work, &stop)?;
    assert!(!initial.exact);
    let wall = solid
        .body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .ok_or(Error::Defect)?;
    let foot = face_uv(&solid.body, wall.id(), p, &mut work, &stop).map_err(query_error)?;
    assert_eq!(foot.side, Some(UvSide::Near));
    let mut work = Budget::unlimited();
    assert_eq!(solid.query(p.to_array(), &mut work, &stop)?, -0.125);
    assert_eq!(
        solid.query(p.to_array(), &mut Budget::new(work.used() - 1), &stop),
        Err(Error::Limit)
    );
    Ok(())
}

#[test]
fn enclosure_excludes_a_distant_torus_but_retains_the_horn_pole() -> Result<(), Error> {
    use scx_num::{extent2d::Extent2d, frame::Sense};
    use scx_surface::{Surface, Torus};
    let r = Length::from_mm(2.);
    let ring = Surface::Torus(
        Torus::new(Frame::WORLD, Length::from_mm(5.), r, Sense::Forward)
            .map_err(|_| Error::Invalid)?,
    );
    let horn =
        Surface::Torus(Torus::horn(Frame::WORLD, r, Sense::Reversed).map_err(|_| Error::Invalid)?);
    let uv = Extent2d::from_bounds(0., 0., 1., 1.).ok_or(Error::Invalid)?;
    let stop = Stop::new();
    let ask = |s, p, d, work: &mut Budget| support::torus_farther(s, uv, p, d, work, &stop);
    let mut work = Budget::unlimited();
    // The ring misses the origin by 3 mm. Its unsplit box contains it.
    assert!(ask(&ring, Point3::ORIGIN, 2., &mut work)?);
    let cost = work.used();
    assert!(cost > 1);
    assert_eq!(
        ask(&ring, Point3::ORIGIN, 2., &mut Budget::new(cost - 1)),
        Err(Error::Limit)
    );
    assert!(!ask(&ring, Point3::ORIGIN, 3., &mut work)?);
    assert!(!ask(&horn, Point3::ORIGIN, 0., &mut work)?);
    assert!(ask(&horn, Point3::new(0., 0., 10.), 6., &mut work)?);
    stop.set();
    assert_eq!(
        ask(&ring, Point3::ORIGIN, 2., &mut work),
        Err(Error::Cancelled)
    );
    Ok(())
}

#[test]
fn a_meridian_endpoint_on_a_trimmed_ring_cannot_beat_a_closer_face() -> Result<(), Error> {
    use scx_num::{extent2d::Extent2d, frame::Sense};
    use scx_surface::{Surface, Torus};
    let ring = Surface::Torus(
        Torus::new(
            Frame::WORLD,
            Length::from_mm(41.),
            Length::from_mm(2.),
            Sense::Forward,
        )
        .map_err(|_| Error::Invalid)?,
    );
    // At longitude 1.5, p faces the meridian centred on (-41,0,0).
    // The whole torus is at least sqrt(25²+13²)-2 away. Its foot
    // lies on this patch's upper boundary in longitude.
    let p = Point3::new(-16., 0., -13.);
    let uv = Extent2d::from_bounds(1., 0.5, 1.5, 0.6875).ok_or(Error::Invalid)?;
    let test = |d| support::torus_farther(&ring, uv, p, d, &mut Budget::unlimited(), &Stop::new());
    assert!(test(18.)?);
    assert!(!test(27.)?);
    Ok(())
}
