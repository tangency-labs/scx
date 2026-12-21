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
fn upper_estimate_from_conical_wall_has_no_signed_distance() -> Result<(), Error> {
    let made = scx_make::cone(
        &Frame::WORLD,
        [Length::from_mm(3.), Length::from_mm(2.)],
        Length::from_mm(7.),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let src = BrepSolid::new(made.body, 100_000)?;
    let p = [0., 1., 8.];
    let hit = src.closest(Point3::from(p))?;
    assert!(!hit.exact);
    assert!((hit.distance.mm() - 1.).abs() < 1e-12);
    assert_eq!(src.signed_distance(p), Err(Error::Unknown));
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

mod work;
