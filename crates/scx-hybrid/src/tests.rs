// Written for solidcorex.
use super::*;

#[test]
fn centered_motor_with_clearance_and_rebind() -> Result<(), Error> {
    let mut reg = Registry::new();
    let c = Cylinder::new([2., 3., 4.], 10., 20.)?;
    reg.insert(1, 1, c, 0.25)?;
    let f = reg.resolve(1, 1)?;
    assert_eq!(f.sample([12.25, 3., 4.])?, 0.);
    assert_eq!(f.sample([2., 3., 24.25])?, 0.);
    assert_eq!(f.sample([2., 3., 4.])?, -10.25);
    assert_eq!(f.sample([-10., 3., 4.])?, 1.75);
    assert_eq!(f.sample([15., 3., 28.])?, 4.75);
    assert_eq!(f.gradient([12.25, 3., 4.])?, [1., 0., 0.]);
    assert_eq!(f.gradient([2., 3., 24.25])?, [0., 0., 1.]);
    assert_eq!(f.gradient([12., 3., 24.]), Err(Error::Unknown));
    assert_eq!(reg.insert(1, 1, c, 0.26), Err(Error::Invalid));
    reg.insert(1, 2, c, 0.26)?;
    assert!(matches!(reg.resolve(1, 1), Err(Error::Missing)));
    assert!(reg.resolve(1, 2)?.sample([12.25, 3., 4.])? < 0.);
    Ok(())
}

#[test]
fn conservative_cells_include_interior_extremum() -> Result<(), Error> {
    let mut reg = Registry::new();
    reg.insert(1, 1, Cylinder::new([0.; 3], 10., 20.)?, 0.25)?;
    let f = reg.resolve(1, 1)?;
    let b = Aabb {
        min: [-15., -11., -22.],
        max: [12., 15., 23.],
    };
    let range = f.bounds(b)?;
    for x in -15..=12 {
        for y in -11..=15 {
            for z in -22..=23 {
                let d = f.sample([f64::from(x), f64::from(y), f64::from(z)])?;
                assert!(range.lo <= d && d <= range.hi);
            }
        }
    }
    assert!(range.lo <= -10.25 && range.hi > 0.);
    assert!(
        f.bounds(Aabb {
            min: [11., 0., 0.],
            max: [20.; 3]
        })?
        .lo > 0.
    );
    assert!(
        f.bounds(Aabb {
            min: [-1.; 3],
            max: [1.; 3]
        })?
        .hi < 0.
    );
    assert_eq!(f.sample([f64::NAN; 3]), Err(Error::Invalid));
    Ok(())
}

struct FacetProbe {
    sample: Vec3,
    distance: f64,
    error: f64,
}
impl NativeSolid for FacetProbe {
    fn signed_distance(&self, _: Vec3) -> Result<f64, Error> {
        Err(Error::Unknown)
    }
    fn distance_range(&self, b: Aabb) -> Result<Interval, Error> {
        if b.min != self.sample || b.max != self.sample {
            return Err(Error::Unsupported);
        }
        Ok(Interval {
            lo: self.distance - self.error,
            hi: self.distance + self.error,
        })
    }
}

#[test]
fn inscribed_prism_can_misclassify_near_clearance() -> Result<(), Error> {
    // Midway across a facet the regular inscribed prism's apothem
    // is r cos(pi/n). The geometric discrepancy is the sagitta.
    let mut reg = Registry::new();
    reg.insert(1, 1, Cylinder::new([0.; 3], 10., 20.)?, 0.25)?;
    let p = [0., 10.21, 0.];
    let frame = scx_num::frame::Frame::WORLD;
    let made = scx_make::cylinder(
        &frame,
        scx_num::units::Length::from_mm(10.),
        scx_num::units::Length::from_mm(40.),
        &mut scx_brep::op::PlainCx::new().cx(&scx_brep::Document::default()),
    )
    .map_err(|_| Error::Invalid)?;
    let native = native::BrepSolid::new(made.body, 100_000)?;
    // Translate from the centered fixture into the B-rep's base frame.
    let actual = native.signed_distance([p[0], p[1], p[2] + 20.])? - 0.25;
    let d = reg.resolve(1, 1)?.sample(p)?;
    let apothem = 10. * (0.5 + 0.25 * (2.0 + 2.0f64.sqrt()).sqrt()).sqrt();
    assert!((d - actual).abs() < 1e-12);
    let mesh = p[1] - apothem - 0.25;
    let error = 10. - apothem;
    assert!(d < 0. && mesh > 0.);
    assert!(mesh - error <= 0. && mesh + error >= 0.);
    // The circumscribed uncertainty overlaps zero. No clearance decision
    // may be made from that one mesh measurement.
    reg.insert(
        2,
        1,
        FacetProbe {
            sample: p,
            distance: mesh + 0.25,
            error: error + 1e-12,
        },
        0.25,
    )?;
    assert_eq!(reg.inside_keepout(1, 1, p), Ok(true));
    assert_eq!(reg.inside_keepout(2, 1, p), Err(Error::Unknown));
    assert_eq!(
        reg.inside_keepout(1, 1, [10.25, 0., 0.]),
        Err(Error::Unknown)
    );
    assert_eq!(reg.inside_keepout(1, 1, [10.26, 0., 0.]), Ok(false));
    Ok(())
}

#[test]
fn open_source_cannot_be_used_for_occupancy() -> Result<(), Error> {
    struct Sheet;
    impl NativeSolid for Sheet {
        fn signed_distance(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Unsupported)
        }
    }
    let mut reg = Registry::new();
    reg.insert(2, 1, Sheet, 0.0)?;
    assert_eq!(reg.resolve(2, 1)?.sample([0.; 3]), Err(Error::Unsupported));
    assert_eq!(reg.insert(2, 2, Sheet, -1.), Err(Error::Invalid));
    Ok(())
}

#[test]
fn subnormal_radial_direction_is_still_unit_length() -> Result<(), Error> {
    let tiny = f64::from_bits(1);
    let cylinder = Cylinder::new([0.; 3], 1., 3.)?;
    let [x, y, z] = cylinder.normal([tiny, tiny, 0.])?;
    assert_eq!(x, y);
    assert_eq!(z, 0.);
    assert!((hypot(x, y) - 1.).abs() <= f64::EPSILON);
    Ok(())
}
