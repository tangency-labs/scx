// Written for solidcorex.
use super::*;
use scx_field::{Interval, Sphere};
use scx_num::{
    budget::{Budget, Stop},
    error::ErrorKind,
};

const DOMAIN: Aabb = Aabb {
    min: [-1.5; 3],
    max: [1.5; 3],
};
const SETTINGS: Settings = Settings {
    tolerance: 0.36,
    max_cells: 10_000,
};
const BALL: Sphere = Sphere {
    center: [0.; 3],
    radius: 1.,
};

#[test]
fn same_geometry_and_cutoff_through_coverage() -> Result<(), MeshError> {
    let stop = Stop::new();
    let legacy = mesh_with_bounds(&BALL, DOMAIN, SETTINGS)?;
    let mut budget = Budget::unlimited();
    let measured = mesh_with_bounds_and_budget(&BALL, DOMAIN, SETTINGS, &mut budget, &stop)?;
    assert_eq!(measured.mesh().vertices, legacy.mesh().vertices);
    assert_eq!(measured.mesh().triangles, legacy.mesh().triangles);
    assert_eq!(
        measured.mesh_to_surface_bound(),
        legacy.mesh_to_surface_bound()
    );
    assert_eq!(
        measured.surface_to_mesh_bound(),
        legacy.surface_to_mesh_bound()
    );
    let mut exact = Budget::new(budget.used());
    mesh_with_bounds_and_budget(&BALL, DOMAIN, SETTINGS, &mut exact, &stop)?;
    assert_eq!(exact.remaining(), 0);
    let mut short = Budget::new(budget.used() - 1);
    assert!(matches!(
        mesh_with_bounds_and_budget(&BALL, DOMAIN, SETTINGS, &mut short, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    assert_eq!(short.used(), budget.used());
    Ok(())
}

#[test]
fn exhaustion_reaches_nested_queries() {
    let stop = Stop::new();
    // A single cell with equal corner signs. Visiting the root, its bound
    // and eight samples use ten units. The first extra split takes the
    // eleventh unit and its provider bound must fail on unit twelve.
    let settings = Settings {
        tolerance: 6.,
        max_cells: 1,
    };
    let mut budget = Budget::new(11);
    assert!(matches!(
        mesh_refined_with_budget(&BALL, DOMAIN, settings, 2, &mut budget, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    assert_eq!(budget.used(), 12);
}

#[test]
fn cancelled_at_entry_and_during_last_bound() {
    struct Interrupt;
    impl Field for Interrupt {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn bounds_with(&self, _: Aabb, _: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
            stop.set();
            Ok(Interval { lo: 1., hi: 2. })
        }
    }
    let mut budget = Budget::new(1);
    let stop = Stop::new();
    for _ in 0..2 {
        assert!(matches!(
            mesh_with_budget(&Interrupt, DOMAIN, SETTINGS, &mut budget, &stop),
            Err(MeshError::Field(Error::Cancelled))
        ));
        assert_eq!(budget.used(), 1);
    }
}

#[test]
fn hard_gradient_failures_never_select_centroid() {
    struct Broken(Error);
    impl Field for Broken {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Invalid)
        }
        fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            BALL.sample_with(p, budget, stop)
        }
        fn gradient_with(&self, _: Vec3, _: &mut Budget, _: &Stop) -> Result<Vec3, Error> {
            Err(self.0)
        }
    }
    for error in [
        Error::Cancelled,
        Error::Defect,
        Error::Limit,
        Error::Refused,
        Error::Missing,
    ] {
        let result = mesh_with_budget(
            &Broken(error),
            DOMAIN,
            SETTINGS,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(matches!(result, Err(MeshError::Field(e)) if e == error));
    }
    assert_eq!(
        MeshError::Field(Error::Cancelled).kind(),
        ErrorKind::Cancelled
    );
    assert_eq!(MeshError::Field(Error::Defect).kind(), ErrorKind::Defect);
}

#[test]
fn sheet_axis_stop_overrides_uncertainty_and_preserves_hard_errors() {
    struct Plane(Result<bool, Error>);
    impl Field for Plane {
        fn sample(&self, [_, _, z]: Vec3) -> Result<f64, Error> {
            Ok(z)
        }
        fn bounds_with(
            &self,
            cell: Aabb,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<Interval, Error> {
            scx_field::charge(budget, stop, 1)?;
            Ok(Interval {
                lo: cell.min[2],
                hi: cell.max[2],
            })
        }
        fn axis_regular_with(
            &self,
            _: Aabb,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, Error> {
            scx_field::charge(budget, stop, 1)?;
            stop.set();
            self.0
        }
    }
    // Thin enough that the two endpoint signs already bracket each root.
    let domain = Aabb {
        min: [-1., -1., -0.0001],
        max: [1., 1., 0.0001],
    };
    for (result, expected) in [
        (Err(Error::Unknown), Error::Cancelled),
        (Err(Error::Unsupported), Error::Cancelled),
        (Ok(false), Error::Cancelled),
        (Ok(true), Error::Cancelled),
        (Err(Error::Defect), Error::Defect),
        (Err(Error::Limit), Error::Limit),
    ] {
        // Two refinements, 18 endpoint queries at two units each, one
        // cell visit and one regularity query. The final poll costs zero.
        let mut budget = Budget::new(40);
        let sheet = sheet::height_sheet(&Plane(result), domain, 1., 4, &mut budget, &Stop::new());
        assert_eq!(sheet.err(), Some(expected), "axis result {result:?}");
        assert_eq!(budget.used(), 40);
    }
}
