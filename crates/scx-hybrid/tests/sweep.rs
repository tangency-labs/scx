// Written for solidcorex. Apache-2.0.
//! Swept volume tests for scalar and Boolean fields.
use scx_field::{Error, Field, Graph, Node};
use scx_field_eval::{Evaluator, Interference};
use scx_hybrid::sweep::BallSweep;
use scx_num::{
    budget::{Budget, Stop},
    units::Length,
    vector3d::Point3,
};

fn travel(y: f64, radius: f64) -> Result<BallSweep, Error> {
    BallSweep::new(
        Point3::new(-3., y, 0.),
        Point3::new(3., y, 0.),
        Length::from_mm(radius),
    )
}

fn check(sweep: BallSweep, field: &dyn Field, cells: usize) -> Result<Interference, Error> {
    sweep.against_field(
        field,
        Length::from_mm(0.025),
        cells,
        &mut Budget::new(2_000_000),
        &Stop::new(),
    )
}

#[test]
fn positive_endpoint_samples_can_hide_a_mid_move_collision() -> Result<(), Error> {
    // Multiplication preserves material but changes every nonzero level.
    let graph = Graph {
        nodes: vec![
            Node::Sphere {
                center: [0.; 3],
                radius: 1.,
            },
            Node::Constant(1000.),
            Node::Mul(0, 1),
        ],
        root: 2,
    };
    let field = Evaluator::new(&graph, None)?;
    for x in [-3., 3.] {
        assert!(field.sample([x, 1.125, 0.])? > 0.25);
    }
    // Even the centreline values exceed the ball radius.
    assert!(field.sample([0., 1.125, 0.])? > 0.25);
    assert!(matches!(
        check(travel(1.125, 0.25)?, &field, 100_000)?,
        Interference::Overlap { .. }
    ));
    assert!(matches!(
        check(travel(1.25, 0.25)?, &field, 100_000)?,
        Interference::Indeterminate { .. }
    ));
    assert!(matches!(
        check(travel(1.5, 0.25)?, &field, 100_000)?,
        Interference::Separated { .. }
    ));
    Ok(())
}

#[test]
fn oblique_sweeps_keep_contact_and_reversed_endpoints() -> Result<(), Error> {
    // The travel vector (6,8,0) is perpendicular to (4,-3,0).
    // With combined radius 5, their midpoint placement is tangent.
    for shift in [0., 1_099_511_627_776.] {
        let graph = Graph {
            nodes: vec![Node::Sphere {
                center: [shift, shift, 0.],
                radius: 4.,
            }],
            root: 0,
        };
        let field = Evaluator::new(&graph, None)?;
        for m in [0.875, 1., 1.125] {
            let centre = Point3::new(shift + 4. * m, shift - 3. * m, 0.);
            let a = Point3::new(centre.x - 3., centre.y - 4., 0.);
            let b = Point3::new(centre.x + 3., centre.y + 4., 0.);
            for (from, to) in [(a, b), (b, a)] {
                let path = BallSweep::new(from, to, Length::from_mm(1.))?;
                let result = path.against_field(
                    &field,
                    Length::from_mm(0.125),
                    100_000,
                    &mut Budget::new(2_000_000),
                    &Stop::new(),
                )?;
                match result {
                    Interference::Separated { .. } => assert!(m > 1.),
                    Interference::Overlap { .. } => assert!(m < 1.),
                    Interference::Indeterminate { .. } => assert_eq!(m, 1.),
                }
            }
        }
    }
    Ok(())
}

#[test]
fn a_sweep_can_fit_a_boolean_opening_without_a_distance_metric() -> Result<(), Error> {
    let graph = Graph {
        nodes: vec![
            Node::Box {
                center: [0.; 3],
                half: [1.; 3],
            },
            Node::Box {
                center: [0.; 3],
                half: [2., 0.5, 0.5],
            },
            Node::Difference(0, 1),
        ],
        root: 2,
    };
    let field = Evaluator::new(&graph, None)?;
    assert!(matches!(
        check(travel(0., 0.375)?, &field, 100_000)?,
        Interference::Separated { .. }
    ));
    assert!(matches!(
        check(travel(0., 0.625)?, &field, 100_000)?,
        Interference::Overlap { .. }
    ));
    assert!(matches!(
        check(travel(0., 0.625)?, &field, 1)?,
        Interference::Indeterminate { .. }
    ));
    Ok(())
}

#[test]
fn a_stationary_ball_and_an_unavailable_oracle() -> Result<(), Error> {
    struct Missing;
    impl Field for Missing {
        fn sample(&self, _: [f64; 3]) -> Result<f64, Error> {
            panic!("a point cannot prove separation")
        }
    }
    let p = Point3::new(1., 2., 3.);
    let ball = BallSweep::new(p, p, Length::from_mm(0.25))?;
    assert!(matches!(
        check(ball, &Missing, 128)?,
        Interference::Indeterminate { .. }
    ));
    let run = |stop| {
        ball.against_field(
            &Missing,
            Length::from_mm(0.01),
            128,
            &mut Budget::new(0),
            stop,
        )
    };
    let stop = Stop::new();
    assert_eq!(run(&stop), Err(Error::Limit));
    stop.set();
    assert_eq!(run(&stop), Err(Error::Cancelled));
    for r in [-1., 0., f64::INFINITY, f64::NAN] {
        assert!(matches!(travel(1., r), Err(Error::Invalid)));
    }
    assert!(matches!(travel(f64::NAN, 1.), Err(Error::Invalid)));
    Ok(())
}
