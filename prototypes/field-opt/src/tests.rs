// Written for solidcorex. Apache-2.0.
use super::*;
use scx_field::{Error, Field, Graph};
use scx_field_eval::Evaluator;

fn strip() -> Model {
    // Two cells with a fixed left edge and a shared middle edge.
    let mut cells = vec![
        Cell {
            index: 0,
            pad: false,
            dofs: [None, None, Some(0), Some(1), Some(2), Some(3), None, None],
        },
        Cell {
            index: 1,
            pad: false,
            dofs: [None; 8],
        },
    ];
    cells[1].dofs = [
        Some(0),
        Some(1),
        Some(4),
        Some(5),
        Some(6),
        Some(7),
        Some(2),
        Some(3),
    ];
    let mut rhs = vec![[0.; 3]; 8];
    rhs[7] = [-1., -2., -3.];
    Model::new(cells, rhs).unwrap()
}

#[test]
fn compliance_gradient_includes_density_filter() {
    let m = strip();
    let analyze = |x: [f64; 2]| {
        m.analyze(&x, 2.7, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    };
    let x = [0.43, 0.67];
    let (_, _, dc) = analyze(x);
    for i in 0..2 {
        let mut a = x;
        let mut b = x;
        a[i] -= 1e-5;
        b[i] += 1e-5;
        let derivative = (analyze(b).1 - analyze(a).1) / 2e-5;
        assert!(dc[i] > 0. && (derivative + dc[i]).abs() < 1e-7 * dc[i]);
    }
}

#[test]
fn limits_and_singular_fixture() {
    let mut m = strip();
    let mut budget = Budget::new(1);
    let stop = Stop::new();
    assert!(matches!(
        m.solve(0, &mut budget, &stop),
        Err(Failure::Fixture)
    ));
    assert!(matches!(
        m.solve(101, &mut budget, &stop),
        Err(Failure::Fixture)
    ));
    assert!(matches!(
        m.solve(1, &mut budget, &stop),
        Err(Failure::Budget)
    ));
    stop.set();
    assert!(matches!(
        m.solve(1, &mut budget, &stop),
        Err(Failure::Cancelled)
    ));
    m.rhs.push([0.; 3]);
    assert!(matches!(
        m.solve(1, &mut Budget::unlimited(), &Stop::new()),
        Err(Failure::Solve(_))
    ));
}

#[test]
fn graph_and_grid_reject_incomplete_or_extra_density_samples() {
    let mut state = strip()
        .solve(1, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .remove(0);
    let n = WIDTH * HEIGHT;
    for len in [0, n - WIDTH, n - 1, n + 1, n + WIDTH] {
        state.density.resize(len, 0.);
        let bytes: Vec<_> = state.density.iter().flat_map(|v| v.to_le_bytes()).collect();
        assert!(
            matches!(
                grid::Grid::from_asset(1, WIDTH, HEIGHT, &bytes),
                Err(Error::Invalid)
            ),
            "grid accepted {len} samples"
        );
        assert!(
            matches!(state.graph(), Err(Error::Invalid)),
            "graph accepted {len} samples"
        );
    }
}

#[test]
fn graph_interpolates_centers_and_trims_slab() {
    let mut state = strip()
        .solve(1, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .remove(0);
    state.density[0] = 1.;
    state.density[1] = 0.25;
    let bytes = state.graph().unwrap().to_bytes().unwrap();
    let g = Graph::from_bytes(&bytes).unwrap();
    let e = Evaluator::new(&g, None).unwrap();
    for (point, expected) in [
        ([0.5, 0.5, 3.], -0.5),
        ([1., 0.5, 3.], -0.125),
        ([1.5, 0.5, 3.], 0.25),
        ([0.5, 0.5, 7.], 1.),
        ([0.5, 0.5, -1.], 1.),
    ] {
        assert_eq!(e.sample(point).unwrap(), expected);
    }
}

#[test]
#[ignore = "100 full solves, use a release build"]
fn reference() {
    let model = idler().unwrap();
    assert_eq!(model.cells.len(), 6094);
    let states = model
        .solve(100, &mut Budget::new(50_000_000_000), &Stop::new())
        .unwrap();
    assert!((states[0].compliance - 0.42758835644).abs() < 1e-8);
    for s in &states[1..] {
        assert!((s.mean - TARGET).abs() < 1e-8);
    }
    let s = &states[99];
    assert!((s.compliance - 0.20721103000).abs() < 1e-8);
    let g = Graph::from_bytes(&s.graph().unwrap().to_bytes().unwrap()).unwrap();
    let e = Evaluator::new(&g, None).unwrap();
    let bytes: Vec<_> = s.density.iter().flat_map(|v| v.to_le_bytes()).collect();
    let grid = grid::Grid::decode((1, 100), WIDTH, HEIGHT, &bytes).unwrap();
    let reference = external_plate(1, 100).unwrap();
    let compact = Evaluator::new(&reference, Some(&grid)).unwrap();
    for i in (0..WIDTH * HEIGHT).step_by(37) {
        let p = [(i % WIDTH) as f64 + 0.5, (i / WIDTH) as f64 + 0.5, 3.];
        assert!((e.sample(p).unwrap() - (0.5 - s.density[i])).abs() < 1e-12);
        for q in [p, [p[0] + 0.13, p[1] - 0.23, 3.]] {
            assert_eq!(
                e.sample(q).unwrap().to_bits(),
                compact.sample(q).unwrap().to_bits()
            );
        }
    }
}
