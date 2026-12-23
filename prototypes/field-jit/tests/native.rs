// Written for solidcorex. Apache-2.0.
#![forbid(unsafe_code)]
use field_jit::{Failure, Native};
use scx_field::{BatchError, Error, Graph, Node};
use scx_field_eval::Evaluator;
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};
use std::{
    path::{Path, PathBuf},
    process::Command,
    sync::OnceLock,
};

fn libs() -> &'static Path {
    static LIBS: OnceLock<PathBuf> = OnceLock::new();
    LIBS.get_or_init(|| {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target");
        let status = Command::new(env!("CARGO"))
            .args([
                "build",
                "--release",
                "--locked",
                "--offline",
                "-p",
                "scx-num",
                "-p",
                "scx-field",
                "--target-dir",
            ])
            .arg(&path)
            .status()
            .unwrap();
        assert!(status.success());
        path.join("release")
    })
}
fn graph(nodes: Vec<Node>) -> Graph {
    Graph {
        root: nodes.len() as u32 - 1,
        nodes,
    }
}
fn parity(g: &Graph, points: &[Point3]) -> Result<(), Failure> {
    let reloaded = Graph::from_bytes(&g.to_bytes()?)?;
    let eval = Evaluator::new(g, None)?;
    let mut native = Native::compile(&reloaded, libs())?;
    assert_eq!(eval.sample_work()?, native.sample_work());
    let stop = Stop::new();
    let mut cpu = Budget::unlimited();
    let mut jit = Budget::unlimited();
    let a = eval
        .batch_with_budget(points, &mut cpu, &stop)
        .map_err(Failure::Field)?;
    let b = native.batch(points, &mut jit, &stop)?;
    assert_eq!(cpu, jit);
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
    Ok(())
}

#[test]
fn frame_sharing_and_trig() -> Result<(), Failure> {
    use Node::*;
    let g = graph(vec![
        X,
        Y,
        Z,
        Sin(0),
        Cos(1),
        Mul(3, 4),
        Add(5, 2),
        Rigid {
            child: 6,
            rotation: [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]],
            translation: [0.1, -0.2, 0.5],
        },
        Difference(6, 7),
        Union(8, 8),
        External { id: 0, revision: 1 },
    ]);
    let g = Graph { root: 9, ..g };
    let points: Vec<_> = (0..8193)
        .map(|i| {
            Point3::new(
                f64::from(i) / 7.,
                f64::from(i % 23) - 11.,
                f64::from(i % 5) - 2.,
            )
        })
        .collect();
    parity(&g, &points)
}

#[test]
fn scaled_primitive_norms() -> Result<(), Failure> {
    let g = graph(vec![
        Node::Box {
            center: [0.; 3],
            half: [1e-200; 3],
        },
        Node::Sphere {
            center: [1e-200; 3],
            radius: 1e-200,
        },
        Node::Intersection(0, 1),
    ]);
    parity(
        &g,
        &[
            Point3::new(1e250, 0., -1e240),
            Point3::new(1e-200, 3e-200, 0.),
            Point3::new(0., 0., 0.),
        ],
    )
}

#[test]
fn hard_failure_and_worker_reuse() -> Result<(), Failure> {
    use Node::*;
    let g = graph(vec![X, Y, Div(0, 1), Constant(-0.), Union(3, 2)]);
    let mut j = Native::compile(&g, libs())?;
    let stop = Stop::new();
    let mut b = Budget::new(100);
    let p = Point3::new(0., 1., 0.);
    let bad = [Point3::new(1., 0., 0.), Point3::new(f64::NAN, 0., 0.)];
    assert!(matches!(
        j.batch(&bad, &mut b, &stop),
        Err(Failure::Field(BatchError::Field(Error::Unknown)))
    ));
    assert_eq!(b.used(), 10);
    assert!(matches!(
        j.batch(&bad[1..], &mut b, &stop),
        Err(Failure::Field(BatchError::Field(Error::Invalid)))
    ));
    assert_eq!(
        j.batch(&[p], &mut b, &stop)?[0].to_bits(),
        (-0f64).to_bits()
    );
    let mut short = Budget::new(9);
    assert!(matches!(
        j.batch(&[p, p], &mut short, &stop),
        Err(Failure::Field(BatchError::Exhausted(_)))
    ));
    assert_eq!(short.used(), 10);
    stop.set();
    assert!(matches!(
        j.batch(&[p], &mut short, &stop),
        Err(Failure::Field(BatchError::Cancelled(_)))
    ));
    assert_eq!(short.used(), 10);
    Ok(())
}

#[test]
fn refusal_precedes_compilation() {
    let missing = Path::new("no-such-libraries");
    for (g, cause) in [
        (
            graph(vec![Node::External { id: 4, revision: 1 }]),
            Error::Unsupported,
        ),
        (graph(vec![Node::Abs(0)]), Error::Invalid),
        (
            graph(
                std::iter::once(Node::X)
                    .chain((0..300).map(Node::Neg))
                    .collect(),
            ),
            Error::Limit,
        ),
    ] {
        assert!(
            matches!(Native::compile(&g,missing),Err(Failure::Field(BatchError::Field(e))) if e==cause)
        );
    }
}
