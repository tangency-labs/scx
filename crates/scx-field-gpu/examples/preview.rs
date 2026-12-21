// Written for solidcorex.
//! Emit a test shader covering every supported node kind.
use scx_field::{
    Graph,
    Node::{Box, Difference, Intersection, Rigid, Sphere, Union},
};
fn main() -> Result<(), scx_field::Error> {
    let mode = std::env::args().nth(1);
    let g = if mode.as_deref() == Some("--graph") {
        use std::io::Read;
        let mut bytes = Vec::new();
        std::io::stdin()
            .take(8 << 20)
            .read_to_end(&mut bytes)
            .map_err(|_| scx_field::Error::Invalid)?;
        Graph::from_bytes(&bytes)?
    } else if mode.as_deref() == Some("--scalar") {
        use scx_field::Node::{Abs, Add, Constant, Cos, Div, Mul, Neg, Sin, Sqrt, Sub, X, Y, Z};
        // min(sqrt(x) / y + sin(z) * cos(z) - abs(-z) + y*y, 2)
        Graph {
            nodes: vec![
                X,
                Y,
                Z,
                Sqrt(0),
                Div(3, 1),
                Sin(2),
                Cos(2),
                Mul(5, 6),
                Add(4, 7),
                Neg(2),
                Abs(9),
                Sub(8, 10),
                Constant(2.0),
                Mul(1, 1),
                Add(11, 13),
                Union(14, 12),
            ],
            root: 15,
        }
    } else if mode.as_deref() == Some("--range") {
        Graph {
            nodes: vec![Sphere {
                center: [0.; 3],
                radius: 1e-30,
            }],
            root: 0,
        }
    } else if mode.as_deref() == Some("--bench") {
        // Keep identical to scx-field-eval/examples/bench.rs.
        Graph {
            nodes: vec![
                Box {
                    center: [0.; 3],
                    half: [12.; 3],
                },
                Sphere {
                    center: [10.; 3],
                    radius: 8.,
                },
                Difference(0, 1),
            ],
            root: 2,
        }
    } else {
        Graph {
            nodes: vec![
                Sphere {
                    center: [0.; 3],
                    radius: 1.0,
                },
                Box {
                    center: [0.25, 0., 0.],
                    half: [2., 1., 1.],
                },
                Rigid {
                    child: 1,
                    rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
                    translation: [2., 0., 0.],
                },
                Union(0, 2),
                Sphere {
                    center: [2., 0., 0.],
                    radius: 0.5,
                },
                Difference(3, 4),
                Sphere {
                    center: [0.; 3],
                    radius: 3.,
                },
                Intersection(5, 6),
            ],
            root: 7,
        }
    };
    print!("{}", scx_field_gpu::compile(&g)?);
    Ok(())
}
