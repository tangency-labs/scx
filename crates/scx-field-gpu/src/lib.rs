// Written for solidcorex.
//! WGSL point sampling for preview. Results are estimates, never certificates.
//! Host applications own device selection and dispatch. See README.md.
#![forbid(unsafe_code)]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]
use scx_field::{Error, Graph, Node, SampleWork, Vec3};
use std::collections::BTreeSet;
use std::fmt::Write;

// Each node emits a function. Bound both the number of functions and the cost
// of *inlining* a shared subtree repeatedly in a shader compiler.
const MAX_NODES: usize = 256;
const MAX_VISITS: usize = 2048;
/// Number of sample lanes per compute workgroup along X.
pub const WORKGROUP_SIZE: u32 = 64;

fn scalar(x: f64) -> Result<String, Error> {
    let y = x as f32;
    if x == 0.0 {
        return Ok("0.0f".into());
    }
    if !y.is_normal() {
        return Err(Error::Unsupported);
    }
    Ok(format!("{y:.9e}f"))
}
fn vec3([x, y, z]: Vec3) -> Result<String, Error> {
    Ok(format!(
        "vec3<f32>({}, {}, {})",
        scalar(x)?,
        scalar(y)?,
        scalar(z)?
    ))
}

/// Produces a standalone shader with direct and queued compute entry points.
/// Returns an error before dispatch for unsupported graphs.
pub fn compile(graph: &Graph) -> Result<String, Error> {
    compile_with_work(graph).map(|(source, _)| source)
}

/// Return WGSL and the logical work per point for host-side batch admission.
/// Raw shader invocations have no access to the caller's budget.
pub fn compile_with_work(graph: &Graph) -> Result<(String, SampleWork), Error> {
    if graph.nodes.len() > MAX_NODES {
        return Err(Error::Limit);
    }
    graph.validate()?;
    let mut out = String::from(include_str!("preview.wgsl"));
    let mut costs = Vec::<usize>::new();
    for (id, node) in graph.nodes.iter().enumerate() {
        let read = |key: &u32| costs.get(*key as usize).copied().ok_or(Error::Invalid);
        let (cost, expr) = match node {
            Node::X => (1, "return p.x;".into()),
            Node::Y => (1, "return p.y;".into()),
            Node::Z => (1, "return p.z;".into()),
            Node::Constant(x) => (1, format!("return {};", scalar(*x)?)),
            Node::Add(a, b) | Node::Sub(a, b) | Node::Mul(a, b) | Node::Div(a, b) => {
                let lhs = format!("field_{a}(p)");
                let rhs = format!("field_{b}(p)");
                let value = match node {
                    Node::Add(..) => format!("checked_add({lhs}, {rhs})"),
                    Node::Sub(..) => format!("checked_add({lhs}, -{rhs})"),
                    Node::Mul(..) => format!("checked_mul({lhs}, {rhs})"),
                    _ => format!("checked_div({lhs}, {rhs})"),
                };
                (1 + read(a)? + read(b)?, format!("return {value};"))
            }
            Node::Neg(a) | Node::Abs(a) | Node::Sqrt(a) | Node::Sin(a) | Node::Cos(a) => {
                let arg = format!("field_{a}(p)");
                let value = match node {
                    Node::Neg(..) => format!("-{arg}"),
                    Node::Abs(..) => format!("abs({arg})"),
                    Node::Sqrt(..) => format!("checked_sqrt({arg})"),
                    Node::Sin(..) => format!("sin(trig_argument({arg}))"),
                    _ => format!("cos(trig_argument({arg}))"),
                };
                (1 + read(a)?, format!("return {value};"))
            }
            Node::Sphere { center, radius } => (
                1,
                format!(
                    "return scaled_length(p - {}) - {};",
                    vec3(*center)?,
                    scalar(*radius)?
                ),
            ),
            Node::Box { center, half } => (
                1,
                format!(
                    "let q = abs(p - {}) - {};
    return scaled_length(max(q, vec3<f32>(0.0))) + min(max(q.x, max(q.y, q.z)), 0.0);",
                    vec3(*center)?,
                    vec3(*half)?
                ),
            ),
            Node::Union(a, b) | Node::Intersection(a, b) | Node::Difference(a, b) => {
                let op = if matches!(node, Node::Union(..)) {
                    "min"
                } else {
                    "max"
                };
                let sign = if matches!(node, Node::Difference(..)) {
                    "-"
                } else {
                    ""
                };
                (
                    1 + read(a)? + read(b)?,
                    format!("return {op}(field_{a}(p), {sign}field_{b}(p));"),
                )
            }
            Node::Rigid {
                child,
                rotation: [x, y, z],
                translation,
            } => {
                // WGSL matrix constructors take columns. Feeding the three
                // stored rows directly forms the transpose pullback.
                (
                    1 + read(child)?,
                    format!(
                        "let inv = mat3x3<f32>({}, {}, {});
    return field_{child}(inv * (p - {}));",
                        vec3(*x)?,
                        vec3(*y)?,
                        vec3(*z)?,
                        vec3(*translation)?
                    ),
                )
            }
            Node::External { .. } => return Err(Error::Unsupported),
        };
        if cost > MAX_VISITS {
            return Err(Error::Limit);
        }
        costs.push(cost);
        writeln!(out, "fn field_{id}(p: vec3<f32>) -> f32 {{\n    {expr}\n}}")
            .map_err(|_| Error::Limit)?;
    }
    writeln!(
        out,
        "@group(0) @binding(0) var<storage, read> points: array<vec4<f32>>;
@group(0) @binding(1) var<storage, read_write> samples: array<u32>;
fn evaluate_point(i: u32) {{
    if (i >= arrayLength(&points) || i >= arrayLength(&samples)) {{ return; }}
    let value = field_{}(points[i].xyz);
    samples[i] = select(bitcast<u32>(value), 0x7fc00000u, invalid_sample);
}}
@compute @workgroup_size({WORKGROUP_SIZE})
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {{
    evaluate_point(gid.x);
}}",
        graph.root
    )
    .map_err(|_| Error::Limit)?;
    let work = sample_work(graph)?;
    out.insert_str(0, &format!("// scx-work-per-point: {}\n", work.units()));
    writeln!(out, "const work_per_point: u32 = {}u;", work.units()).map_err(|_| Error::Limit)?;
    out.push_str(include_str!("queue.wgsl"));
    Ok((out, work))
}

// Run after the expansion check, so this walk visits at most MAX_VISITS
// entries, even with a DAG of deeply nested instances. The CPU tape
// shares a node within one frame and starts a new frame at each placement.
fn sample_work(graph: &Graph) -> Result<SampleWork, Error> {
    let mut seen = BTreeSet::new();
    let mut stack = vec![(graph.root, 0)];
    while let Some((id, frame)) = stack.pop() {
        if !seen.insert((id, frame)) {
            continue;
        }
        match *graph.nodes.get(id as usize).ok_or(Error::Invalid)? {
            Node::Rigid { child, .. } => stack.push((child, seen.len())),
            Node::Add(a, b)
            | Node::Sub(a, b)
            | Node::Mul(a, b)
            | Node::Div(a, b)
            | Node::Union(a, b)
            | Node::Intersection(a, b)
            | Node::Difference(a, b) => {
                stack.extend([(a, frame), (b, frame)]);
            }
            Node::Neg(a) | Node::Abs(a) | Node::Sqrt(a) | Node::Sin(a) | Node::Cos(a) => {
                stack.push((a, frame));
            }
            Node::X
            | Node::Y
            | Node::Z
            | Node::Sphere { .. }
            | Node::Box { .. }
            | Node::Constant(_) => {}
            Node::External { .. } => return Err(Error::Unsupported),
        }
    }
    SampleWork::new(u32::try_from(seen.len()).map_err(|_| Error::Limit)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sphere(radius: f64) -> Node {
        Node::Sphere {
            center: [0.; 3],
            radius,
        }
    }
    #[test]
    fn source_is_repeatable_and_checks_the_dispatch_tail() -> Result<(), Error> {
        let g = Graph {
            nodes: vec![sphere(1.0), sphere(0.5), Node::Difference(0, 1)],
            root: 2,
        };
        let s = compile(&g)?;
        assert_eq!(s, compile(&g)?);
        assert!(s.contains("max(field_0(p), -field_1(p))"));
        assert!(s.contains("arrayLength(&points)"));
        assert!(s.contains("arrayLength(&samples)"));
        assert!(s.contains("const work_per_point: u32 = 3u;"));
        assert!(s.contains("fn reserve()"));
        assert!(s.contains("fn queued("));
        Ok(())
    }
    #[test]
    fn charge_reachable_nodes_once_per_frame() -> Result<(), Error> {
        let instance = |x| Node::Rigid {
            child: 1,
            rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            translation: [x, 0., 0.],
        };
        let (shader, work) = compile_with_work(&Graph {
            nodes: vec![
                Node::X,
                Node::Mul(0, 0),
                instance(0.),
                instance(2.),
                Node::Add(2, 2),
                Node::Add(4, 3),
                Node::Y,
            ],
            root: 5,
        })?;
        // Two adds, two placements, two copies each of X and Mul.
        assert_eq!(work.units(), 8);
        assert!(shader.starts_with("// scx-work-per-point: 8\n"));
        Ok(())
    }

    #[test]
    fn extreme_normal_radii_use_scaled_norms() -> Result<(), Error> {
        for radius in [1e-30, 1e25] {
            let shader = compile(&Graph {
                nodes: vec![sphere(radius)],
                root: 0,
            })?;
            assert!(shader.contains("return scaled_length(p -"));
            assert!(shader.contains("length(v / scale)"));
        }
        Ok(())
    }
    #[test]
    fn scalar_guards_survive_boolean_composition() -> Result<(), Error> {
        use Node::{Constant, Div, Sqrt, Union, X, Y};
        let shader = compile(&Graph {
            nodes: vec![X, Y, Div(0, 1), Sqrt(2), Constant(-1.), Union(3, 4)],
            root: 5,
        })?;
        assert!(shader.contains("checked_div(field_0(p), field_1(p))"));
        assert!(shader.contains("checked_sqrt(field_2(p))"));
        assert!(shader.contains("0x7fc00000u, invalid_sample"));
        Ok(())
    }
    #[test]
    fn unsupported_inputs_fail_before_dispatch() {
        for n in [
            Node::Constant(1e80),
            sphere(1e80),
            sphere(1e-80),
            Node::External {
                id: 42,
                revision: 1,
            },
        ] {
            assert!(matches!(
                compile(&Graph {
                    nodes: vec![n],
                    root: 0
                }),
                Err(Error::Unsupported)
            ));
        }
        assert!(
            compile(&Graph {
                nodes: vec![Node::Union(0, 0)],
                root: 0
            })
            .is_err()
        );
    }
    #[test]
    fn repeated_shared_subtrees_are_bounded() {
        let mut nodes = vec![sphere(1.)];
        for k in 0..12 {
            nodes.push(Node::Union(k, k));
        }
        assert!(matches!(
            compile(&Graph { nodes, root: 12 }),
            Err(Error::Limit)
        ));
    }
}
