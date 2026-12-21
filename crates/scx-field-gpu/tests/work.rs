// Written for solidcorex.
//! Compare independently compiled plans on a DAG with repeated placements.
use scx_field::{Error, Graph, Node};
use scx_field_eval::Evaluator;
use scx_field_gpu::compile_with_work;

#[test]
fn identical_cost_for_shared_and_instanced_expressions() -> Result<(), Error> {
    let place = |child, x| Node::Rigid {
        child,
        translation: [x, 0., 0.],
        rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    };
    let mut graph = Graph {
        nodes: vec![
            Node::X,
            Node::Mul(0, 0),
            place(1, 1.),
            place(1, 2.),
            Node::Union(2, 3),
            Node::Add(4, 4),
            place(5, 3.),
            Node::Sub(6, 5),
            Node::Z,
        ],
        root: 0,
    };
    for (root, units) in (0..).zip([1, 2, 3, 3, 7, 8, 9, 18, 1]) {
        graph.root = root;
        let cpu = Evaluator::new(&graph, None)?.sample_work()?;
        let (shader, gpu) = compile_with_work(&graph)?;
        assert_eq!(cpu.units(), units);
        assert_eq!(cpu, gpu);
        assert!(shader.starts_with(&format!("// scx-work-per-point: {units}\n")));
    }
    Ok(())
}
