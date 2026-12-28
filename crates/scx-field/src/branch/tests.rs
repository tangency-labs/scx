// Written for solidcorex.
use super::*;

fn compile(g: &Graph) -> Result<Supports, Error> {
    lower(g, &mut Budget::unlimited(), &Stop::new())
}

#[test]
fn one_comparison_in_both_directions() -> Result<(), Error> {
    let g = Graph {
        nodes: vec![
            Node::X,
            Node::Y,
            Node::Sub(0, 1),
            Node::Sub(1, 0),
            Node::Intersection(2, 3),
        ],
        root: 4,
    };
    let s = compile(&g)?;
    assert_eq!(s.fields.len(), 2);
    assert_eq!(
        s.fields.first().ok_or(Error::Defect)?.nodes,
        vec![Node::X, Node::Y, Node::Sub(0, 1)]
    );
    assert_eq!(
        s.fields.last().ok_or(Error::Defect)?.nodes,
        vec![Node::Constant(-1.)]
    );
    assert_eq!(
        s.program,
        [
            Op::Field(0),
            Op::Field(1),
            Op::Field(0),
            Op::Difference,
            Op::Intersection
        ]
    );
    Ok(())
}

#[test]
fn boxes_share_coincident_planes_but_keep_distance_in_arithmetic() -> Result<(), Error> {
    let mut g = Graph {
        nodes: vec![
            Node::Box {
                center: [0.; 3],
                half: [1.; 3],
            },
            Node::Box {
                center: [1., 0., 0.],
                half: [1.; 3],
            },
            Node::Union(0, 1),
            Node::Constant(0.5),
            Node::Sub(2, 3),
        ],
        root: 2,
    };
    let s = compile(&g)?;
    assert_eq!(s.fields.len(), 8);
    assert_eq!(s.program.len(), 23);
    g.root = 4;
    let s = compile(&g)?;
    assert_eq!(s.fields.len(), 2);
    assert!(
        s.fields
            .iter()
            .all(|f| matches!(f.nodes.first(), Some(Node::Box { .. })))
    );
    Ok(())
}

#[test]
fn no_distributivity_through_unknown_sign_or_domain() -> Result<(), Error> {
    let mut g = Graph {
        nodes: vec![
            Node::X,
            Node::Y,
            Node::Intersection(0, 1),
            Node::Z,
            Node::Mul(2, 3),
            Node::Div(3, 2),
            Node::Sqrt(2),
            Node::Cos(2),
        ],
        root: 4,
    };
    for id in 4..=7 {
        g.root = id;
        let s = compile(&g)?;
        assert_eq!(s.program, [Op::Field(0)]);
        assert!(
            s.fields
                .first()
                .ok_or(Error::Defect)?
                .nodes
                .contains(&Node::Intersection(0, 1))
        );
    }
    Ok(())
}

#[test]
fn original_graph_is_checked_but_only_reachable_bindings_survive() -> Result<(), Error> {
    let key = Node::External {
        id: 5,
        revision: 42,
    };
    let mut g = Graph {
        nodes: vec![
            Node::External {
                id: 5,
                revision: 41,
            },
            key,
            Node::X,
            Node::Difference(1, 2),
        ],
        root: 3,
    };
    let s = compile(&g)?;
    assert_eq!(s.fields.first().ok_or(Error::Defect)?.nodes, [key]);
    assert_eq!(s.program, [Op::Field(0), Op::Field(1), Op::Difference]);
    g.nodes.push(Node::Add(4, 0));
    assert_eq!(compile(&g), Err(Error::Invalid));
    Ok(())
}

#[test]
fn work_and_expansion_are_bounded() -> Result<(), Error> {
    let mut g = Graph {
        nodes: vec![Node::X],
        root: 0,
    };
    for _ in 0..7 {
        g.nodes.push(Node::Union(g.root, g.root));
        g.root += 1;
    }
    let mut b = Budget::unlimited();
    let stop = Stop::new();
    let s = lower(&g, &mut b, &stop)?;
    assert_eq!(s.program.len(), OP_LIMIT);
    assert_eq!(s.fields.len(), 1);
    assert_eq!(lower(&g, &mut Budget::new(b.used()), &stop)?, s);
    assert_eq!(
        lower(&g, &mut Budget::new(b.used() - 1), &stop),
        Err(Error::Limit)
    );
    stop.set();
    assert_eq!(lower(&g, &mut Budget::new(0), &stop), Err(Error::Cancelled));
    g.nodes.push(Node::Union(g.root, g.root));
    g.root += 1;
    assert_eq!(compile(&g), Err(Error::Limit));
    Ok(())
}

#[test]
fn field_count_limit_is_inclusive() -> Result<(), Error> {
    let mut g = Graph {
        nodes: vec![Node::X],
        root: 0,
    };
    for i in 1..=FIELD_LIMIT {
        g.nodes.push(Node::Constant(i as f64));
        g.nodes.push(Node::Intersection(g.root, g.root + 1));
        g.root += 2;
        if i + 1 == FIELD_LIMIT {
            assert_eq!(compile(&g)?.fields.len(), FIELD_LIMIT);
        }
    }
    assert_eq!(compile(&g), Err(Error::Limit));
    Ok(())
}

#[test]
fn deep_input_uses_a_bounded_explicit_stack() -> Result<(), Error> {
    let mut g = Graph {
        nodes: vec![Node::X],
        root: 0,
    };
    while g.nodes.len() < NODE_LIMIT {
        g.nodes.push(Node::Neg(g.root));
        g.root += 1;
    }
    let s = compile(&g)?;
    assert_eq!(
        s.fields.first().ok_or(Error::Defect)?.nodes,
        [Node::X, Node::Neg(0)]
    );
    Ok(())
}
