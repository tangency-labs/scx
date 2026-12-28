// Written for solidcorex.
//! Compare the lowered scalar supports with the original CPU evaluator.
use scx_field::{
    Error, Field, Graph, Node, Vec3,
    branch::{Op, lower},
};
use scx_field_eval::Evaluator;
use scx_num::budget::{Budget, Stop};

fn compare(g: &Graph, points: impl IntoIterator<Item = Vec3>) -> Result<(), Error> {
    let plain = Evaluator::new(g, None)?;
    let s = lower(g, &mut Budget::new(100_000), &Stop::new())?;
    let fields = s
        .fields
        .iter()
        .map(|f| Evaluator::new(f, None))
        .collect::<Result<Vec<_>, _>>()?;
    for p in points {
        let samples = fields
            .iter()
            .map(|f| f.sample(p))
            .collect::<Result<Vec<_>, _>>()?;
        let mut stack = Vec::<f64>::new();
        for &op in &s.program {
            if let Op::Field(k) = op {
                stack.push(*samples.get(k).ok_or(Error::Defect)?);
                continue;
            }
            let b = stack.pop().ok_or(Error::Defect)?;
            let a = stack.pop().ok_or(Error::Defect)?;
            stack.push(match op {
                Op::Union => a.min(b),
                Op::Intersection => a.max(b),
                Op::Difference => a.max(-b),
                Op::Field(_) => return Err(Error::Defect),
            });
        }
        let [actual] = stack.as_slice() else {
            return Err(Error::Defect);
        };
        let expected = plain.sample(p)?;
        assert_eq!(
            actual.partial_cmp(&0.),
            expected.partial_cmp(&0.),
            "root {} at {p:?}",
            g.root
        );
    }
    Ok(())
}

#[test]
fn signs_including_ties_after_lifting() -> Result<(), Error> {
    let mut g = Graph {
        nodes: vec![
            Node::X,
            Node::Y,
            Node::Z,
            Node::Constant(-2.),
            Node::Abs(0),
            Node::Union(1, 2),
            Node::Sub(4, 5),
            Node::Difference(6, 1),
            Node::Div(7, 3),
            Node::Mul(3, 6),
            Node::Add(8, 9),
            Node::Neg(10),
            Node::Sub(5, 4),
            Node::Union(6, 12),
            Node::Rigid {
                child: 7,
                rotation: [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]],
                translation: [3., 0., 0.],
            },
            Node::Box {
                center: [0.; 3],
                half: [1.; 3],
            },
            Node::Difference(15, 6),
        ],
        root: 0,
    };
    for root in 0..g.nodes.len() {
        g.root = root as u32;
        compare(
            &g,
            (0..343).map(|j| [j % 7, j / 7 % 7, j / 49].map(|v| f64::from(v) - 3.)),
        )?;
    }
    Ok(())
}

#[test]
fn do_not_fold_a_subtraction_into_a_large_coordinate() -> Result<(), Error> {
    let big = 1e18;
    let mut g = Graph {
        nodes: vec![
            Node::X,
            Node::Constant(big),
            Node::Sub(0, 1),
            Node::Y,
            Node::Z,
            Node::Intersection(3, 4),
            Node::Sub(2, 5),
            Node::Box {
                center: [big, 0., 0.],
                half: [1.; 3],
            },
            Node::Union(6, 7),
        ],
        root: 8,
    };
    for root in 6..=8 {
        g.root = root;
        compare(
            &g,
            [
                [big, -0.5, -0.5],
                [big, 0., 1.],
                [big, -1., -1.],
                [big + 128., 2., 2.],
            ],
        )?;
    }
    Ok(())
}
