// Written for solidcorex.
//! Reuse a compiled graph for families of designs.
use super::{Error, Evaluator, Graph, Id, Instruction, Node, Provider, Scalar};
use std::collections::BTreeSet;

/// Fixed graph topology with caller-selected scalar constants. Each update
/// writes through to the portable definition and every compiled instance.
pub struct Study<'a> {
    graph: Graph,
    plan: Evaluator<'a>,
    parameters: Vec<(Id, Vec<usize>)>,
}

impl<'a> Study<'a> {
    /// Parameter IDs must be distinct reachable constants in the supplied graph.
    pub fn new(
        graph: Graph,
        provider: Option<&'a dyn Provider>,
        ids: &[Id],
    ) -> Result<Self, Error> {
        let (plan, slots) = Evaluator::compile(&graph, provider)?;
        let mut seen = BTreeSet::new();
        let mut parameters = Vec::new();
        for &id in ids {
            if !seen.insert(id) || !matches!(graph.nodes.get(id as usize), Some(Node::Constant(_)))
            {
                return Err(Error::Invalid);
            }
            let occurrences: Vec<_> = slots
                .range((id, 0)..=(id, usize::MAX))
                .map(|(_, v)| *v)
                .collect();
            if occurrences.is_empty() {
                return Err(Error::Invalid);
            }
            parameters.push((id, occurrences));
        }
        Ok(Self {
            graph,
            plan,
            parameters,
        })
    }
    /// Replace the entire parameter vector in declaration order. Invalid input
    /// leaves the previous design intact. Query domains are checked at evaluation.
    pub fn set(&mut self, values: &[f64]) -> Result<(), Error> {
        if values.len() != self.parameters.len() || !values.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid);
        }
        for ((id, slots), &value) in self.parameters.iter().zip(values) {
            *self
                .graph
                .nodes
                .get_mut(*id as usize)
                .ok_or(Error::Invalid)? = Node::Constant(value);
            for &i in slots {
                self.plan.tape.get_mut(i).ok_or(Error::Invalid)?.1 =
                    Instruction::Scalar(Scalar::Constant(value), None, None);
            }
        }
        Ok(())
    }
    /// Borrow the current reusable evaluation plan.
    pub fn evaluator(&self) -> &Evaluator<'a> {
        &self.plan
    }
    /// Snapshot the current design by cloning or serializing this graph.
    pub fn graph(&self) -> &Graph {
        &self.graph
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::Field;
    #[test]
    fn shared_instances_follow_updates() -> Result<(), Error> {
        let g = Graph {
            root: 2,
            nodes: vec![
                Node::Constant(2.),
                Node::Rigid {
                    child: 0,
                    rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
                    translation: [1.; 3],
                },
                Node::Add(0, 1),
            ],
        };
        assert!(Study::new(g.clone(), None, &[0, 0]).is_err());
        let mut s = Study::new(g, None, &[0])?;
        s.set(&[3.])?;
        assert_eq!(s.set(&[f64::NAN]), Err(Error::Invalid));
        assert_eq!(s.evaluator().sample([0.; 3])?, 6.);
        let restored = Graph::from_bytes(&s.graph().to_bytes()?)?;
        assert_eq!(Evaluator::new(&restored, None)?.sample([0.; 3])?, 6.);
        Ok(())
    }
}
