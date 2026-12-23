// Written for solidcorex. Apache-2.0.
//! Only fixed fragments, integer indices and IEEE bit patterns enter the source.
use scx_field::{Error, Graph, Id, Node, SampleWork};
use std::{collections::BTreeMap, fmt::Write};

const MAX_DEPTH: usize = 256;
const MAX_STEPS: usize = 1024;

#[derive(Default)]
struct Code {
    source: String,
    // Slot index and longest path to a leaf, including cached subgraphs.
    slots: BTreeMap<(Id, usize), (usize, usize)>,
    frames: usize,
}

fn number(x: f64) -> String {
    format!("f64::from_bits({}u64)", x.to_bits())
}
fn vector(v: [f64; 3]) -> String {
    format!("[{}]", v.map(number).join(","))
}

impl Code {
    fn emit(&mut self, graph: &Graph) -> Result<usize, Error> {
        // Keep graph-dependent stack growth off the caller's native stack.
        enum Task {
            Visit(Id, usize, usize),
            Finish(Id, usize, usize),
        }
        use Task::{Finish, Visit};
        let mut tasks = vec![Visit(graph.root, 0, 0)];
        while let Some(task) = tasks.pop() {
            let (id, frame, depth) = match task {
                Visit(id, frame, depth) => (id, frame, depth),
                Finish(id, frame, local) => {
                    self.finish(graph.nodes[id as usize], id, frame, local)?;
                    continue;
                }
            };
            if depth > MAX_DEPTH {
                return Err(Error::Limit);
            }
            if let Some(&(_, height)) = self.slots.get(&(id, frame)) {
                if depth + height > MAX_DEPTH {
                    return Err(Error::Limit);
                }
                continue;
            }
            if self.slots.len() >= MAX_STEPS {
                return Err(Error::Limit);
            }
            // Graph::validate checks all indices and strict child ordering.
            let node = graph.nodes[id as usize];
            match node {
                Node::Rigid {
                    child,
                    rotation,
                    translation,
                } => {
                    self.frames += 1;
                    let local = self.frames;
                    writeln!(
                        self.source,
                        "let p{local} = transform(p{frame},[{}],{})?;",
                        rotation.map(vector).join(","),
                        vector(translation)
                    )
                    .map_err(|_| Error::Limit)?;
                    tasks.push(Finish(id, frame, local));
                    tasks.push(Visit(child, local, depth + 1));
                }
                Node::Neg(i) | Node::Abs(i) | Node::Sqrt(i) | Node::Sin(i) | Node::Cos(i) => {
                    tasks.push(Finish(id, frame, frame));
                    tasks.push(Visit(i, frame, depth + 1));
                }
                Node::Add(i, j)
                | Node::Sub(i, j)
                | Node::Mul(i, j)
                | Node::Div(i, j)
                | Node::Union(i, j)
                | Node::Intersection(i, j)
                | Node::Difference(i, j) => {
                    tasks.push(Finish(id, frame, frame));
                    tasks.push(Visit(j, frame, depth + 1));
                    tasks.push(Visit(i, frame, depth + 1));
                }
                _ => self.finish(node, id, frame, frame)?,
            }
        }
        Ok(self.slots[&(graph.root, 0)].0)
    }

    fn finish(&mut self, node: Node, id: Id, frame: usize, local: usize) -> Result<(), Error> {
        let mut height = 0;
        let mut child = |i| {
            let &(slot, h) = self.slots.get(&(i, local)).ok_or(Error::Invalid)?;
            height = height.max(h + 1);
            Ok::<_, Error>(slot)
        };
        let expr = match node {
            Node::X => format!("p{frame}[0]"),
            Node::Y => format!("p{frame}[1]"),
            Node::Z => format!("p{frame}[2]"),
            Node::Constant(x) => number(x),
            Node::Sphere { center, radius } => format!(
                "Sphere{{center:{},radius:{}}}.sample(p{frame})?",
                vector(center),
                number(radius)
            ),
            Node::Box { center, half } => format!(
                "BoxField{{center:{},half:{}}}.sample(p{frame})?",
                vector(center),
                vector(half)
            ),
            Node::Rigid { child: i, .. } => format!("v{}", child(i)?),
            Node::Neg(i) => format!("-v{}", child(i)?),
            Node::Abs(i) => format!("v{}.abs()", child(i)?),
            Node::Sqrt(i) => format!("v{}.sqrt()", child(i)?),
            Node::Cos(i) => format!("scx_num::fmath::cos(v{})", child(i)?),
            Node::Sin(i) => format!("scx_num::fmath::sin(v{})", child(i)?),
            Node::Add(i, j) => format!("v{}+v{}", child(i)?, child(j)?),
            Node::Sub(i, j) => format!("v{}-v{}", child(i)?, child(j)?),
            Node::Mul(i, j) => format!("v{}*v{}", child(i)?, child(j)?),
            Node::Div(i, j) => format!("v{}/v{}", child(i)?, child(j)?),
            Node::Union(i, j) => format!("smaller(v{},v{})", child(i)?, child(j)?),
            Node::Intersection(i, j) => format!("larger(v{},v{})", child(i)?, child(j)?),
            Node::Difference(i, j) => format!("larger(v{},-v{})", child(i)?, child(j)?),
            Node::External { .. } => return Err(Error::Unsupported),
        };
        let slot = self.slots.len();
        if slot >= MAX_STEPS {
            return Err(Error::Limit);
        }
        self.slots.insert((id, frame), (slot, height));
        writeln!(self.source, "let v{slot} = finite({expr})?;").map_err(|_| Error::Limit)?;
        Ok(())
    }
}

pub(super) fn lower(graph: &Graph) -> Result<(String, SampleWork), Error> {
    graph.validate()?;
    let mut code = Code::default();
    let root = code.emit(graph)?;
    let units = u32::try_from(code.slots.len()).map_err(|_| Error::Limit)?;
    writeln!(code.source, "Ok(v{root})").map_err(|_| Error::Limit)?;
    let source = include_str!("worker.rs.in").replace("/* EXPRESSION */", &code.source);
    Ok((source, SampleWork::new(units)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn longest_path_includes_already_emitted_operands() {
        // Both visits separately fit the limit if a cache hit costs no depth.
        let mut nodes = vec![Node::X];
        nodes.extend((0..256).map(Node::Neg));
        let graph = Graph { root: 256, nodes };
        assert!(lower(&graph).is_ok());
        let mut nodes = graph.nodes;
        nodes.push(Node::Add(128, 256));
        assert!(matches!(
            lower(&Graph { root: 257, nodes }),
            Err(Error::Limit)
        ));
    }

    #[test]
    fn expanded_frames_are_counted_before_compilation() {
        let mut nodes = vec![Node::X];
        for level in 0..10 {
            let i = 3 * level;
            for t in [1., 2.] {
                nodes.push(Node::Rigid {
                    child: i,
                    rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
                    translation: [t; 3],
                });
            }
            nodes.push(Node::Union(i + 1, i + 2));
        }
        assert!(matches!(
            lower(&Graph { root: 30, nodes }),
            Err(Error::Limit)
        ));
    }
}
