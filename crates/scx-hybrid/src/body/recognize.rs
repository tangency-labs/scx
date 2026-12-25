// Written for solidcorex. Apache-2.0.
//! Match only literal builder expressions. Never infer an axis from samples.
use scx_field::{Graph, Id, Node};

#[derive(Clone, Copy)]
pub(super) enum Round {
    Cylinder { radius: f64, half: f64 },
    Torus { major: f64, minor: f64 },
}

struct Read<'a>(&'a Graph);

impl Read<'_> {
    fn node(&self, k: Id) -> Option<Node> {
        self.0.nodes.get(k as usize).copied()
    }

    // Literal f - c with a strictly positive size.
    fn size(&self, k: Id) -> Option<(Id, f64)> {
        let Node::Sub(a, b) = self.node(k)? else {
            return None;
        };
        let Node::Constant(c) = self.node(b)? else {
            return None;
        };
        (c > 0.).then_some((a, c))
    }

    fn square(&self, k: Id) -> Option<Id> {
        let Node::Mul(a, b) = self.node(k)? else {
            return None;
        };
        (a == b).then_some(a)
    }

    fn radial(&self, k: Id) -> Option<(Id, Id)> {
        let Node::Sqrt(sum) = self.node(k)? else {
            return None;
        };
        let Node::Add(a, b) = self.node(sum)? else {
            return None;
        };
        Some((self.square(a)?, self.square(b)?))
    }

    fn circle(&self, k: Id) -> Option<f64> {
        let (radius, size) = self.size(k)?;
        let (x, y) = self.radial(radius)?;
        (self.node(x)? == Node::X && self.node(y)? == Node::Y).then_some(size)
    }
}

pub(super) fn recognize(graph: &Graph, key: Id) -> Option<Round> {
    let read = Read(graph);
    match read.node(key)? {
        Node::Intersection(disk, slab) => {
            let radius = read.circle(disk)?;
            let (abs, half) = read.size(slab)?;
            let Node::Abs(z) = read.node(abs)? else {
                return None;
            };
            (read.node(z)? == Node::Z).then_some(Round::Cylinder { radius, half })
        }
        Node::Sub(..) => {
            let (section, minor) = read.size(key)?;
            let (circle, z) = read.radial(section)?;
            let major = read.circle(circle)?;
            (major > minor && read.node(z)? == Node::Z).then_some(Round::Torus { major, minor })
        }
        _ => None,
    }
}
