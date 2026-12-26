// Written for solidcorex.
//! Binary v1 and v2. All integers and IEEE-754 floats are little-endian. The header
//! consists of SCFG, version byte, u32 count, u32 root. Each node begins with
//! a tag followed by the fields in declaration order. No payload executes.
use crate::{Error, Graph, Id, NODE_LIMIT, Node, Vec3, check};

// Registered by xtask layers. The field layer lies below scx-record.
const RECORD_MAGIC: [u8; 4] = *b"SCFG";

fn put_vec(v: Vec3, b: &mut Vec<u8>) {
    for x in v {
        b.extend(x.to_le_bytes());
    }
}

impl Graph {
    /// Encode a validated graph, preserving floating-point bits.
    pub fn to_bytes(&self) -> Result<Vec<u8>, Error> {
        self.validate()?;
        let mut b = RECORD_MAGIC.to_vec();
        let extended = self.nodes.iter().any(|n| {
            !matches!(
                n,
                Node::Sphere { .. }
                    | Node::Box { .. }
                    | Node::Union(..)
                    | Node::Difference(..)
                    | Node::Intersection(..)
                    | Node::Rigid { .. }
                    | Node::External { .. }
            )
        });
        b.push(if extended { 2 } else { 1 });
        b.extend(
            Id::try_from(self.nodes.len())
                .map_err(|_| Error::Limit)?
                .to_le_bytes(),
        );
        b.extend(self.root.to_le_bytes());
        for &node in &self.nodes {
            match node {
                Node::X => {
                    b.push(8);
                }
                Node::Y => {
                    b.push(9);
                }
                Node::Z => {
                    b.push(10);
                }
                Node::Constant(a) => {
                    b.push(11);
                    b.extend(a.to_le_bytes());
                }
                Node::Add(a, c) => {
                    b.push(12);
                    b.extend(a.to_le_bytes());
                    b.extend(c.to_le_bytes());
                }
                Node::Sub(a, c) => {
                    b.push(13);
                    b.extend(a.to_le_bytes());
                    b.extend(c.to_le_bytes());
                }
                Node::Mul(a, c) => {
                    b.push(14);
                    b.extend(a.to_le_bytes());
                    b.extend(c.to_le_bytes());
                }
                Node::Div(a, c) => {
                    b.push(15);
                    b.extend(a.to_le_bytes());
                    b.extend(c.to_le_bytes());
                }
                Node::Neg(a) => {
                    b.push(16);
                    b.extend(a.to_le_bytes());
                }
                Node::Abs(a) => {
                    b.push(17);
                    b.extend(a.to_le_bytes());
                }
                Node::Sqrt(a) => {
                    b.push(18);
                    b.extend(a.to_le_bytes());
                }
                Node::Sin(a) => {
                    b.push(19);
                    b.extend(a.to_le_bytes());
                }
                Node::Cos(a) => {
                    b.push(20);
                    b.extend(a.to_le_bytes());
                }
                Node::Sphere { center, radius } => {
                    b.push(1);
                    put_vec(center, &mut b);
                    b.extend(radius.to_le_bytes());
                }
                Node::Box { center, half } => {
                    b.push(2);
                    put_vec(center, &mut b);
                    put_vec(half, &mut b);
                }
                Node::Union(l, r) | Node::Intersection(l, r) | Node::Difference(l, r) => {
                    b.push(match node {
                        Node::Union(..) => 3,
                        Node::Intersection(..) => 4,
                        _ => 5,
                    });
                    b.extend(l.to_le_bytes());
                    b.extend(r.to_le_bytes());
                }
                Node::Rigid {
                    child,
                    rotation,
                    translation,
                } => {
                    b.push(6);
                    b.extend(child.to_le_bytes());
                    for v in rotation {
                        put_vec(v, &mut b);
                    }
                    put_vec(translation, &mut b);
                }
                Node::External { id, revision } => {
                    b.push(7);
                    b.extend(id.to_le_bytes());
                    b.extend(revision.to_le_bytes());
                }
            }
        }
        Ok(b)
    }
    /// Decode one graph. Reject oversized, truncated, trailing or malformed input.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, Error> {
        let mut r = Reader(bytes);
        check(r.take::<4>()? == RECORD_MAGIC)?;
        let [version] = r.take()?;
        if !matches!(version, 1 | 2) {
            return Err(Error::Unsupported);
        }
        let count = r.id()? as usize;
        if count > NODE_LIMIT {
            return Err(Error::Limit);
        }
        let root = r.id()?;
        check(count <= r.0.len() / if version == 1 { 9 } else { 1 })?;
        let mut nodes = Vec::with_capacity(count);
        for _ in 0..count {
            nodes.push(match r.take::<1>()? {
                [1] => Node::Sphere {
                    center: r.vec()?,
                    radius: r.number()?,
                },
                [2] => Node::Box {
                    center: r.vec()?,
                    half: r.vec()?,
                },
                [3] => Node::Union(r.id()?, r.id()?),
                [4] => Node::Intersection(r.id()?, r.id()?),
                [5] => Node::Difference(r.id()?, r.id()?),
                [6] => Node::Rigid {
                    child: r.id()?,
                    rotation: [r.vec()?, r.vec()?, r.vec()?],
                    translation: r.vec()?,
                },
                [7] => Node::External {
                    id: u64::from_le_bytes(r.take()?),
                    revision: u64::from_le_bytes(r.take()?),
                },
                [8] if version == 2 => Node::X,
                [9] if version == 2 => Node::Y,
                [10] if version == 2 => Node::Z,
                [11] if version == 2 => Node::Constant(r.number()?),
                [12] if version == 2 => Node::Add(r.id()?, r.id()?),
                [13] if version == 2 => Node::Sub(r.id()?, r.id()?),
                [14] if version == 2 => Node::Mul(r.id()?, r.id()?),
                [15] if version == 2 => Node::Div(r.id()?, r.id()?),
                [16] if version == 2 => Node::Neg(r.id()?),
                [17] if version == 2 => Node::Abs(r.id()?),
                [18] if version == 2 => Node::Sqrt(r.id()?),
                [19] if version == 2 => Node::Sin(r.id()?),
                [20] if version == 2 => Node::Cos(r.id()?),
                _ => return Err(Error::Unsupported),
            });
        }
        check(r.0.is_empty())?;
        let graph = Self { nodes, root };
        graph.validate()?;
        Ok(graph)
    }
}
struct Reader<'a>(&'a [u8]);
impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N], Error> {
        let a = self
            .0
            .get(..N)
            .ok_or(Error::Invalid)?
            .try_into()
            .map_err(|_| Error::Invalid)?;
        self.0 = self.0.get(N..).ok_or(Error::Invalid)?;
        Ok(a)
    }
    fn id(&mut self) -> Result<Id, Error> {
        Ok(Id::from_le_bytes(self.take()?))
    }
    fn number(&mut self) -> Result<f64, Error> {
        Ok(f64::from_le_bytes(self.take()?))
    }
    fn vec(&mut self) -> Result<Vec3, Error> {
        Ok([self.number()?, self.number()?, self.number()?])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scalar_wire() -> Result<(), Error> {
        let graph = Graph {
            root: 12,
            nodes: vec![
                Node::X,
                Node::Y,
                Node::Z,
                Node::Constant(-0.),
                Node::Add(0, 1),
                Node::Sub(0, 1),
                Node::Mul(0, 1),
                Node::Div(0, 1),
                Node::Neg(0),
                Node::Abs(0),
                Node::Sqrt(0),
                Node::Sin(0),
                Node::Cos(0),
            ],
        };
        let bytes = graph.to_bytes()?;
        assert_eq!(bytes.get(4), Some(&2));
        assert_eq!(Graph::from_bytes(&bytes)?.to_bytes()?, bytes);
        for n in 0..bytes.len() {
            assert!(Graph::from_bytes(bytes.get(..n).ok_or(Error::Invalid)?).is_err());
        }
        let mut wrong = bytes;
        *wrong.get_mut(4).ok_or(Error::Invalid)? = 1;
        assert!(Graph::from_bytes(&wrong).is_err());
        for node in [Node::Constant(f64::NAN), Node::Neg(0), Node::Div(0, 1)] {
            assert_eq!(
                Graph {
                    root: 0,
                    nodes: vec![node]
                }
                .to_bytes(),
                Err(Error::Invalid)
            );
        }
        Ok(())
    }
    #[test]
    fn portable_external_reference() -> Result<(), Error> {
        // A fixed wire vector catches symmetric encoder/decoder regressions.
        // Keep full-width IDs, including values beyond JS Number precision.
        let wire =
            b"SCFG\x01\x01\0\0\0\0\0\0\0\x07\x01\0\0\0\0\0\0\x80\xff\xff\xff\xff\xff\xff\xff\xff";
        let graph = Graph::from_bytes(wire)?;
        assert_eq!(
            graph.nodes,
            [Node::External {
                id: (1u64 << 63) + 1,
                revision: u64::MAX
            }]
        );
        assert_eq!(graph.to_bytes()?, wire);
        Ok(())
    }
    #[test]
    fn field_header_cannot_alias_a_prismatic_hole() -> Result<(), Error> {
        // Version 2 followed by a 768-node count starts with 02 00 03.
        // Under SCXF that would be record version 2, feature tag 3.
        let graph = Graph {
            nodes: vec![Node::X; 768],
            root: 767,
        };
        let mut bytes = graph.to_bytes()?;
        assert_eq!(bytes.get(..7).ok_or(Error::Invalid)?, b"SCFG\x02\x00\x03");
        bytes
            .get_mut(..4)
            .ok_or(Error::Invalid)?
            .copy_from_slice(b"SCXF");
        assert_eq!(Graph::from_bytes(&bytes), Err(Error::Invalid));
        Ok(())
    }
}
