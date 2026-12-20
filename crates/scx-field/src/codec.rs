// Written for solidcorex.
//! Binary v1. All integers and IEEE-754 floats are little-endian. The header
//! consists of SCXF, version byte, u32 count, u32 root. Each node begins with
//! a tag followed by the fields in declaration order. No payload executes.
use crate::{Error, Graph, Id, NODE_LIMIT, Node, Vec3, check};

fn put_vec(v: Vec3, b: &mut Vec<u8>) {
    for x in v {
        b.extend(x.to_le_bytes());
    }
}

impl Graph {
    /// Encode a validated graph, preserving floating-point bits.
    pub fn to_bytes(&self) -> Result<Vec<u8>, Error> {
        self.validate()?;
        let mut b = b"SCXF\x01".to_vec();
        b.extend(
            Id::try_from(self.nodes.len())
                .map_err(|_| Error::Limit)?
                .to_le_bytes(),
        );
        b.extend(self.root.to_le_bytes());
        for &node in &self.nodes {
            match node {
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
        check(r.take::<4>()? == *b"SCXF")?;
        if r.take::<1>()? != [1] {
            return Err(Error::Unsupported);
        }
        let count = r.id()? as usize;
        if count > NODE_LIMIT {
            return Err(Error::Limit);
        }
        let root = r.id()?;
        check(count <= r.0.len() / 9)?;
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
    fn portable_external_reference() -> Result<(), Error> {
        // A fixed wire vector catches symmetric encoder/decoder regressions.
        // Keep full-width IDs, including values beyond JS Number precision.
        let wire =
            b"SCXF\x01\x01\0\0\0\0\0\0\0\x07\x01\0\0\0\0\0\0\x80\xff\xff\xff\xff\xff\xff\xff\xff";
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
}
