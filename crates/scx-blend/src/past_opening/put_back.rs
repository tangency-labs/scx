// Written for solidcorex. Apache-2.0.
//! What a notch took of the part, named as the part's own once it is put back (row `PF13051`).
//!
//! The piece a notch takes ([`super::lone_piece`]) comes back as the second operand of a Boolean, so its
//! faces, edges and vertices are named as an operand's, and whatever of an operand is no blend's is told as
//! new at the end. But it is the part: a boss's foot whose every piece lay in the notch came back with no
//! origin, and who followed it by the history lost it.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Entity, EntityChanges, Operand, Origin, Tracked};

use super::Meter;
use crate::insert::InsertError;

/// What marks a name of the part's own until the edits after it are composed. The openings' tools, whose
/// entities are new, are operand 1.
const PUT_BACK: Operand = Operand::from_raw(2);

/// Of each entity of the piece a notch took that is not one of the part's own by its id alone, those of the
/// part it came from.
pub(super) struct Names(BTreeMap<Entity, Vec<Entity>>);

impl Names {
    /// Of the piece whose history from the part is `whole`.
    ///
    /// # Errors
    ///
    /// A spent balance or a stop: every entry and origin is paid for before it is read.
    pub(super) fn of(whole: &Changes, m: &mut Meter, cx: &mut Cx<'_>) -> Result<Self, InsertError> {
        fn kind<I: Tracked>(
            c: &EntityChanges<I>,
            to: &mut BTreeMap<Entity, Vec<Entity>>,
            m: &mut Meter,
            cx: &mut Cx<'_>,
        ) -> Result<(), InsertError> {
            for (id, from) in &c.created {
                m.pay(1 + from.as_slice().len() as u64, cx)?;
                to.insert((*id).into(), from.iter().filter_map(own).collect());
            }
            for x in &c.merged {
                m.pay(1 + (x.absorbed.len() + x.taken.len()) as u64, cx)?;
                let all = core::iter::once(x.survivor.into())
                    .chain(x.absorbed.iter().map(|&a| a.into()))
                    .chain(x.taken.iter().filter_map(own));
                to.insert(x.survivor.into(), all.collect());
            }
            Ok(())
        }
        let mut to = BTreeMap::new();
        kind(&whole.faces, &mut to, m, cx)?;
        kind(&whole.edges, &mut to, m, cx)?;
        kind(&whole.vertices, &mut to, m, cx)?;
        Ok(Self(to))
    }

    /// The changes `joined` of the Boolean that put the piece back as its second operand, the piece's entities
    /// marked with what of the part they are.
    ///
    /// # Errors
    ///
    /// A spent balance or a stop.
    pub(super) fn mark(
        &self,
        joined: Changes,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Changes, InsertError> {
        joined.map_operand_origins_by(
            |op, e, pay| {
                if op.raw() != 1 {
                    pay(1)?;
                    return Ok(vec![Origin::Operand(op, e)]);
                }
                let marked = |e: &Entity| Origin::Operand(PUT_BACK, *e);
                let Some(from) = self.0.get(&e) else {
                    pay(1)?;
                    return Ok(vec![marked(&e)]);
                };
                pay(1 + from.len())?;
                Ok(from.iter().map(marked).collect())
            },
            |n| m.pay(n as u64, cx),
        )
    }
}

/// The part's own entity an origin names; `None` for an operand's, an offset's and a new one's.
fn own(o: &Origin) -> Option<Entity> {
    match *o {
        Origin::Face(f) => Some(f.into()),
        Origin::Edge(e) => Some(e.into()),
        Origin::Vertex(v) => Some(v.into()),
        _ => None,
    }
}

/// `changes` of the part up to `body`, what [`Names::mark`] marked named as the part's own.
///
/// # Errors
///
/// A spent balance or a stop.
pub(super) fn named(
    changes: Changes,
    body: &Brep,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Changes, InsertError> {
    let named = changes.map_operand_origins_by(
        |op, e, pay| {
            pay(1)?;
            Ok(vec![if op == PUT_BACK {
                Origin::of(e).unwrap_or(Origin::Free)
            } else {
                Origin::Operand(op, e)
            }])
        },
        |n| m.pay(n as u64, cx),
    )?;
    // the splits follow from the origins
    named.then_by(Changes::default(), body, |o| o, |n| m.pay(n as u64, cx))
}
