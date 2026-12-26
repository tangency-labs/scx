// Written for solidcorex. Apache-2.0.
//! A reading taken through the pin's own swallowed refusal: where the pin reads a refusal
//! on the way as "none" (or "not this case") and carries on, scx does the same as the pin
//! writes it, and says so. A helper with no `cx` hands the proof owed up with its value;
//! the nearest caller that holds `cx` notes it on its operation (`cx.scratch.owe`), which
//! records it on the result when the operation finishes (`scx_brep::op::settle`), so the
//! retry shows in results, count files and the sampled ledger (Brett 12-05, parity debt).

use scx_num::cert::{Basis, Debts, Owed};
use scx_ssi::general::Traced;

/// A value, and the proof owed where a refusal on the way to it was taken as the pin takes
/// it ([`Owed::PinRetry`]); `None` where none was. `O` is a list where the value may owe several
/// proofs, each its own (a rib of the general intersector's, [`scx_ssi::general::Traced::debts`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Retried<T, O = Option<Owed>> {
    /// The value read.
    pub(crate) value: T,
    /// The proof owed for the swallowed refusal, if one was.
    pub(crate) retried: O,
}

impl<T> Retried<T, Vec<Owed>> {
    /// `value`, which owes nothing.
    pub(crate) const fn owing_none(value: T) -> Self {
        Self {
            value,
            retried: Vec::new(),
        }
    }
}

impl<T> Retried<T> {
    /// `value`, read with no refusal swallowed.
    pub(crate) const fn clean(value: T) -> Self {
        Self {
            value,
            retried: None,
        }
    }

    /// The value, its proof owed (if any) noted on `cx`'s operation (recorded on the result
    /// when it finishes).
    pub(crate) fn noted(self, cx: &mut scx_brep::op::Cx<'_>) -> T {
        if let Some(owed) = self.retried {
            cx.scratch.owe(owed, None);
        }
        self.value
    }

    /// The value, its proof owed (if any) added to `owed`, where the caller gathers what
    /// its reads owe (the first one stands, as `Option::or`).
    pub(crate) fn owing(self, owed: &mut Option<Owed>) -> T {
        *owed = owed.or(self.retried);
        self.value
    }
}

/// Every proof the trace `t` owes, as the record of an edge made from one of its branches holds
/// them ([`Traced::debts`]): no one of them stands for the others, whatever their codes.
pub(crate) fn trace_owes(t: &Traced) -> Debts {
    let each = t.debts().map(|owed| Debts::of(Basis::Sampled { owed }));
    each.fold(Debts::default(), Debts::with)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{Scratch, record_owed};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_ssi::general::{Node, NodeKind};

    /// A trace whose own debt has a lower code than its node's read arm (PF8202): a rib's record
    /// holds both, and a list noted on the operation, as a mitre's and a spoke's are, leaves both
    /// on the body.
    #[test]
    fn a_read_arm_reaches_the_body_beside_a_lower_code() {
        let both = [Owed::TracedSpan, Owed::NodeArmRead];
        assert!((both[0] as usize) < both[1] as usize);
        let mut t = Traced::default();
        t.owed = Some(both[0]);
        t.nodes = vec![Node {
            point: Point3::new(0.0, 0.0, 0.0),
            uv: [Point2::new(0.0, 0.0); 2],
            kind: NodeKind::Crossing,
            owed: Some(both[1]),
        }];
        let has = |owes: &[Basis]| both.map(|owed| owes.contains(&Basis::Sampled { owed }));
        let rib: Vec<_> = trace_owes(&t).basis().unwrap().debts().iter().collect();
        assert_eq!(has(&rib), [true; 2], "{rib:?}");

        let mm = Length::from_mm(1.0);
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
        let made = scx_testkit::bodies::made::block(&at, [mm; 3], &Document::default());
        let mut body = made.unwrap().body;
        let mut scratch = Scratch::new();
        let mark = scratch.owed_mark();
        for owed in t.debts() {
            scratch.owe(owed, None);
        }
        let _ = record_owed(&mut body, &mut scratch, mark);
        let on_edges = (body.edges()).filter_map(|e| Some(e.accuracy()?.basis));
        let owes: Vec<_> = (body.noted().iter().copied().chain(on_edges))
            .flat_map(|b| b.debts().iter())
            .collect();
        assert_eq!(has(&owes), [true; 2], "{owes:?}");
    }
}
