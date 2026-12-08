// Written for solidcorex. Apache-2.0.
//! A possibly sampled answer and where its debt is paid.
//!
//! A sampled answer (the pin's sampled check, proof owed: [`Basis::Sampled`]) reaches a body
//! as a value or as a decision. [`Owing`] holds the answer with the proof it owes, if any, so
//! the debt travels with the answer and cannot be read past: the type is neither `Copy` nor
//! `Clone`, it is `#[must_use]`, and its value comes out only by paying the debt into a sink
//! ([`Owing::pay`] into a [`Debts`], or [`Owing::into_record`]) or by abandoning the whole
//! answer ([`Owing::abandon`], a candidate not chosen).
//!
//! It is not a proof that every sampled answer is marked: a sampled check written without
//! `Owing` is invisible to the type. The ledger (`cargo xtask sampled-ledger`) and its lints
//! count the sites still written the old way.

use super::{Basis, Owed, Recorded};
use crate::units::Accuracy;

/// An answer and the proof it owes, if any: exact or certified where [`Owing::owed`] is
/// `None`, the pin's sampled method otherwise.
///
/// A candidate carries its debt until it is chosen; only the chosen one is paid
/// ([`Owing::pay`]). A rejected candidate is dropped with its debt, since no result holds it.
#[must_use = "a possibly sampled answer: pay its debt (`pay`, `into_record`) or carry it"]
#[derive(Debug, PartialEq, Eq)]
pub struct Owing<T> {
    value: T,
    owed: Option<Owed>,
}

impl<T> Owing<T> {
    /// An answer that owes nothing.
    pub const fn exact(value: T) -> Self {
        Self { value, owed: None }
    }

    /// An answer computed by the pin's sampled method, owing `owed`.
    pub const fn sampled(owed: Owed, value: T) -> Self {
        Self {
            value,
            owed: Some(owed),
        }
    }

    /// An answer whose kind is chosen where it is computed: `f` gives the value and the proof
    /// it owes, if any (a check that proves on some inputs and samples on others).
    pub fn of(f: impl FnOnce() -> (T, Option<Owed>)) -> Self {
        let (value, owed) = f();
        Self { value, owed }
    }

    /// The proof owed, if any. Reading it leaves the debt in place.
    #[must_use]
    pub const fn owed(&self) -> Option<Owed> {
        self.owed
    }

    /// The value, its debt paid into `debts` at `at` (nothing is written where none is owed).
    pub fn pay<D: Debts + ?Sized>(self, debts: &mut D, at: D::At) -> T {
        if let Some(owed) = self.owed {
            debts.owe_at(owed, at);
        }
        self.value
    }

    /// Both answers, owing what either owes: the lesser kind of two, for determinism, as
    /// [`Basis::join`] keeps.
    pub fn and<U>(self, other: Owing<U>) -> Owing<(T, U)> {
        let owed = match (self.owed, other.owed) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        };
        Owing {
            value: (self.value, other.value),
            owed,
        }
    }

    /// The value and the record of its accuracy `acc`, the debt paid into the record's basis:
    /// [`Basis::Sampled`] owing it, or `proved` where nothing is owed (the basis the caller's
    /// own check gives).
    pub fn into_record(self, acc: Accuracy, proved: Basis) -> (T, Recorded) {
        let basis = self.owed.map_or(proved, |owed| Basis::Sampled { owed });
        (self.value, Recorded { acc, basis })
    }

    /// Drops an answer no result takes (a candidate not chosen), its debt with it. Named, so a
    /// discarded debt is a visible choice.
    pub fn abandon(self) {}
}

/// `block`'s value, computed by the pin's sampled method and owing `owed`: marks the sampled
/// code itself, as [`Owing::sampled`] marks its value.
pub fn sampled<T>(owed: Owed, block: impl FnOnce() -> T) -> Owing<T> {
    Owing::sampled(owed, block())
}

/// A sink a debt is paid into, at a place of its own kind ([`Debts::At`]): a vertex and its
/// gap, an accuracy, an entity of an operation's result. Each sink keeps the behaviour it had
/// before the debt was typed.
pub trait Debts {
    /// Where a debt lands.
    type At;

    /// Records that the answer placed at `at` owes `owed`.
    fn owe_at(&mut self, owed: Owed, at: Self::At);
}

/// A list a helper collects its debts in and hands back, each with where it lands.
impl<A> Debts for Vec<(Owed, A)> {
    type At = A;

    fn owe_at(&mut self, owed: Owed, at: A) {
        self.push((owed, at));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::Length;

    #[test]
    fn a_debt_is_paid_only_where_one_is_owed() {
        let mut debts: Vec<(Owed, u8)> = Vec::new();
        assert_eq!(Owing::exact(3).pay(&mut debts, 1), 3);
        assert!(debts.is_empty());
        assert_eq!(Owing::sampled(Owed::RibTrace, 4).pay(&mut debts, 2), 4);
        let of = Owing::of(|| (5, Some(Owed::TraceAtSeam)));
        assert_eq!(of.owed(), Some(Owed::TraceAtSeam));
        assert_eq!(of.pay(&mut debts, 3), 5);
        assert_eq!(Owing::of(|| (6, None)).pay(&mut debts, 4), 6);
        assert_eq!(debts, [(Owed::RibTrace, 2), (Owed::TraceAtSeam, 3)]);
        assert_eq!(
            sampled(Owed::RailsCross, || 7).owed(),
            Some(Owed::RailsCross)
        );
        Owing::sampled(Owed::RailsCross, 8).abandon();
    }

    #[test]
    fn two_answers_owe_the_lesser_kind_as_a_join_does() {
        let (a, b) = (Owed::TraceAtSeam, Owed::RibTrace);
        let both = Owing::sampled(a, 1).and(Owing::sampled(b, 2));
        assert_eq!(both.owed(), Some(a.min(b)));
        let joined = Basis::Sampled { owed: a }.join(Basis::Sampled { owed: b });
        assert_eq!(both.owed(), joined.owed());
        assert_eq!(Owing::exact(1).and(Owing::sampled(b, 2)).owed(), Some(b));
        assert_eq!(Owing::sampled(a, 1).and(Owing::exact(2)).owed(), Some(a));
        let exact = Owing::exact(1).and(Owing::exact(2));
        assert_eq!(exact.owed(), None);
        let mut debts: Vec<(Owed, ())> = Vec::new();
        assert_eq!(exact.pay(&mut debts, ()), (1, 2));
    }

    #[test]
    fn a_record_takes_the_debt_as_its_basis() {
        let acc = Accuracy::new(Length::from_mm(0.25)).unwrap_or(Accuracy::ZERO);
        let (v, r) = Owing::sampled(Owed::RibTrace, 'a').into_record(acc, Basis::Measured);
        assert_eq!(v, 'a');
        assert_eq!(
            r,
            Recorded {
                acc,
                basis: Basis::Sampled {
                    owed: Owed::RibTrace
                }
            }
        );
        let (_, r) = Owing::exact('b').into_record(acc, Basis::Stated);
        assert_eq!(r.basis, Basis::Stated);
        assert_eq!(r.acc, acc);
    }
}
