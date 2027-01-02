// Written for solidcorex. Apache-2.0.
//! The debts that speak of a pair of faces, each listed at both of them ([`crate::Findings::unchecked`]): with one
//! of them open the pair isn't clear, whatever else a check says of it (issue #2468).
//!
//! This is the one list of them. The crossing test files its debts as a [`PairDebt`] and as nothing else, and a line
//! of the list makes both the debt and its place in it: there is no debt about a pair that the list leaves out.

use scx_num::cert::Owed;

use crate::findings::PAIRS_OWED;

/// Makes [`PairDebt`] of its lines: a debt, and the kind it is listed under.
macro_rules! pair_debts {
    ($( $(#[$doc:meta])* $name:ident = $owed:expr; )+) => {
        /// A debt about a pair of faces.
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub(crate) enum PairDebt {
            $( $(#[$doc])* $name, )+
        }

        impl PairDebt {
            const ALL: &'static [Self] = &[$( Self::$name ),+];

            /// The kind it is listed under.
            pub(crate) fn owed(self) -> Option<Owed> {
                match self {
                    $( Self::$name => $owed, )+
                }
            }
        }
    };
}

pair_debts! {
    /// Nobody asked the pair, or its question was left open in a check that samples.
    Unasked = PAIRS_OWED.deferred();
    /// The faces touch along tangent curves, and may meet beside them (row PF7402).
    BesideTangent = Some(Owed::BesideTangent);
    /// A side of a face may run through the thin lens of a ring and a rod (row PF5039).
    RingRodSide = Some(Owed::RingRodSide);
}

impl PairDebt {
    /// The debt about a pair that `owed` at a face is, if it is one.
    pub(crate) fn of(owed: Owed) -> Option<Self> {
        (Self::ALL.iter().copied()).find(|d| d.owed() == Some(owed))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_list_has_every_debt_about_a_pair() {
        let listed = Owed::ALL.iter().filter(|&&o| PairDebt::of(o).is_some());
        let mut listed: Vec<_> = listed.copied().collect();
        let mut want = [Owed::CrossPairs, Owed::BesideTangent, Owed::RingRodSide];
        listed.sort();
        want.sort();
        assert_eq!(listed, want);
    }
}
