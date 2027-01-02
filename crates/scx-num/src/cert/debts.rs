// Written for solidcorex. Apache-2.0.
//! [`Debts`]: every proof one record owes; [`SeveralDebts`]: two or more of them, what
//! [`Basis::Several`] holds (row PF7569).

use super::{Basis, Owed};

/// The words of a set of kinds: one bit a kind, by its place in [`Owed::ALL`].
/// A limit in memory, not in the file: a record holds a kind's number ([`Owed::record_code`], up to
/// 65535), never this set, so raising it changes no saved body.
const WORDS: usize = 6;
const _: () = assert!(Owed::ALL.len() <= WORDS * 64, "a kind has no bit in Debts");

/// The proofs a record owes, each with how it is owed: a skipped proof ([`Basis::Deferred`]),
/// a debt ([`Basis::Sampled`]) or a sampled decision ([`Basis::Decided`]). One kind owed two
/// ways is listed once, the later of these three. A set: the order the debts were joined in
/// is not kept.
///
/// It has room for 384 kinds of [`Owed`]; a table with more does not build until that is raised.
/// That is a limit in memory, not in the file.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct Debts {
    /// Low bits of each kind's two: 1 Deferred, 2 Sampled, 3 Decided, 0 not owed.
    lo: [u64; WORDS],
    /// High bits.
    hi: [u64; WORDS],
}

impl Debts {
    /// What `basis` owes, empty where it owes nothing.
    #[must_use]
    pub fn of(basis: Basis) -> Self {
        let (owed, lo, hi) = match basis {
            Basis::Deferred { owed } => (owed, true, false),
            Basis::Sampled { owed } => (owed, false, true),
            Basis::Decided { owed } => (owed, true, true),
            Basis::Several(several) => return several.debts(),
            Basis::Measured | Basis::Certified(_) | Basis::Unproven(_) | Basis::Stated => {
                return Self::default();
            }
        };
        let mut out = Self::default();
        let (word, bit) = (owed as usize / 64, 1u64 << (owed as usize % 64));
        for (set, on) in [(&mut out.lo, lo), (&mut out.hi, hi)] {
            if on && let Some(w) = set.get_mut(word) {
                *w = bit;
            }
        }
        out
    }

    /// The debts of either.
    #[must_use]
    pub fn with(self, other: Self) -> Self {
        let mut out = Self::default();
        let words = (self.lo.iter().zip(&self.hi)).zip(other.lo.iter().zip(&other.hi));
        for (((la, ha), (lb, hb)), (lo, hi)) in words.zip(out.lo.iter_mut().zip(out.hi.iter_mut()))
        {
            let decided = (la & ha) | (lb & hb);
            *hi = ha | hb;
            // a low bit alone is a deferral, which a Sampled debt of the kind replaces
            *lo = decided | ((la | lb) & !*hi);
        }
        out
    }

    /// The debts but for the kinds that are `settled`, however they are owed.
    #[must_use]
    pub fn less(self, settled: impl Fn(Owed) -> bool) -> Self {
        let mut out = self;
        for owed in Owed::ALL.iter().copied().filter(|&o| settled(o)) {
            let (word, bit) = (owed as usize / 64, 1u64 << (owed as usize % 64));
            for w in [out.lo.get_mut(word), out.hi.get_mut(word)]
                .into_iter()
                .flatten()
            {
                *w &= !bit;
            }
        }
        out
    }

    /// The kinds whose sampled arm took a decision, in the order of [`Owed::ALL`].
    pub fn decided(self) -> impl Iterator<Item = Owed> {
        self.kinds(|lo, hi| lo & hi)
    }

    /// The Sampled debts, in that order.
    pub fn sampled(self) -> impl Iterator<Item = Owed> {
        self.kinds(|lo, hi| hi & !lo)
    }

    /// The skipped proofs, in that order.
    pub fn deferred(self) -> impl Iterator<Item = Owed> {
        self.kinds(|lo, hi| lo & !hi)
    }

    /// The kinds `pick` leaves of the two words' bits.
    fn kinds(self, pick: impl Fn(u64, u64) -> u64) -> impl Iterator<Item = Owed> {
        let words = self.lo.into_iter().zip(self.hi).zip(Owed::ALL.chunks(64));
        words.flat_map(move |((lo, hi), kinds)| {
            let mut bits = pick(lo, hi);
            core::iter::from_fn(move || {
                let k = (bits != 0).then(|| bits.trailing_zeros() as usize)?;
                bits &= bits - 1;
                kinds.get(k).copied()
            })
        })
    }

    /// Whether nothing is owed.
    #[must_use]
    pub fn is_empty(self) -> bool {
        self == Self::default()
    }

    /// Each debt as a record owing it alone: the decisions, then the Sampled debts, then the
    /// deferrals, each in the order of [`Owed::ALL`].
    pub fn iter(self) -> impl Iterator<Item = Basis> {
        let decided = self.decided().map(|owed| Basis::Decided { owed });
        let sampled = self.sampled().map(|owed| Basis::Sampled { owed });
        let deferred = self.deferred().map(|owed| Basis::Deferred { owed });
        decided.chain(sampled).chain(deferred)
    }

    /// The debt that speaks for a record owing several, the one [`Debts::iter`] gives first:
    /// what the readers of one owed proof are told ([`Basis::owes`]).
    #[must_use]
    pub fn lead(self) -> Option<Basis> {
        self.iter().next()
    }

    /// As a basis: `None` where nothing is owed, the debt itself where there is one.
    #[must_use]
    pub fn basis(self) -> Option<Basis> {
        match SeveralDebts::new(self) {
            Some(several) => Some(Basis::Several(several)),
            None => self.lead(),
        }
    }
}

/// Two or more [`Debts`]: a record that owes one has that debt's own basis and one that owes
/// none another, so each has one spelling. No other value of this type can be made.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SeveralDebts(Debts);

impl SeveralDebts {
    /// `debts`, where they are two or more.
    #[must_use]
    pub fn new(debts: Debts) -> Option<Self> {
        debts.iter().nth(1).map(|_| Self(debts))
    }

    /// The debts.
    #[must_use]
    pub const fn debts(self) -> Debts {
        self.0
    }
}

#[cfg(test)]
mod tests {
    use super::{Basis, Debts, Owed, SeveralDebts};

    const MADE: [fn(Owed) -> Basis; 3] = [
        |owed| Basis::Deferred { owed },
        |owed| Basis::Sampled { owed },
        |owed| Basis::Decided { owed },
    ];

    /// Every kind owed every way is a set of its own; two joined give both in either order, and
    /// one kind owed two ways is listed once, as the later of the three.
    #[test]
    fn a_set_holds_every_kind_each_way() {
        for (k, &a) in Owed::ALL.iter().enumerate() {
            let b = Owed::ALL.iter().copied().cycle().nth(k + 67).unwrap_or(a);
            for (i, one) in MADE.iter().enumerate() {
                let first = one(a);
                assert!(first.debts().iter().eq([first]));
                assert_eq!(first.debts().basis(), Some(first));
                assert!(!first.debts().is_empty());
                for (j, two) in MADE.iter().enumerate() {
                    let both = first.join(two(b));
                    assert_eq!(both, two(b).join(first));
                    let all: Vec<Basis> = both.debts().iter().collect();
                    assert_eq!(all.len(), 2, "{both:?}");
                    assert!(all.contains(&first) && all.contains(&two(b)));
                    assert_eq!(both.join(first), both, "joined again it is the same");
                    let strong = if i < j { two(a) } else { first };
                    assert_eq!(first.join(two(a)), strong);
                }
            }
        }
        assert_eq!(Debts::default().basis(), None);
        for (&a, &b) in Owed::ALL.iter().zip(Owed::ALL.iter().skip(1)) {
            for one in MADE {
                let both = one(a).join(one(b)).debts();
                assert_eq!(both.less(|o| o == a).basis(), Some(one(b)));
                assert_eq!(both.less(|o| o == b).basis(), Some(one(a)));
                assert!(both.less(|o| o == a || o == b).is_empty());
                assert_eq!(both.less(|_| false), both);
            }
        }
        // what the payload of `Several` cannot be: no debt, or one
        assert_eq!(SeveralDebts::new(Debts::default()), None);
        for one in MADE {
            assert_eq!(SeveralDebts::new(one(Owed::RailEnd).debts()), None);
        }
        assert!(Basis::Measured.debts().is_empty());
    }

    /// What a record costs: a set is twelve words, so an accuracy record is fourteen.
    #[test]
    fn a_record_is_fourteen_words() {
        assert_eq!(size_of::<Debts>(), 96);
        assert_eq!(size_of::<Basis>(), 104);
        assert_eq!(size_of::<super::super::Recorded>(), 112);
    }
}
