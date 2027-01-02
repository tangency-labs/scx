// Written for solidcorex (docs/09-tolerances.md §5, docs/01-architecture.md §4.1).
//! Certificates: a stored claim, its proved bound, how it was proved and what it was
//! computed from, and the accuracy record that carries one.
//!
//! These live in layer 0 so that the NURBS, geometry and query layers can produce them.
//! The bound arithmetic is in this crate's interval modules and in the query layers.
//!
//! A [`Claim`] says *what* is bounded, not *whose*: the owner is wherever the record is
//! stored (an edge, a vertex, an edge use, or a span of a procedural surface's payload).
//! So the claim names no topology ids, which are defined two layers up. [`Reads`] names
//! the inputs by opaque keys that the body layer assigns: an entity changed in a draft is a
//! new entity with a new key, so a certificate never outlives its inputs.
//!
//! Exact kinds (a line on a plane, say) carry no record and no proof: there is no
//! `Method::Exact` with a bound of 0.

use crate::units::{Accuracy, Length};

mod debts;
mod fork;

pub use debts::{Debts, SeveralDebts};
pub use fork::{Decision, Estimate, Licence, Mark, MarkSampled, NoteId, Site, Stamp, Unproved};

/// What a certificate bounds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Claim {
    /// An edge use's parameter curve on its surface, against the edge's curve:
    /// `|S(p(t)) - C(t)|`.
    PcurveOnSurface,
    /// An edge's curve, against the intersection of its two faces' surfaces: the curve
    /// lies within the bound of `S1 ∩ S2`.
    CurveToIntersection,
    /// An edge's curve, against each of its faces' surfaces on its own: the curve lies within
    /// the bound of every one of them. It says nothing of `S1 ∩ S2`, which may be far away
    /// along surfaces that touch: a tangency's two real crossings lie `sqrt(bound R)` off
    /// (row `PF816`). [`Self::CurveToIntersection`] implies it.
    CurveOnSurfaces,
    /// A procedural surface's net (its stored approximant), against its definition, over
    /// one span.
    NetToDefinition,
    /// An edge's curve end, against the vertex at that end.
    EndsAtVertex(EdgeEnd),
    /// A predicate: the body is valid and its faces point outward.
    Outward,
    /// An edge use at a tangent end, backward (research 80 `BL52d`): the balls its round
    /// stands for there are within the bound of tangent to both supports. It does not bound
    /// the distance from the exact round, which the singular system there does not give.
    BackwardTangent,
    /// A curve cut to a face (research 86 `IN4b`): each place the curve enters or leaves the
    /// face is within the bound of the face's boundary, by the certified crossings of the
    /// curve with each boundary curve in the face's uv.
    CutAtBoundary,
}

/// An end of an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum EdgeEnd {
    /// Where the edge starts.
    Start,
    /// Where it ends.
    End,
}

/// How a bound was proved (`docs/09-tolerances.md` §5).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Method {
    /// Interval arithmetic with outward rounding.
    Interval,
    /// The convex hull of Bernstein (Bézier) coefficients.
    Bernstein,
    /// A Taylor model with an interval remainder.
    Taylor,
    /// A Krawczyk test: a unique root in a box, or none.
    Krawczyk,
}

/// The most inputs a certificate reads: an edge-use claim reads the parameter curve, the
/// surface and the edge's curve; an intersection claim the curve and two surfaces.
pub const MAX_READS: usize = 4;

/// The inputs a certificate was computed from, by key, in the order given. At most
/// [`MAX_READS`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Reads {
    keys: [u64; MAX_READS],
    len: u8,
}

impl Reads {
    /// No inputs (a predicate that reads the whole body).
    pub const NONE: Self = Self {
        keys: [0; MAX_READS],
        len: 0,
    };

    /// The inputs `keys`, or `None` when there are more than [`MAX_READS`].
    #[must_use]
    pub fn new(keys: &[u64]) -> Option<Self> {
        let len = u8::try_from(keys.len())
            .ok()
            .filter(|&n| usize::from(n) <= MAX_READS)?;
        let mut out = Self {
            keys: [0; MAX_READS],
            len,
        };
        for (d, s) in out.keys.iter_mut().zip(keys) {
            *d = *s;
        }
        Some(out)
    }

    /// The keys, in the order given.
    #[must_use]
    pub fn keys(&self) -> &[u64] {
        self.keys.get(..usize::from(self.len)).unwrap_or(&[])
    }
}

/// A stored claim and its proved bound: the true distance is at most `bound`, rounding
/// included.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cert {
    /// What is bounded.
    pub claim: Claim,
    /// The bound.
    pub bound: Length,
    /// How it was proved.
    pub method: Method,
    /// What it was computed from.
    pub reads: Reads,
}

/// Where a recorded accuracy came from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Basis {
    /// Measured by sampling: not a proof.
    Measured,
    /// Proved by the certificate.
    Certified(Cert),
    /// A conservative bound that is not yet proved, kept with the certificate that
    /// would prove it (a fallback trim on an offset or procedural-blend surface).
    Unproven(Cert),
    /// Taken from an imported file that cannot be measured.
    Stated,
    /// Built by a ported pin method that scx has not yet certified (04 §1, 12-01 Sampled
    /// tier): the accuracy is the pin method's own sampled check, not a bound, and `owed`
    /// names the proof that would make it one. Never presented, stored or used downstream as
    /// a bound; an entity computed from a Sampled one is Sampled ([`Basis::join`]).
    Sampled {
        /// The missing proof.
        owed: Owed,
    },
    /// Built where the caller defers ([`Proofs::defers`]: research 99, fast mode): a
    /// refinement-only proof of the bound was skipped at the caller's choice, and the accuracy
    /// is the bound the construction states (its own estimate), not a proved one. The
    /// construction need not be the one [`Proofs::Prove`] runs: a deferred blend net, offset
    /// net or meridian fit is the pin's sampled fit, with other knots (proof-later-review-1
    /// R1); what holds is Prove's topology, verdicts and refusals, the geometry within the
    /// stated estimate. `owed` names the skipped proof, which scx has: for some kinds it can
    /// run later on the body as built, for others (an offset net, a revolved offset's
    /// meridian, whose source no record carries) only by re-running the feature. Unlike
    /// [`Basis::Sampled`] it is no parity debt: under [`Proofs::Prove`] the same site
    /// certifies. Never presented, stored or used downstream as a bound; an entity computed
    /// from a Deferred one is Deferred ([`Basis::join`]).
    Deferred {
        /// The skipped proof.
        owed: Owed,
    },
    /// Made or touched by the sampled arm of a decision site ([`DecisionSite`], research 105,
    /// row PF3301) under [`Proofs::Sample`]: a branch (how many roots, inside or not, keep or
    /// split) was picked by the pin's samples, not proved. `owed` names the site's kind. Only a
    /// re-run of the feature under [`Proofs::Prove`] settles it. Never presented, stored or used
    /// downstream as proved; an entity computed from a Decided one is Decided
    /// ([`Basis::join`]). Never refused either: every consumer accepts it and passes it on
    /// with a typed warning (the owner, 12-12: indicate, never reject).
    Decided {
        /// The site's kind.
        owed: Owed,
    },
    /// Owes more than one proof (row PF7569): made by [`Basis::join`] of records that owe
    /// different ones, and by nothing else. A reader of one owed proof ([`Basis::owes`],
    /// [`Basis::decided`], [`Basis::owed`], [`Basis::deferred`]) is told of the leading one
    /// ([`Debts::lead`]); whoever states what a body owes reads them all ([`Basis::debts`]).
    Several(SeveralDebts),
}

/// Whether an operation proves the refinement-only bounds it records, or defers them
/// (research 99, fast mode), and whether it may also take the pin's sampled decisions
/// (research 104, proof-later-design-1). Carried per call in the operation's settings, never
/// in a global; a document is built under one mode, and a switch rebuilds it from its first
/// feature (proof-later-review-1 R7).
///
/// A site asks the mode by predicate, never by matching a variant: [`Proofs::defers`] where it
/// skips a refinement-only proof (true under [`Proofs::Defer`] and [`Proofs::Sample`]),
/// [`Proofs::samples`] where it takes a sampled decision (under [`Proofs::Sample`] only).
/// `cargo xtask lint` refuses the bare `Proofs::Defer` pattern outside this module and tests,
/// since it would miss [`Proofs::Sample`].
///
/// A deferred proof is only ever one whose answer is a recorded number; a proof whose answer
/// picks a branch (split, cross, inside, refuse) runs under Defer as under Prove. A decision
/// may read a deferred estimate only where that estimate lands on a record the body carries
/// (proof-later-review-1 R3); otherwise the site proves.
///
/// A stop is a stop under every mode: an operation that sees its [`Stop`](crate::budget::Stop)
/// set refuses `Cancelled` ([`Stopped`](crate::budget::Stopped)), never a partial or an
/// unproved answer (proof-later-review-1 R9).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum Proofs {
    /// Every bound recorded is proved ([`Basis::Certified`] where a site certifies).
    #[default]
    Prove,
    /// "Proof available": refinement-only proofs may be skipped, the bound the construction
    /// states recorded [`Basis::Deferred`], naming the skipped proof. Decisions, topology and
    /// refusals as under [`Proofs::Prove`].
    Defer,
    /// [`Proofs::Defer`], and at named sites the pin's sampled decision in place of a proved
    /// one (research 104, row PF3301). Until a site samples, the same as [`Proofs::Defer`].
    Sample,
}

impl Proofs {
    /// Every mode, for a reader that names one by its `Debug` (a recorded call's settings).
    pub const ALL: [Self; 3] = [Self::Prove, Self::Defer, Self::Sample];

    /// Whether every proof runs ([`Proofs::Prove`]).
    #[must_use]
    pub const fn proves(self) -> bool {
        matches!(self, Self::Prove)
    }

    /// Whether refinement-only proofs are skipped ([`Proofs::Defer`] or [`Proofs::Sample`]):
    /// the test every deferring site asks.
    #[must_use]
    pub const fn defers(self) -> bool {
        !self.proves()
    }

    /// Whether the pin's sampled decisions are taken at named sites ([`Proofs::Sample`]).
    #[must_use]
    pub const fn samples(self) -> bool {
        matches!(self, Self::Sample)
    }
}

impl Basis {
    /// The proof owed, where the basis is [`Basis::Sampled`] (parity debt). A
    /// [`Basis::Deferred`] record gives `None` here: see [`Basis::deferred`] and
    /// [`Basis::owes`].
    #[must_use]
    pub fn owed(&self) -> Option<Owed> {
        match self.lead() {
            Self::Sampled { owed } => Some(owed),
            _ => None,
        }
    }

    /// The proof skipped, where the basis is [`Basis::Deferred`].
    #[must_use]
    pub fn deferred(&self) -> Option<Owed> {
        match self.lead() {
            Self::Deferred { owed } => Some(owed),
            _ => None,
        }
    }

    /// The decision site's kind, where the basis is [`Basis::Decided`].
    #[must_use]
    pub fn decided(&self) -> Option<Owed> {
        match self.lead() {
            Self::Decided { owed } => Some(owed),
            _ => None,
        }
    }

    /// The proof missing for the accuracy to be a bound: a [`Basis::Sampled`] record's debt,
    /// a [`Basis::Deferred`] record's skipped proof or a [`Basis::Decided`] record's site
    /// (research 105 §5.1, R6: so transforms and placement keep a decision's mark).
    #[must_use]
    pub fn owes(&self) -> Option<Owed> {
        match self.lead() {
            Self::Sampled { owed } | Self::Deferred { owed } | Self::Decided { owed } => Some(owed),
            Self::Measured
            | Self::Certified(_)
            | Self::Unproven(_)
            | Self::Stated
            | Self::Several(_) => None,
        }
    }

    /// The proved certificate, where the accuracy is a proved bound: [`Basis::Certified`]
    /// only.
    #[must_use]
    pub const fn proof(&self) -> Option<Cert> {
        match *self {
            Self::Certified(c) => Some(c),
            _ => None,
        }
    }

    /// The basis with its certificate, proved or not, taken through `f`; a basis that carries
    /// none stays as it is. Whether what `f` states still holds is the caller's to know: a
    /// certificate that the change leaves unproved goes through [`Basis::unproven`] first.
    #[must_use]
    pub fn map_cert(self, f: impl FnOnce(Cert) -> Cert) -> Self {
        // every kind by name, so that a new one has to say whether it carries a certificate
        match self {
            Self::Certified(c) => Self::Certified(f(c)),
            Self::Unproven(c) => Self::Unproven(f(c)),
            kept @ (Self::Measured
            | Self::Stated
            | Self::Sampled { .. }
            | Self::Deferred { .. }
            | Self::Decided { .. }
            | Self::Several(_)) => kept,
        }
    }

    /// The basis with nothing proved by its certificate any more: [`Basis::Certified`] becomes
    /// [`Basis::Unproven`] with the same certificate, the one that would prove it. Any other
    /// basis stays as it is.
    #[must_use]
    pub const fn unproven(self) -> Self {
        match self {
            Self::Certified(c) => Self::Unproven(c),
            kept @ (Self::Unproven(_)
            | Self::Measured
            | Self::Stated
            | Self::Sampled { .. }
            | Self::Deferred { .. }
            | Self::Decided { .. }
            | Self::Several(_)) => kept,
        }
    }

    /// The basis itself, the leading debt of one that owes several ([`Debts::lead`]).
    #[must_use]
    pub fn lead(self) -> Self {
        match self {
            Self::Several(several) => several.debts().lead().unwrap_or(self),
            _ => self,
        }
    }

    /// Every proof the basis owes, none where it owes nothing.
    #[must_use]
    pub fn debts(self) -> Debts {
        Debts::of(self)
    }

    /// The basis of a value computed from two recorded ones, where `self` is the one the
    /// caller keeps: every proof either owes, whatever kind it is (row PF7569), so a value
    /// read from an entity that owes one owes it too; `self` where `other` owes nothing.
    #[must_use]
    pub fn join(self, other: Self) -> Self {
        match (self.owes().is_some(), other.owes().is_some()) {
            (_, false) => self,
            (false, true) => other,
            (true, true) => self.debts().with(other.debts()).basis().unwrap_or(self),
        }
    }
}

// `Owed` and its maps, from the table in `cert/owed.rs`: one line a kind (its name, its fixed
// code and word in a body record, its pin method and its class, research 105 §2.1), its doc in `cert/owed/<Name>.md`, so
// two branches each adding a kind merge without a conflict (`.gitattributes` merges that
// file as a union of lines). Nothing here names a kind.
macro_rules! owed_kinds {
    ($( $name:ident = $code:literal, $word:literal, $pin:literal, $class:ident $(($how:ident))?; )+) => {
        /// A named missing proof: why a [`Basis::Sampled`] result is not certified yet. A
        /// closed enum, one variant per proof step a port owes, so the ledger (`cargo xtask
        /// sampled-ledger`) counts sites and cases per kind and certification is queued by
        /// kind. A port that owes a proof no variant names adds one: a line of `cert/owed.rs`
        /// and its doc in `cert/owed/<Name>.md`. Its doc says what is sampled, then `Owed: `
        /// and the proof that would certify it, which the ledger prints; its pin method is
        /// [`Owed::pin_method`]. A kind no library code gives says `Unused: ` and why it
        /// stays, last. `cargo xtask lint` holds every kind to this.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub enum Owed {
            $(
                #[doc = include_str!(concat!("owed/", stringify!($name), ".md"))]
                $name,
            )+
        }

        impl Owed {
            /// Every kind, in order.
            pub const ALL: [Self; [$( stringify!($name) ),+].len()] = [$( Self::$name ),+];

            /// The kind's name, as count files and warnings print it (`owed=<name>`).
            #[must_use]
            pub const fn name(self) -> &'static str {
                match self {
                    $( Self::$name => stringify!($name), )+
                }
            }

            /// The pin function a port owing this proof follows, where a builder of the proof
            /// starts reading: its key in the pin function ledger
            /// (`docs/research/88-data/pin_fn_ledger.tsv`, which gives its file and line), or
            /// `crates/<crate>/src/<file>.rs::<fn>` for a function of the application beside
            /// the pin, which that ledger does not cover.
            #[must_use]
            pub const fn pin_method(self) -> &'static str {
                match self {
                    $( Self::$name => $pin, )+
                }
            }

            /// The kind's number in a body record (`scx-record`): fixed once given, never reused.
            #[must_use]
            pub const fn record_code(self) -> u16 {
                match self {
                    $( Self::$name => $code, )+
                }
            }

            /// The kind's word in a text body record (`scx-record`): fixed once given.
            #[must_use]
            pub const fn record_word(self) -> &'static str {
                match self {
                    $( Self::$name => $word, )+
                }
            }

            /// The kind with record number `code`, the inverse of [`Owed::record_code`].
            #[must_use]
            pub const fn from_record_code(code: u16) -> Option<Self> {
                match code {
                    $( $code => Some(Self::$name), )+
                    _ => None,
                }
            }

            /// The kind with record word `word`, the inverse of [`Owed::record_word`].
            #[must_use]
            pub fn from_record_word(word: &str) -> Option<Self> {
                match word {
                    $( $word => Some(Self::$name), )+
                    _ => None,
                }
            }

            /// Whether the kind is a debt with no certified path yet (class `pending`,
            /// "certified path pending", research 105 §2.3): its sites write
            /// [`Basis::Sampled`] under every mode, [`Proofs::Prove`] included, softened, with
            /// the sampled warning. The pending kinds are exactly where Prove is not strict yet.
            #[must_use]
            pub const fn pending(self) -> bool {
                match self {
                    $( Self::$name => owed_class!(@pending $class), )+
                }
            }

            /// The site of a bound or decision kind; `None` for a debt (`pending`) kind, which
            /// cannot be forked.
            #[must_use]
            pub const fn site(self) -> Option<Site> {
                match self {
                    $( Self::$name => owed_class!(@site $name $class), )+
                }
            }
        }

        // The table's record codes and words must each be unique (a union merge of two edits
        // to one line keeps both; a name twice is already an error, "defined multiple times").
        // One constant a kind and check, so the build error names the kind (`evaluation of
        // constant `owed_unique::code::<Name>` failed`) and the message the check.
        #[allow(non_upper_case_globals)]
        mod owed_unique {
            const CODES: [u16; [$( $code ),+].len()] = [$( $code ),+];
            const WORDS: [&str; [$( $word ),+].len()] = [$( $word ),+];
            pub mod code {
                $(
                    pub const $name: () = assert!(
                        super::super::unique::count_code(&super::CODES, $code) == 1,
                        "two lines of cert/owed.rs share this kind's record code (a union merge of edits to one line keeps both): remove the stale duplicate line"
                    );
                )+
            }
            pub mod word {
                $(
                    pub const $name: () = assert!(
                        super::super::unique::count_str(&super::WORDS, $word) == 1,
                        "two lines of cert/owed.rs share this kind's record word (a union merge of edits to one line keeps both): remove the stale duplicate line"
                    );
                )+
            }
            const _: () = {
                $( let () = code::$name; let () = word::$name; )+
            };
        }

        owed_sites! { [] [] $( $name $class $(($how))?; )+ }
    };
}

/// The uniqueness checks of `owed_kinds!`, `const` so the build runs them.
mod unique {
    /// How many of `all` equal `x`.
    pub(super) const fn count_code(all: &[u16], x: u16) -> usize {
        let mut n = 0;
        let mut rest = all;
        while let [first, tail @ ..] = rest {
            if *first == x {
                n += 1;
            }
            rest = tail;
        }
        n
    }

    /// Whether the byte strings `a` and `b` are equal.
    const fn same(mut a: &[u8], mut b: &[u8]) -> bool {
        loop {
            match (a, b) {
                ([], []) => return true,
                ([x, ra @ ..], [y, rb @ ..]) if *x == *y => {
                    a = ra;
                    b = rb;
                }
                _ => return false,
            }
        }
    }

    /// How many of `all` equal `x`.
    pub(super) const fn count_str(all: &[&str], x: &str) -> usize {
        let mut n = 0;
        let mut rest = all;
        while let [first, tail @ ..] = rest {
            if same(first.as_bytes(), x.as_bytes()) {
                n += 1;
            }
            rest = tail;
        }
        n
    }

    #[cfg(test)]
    mod tests {
        use super::{count_code, count_str};

        #[test]
        fn counts_find_a_duplicate() {
            assert_eq!(count_code(&[1, 2, 3], 2), 1);
            assert_eq!(count_code(&[1, 2, 2], 2), 2);
            assert_eq!(count_code(&[1, 257, 258], 2), 0);
            assert_eq!(count_str(&["a", "ab", "b"], "ab"), 1);
            assert_eq!(count_str(&["ab", "ab"], "ab"), 2);
            assert_eq!(count_str(&["abc"], "ab"), 0);
        }

        #[test]
        fn the_table_has_no_duplicates() {
            for k in super::super::Owed::ALL {
                assert_eq!(
                    super::super::Owed::from_record_code(k.record_code()),
                    Some(k)
                );
                assert_eq!(
                    super::super::Owed::from_record_word(k.record_word()),
                    Some(k)
                );
            }
        }
    }
}

// One kind's class, read by `owed_kinds!`: an unknown class matches no arm and fails the build.
macro_rules! owed_class {
    (@pending pending) => {
        true
    };
    (@pending bound) => {
        false
    };
    (@pending decision) => {
        false
    };
    (@site $name:ident pending) => {
        None
    };
    (@site $name:ident bound) => {
        Some(Site::Bound(BoundSite::$name))
    };
    (@site $name:ident decision) => {
        Some(Site::Decision(DecisionSite::$name))
    };
    (@in_place in_place) => {
        true
    };
    (@in_place rerun) => {
        false
    };
}

// The site enums of `owed_kinds!`: the table's lines sorted by class into bound and decision
// lists, one line a step (the crate's recursion limit covers the table).
macro_rules! owed_sites {
    ([$( $b:ident $how:ident; )*] [$( $d:ident; )*]) => {
        /// A named bound site (B, research 105 §2.1): the sampled arm states its own estimate
        /// in place of a proved bound, recorded [`Basis::Deferred`]; decisions, topology and
        /// refusals as Prove. One per `bound(..)` line of `cert/owed.rs`.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub enum BoundSite {
            $(
                #[doc = concat!("The site of [`Owed::", stringify!($b), "`].")]
                $b,
            )*
        }

        impl BoundSite {
            /// Every bound site, in the table's order.
            pub const ALL: [Self; <[&str]>::len(&[$( stringify!($b) ),*])] = [$( Self::$b ),*];

            /// The site's kind.
            #[must_use]
            pub const fn owed(self) -> Owed {
                match self {
                    $( Self::$b => Owed::$b, )*
                }
            }

            /// Whether F4 can prove the estimate on the body as built (`in_place`), or only a
            /// re-run settles it (`rerun`: the source is a feature input, proof-later-review-1
            /// R1).
            #[must_use]
            pub const fn in_place(self) -> bool {
                match self {
                    $( Self::$b => owed_class!(@in_place $how), )*
                }
            }
        }

        /// A named decision site (C, research 105 §2.1): the sampled arm picks a branch (how
        /// many roots, inside or not, keep or split) by the pin's samples, recorded
        /// [`Basis::Decided`]; settled only by a re-run. One per `decision` line of
        /// `cert/owed.rs`.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub enum DecisionSite {
            $(
                #[doc = concat!("The site of [`Owed::", stringify!($d), "`].")]
                $d,
            )*
        }

        impl DecisionSite {
            /// Every decision site, in the table's order.
            pub const ALL: [Self; <[&str]>::len(&[$( stringify!($d) ),*])] = [$( Self::$d ),*];

            /// The site's kind.
            #[must_use]
            pub const fn owed(self) -> Owed {
                match self {
                    $( Self::$d => Owed::$d, )*
                }
            }
        }
    };
    ([$( $b:tt )*] [$( $d:tt )*] $name:ident pending; $( $rest:tt )*) => {
        owed_sites! { [$( $b )*] [$( $d )*] $( $rest )* }
    };
    ([$( $b:tt )*] [$( $d:tt )*] $name:ident bound($how:ident); $( $rest:tt )*) => {
        owed_sites! { [$( $b )* $name $how;] [$( $d )*] $( $rest )* }
    };
    ([$( $b:tt )*] [$( $d:tt )*] $name:ident decision; $( $rest:tt )*) => {
        owed_sites! { [$( $b )*] [$( $d )* $name;] $( $rest )* }
    };
}

include!("cert/owed.rs");

// No two kinds share a record code: a line merged in with a code another branch also took
// fails the build here.
const _: () = {
    let mut rest: &[Owed] = &Owed::ALL;
    while let [first, after @ ..] = rest {
        let mut others = after;
        while let [other, more @ ..] = others {
            assert!(
                first.record_code() != other.record_code(),
                "two Owed kinds share a record code"
            );
            others = more;
        }
        rest = after;
    }
};

impl Owed {
    /// The kind named `name`, the inverse of [`Owed::name`].
    #[must_use]
    pub fn from_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|o| o.name() == name)
    }
}

impl core::fmt::Display for Owed {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(self.name())
    }
}

/// An entity's recorded accuracy and its basis. Stored as `Option<Recorded>` on an edge,
/// a vertex or an edge use: `None` means within the body's resolution stamp.
///
/// An accuracy of zero on a basis that owes ([`Basis::owes`]) means the same: the entity had
/// no record, and one was made for the basis alone, to carry the mark. It is no claim that the
/// entity lies on its geometry exactly: a rail traced under [`Proofs::Sample`] stood 5.5e-7 mm
/// from the exact one with such a record. Read the number through [`Recorded::stated`] or
/// floored at the resolution, never as it is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Recorded {
    /// The accuracy; zero beside a debt states none ([`Recorded::stated`]).
    pub acc: Accuracy,
    /// Where it came from.
    pub basis: Basis,
}

impl Recorded {
    /// A [`Basis::Measured`] record of `length`, or `None` when `length` is no valid
    /// [`Accuracy`] (negative, NaN, or infinite).
    #[must_use]
    pub fn measured(length: Length) -> Option<Self> {
        Accuracy::new(length).map(|acc| Self {
            acc,
            basis: Basis::Measured,
        })
    }

    /// A [`Basis::Certified`] record of `bound` with [`Reads::NONE`], or `None` when `bound`
    /// is no valid [`Accuracy`] (negative, NaN, or infinite).
    #[inline]
    #[must_use]
    pub fn certified(claim: Claim, method: Method, bound: Length) -> Option<Self> {
        Accuracy::new(bound).map(|acc| Self {
            acc,
            basis: Basis::Certified(Cert {
                claim,
                bound,
                method,
                reads: Reads::NONE,
            }),
        })
    }

    /// The accuracy the record states, `None` where it states none and the entity lies within
    /// the body's resolution, as one with no record does: zero on a basis that owes (see the
    /// type).
    #[must_use]
    pub fn stated(&self) -> Option<Accuracy> {
        (self.acc > Accuracy::ZERO || self.basis.owes().is_none()).then_some(self.acc)
    }

    /// Whether the larger of the lengths of two records holds for what both are of. It does not
    /// where one states a length under `zone` and the other none ([`Self::stated`], or no
    /// record): the second lies within `zone`, the body's resolution, and no nearer that it says.
    #[must_use]
    pub fn larger_covers(a: Option<&Self>, b: Option<&Self>, zone: Length) -> bool {
        match (a.and_then(Self::stated), b.and_then(Self::stated)) {
            (Some(one), None) | (None, Some(one)) => one.length() >= zone,
            (Some(_), Some(_)) | (None, None) => true,
        }
    }

    /// Whether an edge's or a vertex's record says more than none there does, `zone` being the
    /// body's resolution: a length past it, or a proof owed. None says "within the resolution"
    /// (01 §2.1), so a fact inside it is no reason to take another route. It is still the
    /// figure the mass integrals close the faces by, so it is kept (row PF8011).
    #[must_use]
    pub fn beyond(&self, zone: Length) -> bool {
        self.acc.length() > zone || self.basis.owes().is_some()
    }

    /// Whether the record tells a reader how the edge it is on was made: any but a length inside
    /// the resolution whose proof no longer holds ([`Basis::Unproven`]), as a turn leaves of a
    /// certificate it does not follow. That is the figure the mass integrals need, and to any
    /// other reader what none says (row PF8011).
    #[must_use]
    pub fn tells(&self, zone: Length) -> bool {
        self.beyond(zone) || !matches!(self.basis, Basis::Unproven(_))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_hold_at_most_four_keys_in_order() {
        assert_eq!(
            Reads::new(&[3, 1, 2]).map(|r| r.keys().to_vec()),
            Some(vec![3, 1, 2])
        );
        assert_eq!(Reads::new(&[1, 2, 3, 4, 5]), None);
        assert_eq!(Reads::new(&[]), Some(Reads::NONE));
        assert!(Reads::NONE.keys().is_empty());
        assert_ne!(Reads::new(&[1, 2]), Reads::new(&[2, 1]));
    }

    /// Row PF8011: which records say more than none does, and which say how an edge was made.
    #[test]
    fn a_length_inside_the_resolution_says_what_none_does() {
        let zone = Length::from_mm(1.0e-5);
        let cert = |bound| Cert {
            claim: Claim::CurveOnSurfaces,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        };
        let owed = Owed::PointClass;
        for (mm, beyond) in [(1.0e-6, false), (1.0e-5, false), (1.1e-5, true)] {
            let bound = Length::from_mm(mm);
            for (basis, owes, tells) in [
                (Basis::Certified(cert(bound)), false, true),
                (Basis::Unproven(cert(bound)), false, false),
                (Basis::Measured, false, true),
                (Basis::Sampled { owed }, true, true),
            ] {
                let acc = Accuracy::new(bound).unwrap_or(Accuracy::ZERO);
                let rec = Recorded { acc, basis };
                assert_eq!(rec.beyond(zone), beyond || owes, "{rec:?}");
                assert_eq!(rec.tells(zone), beyond || tells, "{rec:?}");
            }
        }
    }

    #[test]
    fn a_record_carries_its_certificate() {
        let cert = Cert {
            claim: Claim::EndsAtVertex(EdgeEnd::End),
            bound: Length::from_mm(1.0e-6),
            method: Method::Interval,
            reads: Reads::new(&[10, 11]).unwrap_or(Reads::NONE),
        };
        let rec = Recorded {
            acc: Accuracy::new(Length::from_mm(1.0e-6)).unwrap_or(Accuracy::ZERO),
            basis: Basis::Certified(cert),
        };
        assert!(matches!(rec.basis, Basis::Certified(c) if c.reads.keys() == [10, 11]));
    }

    /// Every kind of basis without a certificate.
    fn without_certificate() -> [Basis; 6] {
        let [rib, seam] = [Owed::RibTrace, Owed::TraceAtSeam];
        let several = Basis::Sampled { owed: rib }.join(Basis::Sampled { owed: seam });
        assert!(matches!(several, Basis::Several(_)));
        [
            Basis::Measured,
            Basis::Stated,
            Basis::Sampled { owed: rib },
            Basis::Deferred { owed: rib },
            Basis::Decided { owed: rib },
            several,
        ]
    }

    #[test]
    fn a_certificate_is_changed_in_place_and_nothing_else_is() {
        let cert = Cert {
            claim: Claim::CurveToIntersection,
            bound: Length::from_mm(1.0e-6),
            method: Method::Krawczyk,
            reads: Reads::new(&[10, 11]).unwrap(),
        };
        let wider = |c: Cert| Cert {
            claim: Claim::CurveOnSurfaces,
            bound: c.bound * 2.0,
            ..c
        };
        let want = Cert {
            claim: Claim::CurveOnSurfaces,
            bound: Length::from_mm(2.0e-6),
            ..cert
        };
        assert_eq!(
            Basis::Certified(cert).map_cert(wider),
            Basis::Certified(want)
        );
        assert_eq!(Basis::Unproven(cert).map_cert(wider), Basis::Unproven(want));
        for basis in without_certificate() {
            let same = basis.map_cert(|_| panic!("{basis:?} has no certificate"));
            assert_eq!(same, basis);
        }
    }

    #[test]
    fn a_basis_made_unproven_keeps_its_certificate_and_every_debt() {
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(1.0e-7),
            method: Method::Bernstein,
            reads: Reads::new(&[7]).unwrap(),
        };
        for had in [Basis::Certified(cert), Basis::Unproven(cert)] {
            assert_eq!(had.unproven(), Basis::Unproven(cert));
            assert_eq!(had.unproven().proof(), None);
        }
        for basis in without_certificate() {
            assert_eq!(basis.unproven(), basis);
        }
    }

    /// A zero beside a debt states no accuracy; any other number, and a zero that owes
    /// nothing, is stated.
    #[test]
    fn a_zero_that_owes_states_no_accuracy() {
        let owed = Owed::PointClass;
        let small = Accuracy::new(Length::from_mm(1.0e-9)).unwrap();
        for basis in [
            Basis::Sampled { owed },
            Basis::Deferred { owed },
            Basis::Decided { owed },
        ] {
            let rec = |acc| Recorded { acc, basis };
            assert_eq!(rec(Accuracy::ZERO).stated(), None);
            assert_eq!(rec(small).stated(), Some(small));
        }
        let exact = Recorded {
            acc: Accuracy::ZERO,
            basis: Basis::Measured,
        };
        assert_eq!(exact.stated(), Some(Accuracy::ZERO));
    }

    #[test]
    fn sampled_leads_a_join_and_names_its_proof() {
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(1.0e-7),
            method: Method::Krawczyk,
            reads: Reads::NONE,
        };
        let rib = Basis::Sampled {
            owed: Owed::RibTrace,
        };
        let seam = Basis::Sampled {
            owed: Owed::TraceAtSeam,
        };
        for kept in [
            Basis::Measured,
            Basis::Stated,
            Basis::Certified(cert),
            Basis::Unproven(cert),
        ] {
            assert_eq!(kept.join(rib), rib);
            assert_eq!(rib.join(kept), rib);
            // Unproven and Measured are unchanged by a join of non-Sampled bases.
            assert_eq!(kept.join(Basis::Measured), kept);
            assert_eq!(kept.owed(), None);
        }
        assert_eq!(seam.join(rib), rib.join(seam));
        assert_eq!(seam.join(rib).owed(), Some(Owed::RibTrace));
        assert!(seam.join(rib).debts().iter().eq([rib, seam]));
        assert_eq!(rib.owed(), Some(Owed::RibTrace));
        for o in Owed::ALL {
            assert_eq!(Owed::from_name(o.name()), Some(o));
            assert_eq!(o.to_string(), o.name());
        }
        assert_eq!(Owed::from_name("ribtrace"), None);
    }

    /// Research 99 §5: Sampled leads Deferred, which leads the rest, each the lesser kind of two;
    /// one proof owed both ways is a debt.
    #[test]
    fn deferred_joins_below_sampled_and_above_the_rest() {
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(1.0e-7),
            method: Method::Krawczyk,
            reads: Reads::NONE,
        };
        let rib = Basis::Sampled {
            owed: Owed::RibTrace,
        };
        let [a, b] = [Owed::RibTrace, Owed::TraceAtSeam].map(|owed| Basis::Deferred { owed });
        let (lo, hi) = if a.deferred() < b.deferred() {
            (a, b)
        } else {
            (b, a)
        };
        for kept in [
            Basis::Measured,
            Basis::Stated,
            Basis::Certified(cert),
            Basis::Unproven(cert),
        ] {
            assert_eq!(kept.join(a), a);
            assert_eq!(a.join(kept), a);
            assert_eq!(kept.deferred(), None);
            assert_eq!(kept.owes(), None);
        }
        assert_eq!(a.join(rib), rib);
        assert_eq!(rib.join(a), rib);
        assert_eq!(hi.join(lo), lo.join(hi));
        assert_eq!(lo.join(hi).lead(), lo);
        assert!(hi.join(lo).debts().iter().eq([lo, hi]));
        assert_eq!(a.owed(), None);
        assert_eq!(a.deferred(), Some(Owed::RibTrace));
        assert_eq!(a.owes(), Some(Owed::RibTrace));
        assert_eq!(rib.deferred(), None);
        assert_eq!(rib.owes(), Some(Owed::RibTrace));
        assert_eq!(Proofs::default(), Proofs::Prove);
    }

    /// Research 105 §5.1: Decided leads Sampled, Deferred and the rest, each the lesser kind of
    /// two, the others kept beside it (row PF7569); `owes()` counts Decided (R6), `owed()` and `deferred()` do not.
    #[test]
    fn decided_joins_above_sampled() {
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(1.0e-7),
            method: Method::Krawczyk,
            reads: Reads::NONE,
        };
        let sampled = Basis::Sampled {
            owed: Owed::RibTrace,
        };
        let deferred = Basis::Deferred {
            owed: Owed::BlendNet,
        };
        let [a, b] = [Owed::FitWithin, Owed::OffsetFit].map(|owed| Basis::Decided { owed });
        let (lo, hi) = if a.decided() < b.decided() {
            (a, b)
        } else {
            (b, a)
        };
        for kept in [
            Basis::Measured,
            Basis::Stated,
            Basis::Certified(cert),
            Basis::Unproven(cert),
        ] {
            assert_eq!(kept.join(a), a);
            assert_eq!(a.join(kept), a);
            assert_eq!(kept.decided(), None);
        }
        for kept in [sampled, deferred, hi] {
            assert_eq!(kept.join(lo), lo.join(kept));
            assert_eq!(kept.join(lo).lead(), lo);
            assert!(kept.join(lo).debts().iter().eq([lo, kept]));
            let both = kept.join(lo);
            let one = (both.decided(), both.owed(), both.deferred(), both.owes());
            assert_eq!(one, (lo.decided(), None, None, lo.decided()));
        }
        assert_eq!(a.decided(), Some(Owed::FitWithin));
        assert_eq!(a.owes(), Some(Owed::FitWithin));
        assert_eq!((a.owed(), a.deferred(), a.proof()), (None, None, None));
        assert_eq!(Basis::Certified(cert).proof(), Some(cert));
        assert_eq!(Basis::Unproven(cert).proof(), None);
    }

    #[test]
    fn each_mode_answers_its_predicates() {
        // (mode, proves, defers, samples): Sample includes Defer (proof-later-design-1 §1)
        for (p, proves, defers, samples) in [
            (Proofs::Prove, true, false, false),
            (Proofs::Defer, false, true, false),
            (Proofs::Sample, false, true, true),
        ] {
            assert_eq!(p.proves(), proves, "{p:?}");
            assert_eq!(p.defers(), defers, "{p:?}");
            assert_eq!(p.samples(), samples, "{p:?}");
        }
    }

    #[test]
    fn each_kind_has_its_own_record_code_and_word() {
        for o in Owed::ALL {
            assert_eq!(Owed::from_record_code(o.record_code()), Some(o));
            assert_eq!(Owed::from_record_word(o.record_word()), Some(o));
            let w = o.record_word();
            assert!(!w.is_empty(), "{o}");
            assert!(
                w.bytes()
                    .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_'),
                "{o}: {w}"
            );
        }
        // The fixed codes the record has written since they were given.
        assert_eq!(Owed::RibTrace.record_code(), 0);
        assert_eq!(Owed::TangentTrace.record_code(), 117);
        assert_eq!(
            Owed::from_record_word("tangent_trace"),
            Some(Owed::TangentTrace)
        );
    }

    #[test]
    fn recorded_measured_validates_length_and_sets_measured_basis() {
        for mm in [0.0, 1.0e-6, 0.5, 12.25] {
            let length = Length::from_mm(mm);
            let rec = Recorded::measured(length).expect("non-negative finite length");
            assert_eq!(rec.basis, Basis::Measured);
            assert_eq!(rec.acc.length(), length);
            assert_eq!(rec.stated(), Some(rec.acc));
        }
        for bad in [-1.0e-9, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(Recorded::measured(Length::from_mm(bad)), None, "{bad}");
        }
    }

    #[test]
    fn recorded_certified_validates_bound_and_preserves_fields() {
        for (claim, method, mm) in [
            (Claim::PcurveOnSurface, Method::Interval, 0.0),
            (Claim::PcurveOnSurface, Method::Interval, -0.0),
            (Claim::CurveOnSurfaces, Method::Bernstein, 1.0e-6),
            (Claim::CurveOnSurfaces, Method::Taylor, 0.25),
        ] {
            let bound = Length::from_mm(mm);
            let rec = Recorded::certified(claim, method, bound).expect("valid bound");
            assert_eq!(rec.acc.length(), Length::from_mm(mm + 0.0));
            assert_eq!(rec.stated(), Some(rec.acc));
            let Basis::Certified(cert) = rec.basis else {
                panic!("expected Basis::Certified, got {:?}", rec.basis);
            };
            assert_eq!(cert.claim, claim);
            assert_eq!(cert.method, method);
            assert_eq!(cert.bound.mm().to_bits(), bound.mm().to_bits());
            assert_eq!(cert.reads, Reads::NONE);
        }
        for bad in [-1.0e-9, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                Recorded::certified(
                    Claim::PcurveOnSurface,
                    Method::Interval,
                    Length::from_mm(bad)
                ),
                None,
                "{bad}"
            );
        }
    }
}
