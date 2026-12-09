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
    /// Built under [`Proofs::Defer`] (research 99, fast mode): the construction is the one
    /// [`Proofs::Prove`] runs, but the refinement-only proof of its bound was skipped at the
    /// caller's choice, and the accuracy is the bound the construction states (its own
    /// estimate), not a proved one. `owed` names the skipped proof, which scx has and can run
    /// later on the same inputs. Unlike [`Basis::Sampled`] it is no parity debt: under
    /// [`Proofs::Prove`] the same site certifies. Never presented, stored or used downstream
    /// as a bound; an entity computed from a Deferred one is Deferred ([`Basis::join`]).
    Deferred {
        /// The skipped proof.
        owed: Owed,
    },
}

/// Whether an operation proves the refinement-only bounds it records, or defers them
/// (research 99, fast mode). Carried per call in the operation's settings, never in a global.
/// A deferred proof is only ever one whose answer is a recorded number; a proof whose answer
/// picks a branch (split, cross, inside, refuse) runs under both.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum Proofs {
    /// Every bound recorded is proved ([`Basis::Certified`] where a site certifies).
    #[default]
    Prove,
    /// Refinement-only proofs may be skipped: the bound the construction states is recorded
    /// [`Basis::Deferred`], naming the skipped proof.
    Defer,
}

impl Basis {
    /// The proof owed, where the basis is [`Basis::Sampled`] (parity debt). A
    /// [`Basis::Deferred`] record gives `None` here: see [`Basis::deferred`] and
    /// [`Basis::owes`].
    #[must_use]
    pub const fn owed(&self) -> Option<Owed> {
        match *self {
            Self::Sampled { owed } => Some(owed),
            _ => None,
        }
    }

    /// The proof skipped, where the basis is [`Basis::Deferred`].
    #[must_use]
    pub const fn deferred(&self) -> Option<Owed> {
        match *self {
            Self::Deferred { owed } => Some(owed),
            _ => None,
        }
    }

    /// The proof missing for the accuracy to be a bound: a [`Basis::Sampled`] record's debt or
    /// a [`Basis::Deferred`] record's skipped proof.
    #[must_use]
    pub const fn owes(&self) -> Option<Owed> {
        match *self {
            Self::Sampled { owed } | Self::Deferred { owed } => Some(owed),
            _ => None,
        }
    }

    /// The basis of a value computed from two recorded ones, where `self` is the one the
    /// caller keeps: Sampled dominates, then Deferred, so a value read from a Sampled entity is
    /// Sampled and one read from a Deferred entity (and none Sampled) is Deferred, each the
    /// lesser [`Owed`] of two of its kind, for determinism; otherwise `self`.
    #[must_use]
    pub fn join(self, other: Self) -> Self {
        match (self.owed(), other.owed()) {
            (Some(a), Some(b)) => Self::Sampled { owed: a.min(b) },
            (None, Some(owed)) => Self::Sampled { owed },
            (Some(_), None) => self,
            (None, None) => match (self.deferred(), other.deferred()) {
                (Some(a), Some(b)) => Self::Deferred { owed: a.min(b) },
                (None, Some(owed)) => Self::Deferred { owed },
                _ => self,
            },
        }
    }
}

// `Owed` and its maps, from the table in `cert/owed.rs`: one line a kind (its name, its fixed
// code and word in a body record, and its pin method), its doc in `cert/owed/<Name>.md`, so
// two branches each adding a kind merge without a conflict (`.gitattributes` merges that
// file as a union of lines). Nothing here names a kind.
macro_rules! owed_kinds {
    ($( $name:ident = $code:literal, $word:literal, $pin:literal; )+) => {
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

            /// The kind's byte in a body record (`scx-record`): fixed once given, never reused.
            #[must_use]
            pub const fn record_code(self) -> u8 {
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

            /// The kind with record byte `code`, the inverse of [`Owed::record_code`].
            #[must_use]
            pub const fn from_record_code(code: u8) -> Option<Self> {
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
        }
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
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Recorded {
    /// The accuracy.
    pub acc: Accuracy,
    /// Where it came from.
    pub basis: Basis,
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

    #[test]
    fn sampled_dominates_a_join_and_names_its_proof() {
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
        assert_eq!(seam.join(rib), rib);
        assert_eq!(rib.join(seam), rib);
        assert_eq!(rib.owed(), Some(Owed::RibTrace));
        for o in Owed::ALL {
            assert_eq!(Owed::from_name(o.name()), Some(o));
            assert_eq!(o.to_string(), o.name());
        }
        assert_eq!(Owed::from_name("ribtrace"), None);
    }

    /// Research 99 §5: Sampled over Deferred over the rest, each the lesser kind of two.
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
        assert_eq!(hi.join(lo), lo);
        assert_eq!(lo.join(hi), lo);
        assert_eq!(a.owed(), None);
        assert_eq!(a.deferred(), Some(Owed::RibTrace));
        assert_eq!(a.owes(), Some(Owed::RibTrace));
        assert_eq!(rib.deferred(), None);
        assert_eq!(rib.owes(), Some(Owed::RibTrace));
        assert_eq!(Proofs::default(), Proofs::Prove);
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
}
