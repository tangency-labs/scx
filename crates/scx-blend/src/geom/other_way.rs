// Written for solidcorex. Apache-2.0.
//! A made-ready run read with its two supports in the other order (row `PF9139`).
//!
//! An edge's supports are in the order of its fins ([`crate::Run::faces`]), and the two edges a
//! support's seam makes of one rim can have their fins in opposite orders. A made face takes its
//! sides from its support 0, so one round's two pieces then have opposite sides and are no
//! pieces of one face. A group's member ([`super::groups`]) is therefore turned to the first
//! member's order before its face is built, everything told per support together.
//!
//! Each struct is taken apart in full: a field added later does not compile here until it is
//! decided whether it goes with a support.

use super::groups::{EndOwes, Item};
use super::{Chain, EndAt, Ready};
use crate::turned_back::TurnedBack;

/// The other of the two supports or rails.
const fn other(rail: usize) -> usize {
    1 - rail
}

/// `[a, b]` as `[b, a]`.
fn swap<T>([a, b]: [T; 2]) -> [T; 2] {
    [b, a]
}

impl Chain {
    /// The end faces crossed from rail 1's end to rail 0's. The face and edge a refusal names
    /// stay.
    fn other_way(&self) -> Self {
        let Self {
            faces,
            edges,
            head,
            feet,
        } = self;
        Self {
            faces: faces.iter().rev().copied().collect(),
            edges: edges.iter().rev().copied().collect(),
            head: *head,
            // one of each edge
            feet: feet.map(swap),
        }
    }
}

impl EndAt {
    /// This end with the rails numbered the other way round. `None` for a lens, which holds the
    /// next link's run, and a valley's piece, made only while its face is built.
    fn other_way(&self) -> Option<Self> {
        Some(match self {
            Self::Cuts(v, chain) => Self::Cuts(*v, chain.other_way()),
            Self::Spoke(v, f, at) => {
                let crate::runout::SpokeAt {
                    rail,
                    edge,
                    far,
                    across,
                    along,
                    beyond,
                    end,
                } = *at;
                let at = crate::runout::SpokeAt {
                    rail: other(rail),
                    edge,
                    far,
                    across,
                    along,
                    beyond,
                    end,
                };
                Self::Spoke(*v, *f, at)
            }
            Self::Crest(v, f, k) => Self::Crest(*v, *f, other(*k)),
            Self::OpenHermite(v, tangents) => Self::OpenHermite(*v, swap(*tangents)),
            // one place, face or plane for both rails
            Self::Join(..)
            | Self::Cut(..)
            | Self::Corner(..)
            | Self::Capped(..)
            | Self::OnPlane(..)
            | Self::Open(..)
            | Self::OpenCut(..)
            | Self::Square(..)
            | Self::Swept(..)
            | Self::Seam(..)
            | Self::JoinCut(..) => self.clone(),
            Self::Lens(..) | Self::Valley(..) => return None,
        })
    }
}

/// `t` with its rail numbered the other way round.
fn turned_back(t: TurnedBack) -> TurnedBack {
    let TurnedBack {
        rail,
        side,
        far,
        support,
        end_face,
        t,
        point,
        along,
    } = t;
    TurnedBack {
        rail: other(rail),
        side,
        far,
        support,
        end_face,
        t,
        point,
        along,
    }
}

impl Ready {
    /// This run's face made ready with its supports in the other order (module docs). `None`
    /// where an end is not turned ([`EndAt::other_way`]).
    pub(super) fn other_way(&self) -> Option<Self> {
        let Self {
            ends: [e0, e1],
            caps,
            crossed,
            mixed,
            turned,
            fills,
            along,
            overs,
            on_plane,
            exact,
            ahead,
            owed,
            busy,
        } = self;
        Some(Self {
            ends: [e0.other_way()?, e1.other_way()?],
            // a crest's cap names its support by its face
            caps: caps.clone(),
            crossed: *crossed,
            mixed: *mixed,
            turned: turned.map(|t| t.map(turned_back)),
            fills: *fills,
            along: *along,
            overs: swap(*overs),
            on_plane: on_plane.map(|p| p.map(swap)),
            // the surface is its run's to turn ([`Item::other_way`])
            exact: exact
                .as_ref()
                .map(|(round, rails)| (round.clone(), swap(rails.clone()))),
            ahead: *ahead,
            owed: swap(*owed),
            busy: busy.clone(),
        })
    }
}

impl EndOwes {
    /// What is owed at the same end of the same rail, numbered the other way round.
    const fn other_way(self) -> Self {
        let Self {
            rail,
            end,
            owed,
            gap,
        } = self;
        Self {
            rail: other(rail),
            end,
            owed,
            gap,
        }
    }
}

impl Item<'_> {
    /// A closed-form item with its supports in the other order: its run, what was made ready and
    /// what its ends owe, turned together. `None` where one of them is not turned
    /// ([`crate::Run::other_way`], [`Ready::other_way`]).
    pub(super) fn other_way(&self) -> Option<Self> {
        let Self {
            run,
            ready,
            net,
            proofs,
            owes,
        } = self;
        let turned = run.other_way()?;
        let mut ready = ready.other_way()?;
        let (round, _) = ready.exact.as_mut()?;
        *round = turned.exact()?;
        Some(Self {
            run: std::borrow::Cow::Owned(turned),
            ready,
            net: *net,
            proofs: *proofs,
            owes: owes.iter().map(|o| o.other_way()).collect(),
        })
    }
}

#[cfg(test)]
pub(super) use tests::turn_every;

#[cfg(test)]
mod tests;
