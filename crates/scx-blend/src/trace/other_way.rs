// Written for solidcorex. Apache-2.0.
//! A closed-form run read with its two supports in the other order (row `PF9139`,
//! `geom::other_way`): every value told per support or per rail goes with its support.
//!
//! Each struct is taken apart in full: a field added later does not compile here until it is
//! decided whether it goes with a support.

use scx_surface::blend::RailSpan;

use super::{HeldAt, Run, SeamCross, room::Room};
use crate::Leave;
use crate::closed::{Closed, Pole};

/// `[a, b]` as `[b, a]`.
fn swap<T>([a, b]: [T; 2]) -> [T; 2] {
    [b, a]
}

impl Leave {
    fn other_way(&self) -> Self {
        let Self {
            rail,
            end,
            t,
            point,
            bound,
            edge,
            at,
            on_edge,
            gap,
            onto,
            vertex,
            smooth,
            slight,
            owed,
            contact,
            beside,
        } = *self;
        Self {
            rail: 1 - rail,
            end,
            t,
            point,
            bound,
            edge,
            at,
            on_edge,
            gap,
            onto,
            vertex,
            smooth,
            slight,
            owed,
            contact,
            beside,
        }
    }
}

impl Closed {
    fn other_way(&self) -> Self {
        let Self {
            bound,
            fit,
            leaves,
            pole,
            still,
            held,
        } = self;
        Self {
            bound: *bound,
            fit: *fit,
            leaves: leaves.iter().map(Leave::other_way).collect(),
            pole: pole.map(|Pole { rail, point, uv }| Pole {
                rail: 1 - rail,
                point,
                uv,
            }),
            still: *still,
            held: held.clone(),
        }
    }
}

impl Run {
    /// This run with its supports in the other order. `None` for one that holds a net's own
    /// records (joints, tangent closes, contacts, valleys), which no closed form does, or whose
    /// closed form has no exact reverse.
    pub(crate) fn other_way(&self) -> Option<Self> {
        let Self {
            pieces,
            stops,
            cut,
            faces,
            blend,
            spans,
            rails,
            ends,
            exact,
            closed,
            joints,
            closes,
            past,
            sampled,
            exits,
            held,
            exit_past_end,
            wedge_unkept,
            met_along,
            fold,
            rim,
            on_meeting,
            unrolled,
            proofs,
            lims,
            room,
            held_at,
            tol,
            swapped,
            ruled,
            continued,
            stalls,
            walls_end,
            turn_end,
            handed,
            rolls_on,
            chain_on,
            retried,
            grown,
            join_cuts,
            feet,
            cones,
            radial,
            stations,
            contacts,
            folds,
            seam_crosses,
            valleys,
            seam_station,
            sheet_exits,
            creased,
            joined,
        } = self;
        if !joints.is_empty()
            || closes.iter().any(Option::is_some)
            || !contacts.is_empty()
            || !valleys.is_empty()
        {
            return None;
        }
        // a closed form faces as its support 0 does: it turns where the ball is on different
        // sides of the two supports' own normals
        let [s0, s1] = blend.supports();
        let exact = match exact {
            Some(round) if s0.side() != s1.side() => Some(round.reversed()?),
            same => same.clone(),
        };
        Some(Self {
            pieces: pieces.clone(),
            stops: *stops,
            cut: cut.clone(),
            joined: *joined,
            faces: swap(*faces),
            blend: blend.other_way(),
            spans: spans.iter().map(RailSpan::other_way).collect(),
            rails: swap(*rails),
            ends: swap(*ends),
            exact,
            closed: closed.as_ref().map(Closed::other_way),
            joints: Vec::new(),
            closes: [None; 2],
            past: swap(*past),
            sampled: *sampled,
            exits: *exits,
            held: held.clone(),
            exit_past_end: *exit_past_end,
            wedge_unkept: *wedge_unkept,
            met_along: *met_along,
            fold: *fold,
            rim: *rim,
            on_meeting: *on_meeting,
            unrolled: swap(*unrolled),
            proofs: *proofs,
            lims: *lims,
            room: room.map(
                |Room {
                     caps,
                     grown,
                     periods,
                 }| Room {
                    caps,
                    grown: swap(grown),
                    periods: swap(periods),
                },
            ),
            held_at: held_at.map(
                |HeldAt {
                     distances,
                     scale,
                     law,
                 }| HeldAt {
                    distances: swap(distances),
                    scale,
                    law: law.other_way(),
                },
            ),
            tol: *tol,
            swapped: swap(*swapped),
            ruled: swap(*ruled),
            continued: swap(*continued),
            stalls: *stalls,
            walls_end: *walls_end,
            turn_end: *turn_end,
            handed: *handed,
            rolls_on: *rolls_on,
            chain_on: *chain_on,
            retried: *retried,
            grown: *grown,
            join_cuts: *join_cuts,
            feet: feet.map(|f| f.map(|(v, feet, own)| (v, swap(feet), own))),
            cones: *cones,
            radial: *radial,
            stations: stations.clone(),
            contacts: Vec::new(),
            folds: *folds,
            seam_crosses: seam_crosses.map(|c| {
                c.map(
                    |SeamCross {
                         rail,
                         seam,
                         onto,
                         foot,
                         at,
                         bound,
                         vertex,
                     }| SeamCross {
                        rail: 1 - rail,
                        seam,
                        onto,
                        foot,
                        at,
                        bound,
                        vertex,
                    },
                )
            }),
            valleys: Vec::new(),
            seam_station: *seam_station,
            sheet_exits: swap(sheet_exits.clone()),
            creased: *creased,
        })
    }
}
