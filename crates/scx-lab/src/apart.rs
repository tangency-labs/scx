// Written for solidcorex. Apache-2.0.
//! How two shapes of a case stand to each other (PF9590: the near miss of the CAD acid tests'
//! orrery): clear of each other by a known distance, or overlapping.
//!
//! - `expect(a, #{ apart: [b, d, tol] })`: the insides of `a` and `b` share nothing and the least
//!   distance between them is `d`, to within `tol` (mm);
//! - `expect(a, #{ overlaps: b })`: they share material.
//!
//! `d` is derived outside both kernels. Each kernel is asked its own distance query, and both
//! answers are judged by one rule ([`unmet`]): the whole of the bracket the kernel states has to
//! lie within the allowance, and an answer left undecided meets nothing.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | the distance | `scx_bodyq::contact`, its gap | `Body::boundary_distance` |
//! | nothing shared | `scx_bodyq::contact`, its interiors | `Body::interiors_disjoint` |
//! | material shared | the same | `Body::penetration`, a depth proved above 0 |
//!
//! solidcore's are the queries under SolidCraft's interference check and motion study.

use scx_bodyq::{ContactError, Interiors};
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_surface::Aim;

/// How wide a bracket the kernels are asked for where a script only asks for an overlap (mm).
const OVERLAP_WIDTH: f64 = 1e-6;

/// How a script says two shapes stand.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Stand {
    /// Nothing shared, and this far apart.
    Clear {
        /// The least distance (mm).
        distance: f64,
        /// Its allowance (mm), above 0.
        tol: f64,
    },
    /// Material shared.
    Overlap,
}

impl Stand {
    /// How wide a bracket of the distance a kernel is asked for: a quarter of the allowance.
    #[must_use]
    pub fn width(&self) -> f64 {
        match self {
            Self::Clear { tol, .. } => tol / 4.0,
            Self::Overlap => OVERLAP_WIDTH,
        }
    }
}

/// An expectation of two shapes: the other one and how they stand.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Apart {
    /// The other shape's node.
    pub to: usize,
    /// How the two stand.
    pub stand: Stand,
}

/// What a kernel says of two shapes.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Seen {
    /// The least and the most the distance between their boundaries can be.
    pub distance: Option<[f64; 2]>,
    /// Whether they share material; `None` where it is not decided.
    pub overlap: Option<bool>,
    /// The query's error, where it gave one.
    pub error: Option<String>,
}

/// Why what a kernel says does not meet what the script says, in words.
#[must_use]
pub fn unmet(want: &Stand, seen: &Seen) -> Option<String> {
    let met = match *want {
        Stand::Clear { distance, tol } => {
            seen.overlap == Some(false)
                && seen
                    .distance
                    .is_some_and(|[lo, hi]| lo >= distance - tol && hi <= distance + tol)
        }
        Stand::Overlap => seen.overlap == Some(true),
    };
    if met {
        return None;
    }
    let share = match seen.overlap {
        Some(true) => "overlapping",
        Some(false) => "clear",
        None => "undecided whether they overlap",
    };
    let far = seen.distance.map_or_else(String::new, |[lo, hi]| {
        format!(", {lo:.9} to {hi:.9} apart")
    });
    let why = seen
        .error
        .as_ref()
        .map_or_else(String::new, |e| format!(" ({e})"));
    let asked = match want {
        Stand::Clear { distance, tol } => format!("clear by {distance} within {tol}"),
        Stand::Overlap => "overlapping".to_string(),
    };
    Some(format!("{share}{far}{why}, expected {asked}"))
}

/// The outcome of a valid body with two shapes a kernel states stand the other way ([`contrary`]).
pub const CONTRARY: &str = "stands_otherwise";

/// Whether a kernel states the contrary of what the script says: clear where the two overlap, or
/// overlapping where they are clear. That is a wrong answer, and an undecided one is not: the two
/// have outcomes of their own, so a point known to be undecided does not take the wrong one for it.
#[must_use]
pub fn contrary(want: &Stand, seen: &Seen) -> bool {
    seen.overlap == Some(matches!(want, Stand::Clear { .. }))
}

/// What scx says of `a` and `b`, asked as finely as `want` needs.
#[must_use]
pub fn seen(a: &Brep, b: &Brep, want: &Stand, stop: &Stop) -> Seen {
    match scx_bodyq::contact(
        a,
        b,
        Aim::Width(want.width()),
        &mut Budget::unlimited(),
        stop,
    ) {
        Ok(c) => Seen {
            distance: Some([c.closest.gap.lower(), c.closest.gap.upper()]),
            overlap: match c.interiors {
                Interiors::Overlap => Some(true),
                Interiors::Disjoint => Some(false),
                Interiors::Undecided => None,
            },
            error: None,
        },
        Err(e) => Seen {
            distance: match &e {
                ContactError::Short { reached, .. } => {
                    Some([reached.gap.lower(), reached.gap.upper()])
                }
                ContactError::Query(_) => None,
            },
            overlap: None,
            error: Some(e.to_string()),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn says(lo: f64, hi: f64, overlap: Option<bool>) -> Seen {
        Seen {
            distance: Some([lo, hi]),
            overlap,
            error: None,
        }
    }

    #[test]
    fn a_whole_bracket_has_to_lie_within_the_allowance() {
        let want = Stand::Clear {
            distance: 0.5,
            tol: 0.01,
        };
        assert_eq!(unmet(&want, &says(0.495, 0.505, Some(false))), None);
        for off in [
            says(0.48, 0.5, Some(false)),
            says(0.5, 0.52, Some(false)),
            says(0.5, 0.5, None),
            says(0.5, 0.5, Some(true)),
            Seen {
                overlap: Some(false),
                ..Seen::default()
            },
        ] {
            assert!(unmet(&want, &off).is_some(), "{off:?}");
        }
    }

    #[test]
    fn an_undecided_overlap_is_none() {
        assert_eq!(unmet(&Stand::Overlap, &says(0.0, 0.0, Some(true))), None);
        assert!(unmet(&Stand::Overlap, &says(0.0, 0.0, None)).is_some());
        assert!(unmet(&Stand::Overlap, &says(0.0, 1e-9, Some(false))).is_some());
    }

    #[test]
    fn only_a_stated_answer_is_contrary() {
        let clear = Stand::Clear {
            distance: 0.5,
            tol: 0.01,
        };
        for (want, overlap, is) in [
            (Stand::Overlap, Some(false), true),
            (Stand::Overlap, None, false),
            (Stand::Overlap, Some(true), false),
            (clear, Some(true), true),
            (clear, None, false),
            (clear, Some(false), false),
        ] {
            assert_eq!(contrary(&want, &says(0.0, 0.1, overlap)), is, "{want:?}");
        }
    }
}
