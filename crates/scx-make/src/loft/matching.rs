// Written for solidcorex. Apache-2.0.
// After solidcore at 303f928276: `solidcore-ops/src/sweep.rs` (`MatchedSection`,
// `match_loft_sections`, `match_loft_section_runs`), the matching a SolidCraft loft hands to
// another kernel (`crates/kernel/src/build.rs` `loft_numbered_loops_by`,
// `loft_numbered_runs_shown`). Changes: one call for both (the runs and connectors are the
// [`Loft`]'s and the sections'), over the match [`loft`](super::loft) itself makes; each section
// comes back in the frame the loft reads it in, not the plane it was given in. No `TooLarge`
// answer: scx matches sections of any size. Errors are typed.

//! [`matched_sections`]: a loft's sections as [`loft`](super::loft) matches them, for a caller
//! that builds the walls itself (task PF1635).

use scx_brep::op::Cx;
use scx_num::frame::Frame;
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;

use super::build::Loft;
use super::error::{LoftDefect, LoftError};
use super::rails::crossed;
use super::section::{Holds, Matched, Piece, Section, Way, matched, piece_sources};

use crate::error::MakeError;

/// One section of a loft as the loft matches it: segment `j` of every section of one loft
/// bounds the same wall, or the same run of walls.
#[derive(Debug, Clone, PartialEq)]
pub struct MatchedSection {
    /// The plane the loft reads the section in: the given plane's origin, its normal the one the
    /// loft's sections share (turned along the loft, toward the next section), and its `x` axis
    /// the first section's carried from plane to plane by the least rotation.
    pub frame: Frame,
    /// The loop in `frame`'s `x, y` coordinates, counter-clockwise about its normal, cut where
    /// the other sections' vertices land and started where the first section's segment 0 is.
    pub segments: Vec<Segment>,
    /// `joins[j]` where segment `j` goes on the run of one drawn curve of the segment before it
    /// (a closed section's first on its last): the same in every section. All `false` where no
    /// section knows its runs ([`Section::with_joins`]).
    pub joins: Vec<bool>,
    /// For each segment, the section's segments as given that it runs over, increasing (the pin's
    /// `MatchedSection::from`): one, or the parts an arc was drawn in
    /// ([`LoftRules::whole_curves`](super::LoftRules::whole_curves)), and any given segment of no length that comes
    /// after.
    pub sources: Vec<Vec<usize>>,
}

/// The `sections` of the [`loft`](super::loft) made `how` (its connectors; its ends ask nothing
/// of the match), or of [`loft_rails`](super::loft_rails) along `rails`, matched as the loft
/// matches them, without making it: for a caller that hands the loft to another kernel. Every
/// section has the same number of segments, and segment `j` of each bounds the same wall.
///
/// The match is the loft's first: a loft that comes out inside out and is made once more the
/// other way round (the [module](super::build)'s rule) matches its sections with the other normal.
///
/// # Errors
///
/// As [`loft_connectors`](super::loft_connectors): the loft's refusals for its sections, the
/// connectors and the rails' crossings of their planes.
pub fn matched_sections(
    sections: &[Section],
    how: &Loft,
    rails: &[NurbsCurve<3>],
    cx: &mut Cx<'_>,
) -> Result<Vec<MatchedSection>, MakeError> {
    how.rules.check()?;
    let to = Holds {
        unguided: false,
        apex: None,
        connectors: &how.connectors,
        corners: &[],
        motions: &[],
        rails: &crossed(rails),
        way: Way::Step,
        within: 0.0,
        piecewise: false,
        uncapped: false,
        again: false,
        rules: how.rules,
    };
    let zone = cx.doc.resolution().zone().mm();
    let mut budget = cx.budget();
    let made = matched(sections, to, zone, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let Matched {
        placed,
        joins,
        owed,
        ..
    } = made?;
    for owed in owed {
        cx.scratch.owe(owed, None);
    }
    let from = piece_sources(sections, &placed)?;
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let mut out = Vec::with_capacity(placed.len());
    for (p, sources) in placed.iter().zip(from) {
        let frame = Frame::from_axes(p.origin, p.a, p.n).map_err(|_| bad())?;
        let segments = p
            .pieces
            .iter()
            .map(Piece::segment)
            .collect::<Option<Vec<_>>>()
            .ok_or_else(bad)?;
        let joins = (0..segments.len())
            .map(|j| {
                joins
                    .as_ref()
                    .and_then(|on| on.get(j))
                    .copied()
                    .unwrap_or(false)
            })
            .collect();
        out.push(MatchedSection {
            frame,
            segments,
            joins,
            sources,
        });
    }
    Ok(out)
}
