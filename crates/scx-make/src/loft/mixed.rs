// Written for solidcorex. Apache-2.0.
// After SolidCraft's `crates/kernel/src/surfaces.rs` (`open_space_sections`, its Surface Loft
// through 3D sketch curves and planar sections together; tangency-labs/solidcore#15367 added
// its rails), as the pin at 303f928276 carries it. Moved into the kernel so no application
// matches the sections.
// Upstream record: Upstream: none (not in SMLib).
// Changes: a planar section is matched exactly as [`loft_open`] matches it (its piece halved
// by length, the app halves a segment at its own middle); a piece in space is halved at the
// middle of its parameter, as the app does and as the runs of [`section_runs`] are. Errors
// are typed.

//! Sheets lofted through open sections some of which lie in planes and some in space
//! ([`loft_open_space`]), and those sections matched as one curve each for a loft held to rails
//! ([`open_space_curves`]); task `KC-20`.
//!
//! - **Pieces.** A planar section's segments and a section in space's curves are its pieces,
//!   piece `k` of section `s` the faces' source curve `k` of `s`.
//! - **Counts.** Where no section knows its curves, the longest piece of a section with fewer
//!   than the most any has (the last of equal ones) is cut in half until it has as many: a
//!   planar piece by length ([`loft_open`]), a piece in space at the middle of its parameter.
//!   Where any section knows its curves (a planar [`Section::with_joins`], a section in space's
//!   [`SpaceSection::joins`]), the runs of each are matched as [`section_runs`] matches them.
//! - **Direction.** A section whose ends lie nearer those of the one before it the other way
//!   round is turned.
//!
//! [`loft_open`]: super::loft_open
//! [`section_runs`]: super::section_runs

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;

use super::build::MAX_DEGREE;
use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::nurbs::{self, Ends};
use super::rules::LoftRules;
use super::runs::{RunSection, end, halves, longest, strip_runs, whole};
use super::section::{Piece, Section};
use super::sheet::{
    Chain, LoftSheet, Open, Row, SectionCurve, few_enough, halve, runs_against, sheet,
};
use super::space::CurveSection;
use super::two_rails::unit;
use crate::error::MakeError;
use crate::{Made, PatchSide};

/// One open section of [`loft_open_space`].
#[derive(Debug, Clone, PartialEq)]
pub enum OpenSection {
    /// A section in a plane, as [`loft_open`](super::loft_open) takes it.
    Flat(Section),
    /// A section in space, such as a 3D sketch curve.
    Space(SpaceSection),
}

/// A section in space: its curves end to end, within the document's resolution.
#[derive(Debug, Clone, PartialEq)]
pub struct SpaceSection {
    /// The curves, in order.
    pub sides: Vec<PatchSide>,
    /// `joins[i]` where curve `i` goes on the drawn curve of curve `i - 1` (the spans of one 3D
    /// sketch curve), as [`Section::with_joins`]; `None` where the caller does not know them.
    pub joins: Option<Vec<bool>>,
}

impl SpaceSection {
    /// The section of `sides`, each drawn on its own.
    #[must_use]
    pub const fn new(sides: Vec<PatchSide>) -> Self {
        Self { sides, joins: None }
    }

    /// The section with its curves known by the curves they were drawn as.
    #[must_use]
    pub fn with_joins(self, joins: Vec<bool>) -> Self {
        Self {
            joins: Some(joins),
            ..self
        }
    }
}

/// The sheet lofted through the open `sections`, in order, some in planes and some in space, of
/// degree 3 across them, or one less than their count ([module](self)): the sections matched,
/// then skinned as [`loft_sheet`](super::loft_sheet) skins them. Where every section is
/// [`OpenSection::Flat`], this is [`loft_open`](super::loft_open) without connectors.
///
/// # Errors
///
/// As [`loft_open`](super::loft_open) for a planar section; for a section in space,
/// [`LoftRefusal::Count`] for no curves, [`LoftRefusal::Form`] for a curve with no exact NURBS
/// form, [`LoftRefusal::NotFinite`], [`LoftRefusal::Gap`], [`LoftRefusal::Degenerate`] for a
/// section whose every curve is one point within the resolution, the section not (a curve that
/// is one point within the resolution, in a section with others, is left out: PF5494), and
/// [`LoftRefusal::SectionClosed`] for a section whose end is at its start; and the sheet's, as
/// [`loft_sheet`](super::loft_sheet)'s.
pub fn loft_open_space(
    sections: &[OpenSection],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    loft_open_space_by(sections, LoftRules::as_saved(), cx)
}

/// [`loft_open_space`] by `rules`. A new loft should ask for [`LoftRules::steady_halves`].
///
/// # Errors
///
/// As [`loft_open_space`].
pub fn loft_open_space_by(
    sections: &[OpenSection],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    rules.check()?;
    let mut budget = cx.budget();
    let rows = matched(sections, rules, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    let rows = rows?;
    sheet(&rows, false, MAX_DEGREE, None, rules, &mut budget, cx)
}

/// The open `sections` of [`loft_open_space`] matched, each as one curve with its pieces (or runs)
/// on `[j, j + 1]` and the plane it lies in, if it does: what
/// [`loft_rails_space`](super::loft_rails_space) takes to hold the sheet to rails (the app's
/// rail route for these sections).
///
/// # Errors
///
/// As [`loft_open_space`], for the sections.
pub fn open_space_curves(
    sections: &[OpenSection],
    cx: &Cx<'_>,
) -> Result<Vec<CurveSection>, MakeError> {
    open_space_curves_by(sections, LoftRules::as_saved(), cx)
}

/// [`open_space_curves`] by `rules`, as [`loft_open_space_by`] matches the sections.
///
/// # Errors
///
/// As [`open_space_curves`].
pub fn open_space_curves_by(
    sections: &[OpenSection],
    rules: LoftRules,
    cx: &Cx<'_>,
) -> Result<Vec<CurveSection>, MakeError> {
    rules.check()?;
    let rows = matched(sections, rules, &mut cx.budget(), cx)?;
    let planes = sections.iter().map(|s| match s {
        OpenSection::Flat(f) => Some((f.frame.origin(), f.frame.z())),
        OpenSection::Space(_) => None,
    });
    Ok(rows
        .into_iter()
        .zip(planes)
        .map(|(row, plane)| CurveSection {
            curve: row.curve,
            plane,
        })
        .collect())
}

/// A section as it is matched.
enum Drawn {
    Flat(Open),
    Space(Spaced),
}

/// A section in space as it is matched: its curves, each over `[0, 1]`, and the given curve each
/// is of.
struct Spaced {
    pieces: Vec<(NurbsCurve<3>, usize)>,
    joins: Vec<bool>,
    turned: bool,
}

impl Spaced {
    fn new(section: usize, s: &SpaceSection, zone: f64) -> Result<Self, LoftError> {
        let refused = |r| Err(LoftError::Refused(r));
        if s.sides.is_empty() {
            return refused(LoftRefusal::Count { section, count: 0 });
        }
        let chain = Chain::matched_later(section, &s.sides, zone)?;
        let (Some((first, _)), Some((last, _))) = (chain.pieces.first(), chain.pieces.last())
        else {
            return refused(LoftRefusal::Count { section, count: 0 });
        };
        if end(first, End::Start).distance(end(last, End::End)) <= zone {
            return refused(LoftRefusal::SectionClosed { section });
        }
        // Each curve's join as given, by the curve it is. Past curves left out (each one
        // point), a curve goes on the drawn curve of the one kept before it where it and every
        // curve left out between them go on the curve before them.
        let given = |k: usize| {
            s.joins
                .as_ref()
                .and_then(|j| j.get(k))
                .copied()
                .unwrap_or(false)
        };
        let mut before: Option<usize> = None;
        let joins = chain
            .pieces
            .iter()
            .map(|(_, of)| {
                let joined = match before {
                    Some(b) => (b + 1..=of.curve).all(given),
                    // The first kept: none goes before it but the first curve's own.
                    None => of.curve == 0 && given(0),
                };
                before = Some(of.curve);
                joined
            })
            .collect();
        Ok(Self {
            pieces: chain
                .pieces
                .into_iter()
                .map(|(c, of)| (c, of.curve))
                .collect(),
            joins,
            turned: false,
        })
    }

    fn ends(&self) -> Option<[Point3; 2]> {
        let (s, e) = (&self.pieces.first()?.0, &self.pieces.last()?.0);
        let ends = [end(s, End::Start), end(e, End::End)];
        let [s, e] = ends;
        Some(if self.turned { [e, s] } else { ends })
    }

    /// Cuts the longest piece (the last of equal ones, by `rules`) in half until there are `most`.
    fn halve(&mut self, most: usize, rules: LoftRules) -> Result<(), LoftError> {
        while self.pieces.len() < most {
            let i = longest(self.pieces.iter().map(|(c, _)| c), rules)?
                .ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let (c, of) = self
                .pieces
                .get(i)
                .cloned()
                .ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let [a, b] = halves(&c)?;
            self.pieces.splice(i..=i, [(a, of), (b, of)]);
        }
        self.joins = vec![false; self.pieces.len()];
        Ok(())
    }
}

impl Drawn {
    fn ends(&self) -> Option<[Point3; 2]> {
        match self {
            Self::Flat(o) => o.ends(),
            Self::Space(s) => s.ends(),
        }
    }

    fn turn(&mut self, turned: bool) {
        match self {
            Self::Flat(o) => o.turned = turned,
            Self::Space(s) => s.turned = turned,
        }
    }
}

/// The open `sections` as the rows of a skin, with as many columns as each other.
pub(super) fn matched(
    sections: &[OpenSection],
    rules: LoftRules,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Row>, MakeError> {
    let count = sections.len();
    if count < 2 {
        return Err(LoftError::Refused(LoftRefusal::TooFewSections { count }).into());
    }
    let zone = cx.doc.resolution().zone().mm();
    let given = |s: &OpenSection| match s {
        OpenSection::Flat(f) => f.segments.len(),
        OpenSection::Space(s) => s.sides.len(),
    };
    let given = sections.iter().map(given).max().unwrap_or(0);
    few_enough(given.saturating_mul(count))?;
    let runs = sections.iter().any(|s| match s {
        OpenSection::Flat(f) => f.joins.is_some(),
        OpenSection::Space(s) => s.joins.is_some(),
    });
    let mut read: Vec<Drawn> = Vec::with_capacity(count);
    for (section, s) in sections.iter().enumerate() {
        cx.stop.check()?;
        read.push(match s {
            OpenSection::Flat(f) => {
                let kept = f.without_points(zone, budget, cx.stop)?;
                Drawn::Flat(Open::new(section, &kept, zone)?)
            }
            OpenSection::Space(s) => Drawn::Space(Spaced::new(section, s, zone)?),
        });
    }
    // A curve left out, one point, has no column.
    let pieces = |d: &Drawn| match d {
        Drawn::Flat(o) => o.placed.pieces.len(),
        Drawn::Space(s) => s.pieces.len(),
    };
    let most = read.iter().map(pieces).max().unwrap_or(0);
    let mut drawn: Vec<Drawn> = Vec::with_capacity(count);
    for mut d in read {
        cx.stop.check()?;
        if !runs {
            match &mut d {
                Drawn::Flat(o) => {
                    let mut pieces: Vec<(Piece, usize)> = o
                        .placed
                        .pieces
                        .iter()
                        .copied()
                        .zip(o.from.iter().copied())
                        .collect();
                    halve(&mut pieces, most, rules);
                    (o.placed.pieces, o.from) = pieces.into_iter().unzip();
                }
                Drawn::Space(s) => s.halve(most, rules)?,
            }
        }
        let before = drawn.last().and_then(Drawn::ends);
        d.turn(
            before
                .zip(d.ends())
                .is_some_and(|(b, o)| runs_against(b, o)),
        );
        drawn.push(d);
    }
    let mut rows = Vec::with_capacity(count);
    let mut given: Vec<RunSection> = Vec::new();
    let mut sources: Vec<Vec<SectionCurve>> = Vec::new();
    for (section, d) in drawn.into_iter().enumerate() {
        cx.stop.check()?;
        let (curves, of, joins) = match d {
            Drawn::Flat(mut o) => {
                let mut joins: Vec<bool> = o.marks.iter().map(|m| !m.kept()).collect();
                if o.turned {
                    o.placed.pieces = o.placed.pieces.iter().rev().map(Piece::reversed).collect();
                    o.from.reverse();
                    turned_joins(&mut joins);
                }
                if !runs {
                    let of = o.from.iter().map(|&curve| SectionCurve { section, curve });
                    rows.push(Row {
                        curve: nurbs::open(&o.placed)?,
                        sources: of.map(|s| vec![s]).collect(),
                        plane: None,
                        closed: 0.0,
                    });
                    continue;
                }
                (nurbs::each(&o.placed, Ends::Apart)?, o.from, joins)
            }
            Drawn::Space(mut s) => {
                if s.turned {
                    s.pieces = s
                        .pieces
                        .iter()
                        .rev()
                        .map(|(c, of)| Ok((unit(&c.reversed())?, *of)))
                        .collect::<Result<_, LoftError>>()?;
                    turned_joins(&mut s.joins);
                }
                let (curves, of): (Vec<_>, Vec<_>) = s.pieces.into_iter().unzip();
                (curves, of, s.joins)
            }
        };
        let of = of.into_iter().map(|curve| SectionCurve { section, curve });
        if runs {
            given.push(RunSection {
                pieces: curves,
                joins,
            });
            sources.push(of.collect());
        } else {
            rows.push(Row {
                curve: whole(curves, false, zone)?,
                sources: of.map(|s| vec![s]).collect(),
                plane: None,
                closed: 0.0,
            });
        }
    }
    if runs {
        for (runs, of) in strip_runs(&given, &[], false, zone, rules)?
            .into_iter()
            .zip(sources)
        {
            let sources = runs
                .iter()
                .map(|r| {
                    r.pieces
                        .iter()
                        .filter_map(|&i| of.get(i).copied())
                        .collect()
                })
                .collect();
            rows.push(Row {
                curve: whole(runs.into_iter().map(|r| r.curve), false, zone)?,
                sources,
                plane: None,
                closed: 0.0,
            });
        }
    }
    Ok(rows)
}

/// The joins of a section's pieces once it is turned: piece `j` now goes on from the one that went
/// on from it, `n - j`.
fn turned_joins(joins: &mut [bool]) {
    joins.reverse();
    joins.rotate_right(1);
}
