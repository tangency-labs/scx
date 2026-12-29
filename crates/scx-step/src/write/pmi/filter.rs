// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The GPS filters of one tolerance frame. Check the whole list before writing any
//! part of it. A prefix, or a filter with a measure missing, is another requirement.

use std::collections::BTreeSet;

use scx_p21::exchange::Param;
use scx_p21::protocol::Ap242Edition;

use super::super::edition::{Element, Needs, Taken};
use super::super::nets::Frame;
use super::super::{FilterLoss, r, refs};
use super::{Held, Out, PmiCause, R, Records};
use crate::nets::PmiEntity;
use crate::pmi::{
    FilterKind, FilterParameter, Filtration, GpsFilter, On, Record, Tolerance, ToleranceModifier,
};

/// The first edition with `GPS_FILTRATION_ENUMERATION`. Editions 2 and 3 have the two entities,
/// but there `gps_filtration_type` selects a `geometric_tolerance_modifier` alone.
pub(crate) const FIRST: Ap242Edition = Ap242Edition::Fourth;

fn word(kind: FilterKind) -> Option<&'static str> {
    match kind {
        FilterKind::Gaussian => Some("GAUSSIAN"),
        FilterKind::CutoffLength => Some("CUTOFF_LENGTH"),
        FilterKind::Unread => None,
    }
}

fn check(filters: &[GpsFilter]) -> Result<(), FilterLoss> {
    if filters.is_empty() {
        return Err(FilterLoss::Missing);
    }
    for f in filters {
        if f.truncated {
            return Err(FilterLoss::Truncated);
        }
        let unread = |p: &FilterParameter| matches!(p, FilterParameter::Unread(_));
        if word(f.kind).is_none() || f.parameters.is_empty() || f.parameters.iter().any(unread) {
            return Err(FilterLoss::Unread);
        }
    }
    Ok(())
}

/// `gps_filter` WR1: on a `GEOMETRIC_TOLERANCE_WITH_MODIFIERS` one of the modifiers has to say
/// what is measured from, or which height is.
fn keeps_rule(t: &Tolerance<On>) -> bool {
    use ToleranceModifier as M;
    let mut written = t.modifiers.iter().filter(|m| m.in_an_edition()).peekable();
    let asked = |m: &M| {
        matches!(
            m,
            M::ReferenceMinimax
                | M::ReferenceMinimaxExternal
                | M::ReferenceMinimaxInternal
                | M::ReferenceLeastSquares
                | M::ReferenceLeastSquaresExternal
                | M::ReferenceLeastSquaresInternal
                | M::ReferenceMinimumCircumscribed
                | M::ReferenceMaximumInscribed
                | M::TotalRange
                | M::PeakHeight
                | M::ValleyDepth
                | M::StandardDeviation
        )
    };
    written.peek().is_none() || written.any(asked)
}

impl<'p> Records<'p> {
    /// In the order of the writer and of the anchors of preserved records.
    pub(crate) fn filtrations(
        &self,
    ) -> impl Iterator<Item = (Record, PmiEntity, &'p Tolerance<On>)> + '_ {
        self.every_tolerance().flat_map(|(record, top)| {
            let own = (record, PmiEntity::Own, top);
            let mut frames = Vec::new();
            let mut open = Vec::new();
            if !top.lower.is_empty() {
                open.push(top);
            }
            while let Some(t) = open.pop() {
                for lower in &t.lower {
                    let entity = PmiEntity::Lower(frames.len());
                    frames.push((record, entity, lower));
                    open.push(lower);
                }
            }
            core::iter::once(own).chain(frames)
        })
    }

    pub(super) fn filter_needs(&self, part: usize, needs: &mut Needs) {
        let mut last = None;
        for (record, _, t) in self.filtrations() {
            if Some(record) != last
                && let Filtration::Filters(filters) = &t.filtration
                && check(filters).is_ok()
            {
                needs.add(Element::Filter { part, record }, FIRST);
                last = Some(record);
            }
        }
    }
}

impl Held<'_> {
    /// Called once both the edition and the surviving nets are known, before output.
    pub(crate) fn check_filters(
        &mut self,
        part: usize,
        preserved: &BTreeSet<(Frame, u64)>,
        offered: &BTreeSet<Frame>,
        taken: &Taken,
    ) {
        self.records.filters = taken.holds(FIRST);
        for (record, frame, t) in self.records.filtrations() {
            let key = (part, record, frame);
            // The rule is of what goes out: the modifiers of `t`, beside a filter of either origin.
            let written = match &t.filtration {
                Filtration::None => false,
                // One that stays is enough, also where another is lost.
                Filtration::FromFile { .. } => {
                    preserved.range((key, 0)..=(key, u64::MAX)).next().is_some()
                }
                Filtration::Filters(filters) => self.records.filters && check(filters).is_ok(),
            };
            if written && !keeps_rule(t) {
                let cause = PmiCause::FilterRule { frame };
                self.filter_rules.push((record, cause));
            }
            let reason = match &t.filtration {
                Filtration::None if !offered.contains(&key) => continue,
                Filtration::FromFile { specifications, .. }
                    if !specifications.is_empty()
                        && specifications
                            .iter()
                            .all(|&id| preserved.contains(&(key, id))) =>
                {
                    continue;
                }
                Filtration::FromFile { .. } if !self.records.filters && offered.contains(&key) => {
                    FilterLoss::Edition
                }
                Filtration::None | Filtration::FromFile { .. } => FilterLoss::Missing,
                Filtration::Filters(filters) => match check(filters) {
                    Err(reason) => reason,
                    Ok(()) if self.records.filters => continue,
                    Ok(()) => FilterLoss::Edition,
                },
            };
            self.filter_losses
                .push((record, PmiCause::Filter { frame, reason }));
        }
    }

    /// The first filter that is lost, else the first whose record does not keep its rule.
    pub(crate) fn filter_fault(&self) -> Option<&(Record, PmiCause)> {
        self.filter_losses.iter().chain(&self.filter_rules).next()
    }
}

impl Out<'_, '_, '_> {
    pub(super) fn filters(&mut self, tolerance: u64, filtration: &Filtration) -> R<()> {
        let Filtration::Filters(filters) = filtration else {
            return Ok(());
        };
        if !self.filters || check(filters).is_err() {
            return Ok(());
        }
        // A source id groups a list on this frame only. Never reuse an old entity id
        // or key an edited value by the reference it came from.
        for group in filters.chunk_by(|a, b| a.specification == b.specification) {
            let mut ids = Vec::with_capacity(group.len());
            for filter in group {
                let Some(kind) = word(filter.kind) else {
                    continue;
                };
                let mut values = Vec::with_capacity(filter.parameters.len());
                for p in &filter.parameters {
                    if let FilterParameter::Length(length) = p {
                        values.push(self.length(length.mm())?);
                    }
                }
                let choice = Param::Enum(kind.to_owned());
                let name = Param::typed("GPS_FILTRATION_ENUMERATION", choice);
                ids.push(self.add("GPS_FILTER", vec![name, refs(&values)])?);
            }
            let params = vec![r(tolerance), refs(&ids)];
            self.add("GPS_FILTRATION_SPECIFICATION", params)?;
        }
        Ok(())
    }
}
