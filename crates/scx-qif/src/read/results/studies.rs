// Written for solidcorex. Apache-2.0.
//! The plan and reports named by a simple study (QIF 3.0 `QIFStatistics`, issues 2534, 2549 and 2561).

use super::{At, BTreeSet, Reader, ResourceError, Results, Skipped, Status, Unread};

/// A `SimpleStudyPlan` in this document's `StatisticalStudyPlans`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct SimpleStudyPlan {
    /// The plan's local number. A link to one that a second element has too is
    /// [`StudyPlanReference::Ambiguous`].
    pub id: u32,
    /// The intended sample count. A missing or unreadable count is named in
    /// [`Results::skipped`]. No result supplies a default.
    pub number_of_samples: Option<u64>,
    /// Planned samples per subgroup, if stated. An unreadable or repeated
    /// size is named in [`Results::skipped`] with the plan's ID.
    pub subgroup_size: Option<u64>,
}

/// What a simple study's `StudyId` names. Only [`Self::Simple`] establishes a local link.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyPlanReference {
    /// No plan was specified.
    Omitted,
    /// The [`SimpleStudyPlan::id`] of a plan in [`Results::study_plans`].
    Simple(u32),
    /// No QIF element has this number.
    Missing(u32),
    /// The number belongs to something other than a simple plan in the study plan list. The
    /// schema lets a simple study name a study plan of another kind too. None of those is read.
    WrongKind(u32),
    /// A simple plan has this number, and a second QIF element of this document, of any kind
    /// and anywhere, has it too.
    Ambiguous(u32),
    /// A reference into another document, left unresolved.
    External {
        /// Local number of the document in [`Results::external_documents`].
        document: u32,
        /// Number of the plan in that document (`xId`).
        id: u32,
    },
    /// A reference into another document by a number that `ExternalQIFReferences` does not list.
    UnlistedDocument(u32),
    /// An unreadable or repeated `StudyId`.
    Invalid,
}

/// A `SimpleStudyResults` in this document.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct SimpleStudy {
    /// The study result's own number, distinct from the plan's `StudyId`. Whether another
    /// element has it too is not checked.
    pub id: u32,
    /// The associated study plan, independent of the measurement reports.
    pub plan: StudyPlanReference,
    /// The reported evaluation, even when some of the inputs are unavailable.
    pub status: Option<Status>,
    /// The reported positive sample count, independent of the number of reports.
    /// A missing or unreadable count is named in [`Results::skipped`].
    pub number_of_samples: Option<u64>,
    /// Reported samples per subgroup, independent of the plan. An unreadable
    /// or repeated size is named in [`Results::skipped`] with the result's ID.
    pub subgroup_size: Option<u64>,
    /// The source choice, in the order the study gives it.
    pub inputs: StudyInputs,
}

/// Which reports a study names. No address or other document is opened.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyInputs {
    /// The optional source choice was absent.
    Omitted,
    /// The list was present, even if empty or damaged.
    ResultsIds {
        /// The list's own `n`, if readable. Never used to allocate storage.
        declared: Option<u32>,
        /// One answer per entry, including repetitions.
        entries: Vec<StudyInput>,
    },
    /// References by persistent identifier, not resolved.
    ResultsQPIds,
    /// References to external files, not resolved.
    ResultsFiles,
    /// More than one source choice. None was selected.
    Conflicting,
}

/// One entry in `ResultsIds`. Only [`Self::ResultSet`] establishes a local link.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyInput {
    /// The [`ResultSet::id`](super::ResultSet::id) of a report in this document.
    ResultSet(u32),
    /// No QIF element has this number.
    Missing(u32),
    /// The number belongs to something other than a report in the results table.
    WrongKind(u32),
    /// A report has this number, and a second QIF element of this document, of any kind and
    /// anywhere, has it too.
    Ambiguous(u32),
    /// A reference into another document, left unresolved.
    External {
        /// Local number of the document in [`Results::external_documents`].
        document: u32,
        /// Number of the object in that document (`xId`).
        id: u32,
    },
    /// A reference into another document by a number that `ExternalQIFReferences` does not list.
    UnlistedDocument(u32),
    /// An unreadable number or a list member other than `Id`.
    Invalid,
}

impl StudyInputs {
    /// Whether a nonempty list names exactly its declared number of distinct local reports.
    /// This does not evaluate the study, its sample count or any of the readings.
    pub fn is_complete(&self) -> bool {
        let Self::ResultsIds {
            declared: Some(n),
            entries,
        } = self
        else {
            return false;
        };
        let mut seen = BTreeSet::new();
        !entries.is_empty()
            && entries.len() == *n as usize
            && entries
                .iter()
                .all(|e| matches!(e, StudyInput::ResultSet(i) if seen.insert(i)))
    }
}

fn samples(at: Option<At<'_, '_>>) -> Option<u64> {
    at.and_then(|c| c.text().parse().ok()).filter(|n| *n > 0)
}

fn subgroup_size(record: At<'_, '_>, number: u32, unread: &mut Unread) -> Option<u64> {
    let size = match record.only("SubgroupSize") {
        Ok(None) => return None,
        Ok(field) => samples(field),
        Err(_) => None,
    };
    if size.is_none() {
        unread.add(Some(record.name()), "SubgroupSize", Some(number));
    }
    size
}

fn plan(plan: At<'_, '_>, number: u32, unread: &mut Unread) -> SimpleStudyPlan {
    for field in plan.children() {
        if !matches!(field.name(), "NumberOfSamples" | "SubgroupSize") {
            unread.add(Some(plan.name()), field.name(), Some(number));
        }
    }
    let count = samples(plan.only("NumberOfSamples").ok().flatten());
    if count.is_none() {
        unread.add(Some(plan.name()), "NumberOfSamples", Some(number));
    }
    SimpleStudyPlan {
        id: number,
        number_of_samples: count,
        subgroup_size: subgroup_size(plan, number, unread),
    }
}

impl Reader<'_, '_> {
    /// The simple studies of the document `root`. No fault in a field or a
    /// link of one refuses the document.
    pub(super) fn studies(&self, root: At<'_, '_>, unread: &mut Unread, out: &mut Results) {
        for stats in root.children().filter(|e| e.name() == "Statistics") {
            if stats.children().next().is_none() {
                unread.add(None, stats.name(), None);
            }
            for list in stats.children() {
                match list.name() {
                    "StatisticalStudyPlans" => {
                        for entry in list.children() {
                            match entry.number() {
                                Some(number) if entry.name() == "SimpleStudyPlan" => {
                                    out.study_plans.push(plan(entry, number, unread));
                                }
                                number => unread.add(Some(list.name()), entry.name(), number),
                            }
                        }
                    }
                    "StatisticalStudiesResults" => {
                        for study in list.children() {
                            match study.number() {
                                Some(number) if study.name() == "SimpleStudyResults" => {
                                    out.studies.push(self.study(
                                        study,
                                        number,
                                        unread,
                                        &mut out.skipped,
                                    ));
                                }
                                number => unread.add(Some(list.name()), study.name(), number),
                            }
                        }
                    }
                    name => unread.add(Some(stats.name()), name, None),
                }
            }
        }
    }

    fn study(
        &self,
        study: At<'_, '_>,
        number: u32,
        unread: &mut Unread,
        skipped: &mut Vec<Skipped>,
    ) -> SimpleStudy {
        let mut inputs = StudyInputs::Omitted;
        for part in study.children() {
            match part.name() {
                "Status" | "StudyId" | "NumberOfSamples" | "SubgroupSize" => continue,
                "ResultsIds" if inputs == StudyInputs::Omitted => {
                    inputs = StudyInputs::ResultsIds {
                        declared: part.given("n").and_then(|n| n.parse().ok()),
                        entries: part.children().map(|entry| self.input(entry)).collect(),
                    };
                    continue;
                }
                "ResultsQPIds"
                    if matches!(inputs, StudyInputs::Omitted | StudyInputs::ResultsQPIds) =>
                {
                    inputs = StudyInputs::ResultsQPIds;
                }
                "ResultsFiles" if inputs == StudyInputs::Omitted => {
                    inputs = StudyInputs::ResultsFiles;
                }
                "ResultsIds" | "ResultsQPIds" | "ResultsFiles" => inputs = StudyInputs::Conflicting,
                _ => {}
            }
            unread.add(Some(study.name()), part.name(), Some(number));
        }
        // Of two, which one is meant the document does not say.
        let count = samples(study.only("NumberOfSamples").ok().flatten());
        if count.is_none() {
            unread.add(Some(study.name()), "NumberOfSamples", Some(number));
        }
        SimpleStudy {
            id: number,
            plan: self.plan_reference(study),
            status: status(study.only("Status").ok().flatten(), number, skipped),
            number_of_samples: count,
            subgroup_size: subgroup_size(study, number, unread),
            inputs,
        }
    }

    fn plan_reference(&self, study: At<'_, '_>) -> StudyPlanReference {
        let at = match study.only("StudyId") {
            Ok(None) => return StudyPlanReference::Omitted,
            Ok(Some(at)) => at,
            Err(_) => return StudyPlanReference::Invalid,
        };
        match self.local(at, &self.resources.study_plans) {
            Ok(number) => StudyPlanReference::Simple(number),
            Err(ResourceError::Missing(number)) => StudyPlanReference::Missing(number),
            Err(ResourceError::WrongKind(number)) => StudyPlanReference::WrongKind(number),
            Err(ResourceError::Ambiguous(number)) => StudyPlanReference::Ambiguous(number),
            Err(ResourceError::External { document, id }) => {
                StudyPlanReference::External { document, id }
            }
            Err(ResourceError::UnlistedDocument(document)) => {
                StudyPlanReference::UnlistedDocument(document)
            }
            Err(_) => StudyPlanReference::Invalid,
        }
    }

    fn input(&self, entry: At<'_, '_>) -> StudyInput {
        if entry.name() != "Id" {
            return StudyInput::Invalid;
        }
        match self.local(entry, &self.resources.reports) {
            Ok(number) => StudyInput::ResultSet(number),
            Err(ResourceError::Missing(number)) => StudyInput::Missing(number),
            Err(ResourceError::WrongKind(number)) => StudyInput::WrongKind(number),
            Err(ResourceError::Ambiguous(number)) => StudyInput::Ambiguous(number),
            Err(ResourceError::External { document, id }) => StudyInput::External { document, id },
            Err(ResourceError::UnlistedDocument(document)) => {
                StudyInput::UnlistedDocument(document)
            }
            Err(_) => StudyInput::Invalid,
        }
    }
}

fn status(at: Option<At<'_, '_>>, of: u32, skipped: &mut Vec<Skipped>) -> Option<Status> {
    let mut words = at.into_iter().flat_map(At::children);
    let mut text = "";
    if let (Some(word), None) = (words.next(), words.next()) {
        text = word.text();
        match (word.name(), text) {
            ("StatsEvalStatusEnum", "PASS") => return Some(Status::Pass),
            ("StatsEvalStatusEnum", "FAIL") => return Some(Status::Fail),
            ("StatsEvalStatusEnum", "INFORMATIONAL") => return Some(Status::Informational),
            ("StatsEvalStatusEnum", "UNDEFINED") => return Some(Status::Undefined),
            ("OtherStatsEvalStatus", value) => return Some(Status::Other(value.to_owned())),
            _ => {}
        }
    }
    skipped.push(Skipped::Status {
        of,
        text: text.to_owned(),
    });
    None
}
