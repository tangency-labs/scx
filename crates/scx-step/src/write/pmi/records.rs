// Written for solidcorex. Apache-2.0.
//! The records of a part's PMI that go into the file, decided before the file is begun: of those
//! that write at all ([`super::check`]) the ones the edition it is written in holds
//! ([`super::super::edition`]). In this order, so that a record that does not write asks for no
//! edition.
//!
//! **What hangs on a record left out goes with it.** A tolerance to `A` without its datum `A` is
//! a different requirement, and so is one to an `A` that rests on fewer datum targets than it
//! was given (ISO 5459, ASME Y14.5: the targets are what establishes the datum). Neither is
//! written; each is listed with the cause [`PmiCause::DatumLeftOut`] or
//! [`PmiCause::DatumTargetLeftOut`]. Where letters are given twice, the datum a frame means is
//! not known, so the frames that name them go too, though one of the two is written.
//!
//! A note on a record left out goes with it ([`PmiCause::RecordLeftOut`]): it says something of
//! that record alone.
//!
//! A datum itself stays with the targets it has left, and that they are fewer is listed
//! ([`Omitted::TargetSet`]). With none left it goes, and so does a size that establishes it: the
//! file would say that the whole feature is the datum ([`PmiCause::NoTargetLeft`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::protocol::Ap242Edition;

use super::super::Omitted;
use super::super::edition::{Element, Needs, Taken};
use super::super::error::PmiCause;
use crate::pmi::counts::{self, Count};
use crate::pmi::{
    Datum, Dimension, General, Note, NoteOn, On, Pmi, Record, Standard, Target, Tolerance,
};

/// The first edition of AP242 that holds a record of a part's PMI.
pub(crate) type First<'a> = &'a dyn Fn(&Pmi<On>, Record) -> Ap242Edition;

/// Edition 1 holds every datum, dimension, target and general tolerance there is, and a tolerance by
/// what it says ([`super::tolerance::first`]), whatever it is on. A composite tolerance is one
/// record, so it needs what the latest of its frames does. A note on a tolerance or an ordinary size
/// is a property on that record's entity, which takes one only from edition 2 on
/// ([`super::ON_A_RECORD`]).
pub(crate) fn first(pmi: &Pmi<On>, record: Record) -> Ap242Edition {
    let of = |all: &[Tolerance<On>], k: usize| {
        let frames = all.get(k).map_or_else(Vec::new, Tolerance::frames);
        let firsts = frames.into_iter().map(super::tolerance::first);
        firsts.max().unwrap_or(Ap242Edition::First)
    };
    let k = match record {
        Record::Tolerance(k) => return of(&pmi.tolerances, k),
        Record::Overall(k) => return of(&pmi.overall, k),
        Record::Unspecified(k) => return of(&pmi.unspecified, k),
        Record::Datum(_)
        | Record::Dimension(_)
        | Record::Target(_)
        | Record::General(_)
        | Record::Surface(_) => {
            return Ap242Edition::First;
        }
        Record::Note(k) => k,
    };
    match pmi.notes.get(k).map(|n| &n.on) {
        Some(NoteOn::Record(
            Record::Tolerance(_) | Record::Overall(_) | Record::Unspecified(_),
        )) => super::ON_A_RECORD,
        Some(&NoteOn::Record(Record::Dimension(k)))
            if pmi.dimensions.get(k).is_some_and(super::ordinary_size) =>
        {
            super::ON_A_RECORD
        }
        _ => Ap242Edition::First,
    }
}

/// Reports each of `records`, of the PMI `pmi` of the part `part`, with the edition it needs.
pub(crate) fn needs(
    part: usize,
    pmi: &Pmi<On>,
    records: &Records<'_>,
    first: First<'_>,
    needs: &mut Needs,
) {
    for record in records.all() {
        needs.add(Element::Pmi { part, record }, first(pmi, record));
    }
    records.filter_needs(part, needs);
}

/// Records of a part's PMI, each with its index in its list there.
#[derive(Default)]
pub(crate) struct Records<'p> {
    pub filters: bool,
    pub standard: Option<&'p Standard>,
    pub datums: Vec<(usize, &'p Datum<On>)>,
    pub dimensions: Vec<(usize, &'p Dimension<On>)>,
    pub targets: Vec<(usize, &'p Target<On>)>,
    /// The letters of the datums their targets alone establish.
    pub on_targets: &'p [String],
    pub tolerances: Vec<(usize, &'p Tolerance<On>)>,
    pub overall: Vec<(usize, &'p Tolerance<On>)>,
    pub unspecified: Vec<(usize, &'p Tolerance<On>)>,
    /// For each of the PMI's tolerances of the faces without one, by its index: the faces of the
    /// part's bodies that no tolerance of its type given names, also one left out: that one asks
    /// something of its face that a general one would replace.
    pub rest: Vec<Vec<On>>,
    pub general: Vec<(usize, &'p General)>,
    pub notes: Vec<(usize, &'p Note<On>)>,
}

impl<'p> Records<'p> {
    /// Each of them, in the order they are written.
    pub fn all(&self) -> impl Iterator<Item = Record> + '_ {
        let datums = self.datums.iter().map(|r| Record::Datum(r.0));
        let dimensions = self.dimensions.iter().map(|r| Record::Dimension(r.0));
        let targets = self.targets.iter().map(|r| Record::Target(r.0));
        let tolerances = self.tolerances.iter().map(|r| Record::Tolerance(r.0));
        let notes = self.notes.iter().map(|r| Record::Note(r.0));
        let overall = self.overall.iter().map(|r| Record::Overall(r.0));
        let unspecified = self.unspecified.iter().map(|r| Record::Unspecified(r.0));
        let general = self.general.iter().map(|r| Record::General(r.0));
        let all = datums.chain(dimensions).chain(targets).chain(tolerances);
        let all = all.chain(overall).chain(unspecified).chain(general);
        all.chain(notes)
    }

    /// Whether there is none.
    pub fn is_empty(&self) -> bool {
        self.datums.is_empty()
            && self.dimensions.is_empty()
            && self.targets.is_empty()
            && self.tolerances.is_empty()
            && self.overall.is_empty()
            && self.unspecified.is_empty()
            && self.general.is_empty()
            && self.notes.is_empty()
    }

    /// The tolerances of features, of the whole part and of the faces without one.
    pub fn every_tolerance(&self) -> impl Iterator<Item = (Record, &'p Tolerance<On>)> + '_ {
        let of = self
            .tolerances
            .iter()
            .map(|t| (Record::Tolerance(t.0), t.1));
        let overall = self.overall.iter().map(|t| (Record::Overall(t.0), t.1));
        let rest = self.unspecified.iter();
        of.chain(overall)
            .chain(rest.map(|t| (Record::Unspecified(t.0), t.1)))
    }

    /// Whether `record` is one of them; each list is in the order of its indices.
    pub fn has(&self, record: Record) -> bool {
        match record {
            Record::Datum(k) => self.datums.binary_search_by_key(&k, |r| r.0).is_ok(),
            Record::Dimension(k) => self.dimensions.binary_search_by_key(&k, |r| r.0).is_ok(),
            Record::Target(k) => self.targets.binary_search_by_key(&k, |r| r.0).is_ok(),
            Record::Tolerance(k) => self.tolerances.binary_search_by_key(&k, |r| r.0).is_ok(),
            Record::Note(k) => self.notes.binary_search_by_key(&k, |r| r.0).is_ok(),
            Record::General(k) => self.general.binary_search_by_key(&k, |r| r.0).is_ok(),
            Record::Surface(_) => false,
            Record::Overall(k) => self.overall.binary_search_by_key(&k, |r| r.0).is_ok(),
            Record::Unspecified(k) => self.unspecified.binary_search_by_key(&k, |r| r.0).is_ok(),
        }
    }

    /// Their counts ([`Pmi::counts`]), read off them where they are: a copy of a composite
    /// tolerance recurses into its frames.
    pub fn counts(&self) -> [(Count, u64); 7] {
        let dimensions: Vec<_> = self.dimensions.iter().map(|r| r.1).collect();
        let tolerances: Vec<_> = self.every_tolerance().map(|r| r.1).collect();
        let targets: Vec<_> = self.targets.iter().map(|r| r.1).collect();
        counts::of_records(
            self.datums.len(),
            &dimensions,
            &tolerances,
            &targets,
            self.on_targets,
        )
    }
}

/// One record of a part's PMI, to be looked at.
#[derive(Clone, Copy)]
pub(super) enum One<'p, 'r> {
    Datum(&'p Datum<On>),
    Dimension(&'p Dimension<On>),
    Target(&'p Target<On>),
    Tolerance(&'p Tolerance<On>),
    /// One of the whole part.
    Overall(&'p Tolerance<On>),
    /// One of the faces without a tolerance of their own, with those faces ([`Records::rest`]).
    Unspecified(&'p Tolerance<On>, &'r [On]),
    General(&'p General),
    Note(&'p Note<On>),
}

impl One<'_, '_> {
    /// That the rules of `edition` are not against it: they are of tolerances alone.
    fn fits(self, edition: Ap242Edition) -> Check {
        let (t, rest) = match self {
            Self::Tolerance(t) | Self::Overall(t) => (t, &[][..]),
            Self::Unspecified(t, rest) => (t, rest),
            _ => return Ok(()),
        };
        let mut frames = t.frames().into_iter();
        frames.try_for_each(|t| super::tolerance::edition_fits(t, t.items_or(rest), edition))
    }
}

pub(crate) type Check = Result<(), PmiCause>;

/// The records of a part that go into its file, and those that do not.
pub(crate) struct Held<'p> {
    pub records: Records<'p>,
    /// Why each of the others is left out, in the order found: the first is one that goes on its
    /// own account, not because of another.
    pub left: Vec<(Record, PmiCause)>,
    pub filter_losses: Vec<(Record, PmiCause)>,
    /// The filters that are written and do not keep the schema's rule for them.
    pub filter_rules: Vec<(Record, PmiCause)>,
}

/// The datums the records left out take with them.
#[derive(Default)]
struct Lost<'p> {
    /// The letters a record left out was to establish.
    datums: BTreeSet<&'p str>,
    /// The letters of the datums a target of which is left out.
    reduced: BTreeSet<&'p str>,
}

impl Lost<'_> {
    /// That the datum `letters` was not left out, for a target of it.
    fn datum(&self, letters: &str) -> Check {
        if self.datums.contains(letters) {
            return Err(PmiCause::DatumLeftOut {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }

    /// That the datum `letters` is as it was given, for a tolerance to it.
    fn whole(&self, letters: &str) -> Check {
        self.datum(letters)?;
        if self.reduced.contains(letters) {
            return Err(PmiCause::DatumTargetLeftOut {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }
}

/// Keeps the records of `list` that `own` passes; the others go into `left`, as `record` names
/// them.
fn pass<'p, T>(
    list: &mut Vec<(usize, &'p T)>,
    left: &mut Vec<(Record, PmiCause)>,
    record: fn(usize) -> Record,
    mut own: impl FnMut(Record, &'p T) -> Check,
) {
    list.retain(|&(k, one)| match own(record(k), one) {
        Ok(()) => true,
        Err(cause) => {
            left.push((record(k), cause));
            false
        }
    });
}

impl<'p> Held<'p> {
    /// Every record of `pmi`.
    pub fn all(pmi: &'p Pmi<On>) -> Self {
        Self {
            filter_losses: Vec::new(),
            filter_rules: Vec::new(),
            records: Records {
                filters: false,
                standard: pmi.standard.as_ref(),
                datums: pmi.datums.iter().enumerate().collect(),
                dimensions: pmi.dimensions.iter().enumerate().collect(),
                targets: pmi.targets.iter().enumerate().collect(),
                on_targets: &pmi.on_targets,
                tolerances: pmi.tolerances.iter().enumerate().collect(),
                overall: pmi.overall.iter().enumerate().collect(),
                unspecified: pmi.unspecified.iter().enumerate().collect(),
                rest: Vec::new(),
                general: pmi.general.iter().enumerate().collect(),
                notes: pmi.notes.iter().enumerate().collect(),
            },
            // The schema names the containers, but we have no public field mapping to write.
            left: (0..pmi.surfaces.len())
                .map(|k| (Record::Surface(k), PmiCause::SurfaceMapping))
                .collect(),
        }
    }

    /// Leaves out the records that a file in the edition `taken` does not hold, `first` saying
    /// which each of `pmi` needs, and those that edition's rules are against, though an earlier
    /// one holds them.
    pub fn within(&mut self, pmi: &Pmi<On>, first: First<'_>, taken: &Taken) {
        self.sift(|record, one| match first(pmi, record) {
            first if taken.holds(first) => one.fits(taken.edition),
            first => Err(PmiCause::Edition { first }),
        });
    }

    /// Leaves out the records that the rules of the first edition to hold them are against: no
    /// file has them, so they are not to take one to that edition.
    pub fn within_own(&mut self, pmi: &Pmi<On>, first: First<'_>) {
        self.sift(|record, one| one.fits(first(pmi, record)));
    }

    /// Leaves out the records `own` gives a cause for, in the order they are written, and those
    /// that rest on one of them: datums, then dimensions (a size may establish a datum), targets,
    /// tolerances and the notes on them.
    pub(super) fn sift(&mut self, mut own: impl FnMut(Record, One<'p, '_>) -> Check) {
        let Self { records, left, .. } = self;
        let mut lost = Lost::default();
        pass(&mut records.datums, left, Record::Datum, |record, d| {
            own(record, One::Datum(d)).inspect_err(|_| {
                lost.datums.insert(&d.letters);
            })
        });
        pass(
            &mut records.dimensions,
            left,
            Record::Dimension,
            |record, d| {
                own(record, One::Dimension(d))
                    .inspect_err(|_| lost.datums.extend(d.datum.as_deref()))
            },
        );
        let mut based = BTreeSet::new();
        pass(&mut records.targets, left, Record::Target, |record, t| {
            let at = t.datum.as_str();
            let kept = own(record, One::Target(t)).and_then(|()| lost.datum(at));
            let of = if kept.is_ok() {
                &mut based
            } else {
                &mut lost.reduced
            };
            of.insert(at);
            kept
        });
        // A datum with no target left is not the one its targets were to establish.
        let bare: BTreeSet<&str> = lost.reduced.difference(&based).copied().collect();
        let on_targets = |letters: Option<&str>| match letters {
            Some(l) if bare.contains(l) => Err(PmiCause::NoTargetLeft {
                letters: l.to_owned(),
            }),
            _ => Ok(()),
        };
        pass(&mut records.datums, left, Record::Datum, |_, d| {
            on_targets(Some(&d.letters))
        });
        pass(&mut records.dimensions, left, Record::Dimension, |_, d| {
            on_targets(d.datum.as_deref())
        });
        lost.datums.extend(bare);
        let datums = |t: &Tolerance<On>| -> Check {
            let frames = t.frames().into_iter();
            let mut datums = frames.flat_map(|t| t.compartments().flat_map(|c| &c.references));
            datums.try_for_each(|d| lost.whole(&d.letters))
        };
        pass(
            &mut records.tolerances,
            left,
            Record::Tolerance,
            |record, t| own(record, One::Tolerance(t)).and_then(|()| datums(t)),
        );
        pass(&mut records.overall, left, Record::Overall, |record, t| {
            own(record, One::Overall(t)).and_then(|()| datums(t))
        });
        pass(
            &mut records.unspecified,
            left,
            Record::Unspecified,
            |record, t| {
                let Record::Unspecified(k) = record else {
                    return Ok(());
                };
                let rest = records.rest.get(k).map_or(&[][..], Vec::as_slice);
                own(record, One::Unspecified(t, rest)).and_then(|()| datums(t))
            },
        );
        pass(&mut records.general, left, Record::General, |record, g| {
            own(record, One::General(g))
        });
        let gone: BTreeSet<Record> = left.iter().map(|(record, _)| *record).collect();
        pass(&mut records.notes, left, Record::Note, |record, n| {
            own(record, One::Note(n))?;
            match n.on {
                NoteOn::Record(on) if gone.contains(&on) => Err(PmiCause::RecordLeftOut),
                _ => Ok(()),
            }
        });
    }

    /// The records that go into the file and do not keep a rule of its schema, each with the rule.
    pub fn unruly(&self) -> impl Iterator<Item = (Record, PmiCause)> + '_ {
        let general = self.records.general.iter();
        general.filter_map(|&(k, g)| Some((Record::General(k), super::check::unruly(g)?)))
    }

    /// What the file's list says of the PMI `pmi` these are the records of
    /// ([`Written::omitted`](super::super::Written::omitted)).
    pub fn omitted(&self, pmi: &Pmi<On>) -> Vec<Omitted> {
        let mut out = Vec::new();
        if self.records.is_empty() && !self.left.is_empty() {
            out.push(Omitted::WholePmi {
                records: self.left.len(),
            });
        }
        let mut left: Vec<_> = self.left.iter().collect();
        left.sort_by_key(|(record, _)| match *record {
            Record::Datum(k) => (0, k),
            Record::Dimension(k) => (1, k),
            Record::Target(k) => (2, k),
            Record::Tolerance(k) => (3, k),
            Record::Overall(k) => (4, k),
            Record::Unspecified(k) => (5, k),
            Record::General(k) => (6, k),
            Record::Note(k) => (7, k),
            Record::Surface(k) => (8, k),
        });
        out.extend(
            left.into_iter()
                .cloned()
                .map(|(record, cause)| Omitted::Pmi { record, cause }),
        );
        // The targets given and written, by datum.
        let mut sets: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
        for t in &pmi.targets {
            sets.entry(&t.datum).or_default().0 += 1;
        }
        for (_, t) in &self.records.targets {
            sets.entry(&t.datum).or_default().1 += 1;
        }
        sets.retain(|_, (given, written)| written < given);
        out.extend(
            sets.into_iter()
                .map(|(datum, (given, written))| Omitted::TargetSet {
                    datum: datum.to_owned(),
                    given,
                    written,
                }),
        );
        out.extend(
            self.unruly()
                .chain(self.filter_rules.iter().cloned())
                .map(|(record, cause)| Omitted::Rule { record, cause }),
        );
        for (record, datum, word) in self.modifiers_left_out() {
            out.push(Omitted::Modifier {
                record,
                datum: datum.map(str::to_owned),
                word: word.to_owned(),
            });
        }
        for (record, cause) in &self.filter_losses {
            out.push(Omitted::Filter {
                record: *record,
                cause: cause.clone(),
            });
        }
        out.extend(self.standard_left_out().cloned().map(Omitted::Standard));
        out
    }

    /// The modifiers of the records that write which are not written with them: a dimension's past
    /// those the reader takes, and a tolerance's that no edition of AP242 has, with the letters of
    /// the datum reference it is of (empty for a common datum's own modifier).
    pub fn modifiers_left_out(&self) -> impl Iterator<Item = (Record, Option<&'p str>, &'p str)> {
        let of_dimensions = self.records.dimensions.iter().flat_map(|&(k, d)| {
            let (_, left) = super::dimensions::written_modifiers(d);
            left.iter()
                .map(move |m| (Record::Dimension(k), None, m.words()))
        });
        let of_tolerances = self.records.every_tolerance().flat_map(|(record, t)| {
            let left = super::tolerance::unwritten(t).into_iter();
            left.map(move |(datum, word)| (record, datum, word))
        });
        of_dimensions.chain(of_tolerances)
    }

    /// The part's dimensioning standard, where RP 4.1 §4 has no text to write it with and the
    /// file has records it is the standard of.
    pub fn standard_left_out(&self) -> Option<&'p Standard> {
        let other = |s: &&Standard| matches!(s, Standard::Other { .. });
        let standard = self.records.standard.filter(other)?;
        (!self.records.is_empty()).then_some(standard)
    }
}
