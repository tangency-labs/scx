// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! One part's PMI: its records together, and the step from one kind of item to another.

use std::collections::BTreeSet;

use super::datum::Datum;
use super::dimension::{Dimension, Measured};
use super::general::General;
use super::note::{Note, NoteOn};
use super::standard::Standard;
use super::surface::Surface;
use super::target::{Target, TargetKind};
use super::tolerance::{Tolerance, ToleranceKind};

/// The semantic PMI of one part.
#[derive(Clone, Debug, PartialEq)]
pub struct Pmi<I> {
    /// The dimensioning standard, written and read with the part's records.
    pub standard: Option<Standard>,
    /// Its datums.
    pub datums: Vec<Datum<I>>,
    /// Its dimensions.
    pub dimensions: Vec<Dimension<I>>,
    /// Its geometric tolerances.
    pub tolerances: Vec<Tolerance<I>>,
    /// Its datum targets.
    pub targets: Vec<Target<I>>,
    /// The letters of the datums without a feature, which their targets alone establish (RP 4.1
    /// §6.6). Such a datum is no record of its own: it is there as long as one of its targets is.
    pub on_targets: Vec<String>,
    /// Its text notes.
    pub notes: Vec<Note<I>>,
    /// Surface texture and hardness on the faces the file names. Read only.
    pub surfaces: Vec<Surface<I>>,
    /// The general tolerances of its dimensions.
    pub general: Vec<General>,
    /// The geometric tolerances of the whole part (all over): as [`Self::tolerances`], but with
    /// no items.
    pub overall: Vec<Tolerance<I>>,
    /// The geometric tolerances of every face without one of the same type ("unless otherwise
    /// specified", RP 4.1 §6.3): as [`Self::tolerances`], their items the faces. A writer collects
    /// the faces where a record has none ([`Self::untoleranced`]); one that lists its faces keeps
    /// those. A frame below has those of the frame above it where neither has any and both are of
    /// one type; else it lists its own.
    pub unspecified: Vec<Tolerance<I>>,
}

impl<I> Default for Pmi<I> {
    fn default() -> Self {
        Self {
            standard: None,
            datums: Vec::new(),
            dimensions: Vec::new(),
            tolerances: Vec::new(),
            targets: Vec::new(),
            on_targets: Vec::new(),
            notes: Vec::new(),
            surfaces: Vec::new(),
            general: Vec::new(),
            overall: Vec::new(),
            unspecified: Vec::new(),
        }
    }
}

/// One record of a [`Pmi`], by its index in its list.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Record {
    /// A datum.
    Datum(usize),
    /// A dimension.
    Dimension(usize),
    /// A tolerance.
    Tolerance(usize),
    /// A datum target.
    Target(usize),
    /// A text note.
    Note(usize),
    /// A general tolerance.
    General(usize),
    /// A geometric tolerance of the whole part.
    Overall(usize),
    /// A geometric tolerance of the faces without one of their own.
    Unspecified(usize),
    /// A surface texture or hardness requirement.
    Surface(usize),
}

impl<I> Pmi<I> {
    /// Whether it has no record (a standard alone is not written).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.datums.is_empty()
            && self.dimensions.is_empty()
            && self.tolerances.is_empty()
            && self.targets.is_empty()
            && self.notes.is_empty()
            && self.surfaces.is_empty()
            && self.general.is_empty()
            && self.overall.is_empty()
            && self.unspecified.is_empty()
    }

    /// Each record with each item replaced by what `f` makes of it (none, one or several);
    /// a record with an item `f` refuses is left out, listed with the first refusal, and so is
    /// a note on such a record, with the record's refusal. A note on a record keeps to it where
    /// its index moves; one on a record there is none of stays as it is, for the writer to
    /// refuse. The standard is kept.
    pub fn map<J, X: Clone>(
        &self,
        mut f: impl FnMut(&I) -> Result<Vec<J>, X>,
    ) -> (Pmi<J>, Vec<(Record, X)>) {
        let mut out = Pmi {
            standard: self.standard.clone(),
            general: self.general.clone(),
            on_targets: self.on_targets.clone(),
            ..Pmi::default()
        };
        let mut left = Vec::new();
        let mut all = |items: &[I]| -> Result<Vec<J>, X> {
            let mut v = Vec::new();
            for i in items {
                v.extend(f(i)?);
            }
            Ok(v)
        };
        for (k, d) in self.datums.iter().enumerate() {
            match all(&d.items) {
                Ok(items) => out.datums.push(Datum {
                    letters: d.letters.clone(),
                    items,
                }),
                Err(x) => left.push((Record::Datum(k), x)),
            }
        }
        for (k, d) in self.dimensions.iter().enumerate() {
            let measured = match &d.measured {
                Measured::Size { size, items } => {
                    all(items).map(|items| Measured::Size { size: *size, items })
                }
                Measured::Pattern { size, features } => features
                    .iter()
                    .map(|f| all(f))
                    .collect::<Result<Vec<_>, _>>()
                    .map(|features| Measured::Pattern {
                        size: *size,
                        features,
                    }),
                Measured::Distance { location, from, to } => all(from).and_then(|from| {
                    Ok(Measured::Distance {
                        location: *location,
                        from,
                        to: all(to)?,
                    })
                }),
                Measured::Angle { from, to } => {
                    all(from).and_then(|from| Ok(Measured::Angle { from, to: all(to)? }))
                }
            };
            match measured.and_then(|m| Ok((m, all(&d.path)?))) {
                Ok((measured, path)) => out.dimensions.push(Dimension {
                    measured,
                    placements: d.placements.clone(),
                    path,
                    value: d.value,
                    bound: d.bound,
                    limits: d.limits.clone(),
                    range: d.range,
                    formats: d.formats,
                    principle: d.principle,
                    qualifier: d.qualifier,
                    modifiers: d.modifiers.clone(),
                    datum: d.datum.clone(),
                }),
                Err(x) => left.push((Record::Dimension(k), x)),
            }
        }
        for (k, t) in self.tolerances.iter().enumerate() {
            match t.map(&mut all) {
                Ok(t) => out.tolerances.push(t),
                Err(x) => left.push((Record::Tolerance(k), x)),
            }
        }
        for (k, t) in self.targets.iter().enumerate() {
            let kind = match &t.kind {
                TargetKind::Placed {
                    shape,
                    at,
                    on,
                    movable,
                } => all(on).map(|on| TargetKind::Placed {
                    shape: *shape,
                    at: *at,
                    on,
                    movable: *movable,
                }),
                TargetKind::Area(items) => all(items).map(TargetKind::Area),
                TargetKind::Curve(items) => all(items).map(TargetKind::Curve),
            };
            match kind {
                Ok(kind) => out.targets.push(Target {
                    datum: t.datum.clone(),
                    id: t.id.clone(),
                    kind,
                }),
                Err(x) => left.push((Record::Target(k), x)),
            }
        }
        for (k, t) in self.overall.iter().enumerate() {
            match t.map(&mut all) {
                Ok(t) => out.overall.push(t),
                Err(x) => left.push((Record::Overall(k), x)),
            }
        }
        for (k, t) in self.unspecified.iter().enumerate() {
            match t.map(&mut all) {
                Ok(t) => out.unspecified.push(t),
                Err(x) => left.push((Record::Unspecified(k), x)),
            }
        }
        for (k, surface) in self.surfaces.iter().enumerate() {
            match all(&surface.faces) {
                Ok(faces) => out.surfaces.push(Surface {
                    faces,
                    requirement: surface.requirement.clone(),
                }),
                Err(x) => left.push((Record::Surface(k), x)),
            }
        }
        let moved = Moved::new(&left);
        for (k, n) in self.notes.iter().enumerate() {
            let on = match &n.on {
                NoteOn::Part => Ok(NoteOn::Part),
                NoteOn::Items(items) => all(items).map(NoteOn::Items),
                NoteOn::Record(r) => moved.to(*r).map(NoteOn::Record),
            };
            match on {
                Ok(on) => out.notes.push(Note {
                    lines: n.lines.clone(),
                    on,
                }),
                Err(x) => left.push((Record::Note(k), x)),
            }
        }
        (out, left)
    }
}

/// How the items of a tolerance of [`Pmi::unspecified`] differ from what they should be.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Unspecified<I> {
    /// The faces it should have and does not: they are left without a tolerance of its type. A frame below
    /// it may be for some of them alone.
    pub missing: Vec<I>,
    /// Those that it or a frame below it has and another tolerance of its type names, or that one of its
    /// frames names more than once.
    pub twice: Vec<I>,
}

impl<I> Unspecified<I> {
    /// Whether the items are what they should be.
    #[must_use]
    pub fn is_right(&self) -> bool {
        self.missing.is_empty() && self.twice.is_empty()
    }
}

impl<I: Ord + Clone> Pmi<I> {
    /// Those of the part's `faces` that have no tolerance of the type `kind`, in order and each
    /// once: that neither a frame of [`Self::tolerances`] nor one below a tolerance of
    /// [`Self::overall`] of that type names (RP 4.1 §6.3).
    ///
    /// The type is the [`ToleranceKind`], and no two of them count as one. So a face with a
    /// flatness is still given a general profile, and so is one with a line profile a general
    /// surface profile: neither holds the face where the surface profile does.
    #[must_use]
    pub fn untoleranced(&self, faces: &[I], kind: ToleranceKind) -> Vec<I> {
        let named = self.toleranced(kind);
        let faces: BTreeSet<&I> = faces.iter().collect();
        faces
            .into_iter()
            .filter(|f| !named.contains(f))
            .cloned()
            .collect()
    }

    /// Each of [`Self::unspecified`] held against the part's `faces`.
    #[must_use]
    pub fn check_unspecified(&self, faces: &[I]) -> Vec<Unspecified<I>> {
        let check = |t: &Tolerance<I>| {
            let want = self.untoleranced(faces, t.kind);
            let mut twice = BTreeSet::new();
            for frame in t.frames() {
                let named = self.toleranced(frame.kind);
                let mut has = BTreeSet::new();
                for item in &frame.items {
                    if !has.insert(item) || named.contains(item) {
                        twice.insert(item);
                    }
                }
            }
            let has: BTreeSet<&I> = t.items.iter().collect();
            Unspecified {
                missing: want.iter().filter(|f| !has.contains(f)).cloned().collect(),
                twice: twice.into_iter().cloned().collect(),
            }
        };
        self.unspecified.iter().map(check).collect()
    }

    /// The items of the frames of the type `kind`: of the tolerances of features, and of those below
    /// a tolerance of the whole part, which itself has none.
    fn toleranced(&self, kind: ToleranceKind) -> BTreeSet<&I> {
        self.tolerances
            .iter()
            .chain(&self.overall)
            .flat_map(Tolerance::frames)
            .filter(|t| t.kind == kind)
            .flat_map(|t| &t.items)
            .collect()
    }
}

/// Where the records of a [`Pmi`] go when some are left out: those, in their order.
struct Moved<X>(Vec<(Record, X)>);

impl<X: Clone> Moved<X> {
    /// Without those of `left`.
    fn new(left: &[(Record, X)]) -> Self {
        let mut left = left.to_vec();
        left.sort_by_key(|l| l.0);
        Self(left)
    }

    /// How many left out are before `record`.
    fn before(&self, record: Record) -> usize {
        self.0.partition_point(|l| l.0 < record)
    }

    /// Where `record` goes, or why it was left out.
    fn to(&self, record: Record) -> Result<Record, X> {
        let at = self.before(record);
        if let Some((_, x)) = self.0.get(at).filter(|l| l.0 == record) {
            return Err(x.clone());
        }
        let gone = |first: Record| at - self.before(first);
        Ok(match record {
            Record::Datum(k) => Record::Datum(k - gone(Record::Datum(0))),
            Record::Dimension(k) => Record::Dimension(k - gone(Record::Dimension(0))),
            Record::Tolerance(k) => Record::Tolerance(k - gone(Record::Tolerance(0))),
            Record::Target(k) => Record::Target(k - gone(Record::Target(0))),
            Record::Overall(k) => Record::Overall(k - gone(Record::Overall(0))),
            Record::Unspecified(k) => Record::Unspecified(k - gone(Record::Unspecified(0))),
            Record::Surface(k) => Record::Surface(k - gone(Record::Surface(0))),
            Record::Note(_) | Record::General(_) => record,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A note keeps to its record where records before it are left out, goes with the record's
    /// own refusal where that one is, and a note on items goes by them.
    #[test]
    fn a_note_follows_its_record() {
        let datum = |letters: &str, item: u8| Datum {
            letters: letters.to_owned(),
            items: vec![item],
        };
        let pmi = Pmi {
            datums: vec![datum("A", 1), datum("B", 2), datum("C", 3)],
            notes: vec![
                Note::new("part", NoteOn::Part),
                Note::new("on A", NoteOn::Record(Record::Datum(0))),
                Note::new("on B", NoteOn::Record(Record::Datum(1))),
                Note::new("on C", NoteOn::Record(Record::Datum(2))),
                Note::new("on 2", NoteOn::Items(vec![2])),
                Note::new("on 3", NoteOn::Items(vec![3])),
            ],
            ..Pmi::default()
        };
        let (got, left) = pmi.map(|&i| if i == 2 { Err(i) } else { Ok(vec![i, i + 10]) });
        assert_eq!(
            left,
            [
                (Record::Datum(1), 2),
                (Record::Note(2), 2),
                (Record::Note(4), 2)
            ]
        );
        let notes: Vec<_> = got.notes.iter().map(|n| (n.text(), n.on.clone())).collect();
        assert_eq!(
            notes,
            [
                ("part".to_owned(), NoteOn::Part),
                ("on A".to_owned(), NoteOn::Record(Record::Datum(0))),
                ("on C".to_owned(), NoteOn::Record(Record::Datum(1))),
                ("on 3".to_owned(), NoteOn::Items(vec![3, 13])),
            ]
        );
    }

    /// Notes count by what they are on, and are no PMI elements (RP 4.1 §7.4.3, §10.1.1).
    #[test]
    fn notes_are_counted_by_what_they_are_on() {
        let pmi = Pmi {
            datums: vec![Datum {
                letters: "A".to_owned(),
                items: vec![0],
            }],
            notes: vec![
                Note::new("a\nb", NoteOn::Part),
                Note::new("c", NoteOn::Items(vec![0])),
                Note::new("d", NoteOn::Items(vec![0])),
                Note::new("e", NoteOn::Record(Record::Datum(0))),
            ],
            ..Pmi::default()
        };
        assert_eq!(pmi.note_counts().map(|c| c.1), [4, 1, 2, 1]);
        assert_eq!(pmi.counts()[0].1, 1);
        assert_eq!(pmi.notes[0].lines.len(), 2);
        assert_eq!(pmi.notes[0].text(), "a\nb");
    }

    /// The check of a general tolerance: every face without one of its type, of any frame, once.
    #[test]
    fn a_face_missing_or_named_twice_is_reported() {
        let tolerance = |items: Vec<u8>, lower: Vec<Tolerance<u8>>| Tolerance {
            lower,
            ..Tolerance::new(ToleranceKind::Flatness, 0.1, items)
        };
        let pmi = Pmi {
            tolerances: vec![tolerance(vec![1], vec![tolerance(vec![2], vec![])])],
            unspecified: vec![
                tolerance(vec![3, 4, 5], vec![]),
                tolerance(vec![2, 3, 3], vec![]),
            ],
            ..Pmi::default()
        };
        let faces = [5, 4, 3, 2, 1, 1];
        assert_eq!(pmi.untoleranced(&faces, ToleranceKind::Flatness), [3, 4, 5]);
        let all = pmi.untoleranced(&faces, ToleranceKind::SurfaceProfile);
        assert_eq!(all, [1, 2, 3, 4, 5]);
        let [right, wrong] = &pmi.check_unspecified(&faces)[..] else {
            panic!()
        };
        assert!(right.is_right());
        assert_eq!(
            (&wrong.missing[..], &wrong.twice[..]),
            (&[4, 5][..], &[2, 3][..])
        );
        assert_eq!(pmi.counts()[3].1, 4);
        // A frame below: some of the faces, but none that has a tolerance, and none twice.
        let below = |items: Vec<u8>| Pmi {
            unspecified: vec![tolerance(vec![3, 4, 5], vec![tolerance(items, vec![])])],
            ..pmi.clone()
        };
        let [right] = &below(vec![4, 5]).check_unspecified(&faces)[..] else {
            panic!()
        };
        assert!(right.is_right());
        let [wrong] = &below(vec![1, 3, 4, 4]).check_unspecified(&faces)[..] else {
            panic!()
        };
        assert_eq!(
            (&wrong.missing[..], &wrong.twice[..]),
            (&[][..], &[1, 4][..])
        );
        // One below a tolerance of the whole part names its face.
        let pmi = Pmi {
            overall: vec![tolerance(vec![], vec![tolerance(vec![4], vec![])])],
            ..pmi
        };
        assert_eq!(pmi.untoleranced(&faces, ToleranceKind::Flatness), [3, 5]);
        assert_eq!(pmi.check_unspecified(&faces)[0].twice, [4]);
    }
}
