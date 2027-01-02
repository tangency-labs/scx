// Written for solidcorex. Apache-2.0.
//! Which records of a part's PMI write in any edition, decided for every one of them before the
//! first is written: a record left out leaves no entity behind, and every one that does not write
//! is named, not only the first. What hangs on one left out goes with it ([`super::records`]).

use std::collections::BTreeSet;

use scx_brep::Brep;

use super::super::Part;
use super::super::error::PmiCause;
use super::super::topology::{Named, writable};
use super::records::{Check, Held, One};
use super::tolerance::Toleranced;
use super::{centre, dimensions};
use crate::pmi::{
    Applies, Cell, Datum, Dimension, General, Item, Measured, Note, NoteOn, On, Record, Target,
    TargetKind, TargetShape, Tolerance,
};

/// The records of the PMI of `part` that write, and why the others do not. With `figures` a target
/// must have an area or length its validation property can state.
pub(crate) fn check<'p>(part: &'p Part<'_>, figures: bool) -> Held<'p> {
    let (bodies, pmi) = (&part.bodies, &part.pmi);
    let mut out = Held::all(pmi);
    if pmi.is_empty() {
        return out;
    }
    if !pmi.unspecified.is_empty() {
        let faces = bodies.iter().enumerate().flat_map(|(body, b)| {
            b.body.faces().map(move |f| On {
                body,
                item: Item::Face(f.id()),
            })
        });
        let faces: Vec<On> = faces.collect();
        let rest = |t: &Tolerance<On>| pmi.untoleranced(&faces, t.kind);
        out.records.rest = pmi.unspecified.iter().map(rest).collect();
    }
    // A datum of targets alone is there where it has a target.
    let on_targets: BTreeSet<&str> = pmi.on_targets.iter().map(String::as_str).collect();
    let on_targets = pmi
        .targets
        .iter()
        .filter_map(|t| on_targets.get(t.datum.as_str()));
    let on_targets = on_targets.copied().filter(|letters| !letters.is_empty());
    let of_sizes = pmi.dimensions.iter().filter_map(|d| d.datum.as_deref());
    let mut seen = Seen {
        there: There::of(part),
        figures,
        records: [
            pmi.datums.len(),
            pmi.dimensions.len(),
            pmi.tolerances.len(),
            pmi.targets.len(),
            pmi.overall.len(),
            pmi.unspecified.len(),
        ],
        given: pmi
            .datums
            .iter()
            .map(|d| d.letters.as_str())
            .chain(of_sizes)
            .chain(on_targets)
            .collect(),
        datums: BTreeSet::new(),
        targets: BTreeSet::new(),
    };
    out.sift(|_, one| match one {
        One::Datum(d) => seen.datum(d),
        One::Dimension(d) => seen.dimension(d),
        One::Target(t) => seen.target(t),
        One::Tolerance(t) => seen.tolerance(t, Bare::Nothing),
        One::Overall(t) if !t.items.is_empty() => Err(PmiCause::OverallItems),
        One::Overall(t) => seen.tolerance(t, Bare::Part),
        One::Unspecified(t, rest) => seen.tolerance(t, Bare::Rest(rest)),
        One::General(g) => general(g),
        One::Note(n) => seen.note(n),
    });
    out
}

/// What a frame without items is on.
#[derive(Clone, Copy)]
enum Bare<'a> {
    /// Nothing: it needs items.
    Nothing,
    /// The whole part.
    Part,
    /// The faces without a tolerance of its type; none where there are none, or where it may not
    /// have them.
    Rest(&'a [On]),
}

/// What a part has for its PMI to be on.
pub(crate) struct There<'a> {
    /// Its bodies, with their edges and vertices that can have an entity.
    bodies: Vec<(&'a Brep, Named)>,
    /// How many items of construction geometry it has.
    construction: usize,
    /// How many curves each of its sets has.
    curves: Vec<usize>,
}

impl<'a> There<'a> {
    pub fn of(part: &Part<'a>) -> Self {
        let bodies = part.bodies.iter();
        Self {
            bodies: bodies.map(|b| (b.body, writable(b.body))).collect(),
            construction: part.construction.len(),
            curves: part.curves.iter().map(|set| set.curves.len()).collect(),
        }
    }

    /// That `on` has an entity in the file: every face of the part's bodies has, the edges and
    /// vertices its faces' loops run on, which each body has with it, and all that is in the part's
    /// own lists.
    pub fn written(&self, on: &On) -> Check {
        let not = || PmiCause::NotWritten { item: on.clone() };
        let body = || self.bodies.get(on.body).ok_or_else(not);
        let written = match on.item {
            Item::Face(f) => body()?.0.face(f).is_some(),
            Item::Edge(e) => body()?.1.edges.contains(&e),
            Item::Vertex(v) => body()?.1.vertices.contains(&v),
            Item::Centre(_) | Item::CentreOf(_) => {
                body()?;
                return Err(PmiCause::CentreNotAlone);
            }
            Item::Construction(k) => k < self.construction,
            Item::Curves(k) => k < self.curves.len(),
            Item::Curve { set, curve } => self.curves.get(set).is_some_and(|n| curve < *n),
        };
        if written { Ok(()) } else { Err(not()) }
    }
}

/// What the records are checked against, and what those checked so far establish.
struct Seen<'a, 'p> {
    /// What the part has.
    there: There<'a>,
    /// Whether a target's area or length is stated.
    figures: bool,
    /// How many datums, dimensions, tolerances, datum targets, tolerances of the whole part and
    /// of the faces without one are given.
    records: [usize; 6],
    /// The letters of every datum given, one that does not write too.
    given: BTreeSet<&'p str>,
    /// The letters of the datums that write.
    datums: BTreeSet<&'p str>,
    /// The (datum letters, number) of each datum target that writes.
    targets: BTreeSet<(&'p str, &'p str)>,
}

impl<'p> Seen<'_, 'p> {
    /// The items of a feature: at least one, each written.
    fn items(&self, items: &[On]) -> Check {
        if items.is_empty() {
            return Err(PmiCause::NoItems);
        }
        items.iter().try_for_each(|on| self.there.written(on))
    }

    /// The items of a feature, or centres and nothing else.
    fn feature(&self, items: &[On]) -> Check {
        if !centre::only(items) {
            return self.items(items);
        }
        items.iter().try_for_each(|on| {
            let brep = self.there.bodies.get(on.body).map(|b| b.0);
            centre::of(brep, on).map(|_| ())
        })
    }

    /// `letters` for a datum of their own.
    fn letters(&self, letters: &str) -> Check {
        if letters.is_empty() || self.datums.contains(letters) {
            return Err(PmiCause::Letters {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }

    /// That some record gives the datum `letters`, for another to name it.
    fn known(&self, letters: &str) -> Check {
        if !self.given.contains(letters) {
            return Err(PmiCause::UnknownDatum {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }

    fn datum(&mut self, d: &'p Datum<On>) -> Check {
        self.letters(&d.letters)?;
        self.items(&d.items)?;
        self.datums.insert(&d.letters);
        Ok(())
    }

    fn dimension(&mut self, d: &'p Dimension<On>) -> Check {
        dimensions::check(d)?;
        if !d.path.is_empty() {
            self.feature(&d.path)?;
        }
        match &d.measured {
            Measured::Size { items, .. } => match &d.datum {
                None => self.feature(items),
                Some(letters) => {
                    self.items(items)?;
                    self.letters(letters)?;
                    self.datums.insert(letters);
                    Ok(())
                }
            },
            Measured::Pattern { features, .. } => {
                if features.len() < 2 {
                    return Err(PmiCause::PatternTooSmall);
                }
                features.iter().try_for_each(|items| self.feature(items))
            }
            Measured::Distance { from, to, .. } | Measured::Angle { from, to } => {
                self.feature(from)?;
                self.feature(to)
            }
        }
    }

    fn target(&mut self, t: &'p Target<On>) -> Check {
        let TargetKind::Placed {
            shape, on, movable, ..
        } = &t.kind
        else {
            return Err(PmiCause::TargetGeometry);
        };
        self.known(&t.datum)?;
        let number = (t.datum.as_str(), t.id.as_str());
        if t.id.is_empty() || self.targets.contains(&number) {
            return Err(PmiCause::TargetId {
                datum: t.datum.clone(),
                id: t.id.clone(),
            });
        }
        let sizes = match *shape {
            TargetShape::Point => [None, None],
            TargetShape::Line { length } => [Some(length), None],
            TargetShape::Circle { diameter } | TargetShape::CircularCurve { diameter } => {
                [Some(diameter), None]
            }
            TargetShape::Rectangle { length, width } => [Some(length), Some(width)],
        };
        if let Some(value) = sizes
            .into_iter()
            .flatten()
            .find(|v| !(v.is_finite() && *v > 0.0))
        {
            return Err(PmiCause::NotALength { value });
        }
        if let Some(d) = movable
            && !(d.iter().all(|v| v.is_finite()) && d.iter().any(|v| *v != 0.0))
        {
            return Err(PmiCause::TargetMovable);
        }
        if !on.is_empty() {
            self.feature(on)?;
        }
        let mut stated = [shape.area(), shape.length()].into_iter().flatten();
        if self.figures && !stated.all(f64::is_finite) {
            return Err(PmiCause::TargetExtent);
        }
        self.targets.insert(number);
        Ok(())
    }

    /// A note: a text, on what has an entity. One on a record that is given and left out is told
    /// apart after ([`Held::sift`]).
    fn note(&self, n: &Note<On>) -> Check {
        if n.lines.iter().all(|l| l.text.trim_matches('\n').is_empty()) {
            return Err(PmiCause::NoteText);
        }
        let [
            datums,
            dimensions,
            tolerances,
            targets,
            overall,
            unspecified,
        ] = self.records;
        match &n.on {
            NoteOn::Part => Ok(()),
            NoteOn::Items(items) => self.feature(items),
            NoteOn::Record(Record::Datum(k)) if *k < datums => Ok(()),
            NoteOn::Record(Record::Dimension(k)) if *k < dimensions => Ok(()),
            NoteOn::Record(Record::Tolerance(k)) if *k < tolerances => Ok(()),
            NoteOn::Record(Record::Target(k)) if *k < targets => Ok(()),
            NoteOn::Record(Record::Overall(k)) if *k < overall => Ok(()),
            NoteOn::Record(Record::Unspecified(k)) if *k < unspecified => Ok(()),
            NoteOn::Record(_) => Err(PmiCause::NoteRecord),
        }
    }

    /// A tolerance and the frames below it, each before those below it as they are written: a
    /// composite tolerance writes whole or not at all.
    ///
    /// A frame without items has the faces of the frame above it, so it is given them only where
    /// that one has none either: below a frame with a list it needs a list too. And only one of
    /// that frame's type: the frames of a composite tolerance refine one characteristic (RP 4.1
    /// §6.9.9), and another type leaves out other faces, which would be taken for its own.
    fn tolerance(&self, t: &Tolerance<On>, bare: Bare<'_>) -> Check {
        self.frame(t, bare)?;
        let mut stack = vec![(t, bare)];
        while let Some((above, bare)) = stack.pop() {
            let bare = match bare {
                Bare::Rest(_) if !above.items.is_empty() => Bare::Rest(&[]),
                bare => bare,
            };
            for lower in &above.lower {
                if matches!(bare, Bare::Rest(rest) if !rest.is_empty())
                    && lower.items.is_empty()
                    && lower.kind != above.kind
                {
                    return Err(PmiCause::GroupKind {
                        above: above.kind,
                        lower: lower.kind,
                    });
                }
                self.frame(lower, bare)?;
                stack.push((lower, bare));
            }
        }
        Ok(())
    }

    fn frame(&self, t: &Tolerance<On>, bare: Bare<'_>) -> Check {
        if let Some(c) = t.contradiction() {
            return Err(PmiCause::Contradiction(c));
        }
        let on = match bare {
            Bare::Part if t.items.is_empty() => Toleranced::Part,
            Bare::Nothing | Bare::Part => Toleranced::Feature,
            Bare::Rest(rest) => Toleranced::Group(t.items_or(rest)),
        };
        super::tolerance::modifiers_fit(t, on)?;
        // A plane lies beside the representation of a body, and one without a face has none.
        let shown = |b: &(&Brep, Named)| b.0.faces().next().is_some();
        if !t.affected_planes.is_empty() && !self.there.bodies.iter().any(shown) {
            return Err(PmiCause::NoItems);
        }
        let zone = t.zone_with_datum.as_ref();
        if t.datums.len() > 3 || zone.is_some_and(|z| z.datums.len() > 3) {
            return Err(PmiCause::TooManyDatums);
        }
        if t.kind.needs_datums() && t.datums.is_empty() {
            return Err(PmiCause::NeedsDatum);
        }
        if t.kind.takes_no_datums() && !t.datums.is_empty() {
            return Err(PmiCause::TakesNoDatum);
        }
        if !(t.value_mm.is_finite() && t.value_mm >= 0.0) {
            return Err(PmiCause::NotALength { value: t.value_mm });
        }
        match on {
            Toleranced::Part => {}
            // The faces the caller gives none for are the part's own, each of which is written.
            Toleranced::Group(rest) if t.items.is_empty() && !rest.is_empty() => {}
            // Each element is an aspect of its own in the group.
            Toleranced::Group(items) if !items.is_empty() => {
                let mut members = t.members(items).into_iter();
                members.try_for_each(|element| self.feature(element))?;
            }
            Toleranced::Feature | Toleranced::Group(_) => self.feature(&t.items)?,
        }
        // The reader counts a zone's definitions of every kind together.
        let definitions = t.projected.len() + t.runout.len() + usize::from(t.non_uniform);
        let count = definitions.max(t.affected_planes.len());
        if count > crate::pmi::MAX_HELD {
            return Err(PmiCause::TooManyZoneDefinitions { count });
        }
        // A zone may project from a feature that names nothing.
        let mut from = t.projected.iter().map(|p| &p.from);
        from.try_for_each(|f| {
            if f.is_empty() {
                Ok(())
            } else {
                self.feature(f)
            }
        })?;
        for d in t.runout.iter().filter_map(|r| r.reference.as_ref()) {
            self.feature(&d.relating)?;
            self.feature(&d.related)?;
        }
        for c in t.compartments() {
            let mut letters = BTreeSet::new();
            if c.references.is_empty()
                || (c.references.len() == 1 && !c.modifiers.is_empty())
                || !c.references.iter().all(|d| letters.insert(&d.letters))
            {
                return Err(PmiCause::Compartment);
            }
        }
        let mut datums = t.compartments().flat_map(|c| &c.references);
        datums.try_for_each(|d| self.known(&d.letters))
    }
}

/// That a general tolerance says something, and each of its values is in order.
fn general(g: &General) -> Check {
    if g.is_empty() {
        return Err(PmiCause::GeneralEmpty);
    }
    let right = g.cells.iter().all(Cell::in_order);
    if right {
        Ok(())
    } else {
        Err(PmiCause::GeneralCell)
    }
}

/// The rules of the schema that `g`, a general tolerance that writes, does not keep. A cell of
/// `default_tolerance_table` needs a number of significant digits or a range of sizes (WR3) and
/// deviations (WR4): one of decimal places, as the practice has it (RP 4.1 §4.1, Figure 3), never
/// keeps the first, nor the second where it says nothing of deviations.
pub(super) fn unruly(g: &General) -> Option<PmiCause> {
    let mut places = g
        .cells
        .iter()
        .filter(|c| matches!(c.of, Applies::Decimals(_)));
    let first = places.next()?;
    Some(PmiCause::GeneralPlaces {
        deviations: first.limits.is_some() && places.all(|c| c.limits.is_some()),
    })
}

/// Whether `deviation` and `grade` are an ISO 286-1 class: one or two letters of one case,
/// grade `01`, `0` or `1` to `18`.
pub(super) fn fit_class(deviation: &str, grade: &str) -> bool {
    let letters = (1..=2).contains(&deviation.len())
        && deviation.chars().all(|c| c.is_ascii_alphabetic())
        && (deviation.chars().all(|c| c.is_ascii_uppercase())
            || deviation.chars().all(|c| c.is_ascii_lowercase()));
    let grade_ok = grade == "01"
        || grade
            .parse::<u8>()
            .is_ok_and(|g| g <= 18 && grade == g.to_string());
    letters && grade_ok
}
