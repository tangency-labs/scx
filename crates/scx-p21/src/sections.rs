// Written for solidcorex. Apache-2.0.
//! The DATA sections of an exchange, read as one id space.
//!
//! ISO 10303-21:2016 §11.1 allows any number of DATA sections and makes instance names unique
//! across all of them. Asking each section in turn for `#id` costs a search per section, and a
//! file may have as many sections as instances. [`Sections`] keeps one index over all of them: the
//! place of each id's first definition, in id order. One section needs none, as its instances are
//! that index already.
//!
//! The index is a fill-once cell (docs/01-architecture.md, principle 3): a pure function of the
//! sections, filled by the read or by the first look-up, and emptied by every mutable access.

use std::fmt;
use std::ops::{Deref, DerefMut};
use std::sync::OnceLock;

use crate::exchange::{DataSection, Instance};

/// The DATA sections in file order: a slice of [`DataSection`]s that finds an id's first
/// definition with one search however many sections there are.
#[derive(Clone, Default)]
pub struct Sections {
    list: Vec<DataSection>,
    /// Every id's first definition, in id order; empty or not filled for fewer than two sections.
    index: OnceLock<Vec<Place>>,
}

/// Where an instance stands: `list[section].instances()[at]`. Ordered by id, then file order.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Place {
    id: u64,
    section: usize,
    at: usize,
}

/// The place of each id's first definition in `list`, in id order, and the id of every later
/// definition, in file order (each section by id).
fn places(list: &[DataSection]) -> (Vec<Place>, Vec<u64>) {
    let mut places = Vec::with_capacity(list.iter().map(DataSection::len).sum());
    for (section, s) in list.iter().enumerate() {
        places.extend(s.instances().iter().enumerate().map(|(at, (id, _))| Place {
            id: *id,
            section,
            at,
        }));
    }
    places.sort_unstable();
    let mut later = Vec::new();
    places.dedup_by(|b, a| {
        let same = a.id == b.id;
        if same {
            later.push((b.section, b.at, b.id));
        }
        same
    });
    later.sort_unstable();
    (places, later.into_iter().map(|(_, _, id)| id).collect())
}

impl Sections {
    /// Adds a section after the others.
    pub fn push(&mut self, section: DataSection) {
        self.index.take();
        self.list.push(section);
    }

    /// Fills the index now, and returns the id of every instance defined in an earlier section
    /// too, in file order.
    pub(crate) fn fill(&mut self) -> Vec<u64> {
        if self.list.len() < 2 {
            return Vec::new();
        }
        let (index, later) = places(&self.list);
        self.index = OnceLock::from(index);
        later
    }

    /// Whether a look-up is one search now. If not, the next one goes through every instance and
    /// sorts them first: the sections were changed or put together after they were read.
    #[must_use]
    pub fn is_indexed(&self) -> bool {
        self.list.len() < 2 || self.index.get().is_some()
    }

    /// The index, filled if it is not yet. Asked of two sections or more.
    fn index(&self) -> &[Place] {
        self.index.get_or_init(|| places(&self.list).0)
    }

    /// Fills the index now, so that no look-up does.
    pub(crate) fn prepare(&self) {
        if self.list.len() > 1 {
            self.index();
        }
    }

    /// The instance that stands at `place`.
    fn at(&self, place: &Place) -> Option<&Instance> {
        let (_, e) = self.list.get(place.section)?.instances().get(place.at)?;
        Some(e)
    }

    /// The first definition of `#id`. Over two sections or more, `compared` is told of each
    /// index entry read (the tests count them).
    pub(crate) fn first_of(&self, id: u64, mut compared: impl FnMut()) -> Option<&Instance> {
        if let [one] = self.list.as_slice() {
            return one.get(id);
        }
        let index = self.index();
        let k = index
            .binary_search_by(|p| {
                compared();
                p.id.cmp(&id)
            })
            .ok()?;
        self.at(index.get(k)?)
    }

    /// The first definition of every id, in id order.
    pub(crate) fn firsts(&self) -> Vec<(u64, &Instance)> {
        self.index()
            .iter()
            .filter_map(|p| Some((p.id, self.at(p)?)))
            .collect()
    }

    /// The largest id defined.
    pub(crate) fn last_id(&self) -> Option<u64> {
        if let [one] = self.list.as_slice() {
            return one.instances().last().map(|(id, _)| *id);
        }
        self.index().last().map(|p| p.id)
    }
}

impl Deref for Sections {
    type Target = [DataSection];

    fn deref(&self) -> &[DataSection] {
        &self.list
    }
}

/// The sections to change, the index emptied first.
impl DerefMut for Sections {
    fn deref_mut(&mut self) -> &mut [DataSection] {
        self.index.take();
        &mut self.list
    }
}

impl From<Vec<DataSection>> for Sections {
    fn from(list: Vec<DataSection>) -> Self {
        Self {
            list,
            index: OnceLock::new(),
        }
    }
}

impl<'a> IntoIterator for &'a Sections {
    type Item = &'a DataSection;
    type IntoIter = std::slice::Iter<'a, DataSection>;

    fn into_iter(self) -> Self::IntoIter {
        self.list.iter()
    }
}

impl<'a> IntoIterator for &'a mut Sections {
    type Item = &'a mut DataSection;
    type IntoIter = std::slice::IterMut<'a, DataSection>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}

/// Equal sections, whether or not either index is filled.
impl PartialEq for Sections {
    fn eq(&self, other: &Self) -> bool {
        self.list == other.list
    }
}

impl fmt::Debug for Sections {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.list.fmt(f)
    }
}

#[cfg(test)]
mod tests;
