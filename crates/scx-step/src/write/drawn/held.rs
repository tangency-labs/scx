// Written for solidcorex. Apache-2.0.
//! The pieces of a part's drawn PMI that go into the file, decided before the file is begun, as
//! the records of its semantic PMI are ([`crate::write::pmi`]): first those that write in any
//! edition, then, of these, those the edition the file is in holds.

use std::collections::BTreeSet;

use super::check::{self, Check, Given};
use super::{About, Callout, Drawn, DrawnCause, NAMED_VIEWS, PLACEHOLDERS, Piece, Plane, View};
use crate::pmi::{Item, Record};
use crate::write::edition::{Element, Needs, Taken};
use crate::write::pmi::Records;
use crate::write::pmi::There;
use crate::write::topology::Named;
use crate::write::{Omitted, Part};

/// The pieces of a part's drawn PMI that go into its file, and those that do not.
pub(in crate::write) struct Held<'d> {
    pub drawn: &'d Drawn,
    /// Of each piece, by its place in its list, whether it is in the file.
    pub planes: Vec<bool>,
    pub callouts: Vec<bool>,
    pub placeholders: Vec<bool>,
    pub views: Vec<bool>,
    pub defaults: Vec<bool>,
    /// Why each of the others is left out, in the order found.
    pub left: Vec<(Piece, DrawnCause)>,
    /// The links to records that are not in the file, of callouts that are.
    links: Vec<(usize, Record)>,
}

impl<'d> Held<'d> {
    /// Every piece of `drawn`.
    pub fn all(drawn: &'d Drawn) -> Self {
        let placed = drawn.callouts.iter().map(|c| c.placeholder.is_some());
        Self {
            drawn,
            planes: vec![true; drawn.planes.len()],
            callouts: vec![true; drawn.callouts.len()],
            placeholders: placed.collect(),
            views: vec![true; drawn.views.len()],
            defaults: drawn.views.iter().map(|v| v.default).collect(),
            left: Vec::new(),
            links: Vec::new(),
        }
    }

    /// Leaves out what writes in no edition; `records` are those of the PMI of `part` that write,
    /// and `names` the names of the file's views so far.
    pub fn check(
        &mut self,
        part: &Part<'_>,
        records: &Records<'_>,
        zone: f64,
        names: &mut BTreeSet<&'d str>,
    ) {
        let drawn = self.drawn;
        let at = Given {
            there: There::of(part),
            pmi: &part.pmi,
            zone,
        };
        for (k, p) in drawn.planes.iter().enumerate() {
            let said = check::plane(p);
            keep(&mut self.planes, &mut self.left, k, Piece::Plane, said);
        }
        for (k, c) in drawn.callouts.iter().enumerate() {
            let said = check::callout(&at, drawn, c, &self.planes);
            keep(&mut self.callouts, &mut self.left, k, Piece::Callout, said);
        }
        self.place(|c| {
            let p = c.placeholder.as_ref();
            p.map_or(Ok(()), |p| check::placeholder(&at, c, p))?;
            placed(c, records)
        });
        for (k, v) in drawn.views.iter().enumerate() {
            let said = check::view(drawn, v, names);
            keep(&mut self.views, &mut self.left, k, Piece::View, said);
        }
        let mut one = false;
        self.default_views(|| {
            let two = core::mem::replace(&mut one, true);
            if two {
                Err(DrawnCause::TwoDefaults)
            } else {
                Ok(())
            }
        });
    }

    /// Reports what is held with the edition it needs.
    pub fn needs(&self, part: usize, needs: &mut Needs) {
        let mut add = |held: &[bool], of: fn(usize) -> Piece, first| {
            for (k, _) in held.iter().enumerate().filter(|h| *h.1) {
                needs.add(Element::Drawn { part, piece: of(k) }, first);
            }
        };
        add(&self.placeholders, Piece::Placeholder, PLACEHOLDERS);
        add(&self.defaults, Piece::DefaultView, NAMED_VIEWS);
    }

    /// Leaves out what a file in the edition `taken` with the records `records` does not hold.
    pub fn within(&mut self, records: &Records<'_>, taken: &Taken) {
        let holds = |first| {
            if taken.holds(first) {
                Ok(())
            } else {
                Err(DrawnCause::Edition { first })
            }
        };
        self.place(|c| holds(PLACEHOLDERS).and_then(|()| placed(c, records)));
        self.default_views(|| holds(NAMED_VIEWS));
        self.links = self
            .callouts()
            .flat_map(|(k, c)| c.about.iter().map(move |a| (k, a)))
            .filter_map(|(k, a)| match a {
                About::Record(record) if !records.has(*record) => Some((k, *record)),
                _ => None,
            })
            .collect();
    }

    /// Leaves out the placeholders `own` gives a cause for, each with its callout where that is
    /// drawn with nothing.
    fn place(&mut self, own: impl Fn(&Callout) -> Check) {
        for (k, c) in self.drawn.callouts.iter().enumerate() {
            let on = |of: &[bool]| of.get(k).copied().unwrap_or(false);
            if !on(&self.callouts) {
                off(&mut self.placeholders, k);
            }
            if !on(&self.placeholders) {
                continue;
            }
            let said = own(c);
            if c.drawings.is_empty() && said.is_err() {
                off(&mut self.placeholders, k);
                keep(&mut self.callouts, &mut self.left, k, Piece::Callout, said);
            } else {
                keep(
                    &mut self.placeholders,
                    &mut self.left,
                    k,
                    Piece::Placeholder,
                    said,
                );
            }
        }
    }

    /// Takes the mark of the default view from the views `own` gives a cause for.
    fn default_views(&mut self, mut own: impl FnMut() -> Check) {
        for k in 0..self.defaults.len() {
            if !self.views.get(k).copied().unwrap_or(false) {
                off(&mut self.defaults, k);
            }
            if self.defaults.get(k).copied().unwrap_or(false) {
                let said = own();
                keep(
                    &mut self.defaults,
                    &mut self.left,
                    k,
                    Piece::DefaultView,
                    said,
                );
            }
        }
    }

    /// Whether nothing is in the file.
    pub fn is_empty(&self) -> bool {
        !(self.planes.contains(&true) || self.views.contains(&true))
    }

    pub fn planes(&self) -> impl Iterator<Item = (usize, &'d Plane)> + '_ {
        kept(&self.drawn.planes, &self.planes)
    }

    pub fn callouts(&self) -> impl Iterator<Item = (usize, &'d Callout)> + '_ {
        kept(&self.drawn.callouts, &self.callouts)
    }

    pub fn views(&self) -> impl Iterator<Item = (usize, &'d View)> + '_ {
        kept(&self.drawn.views, &self.views)
    }

    /// Adds the edges and vertices of the part's body `body` that the callouts are about to
    /// `named`, as [`crate::write::pmi::named`] does for the records.
    pub fn name(&self, named: &mut Named, body: usize) {
        let items = self
            .callouts()
            .flat_map(|(_, c)| &c.about)
            .filter_map(|a| match a {
                About::Items(items) => Some(items),
                _ => None,
            });
        for on in items.flatten().filter(|on| on.body == body) {
            match &on.item {
                Item::Edge(e) => {
                    named.edges.insert(*e);
                }
                Item::Vertex(v) => {
                    named.vertices.insert(*v);
                }
                Item::Face(_)
                | Item::Centre(_)
                | Item::CentreOf(_)
                | Item::Construction(_)
                | Item::Curves(_)
                | Item::Curve { .. } => {}
            }
        }
    }

    /// What the file's list says of these ([`Written::omitted`](crate::write::Written::omitted)):
    /// planes, callouts, placeholders, views and default views, then the links.
    pub fn omitted(&self) -> Vec<Omitted> {
        let mut left: Vec<_> = self.left.iter().collect();
        left.sort_by_key(|(piece, _)| match *piece {
            Piece::Plane(k) => (0, k),
            Piece::Callout(k) => (1, k),
            Piece::Placeholder(k) => (2, k),
            Piece::View(k) => (3, k),
            Piece::DefaultView(k) => (4, k),
        });
        let pieces = left
            .into_iter()
            .cloned()
            .map(|(piece, cause)| Omitted::Drawn { piece, cause });
        let links = self
            .links
            .iter()
            .map(|&(callout, record)| Omitted::DrawnLink { callout, record });
        pieces.chain(links).collect()
    }
}

/// That the record the placeholder of `c` is for, the first it names, is one of `records`.
fn placed(c: &Callout, records: &Records<'_>) -> Check {
    match check::first_record(c) {
        Some(record) if !records.has(record) => Err(DrawnCause::RecordLeftOut),
        _ => Ok(()),
    }
}

fn off(held: &mut [bool], k: usize) {
    if let Some(h) = held.get_mut(k) {
        *h = false;
    }
}

/// Takes the piece at `k` out of `held` where `said` gives a cause, and lists it.
fn keep(
    held: &mut [bool],
    left: &mut Vec<(Piece, DrawnCause)>,
    k: usize,
    piece: fn(usize) -> Piece,
    said: Check,
) {
    if let Err(cause) = said {
        off(held, k);
        left.push((piece(k), cause));
    }
}

fn kept<'d: 'h, 'h, T>(
    all: &'d [T],
    held: &'h [bool],
) -> impl Iterator<Item = (usize, &'d T)> + 'h {
    all.iter()
        .enumerate()
        .zip(held)
        .filter(|(_, held)| **held)
        .map(|(x, _)| x)
}
