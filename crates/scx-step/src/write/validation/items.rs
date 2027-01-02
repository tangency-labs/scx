// Written for solidcorex. Apache-2.0.
//! The validation properties of a part's items by themselves (the CAx-IF practice for geometric
//! and assembly validation properties 4.6, section 4.5): the volume, area and centroid of a
//! body, the area of a face and the length of an edge, each where the caller asks for them
//! ([`ItemValidation`]).
//!
//! The properties are on a `SHAPE_ASPECT` of the part's shape, which has an `ID_ATTRIBUTE` of
//! its own (AP242's rule on semantic PMI, section 4.5.1) and names its item in a
//! `GEOMETRIC_ITEM_SPECIFIC_USAGE`. A body the file has as several solids names them in an
//! `ITEM_IDENTIFIED_REPRESENTATION_USAGE`, the practice's form for more than one; a body with
//! both solids and sheets has an aspect for each. [`crate::validation::compare`] reads them back.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{EdgeId, Entity, FaceId};
use scx_mass::{Estimate, MassError, RelAccuracy, edge_length, face_area};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::super::topology::in_surface_model;
use super::super::{Body, Omitted};
use super::{Validation, area_item, r, s, state, totals, value_of, within};
use crate::validation::within as near;

/// Which items of a part have validation properties of their own, beside the part's. None by
/// default: each costs the file about ten entities.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
#[allow(clippy::struct_excessive_bools)] // one switch for each kind of item, all independent
pub struct ItemValidation {
    /// Each body: its solids' volume, area and centroid, its sheets' area and centroid.
    pub bodies: bool,
    /// Each face: its area.
    pub faces: bool,
    /// Each edge: its length.
    pub edges: bool,
    /// Each mesh ([`WriteOptions::meshes`](crate::write::WriteOptions::meshes)): the number of
    /// its triangles, their area and its centroid.
    pub meshes: bool,
}

impl ItemValidation {
    /// Every kind of item.
    pub const ALL: Self = Self {
        bodies: true,
        faces: true,
        edges: true,
        meshes: true,
    };
    /// Bodies alone.
    pub const BODIES: Self = Self {
        bodies: true,
        faces: false,
        edges: false,
        meshes: false,
    };
}

/// Whether an item's estimate is written: as [`within`] says of a part's, it is near enough and no
/// area it rests on is an estimate alone. One on gaps that are only sampled is written and counted
/// ([`Items::write`], row PF8739).
fn stands(e: &Estimate, accuracy: RelAccuracy) -> bool {
    e.area_owed.is_none() && near(e, accuracy)
}

/// The items a body is written as.
#[derive(Clone, Debug, Default)]
pub(crate) struct Written {
    /// Its `MANIFOLD_SOLID_BREP`s and `BREP_WITH_VOIDS` (entity ids).
    pub solids: Vec<u64>,
    /// Its surface models.
    pub sheets: Vec<u64>,
    /// The first id of its surface models' entities: what is at or past it is in the sheets'
    /// representation.
    pub sheets_from: Option<u64>,
    /// The other entities of a face or an edge written in several, by the first of them.
    pub rest: BTreeMap<u64, Vec<u64>>,
}

impl Written {
    /// `of` with every entity it is written as where it is the first of them; none for another
    /// of them, whose values are the first one's.
    fn items(&self, of: u64, later: &BTreeSet<u64>) -> Option<Vec<u64>> {
        let rest = self.rest.get(&of).into_iter().flatten().copied();
        (!later.contains(&of)).then(|| core::iter::once(of).chain(rest).collect())
    }
}

/// A part whose items state values.
pub(crate) struct Items<'a> {
    pub part: usize,
    pub which: ItemValidation,
    pub accuracy: RelAccuracy,
    pub bodies: &'a [Body<'a>],
    /// What each body is written as.
    pub written: &'a [Written],
    /// The faces written, by body.
    pub faces: &'a [Vec<(FaceId, u64)>],
    /// The edges written, by body.
    pub edges: &'a [Vec<(EdgeId, u64)>],
    /// The representations of the part's solids and of its sheets.
    pub reps: [Option<u64>; 2],
    /// The part's `PRODUCT_DEFINITION_SHAPE`.
    pub pds: u64,
    /// The context of its units.
    pub ctx: u64,
    /// The unit of the file's lengths.
    pub length: u64,
}

impl Items<'_> {
    /// Writes the values asked for and gives those that could not be measured, and how many bodies,
    /// faces and edges have values written that rest on gaps only sampled.
    pub(crate) fn write(
        &self,
        w: &mut Writer,
        cx: &mut Cx<'_>,
    ) -> Result<(Vec<Omitted>, usize), P21Error> {
        let (mut omitted, mut sampled) = (Vec::new(), 0);
        for (body, (b, written)) in self.bodies.iter().zip(self.written).enumerate() {
            if self.which.bodies {
                sampled += usize::from(self.body(w, body, b, written, &mut omitted, cx)?);
            }
            let mut budget = cx.budget();
            let mut left = |at: Entity, error: Option<MassError>| {
                omitted.push(Omitted::Item {
                    body,
                    at: Some(at),
                    error,
                });
            };
            let later: BTreeSet<u64> = written.rest.values().flatten().copied().collect();
            let faces = self.faces.get(body).filter(|_| self.which.faces);
            for &(id, entity) in faces.into_iter().flatten() {
                let Some(face) = b.body.face(id) else {
                    continue;
                };
                let Some(items) = written.items(entity, &later) else {
                    continue;
                };
                match face_area(face, self.accuracy, cx.scratch, &mut budget, cx.stop) {
                    Ok(e) if stands(&e, self.accuracy) => {
                        sampled += usize::from(!e.gaps_proved);
                        let sheet = in_surface_model(face);
                        let of = format!("face #{entity}");
                        let aspect = self.aspect(w, &of, written, &items)?;
                        let item = area_item(w, sheet, e.value)?;
                        let name = if sheet {
                            "independent surface area"
                        } else {
                            "surface area"
                        };
                        value_of(w, aspect, &format!("area of {of}"), name, item, self.ctx)?;
                    }
                    Ok(_) => left(Entity::Face(id), None),
                    Err(e) => left(Entity::Face(id), Some(e)),
                }
            }
            let edges = self.edges.get(body).filter(|_| self.which.edges);
            for &(id, entity) in edges.into_iter().flatten() {
                let Some(edge) = b.body.edge(id) else {
                    continue;
                };
                let Some(items) = written.items(entity, &later) else {
                    continue;
                };
                match edge_length(edge, self.accuracy, &mut budget, cx.stop) {
                    Ok(e) if stands(&e, self.accuracy) => {
                        sampled += usize::from(!e.gaps_proved);
                        let of = format!("edge #{entity}");
                        let aspect = self.aspect(w, &of, written, &items)?;
                        let length = w.length(e.value);
                        let item = w.add_distinct(Instance::simple(
                            "MEASURE_REPRESENTATION_ITEM",
                            vec![
                                s("curve length measure"),
                                Param::typed("LENGTH_MEASURE", Param::Real(length)),
                                r(self.length),
                            ],
                        ))?;
                        let name = "independent curve length";
                        value_of(w, aspect, &format!("length of {of}"), name, item, self.ctx)?;
                    }
                    Ok(_) => left(Entity::Edge(id), None),
                    Err(e) => left(Entity::Edge(id), Some(e)),
                }
            }
        }
        Ok((omitted, sampled))
    }

    /// The values of one body, and whether any written rest on gaps only sampled.
    fn body(
        &self,
        w: &mut Writer,
        body: usize,
        b: &Body<'_>,
        written: &Written,
        omitted: &mut Vec<Omitted>,
        cx: &mut Cx<'_>,
    ) -> Result<bool, P21Error> {
        if written.solids.is_empty() && written.sheets.is_empty() {
            return Ok(false);
        }
        // As they were written: what is written twice is twice in the items the aspect names.
        let faces = self.faces.get(body).map_or(&[][..], Vec::as_slice);
        let mut budget = cx.budget();
        let mut left = |error| {
            omitted.push(Omitted::Item {
                body,
                at: None,
                error,
            });
        };
        let v = match totals(
            self.part,
            [(b.body, faces)],
            self.accuracy,
            cx.scratch,
            &mut budget,
            cx.stop,
        ) {
            Ok(v) if within(&v, self.accuracy) => v,
            Ok(_) => {
                left(None);
                return Ok(false);
            }
            Err(e) => {
                left(Some(e));
                return Ok(false);
            }
        };
        let solids = Validation {
            sheet_area: None,
            sheet_centroid: None,
            ..v
        };
        let sheets = Validation {
            volume: None,
            centroid: None,
            solid_area: None,
            ..v
        };
        for (kind, items, v) in [
            ("solid", &written.solids, solids),
            ("surface model", &written.sheets, sheets),
        ] {
            let Some(first) = items.first() else {
                continue;
            };
            let of = format!("{kind} #{first}");
            let aspect = self.aspect(w, &of, written, items)?;
            state(w, &v, &of, aspect, self.ctx)?;
        }
        Ok(!v.gaps_proved)
    }

    /// The aspect that names `items` of a body, `of` in words, which are all in one
    /// representation.
    fn aspect(
        &self,
        w: &mut Writer,
        of: &str,
        written: &Written,
        items: &[u64],
    ) -> Result<u64, P21Error> {
        let [solid_rep, sheet_rep] = self.reps;
        let sheet = |id: &u64| written.sheets_from.is_some_and(|from| *id >= from);
        let rep = if items.first().is_some_and(sheet) {
            sheet_rep
        } else {
            solid_rep
        };
        aspect(w, of, self.pds, rep, items)
    }
}

/// The aspect of the part's shape `pds` that names `items`, `of` in words, which are all in the
/// representation `rep`.
pub(crate) fn aspect(
    w: &mut Writer,
    of: &str,
    pds: u64,
    rep: Option<u64>,
    items: &[u64],
) -> Result<u64, P21Error> {
    let aspect = w.add_distinct(Instance::simple(
        "SHAPE_ASPECT",
        vec![s(of), s(""), r(pds), Param::Enum("F".into())],
    ))?;
    // Unique among the part's, as the practice's section 4.5.1 asks.
    w.add_distinct(Instance::simple(
        "ID_ATTRIBUTE",
        vec![s(&format!("{of} for #{pds}")), r(aspect)],
    ))?;
    let (kind, item) = match items {
        [one] => ("GEOMETRIC_ITEM_SPECIFIC_USAGE", r(*one)),
        // A defined type in a select is typed (ISO 10303-21 §12.1.8).
        _ => (
            "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
            Param::typed(
                "SET_REPRESENTATION_ITEM",
                Param::List(items.iter().map(|i| r(*i)).collect()),
            ),
        ),
    };
    if let Some(rep) = rep {
        w.add_distinct(Instance::simple(
            kind,
            vec![
                s("Shape for Validation Properties"),
                s(""),
                r(aspect),
                r(rep),
                item,
            ],
        ))?;
    }
    Ok(aspect)
}
