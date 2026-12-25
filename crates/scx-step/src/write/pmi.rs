// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's
// `kernel-solidcore` `step_out/pmi.rs` (`write_pmi`), written into the export's own section
// in place of a re-parse of its text. Apache-2.0.
//! One part's semantic PMI ([`crate::pmi`]), written after its representations: every record
//! as given, or the whole write refused.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Scratch;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_mass::{MassError, RelAccuracy, edge_length, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_p21::Writer;
use scx_p21::exchange::{Instance, Param, Record as P21Record};
use scx_surface::Surface;

use super::error::PmiCause;
use super::topology::Named;
use super::{WriteError, geometry, p42, r, refs, s};
use crate::pmi::{
    Compartment, Datum, DatumRef, Dimension, Item, Limits, Material, Measured, On, Pmi, Qualifier,
    Record, Standard, Target, TargetKind, TargetShape, Tolerance, Zone,
};

/// What one body of the part wrote.
pub(crate) struct BodyOut<'a> {
    pub brep: &'a Brep,
    pub faces: &'a [(FaceId, u64)],
    pub edges: &'a [(EdgeId, u64)],
    pub vertices: &'a [(VertexId, u64)],
    /// The first id of the body's surface model: what is at or past it is in the part's
    /// `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`, the rest in its `ADVANCED_BREP_...`.
    pub sheets_from: Option<u64>,
}

/// What the part's PMI points at.
pub(crate) struct Anchors<'a> {
    pub part: usize,
    pub pd: u64,
    pub pctx: u64,
    pub pds: u64,
    pub mm: u64,
    pub rad: u64,
    pub ctx: u64,
    pub solid_rep: Option<u64>,
    pub sheet_rep: Option<u64>,
    pub bodies: &'a [BodyOut<'a>],
}

type Fail = (Record, PmiCause);

/// What the part's validation properties are written with: the accuracy asked and the pieces of
/// the operation the integrator reads.
pub(crate) struct Measure<'a> {
    pub accuracy: RelAccuracy,
    pub scratch: &'a mut Scratch,
    pub budget: &'a mut Budget,
    pub stop: &'a Stop,
}

/// What an element's affected-geometry figures could not be stated for.
pub(crate) struct Unstated {
    pub record: Record,
    /// The integrator's refusal, or `None` where its estimate was past the accuracy asked.
    pub error: Option<MassError>,
}

/// What the part's validation properties left out and owe.
#[derive(Default)]
pub(crate) struct Written {
    pub unstated: Vec<Unstated>,
    pub owed: Option<Owed>,
}

struct Out<'w, 'a, 'm> {
    w: &'w mut Writer,
    at: &'a Anchors<'a>,
    datums: BTreeMap<String, u64>,
    systems: BTreeMap<String, u64>,
    /// The (datum letters, number) of each datum target written.
    targets: BTreeSet<(String, String)>,
    /// With validation properties: how to measure what each element affects.
    measure: Option<Measure<'m>>,
    done: Written,
}

fn add(w: &mut Writer, name: &str, params: Vec<Param>) -> Result<u64, WriteError> {
    Ok(w.add_distinct(Instance::simple(name, params))?)
}

fn real(v: f64) -> Param {
    Param::Real(v)
}

fn logical(b: bool) -> Param {
    Param::Enum(if b { "T" } else { "F" }.to_owned())
}

/// Writes `pmi` for the part `at` names, with its validation properties if `validation` is
/// given. Refused with the first record that does not write.
pub(crate) fn write(
    w: &mut Writer,
    at: &Anchors<'_>,
    pmi: &Pmi<On>,
    validation: Option<Measure<'_>>,
) -> Result<Written, WriteError> {
    let counts = validation.is_some();
    let mut out = Out {
        w,
        at,
        datums: BTreeMap::new(),
        systems: BTreeMap::new(),
        targets: BTreeSet::new(),
        measure: validation,
        done: Written::default(),
    };
    let fail = |(record, cause): Fail| WriteError::Pmi {
        part: at.part,
        record,
        cause,
    };
    for (k, d) in pmi.datums.iter().enumerate() {
        out.datum(k, d).map_err(|e| e.into_write(fail))?;
    }
    // Dimensions before tolerances: a sized feature may establish a datum a frame names.
    for (k, d) in pmi.dimensions.iter().enumerate() {
        out.dimension(k, d).map_err(|e| e.into_write(fail))?;
    }
    // Targets after the datums (and sizes) that may establish theirs.
    for (k, t) in pmi.targets.iter().enumerate() {
        out.target(k, t).map_err(|e| e.into_write(fail))?;
    }
    for (k, t) in pmi.tolerances.iter().enumerate() {
        out.tolerance(k, t).map_err(|e| e.into_write(fail))?;
    }
    out.context(pmi.standard).map_err(|e| e.into_write(fail))?;
    if counts {
        out.counts(pmi).map_err(|e| e.into_write(fail))?;
    }
    Ok(out.done)
}

/// The edges and vertices of the part's body `body` that `pmi` is on. The writer gives each an
/// entity to refer to even where it is a whole sphere's seam or that seam's end, which it
/// otherwise leaves out.
pub(crate) fn named(pmi: &Pmi<On>, body: usize) -> Named {
    let measured = pmi.dimensions.iter().flat_map(|d| match &d.measured {
        Measured::Size { items, .. } => items.iter().collect::<Vec<_>>(),
        Measured::Pattern { features, .. } => features.iter().flatten().collect(),
        Measured::Distance { from, to, .. } | Measured::Angle { from, to } => {
            from.iter().chain(to).collect()
        }
    });
    let targets = pmi.targets.iter().flat_map(|t| match &t.kind {
        TargetKind::Placed { on, .. } | TargetKind::Area(on) | TargetKind::Curve(on) => on,
    });
    let mut frames: Vec<&Tolerance<On>> = pmi.tolerances.iter().collect();
    let mut toleranced = Vec::new();
    while let Some(t) = frames.pop() {
        toleranced.extend(&t.items);
        frames.extend(&t.lower);
    }
    let datums = pmi.datums.iter().flat_map(|d| &d.items);
    let mut out = Named::default();
    for on in datums.chain(measured).chain(targets).chain(toleranced) {
        match on.item {
            Item::Edge(e) if on.body == body => {
                out.edges.insert(e);
            }
            Item::Vertex(v) if on.body == body => {
                out.vertices.insert(v);
            }
            _ => {}
        }
    }
    out
}

/// A record's refusal, or the exchange's.
enum E {
    Pmi(Fail),
    Write(WriteError),
}

impl E {
    fn into_write(self, fail: impl Fn(Fail) -> WriteError) -> WriteError {
        match self {
            Self::Pmi(f) => fail(f),
            Self::Write(e) => e,
        }
    }
}

impl From<WriteError> for E {
    fn from(e: WriteError) -> Self {
        Self::Write(e)
    }
}

impl From<scx_p21::P21Error> for E {
    fn from(e: scx_p21::P21Error) -> Self {
        Self::Write(e.into())
    }
}

type R<T> = Result<T, E>;

impl Out<'_, '_, '_> {
    fn add(&mut self, name: &str, params: Vec<Param>) -> R<u64> {
        Ok(add(self.w, name, params)?)
    }

    /// A shape aspect's four: name, description, the part's shape, `product_definitional`.
    fn four(&self, name: &str, definitional: bool) -> Vec<Param> {
        vec![s(name), Param::Unset, r(self.at.pds), logical(definitional)]
    }

    /// The written entities of `on` with their representations.
    fn entities(&self, on: On) -> Result<Vec<(u64, u64)>, PmiCause> {
        let not = || PmiCause::NotWritten { item: on };
        let b = self.at.bodies.get(on.body).ok_or_else(not)?;
        let ids: Vec<u64> = match on.item {
            Item::Face(f) => b.faces.iter().filter(|x| x.0 == f).map(|x| x.1).collect(),
            Item::Edge(e) => b.edges.iter().filter(|x| x.0 == e).map(|x| x.1).collect(),
            Item::Vertex(v) => b
                .vertices
                .iter()
                .filter(|x| x.0 == v)
                .map(|x| x.1)
                .collect(),
            Item::Centre(_) => return Err(PmiCause::CentreNotAlone),
        };
        let mut out = Vec::with_capacity(ids.len());
        for id in ids {
            let sheet = b.sheets_from.is_some_and(|f| id >= f);
            let rep = if sheet {
                self.at.sheet_rep
            } else {
                self.at.solid_rep
            };
            out.push((rep.ok_or_else(not)?, id));
        }
        if out.is_empty() {
            return Err(not());
        }
        Ok(out)
    }

    /// The usages naming `items` as the aspect's: per representation, one
    /// `GEOMETRIC_ITEM_SPECIFIC_USAGE` of one item or an `ITEM_IDENTIFIED_REPRESENTATION_USAGE`
    /// of the set.
    fn usages(&mut self, rec: Record, aspect: u64, items: &[On]) -> R<()> {
        if items.is_empty() {
            return Err(E::Pmi((rec, PmiCause::NoItems)));
        }
        let mut by_rep: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for on in items {
            for (rep, id) in self.entities(*on).map_err(|c| E::Pmi((rec, c)))? {
                let v = by_rep.entry(rep).or_default();
                if !v.contains(&id) {
                    v.push(id);
                }
            }
        }
        for (rep, ids) in by_rep {
            match ids.as_slice() {
                [one] => self.add(
                    "GEOMETRIC_ITEM_SPECIFIC_USAGE",
                    vec![s(""), Param::Unset, r(aspect), r(rep), r(*one)],
                )?,
                _ => self.add(
                    "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
                    // A defined type in a select is typed (ISO 10303-21 §12.1.8).
                    vec![
                        s(""),
                        Param::Unset,
                        r(aspect),
                        r(rep),
                        Param::typed("SET_REPRESENTATION_ITEM", refs(&ids)),
                    ],
                )?,
            };
        }
        Ok(())
    }

    fn relate(&mut self, relating: u64, related: u64) -> R<u64> {
        self.add(
            "SHAPE_ASPECT_RELATIONSHIP",
            vec![s(""), Param::Unset, r(relating), r(related)],
        )
    }

    /// The `DATUM` of `letters` established by `feature`.
    fn datum_of(&mut self, rec: Record, letters: &str, feature: u64) -> R<u64> {
        if letters.is_empty() || self.datums.contains_key(letters) {
            return Err(E::Pmi((
                rec,
                PmiCause::Letters {
                    letters: letters.to_owned(),
                },
            )));
        }
        let mut p = self.four("", false);
        p.push(s(letters));
        let datum = self.add("DATUM", p)?;
        self.relate(feature, datum)?;
        self.datums.insert(letters.to_owned(), datum);
        Ok(datum)
    }

    fn datum(&mut self, k: usize, d: &Datum<On>) -> R<()> {
        let rec = Record::Datum(k);
        if d.letters.is_empty() || self.datums.contains_key(&d.letters) {
            return Err(E::Pmi((
                rec,
                PmiCause::Letters {
                    letters: d.letters.clone(),
                },
            )));
        }
        let p = self.four("", true);
        let feature = self.add("DATUM_FEATURE", p)?;
        self.usages(rec, feature, &d.items)?;
        let datum = self.datum_of(rec, &d.letters, feature)?;
        self.element(rec, datum, &d.items, None)
    }

    /// A shape aspect of `items`, or the centre of symmetry of a lone centre.
    fn aspect(&mut self, rec: Record, items: &[On]) -> R<u64> {
        if let [
            On {
                body,
                item: Item::Centre(f),
            },
        ] = items
        {
            return self.centre(rec, *body, *f);
        }
        let p = self.four("", true);
        let aspect = self.add("SHAPE_ASPECT", p)?;
        self.usages(rec, aspect, items)?;
        Ok(aspect)
    }

    /// A cylinder face's centre of symmetry: derived from a shape aspect of the face, and
    /// identified with the cylinder's axis, an `AXIS1_PLACEMENT` in a
    /// `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` related to the face's representation (RP 4.1
    /// §5.1.4; the pin's `write_pmi`).
    fn centre(&mut self, rec: Record, body: usize, face: FaceId) -> R<u64> {
        let on = On {
            body,
            item: Item::Face(face),
        };
        let b = self
            .at
            .bodies
            .get(body)
            .ok_or(E::Pmi((rec, PmiCause::NotWritten { item: on })))?;
        let Some(Surface::Cylinder(c)) = b.brep.face(face).map(scx_brep::Face::surface) else {
            return Err(E::Pmi((rec, PmiCause::NotACylinder { item: on })));
        };
        let axis = *c.frame();
        let shape = self
            .entities(on)
            .ok()
            .and_then(|e| e.first().map(|x| x.0))
            .ok_or(E::Pmi((rec, PmiCause::NotWritten { item: on })))?;
        let source = self.aspect(rec, &[on])?;
        let p = self.four("", false);
        let centre = self.add("CENTRE_OF_SYMMETRY", p)?;
        self.add(
            "SHAPE_ASPECT_DERIVING_RELATIONSHIP",
            vec![s(""), Param::Unset, r(centre), r(source)],
        )?;
        let point = p42::point(self.w, geometry::pt(axis.origin()))?;
        let along = p42::direction(self.w, geometry::arr(*axis.z()))?;
        let line = self.add("AXIS1_PLACEMENT", vec![s("axis"), r(point), r(along)])?;
        let supplemental = self.add(
            "CONSTRUCTIVE_GEOMETRY_REPRESENTATION",
            vec![s("supplemental geometry"), refs(&[line]), r(self.at.ctx)],
        )?;
        self.add(
            "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP",
            vec![s("supplemental geometry"), s(""), r(shape), r(supplemental)],
        )?;
        self.add(
            "GEOMETRIC_ITEM_SPECIFIC_USAGE",
            vec![s(""), Param::Unset, r(centre), r(supplemental), r(line)],
        )?;
        Ok(centre)
    }

    /// A length, or with `angle` a plane angle, as a representation item named `name`.
    fn measure_item(&mut self, v: f64, angle: bool, name: &str) -> R<u64> {
        let (kind, unit, with) = if angle {
            (
                "PLANE_ANGLE_MEASURE",
                self.at.rad,
                "PLANE_ANGLE_MEASURE_WITH_UNIT",
            )
        } else {
            ("LENGTH_MEASURE", self.at.mm, "LENGTH_MEASURE_WITH_UNIT")
        };
        Ok(self.w.add_distinct(Instance::complex(vec![
            P21Record::new(with, vec![]),
            P21Record::new("MEASURE_REPRESENTATION_ITEM", vec![]),
            P21Record::new(
                "MEASURE_WITH_UNIT",
                vec![Param::typed(kind, real(v)), r(unit)],
            ),
            P21Record::new("REPRESENTATION_ITEM", vec![s(name)]),
        ]))?)
    }

    fn dimension(&mut self, k: usize, d: &Dimension<On>) -> R<()> {
        let rec = Record::Dimension(k);
        let no = |c: PmiCause| E::Pmi((rec, c));
        let angle = matches!(d.measured, Measured::Angle { .. });
        if angle {
            if !(d.value.is_finite() && d.value > 0.0 && d.value < core::f64::consts::TAU) {
                return Err(no(PmiCause::NotAnAngle { value: d.value }));
            }
        } else if !(d.value.is_finite() && d.value > 0.0) {
            return Err(no(PmiCause::NotALength { value: d.value }));
        }
        match (&d.limits, d.qualifier) {
            (Some(_), Some(Qualifier::Theoretical)) => {
                return Err(no(PmiCause::TheoreticalToleranced));
            }
            (Some(Limits::Deviations { upper, lower }), _)
                if !(upper.is_finite() && lower.is_finite() && upper > lower) =>
            {
                return Err(no(PmiCause::Deviations {
                    upper: *upper,
                    lower: *lower,
                }));
            }
            (Some(Limits::Fit { .. }), _) if angle => return Err(no(PmiCause::FitOnAngle)),
            (Some(Limits::Fit { deviation, grade }), _) if !fit_class(deviation, grade) => {
                return Err(no(PmiCause::NotAFit {
                    class: format!("{deviation}{grade}"),
                }));
            }
            _ => {}
        }
        if d.datum.is_some() && !matches!(d.measured, Measured::Size { .. }) {
            return Err(no(PmiCause::DatumNotOnASize));
        }
        let dimension = match &d.measured {
            Measured::Size { size, items } => match &d.datum {
                None => {
                    let aspect = self.aspect(rec, items)?;
                    self.add("DIMENSIONAL_SIZE", vec![r(aspect), s(size.name())])?
                }
                // One entity is both the datum feature and the size; its `applies_to` is
                // itself (WR1), so its id is the next one.
                Some(letters) => {
                    let me = self.w.len() as u64 + 1;
                    let mut p = self.four("", true);
                    p.extend([r(me), s(size.name())]);
                    let feature = self.add("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE", p)?;
                    debug_assert_eq!(feature, me);
                    self.usages(rec, feature, items)?;
                    let datum = self.datum_of(rec, letters, feature)?;
                    self.element(rec, datum, items, None)?;
                    feature
                }
            },
            Measured::Pattern { size, features } => {
                if features.len() < 2 {
                    return Err(no(PmiCause::PatternTooSmall));
                }
                let p = vec![
                    s(""),
                    s("pattern of features"),
                    r(self.at.pds),
                    logical(true),
                ];
                let group = self.add("COMPOSITE_GROUP_SHAPE_ASPECT", p)?;
                for items in features {
                    let member = self.aspect(rec, items)?;
                    self.relate(group, member)?;
                }
                self.add("DIMENSIONAL_SIZE", vec![r(group), s(size.name())])?
            }
            Measured::Distance { location, from, to } => {
                let (from, to) = (self.aspect(rec, from)?, self.aspect(rec, to)?);
                self.add(
                    "DIMENSIONAL_LOCATION",
                    vec![s(location.name()), s(""), r(from), r(to)],
                )?
            }
            Measured::Angle { from, to } => {
                let pick = match d.value.total_cmp(&core::f64::consts::PI) {
                    core::cmp::Ordering::Less => "SMALL",
                    core::cmp::Ordering::Equal => "EQUAL",
                    core::cmp::Ordering::Greater => "LARGE",
                };
                let (from, to) = (self.aspect(rec, from)?, self.aspect(rec, to)?);
                self.add(
                    "ANGULAR_LOCATION",
                    vec![
                        s("angular location"),
                        s(""),
                        r(from),
                        r(to),
                        Param::Enum(pick.to_owned()),
                    ],
                )?
            }
        };
        let affected: Vec<On> = match &d.measured {
            Measured::Size { items, .. } => items.clone(),
            Measured::Pattern { features, .. } => features.concat(),
            Measured::Distance { from, to, .. } | Measured::Angle { from, to } => {
                from.iter().chain(to).copied().collect()
            }
        };
        self.element(rec, dimension, &affected, None)?;
        let mut items = vec![self.measure_item(d.value, angle, "nominal value")?];
        if let Some(q) = d.qualifier {
            items.push(self.add(
                "DESCRIPTIVE_REPRESENTATION_ITEM",
                vec![s("dimensional note"), s(q.word())],
            )?);
        }
        let ctx = self.at.ctx;
        let shape = self.add(
            "SHAPE_DIMENSION_REPRESENTATION",
            vec![s(""), refs(&items), r(ctx)],
        )?;
        self.add(
            "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION",
            vec![r(dimension), r(shape)],
        )?;
        match &d.limits {
            None => {}
            Some(Limits::Deviations { upper, lower }) => {
                let lower = self.measure_item(*lower, angle, "lower limit")?;
                let upper = self.measure_item(*upper, angle, "upper limit")?;
                let range = self.add("TOLERANCE_VALUE", vec![r(lower), r(upper)])?;
                self.add("PLUS_MINUS_TOLERANCE", vec![r(range), r(dimension)])?;
            }
            Some(Limits::Fit { deviation, grade }) => {
                let zone = if deviation.chars().all(|c| c.is_ascii_uppercase()) {
                    "hole"
                } else {
                    "shaft"
                };
                let class = self.add(
                    "LIMITS_AND_FITS",
                    vec![s(deviation), s(zone), s(grade), s("")],
                )?;
                self.add("PLUS_MINUS_TOLERANCE", vec![r(class), r(dimension)])?;
            }
        }
        Ok(())
    }

    /// The part's geometric dimensioning and tolerancing context, an additional context of its
    /// product definition, and the dimensioning `standard` applied to it as a document
    /// equivalent to the standard's product or edition (RP 4.1 §4, Figure 1).
    fn context(&mut self, standard: Option<Standard>) -> R<()> {
        // The part's own context, so that each part's document applies to its part only; the
        // rest is shared with an equal one written before.
        let app = self.shared(
            "APPLICATION_CONTEXT",
            vec![s("geometrical dimensioning and tolerancing representation")],
        )?;
        let gdt = self.add(
            "PRODUCT_DEFINITION_CONTEXT",
            vec![s(""), r(app), s("design")],
        )?;
        let role = self.shared(
            "PRODUCT_DEFINITION_CONTEXT_ROLE",
            vec![s("additional context"), Param::Unset],
        )?;
        self.add(
            "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION",
            vec![r(self.at.pd), r(gdt), r(role)],
        )?;
        let Some(standard) = standard else {
            return Ok(());
        };
        let product = self.shared(
            "PRODUCT",
            vec![
                s(standard.product()),
                s(""),
                Param::Unset,
                refs(&[self.at.pctx]),
            ],
        )?;
        self.shared(
            "PRODUCT_RELATED_PRODUCT_CATEGORY",
            vec![s("document"), Param::Unset, refs(&[product])],
        )?;
        // ISO's document is its product; ASME's an edition, a formation of it. The document's
        // type follows (document_product_equivalence WR2, WR3).
        let (related, kind) = match standard.edition() {
            Some(edition) => (
                self.shared(
                    "PRODUCT_DEFINITION_FORMATION",
                    vec![s(edition), Param::Unset, r(product)],
                )?,
                "configuration controlled document version",
            ),
            None => (product, "configuration controlled document"),
        };
        let kind = self.shared("DOCUMENT_TYPE", vec![s(kind)])?;
        // Named by its edition or product, so that two standards are two documents.
        let id = standard.edition().unwrap_or_else(|| standard.product());
        let document = self.shared("DOCUMENT", vec![s(id), s(""), Param::Unset, r(kind)])?;
        self.shared(
            "DOCUMENT_PRODUCT_EQUIVALENCE",
            vec![s("equivalence"), Param::Unset, r(document), r(related)],
        )?;
        let applied = self.add(
            "APPLIED_DOCUMENT_REFERENCE",
            vec![r(document), s(""), refs(&[gdt])],
        )?;
        let mandatory = self.shared("OBJECT_ROLE", vec![s("mandatory"), Param::Unset])?;
        self.add("ROLE_ASSOCIATION", vec![r(mandatory), r(applied)])?;
        Ok(())
    }

    /// The part's semantic PMI validation properties (RP 4.1 §10.1.1): the number of its
    /// records and of each PMI type of Table 22, every one given (0 for none), combined in one
    /// property (§10.3). An integer representation item's value is written as a real (§10.1).
    fn counts(&mut self, pmi: &Pmi<On>) -> R<()> {
        let counts = pmi.counts();
        let mut items = Vec::with_capacity(counts.len());
        for (count, n) in counts {
            let value = Param::Real(f64::from(u32::try_from(n).unwrap_or(u32::MAX)));
            items.push(self.add("INTEGER_REPRESENTATION_ITEM", vec![s(count.name()), value])?);
        }
        let property = self.add(
            "PROPERTY_DEFINITION",
            vec![s("pmi validation property"), s(""), r(self.at.pds)],
        )?;
        let rep = self.add("REPRESENTATION", vec![s(""), refs(&items), r(self.at.ctx)])?;
        self.add(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![r(property), r(rep)],
        )?;
        Ok(())
    }

    /// Adds an instance, or gives an earlier one with the same text.
    fn shared(&mut self, name: &str, params: Vec<Param>) -> R<u64> {
        Ok(self.w.add(Instance::simple(name, params))?)
    }

    /// The `DATUM` of `d` and its modifiers, as a datum reference's base and modifiers.
    fn datum_base(&self, rec: Record, d: &DatumRef) -> R<(Param, Param)> {
        let datum = *self.datums.get(&d.letters).ok_or_else(|| {
            E::Pmi((
                rec,
                PmiCause::UnknownDatum {
                    letters: d.letters.clone(),
                },
            ))
        })?;
        let modifiers = d.material.map_or(Param::Unset, |m| {
            Param::List(vec![Param::typed(
                "SIMPLE_DATUM_REFERENCE_MODIFIER",
                Param::Enum(m.word().to_owned()),
            )])
        });
        Ok((r(datum), modifiers))
    }

    /// The datum system of `refs`, shared with an equal one written before: named by its
    /// references, as a system's name and shape are unique (UR1).
    fn system(&mut self, rec: Record, refs_: &[Compartment]) -> R<u64> {
        let no = |c: PmiCause| E::Pmi((rec, c));
        for c in refs_ {
            let repeats =
                c.0.iter()
                    .enumerate()
                    .any(|(k, d)| c.0.iter().skip(k + 1).any(|e| e.letters == d.letters));
            if c.0.is_empty() || repeats {
                return Err(no(PmiCause::Compartment));
            }
        }
        let name = refs_
            .iter()
            .map(|c| {
                c.0.iter()
                    .map(|d| match d.material {
                        None => d.letters.clone(),
                        Some(Material::Maximum) => format!("{}(M)", d.letters),
                        Some(Material::Least) => format!("{}(L)", d.letters),
                    })
                    .collect::<Vec<_>>()
                    .join("-")
            })
            .collect::<Vec<_>>()
            .join("|");
        if let Some(&id) = self.systems.get(&name) {
            return Ok(id);
        }
        let mut compartments = Vec::with_capacity(refs_.len());
        for c in refs_ {
            // One datum is the compartment's base; a common datum is a `COMMON_DATUM_LIST`
            // of one datum reference element per datum (RP 4.1 §6.9.8).
            let (base, modifiers) = match c.0.as_slice() {
                [d] => self.datum_base(rec, d)?,
                several => {
                    let mut elements = Vec::with_capacity(several.len());
                    for d in several {
                        let (datum, modifiers) = self.datum_base(rec, d)?;
                        let mut p = self.four("", false);
                        p.extend([datum, modifiers]);
                        elements.push(self.add("DATUM_REFERENCE_ELEMENT", p)?);
                    }
                    (
                        Param::typed("COMMON_DATUM_LIST", refs(&elements)),
                        Param::Unset,
                    )
                }
            };
            let mut p = self.four("", false);
            p.extend([base, modifiers]);
            compartments.push(self.add("DATUM_REFERENCE_COMPARTMENT", p)?);
        }
        let mut p = self.four(&name, false);
        p.push(refs(&compartments));
        let id = self.add("DATUM_SYSTEM", p)?;
        self.systems.insert(name, id);
        Ok(id)
    }

    /// A placed datum target (RP 4.1 §6.6): a `PLACED_DATUM_TARGET_FEATURE` related to its
    /// datum, with its placement and sizes as a `SHAPE_REPRESENTATION_WITH_PARAMETERS` of its
    /// property definition, and related to the feature it lies on.
    fn target(&mut self, k: usize, t: &Target<On>) -> R<()> {
        let rec = Record::Target(k);
        let no = |c: PmiCause| E::Pmi((rec, c));
        let TargetKind::Placed {
            shape,
            at,
            on,
            movable,
        } = &t.kind
        else {
            return Err(no(PmiCause::TargetGeometry));
        };
        let datum = *self.datums.get(&t.datum).ok_or_else(|| {
            no(PmiCause::UnknownDatum {
                letters: t.datum.clone(),
            })
        })?;
        if t.id.is_empty() || !self.targets.insert((t.datum.clone(), t.id.clone())) {
            return Err(no(PmiCause::TargetId {
                datum: t.datum.clone(),
                id: t.id.clone(),
            }));
        }
        let sizes = match *shape {
            TargetShape::Point => vec![],
            TargetShape::Line { length } => vec![("target length", length)],
            TargetShape::Circle { diameter } | TargetShape::CircularCurve { diameter } => {
                vec![("target diameter", diameter)]
            }
            TargetShape::Rectangle { length, width } => {
                vec![("target length", length), ("target width", width)]
            }
        };
        for &(_, v) in &sizes {
            if !(v.is_finite() && v > 0.0) {
                return Err(no(PmiCause::NotALength { value: v }));
            }
        }
        if let Some(d) = movable
            && !(d.iter().all(|v| v.is_finite()) && d.iter().any(|v| *v != 0.0))
        {
            return Err(no(PmiCause::TargetMovable));
        }
        let aspect = self.add(
            "PLACED_DATUM_TARGET_FEATURE",
            vec![
                s(""),
                s(shape.word()),
                r(self.at.pds),
                logical(true),
                s(&t.id),
            ],
        )?;
        self.add(
            "SHAPE_ASPECT_RELATIONSHIP",
            vec![s(""), s("datum target"), r(aspect), r(datum)],
        )?;
        // Where it is and how big: the placement named `orientation` and the sizes, in a
        // representation of the target's property definition (Table 10).
        let property = self.add("PROPERTY_DEFINITION", vec![s(""), Param::Unset, r(aspect)])?;
        let mut items = vec![super::axis_item(self.w, "orientation", at)?];
        for (name, v) in sizes {
            items.push(self.measure_item(v, false, name)?);
        }
        if let Some(d) = movable {
            let ratios = d.iter().map(|&v| real(v)).collect();
            items.push(self.add(
                "DIRECTION",
                vec![s("movable direction"), Param::List(ratios)],
            )?);
        }
        let rep = self.add(
            "SHAPE_REPRESENTATION_WITH_PARAMETERS",
            vec![s(""), refs(&items), r(self.at.ctx)],
        )?;
        self.add("SHAPE_DEFINITION_REPRESENTATION", vec![r(property), r(rep)])?;
        if !on.is_empty() {
            let feature = self.aspect(rec, on)?;
            self.add(
                "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP",
                vec![s(""), Param::Unset, r(feature), r(aspect)],
            )?;
        }
        // What it affects is what it is (§10.1.2): its area or length.
        if self.measure.is_some() {
            self.state(aspect, shape.area(), shape.length(), None)?;
        }
        Ok(())
    }

    /// A geometric tolerance and the frames below it (RP 4.1 §6.9.9): each frame is a
    /// tolerance of its own, related to the frame above by a `composite` relationship.
    fn tolerance(&mut self, k: usize, t: &Tolerance<On>) -> R<()> {
        let rec = Record::Tolerance(k);
        let upper = self.frame(rec, t)?;
        // Each frame is written before its frames below, so a relationship names both.
        let mut stack = vec![(upper, t)];
        while let Some((above, t)) = stack.pop() {
            for lower in &t.lower {
                let id = self.frame(rec, lower)?;
                self.add(
                    "GEOMETRIC_TOLERANCE_RELATIONSHIP",
                    vec![s("composite"), s(""), r(above), r(id)],
                )?;
                stack.push((id, lower));
            }
        }
        Ok(())
    }

    /// One frame: a geometric tolerance with its zone and validation property.
    fn frame(&mut self, rec: Record, t: &Tolerance<On>) -> R<u64> {
        let no = |c: PmiCause| E::Pmi((rec, c));
        if t.datums.len() > 3 {
            return Err(no(PmiCause::TooManyDatums));
        }
        if t.kind.needs_datums() && t.datums.is_empty() {
            return Err(no(PmiCause::NeedsDatum));
        }
        if t.kind.takes_no_datums() && !t.datums.is_empty() {
            return Err(no(PmiCause::TakesNoDatum));
        }
        if !(t.value_mm.is_finite() && t.value_mm >= 0.0) {
            return Err(no(PmiCause::NotALength { value: t.value_mm }));
        }
        let aspect = self.aspect(rec, &t.items)?;
        let mm = self.at.mm;
        let magnitude = self.add(
            "LENGTH_MEASURE_WITH_UNIT",
            vec![Param::typed("LENGTH_MEASURE", real(t.value_mm)), r(mm)],
        )?;
        let system = if t.datums.is_empty() {
            None
        } else {
            Some(self.system(rec, &t.datums)?)
        };
        let base = vec![s(&t.name), s(""), r(magnitude), r(aspect)];
        // A simple instance when its records are one supertype chain; otherwise complex.
        let tolerance = if t.material.is_none() && (system.is_none() || t.kind.needs_datums()) {
            let mut p = base;
            p.extend(system.map(|sys| refs(&[sys])));
            self.add(t.kind.entity(), p)?
        } else {
            let mut records = vec![
                P21Record::new("GEOMETRIC_TOLERANCE", base),
                P21Record::new(t.kind.entity(), Vec::new()),
            ];
            if let Some(sys) = system {
                records.push(P21Record::new(
                    "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE",
                    vec![refs(&[sys])],
                ));
            }
            if let Some(m) = t.material {
                records.push(P21Record::new(
                    "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
                    vec![Param::List(vec![Param::Enum(m.word().to_owned())])],
                ));
            }
            self.w.add_distinct(Instance::complex(records))?
        };
        let form = match t.zone {
            Zone::Width => None,
            Zone::Diameter => Some("cylindrical or circular"),
            Zone::SphericalDiameter => Some("spherical"),
        };
        if let Some(form) = form {
            let form = self.add("TOLERANCE_ZONE_FORM", vec![s(form)])?;
            let mut p = self.four("", false);
            p.extend([refs(&[tolerance]), r(form)]);
            self.add("TOLERANCE_ZONE", p)?;
        }
        let references = t
            .datums
            .iter()
            .map(|c| {
                let letters: Vec<&str> = c.0.iter().map(|d| d.letters.as_str()).collect();
                letters.join("-")
            })
            .collect::<Vec<_>>();
        let references = if references.is_empty() {
            "none".to_owned()
        } else {
            references.join(",")
        };
        self.element(rec, tolerance, &t.items, Some(&references))?;
        Ok(tolerance)
    }

    /// The element's validation property (RP 4.1 §10.1.2), when validation properties are on: a
    /// `pmi validation property` on `entity` stating the area of the faces and the length of the
    /// edges its `items` name (each once) and, for a tolerance, the letters of its datum
    /// references. A figure whose integral is not within the accuracy asked is left out and listed.
    fn element(
        &mut self,
        rec: Record,
        entity: u64,
        items: &[On],
        references: Option<&str>,
    ) -> R<()> {
        let Some(m) = self.measure.as_mut() else {
            return Ok(());
        };
        let (mut area, mut length) = (Some((0.0, 0.0)), Some((0.0, 0.0)));
        let (mut faces, mut edges) = (BTreeSet::new(), BTreeSet::new());
        let mut failed = None;
        for on in items {
            let Some(b) = self.at.bodies.get(on.body) else {
                continue;
            };
            match on.item {
                Item::Face(f) | Item::Centre(f) => {
                    if faces.insert((on.body, f)) {
                        let got = b
                            .brep
                            .face(f)
                            .map(|face| face_area(face, m.accuracy, m.scratch, m.budget, m.stop));
                        if let Some(sum) = area.as_mut() {
                            match got {
                                // an estimate no bound stands behind, as the part's own
                                Some(Ok(e)) if e.area_owed.is_some() || !e.gaps_proved => {
                                    self.done.owed = self.done.owed.or(e.owed);
                                    failed = failed.or(Some(None));
                                    area = None;
                                }
                                Some(Ok(e)) => {
                                    sum.0 += e.value;
                                    sum.1 += e.error;
                                    self.done.owed = self.done.owed.or(e.owed);
                                }
                                Some(Err(e)) => {
                                    failed = failed.or(Some(Some(e)));
                                    area = None;
                                }
                                None => area = None,
                            }
                        }
                    }
                }
                Item::Edge(e) => {
                    if edges.insert((on.body, e)) {
                        let got = b
                            .brep
                            .edge(e)
                            .map(|edge| edge_length(edge, m.accuracy, m.budget, m.stop));
                        if let Some(sum) = length.as_mut() {
                            match got {
                                Some(Ok(x)) => {
                                    sum.0 += x.value;
                                    sum.1 += x.error;
                                    self.done.owed = self.done.owed.or(x.owed);
                                }
                                Some(Err(x)) => {
                                    failed = failed.or(Some(Some(x)));
                                    length = None;
                                }
                                None => length = None,
                            }
                        }
                    }
                }
                Item::Vertex(_) => {}
            }
        }
        let accuracy = m.accuracy.get();
        // What the integrator is held to is "within the accuracy asked", as the part's own.
        let mut stated = |sum: Option<(f64, f64)>| match sum {
            Some((v, e)) if e <= accuracy * v.abs() => Some(v),
            Some(_) => {
                failed = failed.or(Some(None));
                None
            }
            None => None,
        };
        let area = if faces.is_empty() { None } else { stated(area) };
        let length = if edges.is_empty() {
            None
        } else {
            stated(length)
        };
        if let Some(error) = failed {
            self.done.unstated.push(Unstated { record: rec, error });
        }
        self.state(entity, area, length, references)
    }

    /// The `pmi validation property` of `entity` stating the figures it is given: the affected
    /// area, the affected curve length and a tolerance's datum references; none if it has none.
    fn state(
        &mut self,
        entity: u64,
        area: Option<f64>,
        length: Option<f64>,
        references: Option<&str>,
    ) -> R<()> {
        let mut figures = Vec::new();
        if let Some(v) = area {
            let unit = super::validation::derived(self.w, "AREA_UNIT", 2.0)?;
            figures.push(self.add(
                "MEASURE_REPRESENTATION_ITEM",
                vec![
                    s("affected area"),
                    Param::typed("AREA_MEASURE", real(v)),
                    r(unit),
                ],
            )?);
        }
        if let Some(v) = length {
            let mm = self.at.mm;
            figures.push(self.add(
                "MEASURE_REPRESENTATION_ITEM",
                vec![
                    s("affected curve length"),
                    Param::typed("LENGTH_MEASURE", real(v)),
                    r(mm),
                ],
            )?);
        }
        if let Some(text) = references {
            figures.push(self.add(
                "DESCRIPTIVE_REPRESENTATION_ITEM",
                vec![s("datum references"), s(text)],
            )?);
        }
        if figures.is_empty() {
            return Ok(());
        }
        let property = self.add(
            "PROPERTY_DEFINITION",
            vec![s("pmi validation property"), s(""), r(entity)],
        )?;
        let rep = self.add(
            "REPRESENTATION",
            vec![s(""), refs(&figures), r(self.at.ctx)],
        )?;
        self.add(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![r(property), r(rep)],
        )?;
        Ok(())
    }
}

/// Whether `deviation` and `grade` are an ISO 286-1 class: one or two letters of one case,
/// grade `01`, `0` or `1` to `18`.
fn fit_class(deviation: &str, grade: &str) -> bool {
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
