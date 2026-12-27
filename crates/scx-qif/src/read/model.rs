// Written for solidcorex. Apache-2.0.
//! A part's bodies and requirements, read.
//!
//! Each `Body` is restated as a STEP exchange of its own and built by [`scx_step::import`], so
//! the formats share one way from a file's topology to a checked body, as for `scx-iges`. A body
//! that cannot be read or built is named in [`Model::skipped`] and the others are read.
//!
//! - **What a body is.** Closed shells of a `Body` are a solid, the one of form `OUTER` (or the
//!   only one, unless that is an `INNER` one) outside and the others its voids, unless the body
//!   is a `SHEET` or `TRIMMED_SURFACE`. Where several shells do not say which one is outside, the
//!   body is not read. Open shells, and faces of a
//!   body without shells, are sheets; an open shell of a body that calls itself `SOLID` is a
//!   contradiction. What a body lists beside its shells (wires, points) is named.
//! - **Pieces.** The build makes a body of each part that hangs together. A `Body` whose shells
//!   do not is several [`ModelBody`]s of its number and name.
//! - **Several parts.** Only the one `RootPart` names is read, with the bodies it lists; where it
//!   names none, none is. Where the document has one part alone, all bodies are its own.
//!   Requirements that no part lists are the chosen one's if they are of its bodies, and are
//!   named as listed by none ([`Unread::Unowned`]).
//! - **Accuracy.** A body is built with the greatest `tolerance` of its edges and vertices, but
//!   no less than 1e-5 mm, which is what a document that states none gets, and no more than
//!   0.05 mm, so that the build does not join what does not belong together. A document that
//!   states more has that named ([`Unread::Accuracy`]), and its body is read. The tolerances of
//!   its requirements have no part in this.
//! - **Sides.** QIF's loops run counter-clockwise about the surface's own normal, STEP's about
//!   the face's: a turned face has its bounds turned.
//! - **Curves in a surface's parameters** (`Curve12`) are passed over; the build makes its own.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, TAU};

use scx_brep::op::Cx;
use scx_brep::{Entity, FaceId, ShellId};
use scx_p21::exchange::{Exchange, FileDescription, FileName, Header, Instance, Param, Record};
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};
use scx_step::{Built, ClosedModels, ImportWarning, StepError};

use super::ReadOptions;
use super::agree::{Fit, Off, judge, known};
use super::document::{
    Document, NotRead, R, Unread, flag, identifier, may, moved, need, reference,
};
use super::error::{Malformed, ReadError};
use super::geometry;
use super::requirements;
use super::tree::{At, Tree, Wrong};
use super::units::Units;
use crate::uuid::Uuid;
use crate::write::{EntityId, Identified, PERSISTENT_ID, Requirements};

/// The accuracy the bodies are stated with (mm) where the document gives no larger tolerance.
pub(super) const ACCURACY: f64 = 1e-5;
/// The largest a document's tolerances make it.
pub(super) const MAX_ACCURACY: f64 = 0.05;

/// A part read from a document.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Model {
    /// The document's identifier (`QPId`).
    pub document: Uuid,
    /// The part's name (`Header`), or else its `label`.
    pub name: String,
    /// Its persistent identifier.
    pub uuid: Option<Uuid>,
    /// Its number (`ModelNumber`).
    pub number: String,
    /// Its version.
    pub version: String,
    /// Its bodies, in the document's order. A `Body` in several pieces is one for each.
    pub bodies: Vec<ModelBody>,
    /// What is required of it, on the items of [`bodies`](Self::bodies), with the designators and
    /// identifiers of the records.
    pub requirements: Requirements,
    /// Each record of [`requirements`](Self::requirements) and its number in the document.
    pub numbers: Vec<(scx_step::pmi::Record, u32)>,
    /// What the STEP reader says of the bodies beside each one's own notes, with the numbers of
    /// their `Body` elements.
    pub warnings: Vec<(u32, ImportWarning)>,
    /// What is not read, and why.
    pub skipped: Vec<NotRead>,
    /// The parts of the document that a model reader passes over, by their elements' names, such
    /// as `ViewSet`, `Results`, a body's `Validation` or `Attributes` other than identifiers.
    ///
    /// Not among them is what every document has beside its model: the document's `Version` and
    /// `Header`, the edges' curves in a surface's parameters (`Curve12Set`), the definitions of
    /// features, whose nominals are read, and the outline of a plane feature.
    pub passed_over: Vec<String>,
}

/// A body read from a document.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct ModelBody {
    /// The number of its `Body`, which the other pieces of that have too.
    pub id: u32,
    /// Its name (`label`).
    pub name: String,
    /// What the STEP reader built: the body, its accuracies and its findings.
    pub built: Built,
    /// The document's number of each of its entities. A number may stand for several entities,
    /// where the build cut one or closed gaps.
    pub entities: Vec<EntityId>,
    /// The persistent identifiers of its entities.
    pub identifiers: Vec<Identified>,
}

/// The part in a QIF document: its bodies, their identifiers and its requirements.
///
/// Of the schemas these are not read. Where a document has one, [`Model::skipped`] names it:
///
/// - curves: `Aggregate13`, `Polyline13`, `Spline13`, an `ArcConic13` that is no ellipse;
/// - surfaces: `Extrude23`, `Revolution23`, `Ruled23`, `Offset23`, `Spline23`;
/// - control points in binary, and what a `Transform` places;
/// - `FaceMesh`, `LoopMesh` and bodies without faces;
/// - characteristics but the fifteen geometric tolerances, `Diameter`, `Radius`, their spherical
///   ones, `Thickness`, `DistanceBetween` and `AngleBetween`, and tolerances of one side alone.
///
/// The document is read by its primary values and by what its lists hold. Where it says a thing
/// twice, the two are not all compared, and what is not compared is not named either:
///
/// - the dual values (`TargetDualValue`, `MaxDualValue`, `ToleranceDualValue`), which state a
///   value again in another unit;
/// - the count `n` of a list; an entity that a list has twice is there once;
/// - the `domain` of an edge's curve, the ends of its segment and the sweep of a surface with
///   loops: vertices and loops bound them. The build checks that they lie on their curves;
/// - the place of a datum target against its feature: that a point, line or area is on the
///   feature's faces, or within their outline. Of a plane feature the normal is compared, and
///   the faces a target lists have to be among the feature's.
///
/// A target on edges is read as those edges. A line or circle stated beside them has to be all of
/// them, to the accuracies on record of those edges and their vertices; one that is another, or
/// cannot be compared, as a circle with a spline, is named and the target is not read. Where only
/// the digits written or the rounding of doubles leave open whether it is, by no more than
/// 0.05 mm, the target is read and that is named; so it is for the sweep of a ball without loops.
/// The digits explain each number by itself, by the finest digit written among those stated
/// together: 0.01 is not 0 written to two decimals.
///
/// A target with a place of its own is read as a frame and sizes, whose ends, corners or centre
/// are where the document has them to 1e-5 mm; one that no frame of doubles holds is named and not
/// read. Two limits of a size are read where the greater is the greater as they are written, or in
/// two units where the conversion settles it.
///
/// Other sets of the document, such as `AssemblySet`, `ComponentSet`, `PointCloudSet` or
/// `ViewSet`, are in [`Model::passed_over`].
///
/// The bodies are built with `opts.build`, the STEP reader's options, but for two of them: the
/// units are `opts.assume_units`, and whether a closed surface is a solid the document says
/// itself.
///
/// # Errors
///
/// [`ReadError`] for bytes that are no QIF 3 document, one beyond a limit, or one whose numbers,
/// own identifier or units are wrong, so that no reference in it could be trusted.
pub fn model(bytes: &[u8], opts: &ReadOptions, cx: &mut Cx<'_>) -> Result<Model, ReadError> {
    let text = super::xml::decode(bytes, opts.limits.bytes)?;
    let mut passed_over: Vec<String> = Vec::new();
    let mut named: BTreeSet<String> = BTreeSet::new();
    let tree = Tree::read(&text, &opts.limits, |parent, name| {
        let keep = match parent {
            "QIFDocument" => matches!(
                name,
                "QPId"
                    | "FileUnits"
                    | "StandardsDefinitions"
                    | "DatumDefinitions"
                    | "DatumTargetDefinitions"
                    | "DatumReferenceFrames"
                    | "Product"
                    | "Features"
                    | "FeatureZones"
                    | "Characteristics"
            ),
            "Product" => matches!(name, "GeometrySet" | "TopologySet" | "PartSet" | "RootPart"),
            "GeometrySet" => matches!(name, "PointSet" | "Curve13Set" | "SurfaceSet"),
            "TopologySet" => name != "PointCloudSet",
            "Features" => name == "FeatureNominals",
            "Characteristics" => matches!(
                name,
                "FormalStandardId" | "CharacteristicDefinitions" | "CharacteristicNominals"
            ),
            // The outline of a plane feature, which its entities say better.
            _ if matches!(name, "PolyLine" | "PointList") => return false,
            _ => name != "Validation",
        };
        // What is of no body and no requirement anyway need not be named.
        let expected = matches!(
            name,
            "Version" | "Header" | "Curve12Set" | "FeatureDefinitions"
        );
        if !keep && !expected && named.insert(name.to_owned()) {
            passed_over.push(name.to_owned());
        }
        keep
    })?;
    parts(&tree, passed_over, opts, cx).map_err(|w| tree.place(w))
}

/// The part in `tree`.
fn parts(
    tree: &Tree<'_>,
    mut passed_over: Vec<String>,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> Result<Model, Wrong> {
    let root = tree.root();
    let document = root
        .only("QPId")?
        .ok_or_else(|| root.wrong(Malformed::Missing("QPId")))?
        .uuid()?;
    let mut d = Document::new(
        tree.by_id()?,
        Units::read(root, opts.assume_units)?,
        opts.limits.work,
    );
    let marks =
        |a: At<'_, '_>| a.name() != "AttributeQPId" || a.given("name") != Some(PERSISTENT_ID);
    let others = |e: &At<'_, '_>| {
        let own = e.children().filter(|c| c.name() == "Attributes");
        own.flat_map(At::children).any(marks)
    };
    if !passed_over.iter().any(|n| n == "Attributes") && d.by_id.values().any(others) {
        passed_over.push("Attributes".to_owned());
    }
    let (part, among) = the_part(&mut d, root);
    let name = stated(&mut d, part, &["Header", "Name"]);
    let mut out = Model {
        document,
        name: if name.is_empty() {
            let label = part.and_then(|p| p.given("label"));
            label.unwrap_or_default().to_owned()
        } else {
            name
        },
        uuid: part.and_then(|p| {
            let read = may(p, "UUID").and_then(|u| u.map(identifier).transpose());
            d.uuid(p, "UUID", read)
        }),
        number: stated(&mut d, part, &["ModelNumber"]),
        version: stated(&mut d, part, &["Version"]),
        bodies: Vec::new(),
        requirements: Requirements::new(),
        numbers: Vec::new(),
        warnings: Vec::new(),
        skipped: Vec::new(),
        passed_over,
    };
    // One part has the document's bodies, whether it lists them or not. Of several each has
    // those it lists.
    let bodies = part.map(|p| listed(&mut d, p, among.is_none()));
    let listed: Option<BTreeSet<u32>> = among
        .is_some()
        .then(|| bodies.into_iter().flatten().collect());
    let mut used = BTreeSet::new();
    let mut at = Some(root);
    for name in ["Product", "TopologySet", "BodySet"] {
        at = match at {
            Some(e) => e.only(name)?,
            None => None,
        };
    }
    for b in at.into_iter().flat_map(At::children) {
        let index = out.bodies.len();
        let id = b.number();
        if let (Some(id), Some(p)) = (id, &among)
            && p.foreign.contains(&id)
        {
            continue;
        }
        let owned = listed
            .as_ref()
            .is_none_or(|l| id.is_some_and(|id| l.contains(&id)));
        let read = if owned {
            body(&mut d, b, index, &mut used, opts, cx, &mut out.warnings)
        } else {
            Err(Unread::Unowned)
        };
        match read {
            Ok(b) => out.bodies.extend(b),
            Err(why) => d.note(b, b.name(), why),
        }
    }
    requirements::read(&mut d, root, among.as_ref(), &mut out)?;
    Ok(out)
}

/// The text at `path` in `part`, empty where there is none. What cannot be told is named.
fn stated<'t, 'a>(
    d: &mut Document<'t, 'a>,
    part: Option<At<'t, 'a>>,
    path: &[&'static str],
) -> String {
    let Some(part) = part else {
        return String::new();
    };
    let mut at = part;
    for name in path {
        match may(at, name) {
            Ok(Some(e)) => at = e,
            Ok(None) => return String::new(),
            Err(why) => {
                d.note(part, name, why);
                return String::new();
            }
        }
    }
    at.text().to_owned()
}

/// The numbers `part` lists as its own ([`OWN`]). A list that cannot be read is named.
fn lists<'t, 'a>(d: &mut Document<'t, 'a>, part: At<'t, 'a>) -> Vec<u32> {
    let mut out = Vec::new();
    for (name, _) in OWN {
        match d.list(part, name) {
            Ok(ids) => out.extend(ids),
            Err(why) => d.note(part, name, why),
        }
    }
    out
}

/// The lists of what is a part's own, and how the names of the elements in each end.
const OWN: [(&str, &str); 4] = [
    ("BodyIds", "Body"),
    ("CharacteristicNominalIds", "CharacteristicNominal"),
    ("DatumDefinitionIds", "DatumDefinition"),
    ("DatumTargetDefinitionIds", "DatumTarget"),
];

/// The bodies `part` lists. What it lists in vain is named, and a list that cannot be read if
/// `alone`, where [`the_part`] has not done so.
fn listed<'t, 'a>(d: &mut Document<'t, 'a>, part: At<'t, 'a>, alone: bool) -> Vec<u32> {
    let mut bodies = Vec::new();
    for (name, kind) in OWN {
        let ids = match d.list(part, name) {
            Ok(ids) => ids,
            Err(why) => {
                if alone {
                    d.note(part, name, why);
                }
                continue;
            }
        };
        for id in &ids {
            let there = d.by_id.get(id);
            if there.is_none_or(|e| !e.name().ends_with(kind)) {
                d.note(part, name, Unread::Reference(*id));
            }
        }
        if name == "BodyIds" {
            bodies = ids;
        }
    }
    bodies
}

/// What the parts of a document of several list, by its numbers: bodies, characteristics, datums
/// and targets.
pub(super) struct Listed {
    /// What only the parts list that are not read.
    pub foreign: BTreeSet<u32>,
    /// What the one that is read lists.
    pub own: BTreeSet<u32>,
}

/// The document's part: the only one, or of several the one `RootPart` names, if it names one.
/// The others are named as not read, and with them comes what each lists.
fn the_part<'t, 'a>(
    d: &mut Document<'t, 'a>,
    root: At<'t, 'a>,
) -> (Option<At<'t, 'a>>, Option<Listed>) {
    let Some(product) = root.child("Product") else {
        return (None, None);
    };
    let named = match may(product, "RootPart") {
        Ok(None) => None,
        Ok(Some(r)) => {
            let found = need(r, "Id").and_then(|id| d.follow(id)).and_then(|p| {
                let id = p.number().ok_or(Unread::Id)?;
                if p.name() == "Part" {
                    Ok(id)
                } else {
                    Err(Unread::Reference(id))
                }
            });
            found.map_err(|why| d.note(product, "RootPart", why)).ok()
        }
        Err(why) => {
            d.note(product, "RootPart", why);
            None
        }
    };
    let parts: Vec<At<'t, 'a>> = product
        .children()
        .filter(|s| s.name() == "PartSet")
        .flat_map(At::children)
        .collect();
    if let [part] = parts.as_slice() {
        return (Some(*part), None);
    }
    let part = parts
        .iter()
        .find(|p| named.is_some() && p.number() == named)
        .copied();
    let own = part.and_then(At::number);
    let mut foreign = BTreeSet::new();
    for p in parts.iter().filter(|p| own.is_none() || p.number() != own) {
        foreign.extend(lists(d, *p));
        let why = if part.is_some() {
            Unread::kind_of(*p)
        } else {
            Unread::Undecided("RootPart")
        };
        d.note(*p, p.name(), why);
    }
    let own: BTreeSet<u32> = part.map(|p| lists(d, p)).into_iter().flatten().collect();
    foreign.retain(|id| !own.contains(id));
    (part, (!parts.is_empty()).then_some(Listed { foreign, own }))
}

/// What a shell of a solid says it is.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Role {
    /// `OUTER`.
    Outer,
    /// `INNER`.
    Inner,
    /// `UNKNOWN`, which is also what one that says nothing is.
    Unsaid,
}

impl Role {
    fn of(shell: At<'_, '_>) -> R<Self> {
        match shell.given("form") {
            Some("OUTER") => Ok(Self::Outer),
            Some("INNER") => Ok(Self::Inner),
            Some("UNKNOWN") | None => Ok(Self::Unsaid),
            Some(other) => Err(Unread::word(other)),
        }
    }
}

/// Whether a body of this form is a sheet even where its shells are closed.
fn is_sheet(form: Option<&str>) -> R<bool> {
    match form {
        Some("SHEET" | "TRIMMED_SURFACE") => Ok(true),
        Some("SOLID" | "WIRE" | "MIXED" | "UNDEFINED") | None => Ok(false),
        Some(other) => Err(Unread::word(other)),
    }
}

/// A body restated: its exchange, and the STEP ids of its faces, edges and vertices by number.
struct Restated<'t, 'a> {
    w: Writer,
    faces: BTreeMap<u32, u64>,
    edges: BTreeMap<u32, u64>,
    vertices: BTreeMap<u32, u64>,
    /// With whether the surface's own normal is turned.
    surfaces: BTreeMap<u32, (u64, bool)>,
    curves: BTreeMap<u32, u64>,
    /// The elements with an identifier, by number.
    marked: Vec<At<'t, 'a>>,
    /// The greatest tolerance stated, mm.
    tolerance: f64,
}

/// The body `b`, one for each piece the build makes of it. The first is the part's body `index`.
fn body<'t, 'a>(
    d: &mut Document<'t, 'a>,
    b: At<'t, 'a>,
    index: usize,
    used: &mut BTreeSet<u32>,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
    warnings: &mut Vec<(u32, ImportWarning)>,
) -> R<Vec<ModelBody>> {
    let id = b.number().ok_or(Unread::Id)?;
    if b.name() != "Body" {
        return Err(Unread::kind_of(b));
    }
    if b.child("Transform").is_some() {
        return Err(Unread::Transform);
    }
    let mut x = Restated {
        w: Writer::new(),
        faces: BTreeMap::new(),
        edges: BTreeMap::new(),
        vertices: BTreeMap::new(),
        surfaces: BTreeMap::new(),
        curves: BTreeMap::new(),
        marked: vec![b],
        tolerance: 0.0,
    };
    let form = b.given("form");
    let sheet = is_sheet(form)?;
    // Each shell: its number, whether it is closed, what it is, and its STEP id.
    let mut shells: Vec<(Option<u32>, bool, Role, u64)> = Vec::new();
    for s in d.list(b, "ShellIds")? {
        let shell = own(d, s, "Shell", used)?;
        x.mark(shell);
        let turned = flag(shell, "turned", false)?;
        let faces = d.list(shell, "FaceIds")?;
        let mut ids = Vec::with_capacity(faces.len());
        for f in faces {
            ids.push(x.face(d, f, turned, used)?);
        }
        let role = Role::of(shell)?;
        if ids.is_empty() {
            d.note(shell, "FaceIds", Unread::NoItems);
            continue;
        }
        // A body that says it is solid says so of a shell that does not say.
        let closed = flag(shell, "closed", form == Some("SOLID"))?;
        let kind = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        let step = x.simple(kind, vec![text(""), refs(&ids)])?;
        shells.push((Some(s), closed, role, step));
    }
    if shells.is_empty() {
        let mut ids = Vec::new();
        for f in d.list(b, "FaceIds")? {
            ids.push(x.face(d, f, false, used)?);
        }
        if ids.is_empty() {
            return Err(form.map_or(Unread::NoItems, Unread::word));
        }
        let step = x.simple("OPEN_SHELL", vec![text(""), refs(&ids)])?;
        shells.push((None, false, Role::Unsaid, step));
    }
    // Before anything can fail that this bears on.
    let accuracy = x.tolerance.clamp(ACCURACY, MAX_ACCURACY);
    if x.tolerance > accuracy {
        let why = Unread::Accuracy {
            stated: x.tolerance,
            applied: accuracy,
        };
        d.note(b, "tolerance", why);
    }
    if form == Some("WIRE") {
        return Err(Unread::Undecided("form"));
    }
    x.beside(d, b, used);
    let name = b.given("label").unwrap_or_default().to_owned();
    let solid = !sheet && shells.iter().all(|s| s.1);
    if form == Some("SOLID") && !solid {
        return Err(Unread::Undecided("closed"));
    }
    let items = if solid {
        let mut outside = (0..).zip(&shells).filter(|(_, s)| s.2 == Role::Outer);
        let outer = match (outside.next(), outside.next(), shells.as_slice()) {
            (Some((k, _)), None, _) => k,
            // The only one is outside, unless it says it is not.
            (None, _, [only]) if only.2 == Role::Unsaid => 0,
            _ => return Err(Unread::Undecided("form")),
        };
        let voids: Vec<u64> = shells
            .iter()
            .enumerate()
            .filter(|(k, _)| *k != outer)
            .map(|(_, s)| s.3)
            .collect();
        let outer = shells.get(outer).map(|s| s.3).ok_or(Unread::NoItems)?;
        if voids.is_empty() {
            vec![x.simple("MANIFOLD_SOLID_BREP", vec![text(&name), Param::Ref(outer)])?]
        } else {
            let mut oriented = Vec::with_capacity(voids.len());
            for v in voids {
                oriented.push(x.simple(
                    "ORIENTED_CLOSED_SHELL",
                    vec![text(""), Param::Derived, Param::Ref(v), boolean(true)],
                )?);
            }
            vec![x.simple(
                "BREP_WITH_VOIDS",
                vec![text(&name), Param::Ref(outer), refs(&oriented)],
            )?]
        }
    } else {
        // A model of closed and open shells would have its closed ones read as solids, sheet or
        // not: each closed one is a model of its own then, and the open ones are another.
        let of = |closed: bool| -> Vec<u64> {
            let own = shells.iter().filter(|s| s.1 == closed);
            own.map(|s| s.3).collect()
        };
        let (closed, open) = (of(true), of(false));
        let models: Vec<Vec<u64>> = if open.is_empty() {
            vec![closed]
        } else {
            closed.iter().map(|s| vec![*s]).chain([open]).collect()
        };
        let mut items = Vec::with_capacity(models.len());
        for m in models {
            let model = vec![text(&name), refs(&m)];
            items.push(x.simple("SHELL_BASED_SURFACE_MODEL", model)?);
        }
        items
    };
    let exchange = product(&mut x, &items, solid, accuracy)
        .map(|()| std::mem::take(&mut x.w))
        .map(|w| Exchange::new(header(), w.finish(None)))
        .map_err(refused)?;
    let mut opts = opts.build;
    if sheet {
        opts.closed_models = ClosedModels::Surfaces;
    }
    let mut import =
        scx_step::import(&exchange, &opts, cx).map_err(|e| Unread::Refused(e.into()))?;
    let said = std::mem::take(&mut import.read.report.warnings);
    warnings.extend(said.into_iter().map(|w| (id, w)));
    if let Some(s) = import.read.skipped.pop() {
        return Err(Unread::Dropped(Box::new(s.why)));
    }
    if let Some(u) = import.unbuilt.pop() {
        return Err(Unread::Unbuilt(Box::new(u.why)));
    }
    if import.built.is_empty() {
        return Err(Unread::NoItems);
    }
    let known = x.known(d, shells.iter().filter_map(|s| s.0))?;
    import
        .built
        .into_iter()
        .enumerate()
        .map(|(k, built)| {
            let name = d.copy(&name)?;
            Ok(finish((id, index + k), name, built, &known))
        })
        .collect()
}

/// The element `id` of the kind `kind`, which no other uses.
fn own<'t, 'a>(
    d: &mut Document<'t, 'a>,
    id: u32,
    kind: &str,
    used: &mut BTreeSet<u32>,
) -> R<At<'t, 'a>> {
    let e = d.at(id)?;
    if e.name() != kind {
        return Err(if e.name().starts_with(kind) {
            // A mesh of its kind (`FaceMesh`, `LoopMesh`).
            Unread::kind_of(e)
        } else {
            Unread::Reference(id)
        });
    }
    if !used.insert(id) {
        return Err(Unread::Shared(id));
    }
    Ok(e)
}

fn refused(e: P21Error) -> Unread {
    Unread::Refused(Box::new(StepError::from(e)))
}

fn text(t: &str) -> Param {
    Param::Str(t.to_owned())
}

fn refs(ids: &[u64]) -> Param {
    Param::List(ids.iter().map(|i| Param::Ref(*i)).collect())
}

fn boolean(b: bool) -> Param {
    Param::Enum(if b { "T" } else { "F" }.to_owned())
}

impl<'t, 'a> Restated<'t, 'a> {
    fn simple(&mut self, name: &str, params: Vec<Param>) -> R<u64> {
        self.w
            .add_distinct(Instance::simple(name, params))
            .map_err(refused)
    }

    /// Names what `b` lists that is in none of the faces read.
    fn beside(&self, d: &mut Document<'t, 'a>, b: At<'t, 'a>, used: &BTreeSet<u32>) {
        for name in ["FaceIds", "LoopIds", "EdgeIds", "VertexIds"] {
            let read = |id: &u32| match name {
                "EdgeIds" => self.edges.contains_key(id),
                "VertexIds" => self.vertices.contains_key(id),
                _ => used.contains(id),
            };
            match d.list(b, name) {
                Ok(ids) if ids.iter().all(read) => {}
                Ok(_) => d.note(b, name, Unread::word(name)),
                Err(why) => d.note(b, name, why),
            }
        }
    }

    /// Notes `e` if it has a persistent identifier.
    fn mark(&mut self, e: At<'t, 'a>) {
        if e.child("Attributes").is_some() {
            self.marked.push(e);
        }
    }

    fn face(
        &mut self,
        d: &mut Document<'t, 'a>,
        id: u32,
        shell_turned: bool,
        used: &mut BTreeSet<u32>,
    ) -> R<u64> {
        let f = own(d, id, "Face", used)?;
        self.mark(f);
        // Looked up before it is looked through: many faces may lie on one large surface.
        let sid = reference(need(need(f, "Surface")?, "Id")?)?;
        let (surface, back) = if let Some(k) = self.surfaces.get(&sid) {
            *k
        } else {
            let s = d.at(sid)?;
            let g = geometry::surface(d, s)?;
            let k = p42::surface(&mut self.w, &g).map_err(refused)?;
            let back = geometry::turned(s)?;
            self.surfaces.insert(sid, (k, back));
            (k, back)
        };
        // The face's normal against the surface's own, which the loops run about; STEP knows no
        // turned surface.
        let turned = flag(f, "turned", false)? != shell_turned;
        let same_sense = turned == back;
        let has_outer = flag(f, "hasOuter", true)?;
        let mut bounds = Vec::new();
        for (k, l) in d.list(f, "LoopIds")?.into_iter().enumerate() {
            let edges = self.edge_loop(d, l, used)?;
            let kind = if k == 0 && has_outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(self.simple(kind, vec![text(""), Param::Ref(edges), boolean(!turned)])?);
        }
        if bounds.is_empty() {
            // A whole sphere: STEP asks for a bound, and takes a point.
            let core = need(d.at(sid)?, "Sphere23Core").map_err(|_| Unread::Missing("LoopIds"))?;
            let sweep = need(core, "LatitudeLongitudeSweep")?;
            let north = need(sweep, "DirNorthPole")?;
            let radius = 0.5 * d.size(core, "Diameter")?;
            if whole(d, sweep, radius)? == Fit::Open {
                let name = "LatitudeLongitudeSweep";
                d.note(f, name, Unread::Undecided(name));
            }
            let pole = moved(
                d.point(need(core, "Location")?)?,
                super::document::direction(north)?,
                radius,
            );
            let p = p42::point(&mut self.w, pole).map_err(refused)?;
            let v = self.simple("VERTEX_POINT", vec![text(""), Param::Ref(p)])?;
            let l = self.simple("VERTEX_LOOP", vec![text(""), Param::Ref(v)])?;
            bounds.push(self.simple("FACE_BOUND", vec![text(""), Param::Ref(l), boolean(true)])?);
        }
        let step = self.simple(
            "ADVANCED_FACE",
            vec![
                text(""),
                refs(&bounds),
                Param::Ref(surface),
                boolean(same_sense),
            ],
        )?;
        self.faces.insert(id, step);
        Ok(step)
    }

    fn edge_loop(&mut self, d: &mut Document<'t, 'a>, id: u32, used: &mut BTreeSet<u32>) -> R<u64> {
        let l = own(d, id, "Loop", used)?;
        let mut oriented = Vec::new();
        for c in need(l, "CoEdges")?.children() {
            d.spend(1)?;
            let o = need(c, "EdgeOriented")?;
            let e = d.follow(need(o, "Id")?)?;
            let edge = self.edge(d, e)?;
            oriented.push(self.simple(
                "ORIENTED_EDGE",
                vec![
                    text(""),
                    Param::Derived,
                    Param::Derived,
                    Param::Ref(edge),
                    boolean(!flag(o, "turned", false)?),
                ],
            )?);
        }
        if oriented.is_empty() {
            return Err(Unread::Missing("CoEdge"));
        }
        self.simple("EDGE_LOOP", vec![text(""), refs(&oriented)])
    }

    fn edge(&mut self, d: &mut Document<'t, 'a>, e: At<'t, 'a>) -> R<u64> {
        let id = e.number().ok_or(Unread::Id)?;
        if let Some(k) = self.edges.get(&id) {
            return Ok(*k);
        }
        if e.name() != "Edge" {
            return Err(Unread::Reference(id));
        }
        self.mark(e);
        self.tolerate(d, e)?;
        let begin = d.named(e, "VertexBeg")?;
        let end = d.named(e, "VertexEnd")?;
        let ends = [self.vertex(d, begin)?, self.vertex(d, end)?];
        let c = d.named(e, "Curve")?;
        let cid = c.number().ok_or(Unread::Id)?;
        let curve = if let Some(k) = self.curves.get(&cid) {
            *k
        } else {
            let g = geometry::curve(d, c)?;
            let k = p42::curve(&mut self.w, &g).map_err(refused)?;
            self.curves.insert(cid, k);
            k
        };
        let step = self.simple(
            "EDGE_CURVE",
            vec![
                text(""),
                Param::Ref(ends[0]),
                Param::Ref(ends[1]),
                Param::Ref(curve),
                boolean(true),
            ],
        )?;
        self.edges.insert(id, step);
        Ok(step)
    }

    fn vertex(&mut self, d: &mut Document<'t, 'a>, v: At<'t, 'a>) -> R<u64> {
        let id = v.number().ok_or(Unread::Id)?;
        if let Some(k) = self.vertices.get(&id) {
            return Ok(*k);
        }
        if v.name() != "Vertex" {
            return Err(Unread::Reference(id));
        }
        self.mark(v);
        self.tolerate(d, v)?;
        let p = d.named(v, "Point")?;
        let p = d.point(need(p, "XYZ")?)?;
        let p = p42::point(&mut self.w, p).map_err(refused)?;
        let step = self.simple("VERTEX_POINT", vec![text(""), Param::Ref(p)])?;
        self.vertices.insert(id, step);
        Ok(step)
    }

    /// Notes the tolerance `e` states, which is in the document's length unit.
    fn tolerate(&mut self, d: &Document<'t, 'a>, e: At<'t, 'a>) -> R<()> {
        if let Some(t) = e.given("tolerance") {
            let factor = d.units.length(None).ok_or(Unread::Unit)?;
            let t = super::units::scaled(t, factor)
                .filter(|t| *t >= 0.0)
                .ok_or(Unread::Number)?;
            self.tolerance = self.tolerance.max(t);
        }
        Ok(())
    }

    /// What the pieces of the body are finished with; `shells` are the numbers of its shells.
    fn known(&self, d: &mut Document<'t, 'a>, shells: impl Iterator<Item = u32>) -> R<Known> {
        let numbers = |of: &BTreeMap<u32, u64>| of.iter().map(|(n, step)| (*step, *n)).collect();
        let first = |s: u32| {
            let list = d.by_id.get(&s)?.child("FaceIds")?;
            Some((super::tree::id(list.children().next()?.text())?, s))
        };
        let shells = shells.filter_map(first).collect();
        let mut uuids = BTreeMap::new();
        for e in &self.marked {
            if let Some(uuid) = d.uuid(*e, PERSISTENT_ID, persistent(*e)) {
                uuids.insert(e.number().ok_or(Unread::Id)?, uuid);
            }
        }
        Ok(Known {
            faces: numbers(&self.faces),
            edges: numbers(&self.edges),
            vertices: numbers(&self.vertices),
            shells,
            uuids,
        })
    }
}

/// Whether the sweep of a sphere of this `radius` (mm) is all of it: from pole to pole, and once
/// round from wherever it starts. What is missing or too much at either pole, or of the turn,
/// counts by its size on the sphere, of which [`ACCURACY`] is allowed.
///
/// # Errors
///
/// [`Unread::Undecided`] for the face without loops, where it is a part of the sphere or more
/// than all of it.
fn whole<'t, 'a>(d: &mut Document<'t, 'a>, sweep: At<'t, 'a>, radius: f64) -> R<Fit> {
    let ([south, north], _, pole) = d.sweep(need(sweep, "DomainLatitude")?)?;
    let (_, turn, digits) = d.sweep(need(sweep, "DomainLongitude")?)?;
    let off = [
        (known(south) + known(FRAC_PI_2), pole),
        (known(north) - known(FRAC_PI_2), pole),
        // Two are rounded.
        (turn - known(TAU), 2.0 * digits),
    ];
    let each = off.map(|(off, digits)| judge(Off::number(off, digits) * radius, ACCURACY));
    match each.into_iter().max() {
        Some(fit) if fit < Fit::Not => Ok(fit),
        _ => Err(Unread::Undecided("LoopIds")),
    }
}

/// What a body's pieces are finished with, made once for all of them.
struct Known {
    /// The document's numbers of faces, edges and vertices, by their STEP ids.
    faces: BTreeMap<u64, u32>,
    edges: BTreeMap<u64, u32>,
    vertices: BTreeMap<u64, u32>,
    /// Each shell by its first face.
    shells: BTreeMap<u32, u32>,
    /// The identifiers of the elements that have one.
    uuids: BTreeMap<u32, Uuid>,
}

/// The piece `built`, the part's body `body`, of the `Body` numbered `id`, with its entities by
/// number and their identifiers. The work is the piece's, not the whole body's.
fn finish((id, body): (u32, usize), name: String, built: Built, known: &Known) -> ModelBody {
    let Known {
        faces,
        edges,
        vertices,
        shells,
        uuids,
    } = known;
    let b = &built.body;
    let mut entities: Vec<EntityId> = Vec::new();
    let mut add = |entity, id| entities.push(EntityId { body, entity, id });
    for (step, f) in &built.faces {
        if let Some(n) = faces.get(step) {
            add(Entity::Face(*f), *n);
        }
    }
    for (step, e) in &built.edges {
        if let Some(n) = edges.get(step) {
            add(Entity::Edge(*e), *n);
        }
    }
    for (step, v) in &built.vertices {
        if let Some(n) = vertices.get(step) {
            add(Entity::Vertex(*v), *n);
        }
    }
    // A shell is the kernel's shell of its first face, on the side of the material.
    let of_face: BTreeMap<u32, FaceId> = built
        .faces
        .iter()
        .filter_map(|(step, f)| Some((*faces.get(step)?, *f)))
        .collect();
    let mut holds: BTreeMap<FaceId, ShellId> = BTreeMap::new();
    for r in b
        .regions()
        .filter(|r| r.is_solid())
        .chain(b.regions().filter(|r| !r.is_solid()))
    {
        for s in r.shells() {
            for (f, _) in s.faces() {
                holds.entry(f.id()).or_insert_with(|| s.id());
            }
        }
    }
    for (n, f) in &of_face {
        if let (Some(s), Some(shell)) = (shells.get(n), holds.get(f)) {
            add(Entity::Shell(*shell), *s);
        }
    }
    if let Some(r) = b.regions().find(|r| r.is_solid()) {
        add(Entity::Region(r.id()), id);
    }
    let identifiers = entities
        .iter()
        .filter_map(|e| {
            Some(Identified {
                entity: e.entity,
                uuid: uuids.get(&e.id)?.clone(),
            })
        })
        .collect();
    ModelBody {
        id,
        name,
        built,
        entities,
        identifiers,
    }
}

/// The persistent identifier among `e`'s attributes.
pub(super) fn persistent(e: At<'_, '_>) -> R<Option<Uuid>> {
    let mut all = may(e, "Attributes")?
        .into_iter()
        .flat_map(At::children)
        .filter(|a| a.name() == "AttributeQPId" && a.given("name") == Some(PERSISTENT_ID));
    let Some(a) = all.next() else {
        return Ok(None);
    };
    if all.next().is_some() {
        return Err(Unread::Repeated(PERSISTENT_ID));
    }
    identifier(need(a, "Value")?).map(Some)
}

fn header() -> Header {
    let description = FileDescription {
        description: vec!["QIF import".to_owned()],
        implementation_level: "2;1".to_owned(),
    };
    let file_name = FileName {
        preprocessor_version: "solidcorex QIF".to_owned(),
        ..FileName::default()
    };
    let schema = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }";
    Header::new(&description, &file_name, &[schema.to_owned()])
}

/// The product that has `items`, in mm and radians with `accuracy` (mm).
fn product(
    x: &mut Restated<'_, '_>,
    items: &[u64],
    solid: bool,
    accuracy: f64,
) -> Result<(), P21Error> {
    let w = &mut x.w;
    let r = Param::Ref;
    let none = || text("");
    let mut add = |name: &str, params: Vec<Param>| w.add_distinct(Instance::simple(name, params));
    let app = add("APPLICATION_CONTEXT", vec![text("mechanical design")])?;
    let pc = add("PRODUCT_CONTEXT", vec![none(), r(app), text("mechanical")])?;
    let dc = add(
        "PRODUCT_DEFINITION_CONTEXT",
        vec![text("part definition"), r(app), text("design")],
    )?;
    let p = add("PRODUCT", vec![none(), none(), none(), refs(&[pc])])?;
    let f = add("PRODUCT_DEFINITION_FORMATION", vec![none(), none(), r(p)])?;
    let pd = add(
        "PRODUCT_DEFINITION",
        vec![text("design"), none(), r(f), r(dc)],
    )?;
    let shape = add("PRODUCT_DEFINITION_SHAPE", vec![none(), none(), r(pd)])?;
    let named = || Record::new("NAMED_UNIT", vec![Param::Derived]);
    let si = |prefix: Param, unit: &str| {
        Record::new("SI_UNIT", vec![prefix, Param::Enum(unit.to_owned())])
    };
    let mm = w.add(Instance::complex(vec![
        Record::new("LENGTH_UNIT", vec![]),
        named(),
        si(Param::Enum("MILLI".to_owned()), "METRE"),
    ]))?;
    let rad = w.add(Instance::complex(vec![
        named(),
        Record::new("PLANE_ANGLE_UNIT", vec![]),
        si(Param::Unset, "RADIAN"),
    ]))?;
    let sr = w.add(Instance::complex(vec![
        named(),
        si(Param::Unset, "STERADIAN"),
        Record::new("SOLID_ANGLE_UNIT", vec![]),
    ]))?;
    let within = w.add_distinct(Instance::simple(
        "UNCERTAINTY_MEASURE_WITH_UNIT",
        vec![
            Param::typed("LENGTH_MEASURE", Param::Real(accuracy)),
            r(mm),
            text("distance_accuracy_value"),
            none(),
        ],
    ))?;
    let context = w.add_distinct(Instance::complex(vec![
        Record::new("GEOMETRIC_REPRESENTATION_CONTEXT", vec![Param::Int(3)]),
        Record::new("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT", vec![refs(&[within])]),
        Record::new("GLOBAL_UNIT_ASSIGNED_CONTEXT", vec![refs(&[mm, rad, sr])]),
        Record::new("REPRESENTATION_CONTEXT", vec![none(), none()]),
    ]))?;
    let kind = if solid {
        "ADVANCED_BREP_SHAPE_REPRESENTATION"
    } else {
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
    };
    let rep = w.add_distinct(Instance::simple(
        kind,
        vec![none(), refs(items), r(context)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![r(shape), r(rep)],
    ))?;
    Ok(())
}
