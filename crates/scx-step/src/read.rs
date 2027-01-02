// Written for solidcorex.
//! The read: units, uncertainty and the entity plan of every body, with no geometry yet.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;
use std::sync::Arc;

use scx_p21::error::EntityCause;
use scx_p21::product::{self, ItemKind};
use scx_p21::units::{MissingUnits, UnitKind, Units};
use scx_p21::{Exchange, Instance, P21Error, Param, protocol};

use crate::complete::{self, Later, SEVERAL_TYPES, WITH_DISC, WITH_OPERATION};
use crate::composite;
use crate::construction::ConstructionKind;
use crate::curves::{self, CurveSetKind, ImportedCurves};
use crate::error::StepError;
use crate::external;
use crate::places::{BodyPlaces, BodySource, Numbering};
use crate::products::{self, Lengths, ProductTree, Related};
use crate::report::{AssumedUnits, ImportReport, ImportWarning, SkipReason, Skipped};
use crate::shapes;
use crate::skeleton::{self, ShellPlan};
use crate::solids;
use crate::tessellated::{self, Contexts, ListedMesh, Reads};
use crate::units::{self, Resolved, UnitsFault};
use crate::unused;

/// What the caller decides about a read.
///
/// Every field starts at the option that assumes nothing and changes nothing.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct ReadOptions {
    /// The units to use for a representation context that names none (or only one of the two).
    /// With `None`, such a context is [`StepError::NoUnits`]. The file's own units always win.
    pub assume_units: Option<Units>,
    /// Close a body the file's own topology leaves open through `scx-stitch` (SP4): each
    /// face is built a sheet of its own and the sheets are sewn within the file's
    /// allowance (its stated uncertainty, never below the document's zone). Only
    /// [`import`](crate::import), [`build_body`](crate::build_body) and
    /// [`build_closing_gaps`](crate::build_closing_gaps) act on it; a body that closes as written is built as written.
    /// Faces of a surface model of several shells that close then are a solid, unless
    /// [`ClosedModels::Surfaces`] asks for the surface. Those that don't stay a sheet, and so do the
    /// faces of a model of one shell, closed or not.
    /// The voids of a solid so closed do not get the check of the others ([`Note::VoidsNotHeld`](crate::Note)).
    pub close_gaps: bool,
    /// Heal a built body the import check faults (PT29, the pin's import-time heal):
    /// `scx_repair::heal` with failing items skipped, kept only when the check then finds
    /// fewer faults and decides no fewer checks ([`Note::Healed`](crate::Note)). Only
    /// [`import`](crate::import) and [`build_body`](crate::build_body) act on it.
    pub heal: bool,
    /// Build a body whose build is refused as a sheet of its faces (PF1642, the pin's
    /// import of a solid it refuses "as surfaces"): each face built alone, those refused
    /// alone left out, the rest sewn at the body's allowance
    /// ([`build_as_surfaces`](crate::build_as_surfaces), [`Built::surfaces`](crate::Built)).
    /// Only [`import`](crate::import) and [`build_body`](crate::build_body) act on it.
    pub surfaces_of_refused: bool,
    /// How tight the build proves each edge's gap to its faces, and each vertex's to its
    /// edges ([`ProvedTo`], PF2387). Every build acts on it, through
    /// [`ImportedBody::proved_to`].
    pub proved_to: ProvedTo,
    /// What a surface model of closed shells is read as ([`ClosedModels`], PF7473).
    pub closed_models: ClosedModels,
    /// Keep linear tessellated edges of solids and shells as polylines, with their links.
    /// By default these repeated boundaries are passed over. Wires and sets always keep
    /// their edges. The same file-wide limits on corners and points apply.
    pub tessellated_edges: tessellated::MeshEdges,
    /// Optional lower limit on the total samples imported from point clouds in one file.
    /// The default is [the reader's limit](tessellated::MAX_CLOUD_POINTS).
    pub max_scan_points: Option<usize>,
    /// The rule the bodies and faces are numbered by ([`ImportedBody::number`],
    /// [`Built::face_numbers`](crate::Built::face_numbers)): an application that saves such
    /// numbers saves it with them ([`Numbering::code`]).
    pub numbering: Numbering,
}

/// What a `SHELL_BASED_SURFACE_MODEL` whose shells are all `CLOSED_SHELL`s, or several
/// `OPEN_SHELL`s that close together, is read as, where they close.
///
/// By ISO 10303-42 such a model states no material, but many systems write their solids that
/// way, and nothing in the file says which was meant. The caller may know: this crate's
/// writer ([`crate::write`]) and `scx-iges`'s write a solid as a solid and only a closed
/// surface as such a model, so for a file its own system wrote (by the
/// header's `FILE_NAME`) [`ClosedModels::Surfaces`] gives back the body written. The pin asks
/// the same of the header (`own_file`, #35269).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ClosedModels {
    /// The solid each shell encloses, less the shells in it that face inward: its hollows
    /// ([`Note::ClosedShellWithin`](crate::Note::ClosedShellWithin) names one in it that does not
    /// tell). In a model with open shells too each is a solid of its own, and so it is where all
    /// of them are tied together by edges they share, as [`import`](crate::import) and
    /// [`build_bodies`](crate::build_bodies) make them ([`ImportWarning::ClosedShellsApart`]).
    /// The default.
    #[default]
    Solids,
    /// The surface: each shell bounds a region that holds no material. A model with open
    /// shells beside closed ones is read as under [`ClosedModels::Solids`] (the pin's rule:
    /// its writer and this crate's never write one).
    Surfaces,
}

/// How tight the build proves the gaps of a body's edges to their faces and of its vertices
/// to their edges (PF2387).
///
/// Either way every gap the build records is a proved upper bound of the true gap, and an
/// edge whose bound is past the document's zone records that bound as its accuracy. The
/// choice is how much search is spent tightening a bound the source's own uncertainty
/// already covers: whether its records hold does not depend on it. A looser bound is still a
/// recorded accuracy, so the checks that read accuracies (a Full check's wide edges and
/// crossing faces) can find more under [`ProvedTo::Source`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProvedTo {
    /// To the document: each gap is decided against the document's zone, and one past it is
    /// searched until its bracket is half the zone wide, so the bound recorded is the gap to
    /// within half the zone. The default.
    #[default]
    Document,
    /// To the source: each gap is decided against the body's allowance (the file's stated
    /// uncertainty, never below the zone, [`allowance`](crate::assemble::allowance), capped
    /// at 1 mm), lowered to a quarter of the body's smallest feature where that feature is
    /// under twice it (the pin's `feature_tolerance`, [`Note::ProvedFinerThanStated`](crate::Note)).
    /// A gap the search proves within that reach records the bound it reached where that is
    /// past the zone (never the zone, never none), so an edge may record a looser bound than
    /// under [`ProvedTo::Document`], at most the reach, for less search. A gap past the reach
    /// is raised past the file's claim and searched as under [`ProvedTo::Document`]. A file
    /// that states no uncertainty (where the pin takes 1e-3 mm), or one below the zone, is
    /// proved as under [`ProvedTo::Document`].
    Source,
}

impl ReadOptions {
    /// Limit [import](crate::import) to `max_points` across all clouds. One that
    /// does not fit gives [`TooMany`](tessellated::TessellatedError::TooMany).
    #[must_use]
    pub const fn limiting_scan_points(mut self, max_points: usize) -> Self {
        self.max_scan_points = Some(max_points);
        self
    }

    /// These options, assuming `units` where a context names none.
    #[must_use]
    pub const fn assuming_units(mut self, units: Units) -> Self {
        self.assume_units = Some(units);
        self
    }

    /// These options, numbering bodies and faces by the rule `numbering`.
    #[must_use]
    pub const fn numbering_by(mut self, numbering: Numbering) -> Self {
        self.numbering = numbering;
        self
    }

    /// These options, healing a body the import check faults (PT29).
    #[must_use]
    pub const fn healing(mut self) -> Self {
        self.heal = true;
        self
    }

    /// These options, building a refused body as a sheet of its faces (PF1642).
    #[must_use]
    pub const fn keeping_refused_as_surfaces(mut self) -> Self {
        self.surfaces_of_refused = true;
        self
    }

    /// These options, closing gaps through stitching (SP4).
    #[must_use]
    pub const fn closing_gaps(mut self) -> Self {
        self.close_gaps = true;
        self
    }

    /// These options, proving each gap to `proved_to` ([`ProvedTo`], PF2387).
    #[must_use]
    pub const fn proving_to(mut self, proved_to: ProvedTo) -> Self {
        self.proved_to = proved_to;
        self
    }

    /// These options, reading a surface model of closed shells as `closed_models` says.
    #[must_use]
    pub const fn reading_closed_models(mut self, closed_models: ClosedModels) -> Self {
        self.closed_models = closed_models;
        self
    }
}

/// Whether a body is a solid or a sheet (01: `scx-step` reads both).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolidOrSheet {
    /// `MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, `FACETED_BREP` or a solid by construction
    /// (`BLOCK`, ...).
    Solid,
    /// `SHELL_BASED_SURFACE_MODEL` or `FACE_BASED_SURFACE_MODEL`.
    Sheet,
}

/// One body of the file: what SP2 to SP4 turn into a `Brep`.
#[derive(Clone, Debug, PartialEq)]
pub struct ImportedBody {
    /// The body's entity id. The bodies of one surface model read as several (its closed
    /// shells beside open ones, row PF3095) all carry the model's.
    pub entity: u64,
    /// Its number among the file's bodies, from 0, those of the layers of composite parts and of
    /// construction geometry counted with the others: what was saved by it is found again by
    /// [`Imported::numbered`].
    ///
    /// Under [`Numbering::File`] it is a place in the file's own lists: the solids and surface
    /// models in the order in which the representations, by id, first list them, a surface model
    /// counted once for each shell it lists. One that is not read leaves its number unused. A body
    /// of several shells of a model has the number of each ([`BodySource::numbers`]), and this is
    /// the first. A body of the file's unlisted topology comes after all of these. Under
    /// [`Numbering::V0_8`] it is the body's place among those that were read, in the order in which
    /// their kinds came to be; one that 0.8.0 read by the first of its types, and that is left out
    /// since they are not one body, leaves its number unused.
    ///
    /// Closed shells of one surface model that touch are one body for [`read`](crate::read), and
    /// for [`import`](crate::import) a body each ([`build_bodies`](crate::build_bodies)), each with
    /// the number of its shell. Under [`Numbering::V0_8`], which gives the model one number, the
    /// first keeps that and each of the others has one past those of all bodies read.
    pub number: usize,
    /// Its name.
    pub name: String,
    /// Solid or sheet, as the file states it: a surface model's shells may still close, and
    /// its build then gives material ([`ShellRole::Model`](crate::ShellRole), [`Built::kind`](crate::Built)).
    pub kind: SolidOrSheet,
    /// The first representation (entity id, in id order) that lists it, of the products' own
    /// if there is one before those of layers and of construction geometry; `None` for a body of
    /// the file's unlisted topology (a file whose topology no representation lists, read in
    /// its one geometric representation context).
    pub representation: Option<u64>,
    /// The units and uncertainty of that representation's context.
    pub context: Resolved,
    /// Its shells: a solid's outer shell first, then its voids; none for a solid the file gives by
    /// its construction (`BLOCK`, ...), which is read again from `entity` where it is built.
    pub shells: Vec<ShellPlan>,
    /// How tight its build proves its gaps: the read's [`ReadOptions::proved_to`].
    pub proved_to: ProvedTo,
    /// Where it stands in the file's lists: its numbers, and the rule they are given by.
    pub source: Arc<BodySource>,
}

impl ImportedBody {
    /// The [`number`](Self::number) of a body that is not of an [`Imported`] file: no body of
    /// one has it.
    pub const UNNUMBERED: usize = usize::MAX;
}

/// The result of a read.
///
/// SP2 adds each body's `Brep` and its findings to [`ImportedBody`]; the rest is as built here.
#[derive(Clone, Debug, PartialEq)]
pub struct Imported {
    /// The bodies, in the order of their numbers.
    pub bodies: Vec<ImportedBody>,
    /// The bodies only the layers of composite parts list, or those and construction geometry, in
    /// the same order: no bodies of a part. [`composite::read`](crate::composite::read) has the
    /// layers.
    pub layers: Vec<ImportedBody>,
    /// The solids and surface models only construction geometry lists, in the same order: no
    /// bodies of a part. [`ProductTree::construction`] has them with the other construction
    /// geometry, by part.
    pub construction: Vec<ImportedBody>,
    /// The sets of curves and points the parts' shapes list, in the same order.
    /// [`ProductTree::curves`] places them.
    pub curves: Vec<ImportedCurves>,
    /// The file's parts, the assembly expanded into instances, and every body with its
    /// placement in the world frame (SP8).
    pub products: ProductTree,
    /// The tessellated geometry the file's representations list, by entity id, not read yet
    /// ([`tessellated::read`](crate::tessellated::read), which [`import`](crate::import)
    /// calls).
    pub meshes: Vec<ListedMesh>,
    /// The bodies and the sets of curves that are not read, each with its reason.
    pub skipped: Vec<Skipped>,
    /// What else the read has to say.
    pub report: ImportReport,
    /// The numbers of the file's solids and surface models, read or not; none under
    /// [`Numbering::V0_8`].
    pub(crate) places: BodyPlaces,
}

impl Imported {
    /// The body of number `number` ([`ImportedBody::number`]), one of a part, of a layer or of the
    /// construction geometry.
    #[must_use]
    pub fn numbered(&self, number: usize) -> Option<&ImportedBody> {
        [&self.bodies, &self.layers, &self.construction]
            .into_iter()
            .find_map(|l| {
                let at = l.binary_search_by_key(&number, |b| b.number).ok()?;
                l.get(at)
            })
    }
}

/// Read the solids and sheets of an exchange.
///
/// This read leaves placement styles in the unused report for [`crate::nets::read`].
/// [`crate::import()`] returns the resolved assignments in [`crate::Import::presentation`].
///
/// A file whose representation context names no length unit or plane angle unit is refused
/// unless [`ReadOptions::assume_units`] supplies them; the units used are in
/// [`ImportedBody::context`], and an assumption is in [`ImportReport::assumed`]. A body whose
/// entities are not what its kind needs is skipped with its reason; the rest are read.
pub fn read(ex: &Exchange, opts: &ReadOptions) -> Result<Imported, StepError> {
    Ok(read_with(ex, opts, None, BTreeSet::new())?.read)
}

/// What [`read_with`] finds.
pub(crate) struct Whole {
    pub read: Imported,
    /// The tessellated solids, shells, wires and sets that others are left out of the meshes for.
    pub holding: BTreeSet<u64>,
    /// What the read took of the file.
    pub taken: unused::Taken,
    /// The file's product structure, the layers of composite parts among its definitions.
    pub structure: product::ProductStructure,
    /// Under [`Numbering::V0_8`] the first number past those 0.8.0 gave to what it read
    /// ([`number_by_turn`]).
    pub past: Option<usize>,
}

/// [`read`], and what it is made from. Of the tessellated solids, shells, wires and sets that
/// others are left out of the meshes for, those that did not read with `reads`, where given, are
/// taken for none.
#[expect(
    clippy::too_many_lines,
    reason = "one file read in order: the units, the representations, then the bodies"
)]
pub(crate) fn read_with(
    ex: &Exchange,
    opts: &ReadOptions,
    reads: Option<&mut Reads<'_>>,
    looks: BTreeSet<u64>,
) -> Result<Whole, StepError> {
    if opts.assume_units.is_some_and(|u| !units::assumable(u)) {
        return Err(StepError::BadAssumedUnits);
    }
    let declared = protocol::of_exchange(ex);
    // The layers of a composite part are products too, and no parts of it. Both structures have
    // the same representations, a layer's without items in `products`.
    let whole = product::read_assuming(ex, opts.assume_units)?;
    let without = composite::without_layers(ex, &whole);
    let products = without.as_ref().map_or(&whole, |w| &w.structure);
    let mut bodies = Vec::new();
    let mut layers = Vec::new();
    let mut construction = Vec::new();
    let mut number = 0;
    let mut skipped = Vec::new();
    let early = ex.ends_early.map(ImportWarning::EndsEarly);
    let doubts = declared.doubt.iter().cloned().map(ImportWarning::Protocol);
    let mut warnings: Vec<ImportWarning> = early.into_iter().chain(doubts).collect();
    // What a context says is read once, whether it reads or not: many representations share it.
    let mut known: BTreeMap<Option<u64>, Noted> = BTreeMap::new();
    let mut units_of = |ctx: Option<u64>| {
        let resolve = || {
            let found = units::resolve_noting(ex, ctx, opts.assume_units);
            found.map(|(context, unreadable)| (context, Rc::new(unreadable)))
        };
        known.entry(ctx).or_insert_with(resolve).clone()
    };
    let constructs = |rep: usize| products.construction.binary_search(&rep).is_ok();
    // The representation each body is read by: the first of the products' own shapes that lists
    // it, also where a layer or construction geometry lists it before; else the first of a layer;
    // else the first of construction geometry, one whose units read before the others.
    let mut own: BTreeMap<u64, usize> = BTreeMap::new();
    let mut sketched: BTreeMap<u64, (usize, bool)> = BTreeMap::new();
    // The sets of curves of the products' own shapes, each in the order met, with its
    // representation: the first that lists it, one whose units read before the others.
    let mut sets: Vec<(&product::Item, CurveSetKind)> = Vec::new();
    let mut set_by: BTreeMap<u64, (usize, bool)> = BTreeMap::new();
    for (r, rep) in products.representations.iter().enumerate() {
        for i in rep.items.iter().filter(|_| !constructs(r)) {
            let Some(kind) = CurveSetKind::of_item(&i.kind) else {
                continue;
            };
            let reads = units_of(rep.context).is_ok();
            let by = set_by.entry(i.entity).or_insert_with(|| {
                sets.push((i, kind));
                (r, reads)
            });
            if reads && !by.1 {
                *by = (r, reads);
            }
        }
        let is_body = |i: &&product::Item| matches!(i.kind, ItemKind::Body(_));
        for i in rep.items.iter().filter(is_body) {
            if !constructs(r) {
                own.entry(i.entity).or_insert(r);
                continue;
            }
            let reads = units_of(rep.context).is_ok();
            let by = sketched.entry(i.entity).or_insert((r, reads));
            if reads && !by.1 {
                *by = (r, reads);
            }
        }
    }
    let mut layered: BTreeMap<u64, usize> = BTreeMap::new();
    if without.is_some() {
        let both = whole.representations.iter().zip(&products.representations);
        for (r, (rep, _)) in both.enumerate().filter(|(_, (_, p))| p.items.is_empty()) {
            for i in &rep.items {
                if matches!(i.kind, ItemKind::Body(_)) {
                    layered.entry(i.entity).or_insert(r);
                }
            }
        }
    }
    // Where the part's own units do not read, a sketch that lists the body too may say them.
    for (body, r) in &mut own {
        let context = products.representations.get(*r).and_then(|rep| rep.context);
        if let Some(&(by, true)) = sketched.get(body)
            && units_of(context).is_err()
        {
            *r = by;
        }
    }
    let mut assumed = Vec::new();
    // What the contexts give cause to say, by representation.
    let mut of_units: Vec<(Option<u64>, ImportWarning)> = Vec::new();
    // The representations whose units are said, where they were assumed.
    let mut said = BTreeSet::new();
    // The units and uncertainty of a representation that bodies are read in, once for each.
    let mut resolve = |representation: Option<u64>, ctx: Option<u64>| {
        let (context, unreadable) = units_of(ctx)?;
        said.extend(representation);
        if context.assumed.any() {
            assumed.push(AssumedUnits {
                representation,
                units: context.units,
                which: context.assumed,
            });
        }
        if context.several_uncertainties {
            let several = ImportWarning::SeveralUncertainties { representation };
            of_units.push((representation, several));
        }
        for &(kind, unit) in &unreadable.units {
            let (size, assumed) = match kind {
                UnitKind::Angle => (context.units.ang, context.assumed.angle),
                _ => (context.units.len, context.assumed.length),
            };
            let said = unreadable_unit(representation, unit, kind, size, assumed);
            of_units.push((representation, said));
        }
        for &measure in &unreadable.uncertainties {
            let ignored = ImportWarning::IgnoredUncertainty {
                representation,
                measure,
            };
            of_units.push((representation, ignored));
        }
        for undefined in &unreadable.prefixes {
            let unknown = ImportWarning::UnknownPrefix {
                representation,
                undefined: undefined.clone(),
            };
            of_units.push((representation, unknown));
        }
        Ok::<_, UnitsFault>(context)
    };
    // One body's plan into `bodies` (a surface model's closed shells beside open ones each a
    // body of its own, [`skeleton::pieces`], every piece under the model's entity, name and
    // place), or its fault into `skipped`, that of its units first.
    let mut skips_a_part = false;
    let mut apart = Vec::new();
    // The numbers of 0.8.0 that bodies left out since had, by entity: `once` is how many a body has
    // that is not planned.
    let mut unused = Vec::new();
    let mut plan = |entity: u64,
                    name: &str,
                    representation: Option<u64>,
                    context: Result<Resolved, P21Error>,
                    planned,
                    once: usize,
                    of| {
        let list = match of {
            Of::Part => &mut bodies,
            Of::Layer => &mut layers,
            Of::Construction => &mut construction,
        };
        match context.and_then(|context| Ok((context, planned?))) {
            Ok((context, p)) => {
                let pieces = skeleton::pieces(p);
                let sources = BodySource::of_pieces(opts.numbering, &pieces);
                if pieces.len() > 1 {
                    let closed =
                        |(_, s): &&(SolidOrSheet, Vec<ShellPlan>)| s.iter().all(|s| s.closed);
                    let shells = pieces.iter().filter(closed).count();
                    if shells > 1 {
                        let model = entity;
                        apart.push(ImportWarning::ClosedShellsApart { model, shells });
                    }
                }
                for ((kind, shells), source) in pieces.into_iter().zip(sources) {
                    list.push(ImportedBody {
                        entity,
                        number,
                        name: name.to_owned(),
                        kind,
                        representation,
                        context,
                        shells,
                        proved_to: opts.proved_to,
                        source: Arc::new(source),
                    });
                    number += 1;
                }
            }
            Err(e) => {
                skips_a_part |= matches!(of, Of::Part);
                for _ in 0..once {
                    unused.push((entity, number));
                    number += 1;
                }
                skipped.push(Skipped {
                    entity,
                    why: SkipReason::Malformed(Box::new(e)),
                });
            }
        }
    };
    // Whether a representation the products reach lists something read as a body: a body,
    // or a tessellated item (read by `tessellated`). Only a file whose representations list
    // none is read from its unlisted topology (below).
    // A body that was not read once (`Later::is_new`) does not count: what was read of a file then
    // is still read.
    let later = Later::of(ex, &whole);
    let mut lists_any = false;
    let mut read_with: BTreeMap<usize, Result<Resolved, UnitsFault>> = BTreeMap::new();
    for (r, rep) in products.representations.iter().enumerate() {
        // Nor do the units of such a body refuse a file: it is skipped for them.
        let lists = |i: &product::Item| own.get(&i.entity) == Some(&r) && !later.is_new(i);
        if rep.items.iter().any(lists) {
            let context = resolve(Some(rep.entity), rep.context)
                .map_err(|fault| refused(Some(rep.entity), rep.context, fault))?;
            read_with.insert(r, Ok(context));
        }
    }
    let mut seen = BTreeSet::new();
    let mut places = match opts.numbering {
        Numbering::File => BodyPlaces::listed(ex),
        Numbering::V0_8 => BodyPlaces::default(),
    };
    let mut turns = BTreeMap::new();
    let mut trees = solids::Trees::default();
    for (r, rep) in whole.representations.iter().enumerate() {
        lists_any |= rep.items.iter().any(|i| match &i.kind {
            ItemKind::Body(_) => !later.is_new(i),
            // A scan beside a body no representation lists leaves that body to be read.
            ItemKind::Other(name) => {
                tessellated::is_name(name) && !ex.get(i.entity).is_some_and(tessellated::is_scan)
            }
            _ => false,
        });
        let listed: Vec<_> = rep
            .items
            .iter()
            .filter_map(|i| match i.kind {
                ItemKind::Body(k) if seen.insert(i.entity) => Some((i, k)),
                _ => None,
            })
            .collect();
        for (item, kind) in listed {
            if ex.get(item.entity).is_some_and(skeleton::is_apart) {
                turns.insert(item.entity, SEVERAL_TYPES);
            } else if solids::has_operation(ex, item.entity) {
                turns.insert(item.entity, WITH_OPERATION);
            } else if later.is_new(item) {
                turns.insert(item.entity, later.turn(item.entity, kind));
            }
            let (own, layer) = (own.get(&item.entity), layered.get(&item.entity));
            let (r, of) = match (own, layer) {
                (Some(&own), _) => (own, Of::Part),
                (None, Some(&layer)) => (layer, Of::Layer),
                (None, None) => {
                    let sketched = sketched.get(&item.entity);
                    (sketched.map_or(r, |by| by.0), Of::Construction)
                }
            };
            let by = whole.representations.get(r).unwrap_or(rep);
            let representation = Some(by.entity);
            // Units that do not read refuse a part's shape (above), not a layer's or a sketch's.
            let context = read_with
                .entry(r)
                .or_insert_with(|| resolve(representation, by.context));
            let units = |fault| P21Error::entity(by.entity, EntityCause::Units(fault));
            let context = context.map_err(units);
            let (planned, once) = match &context {
                Ok(c) => trees.plan(ex, (item.entity, kind), c, opts.numbering),
                Err(_) => (None, None),
            };
            let planned = planned.map_or_else(
                || skeleton::body(ex, item.entity, kind, opts.closed_models),
                |read| {
                    read.map(|(planned, has_disc)| {
                        if has_disc {
                            turns.insert(item.entity, WITH_DISC);
                        }
                        // One that reads only since all types of a solid in a tree are asked, its own
                        // or one before it, was skipped.
                        if once.is_none() && opts.numbering == Numbering::V0_8 {
                            turns.insert(item.entity, SEVERAL_TYPES);
                        }
                        planned
                    })
                },
            );
            let once = match (&planned, once) {
                (Err(_), Some(has_disc)) => {
                    if has_disc {
                        turns.insert(item.entity, WITH_DISC);
                    }
                    1
                }
                (Err(_), None) if context.is_ok() && opts.numbering == Numbering::V0_8 => {
                    skeleton::once_read(ex, item.entity, opts.closed_models)
                }
                _ => 0,
            };
            plan(
                item.entity,
                &item.name,
                representation,
                context,
                planned,
                once,
                of,
            );
        }
    }
    // The pin reads unlisted topology only when nothing is planned (its `with_selection_mode`),
    // and it plans the bodies and tessellated items of every representation, also one no
    // product reaches (its `loose` pass), as `tessellated` reads them: so a file is read from
    // its unlisted topology only when no representation at all lists one. The whole-file scan
    // runs only when the products' representations list none.
    if !lists_any && !any_representation_lists_a_body(ex) {
        let roots = skeleton::unlisted(ex);
        if !roots.is_empty() {
            // The file's topology is listed by no representation: it is read in the file's
            // one 3D geometric representation context, the only one that can be its units
            // (a 2D draughting context beside it holds no topology). With several, which one
            // is not said, so the read refuses; with none, only assumed units read it.
            let contexts: Vec<u64> = ex
                .instances()
                .filter(|(_, e)| is_3d_context(e))
                .map(|(id, _)| id)
                .collect();
            if contexts.len() > 1 {
                return Err(StepError::UnlistedContext { contexts });
            }
            let context = contexts.first().copied();
            let context = resolve(None, context).map_err(|fault| refused(None, context, fault))?;
            if opts.numbering == Numbering::File {
                places.add_all(ex, roots.iter().map(|root| root.0));
            }
            for (id, kind) in roots {
                if ex.get(id).is_some_and(skeleton::is_apart) {
                    turns.insert(id, SEVERAL_TYPES);
                }
                let name = ex
                    .get(id)
                    .and_then(|e| e.params().first())
                    .and_then(Param::as_str)
                    .unwrap_or_default()
                    .to_owned();
                let planned = skeleton::unlisted_body(ex, id, kind, opts.closed_models);
                let once = if planned.is_err() && opts.numbering == Numbering::V0_8 {
                    skeleton::once_read(ex, id, opts.closed_models)
                } else {
                    0
                };
                plan(id, &name, None, Ok(context), planned, once, Of::Part);
            }
        }
    }
    let mut curves = Vec::new();
    for (item, kind) in sets {
        let by = set_by.get(&item.entity).map(|by| by.0);
        let Some((r, rep)) = by.and_then(|r| Some((r, products.representations.get(r)?))) else {
            continue;
        };
        let context = read_with
            .entry(r)
            .or_insert_with(|| resolve(Some(rep.entity), rep.context));
        match *context {
            Ok(context) => curves.push(ImportedCurves {
                entity: item.entity,
                name: curves::name(ex, item.entity),
                kind,
                representation: rep.entity,
                context,
                plane: rep
                    .context
                    .and_then(|c| ex.get(c))
                    .is_some_and(is_2d_context),
            }),
            // It refuses no file: the bodies are read without it.
            Err(fault) => {
                let e = P21Error::entity(rep.entity, EntityCause::Units(fault));
                skipped.push(Skipped {
                    entity: item.entity,
                    why: SkipReason::Malformed(Box::new(e)),
                });
            }
        }
    }
    let past = match opts.numbering {
        Numbering::File => {
            places.number(ex, [&mut bodies, &mut layers, &mut construction]);
            None
        }
        Numbering::V0_8 => {
            let past = number_by_turn(
                [&mut bodies, &mut layers, &mut construction],
                &turns,
                unused,
            );
            BodyPlaces::as_counted([&mut bodies, &mut layers, &mut construction]);
            Some(past)
        }
    };
    of_units.sort_by_key(|(representation, _)| *representation);
    warnings.extend(of_units.into_iter().map(|(_, w)| w));
    warnings.extend(apart);
    let mut contexts = Contexts::new(ex, opts);
    let (meshes, mut holders, holding) = tessellated::listed(ex, &mut contexts, reads);
    let read_in: BTreeMap<u64, u64> = meshes
        .iter()
        .map(|m| (m.entity, m.representation))
        .collect();
    let mut lengths = Lengths {
        later: later.clone(),
        ..Lengths::default()
    };
    let mut placing = Vec::new();
    for m in &meshes {
        let length = contexts.length(m.context);
        lengths.meshes.insert(m.representation, length);
        placing.push((m.representation, m.context));
    }
    // Those that maps have their origins in: one can list no more than that. The layers'
    // representations have their lengths too, to number the bodies by; only what a part's rest on
    // is said.
    let origins: BTreeSet<usize> = whole.maps.iter().map(|m| m.representation).collect();
    let of_parts: BTreeSet<usize> = products.maps.iter().map(|m| m.representation).collect();
    let body = |i: &product::Item| matches!(i.kind, ItemKind::Body(_)) && !later.is_new(i);
    let other = |i: &product::Item| set_by.contains_key(&i.entity) || later.is_new(i);
    let mapped = |i: &product::Item| matches!(i.kind, ItemKind::Mapped { .. });
    let mesh = |i: &product::Item| read_in.contains_key(&i.entity);
    let both = whole.representations.iter().zip(&products.representations);
    for (at, (r, own)) in both.enumerate() {
        // Construction geometry is any item, also of a part's own shape.
        if r.items.iter().any(body) || !whole.construction.is_empty() {
            let length = r.units.length_factor(opts.assume_units);
            lengths.bodies.insert(r.entity, length);
        }
        if r.items.iter().any(other) {
            let length = r.units.length_factor(opts.assume_units);
            lengths.others.insert(r.entity, length);
        }
        if r.items.iter().any(|i| mesh(i) || mapped(i)) || origins.contains(&at) {
            let length = contexts.length(r.context);
            lengths.meshes.insert(r.entity, length);
        }
        let any = |i: &product::Item| body(i) || mesh(i) || mapped(i);
        if own.items.iter().any(any) || of_parts.contains(&at) {
            placing.push((r.entity, r.context));
        }
    }
    // A body or mesh is read in the first representation that lists it and placed by each, scaled
    // by the length of both, and a mapped item is placed by the length of the one that lists it
    // and of the one its map has the origin in: so what the length rests on is said of each.
    for (representation, context) in placing {
        if !said.insert(representation) {
            continue;
        }
        let length = lengths.meshes.get(&representation);
        let length = length.or_else(|| lengths.bodies.get(&representation));
        let Some(&Ok(mm)) = length else {
            continue;
        };
        let units = contexts.assumed(context);
        for &(kind, unit) in &contexts.get(context).unreadable {
            if kind == UnitKind::Length {
                let representation = Some(representation);
                let assumed = units.is_some();
                warnings.push(unreadable_unit(representation, unit, kind, mm, assumed));
            }
        }
        if let Some(units) = units {
            assumed.push(AssumedUnits {
                representation: Some(representation),
                units,
                which: MissingUnits {
                    length: true,
                    angle: false,
                },
            });
        }
        for undefined in &contexts.get(context).undefined_prefixes {
            if undefined.kind == UnitKind::Length {
                warnings.push(ImportWarning::UnknownPrefix {
                    representation: Some(representation),
                    undefined: undefined.clone(),
                });
            }
        }
    }
    let (marked, marks) = shapes::alternatives(ex, products);
    let related = Related::new(|e| ex.get(e), products);
    let alternatives = shapes::kept_apart(products, &related, marked, &later);
    let entity = |(&body, &r): (&u64, &usize)| Some((body, whole.representations.get(r)?.entity));
    let by_sketch = sketched.iter().chain(&set_by);
    let by_sketch = by_sketch.map(|(item, by)| (item, &by.0));
    let of_layers = layered.iter().filter(|(body, _)| !own.contains_key(body));
    let read_by = |all: bool| -> BTreeMap<u64, u64> {
        let layers = of_layers
            .clone()
            .filter(|(body, _)| all || sketched.contains_key(body));
        by_sketch
            .clone()
            .chain(layers)
            .chain(&own)
            .filter_map(entity)
            .collect()
    };
    // What construction geometry lists is read, or left out at a bound or for its placement and
    // said to be: it is not unused.
    let (mut listed, mut mapped) = (BTreeSet::new(), BTreeSet::new());
    let sketches = products.construction.iter();
    for rep in sketches.filter_map(|&r| products.representations.get(r)) {
        for i in &rep.items {
            match &i.kind {
                ItemKind::Mapped { .. } | ItemKind::Unread(_) => mapped.insert(i.entity),
                ItemKind::Other(name) if tessellated::is_name(name) => false,
                _ => listed.insert(i.entity),
            };
        }
    }
    let (mut tree, left_out) = products::tree(
        ex,
        products,
        &related,
        &lengths,
        read_by(false),
        &read_in,
        &mut holders,
        &alternatives,
    )?;
    let uncounted = tree.old_places == products::OldPlaces::Unknown;
    let once = products::once_read(ex, &whole);
    if without.is_some() || !alternatives.is_empty() || uncounted || once.is_some() {
        // perf: a second walk of the bodies, for a file with layers or alternatives, with so many
        // meshes that the first ended at its limit of items looked at, or with an item listed twice
        // in one representation, or with a usage that was once read otherwise.
        // A body is read in one representation, wherever it is placed. Only the bodies' places are
        // asked for here.
        let none = BTreeSet::new();
        let once = once.as_ref();
        let (then, not_read) = once.map_or((&whole, &none), |(then, not)| (then, not));
        let was = products::old_tree(ex, then, &lengths, read_by(true))?;
        let alternatives =
            |asked: &_| shapes::of_alternatives(products, &related, &alternatives, asked);
        products::number_as(&mut tree, was, &lengths, alternatives, not_read);
    }
    if let Some(without) = &without {
        warnings.push(without.warning.clone());
    }
    warnings.extend(left_out);
    // Those of the bodies came first, whatever their representations.
    assumed.sort_by_key(|a: &AssumedUnits| a.representation);
    let mut numbers: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for b in bodies.iter().chain(&layers).chain(&construction) {
        numbers.entry(b.entity).or_default().push(b.number);
    }
    // One list for every use of an entity: a file may use one of many shells in many parts.
    let numbers: BTreeMap<u64, Arc<[usize]>> = numbers
        .into_iter()
        .map(|(entity, numbers)| (entity, numbers.into()))
        .collect();
    for item in &mut tree.construction {
        if let Some(numbers) = numbers.get(&item.entity) {
            item.numbers = Arc::clone(numbers);
        }
    }
    let (left_out, managed) = external::fill(ex, products, &related, &mut tree.parts);
    warnings.extend(left_out);
    if holders.short() {
        warnings.push(ImportWarning::FacesNotCompared {
            limit: tessellated::MAX_LOOK_UPS,
        });
    }
    if bodies.is_empty() && !skips_a_part {
        warnings.push(if meshes.is_empty() {
            ImportWarning::NoBodies
        } else {
            ImportWarning::OnlyMeshes {
                meshes: meshes.len(),
            }
        });
    }
    let placed = tree.placed_construction.iter().map(|p| p.body);
    let sketched: BTreeSet<u64> = construction
        .iter()
        .map(|b| b.entity)
        .chain(placed)
        .collect();
    if !sketched.is_empty() {
        let bodies = sketched.len();
        warnings.push(ImportWarning::ConstructionBodies { bodies });
    }
    // A set of curves that is placed nowhere, or holds what is not read, is reported, though its
    // curves are made.
    let placed = tree.curves.iter().map(|c| c.entity);
    let not_read = skipped.iter().map(|s| s.entity);
    let not_read = not_read.filter(|set| set_by.contains_key(set));
    let sets_used: BTreeSet<u64> = placed.chain(not_read).collect();
    let all_read = |set: &u64| curves::is_all_read(ex, *set);
    listed.extend(sets_used.into_iter().filter(all_read));
    // A tessellated item is used where it is a mesh of the read, not by being listed. The
    // mapped items that lead to one of the others are used, but not all they lead to.
    let items = tree.construction.iter();
    for i in items.filter(|i| i.kind != ConstructionKind::Tessellated) {
        listed.insert(i.entity);
        mapped.extend(i.mapped_by.iter().copied());
    }
    let read = bodies.iter().chain(&layers).chain(&construction);
    // Protocol declarations do not change the geometry read. Report a local
    // surface outside the declared edition once, with its first face, and a curve once.
    if declared.protocol == protocol::Protocol::Ap242(Some(protocol::Ap242Edition::First)) {
        let faces = read.clone().flat_map(|b| &b.shells).flat_map(|s| &s.faces);
        let mut local = faces.filter_map(|f| {
            let surface = crate::geom::refined::surface_below(ex, f.surface)?;
            let face = f.entity;
            Some(ImportWarning::LocalSplineInFirstEdition { face, surface })
        });
        warnings.extend(local.next());
        let all = ex.in_id_order();
        let first = all
            .iter()
            .find(|(_, e)| crate::geom::refined::is_local_curve(e));
        let first = first.map(|(id, _)| id);
        warnings.extend(first.map(|curve| ImportWarning::LocalCurveInFirstEdition { curve }));
    }
    let read = read.map(|b| b.entity);
    let files = tree.parts.iter().flat_map(|p| &p.external_files);
    let mut taken = unused::Taken {
        bodies: read.chain(skipped.iter().map(|s| s.entity)).collect(),
        files: files.map(|f| f.document).chain(managed).collect(),
        meshes: tessellated::parts(ex, &meshes),
        layers: without.map_or_default(|w| w.taken),
        listed,
        mapped,
        looks,
    };
    taken.meshes.extend(marks);
    warnings.extend(unused::warnings(ex, &taken));
    let read = Imported {
        bodies,
        layers,
        construction,
        curves,
        products: tree,
        meshes,
        skipped,
        report: ImportReport {
            declared,
            warnings,
            assumed,
            raised: Vec::new(),
        },
        places,
    };
    Ok(Whole {
        read,
        holding,
        taken,
        structure: whole,
        past,
    })
}

/// Numbers the bodies in all of `lists` by the turn in which they came to be read
/// ([`complete::turn`]), and puts each list in the order of the numbers, so that those of earlier
/// turns keep theirs. `turns` has the entities whose turn is not the first, `unused` the entities
/// and numbers of bodies left out that 0.8.0 read: they are counted in their turn, and no other
/// gets their numbers.
///
/// Gives the first number past them all but the bodies of several types, and the trees that 0.8.0
/// refused for one ([`SEVERAL_TYPES`]). From there it numbered the shells of models whose shells touch
/// ([`skeleton::touching`]), which only the import tells: those bodies come after as many numbers as
/// that can take.
fn number_by_turn(
    mut lists: [&mut Vec<ImportedBody>; 3],
    turns: &BTreeMap<u64, u8>,
    mut unused: Vec<(u64, usize)>,
) -> usize {
    if turns.is_empty() {
        return lists.iter().map(|l| l.len()).sum::<usize>() + unused.len();
    }
    let several = |id: &u64| turns.get(id) == Some(&SEVERAL_TYPES);
    let (mut past, mut shells) = (unused.len(), 0);
    for b in lists.iter().flat_map(|l| l.iter()) {
        if !several(&b.entity) {
            past += 1;
            if skeleton::closed_together(b) {
                shells += b.shells.len() - 1;
            }
        }
    }
    let read = lists.iter_mut().flat_map(|l| l.iter_mut());
    let read = read.map(|b| (b.entity, &mut b.number));
    let left_out = unused.iter_mut().map(|(id, number)| (*id, number));
    let mut all: Vec<(u64, &mut usize)> = read.chain(left_out).collect();
    all.sort_by_key(|(id, number)| (turns.get(id).copied().unwrap_or_default(), **number));
    for (at, (_, number)) in all.into_iter().enumerate() {
        *number = if at < past { at } else { at + shells };
    }
    for list in lists {
        list.sort_by_key(|b| b.number);
    }
    past
}

/// Why the file is refused for the units of `context`, that of the representation
/// `representation` or, with none, of the file's unlisted topology.
fn refused(representation: Option<u64>, context: Option<u64>, fault: UnitsFault) -> StepError {
    match fault {
        UnitsFault::Missing(missing) => match (representation, context) {
            (Some(representation), _) => StepError::NoUnits {
                representation,
                missing,
            },
            (None, Some(context)) => StepError::UnlistedNoUnits { context, missing },
            (None, None) => StepError::UnlistedContext {
                contexts: Vec::new(),
            },
        },
        // Only a context names units, so only one can name two: it is that context.
        UnitsFault::Conflicting(which) => StepError::ConflictingUnits {
            context: context.or(representation).unwrap_or_default(),
            which,
        },
    }
}

/// What a context says of its units, with what of it does not read, or their fault.
type Noted = Result<(Resolved, Rc<units::Unreadable>), UnitsFault>;

/// Whose a body is.
#[derive(Clone, Copy)]
enum Of {
    Part,
    Layer,
    Construction,
}

/// The warning that `unit` of `representation`'s context, a unit of `kind`, cannot be read:
/// `size` is the one `assumed` for it, else that of another unit the context names.
const fn unreadable_unit(
    representation: Option<u64>,
    unit: u64,
    kind: UnitKind,
    size: f64,
    assumed: bool,
) -> ImportWarning {
    if assumed {
        ImportWarning::UnreadableUnit {
            representation,
            unit,
            kind,
            size,
        }
    } else {
        ImportWarning::IgnoredUnit {
            representation,
            unit,
            kind,
            size,
        }
    }
}

/// Whether any representation entity of the file, reached by a product or not, lists a body or
/// a tessellated item (the pin's `rd.reps`, every representation, with `is_solid_item` or
/// `tessellated::is_item` items).
fn any_representation_lists_a_body(ex: &Exchange) -> bool {
    ex.instances().any(|(_, e)| {
        product::representation_params(e)
            .and_then(|p| p.get(1))
            .and_then(Param::as_list)
            .is_some_and(|items| {
                items.iter().filter_map(Param::as_ref_id).any(|i| {
                    ex.get(i).is_some_and(|ie| {
                        complete::turn_of(ie) == Some(0)
                            || (tessellated::is_item(ie) && !tessellated::is_scan(ie))
                    })
                })
            })
    })
}

/// Whether an instance is a geometric representation context of two dimensions: its last
/// attribute, after the two a simple instance inherits.
fn is_2d_context(e: &Instance) -> bool {
    let count = e
        .record("GEOMETRIC_REPRESENTATION_CONTEXT")
        .and_then(<[Param]>::last);
    count.and_then(Param::as_f64) == Some(2.0)
}

/// Whether an instance is a geometric representation context of three dimensions, or one
/// whose dimension is not a number (counted, so the read never guesses past it).
fn is_3d_context(e: &Instance) -> bool {
    e.record("GEOMETRIC_REPRESENTATION_CONTEXT")
        .is_some_and(|p| p.last().and_then(Param::as_i64).is_none_or(|d| d == 3))
}
