// Written for solidcorex.
//! The read: units, uncertainty and the entity plan of every body, with no geometry yet.

use std::collections::BTreeSet;

use scx_p21::product::{self, ItemKind};
use scx_p21::units::{UnitKind, Units};
use scx_p21::{Exchange, Instance, Param, protocol};

use crate::error::StepError;
use crate::products::{self, Lengths, ProductTree};
use crate::report::{AssumedUnits, ImportReport, ImportWarning, SkipReason, Skipped};
use crate::skeleton::{self, ShellPlan};
use crate::tessellated;
use crate::units::{self, Resolved, UnitsFault};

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
    /// How to fit missing trims on an open spline patch. Applies to
    /// [`crate::build_body`] and [`crate::import`] without gap closing.
    pub trim_fit: TrimFit,
}

/// The fitting policy for trims generated while importing a solid.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum TrimFit {
    /// The ordinary pcurve writer.
    #[default]
    Standard,
    /// For files without supplied pcurves, try fitting a single loop inside
    /// its open spline patch. Keep the writer's result unless all replacements
    /// preserve the endpoints and loop orientation and are certified against
    /// their 3-D edges over the whole interval.
    InsidePatch,
}

/// What a `SHELL_BASED_SURFACE_MODEL` whose shells are all `CLOSED_SHELL`s is read as, where
/// they close.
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
    /// The solid each shell encloses. The default.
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
    /// These options, assuming `units` where a context names none.
    #[must_use]
    pub const fn assuming_units(mut self, units: Units) -> Self {
        self.assume_units = Some(units);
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
    /// `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`.
    Solid,
    /// `SHELL_BASED_SURFACE_MODEL`.
    Sheet,
}

/// One body of the file: what SP2 to SP4 turn into a `Brep`.
#[derive(Clone, Debug, PartialEq)]
pub struct ImportedBody {
    /// The body's entity id. The bodies of one surface model read as several (its closed
    /// shells beside open ones, row PF3095) all carry the model's.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// Solid or sheet, as the file states it: a surface model's shells may still close, and
    /// its build then gives material ([`ShellRole::Model`](crate::ShellRole), [`Built::kind`](crate::Built)).
    pub kind: SolidOrSheet,
    /// The first representation (entity id, in id order) that lists it; `None` for a body of
    /// the file's unlisted topology (a file whose topology no representation lists, read in
    /// its one geometric representation context).
    pub representation: Option<u64>,
    /// The units and uncertainty of that representation's context.
    pub context: Resolved,
    /// Its shells: a solid's outer shell first, then its voids.
    pub shells: Vec<ShellPlan>,
    /// How tight its build proves its gaps: the read's [`ReadOptions::proved_to`].
    pub proved_to: ProvedTo,
}

/// The result of a read.
///
/// SP2 adds each body's `Brep` and its findings to [`ImportedBody`]; the rest is as built here.
#[derive(Clone, Debug, PartialEq)]
pub struct Imported {
    /// The bodies, in representation then item order.
    pub bodies: Vec<ImportedBody>,
    /// The file's parts, the assembly expanded into instances, and every body with its
    /// placement in the world frame (SP8).
    pub products: ProductTree,
    /// The bodies not in `bodies`, each with its reason.
    pub skipped: Vec<Skipped>,
    /// What else the read has to say.
    pub report: ImportReport,
}

/// Read the solids and sheets of an exchange.
///
/// A file whose representation context names no length unit or plane angle unit is refused
/// unless [`ReadOptions::assume_units`] supplies them; the units used are in
/// [`ImportedBody::context`], and an assumption is in [`ImportReport::assumed`]. A body whose
/// entities are not what its kind needs is skipped with its reason; the rest are read.
pub fn read(ex: &Exchange, opts: &ReadOptions) -> Result<Imported, StepError> {
    if opts.assume_units.is_some_and(|u| !units::assumable(u)) {
        return Err(StepError::BadAssumedUnits);
    }
    let declared = protocol::of_exchange(ex);
    let products = product::read_assuming(ex, opts.assume_units)?;
    let mut bodies = Vec::new();
    let mut skipped = Vec::new();
    let mut warnings: Vec<ImportWarning> = declared
        .doubt
        .iter()
        .cloned()
        .map(ImportWarning::Protocol)
        .collect();
    let mut assumed = Vec::new();
    let mut seen = BTreeSet::new();
    let mut resolve = |representation: Option<u64>, ctx: Option<u64>| {
        let found = units::resolve_noting(ex, ctx, opts.assume_units);
        let (context, unreadable) = found.map_err(|f| match f {
            UnitsFault::Missing(missing) => match representation {
                Some(representation) => StepError::NoUnits {
                    representation,
                    missing,
                },
                None => match ctx {
                    Some(context) => StepError::UnlistedNoUnits { context, missing },
                    None => StepError::UnlistedContext {
                        contexts: Vec::new(),
                    },
                },
            },
            // Only a context names units, so only one can name two: `ctx` is that context.
            UnitsFault::Conflicting(which) => StepError::ConflictingUnits {
                context: ctx.or(representation).unwrap_or_default(),
                which,
            },
        })?;
        if context.assumed.any() {
            assumed.push(AssumedUnits {
                representation,
                units: context.units,
                which: context.assumed,
            });
        }
        if context.several_uncertainties {
            warnings.push(ImportWarning::SeveralUncertainties { representation });
        }
        for (kind, unit) in unreadable.units {
            let (size, assumed) = match kind {
                UnitKind::Angle => (context.units.ang, context.assumed.angle),
                _ => (context.units.len, context.assumed.length),
            };
            warnings.push(if assumed {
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
            });
        }
        for measure in unreadable.uncertainties {
            warnings.push(ImportWarning::IgnoredUncertainty {
                representation,
                measure,
            });
        }
        if let Some(unit) = context.unknown_prefix {
            let prefix = ex
                .get(unit)
                .and_then(|e| e.record("SI_UNIT"))
                .and_then(<[Param]>::first)
                .and_then(Param::as_enum)
                .map(str::to_owned);
            warnings.push(ImportWarning::UnknownPrefix {
                representation,
                unit,
                prefix,
                mm: context.units.len,
            });
        }
        Ok::<_, StepError>(context)
    };
    // One body's plan into `bodies` (a surface model's closed shells beside open ones each a
    // body of its own, [`skeleton::pieces`], every piece under the model's entity, name and
    // place), or its fault into `skipped`.
    let mut plan =
        |entity: u64, name: &str, representation: Option<u64>, context: Resolved, planned| {
            match planned {
                Ok(p) => {
                    for (kind, shells) in skeleton::pieces(p) {
                        bodies.push(ImportedBody {
                            entity,
                            name: name.to_owned(),
                            kind,
                            representation,
                            context,
                            shells,
                            proved_to: opts.proved_to,
                        });
                    }
                }
                Err(e) => skipped.push(Skipped {
                    entity,
                    why: SkipReason::Malformed(Box::new(e)),
                }),
            }
        };
    // Whether a representation the products reach lists something read as a body: a body,
    // or a tessellated item (read by `tessellated`). Only a file whose representations list
    // none is read from its unlisted topology (below).
    let mut lists_any = false;
    for rep in &products.representations {
        lists_any |= rep.items.iter().any(|i| match &i.kind {
            ItemKind::Body(_) => true,
            ItemKind::Other(name) => tessellated::is_name(name),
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
        if listed.is_empty() {
            continue;
        }
        let context = resolve(Some(rep.entity), rep.context)?;
        for (item, kind) in listed {
            let planned = skeleton::body(ex, item.entity, kind, opts.closed_models);
            plan(item.entity, &item.name, Some(rep.entity), context, planned);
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
            let context = resolve(None, contexts.first().copied())?;
            for (id, kind) in roots {
                let name = ex
                    .get(id)
                    .and_then(|e| e.params().first())
                    .and_then(Param::as_str)
                    .unwrap_or_default()
                    .to_owned();
                let planned = skeleton::unlisted_body(ex, id, kind, opts.closed_models);
                plan(id, &name, None, context, planned);
            }
        }
    }
    let lengths: Lengths = products
        .representations
        .iter()
        .filter(|r| r.items.iter().any(|i| matches!(i.kind, ItemKind::Body(_))))
        .map(|r| {
            let len = units::resolve(ex, r.context, opts.assume_units).map(|c| c.units.len);
            (r.entity, len)
        })
        .collect();
    let (products, left_out) = products::tree(&products, &lengths)?;
    warnings.extend(left_out);
    if bodies.is_empty() && skipped.is_empty() {
        warnings.push(ImportWarning::NoBodies);
    }
    Ok(Imported {
        bodies,
        products,
        skipped,
        report: ImportReport {
            declared,
            warnings,
            assumed,
            raised: Vec::new(),
        },
    })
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
                        product::body_kind(ie.name()).is_some() || tessellated::is_item(ie)
                    })
                })
            })
    })
}

/// Whether an instance is a geometric representation context of three dimensions, or one
/// whose dimension is not a number (counted, so the read never guesses past it).
fn is_3d_context(e: &Instance) -> bool {
    e.record("GEOMETRIC_REPRESENTATION_CONTEXT")
        .is_some_and(|p| p.last().and_then(Param::as_i64).is_none_or(|d| d == 3))
}
