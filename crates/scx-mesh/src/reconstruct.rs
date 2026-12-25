// Written for solidcorex. Apache-2.0.
//! A body from a closed mesh (research 78 §3.6, task ME6): the recognised forms in order
//! (R14), each accepted by the two-sided proof against a stated [`Fit`] (R13).
//!
//! A mesh whose solids run into each other, or with a cavity that touches another shell, is first
//! taken apart ([`crate::joined`]): each solid and that cavity is made by the forms below from its
//! own triangles, and Booleans put them together, so the material the solids share counts once
//! (rows `PF8001`, `PF8084`).
//!
//! 1. [`crate::extrusion`]: the mesh as one prism of lines and arcs.
//! 2. [`crate::parts`]: the mesh cut at its planar shoulders into prisms, joined.
//! 3. [`crate::crossed`]: the mesh as the intersection of the extrusions of its matching end
//!    caps along several axes, such as a block bored on two (the pin's `crossed`).
//! 4. [`crate::revolution`]: the mesh as one solid of revolution, its profile of lines and
//!    arcs turned into planes, cylinders, cones, spheres and tori (`ME6q`).
//! 5. [`crate::mixed`]: the mesh cut along the rims of its planar faces' holes into
//!    prisms and solids of revolution, joined by Booleans (ME-mix).
//! 6. [`crate::faceted`]: planar faces through the mesh's own vertices.
//!
//! Triangles no higher than the resolution over their longest side are taken out first
//! (`needles`, row `PF7346`): every form reads the mesh without them, the proof answers for
//! the mesh given, and a [`WarningKind::FeatureRemoved`](scx_brep::op::WarningKind) says so.
//!
//! A form that is not recognised (a typed reason) passes to the next, and its reason
//! rides on the form that was; any error stops the whole. The fit is a request for the
//! proof, at least the resolution (04 Q5): it never widens a coincidence test, and the
//! faceted body's own tests stay at the resolution. One budget from `cx` is charged for
//! every form, the proofs and the triangle sources.
//!
//! The result names each face's mesh triangles ([`FaceSource`]): the faceted body's are
//! the triangles it was built from; a fitted body's are each triangle's best face by
//! normal and distance (see `sources`).

use scx_brep::op::{Cx, Outcome, Warning, WarningKind};
use scx_brep::{Brep, Changes, Entity, RegionId};
use scx_make::Span;
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use std::borrow::Cow;

use crate::crossed::{NotCrossed, crossed_on};
use crate::distance::{Fit, Proof, Short};
use crate::error::{MeshError, MeshRefusal};
use crate::extrusion::{NotExtrusion, Recognised, extrusion_on};
use crate::faceted::{FaceSource, faceted_on};
use crate::joined::{apart, put_together};
use crate::mesh::TriMesh;
use crate::mixed::{Assembly, NotMixed, mixed_on};
use crate::needles::threaded;
use crate::parts::{Cut, MAX_TRIANGLES, NotParts, Piece, parts_on};
use crate::revolution::{NotRevolution, revolution_on};
use crate::sources::sources;

/// A body reconstructed from a mesh.
#[derive(Debug, Clone)]
pub struct Reconstructed {
    /// The body.
    pub body: Brep,
    /// The form recognised, with why each earlier form was not.
    pub form: Form,
    /// Each face of `body`, in face id order, with the mesh triangles it stands for; every
    /// triangle is in exactly one face's list. In a [`Form::Joined`] body a triangle that no face
    /// is made from, where parts of the mesh touch or cover each other, is in the list of the
    /// nearest.
    pub faces: Vec<FaceSource>,
    /// The two-sided proof against the mesh: [`Proof::Proven`] within the fit, or
    /// [`Proof::Unproven`], stating no deviation; always the second for [`Form::Joined`], whose
    /// parts each carry their own.
    pub proof: Proof,
    /// What the form's joins said ([`Parted::warnings`](crate::Parted) for shoulder parts,
    /// row `PF4223`), and the fins the mesh's weld took out ([`WarningKind::FinsRemoved`]).
    pub warnings: Vec<Warning>,
}

impl Outcome for Reconstructed {
    fn body(&self) -> &Brep {
        &self.body
    }

    /// Made from nothing: every entity new ([`Changes::made`]).
    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Owned(Changes::made(&self.body))
    }

    /// What the form's joins said ([`Reconstructed::warnings`]) and the body's own Sampled
    /// and Decided records ([`marked`](scx_brep::op::marked)), read when asked.
    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Owned(scx_brep::op::marked(self.warnings.clone(), &self.body))
    }

    fn into_body(self) -> Brep {
        self.body
    }
}

/// The form a mesh was recognised as (R14's order), with the reasons the earlier forms
/// were not.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum Form {
    /// One prism of lines and arcs.
    Extrusion {
        /// The profile's plane: the regions lie in its `x, y` plane, the prism along z.
        frame: Frame,
        /// The cap heights along the frame's z axis.
        span: Span,
    },
    /// Prisms cut at planar shoulders and joined.
    Parts {
        /// The pieces, in the order cut.
        pieces: Vec<Piece>,
        /// The cuts, depth first.
        cuts: Vec<Cut>,
        /// Why the whole was not one prism.
        extrusion: NotExtrusion,
    },
    /// The intersection of extrusions along several axes, each of matching end caps.
    Crossed {
        /// How many extrusions were intersected.
        axes: usize,
        /// Why the whole was not one prism.
        extrusion: NotExtrusion,
        /// Why it was not shoulder parts.
        parts: NotParts,
    },
    /// One solid of revolution: planes, cylinders, cones, spheres and tori.
    Revolution {
        /// The profile's frame: the axis is its y axis through its origin, the profile
        /// lies in its `x, y` plane (`x` the radius, `y` the height).
        frame: Frame,
        /// Why the whole was not one prism.
        extrusion: NotExtrusion,
        /// Why it was not shoulder parts.
        parts: NotParts,
        /// Why it was not an intersection of extrusions.
        crossed: NotCrossed,
    },
    /// Pieces cut along the holes of planar faces, each a prism or a solid of revolution,
    /// joined by Booleans.
    Mixed {
        /// The pieces and how they were joined.
        assembly: Assembly,
        /// Why the whole was not one prism.
        extrusion: NotExtrusion,
        /// Why it was not shoulder parts.
        parts: NotParts,
        /// Why it was not an intersection of extrusions.
        crossed: NotCrossed,
        /// Why it was not one solid of revolution.
        revolution: NotRevolution,
    },
    /// Parts of the mesh, each made on its own and put together by Booleans.
    Joined {
        /// The solids, by their least triangle.
        solids: Vec<Part>,
        /// The cavities taken out of them, by the solid they are in.
        cavities: Vec<Part>,
    },
    /// Planar faces through the mesh's own vertices.
    Faceted {
        /// Why the whole was not one prism.
        extrusion: NotExtrusion,
        /// Why it was not shoulder parts.
        parts: NotParts,
        /// Why it was not an intersection of extrusions.
        crossed: NotCrossed,
        /// Why it was not one solid of revolution.
        revolution: NotRevolution,
        /// Why it was not a mixed body.
        mixed: NotMixed,
    },
}

/// One part of a [`Form::Joined`] body, before the Booleans.
#[derive(Debug, Clone)]
pub struct Part {
    /// The form it was recognised as.
    pub form: Form,
    /// The two-sided proof of it against its own triangles.
    pub proof: Proof,
}

impl Form {
    /// Whether the body kept the mesh's facets: [`Form::Faceted`], or a part of a
    /// [`Form::Joined`] body that did.
    #[must_use]
    pub fn keeps_facets(&self) -> bool {
        match self {
            Self::Faceted { .. } => true,
            Self::Joined { solids, cavities } => {
                solids.iter().chain(cavities).any(|p| p.form.keeps_facets())
            }
            _ => false,
        }
    }
}

/// The body of a closed `mesh` within `fit`: the first of extrusion, shoulder parts, a
/// solid of revolution, a mixed body and the faceted body that is recognised and proven (see the
/// module).
///
/// # Errors
///
/// - [`MeshRefusal::DeviationBelowResolution`]: the fit's deviation is not finite or is
///   below the document's resolution (R13).
/// - [`MeshRefusal::Empty`]: no triangles; the mesh's own refusals when it is not closed.
/// - [`MeshRefusal::OnlyNeedles`]: every triangle a needle, and the mesh no thicker than the
///   resolution.
/// - [`MeshRefusal::TooManyTriangles`]: more than [`MAX_TRIANGLES`] (the shoulder search's
///   bound, refused rather than skipped so the order of forms holds for every mesh).
/// - [`crate::MeshDefect::FitExceeded`]: no form, the faceted body last, is within the fit.
/// - [`MeshError::Exhausted`], [`MeshError::Stopped`], and the errors of the forms' own
///   construction and union.
pub fn reconstruct(mesh: &TriMesh, fit: Fit, cx: &mut Cx<'_>) -> Result<Reconstructed, MeshError> {
    let mut budget = cx.budget();
    reconstruct_with_budget(mesh, fit, cx, &mut budget)
}

/// As [`reconstruct`], with a caller-owned budget to share across recognition,
/// fitting and the operations before and after reconstruction.
///
/// # Errors
///
/// The same as [`reconstruct`].
pub fn reconstruct_with_budget(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Reconstructed, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    if !(deviation.is_finite() && deviation >= zone) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    mesh.check_closed()?;
    let triangles = mesh.triangles().len();
    if triangles == 0 {
        return Err(MeshError::Refused(MeshRefusal::Empty));
    }
    if triangles > MAX_TRIANGLES {
        return Err(MeshError::Refused(MeshRefusal::TooManyTriangles {
            triangles,
        }));
    }
    let Some(clean) = threaded(mesh, zone, budget, cx.stop)? else {
        let mut made = whole(mesh, &[], fit, cx, budget)?;
        made.warnings.extend(fins_removed(mesh));
        return Ok(made);
    };
    let mut made = whole(
        &clean.mesh,
        &clean.turned,
        clean.fit(fit, zone),
        cx,
        budget,
    )?;
    made.warnings.extend(fins_removed(mesh));
    made.proof = clean.proof(made.proof, fit);
    let (body, warning) = clean.noted(made.body, *cx.doc)?;
    made.body = body;
    made.warnings.extend(warning);
    Ok(made)
}

/// That the weld of `mesh` took fins out ([`TriMesh::fins`]).
fn fins_removed(mesh: &TriMesh) -> Option<Warning> {
    let pairs = mesh.fins().len();
    (pairs > 0).then_some(Warning {
        entity: Entity::Region(RegionId::OUTSIDE),
        kind: WarningKind::FinsRemoved { pairs },
    })
}

/// [`reconstruct`] of a closed mesh with no needles and a checked fit, charged to `budget`; the
/// triangles `turned` for a needle are seeds last ([`faceted_on`]).
fn whole(
    mesh: &TriMesh,
    turned: &[u32],
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Reconstructed, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let Some(solids) = apart(mesh, turned, zone, budget, cx.stop)? else {
        return recognised(mesh, turned, fit, cx, budget);
    };
    let mut warnings = Vec::new();
    let joined = put_together(&solids, cx, budget, |mesh, turned, cx, budget| {
        let made = recognised(mesh, turned, fit, cx, budget)?;
        warnings.extend(made.warnings);
        let (form, proof) = (made.form, made.proof);
        Ok((made.body, Part { form, proof }))
    })?;
    warnings.extend(joined.warnings);
    let faces = sources(mesh, &joined.body, fit.deviation.mm(), budget, cx.stop)?;
    Ok(Reconstructed {
        body: joined.body,
        form: Form::Joined {
            solids: joined.solids,
            cavities: joined.cavities,
        },
        faces,
        proof: Proof::Unproven { why: Short::Joined },
        warnings,
    })
}

/// [`whole`] of one part: the forms in order.
fn recognised(
    mesh: &TriMesh,
    turned: &[u32],
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Reconstructed, MeshError> {
    let deviation = fit.deviation.mm();
    let extrusion = match extrusion_on(mesh, fit, cx, budget)? {
        Recognised::Found(e) => {
            let faces = sources(mesh, &e.made.body, deviation, budget, cx.stop)?;
            return Ok(Reconstructed {
                body: e.made.body,
                form: Form::Extrusion {
                    frame: e.frame,
                    span: e.span,
                },
                faces,
                proof: e.proof,
                warnings: Vec::new(),
            });
        }
        Recognised::NotRecognised { why } => why,
    };
    let parts = match parts_on(mesh, fit, cx, budget)? {
        Recognised::Found(p) => {
            let faces = sources(mesh, &p.body, deviation, budget, cx.stop)?;
            return Ok(Reconstructed {
                body: p.body,
                form: Form::Parts {
                    pieces: p.pieces,
                    cuts: p.cuts,
                    extrusion,
                },
                faces,
                proof: p.proof,
                warnings: p.warnings,
            });
        }
        Recognised::NotRecognised { why } => why,
    };
    let crossed = match crossed_on(mesh, fit, cx, budget)? {
        Recognised::Found(c) => {
            let faces = sources(mesh, &c.body, deviation, budget, cx.stop)?;
            return Ok(Reconstructed {
                body: c.body,
                form: Form::Crossed {
                    axes: c.axes,
                    extrusion,
                    parts,
                },
                faces,
                proof: c.proof,
                warnings: Vec::new(),
            });
        }
        Recognised::NotRecognised { why } => why,
    };
    let revolution = match revolution_on(mesh, fit, cx, budget)? {
        Recognised::Found(v) => {
            let faces = sources(mesh, &v.made.body, deviation, budget, cx.stop)?;
            return Ok(Reconstructed {
                body: v.made.body,
                form: Form::Revolution {
                    frame: v.frame,
                    extrusion,
                    parts,
                    crossed,
                },
                faces,
                proof: v.proof,
                warnings: Vec::new(),
            });
        }
        Recognised::NotRecognised { why } => why,
    };
    let mixed = match mixed_on(mesh, fit, cx, budget)? {
        Recognised::Found(m) => {
            let faces = sources(mesh, &m.body, deviation, budget, cx.stop)?;
            return Ok(Reconstructed {
                body: m.body,
                form: Form::Mixed {
                    assembly: m.assembly,
                    extrusion,
                    parts,
                    crossed,
                    revolution,
                },
                faces,
                proof: m.proof,
                warnings: Vec::new(),
            });
        }
        Recognised::NotRecognised { why } => why,
    };
    let f = faceted_on(mesh, turned, fit, cx, budget)?;
    Ok(Reconstructed {
        body: f.made.body,
        form: Form::Faceted {
            extrusion,
            parts,
            crossed,
            revolution,
            mixed,
        },
        faces: f.made.faces.faces,
        proof: f.proof,
        warnings: Vec::new(),
    })
}
