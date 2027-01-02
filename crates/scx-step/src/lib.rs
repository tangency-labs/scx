// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6, §19, §29).
//! STEP import and export of solids and sheets, on [`scx_p21`].
//!
//! The read (task SP1) decides everything before geometry; the analytic build (task SP2,
//! [`build`] and [`import`]) makes each body from its plan.
//!
//! - **Units** ([`units`]) are the file's. A representation context that names no length unit
//!   or no plane angle unit is refused ([`StepError::NoUnits`]) unless the caller assumes them
//!   with [`ReadOptions::assuming_units`], and the assumption is recorded in the
//!   [`ImportReport`]. Nothing defaults to millimetres.
//! - **Uncertainty** is the representation context's own `UNCERTAINTY_MEASURE_WITH_UNIT`
//!   ([`Uncertainty`]); with none it is [`Uncertainty::Absent`], which SP2 resolves to the
//!   document's resolution. It is never taken from another context or from "the last measure
//!   in the file".
//! - **[`Imported`]** is the result: one [`ImportedBody`] per solid or sheet, the file's
//!   product structure, the bodies skipped with their reason, and the report.
//! - **[`StepError`]** is typed; every cause has a kind and a stable name.
//! - **The entity plan** ([`ShellPlan`], [`FacePlan`]) is the skeleton of a body: its shells
//!   and their faces as entity ids, with the surface kind the file names. SP2 to SP4 fill it
//!   with geometry and topology.
//!
//! - **The product tree** ([`ProductTree`]) is the file's assembly expanded into placed
//!   instances: every use of a part ([`Instance`]) and every body with the map that places it in
//!   the world frame ([`PlacedBody`], [`World`]). A placement the file does not give, or gives
//!   unusably, is [`World::Unplaced`] with its cause; nothing is placed by guess.
//!
//! - **Composite parts** ([`composite`]): the laminate tables of a part made of layers, with
//!   their plies, cores, materials and fibre directions. The layers are no parts of the tree,
//!   and their bodies a list of their own ([`Imported::layers`]); every body keeps the number it
//!   had among all ([`Imported::numbered`]).
//! - **User attributes** ([`attributes`]) are what a writer added to a part, an occurrence, its
//!   geometry or its PMI under a name of its own, typed and with their units. Each
//!   `GENERAL_PROPERTY_ASSOCIATION` that is not returned is listed with its reason. A property
//!   without one is taken only where it is named, on a part, with one text, and is not listed
//!   where it is not.
//!
//! - **Construction geometry** ([`ProductTree::construction`]) is a list of its own for each
//!   part: the surfaces, curves, points and axes a file keeps beside a part's shape, each with
//!   its entity id and its placement ([`ConstructionItem`]). None of it is a body. One that was
//!   read as a body before keeps the number it had, and so do the bodies after it
//!   ([`Imported::numbered`]).
//!
//! - **Free curves** ([`curves`]) are the curves and points a part's shape lists beside its
//!   bodies or without any, as wireframe files do: each set with its part, its placement, its
//!   name and its colour ([`ProductTree::curves`], [`Import::curves`]).
//!
//! - **The build** ([`build`], [`import`]) makes a [`Built`] body of planes, quadrics and tori
//!   bounded by lines and conics: draft, then each enclosed gap past the file's uncertainty
//!   raised and recorded ([`Raise`]), exact pcurves, parity and the certified volume sign,
//!   and the import check. Every other kind is a typed [`BuildError::Pending`] ([`Waits`]).
//!   Each body is built once; the product tree places it. A B-spline surface (or a cone or
//!   torus written with sizes the kinds refuse) that is a plane, cylinder, cone, sphere or
//!   torus within the body's allowance is built as that quadric, and the proved deviation is
//!   recorded ([`Recognition`], [`Note::Recognized`]); one that is not stays pending.
//!
//! - **Local splines**, surfaces and curves (AP242 editions 2–4), are read for every degree of an
//!   ordinary spline, which may be another one in u than in v: under a face or an edge, as a free curve
//!   and round a swept area, by themselves or trimmed, offset, copied or swept.
//!   The build expands the terms by exact knot insertion on the same parameters, with positive
//!   weights and exact unity of the scaled basis. All five kinds that the schema names (locally
//!   refined, hierarchical, and the three of T-splines) have the same terms and are read by this
//!   rule; what else a kind promises is not checked. The domain may be inside the knots. One that is
//!   marked closed is read as it is written: the schema has no functions that run over the seam. It
//!   reports loss of the local basis ([surfaces](Note::LocalRefinementLost),
//!   [curves](Note::CurveRefinementLost)) before recognition, with a bound on what rounding the
//!   points and weights moves the patch or curve itself, or a copy of it, but not what is offset
//!   from it.
//!   The grid is limited to 4096 nodes, with 65,536 node-term pairs for a surface and 1,048,576 for a
//!   curve. What long numbers and high degrees cost beyond that is limited too, so that a valid
//!   spline within the grid's limit can still be refused for its size
//!   ([`LocalSplineFault::Size`]): one of 850 functions of degree 31 that each skip every other
//!   knot is. An instance may be simple or complex; in a complex one every component is checked. A
//!   free surface counts in the unused surface report.
//!   Refusals ([surfaces](BuildError::LocalSpline), [curves](BuildError::LocalCurve)) name the form
//!   and what is on it. Functions of more than one degree along an axis are refused. Curves in the
//!   parameters of a surface or in a drawing's plane, those a disc is swept along, and volumes remain
//!   unread.
//!
//! - **The finishing step** ([`assemble`]) is the build's second half with nothing of the file
//!   in it: shared topology over made geometry, gaps, pcurves, orientation. The build feeds it
//!   from the file's entities; `scx-cadir` feeds it from its neutral model (86 §9 Q7).
//!
//! - **External files** ([`external`]) are the files a part of the structure is defined by
//!   elsewhere, as text: the kernel opens none of them.
//!   [`external::join`] puts files the caller has read into one assembly, and
//!   [`write::write_files`] writes an assembly that way.
//! - **Persistent identifiers** ([`ids`]): the UUIDs an edition 4 file puts on its products,
//!   versions, faces, edges and PMI records, and the relationships between them. The kernel
//!   carries them and makes none.
//! - **Unused records** ([`nets`]): what the file holds and the import report only counts
//!   ([`ImportWarning::Unused`]), as records that a caller can keep and write back, each net of
//!   them tied to the parts, faces and PMI it is about. They are not interpreted.
//! - **Meshes** ([`tessellated`]) are read apart from the bodies: a file's tessellated solids,
//!   shells, faces, surface, curve and point sets are [`Import::meshes`], each with the exact
//!   geometry it stands for where the file ties them, and are placed by the product tree
//!   ([`PlacedMesh`]). A mesh is never made a body.
//! - **Alternative shapes** of a part ([`PartShape`]), such as a coarser `LOD_1`, are kept
//!   apart from its main shape: [`ProductTree::placed`] has the main shape's bodies only.
//!
//! The build records accuracy raises separately from the edge changes made by
//! gap closing and accepted heals ([`Built::edge_repairs`]). Raises to enclosed gaps are recorded
//! ([`ImportReport::raised`]); gap closing is `scx-stitch`'s and is requested with
//! [`ReadOptions::closing_gaps`] ([`build_closing_gaps`]): a body the file's topology leaves
//! open is built a sheet per face and sewn within the file's allowance. A solid left open
//! gives [`BuildError::Stitch`]. Faces of a surface model of several shells that close then are a
//! solid, and the others stay a sheet with its open edges. A body that closes without stitching is
//! built exactly as without the option.
//!
//! - **Proof accuracy** ([`ProvedTo`], [`ReadOptions::proving_to`]): how tight the build
//!   proves each edge's gap to its faces. [`ProvedTo::Document`] (the default) proves every
//!   gap past the document's zone to within half the zone; [`ProvedTo::Source`] decides each
//!   gap against the file's stated uncertainty (a quarter of the body's smallest feature where
//!   that is under twice it, as the pin) and records the bound that decision reached, for
//!   less search on files that state a coarse one. Both record a proved bound of every gap
//!   past the zone as the edge's accuracy; only how tight that bound is changes.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]
pub mod assemble;
pub mod attributes;
mod build;
pub mod callouts;
pub mod carriers;
mod complete;
pub mod composite;
mod construction;
pub mod curves;
mod error;
pub mod external;
mod geom;
#[cfg(test)]
mod geom_truth;
mod heal;
pub mod ids;
mod import;
pub mod material;
pub mod nets;
mod places;
pub mod pmi;
pub mod presentation;
mod products;
mod read;
mod repair;
mod report;
mod shapes;
mod skeleton;
mod solids;
pub mod tessellated;
mod turned;
pub mod units;
mod unused;
pub mod validation;
pub mod views;
pub mod write;

pub use build::{
    MAX_BOUNDS, build, build_as_surfaces, build_bodies, build_body, build_closing_gaps, import,
    import_with_executor,
};
pub use construction::{ConstructionItem, ConstructionKind, MAX_CONSTRUCTION};
pub use curves::{
    CurvePiece, CurveSet, CurveSetKind, FreeCurve, FreePoint, ImportedCurves, PlacedCurves,
};
pub use error::StepError;
pub use import::{
    Apart, AreaFault, AsSurfaces, Blocked, BuildError, Built, BuiltBodies, Curveless,
    DirectrixFault, GeomCause, HollowDoubt, Import, LocalSplineFault, Note, Recognition,
    SourceSolid, TreeFault, Unbuilt, Waits,
};
pub use places::{
    Became, BodyPlacement, BodySource, FaceOrigin, FoundFace, Made, Numbering, Occurrence, OldFace,
    SavedFace, SourceFace, Unresolved,
};
pub use products::{
    BodiesCut, DanglingItem, Instance, LackingShape, LackingUses, LeftOutUse, MAX_PLACED,
    OldPlaces, Part, PlacedBody, ProductTree, Unplaced, Use, UseFault, World,
};
pub use read::{ClosedModels, Imported, ImportedBody, ProvedTo, ReadOptions, SolidOrSheet, read};
pub use repair::{EdgeReference, EdgeRepair, RepairStage, edge_deviation};
pub use report::{
    AssumedUnits, GapKind, ImportReport, ImportWarning, MappedFault, Raise, SkipReason, Skipped,
};
pub use scx_algo::executor::Executor;
pub use shapes::PartShape;
pub use skeleton::{FacePlan, ShellPlan, ShellRole};
pub use solids::{MAX_TREE_DEPTH, MAX_TREE_NODES, MAX_TREE_WORK};
pub use tessellated::{ImportedMesh, ListedMesh, PlacedMesh};
pub use turned::{Through, Written};
pub use units::{MissingUnits, Resolved, Uncertainty};
pub use unused::MAX_UNUSED;
