// Written for solidcorex. Apache-2.0.
//! [`StitchError`]: why a stitch did not finish, by [`ErrorKind`].
//!
//! Each cause names the operand (the sheet's place in the input) and the entity, since ids
//! are per operand. No variant carries a solver status number.

use core::fmt;

use scx_brep::{
    EdgeId, Entity, FaceId, FinishCause, Operand, PcurveWriteError, TableFull, VertexId,
};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;

/// Why a stitch did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StitchError {
    /// The sheets are not ones a stitch takes.
    Refused(StitchRefusal),
    /// The sheets are valid and this method cannot answer for them yet.
    Unsupported(StitchUnsupported),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The method failed on valid sheets: a bug.
    Defect(StitchDefect),
}

/// Why the sheets were refused. Each is checkable before the call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StitchRefusal {
    /// Two vertices of one sheet lie within coincidence of each other where its own pass
    /// cannot make them one: a short edge joins them that is not squeezed away (a manifold
    /// one, a second one, one in a group of three or more: the own pass's `short`), or,
    /// after the own pass, a raised
    /// accuracy reaches another of its vertices. The sheet breaks vertex clearance (04's
    /// merged-points row, per operand as its step-4 amendment rules), and the check reports
    /// the same pair. The lower id first.
    VerticesWithinCoincidence {
        /// The sheet.
        operand: Operand,
        /// The two vertices.
        vertices: [VertexId; 2],
    },
    /// The sheet was finished under another resolution than the operation's document: it
    /// belongs to another document (one operation, one document).
    OtherDocument {
        /// The sheet.
        operand: Operand,
    },
    /// A face named to merge that the body does not hold ([`merge_faces`](crate::merge_faces)).
    NoSuchFace {
        /// The face.
        face: FaceId,
    },
    /// A join of two edges whose faces lie in different regions: one shell cannot bound
    /// both, which only a face inside a solid operand gives. Each sheet with its edge.
    RegionsMeet {
        /// The edge kept, then the edge absorbed.
        edges: [(Operand, EdgeId); 2],
    },
    /// The stitched sheets do not bound a solid ([`Want::Solid`](crate::Want::Solid)).
    NotSolid {
        /// The sheet the entity is of.
        operand: Operand,
        /// The sheet entity: an edge for [`SolidFault::Open`], [`SolidFault::Wire`],
        /// [`SolidFault::NotOrientable`] and [`SolidFault::Spine`], a vertex for
        /// [`SolidFault::LoneVertex`], a face for [`SolidFault::Sheet`] and
        /// [`SolidFault::Crossing`].
        at: Entity,
        /// Why.
        why: SolidFault,
    },
    /// A sheet set whose faces cannot be made to face one way: gathered across its edges,
    /// and again across only those whose faces' normals lie within 165 degrees of each
    /// other, it still reaches both sides of a face (the pin's `GatheredBothSides`, row
    /// PF3634): a one-sided sheet, as a Moebius band.
    GatheredBothSides {
        /// The sheet the edge is of.
        operand: Operand,
        /// The edge where the gather reached the other side.
        edge: EdgeId,
    },
}

/// Why stitched sheets do not bound a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SolidFault {
    /// An edge left with one fin (or three): the sheets do not close there.
    Open,
    /// A wire edge: no face uses it.
    Wire,
    /// A vertex no edge uses.
    LoneVertex,
    /// The faces round the edge cannot all have the material on one side: the closed
    /// sheet is one-sided (a Klein bottle's kind), or a face meets itself in one sense.
    NotOrientable,
    /// An edge the solid shares between two faces that would keep more than two once the space
    /// a sheet closes there is material: a sheet runs on past the closed space, or a partition
    /// would stand in one solid (row PF6547).
    Spine,
    /// A face with material on neither side, beside a solid: its sheet is closed with no edge
    /// left open, but is joined to no solid, and only a space closed off with a solid is made
    /// material there (row PF6547).
    Sheet,
    /// A face that crosses another, where a sheet closes off a space with a solid: a second
    /// sheet's, or a face of the solid, one the space would take the place of among them. Made
    /// material, the space would count twice or cut into the solid (row PF6547). Of sheets that
    /// close on their own, a face where two closed sets run through each other: two solids would
    /// count the overlap twice (issue 1059).
    Crossing,
}

impl SolidFault {
    /// A stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Open => "open",
            Self::Wire => "wire",
            Self::LoneVertex => "lone_vertex",
            Self::NotOrientable => "not_orientable",
            Self::Spine => "spine",
            Self::Sheet => "sheet",
            Self::Crossing => "crossing",
        }
    }
}

/// What this method does not answer yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StitchUnsupported {
    /// Two vertices of one sheet, farther apart than coincidence, joined through a chain of
    /// vertices of other sheets, where anchoring each of those to its nearest vertex of the
    /// sheet does not settle it: a vertex of the chain lies beyond coincidence of its
    /// nearest anchor, two vertices of one other sheet anchor to one vertex, or more than
    /// one sheet has two vertices in the chain (04's merged-points row, chain case). The
    /// lower id first.
    Chain {
        /// The sheet.
        operand: Operand,
        /// The two vertices.
        vertices: [VertexId; 2],
    },
    /// A join or split the edge stage proved but cannot make yet; the cause says which part
    /// waits. The sheet edge named is the one cut or kept (for a piece, the edge it came
    /// from).
    Edges {
        /// The sheet.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
        /// What waits.
        why: EdgePending,
    },
    /// A sheet given for [`Want::Solid`](crate::Want::Solid) that is already (part of) a
    /// solid: a region other than the outside, or a face with two shells, where no sheet
    /// joined to it closes a space with its faces. The stitch orients sheets; merging solids is
    /// a boolean.
    SolidOperand {
        /// The sheet.
        operand: Operand,
    },
    /// An open edge that the edge stage left undecided: a test of it straddled the coincidence
    /// where floating point could cut the search no finer. Where a budget share ended a test
    /// the stitch is [`StitchError::Exhausted`].
    Undecided {
        /// The sheet.
        operand: Operand,
        /// The sheet edge.
        edge: EdgeId,
    },
    /// The certified volume sign of a closed sheet, which says which side its material is
    /// on, waits on the volume integral; the face is the sheet face it names.
    Sign {
        /// The sheet.
        operand: Operand,
        /// The face.
        face: FaceId,
        /// What waits.
        why: SignPending,
    },
    /// Whether one closed sheet lies inside another could not be read yet.
    Nesting {
        /// The sheet of the inner closed sheet.
        operand: Operand,
        /// The inner closed sheet's least face; the lone vertex or the wire edge for one.
        at: Entity,
        /// What waits.
        why: NestingPending,
    },
    /// A body with a wire or a lone vertex given to [`sew`](crate::sew): the sheets the
    /// body is cut into hold faces only, and a wire or a lone vertex would be lost.
    Loose {
        /// The wire edge or the lone vertex.
        at: Entity,
    },
    /// A face the orientation of a result left as sheets turns over (row `PF3566`, the pin's
    /// `SmFace::SwapUV`) whose pcurve cannot follow its reversed surface yet
    /// ([`scx_brep::Draft::turn_over`]): the sheet face it stands for.
    Turn {
        /// The sheet.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// More sheets than an [`Operand`] numbers, or more entities than a body's ids hold.
    TooLarge,
    /// A preview of a rebase ([`rebase_preview`](crate::rebase_preview)) could not decide
    /// whether two faces come within the new resolution (their gap's bracket cannot be cut
    /// finer), or what lies between them; `None` when the query failed before naming a pair.
    Thin {
        /// The two faces, the lower id first.
        faces: Option<[FaceId; 2]>,
    },
}

/// The part of the edge stage a proved join or split waits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum EdgePending {
    /// The cut point on a NURBS edge: its inversion refused (a weight that is not positive).
    NurbsFoot,
    /// Two vertices of other sheets meet the edge at one parameter: the piece between
    /// them would have no length.
    SameFoot,
    /// The join would leave the edge with more than two fins, and no radial order of them is
    /// proved: two of the faces leave it alike to second order
    /// ([`FinOrderError::Tied`](scx_brep::FinOrderError::Tied)), or its curve stands still at
    /// its middle ([`FinOrderError::Still`](scx_brep::FinOrderError::Still)).
    Radial,
    /// A face of the absorbed edge has no exact pcurve of the kept edge's curve, and none was
    /// fitted within the distance the join proved.
    Fit,
    /// Two closed edges at one vertex whose start directions do not decide whether they
    /// run the same way.
    Direction,
    /// A wire edge (no face uses it) to join or cut: the stitch joins faces' edges.
    Wire,
    /// A vertex within coincidence of the edge whose nearest point is at or past an end
    /// it is not identified with: the edges' ends meet within coincidence where the
    /// vertices are farther apart, which needs the vertex merge reopened.
    NearEnd,
}

impl EdgePending {
    /// A stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::NurbsFoot => "nurbs_foot",
            Self::SameFoot => "same_foot",
            Self::Radial => "radial",
            Self::Fit => "fit",
            Self::Direction => "direction",
            Self::Wire => "wire",
            Self::NearEnd => "near_end",
        }
    }
}

/// What a closed sheet's volume sign waits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SignPending {
    /// The enclosure still held zero at its cell cap: a gap between faces as large as
    /// the volume, or a volume below the rounding. Under `Proofs::Sample`
    /// (`Owed::VolumeSign`): no ray of the pin's three met the shell cleanly.
    Undecided,
    /// A face kind with no series form for the enclosure.
    NoSeries,
    /// A loop winding round a period, which the boundary integral does not close yet.
    Winding,
    /// A face with no box.
    NoBox,
    /// The enclosure is proved inside ±zone × the sheet's area / 6: no solid at least the zone
    /// thick (a sheet closed on itself, its faces the two sides of one surface).
    NoVolume,
}

impl SignPending {
    /// A stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Undecided => "undecided",
            Self::NoSeries => "no_series",
            Self::Winding => "winding",
            Self::NoBox => "no_box",
            Self::NoVolume => "no_volume",
        }
    }
}

/// What reading one closed sheet as inside another waits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NestingPending {
    /// The classifying ray came near a face or edge the point classifier does not read: a
    /// procedural face with no net within the zone.
    Nurbs,
    /// The point classifier could not name a region for another cause (no clean ray at a
    /// non-manifold point).
    Unclear,
    /// Every vertex of the inner sheet lies on the outer one or is known too loosely to be off
    /// it, or the containers do not nest: the sheets touch. So does a sheet that would be a hollow
    /// and meets the sheet it lies in, over an area, in a line or in a point. Of a body, a lone
    /// vertex or a wire beside a space a sheet closes off: it is not proved clear of the space's
    /// faces, which it may touch or cross, nor, of a body, to stand against them only. Of a sheet's
    /// face at such a space, or of two closed sets of sheets: it is not settled whether it crosses
    /// another; at such a space, too, it meets a face of the solid where no vertex they share holds
    /// it.
    Touching,
    /// A body, a lone vertex or a wire lies in the space a sheet closes off with a solid it is
    /// not joined to: made material, the space would bury it (row PF6547). The same of a closed
    /// sheet in a solid's material, or about a solid (row PF11389).
    Buried,
}

impl NestingPending {
    /// A stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Nurbs => "nurbs",
            Self::Unclear => "unclear",
            Self::Touching => "touching",
            Self::Buried => "buried",
        }
    }
}

/// The method's own failure on valid sheets.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StitchDefect {
    /// The draft refused an entity or a lineage record the stitch wrote, or lost one it
    /// read.
    Draft,
    /// A finished sheet's entity could not be boxed, or a query refused it (a gap of a
    /// finite edge that could not be enclosed among them).
    Query {
        /// The sheet.
        operand: Operand,
        /// The entity.
        at: Entity,
    },
    /// The pcurve writer refused a face the stitch rerouted onto a kept edge, for a cause
    /// other than [`EdgePending::Fit`]: a loop it could not place in uv.
    Pcurve {
        /// The result's face.
        face: FaceId,
        /// The writer's cause.
        cause: PcurveWriteError,
    },
    /// The stitched draft did not finish: the identification left an end off its vertex,
    /// or a rewritten loop did not close.
    Finish(Box<FinishCause>),
    /// A sheet failed before the sheets were put together: where it was cut from the body, its
    /// slivers were taken out, or its own pass sewed it.
    Sheet {
        /// The sheet.
        operand: Operand,
        /// The sheet's entity, where the cause names one of its faces.
        at: Option<Entity>,
        /// The cause, its ids those of the sheet as it was being built and not the caller's: it
        /// marks nothing ([`Located`](scx_brep::Located)).
        cause: Box<StitchDefect>,
    },
    /// The sheets put together failed at a face, edge or vertex of the result. The caller never
    /// sees that result, so what is named is the entity it stands for in what the caller gave.
    Joined {
        /// The sheet that holds `at`, counted from 0: by its place in the list given to
        /// [`stitch`](crate::stitch) and [`stitch_within`](crate::stitch_within). Of one body given to
        /// [`sew`](crate::sew) and [`sew_within`](crate::sew_within) it is the connected piece, by the
        /// lowest face of each, as in [`Sewn::pieces`](crate::Sewn::pieces).
        operand: Operand,
        /// The entity, by its id in that sheet as it was given; of a sew, by its id in the body given.
        at: Entity,
        /// The cause, its ids those of the result: it marks nothing, as in [`Self::Sheet`].
        cause: Box<StitchDefect>,
    },
}

/// The caller's name of a sheet's entity, by the sheet and the entity.
pub(crate) trait Namer: Fn(Operand, Entity) -> (Operand, Entity) {}
impl<F: Fn(Operand, Entity) -> (Operand, Entity)> Namer for F {}

/// `v` of sheet `op` as `name` names it.
fn vertex(name: &impl Namer, op: Operand, v: VertexId) -> (Operand, VertexId) {
    match name(op, Entity::Vertex(v)) {
        (o, Entity::Vertex(x)) => (o, x),
        (o, _) => (o, v),
    }
}

/// `e` of sheet `op` as `name` names it.
fn edge(name: &impl Namer, op: Operand, e: EdgeId) -> (Operand, EdgeId) {
    match name(op, Entity::Edge(e)) {
        (o, Entity::Edge(x)) => (o, x),
        (o, _) => (o, e),
    }
}

/// `f` of sheet `op` as `name` names it.
fn face(name: &impl Namer, op: Operand, f: FaceId) -> (Operand, FaceId) {
    match name(op, Entity::Face(f)) {
        (o, Entity::Face(x)) => (o, x),
        (o, _) => (o, f),
    }
}

/// Two vertices of sheet `op` as `name` names them, the lower id first.
fn pair(name: &impl Namer, op: Operand, [v, w]: [VertexId; 2]) -> (Operand, [VertexId; 2]) {
    let ((operand, a), (_, b)) = (vertex(name, op, v), vertex(name, op, w));
    (operand, [a.min(b), a.max(b)])
}

impl StitchRefusal {
    /// Every sheet entity named by `name`. Every variant is listed, so a new one says here
    /// whether it names a sheet's entity.
    fn named(self, name: &impl Namer) -> Self {
        match self {
            Self::VerticesWithinCoincidence { operand, vertices } => {
                let (operand, vertices) = pair(name, operand, vertices);
                Self::VerticesWithinCoincidence { operand, vertices }
            }
            Self::RegionsMeet { edges } => Self::RegionsMeet {
                edges: edges.map(|(o, e)| edge(name, o, e)),
            },
            Self::NotSolid { operand, at, why } => {
                let (operand, at) = name(operand, at);
                Self::NotSolid { operand, at, why }
            }
            Self::GatheredBothSides { operand, edge: e } => {
                let (operand, edge) = edge(name, operand, e);
                Self::GatheredBothSides { operand, edge }
            }
            // No entity, or one of the body the caller gave.
            Self::OtherDocument { .. } | Self::NoSuchFace { .. } => self,
        }
    }
}

impl StitchUnsupported {
    /// As [`StitchRefusal::named`].
    fn named(self, name: &impl Namer) -> Self {
        match self {
            Self::Chain { operand, vertices } => {
                let (operand, vertices) = pair(name, operand, vertices);
                Self::Chain { operand, vertices }
            }
            Self::Edges {
                operand,
                edge: e,
                why,
            } => {
                let (operand, edge) = edge(name, operand, e);
                Self::Edges { operand, edge, why }
            }
            Self::Undecided { operand, edge: e } => {
                let (operand, edge) = edge(name, operand, e);
                Self::Undecided { operand, edge }
            }
            Self::Sign {
                operand,
                face: f,
                why,
            } => {
                let (operand, face) = face(name, operand, f);
                Self::Sign { operand, face, why }
            }
            Self::Nesting { operand, at, why } => {
                let (operand, at) = name(operand, at);
                Self::Nesting { operand, at, why }
            }
            Self::Turn { operand, face: f } => {
                let (operand, face) = face(name, operand, f);
                Self::Turn { operand, face }
            }
            // No entity, or one of the body the caller gave.
            Self::SolidOperand { .. } | Self::Loose { .. } | Self::TooLarge | Self::Thin { .. } => {
                self
            }
        }
    }
}

impl StitchDefect {
    /// A stable name.
    const fn name(&self) -> &'static str {
        match self {
            Self::Draft => "draft",
            Self::Query { .. } => "query",
            Self::Pcurve { .. } => "pcurve",
            Self::Finish(_) => "finish",
            Self::Sheet { .. } => "sheet",
            Self::Joined { cause, .. } => (**cause).name(),
        }
    }

    /// As [`StitchRefusal::named`].
    fn named(self, name: &impl Namer) -> Self {
        match self {
            Self::Query { operand, at } => {
                let (operand, at) = name(operand, at);
                Self::Query { operand, at }
            }
            Self::Sheet { operand, at, cause } => match at {
                Some(at) => {
                    let (operand, at) = name(operand, at);
                    Self::Sheet {
                        operand,
                        at: Some(at),
                        cause,
                    }
                }
                None => Self::Sheet { operand, at, cause },
            },
            Self::Joined { operand, at, cause } => {
                let (operand, at) = name(operand, at);
                Self::Joined { operand, at, cause }
            }
            // The result's ids.
            Self::Draft | Self::Pcurve { .. } | Self::Finish(_) => self,
        }
    }

    /// This failure of sheet `operand`'s own draft, whose ids are not the result's.
    fn of_sheet(self, operand: Operand) -> Self {
        let at = match &self {
            Self::Pcurve { face, .. } => Some(Entity::Face(*face)),
            Self::Finish(_) => None,
            Self::Draft | Self::Query { .. } | Self::Sheet { .. } | Self::Joined { .. } => {
                return self;
            }
        };
        Self::Sheet {
            operand,
            at,
            cause: Box::new(self),
        }
    }

    /// This failure of the result, as [`Self::Joined`] at the sheet's entity that `name` gives
    /// for the first it names; itself where it names none that a sheet has.
    fn of_result(self, name: &mut impl FnMut(Entity) -> Option<(Operand, Entity)>) -> Self {
        if !matches!(self, Self::Pcurve { .. } | Self::Finish(_)) {
            return self;
        }
        let at = scx_brep::Located::loci(&self)
            .into_iter()
            .find_map(|l| match l {
                scx_brep::Locus::Entity(e) => name(e),
                _ => None,
            });
        match at {
            Some((operand, at)) => Self::Joined {
                operand,
                at,
                cause: Box::new(self),
            },
            None => self,
        }
    }
}

impl StitchError {
    /// The error with every sheet entity it names (never one of the result) named by `name`:
    /// a sheet numbered apart from the caller's body is put back in the caller's ids.
    pub(crate) fn named(self, name: &impl Namer) -> Self {
        match self {
            Self::Refused(r) => Self::Refused(r.named(name)),
            Self::Unsupported(u) => Self::Unsupported(u.named(name)),
            Self::Defect(d) => Self::Defect(d.named(name)),
            Self::Exhausted { .. } | Self::Cancelled => self,
        }
    }

    /// The error of sheet `operand`'s own draft: a failure that names the draft's entities is
    /// that sheet's ([`StitchDefect::Sheet`]), not the result's.
    pub(crate) fn of_sheet(self, operand: Operand) -> Self {
        match self {
            Self::Defect(d) => Self::Defect(d.of_sheet(operand)),
            e => e,
        }
    }

    /// The error of the sheets put together: a failure that names the result's entities names the
    /// sheets' ([`StitchDefect::Joined`]), which `name` gives.
    pub(crate) fn of_result(
        self,
        name: &mut impl FnMut(Entity) -> Option<(Operand, Entity)>,
    ) -> Self {
        match self {
            Self::Defect(d) => Self::Defect(d.of_result(name)),
            e => e,
        }
    }

    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(StitchRefusal::VerticesWithinCoincidence { .. }) => {
                "vertices_within_coincidence"
            }
            Self::Refused(StitchRefusal::OtherDocument { .. }) => "other_document",
            Self::Refused(StitchRefusal::NoSuchFace { .. }) => "no_such_face",
            Self::Refused(StitchRefusal::RegionsMeet { .. }) => "regions_meet",
            Self::Refused(StitchRefusal::NotSolid { .. }) => "not_solid",
            Self::Refused(StitchRefusal::GatheredBothSides { .. }) => "gathered_both_sides",
            Self::Unsupported(StitchUnsupported::Chain { .. }) => "chain",
            Self::Unsupported(StitchUnsupported::Edges { .. }) => "edges_pending",
            Self::Unsupported(StitchUnsupported::SolidOperand { .. }) => "solid_operand",
            Self::Unsupported(StitchUnsupported::Undecided { .. }) => "undecided",
            Self::Unsupported(StitchUnsupported::Sign { .. }) => "sign_pending",
            Self::Unsupported(StitchUnsupported::Nesting { .. }) => "nesting_pending",
            Self::Unsupported(StitchUnsupported::Loose { .. }) => "loose",
            Self::Unsupported(StitchUnsupported::Turn { .. }) => "turn",
            Self::Unsupported(StitchUnsupported::TooLarge) => "too_large",
            Self::Unsupported(StitchUnsupported::Thin { .. }) => "thin_undecided",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(d) => d.name(),
        }
    }
}

/// A full table: more entities than a body's ids hold.
pub(crate) const fn too_large(_: TableFull) -> StitchError {
    StitchError::Unsupported(StitchUnsupported::TooLarge)
}

/// The draft refused a lineage record or lost an entity the stitch read: a bug.
pub(crate) fn draft_defect<E>(_: E) -> StitchError {
    StitchError::Defect(StitchDefect::Draft)
}

impl From<Exhausted> for StitchError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<Stopped> for StitchError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl fmt::Display for StitchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(StitchRefusal::VerticesWithinCoincidence {
                operand,
                vertices: [v, w],
            }) => write!(f, "{operand}: {v} and {w} lie within coincidence"),
            Self::Refused(StitchRefusal::OtherDocument { operand }) => {
                write!(f, "{operand}: finished under another document's resolution")
            }
            Self::Refused(StitchRefusal::NoSuchFace { face }) => {
                write!(f, "{face}: the body holds no such face")
            }
            Self::Refused(StitchRefusal::RegionsMeet {
                edges: [(o0, e0), (o1, e1)],
            }) => write!(
                f,
                "{o0}: {e0} and {o1}: {e1}: their faces lie in different regions"
            ),
            Self::Refused(StitchRefusal::NotSolid { operand, at, why }) => write!(
                f,
                "{operand}: {at}: the sheets do not bound a solid ({})",
                why.name()
            ),
            Self::Refused(StitchRefusal::GatheredBothSides { operand, edge }) => write!(
                f,
                "{operand}: {edge}: the sheets' faces cannot face one way (one-sided)"
            ),
            Self::Unsupported(StitchUnsupported::Chain {
                operand,
                vertices: [v, w],
            }) => write!(
                f,
                "{operand}: {v} and {w} are joined by a chain of vertices"
            ),
            Self::Unsupported(StitchUnsupported::Edges { operand, edge, why }) => {
                write!(
                    f,
                    "{operand}: {edge}: a proved join or split waits on {}",
                    why.name()
                )
            }
            Self::Unsupported(StitchUnsupported::SolidOperand { operand }) => {
                write!(f, "{operand}: already a solid, not a sheet to orient")
            }
            Self::Unsupported(StitchUnsupported::Undecided { operand, edge }) => {
                write!(f, "{operand}: {edge}: open, its join left undecided")
            }
            Self::Unsupported(StitchUnsupported::Sign { operand, face, why }) => write!(
                f,
                "{operand}: {face}: the closed sheet's volume sign waits on {}",
                why.name()
            ),
            Self::Unsupported(StitchUnsupported::Nesting { operand, at, why }) => write!(
                f,
                "{operand}: {at}: the closed sheet's nesting waits on {}{}",
                why.name(),
                if matches!(why, NestingPending::Touching) {
                    "; to open a pocket where a body in another meets its wall, subtract it with a Boolean"
                } else {
                    ""
                }
            ),
            Self::Unsupported(StitchUnsupported::Loose { at }) => {
                write!(f, "{at}: a wire or lone vertex, which sewing would lose")
            }
            Self::Unsupported(StitchUnsupported::Turn { operand, face }) => write!(
                f,
                "{operand}: {face}: a pcurve cannot follow the face turned over to face its sheet's way"
            ),
            Self::Unsupported(StitchUnsupported::TooLarge) => {
                f.write_str("more sheets or entities than ids hold")
            }
            Self::Unsupported(StitchUnsupported::Thin {
                faces: Some([a, b]),
            }) => {
                write!(
                    f,
                    "{a} and {b}: their gap against the new resolution is undecided"
                )
            }
            Self::Unsupported(StitchUnsupported::Thin { faces: None }) => {
                f.write_str("the thin places under the new resolution could not be read")
            }
            Self::Exhausted { limit } => write!(f, "the budget of {limit} ran out"),
            Self::Cancelled => f.write_str("stopped"),
            Self::Defect(StitchDefect::Draft) => f.write_str("the draft refused a record"),
            Self::Defect(StitchDefect::Query { operand, at }) => {
                write!(f, "{operand}: {at}: a query failed on a finished sheet")
            }
            Self::Defect(StitchDefect::Pcurve { face, .. }) => {
                write!(f, "{face}: the pcurve writer refused the rerouted face")
            }
            Self::Defect(StitchDefect::Finish(cause)) => {
                write!(f, "the stitched body did not finish: {cause}")
            }
            Self::Defect(StitchDefect::Sheet { operand, at, cause }) => {
                write!(f, "{operand}: ")?;
                if let Some(at) = at {
                    write!(f, "{at}: ")?;
                }
                write!(f, "the sheet failed on its own ({})", cause.name())
            }
            Self::Defect(StitchDefect::Joined { operand, at, cause }) => {
                write!(f, "{operand}: {at}: ")?;
                match &**cause {
                    StitchDefect::Pcurve { .. } => {
                        f.write_str("the pcurve writer refused its face, rerouted onto a kept edge")
                    }
                    StitchDefect::Finish(cause) => {
                        write!(
                            f,
                            "the stitched body did not finish there ({})",
                            cause.name()
                        )
                    }
                    cause => write!(f, "the stitched sheets failed there ({})", cause.name()),
                }
            }
        }
    }
}

impl std::error::Error for StitchError {}

impl scx_brep::Located for StitchDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Query { at, .. } | Self::Joined { at, .. } => at.loci(),
            Self::Pcurve { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::Finish(c0) => c0.loci(),
            Self::Sheet { at, .. } => at.map_or_else(Vec::new, |at| at.loci()),
            Self::Draft => Vec::new(),
        }
    }
}

impl scx_brep::Located for StitchError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Exhausted { .. } | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for StitchRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::VerticesWithinCoincidence { vertices, .. } => vertices.loci(),
            Self::NoSuchFace { face } => face.loci(),
            Self::RegionsMeet { edges } => edges.loci(),
            Self::NotSolid { at, .. } => at.loci(),
            Self::GatheredBothSides { edge, .. } => edge.loci(),
            Self::OtherDocument { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for StitchUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Chain { vertices, .. } => vertices.loci(),
            Self::Edges { edge, .. } | Self::Undecided { edge, .. } => edge.loci(),
            Self::Sign { face, .. } | Self::Turn { face, .. } => face.loci(),
            Self::Nesting { at, .. } | Self::Loose { at } => at.loci(),
            Self::Thin { faces } => faces.loci(),
            Self::SolidOperand { .. } | Self::TooLarge => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn op(k: u32) -> Operand {
        Operand::from_raw(k)
    }

    /// Sheet `k`'s entity `i` is the caller's `100 k + 10 (9 - i)`: every sheet its own ids,
    /// in the other order.
    fn name(o: Operand, e: Entity) -> (Operand, Entity) {
        let to = |i: u32| 100 * o.raw() + 10 * (9 - i);
        let e = match e {
            Entity::Vertex(v) => Entity::Vertex(VertexId::from_raw(to(v.raw()))),
            Entity::Edge(x) => Entity::Edge(EdgeId::from_raw(to(x.raw()))),
            Entity::Face(f) => Entity::Face(FaceId::from_raw(to(f.raw()))),
            e => e,
        };
        (o, e)
    }

    /// Every error that names a sheet's entity names the caller's, on the sheet it came with,
    /// both sides of a join included; one that names the result's keeps it.
    #[test]
    fn every_sheet_entity_an_error_names_is_put_in_the_callers_ids() {
        let v = |i| VertexId::from_raw(i);
        let e = |i| EdgeId::from_raw(i);
        let f = |i| FaceId::from_raw(i);
        let refusal = |r: StitchRefusal| StitchError::Refused(r).named(&name);
        let unsupported = |u: StitchUnsupported| StitchError::Unsupported(u).named(&name);
        let defect = |d: StitchDefect| StitchError::Defect(d).named(&name);
        assert_eq!(
            refusal(StitchRefusal::VerticesWithinCoincidence {
                operand: op(2),
                vertices: [v(1), v(4)],
            }),
            StitchError::Refused(StitchRefusal::VerticesWithinCoincidence {
                operand: op(2),
                vertices: [v(250), v(280)],
            }),
        );
        assert_eq!(
            refusal(StitchRefusal::RegionsMeet {
                edges: [(op(1), e(2)), (op(3), e(5))],
            }),
            StitchError::Refused(StitchRefusal::RegionsMeet {
                edges: [(op(1), e(170)), (op(3), e(340))],
            }),
        );
        let why = SolidFault::Open;
        assert_eq!(
            refusal(StitchRefusal::NotSolid {
                operand: op(1),
                at: Entity::Edge(e(3)),
                why,
            }),
            StitchError::Refused(StitchRefusal::NotSolid {
                operand: op(1),
                at: Entity::Edge(e(160)),
                why,
            }),
        );
        assert_eq!(
            refusal(StitchRefusal::GatheredBothSides {
                operand: op(1),
                edge: e(0),
            }),
            StitchError::Refused(StitchRefusal::GatheredBothSides {
                operand: op(1),
                edge: e(190),
            }),
        );
        assert_eq!(
            unsupported(StitchUnsupported::Chain {
                operand: op(1),
                vertices: [v(0), v(9)],
            }),
            StitchError::Unsupported(StitchUnsupported::Chain {
                operand: op(1),
                vertices: [v(100), v(190)],
            }),
        );
        let why = EdgePending::Fit;
        assert_eq!(
            unsupported(StitchUnsupported::Edges {
                operand: op(2),
                edge: e(1),
                why,
            }),
            StitchError::Unsupported(StitchUnsupported::Edges {
                operand: op(2),
                edge: e(280),
                why,
            }),
        );
        assert_eq!(
            unsupported(StitchUnsupported::Undecided {
                operand: op(2),
                edge: e(1),
            }),
            StitchError::Unsupported(StitchUnsupported::Undecided {
                operand: op(2),
                edge: e(280),
            }),
        );
        let why = SignPending::NoBox;
        assert_eq!(
            unsupported(StitchUnsupported::Sign {
                operand: op(2),
                face: f(1),
                why,
            }),
            StitchError::Unsupported(StitchUnsupported::Sign {
                operand: op(2),
                face: f(280),
                why,
            }),
        );
        let why = NestingPending::Touching;
        assert_eq!(
            unsupported(StitchUnsupported::Nesting {
                operand: op(2),
                at: Entity::Face(f(1)),
                why,
            }),
            StitchError::Unsupported(StitchUnsupported::Nesting {
                operand: op(2),
                at: Entity::Face(f(280)),
                why,
            }),
        );
        assert_eq!(
            unsupported(StitchUnsupported::Turn {
                operand: op(2),
                face: f(1),
            }),
            StitchError::Unsupported(StitchUnsupported::Turn {
                operand: op(2),
                face: f(280),
            }),
        );
        assert_eq!(
            defect(StitchDefect::Query {
                operand: op(1),
                at: Entity::Vertex(v(2)),
            }),
            StitchError::Defect(StitchDefect::Query {
                operand: op(1),
                at: Entity::Vertex(v(170)),
            }),
        );
        let written = || StitchDefect::Pcurve {
            face: f(3),
            cause: PcurveWriteError::NeedsFit { edge: e(3) },
        };
        assert_eq!(defect(written()), StitchError::Defect(written()));
        // A result the sheets were being joined into is never given out: its failure is at the
        // sheet's entity that the first one it names stands for, and marks that alone.
        let mut of = |e: Entity| match e {
            Entity::Face(x) => Some((op(2), Entity::Face(FaceId::from_raw(x.raw() - 1)))),
            _ => None,
        };
        let joined = StitchError::Defect(written())
            .of_result(&mut of)
            .named(&name);
        assert_eq!(
            joined,
            StitchError::Defect(StitchDefect::Joined {
                operand: op(2),
                at: Entity::Face(f(270)),
                cause: Box::new(written()),
            }),
        );
        assert_eq!(
            scx_brep::Located::loci(&joined),
            scx_brep::Located::loci(&f(270))
        );
        assert_eq!(joined.name(), "pcurve");
        assert_eq!(
            joined.to_string(),
            "operand 2: f270: the pcurve writer refused its face, rerouted onto a kept edge"
        );
        // One that names nothing of a sheet, and one that names a sheet's entity, stay.
        for e in [
            StitchError::Defect(written()),
            StitchError::Defect(StitchDefect::Draft),
        ] {
            assert_eq!(e.clone().of_result(&mut |_| None), e);
        }
        let turn = StitchError::Unsupported(StitchUnsupported::Turn {
            operand: op(2),
            face: f(1),
        });
        assert_eq!(turn.clone().of_result(&mut of), turn);
        // The same failure of a sheet's own draft marks the sheet's face alone.
        let own = StitchError::Defect(written()).of_sheet(op(1)).named(&name);
        assert_eq!(
            own,
            StitchError::Defect(StitchDefect::Sheet {
                operand: op(1),
                at: Some(Entity::Face(f(160))),
                cause: Box::new(written()),
            }),
        );
        assert_eq!(
            scx_brep::Located::loci(&own),
            scx_brep::Located::loci(&f(160))
        );
    }
}
