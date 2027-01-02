// Written for solidcorex. Apache-2.0.
//! Why the reader refuses a model, a body, a region or a face: one typed cause per decision,
//! naming the entity by the source's id (R22: each entity is decided once, never retried).

use scx_num::error::ErrorKind;
use scx_step::BuildError;

use crate::key::Kind;

/// Why a whole model is refused: a number every length depends on is hostile.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ModelError {
    /// The unit's size in millimetres is not finite and positive.
    Unit {
        /// The size the model states.
        millimetres: f64,
    },
    /// The model's tolerance is not finite, or negative.
    Tolerance(f64),
}

impl ModelError {
    /// Its kind: always [`ErrorKind::Refused`].
    pub fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name for logs and tests.
    pub fn name(&self) -> &'static str {
        match self {
            Self::Unit { .. } => "cadir_unit",
            Self::Tolerance(_) => "cadir_tolerance",
        }
    }
}

impl core::fmt::Display for ModelError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Unit { millimetres } => {
                write!(
                    f,
                    "the model's unit is {millimetres} mm, not finite and positive"
                )
            }
            Self::Tolerance(t) => write!(f, "the model's tolerance {t} is not finite and >= 0"),
        }
    }
}

impl std::error::Error for ModelError {}

/// What is wrong with a placement (a placed carrier's, or a body's).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlacementFault {
    /// A number of it is not finite.
    NotFinite,
    /// Its columns are not square to each other, or not of one length, within 64 ε: it shears.
    NotSimilar,
    /// It scales: a similarity whose scale is not 1 within 64 ε.
    Scales,
    /// It mirrors (its determinant is negative).
    Mirrored,
}

impl core::fmt::Display for PlacementFault {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "a number of it is not finite",
            Self::NotSimilar => "it shears",
            Self::Scales => "it scales",
            Self::Mirrored => "it mirrors",
        })
    }
}

/// Why a body, region or face is refused.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Cause {
    /// A reference names no entity of the kind.
    Missing {
        /// The kind referred to.
        kind: Kind,
        /// The id as written.
        id: String,
    },
    /// A reference names more than one entity of the kind (the model repeats the id).
    Ambiguous {
        /// The kind referred to.
        kind: Kind,
        /// The id as written.
        id: String,
    },
    /// An entity says it belongs to another than the one listing it.
    Owner {
        /// Its kind.
        kind: Kind,
        /// Its id.
        id: String,
        /// The owner it names.
        owner: String,
    },
    /// An entity is listed a second time (by its own owner or another): each face, loop, coedge,
    /// shell and region is used once.
    Twice {
        /// Its kind.
        kind: Kind,
        /// Its id.
        id: String,
    },
    /// A number of an entity is not finite (or a tolerance is negative).
    NotFinite {
        /// Its kind.
        kind: Kind,
        /// Its id.
        id: String,
    },
    /// A net of points multiplied by their weights that has not one weight for each point, finite and
    /// above 0.
    Weights {
        /// Curve or surface.
        kind: Kind,
        /// Its id.
        id: String,
    },
    /// A carrier of a kind the reader does not read, by the source's name.
    Unsupported {
        /// Curve or surface.
        kind: Kind,
        /// Its id.
        id: String,
        /// The source's name for the carrier's kind.
        name: String,
    },
    /// A placement the reader does not take.
    Placement {
        /// The placed carrier's kind, or [`Kind::Body`].
        kind: Kind,
        /// Its id.
        id: String,
        /// What is wrong.
        fault: PlacementFault,
    },
    /// A placed carrier places itself, through a chain of placed carriers.
    Cycle {
        /// Curve or surface.
        kind: Kind,
        /// The id where the chain closes.
        id: String,
    },
    /// A carrier that is a point where a curve or surface is needed (a degenerate curve swept
    /// or revolved).
    Point {
        /// Curve or surface.
        kind: Kind,
        /// Its id.
        id: String,
    },
    /// An edge of no curve between vertices farther apart than the region's allowance.
    Collapsed {
        /// The edge.
        edge: String,
        /// How far apart its vertices are, in millimetres.
        distance: f64,
        /// The allowance, in millimetres.
        allowance: f64,
    },
    /// A loop with no coedges.
    EmptyLoop {
        /// The loop.
        id: String,
    },
    /// A coedge's pcurve the reader cannot hold as a curve (PF1649): a number not finite, a
    /// zero direction or axis, a radius not positive, or knots and weights that are not a
    /// NURBS curve. Checked only where the reader takes the face's pcurves.
    Pcurve {
        /// The coedge.
        id: String,
    },
    /// A region none of whose faces is read.
    NoFaces,
    /// A wire body: edges only (the reader reads faces).
    Wire,
    /// The finishing step refuses the region.
    Build(BuildError),
}

impl Cause {
    /// Its kind: [`Cause::Build`]'s, [`ErrorKind::Unsupported`] for a carrier or body not read,
    /// [`ErrorKind::Refused`] otherwise.
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Build(e) => e.kind(),
            Self::Unsupported { .. } | Self::Wire => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name for logs and tests.
    pub fn name(&self) -> &'static str {
        match self {
            Self::Missing { .. } => "cadir_missing",
            Self::Ambiguous { .. } => "cadir_ambiguous",
            Self::Owner { .. } => "cadir_owner",
            Self::Twice { .. } => "cadir_twice",
            Self::NotFinite { .. } => "cadir_not_finite",
            Self::Weights { .. } => "cadir_weights",
            Self::Unsupported { .. } => "cadir_unsupported",
            Self::Placement { .. } => "cadir_placement",
            Self::Cycle { .. } => "cadir_cycle",
            Self::Point { .. } => "cadir_point",
            Self::Collapsed { .. } => "cadir_collapsed",
            Self::EmptyLoop { .. } => "cadir_empty_loop",
            Self::Pcurve { .. } => "cadir_pcurve",
            Self::NoFaces => "cadir_no_faces",
            Self::Wire => "cadir_wire",
            Self::Build(e) => e.name(),
        }
    }
}

impl core::fmt::Display for Cause {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Missing { kind, id } => write!(f, "no {kind} has the id \"{id}\""),
            Self::Ambiguous { kind, id } => write!(f, "more than one {kind} has the id \"{id}\""),
            Self::Owner { kind, id, owner } => {
                write!(
                    f,
                    "{kind} \"{id}\" belongs to \"{owner}\", not the one listing it"
                )
            }
            Self::Twice { kind, id } => write!(f, "{kind} \"{id}\" is listed twice"),
            Self::NotFinite { kind, id } => write!(f, "{kind} \"{id}\" has a number not finite"),
            Self::Weights { kind, id } => write!(
                f,
                "{kind} \"{id}\" has points multiplied by their weights, and not one finite weight \
                 above 0 for each"
            ),
            Self::Unsupported { kind, id, name } => {
                write!(f, "{kind} \"{id}\" is a {name}, which is not read")
            }
            Self::Placement { kind, id, fault } => {
                write!(f, "{kind} \"{id}\" has a placement not taken: {fault}")
            }
            Self::Cycle { kind, id } => write!(f, "{kind} \"{id}\" is placed from itself"),
            Self::Point { kind, id } => write!(f, "{kind} \"{id}\" is a point"),
            Self::Collapsed {
                edge,
                distance,
                allowance,
            } => write!(
                f,
                "edge \"{edge}\" has no curve and its vertices are {distance} mm apart \
                 (allowance {allowance} mm)"
            ),
            Self::EmptyLoop { id } => write!(f, "loop \"{id}\" has no coedges"),
            Self::Pcurve { id } => write!(f, "coedge \"{id}\" has a pcurve that is not a curve"),
            Self::NoFaces => f.write_str("the region has no face that is read"),
            Self::Wire => f.write_str("a wire body is not read"),
            Self::Build(e) => write!(f, "the finishing step refuses the region: {e}"),
        }
    }
}

impl std::error::Error for Cause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Build(e) => Some(e),
            _ => None,
        }
    }
}

impl scx_brep::Located for Cause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Build(c0) => c0.loci(),
            Self::Missing { .. }
            | Self::Ambiguous { .. }
            | Self::Owner { .. }
            | Self::Twice { .. }
            | Self::NotFinite { .. }
            | Self::Weights { .. }
            | Self::Unsupported { .. }
            | Self::Placement { .. }
            | Self::Cycle { .. }
            | Self::Point { .. }
            | Self::Collapsed { .. }
            | Self::EmptyLoop { .. }
            | Self::Pcurve { .. }
            | Self::NoFaces
            | Self::Wire => Vec::new(),
        }
    }
}
