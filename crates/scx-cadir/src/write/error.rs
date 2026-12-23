// Written for solidcorex. Apache-2.0.
//! Why a body is not written: one typed cause per decision, naming the brep entity.

use scx_brep::{Entity, RegionId};
use scx_mass::MassError;
use scx_num::error::ErrorKind;

/// Why a body is not written into a model.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum WriteError {
    /// An edge's curve has no form in the model's carriers (a kind added to the kernel that
    /// the model does not name yet).
    Curve {
        /// The edge.
        at: Entity,
    },
    /// A face's surface has no form in the model's carriers.
    Surface {
        /// The face.
        at: Entity,
    },
    /// A solid region has no shell that bounds it from outside, or has two.
    NoOuterShell {
        /// The region.
        at: Entity,
    },
    /// A face that bounds no solid and is no sheet: it lies between two regions without
    /// material (a closed surface's), for which the model has no form, or the region outside
    /// the body is stated solid. A model without it would lose it (PF7473).
    FaceLeftOut {
        /// The face.
        at: Entity,
    },
    /// The shells of a solid region could not be told apart (the certified volume sign).
    Sign(MassError),
    /// A vertex or edge a face names is not in the body (the body is not finished).
    Dangling {
        /// The entity that names it.
        at: Entity,
    },
}

impl WriteError {
    /// The region as an entity, for [`WriteError::NoOuterShell`].
    pub(crate) const fn region(id: RegionId) -> Entity {
        Entity::Region(id)
    }

    /// Its kind (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Curve { .. } | Self::Surface { .. } | Self::FaceLeftOut { .. } => {
                ErrorKind::Unsupported
            }
            Self::NoOuterShell { .. } | Self::Dangling { .. } => ErrorKind::Refused,
            Self::Sign(e) => e.kind(),
        }
    }

    /// A stable name for logs and tests.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Curve { .. } => "cadir_write_curve",
            Self::Surface { .. } => "cadir_write_surface",
            Self::NoOuterShell { .. } => "cadir_write_no_outer_shell",
            Self::FaceLeftOut { .. } => "cadir_write_face_left_out",
            Self::Sign(_) => "cadir_write_sign",
            Self::Dangling { .. } => "cadir_write_dangling",
        }
    }
}

/// The entity's kind as words, with its article.
const fn word(at: Entity) -> &'static str {
    match at {
        Entity::Region(_) => "the region",
        Entity::Shell(_) => "the shell",
        Entity::Face(_) => "the face",
        Entity::Edge(_) => "the edge",
        Entity::Vertex(_) => "the vertex",
    }
}

impl core::fmt::Display for WriteError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Curve { at } => {
                write!(
                    f,
                    "{} has a curve of a kind the model has no form for",
                    word(*at)
                )
            }
            Self::Surface { at } => {
                write!(
                    f,
                    "{} has a surface of a kind the model has no form for",
                    word(*at)
                )
            }
            Self::NoOuterShell { at } => {
                write!(
                    f,
                    "{} has no single shell bounding it from outside",
                    word(*at)
                )
            }
            Self::FaceLeftOut { at } => write!(
                f,
                "{} belongs to no solid and no open sheet, which the model has no form for",
                word(*at)
            ),
            Self::Sign(_) => f.write_str("the volume sign of a shell is not decided"),
            Self::Dangling { at } => {
                write!(f, "{} names an entity the body does not hold", word(*at))
            }
        }
    }
}

impl std::error::Error for WriteError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Sign(e) => Some(e),
            _ => None,
        }
    }
}

impl scx_brep::Located for WriteError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Curve { at }
            | Self::Surface { at }
            | Self::NoOuterShell { at }
            | Self::FaceLeftOut { at }
            | Self::Dangling { at } => at.loci(),
            Self::Sign(c0) => c0.loci(),
        }
    }
}
