// Written for solidcorex. Apache-2.0.
//! How far a face strays from another surface (row `PF6250`): a proved upper bound on the
//! distance from every point of a face, as trimmed, to a surface, or a point of the face
//! proved farther than an allowance. A saved-model check proves with it that a face of one
//! body lies on a face of another whose support differs: a plane strip a rounding off a
//! cylinder, a surface of revolution against the torus it is, a NURBS face against an
//! analytic surface.
//!
//! The search is [`scx_surface::sheet_surface_gap`] over the face's uv box (or a cell of it
//! the caller names), the face's trims read cell by cell through its boundary's enclosures
//! ([`Face::cell_sides`](scx_brep::Face::cell_sides)): a cell proved outside them is dropped,
//! one across them is bounded whole, and a witness must lie proved inside them.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | none: the pin samples points of one face against the other surface | [`face_surface_gap`] |

use scx_brep::{Brep, CellSides, Entity, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{
    Bracket, CellPlace, GapError, Region, SheetGap, Short, Surface, sheet_surface_gap,
};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};

/// What [`face_surface_gap`] came to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FaceGap {
    /// Every point of the face (over the cell asked) lies within `gap` of the surface;
    /// `gap` is at most the allowance.
    Bounded {
        /// The proved upper bound.
        gap: Length,
    },
    /// A point of the face proved farther from the surface than the allowance.
    Exceeds {
        /// Its parameters on the face's surface.
        uv: Point2,
        /// The face's point there.
        at: Point3,
        /// A lower bound on its distance from the surface, past the allowance.
        gap_at_least: Length,
    },
    /// Neither could be proved: the bracket reached on the largest distance, and why the
    /// search ended ([`Short::Exhausted`] when the budget ran out, [`Short::Stopped`] when
    /// the caller stopped it, [`Short::Precision`] when the cells that keep the bound open
    /// cannot be cut finer or no point past the allowance could be proved there).
    Undecided {
        /// The bracket reached.
        reached: Bracket,
        /// Why it ended.
        why: Short,
    },
}

/// The face's trims as a [`Region`] of its uv.
struct Trims<'a>(CellSides<'a>);

fn place(s: Option<UvSide>) -> CellPlace {
    match s {
        Some(UvSide::Inside) => CellPlace::Inside,
        Some(UvSide::Outside) => CellPlace::Outside,
        _ => CellPlace::Across,
    }
}

impl Region for Trims<'_> {
    fn cell(&mut self, cell: Extent2d) -> CellPlace {
        place(self.0.side_of(cell))
    }
    fn point(&mut self, p: Point2) -> CellPlace {
        place(self.0.side_of_point(p))
    }
}

/// The largest distance of face `face` of `body`, as trimmed, from the whole of `to`,
/// decided against `allowance`: [`FaceGap::Bounded`] with the proved bound, or
/// [`FaceGap::Exceeds`] with a witness, or [`FaceGap::Undecided`] with the bracket reached.
/// `cell` restricts it to a box of the face's uv (`None`: the face's whole uv box). One
/// budget unit per cell and corner evaluated (module docs of [`scx_surface::sheet_surface_gap`]).
///
/// # Errors
///
/// [`BodyqError::Refused`] for a face the body does not have ([`BodyqRefusal::NoEntity`]),
/// an allowance not finite or negative ([`BodyqRefusal::Tolerance`]), or a cell not finite
/// ([`BodyqRefusal::NotFinite`]); [`BodyqError::Defect`] for a face with no uv box or a
/// NURBS foot's search that fails inside.
pub fn face_surface_gap(
    body: &Brep,
    face: FaceId,
    cell: Option<Extent2d>,
    to: &Surface,
    allowance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceGap, BodyqError> {
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    let cell = match cell {
        Some(c) => c,
        None => f
            .uv_extent()
            .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face }))?,
    };
    let mut trims = Trims(f.cell_sides());
    match sheet_surface_gap(
        f.surface(),
        cell,
        &mut trims,
        to,
        allowance.mm(),
        budget,
        stop,
    ) {
        Ok(SheetGap::Within { bound }) => Ok(FaceGap::Bounded {
            gap: Length::from_mm(bound),
        }),
        Ok(SheetGap::Exceeds { uv, point, lower }) => Ok(FaceGap::Exceeds {
            uv,
            at: point,
            gap_at_least: Length::from_mm(lower),
        }),
        Err(GapError::Undecided {
            why: Short::Defect(_),
            ..
        }) => Err(BodyqError::Defect(BodyqDefect::Surface { face })),
        Err(GapError::Undecided { reached, why }) => Ok(FaceGap::Undecided { reached, why }),
        Err(GapError::BadAim { .. }) => Err(BodyqError::Refused(BodyqRefusal::Tolerance)),
        Err(_) => Err(BodyqError::Refused(BodyqRefusal::NotFinite)),
    }
}
