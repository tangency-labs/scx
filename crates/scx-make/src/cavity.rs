// Written for solidcorex. Apache-2.0.
//! The block with a closed cavity: a [`block`](crate::block) whose inside holds a hollow
//! turned from a planar region, apart from the block's six faces.
//!
//! The hollow is the region revolved a whole turn about the cavity frame's y axis
//! ([`revolve`](crate::revolve) 's walls) but facing the other way: each wall's front is the
//! void and its back the solid, in a void region and a solid shell of their own (a shell must
//! be connected, and the lining is apart from the block's outer shell). So a spheroidal or any
//! turned cavity is one construction, with no Boolean and no classification of one body inside
//! the other: the region decides the walls and the block's six faces decide the rest.
//!
//! The cavity must lie inside the block with a wall of more than the resolution all round;
//! this is checked against a bound on the turned region (its circles and ellipses taken
//! whole), so a cavity that only nearly touches a face is refused rather than built.

use scx_brep::Document;
use scx_brep::op::Cx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_planar::Region;

use crate::Made;
use crate::assembly::Assembly;
use crate::block::{BlockFaces, block_into};
use crate::error::{MakeError, Refusal};
use crate::revolve::{Reach, Wall, revolve_cavity};
use core::fmt;

/// The faces of a [`block_with_cavity`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CavityFaces {
    /// The block's six faces, as [`block`](crate::block) names them.
    pub block: BlockFaces,
    /// The lining of the cavity: the wall of each segment of the region, in the order the
    /// region stores them, each facing into the cavity.
    pub cavity: Vec<Wall>,
}

/// Why a cavity is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CavityFault {
    /// The region has holes: an island inside the cavity is not made.
    Holes,
    /// The turned region reaches the block's face `face` (in [`BlockFaces`] order: bottom,
    /// top, then the four sides) or past it, to within `margin` mm (the resolution or less).
    Outside {
        /// The block's face, 0 to 5.
        face: usize,
        /// How far inside it the cavity's bound stops (mm), negative past it.
        margin: f64,
    },
}

impl fmt::Display for CavityFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Holes => write!(f, "the cavity's region has holes"),
            Self::Outside { face, margin } => write!(
                f,
                "the cavity comes within {margin} mm of the block's face {face}, or past it"
            ),
        }
    }
}

impl core::error::Error for CavityFault {}

/// The block `[0, size]` at `frame` with a closed cavity: `region` (placed in `cavity_frame`'s
/// x, y plane, on one side of its y axis) turned a whole turn about that axis, its walls
/// facing into the cavity.
///
/// Built with its topology known and no Boolean: the block's 8 vertices, 12 edges and 6 faces,
/// and the cavity's own walls, poles and parallels exactly as [`revolve`](crate::revolve)
/// makes them, with the solid region holding two shells (the block's outside and the lining's
/// back) and a void region the lining's front.
///
/// # Errors
///
/// - [`Unsupported::Profile`] ([`scx_planar::PlanarError::Pinched`]) for a region with a pinch
///   (`Region::with_pinches`), not held here yet.
/// - [`Refusal::Size`](crate::Refusal::Size) for a size that is not finite and above the
///   document's resolution.
/// - [`Refusal::Cavity`] for a region with holes, or one whose turned bound is not inside the
///   block with a wall of more than the resolution.
/// - Everything [`revolve`](crate::revolve) refuses of the region, with a full turn.
/// - [`MakeError::Defect`] if the body is refused by `finish`; [`MakeError::Full`] if a
///   table runs out of ids.
pub fn block_with_cavity(
    frame: &Frame,
    size: [Length; 3],
    region: &Region,
    cavity_frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<Made<CavityFaces>, MakeError> {
    // a pinch (`Region::with_pinches`) is not held here yet: refused by name
    region.unpinched()?;
    let doc = cx.doc;
    crate::stands::stands_turned(region, cavity_frame, crate::Turn::Full, cx)?;
    if !region.holes().is_empty() {
        return Err(MakeError::Refused(Refusal::Cavity(CavityFault::Holes)));
    }
    let mut asm = Assembly::new(doc)?;
    let block = block_into(&mut asm, frame, size, *doc)?;
    let (asm, cavity, reach) = revolve_cavity(asm, region, cavity_frame, *doc)?;
    let [dx, dy, dz] = [size[0].mm(), size[1].mm(), size[2].mm()];
    inside(frame, [dx, dy, dz], cavity_frame, reach, *doc)?;
    // The cavity is checked after it is built so that the region's own refusals come first,
    // and before the body is finished so that a cavity through a face is never a body.
    Ok(Made {
        body: asm.finish()?,
        faces: CavityFaces { block, cavity },
    })
}

/// Whether the cylinder bounding the turned region (radius `reach.rho`, heights `reach.h`
/// along the cavity frame's y axis through its origin) is inside the block by more than the
/// resolution, for each of the block's six faces.
fn inside(
    frame: &Frame,
    d: [f64; 3],
    cavity_frame: &Frame,
    reach: Reach,
    doc: Document,
) -> Result<(), MakeError> {
    let zone = doc.resolution().zone().mm();
    let axis = *cavity_frame.y();
    let o = cavity_frame.origin();
    // The block's faces in `BlockFaces` order: the outward normal and a point on each.
    let (ax, ay, az) = (*frame.x(), *frame.y(), *frame.z());
    let faces: [(Vec3, f64); 6] = {
        let at = |n: Vec3, along: f64| (n, (frame.origin() + n * along).to_vec().dot(n));
        [
            at(-az, 0.0),
            at(az, d[2]),
            at(-ay, 0.0),
            at(ax, d[0]),
            at(ay, d[1]),
            at(-ax, 0.0),
        ]
    };
    for (face, (n, offset)) in faces.into_iter().enumerate() {
        // The greatest `n . p` over the cylinder: the end disc facing `n` the most, and
        // its rim's farthest point along `n`.
        let along = n.dot(axis);
        let rim = reach.rho * (1.0 - along * along).max(0.0).sqrt();
        let centre = |h: f64| (o + axis * h).to_vec().dot(n);
        let top = centre(reach.h[0]).max(centre(reach.h[1])) + rim;
        let margin = offset - top;
        if margin.is_nan() || margin <= zone {
            return Err(MakeError::Refused(Refusal::Cavity(CavityFault::Outside {
                face,
                margin,
            })));
        }
    }
    Ok(())
}
