// Written for solidcorex. Apache-2.0.
//! The block: a box with its corner on the frame's origin and its extents along the
//! frame's axes.

use scx_brep::op::Cx;

use scx_brep::{Document, FaceId, VertexId};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{self, Defect, Dimension, MakeError};

/// The faces of a [`block`] by role.
///
/// "Bottom" and "top" are the faces on the frame's `z = 0` and `z = size z`; the sides run
/// counter-clockwise about the frame's z axis, starting at the face on `y = 0`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BlockFaces {
    /// The face on `z = 0`, its normal `-z`.
    pub bottom: FaceId,
    /// The face on `z = size z`, its normal `+z`.
    pub top: FaceId,
    /// The faces on `y = 0` (normal `-y`), `x = size x` (`+x`), `y = size y` (`+y`) and
    /// `x = 0` (`-x`).
    pub sides: [FaceId; 4],
}

/// The corners of the block in the pin's order, each written as the binary literal `0bxyz` (a
/// bit set when the corner is at the far end of that axis): the order solidcore's record
/// gives SolidCraft's box (an extruded rectangle, `kernel-solidcore` `build::box_solid`),
/// measured by a pin probe (PF4812), so a face, edge or vertex picked by index on a box the
/// pin made is the same one here.
const CORNERS: [u8; 8] = [0b011, 0b001, 0b101, 0b111, 0b110, 0b010, 0b000, 0b100];

/// The edges in the pin's order, each from corner to corner (indices into [`CORNERS`]) in
/// the direction the pin's runs: the top's ring, the `+y` side's three new edges, then the
/// `-x`, `-y` and `+x` sides', the bottom's last.
const EDGES: [[usize; 2]; 12] = [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 0],
    [4, 3],
    [4, 5],
    [5, 0],
    [5, 6],
    [6, 1],
    [6, 7],
    [7, 2],
    [7, 4],
];

/// One face of the block: the corners of its ring (indices into [`CORNERS`]), running
/// counter-clockwise about its outward normal; that normal as an axis and a sign; and the
/// two corners (`0bxyz`) its plane's frame is placed on, its origin and the direction of
/// its x axis.
struct Role {
    ring: [usize; 4],
    axis: Axis,
    outward: f64,
    plane: [u8; 2],
}

/// The faces in the pin's order (PF4812): top `+z`, `+y`, `-x`, `-y`, `+x`, bottom `-z`.
const ROLES: [Role; 6] = [
    Role {
        ring: [0, 1, 2, 3],
        axis: Axis::Z,
        outward: 1.0,
        plane: [0b001, 0b101],
    },
    Role {
        ring: [0, 3, 4, 5],
        axis: Axis::Y,
        outward: 1.0,
        plane: [0b110, 0b010],
    },
    Role {
        ring: [0, 5, 6, 1],
        axis: Axis::X,
        outward: -1.0,
        plane: [0b010, 0b000],
    },
    Role {
        ring: [1, 6, 7, 2],
        axis: Axis::Y,
        outward: -1.0,
        plane: [0b000, 0b100],
    },
    Role {
        ring: [2, 7, 4, 3],
        axis: Axis::X,
        outward: 1.0,
        plane: [0b100, 0b110],
    },
    Role {
        ring: [4, 7, 6, 5],
        axis: Axis::Z,
        outward: -1.0,
        plane: [0b000, 0b010],
    },
];

/// The block at `frame`: the box `[0, size x] x [0, size y] x [0, size z]` in the frame's
/// coordinates, built with its topology known: 8 vertices, 12 edges and 6 planar faces, each
/// edge made once, with exact pcurves, and the solid and outside regions decided. Its
/// faces, edges and vertices are numbered as the pin numbers a box (PF4812, measured by a
/// pin probe): the faces top `+z`, `+y`, `-x`, `-y`, `+x`, bottom `-z`.
///
/// # Errors
///
/// [`Refusal::Size`](crate::Refusal::Size) for a size that is not finite and above the document's resolution;
/// [`MakeError::Defect`] if the body the constructor builds is refused by `finish`;
/// [`MakeError::Full`] if a table runs out of ids.
pub fn block(
    frame: &Frame,
    size: [Length; 3],
    cx: &mut Cx<'_>,
) -> Result<Made<BlockFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let mut asm = Assembly::new(doc)?;
    let faces = block_into(&mut asm, frame, size, *doc)?;
    Ok(Made {
        body: asm.finish()?,
        faces,
    })
}

/// The six faces of the block written into `asm`, with the solid and outside shells it is
/// at (the faces' sides are `asm`'s current ones): what [`block`] makes, and what a body with
/// a hollow ([`block_with_cavity`](crate::block_with_cavity)) starts from.
pub(crate) fn block_into(
    asm: &mut Assembly<'_>,
    frame: &Frame,
    size: [Length; 3],
    doc: Document,
) -> Result<BlockFaces, MakeError> {
    let floor = doc.resolution().zone();
    let [dx, dy, dz] = [
        error::size(Dimension::X, size[0], floor)?,
        error::size(Dimension::Y, size[1], floor)?,
        error::size(Dimension::Z, size[2], floor)?,
    ];
    let (ax, ay, az): (Vec3, Vec3, Vec3) = (*frame.x(), *frame.y(), *frame.z());
    // Differences of already placed points lose the direction of a short
    // edge far from the origin. Form displacements in the block frame.
    let step = |from: u8, to: u8| {
        let bit = |b: u8| f64::from(to >> b & 1) - f64::from(from >> b & 1);
        ax * (bit(2) * dx) + ay * (bit(1) * dy) + az * (bit(0) * dz)
    };
    let point = |bits: u8| -> Point3 { frame.origin() + step(0, bits) };
    // Vertices, then edges, then faces, each in the pin's order: ids run in the order made.
    let mut vertices = Vec::with_capacity(CORNERS.len());
    for bits in CORNERS {
        vertices.push(asm.vertex(point(bits))?);
    }
    let vertex = |i: usize| -> Result<VertexId, MakeError> {
        vertices
            .get(i)
            .copied()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))
    };
    let corner = |i| {
        CORNERS
            .get(i)
            .copied()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))
    };
    for [a, b] in EDGES {
        asm.line_by(vertex(a)?, vertex(b)?, step(corner(a)?, corner(b)?))?;
    }
    let mut faces = [None; 6];
    for (slot, role) in faces.iter_mut().zip(&ROLES) {
        let mut uses = Vec::with_capacity(4);
        for (&a, &b) in role.ring.iter().zip(role.ring.iter().cycle().skip(1)) {
            uses.push(asm.line(vertex(a)?, vertex(b)?)?);
        }
        let [p0, p1] = role.plane.map(point);
        let normal = match role.axis {
            Axis::X => ax,
            Axis::Y => ay,
            Axis::Z => az,
        } * role.outward;
        let plane = Frame::new(p0, normal, p1 - p0).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        *slot = Some(asm.face(Surface::Plane(Plane::new(plane)), &[uses])?);
    }
    let [
        Some(top),
        Some(py),
        Some(nx),
        Some(ny),
        Some(px),
        Some(bottom),
    ] = faces
    else {
        return Err(MakeError::Defect(Defect::PlaneFrame));
    };
    Ok(BlockFaces {
        bottom,
        top,
        sides: [ny, px, py, nx],
    })
}
