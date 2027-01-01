// Written for solidcorex. Apache-2.0.
//! Standalone cubic triangles. One face holds all the rows that index the same control net.

use core::fmt;

use scx_brep::op::Cx;
use scx_num::error::ErrorKind;
use scx_num::key_bits;
use scx_num::vector3d::Point3;
use scx_p21::Writer;
use scx_p21::exchange::{FileName, Instance, Param};
use scx_p21::protocol::Ap242Edition;

use super::{
    File, Part, WriteError, application, context, finish, mesh, product, product_name, r, refs, s,
    units,
};
use crate::tessellated::{Counted, CubicOrder, MAX_COORDINATE, MAX_VERTICES};

/// Why [`write_cubic_face`] refused a control net or its destination.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CubicCause {
    /// Edition 1 has no cubic Bézier triangulated face.
    Edition,
    /// The point list or the list of patches is empty.
    Empty,
    /// A count is above the corresponding reader limit.
    TooMany(Counted),
    /// A point has a non-finite coordinate or one of magnitude 1e9 mm or more.
    Coordinate {
        /// Its zero-based position in the point list.
        point: usize,
    },
    /// A pole names a missing point. All three numbers are zero-based, before permutation.
    Index {
        /// The patch in the input.
        patch: usize,
        /// The pole in barycentric order.
        pole: usize,
        /// The index given for that pole.
        index: u32,
    },
    /// All four poles of a side are at one place.
    Collapsed {
        /// The patch in the input.
        patch: usize,
        /// The side: 0 from pole 0 to 3, 1 from 3 to 6, 2 from 6 to 0.
        side: usize,
    },
    /// Two sides run through the same four places in the same direction: the patches face
    /// opposite ways, lie over each other, or are more than two at the side.
    SameDirection {
        /// The later patch in the input.
        patch: usize,
        /// Its side, numbered as in [`Self::Collapsed`].
        side: usize,
        /// The earlier patch, or the same one.
        other: usize,
    },
    /// Two patches meet along two of their sides, or two sides of one patch are joined. At the
    /// corner between those sides nothing is left of a mesh: two triangles with the same three
    /// corners, or one with two corners at one place.
    TwoSides {
        /// The later patch in the input.
        patch: usize,
        /// The earlier patch, or the same one.
        other: usize,
    },
}

impl CubicCause {
    /// The class of the error.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Edition => ErrorKind::Unsupported,
            Self::TooMany(_) => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Edition => "step_write_cubic_edition",
            Self::Empty => "step_write_cubic_empty",
            Self::TooMany(_) => "step_write_cubic_too_many",
            Self::Coordinate { .. } => "step_write_cubic_coordinate",
            Self::Index { .. } => "step_write_cubic_index",
            Self::Collapsed { .. } => "step_write_cubic_collapsed",
            Self::SameDirection { .. } => "step_write_cubic_same_direction",
            Self::TwoSides { .. } => "step_write_cubic_two_sides",
        }
    }
}

impl fmt::Display for CubicCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Edition => f.write_str("a cubic face needs AP242 edition 2 or later"),
            Self::Empty => f.write_str("the face needs points and at least one patch"),
            Self::TooMany(_) => f.write_str("the face has too many points or patches"),
            Self::Coordinate { point } => write!(
                f,
                "point {point} has a coordinate outside the reader's range"
            ),
            Self::Index { patch, pole, index } => write!(
                f,
                "pole {pole} of patch {patch} names missing point {index}"
            ),
            Self::Collapsed { patch, side } => {
                write!(
                    f,
                    "side {side} of patch {patch} is drawn together to a point"
                )
            }
            Self::SameDirection { patch, side, other } => write!(
                f,
                "side {side} of patch {patch} runs the same way as one of patch {other}"
            ),
            Self::TwoSides { patch, other } if patch == other => {
                write!(f, "two sides of patch {patch} are joined to each other")
            }
            Self::TwoSides { patch, other } => {
                write!(f, "patch {patch} meets patch {other} along two sides")
            }
        }
    }
}

impl std::error::Error for CubicCause {}

/// The most patches of a face: the reader counts three corners for each, before it welds any.
const MAX_PATCHES: usize = MAX_VERTICES / 3;

/// How many points are looked at between two looks at the caller's stop.
const BLOCK: usize = 4096;

/// The poles of the three sides of a patch, each on from the last.
const SIDES: [[usize; 4]; 3] = [[0, 1, 2, 3], [3, 4, 5, 6], [6, 7, 8, 0]];

/// Refuses what [`cubic_mesh`](crate::tessellated::cubic_mesh) reads at no distance: a side
/// drawn together, one that two patches run through the same way, and patches that meet
/// along two sides. Points at the same place count as one, as they do in its weld. The
/// indices of `patches` are in `points`.
fn fits(
    points: &[Point3],
    patches: &[[u32; 10]],
    running: &dyn Fn() -> Result<(), WriteError>,
) -> Result<(), WriteError> {
    let refused = |cause| Err(WriteError::Cubic(cause));
    // Each point's place: the least index of a point there. -0 is one with 0.
    let bits = |p: &Point3| p.to_array().map(key_bits);
    let mut by_place: Vec<_> = points.iter().map(bits).zip(0_u32..).collect();
    by_place.sort_unstable();
    running()?;
    let mut place = vec![0_u32; points.len()];
    for same in by_place.chunk_by(|a, b| a.0 == b.0) {
        for &(_, i) in same {
            if let (Some(p), Some(&(_, least))) = (place.get_mut(i as usize), same.first()) {
                *p = least;
            }
        }
    }
    drop(by_place);
    let at = |row: &[u32; 10], pole: usize| {
        let index = *row.get(pole)?;
        place.get(index as usize).copied()
    };
    let sides_of = |row: &[u32; 10]| SIDES.map(|s| s.map(|pole| at(row, pole)));
    let mut sides = Vec::with_capacity(3 * patches.len());
    for (patch, row) in patches.iter().enumerate() {
        running()?;
        for (side, poles) in sides_of(row).into_iter().enumerate() {
            if poles.iter().all(|p| *p == poles[0]) {
                return refused(CubicCause::Collapsed { patch, side });
            }
            sides.push((poles, patch, side));
        }
    }
    sides.sort_unstable();
    running()?;
    let twice = sides.array_windows().filter(|[a, b]| a.0 == b.0);
    if let Some((patch, side, other)) = twice.map(|[a, b]| (b.1, b.2, a.1)).min() {
        return refused(CubicCause::SameDirection { patch, side, other });
    }
    // No side is there twice now, so at most one patch is across each. A side can be its own
    // way back: the patch is folded shut along it, which a mesh can show.
    for (patch, row) in patches.iter().enumerate() {
        running()?;
        let [a, b, c] = SIDES.map(|s| {
            let mut poles = s.map(|pole| at(row, pole));
            let there = poles;
            poles.reverse();
            let found = sides.binary_search_by(|s| s.0.cmp(&poles)).ok();
            let across = found.and_then(|k| sides.get(k)).map(|s| s.1);
            across.filter(|_| poles != there)
        });
        let own = [a, b, c].contains(&Some(patch)).then_some(patch);
        let twice = if a == b || a == c {
            a
        } else {
            b.filter(|_| b == c)
        };
        if let Some(other) = own.or(twice).filter(|other| *other <= patch) {
            return refused(CubicCause::TwoSides { patch, other });
        }
    }
    Ok(())
}

/// Write one `CUBIC_BEZIER_TRIANGULATED_FACE` as a part's entire shape in AP242 editions
/// 2 to 4. Returns the file and the entity number to pass to
/// [`cubic_mesh`](crate::tessellated::cubic_mesh) with scale 1 and the same `order`.
///
/// Each patch indexes `points` (in millimetres) **from zero**, in the barycentric order
/// 300, 210, 120, 030, 021, 012, 003, 102, 201, 111. Use the same four indices in reverse
/// for a neighbouring patch's opposite edge. [`CubicOrder`] places the poles into the
/// ten file slots. The indices in the file start at one. It records no pole order.
///
/// All poles are written as given. A pole may be named twice. What no distance could make
/// a mesh of is refused: a side drawn together to a point, two sides through the same
/// places in the same direction, and patches that meet along two sides, as the two halves
/// of a pillow do. The writer neither facets the patches nor looks for others that cross,
/// overlap in part or meet in no more than a corner, nor whether they bound a volume. The
/// context states the document resolution.
///
/// # Errors
///
/// [`WriteError::Cubic`] for edition 1, missing points or patches, an invalid coordinate
/// or index, patches that do not fit together as said above, more than [`MAX_VERTICES`]
/// points, or more patches than a third of that, the most the reader takes.
/// [`WriteError::Cancelled`] if stopped and [`WriteError::Exchange`] for a Part 21 error.
pub fn write_cubic_face(
    name: &str,
    points: &[Point3],
    patches: &[[u32; 10]],
    order: CubicOrder,
    edition: Ap242Edition,
    cx: &Cx<'_>,
) -> Result<(File, u64), WriteError> {
    let running = || super::scan::go_on(&|| cx.stop.is_set());
    running()?;
    if edition == Ap242Edition::First {
        return Err(WriteError::Cubic(CubicCause::Edition));
    }
    if points.is_empty() || patches.is_empty() {
        return Err(WriteError::Cubic(CubicCause::Empty));
    }
    if points.len() > MAX_VERTICES {
        return Err(WriteError::Cubic(CubicCause::TooMany(Counted::Points)));
    }
    if patches.len() > MAX_PATCHES {
        return Err(WriteError::Cubic(CubicCause::TooMany(Counted::Triangles)));
    }
    // Check the whole input before allocating any of the lists in the exchange.
    for (point, p) in points.iter().enumerate() {
        if point % BLOCK == 0 {
            running()?;
        }
        if !p.to_array().iter().all(|v| v.abs() < MAX_COORDINATE) {
            return Err(WriteError::Cubic(CubicCause::Coordinate { point }));
        }
    }
    for (patch, row) in patches.iter().enumerate() {
        running()?;
        for (pole, &index) in row.iter().enumerate() {
            if index as usize >= points.len() {
                return Err(WriteError::Cubic(CubicCause::Index { patch, pole, index }));
            }
        }
    }
    fits(points, patches, &running)?;

    let mut w = Writer::new();
    let (pctx, pdctx) = application(&mut w, edition)?;
    let unit_ids = units(&mut w)?;
    let ctx = context(&mut w, unit_ids, cx.doc.resolution().zone().mm())?;
    let part = Part {
        name,
        ..Part::default()
    };
    let label = product_name(&part);
    let [prod, _, _, shape] = product(&mut w, &part, &label, pctx, pdctx)?;
    let list = mesh::coordinates(&mut w, points)?;
    let mut rows = Vec::with_capacity(patches.len());
    for patch in patches {
        running()?;
        let row = order.in_slots(patch).map(|i| Param::Int(i64::from(i) + 1));
        rows.push(Param::List(row.into()));
    }
    let face = w.add_distinct(Instance::simple(
        "CUBIC_BEZIER_TRIANGULATED_FACE",
        vec![
            s(name),
            r(list),
            Param::Int(points.len() as i64),
            Param::List(Vec::new()),
            Param::Unset,
            Param::List(rows),
        ],
    ))?;
    let rep = w.add_distinct(Instance::simple(
        "TESSELLATED_SHAPE_REPRESENTATION",
        vec![s(&label), refs(&[face]), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![r(shape), r(rep)],
    ))?;
    w.add_distinct(Instance::simple(
        "PRODUCT_RELATED_PRODUCT_CATEGORY",
        vec![s("part"), s(""), refs(&[prod])],
    ))?;
    running()?;
    let file_name = FileName {
        name: label,
        author: vec![String::new()],
        organization: vec![String::new()],
        ..FileName::default()
    };
    let file = finish(
        w,
        edition,
        &file_name,
        vec!["Cubic Bezier triangles".to_owned()],
        false,
        &|| cx.stop.is_set(),
    )?;
    running()?;
    Ok((file, face))
}
