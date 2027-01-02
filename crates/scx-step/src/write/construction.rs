// Written for solidcorex. Apache-2.0.
//! Supplemental geometry of a part, in its own frame (CAx-IF Supplemental Geometry 1.3).

use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};

use super::{WriteError, axis_item, geometry, r, refs, s};

/// One named construction item in the part's coordinates, in millimetres. Each entry in
/// [`Part::construction`](super::Part::construction) has its own identity, even where another
/// has the same name and geometry.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Construction<'a> {
    /// An unbounded plane. The frame's z axis is its normal.
    Plane {
        /// The plane's name.
        name: &'a str,
        /// Where the plane lies.
        frame: Frame,
    },
    /// A directed axis.
    Axis {
        /// The axis's name.
        name: &'a str,
        /// A point on it.
        origin: Point3,
        /// Its direction.
        direction: UnitVec3,
    },
    /// A reference point.
    Point {
        /// The point's name.
        name: &'a str,
        /// Its position.
        position: Point3,
    },
}

impl Construction<'_> {
    fn write(self, w: &mut Writer) -> Result<u64, P21Error> {
        let item = match self {
            Self::Plane { name, frame } => {
                let at = axis_item(w, "", &frame)?;
                Instance::simple("PLANE", vec![s(name), r(at)])
            }
            Self::Axis {
                name,
                origin,
                direction,
            } => {
                let point = p42::point(w, geometry::pt(origin))?;
                let along = p42::direction(w, geometry::arr(*direction))?;
                Instance::simple("AXIS1_PLACEMENT", vec![s(name), r(point), r(along)])
            }
            Self::Point { name, position } => {
                let xyz = geometry::pt(position)
                    .into_iter()
                    .map(Param::Real)
                    .collect();
                Instance::simple("CARTESIAN_POINT", vec![s(name), Param::List(xyz)])
            }
        };
        w.add_distinct(item)
    }
}

/// The items written, by their places in the part's list, and the representation that has them.
#[derive(Default)]
pub(super) struct Out {
    pub rep: Option<u64>,
    pub items: Vec<u64>,
}

/// Tie the list to the part's shape, even when that shape has no bodies. An item needs no shape
/// aspect or presentation; PMI on one names it here.
pub(super) fn write(
    w: &mut Writer,
    part: usize,
    items: &[Construction<'_>],
    shape: u64,
    ctx: u64,
    stop: &Stop,
) -> Result<Out, WriteError> {
    if items.is_empty() {
        return Ok(Out::default());
    }
    let mut ids = Vec::with_capacity(items.len());
    for (item, entry) in items.iter().enumerate() {
        if stop.is_set() {
            return Err(WriteError::Cancelled);
        }
        ids.push(entry.write(w).map_err(|error| WriteError::Construction {
            part,
            item,
            error: Box::new(error),
        })?);
    }
    let rep = Some(supplemental(w, shape, ctx, &ids)?);
    Ok(Out { rep, items: ids })
}

/// A list beside the shape, also used for the geometry identified with a PMI aspect.
pub(super) fn supplemental(
    w: &mut Writer,
    shape: u64,
    ctx: u64,
    ids: &[u64],
) -> Result<u64, P21Error> {
    let rep = w.add_distinct(Instance::simple(
        "CONSTRUCTIVE_GEOMETRY_REPRESENTATION",
        vec![s("supplemental geometry"), refs(ids), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP",
        vec![s("supplemental geometry"), s(""), r(shape), r(rep)],
    ))?;
    Ok(rep)
}
