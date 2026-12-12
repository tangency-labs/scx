// Written for solidcorex. Apache-2.0.
//! [`hole`]: a simple, counterbored or countersunk hole, by one revolved tool and one
//! subtraction (research 86 §3.1, task `FE6a`; the pin has no hole feature).
//!
//! The hole is measured from a datum plane: `at`'s origin, its `z` axis pointing into the
//! material along the hole's axis. Diameters and depths are measured from that plane. The
//! tool is the hole's profile (radius, height along the axis) revolved about the axis. It is
//! carried back behind the datum plane (its run-on) by continuing its first wall, the
//! counterbore's cylinder or the plain hole's, so the hole meets the entry surface wherever
//! that is, a face tilted to the axis or a curved one included, and the diameters are those
//! on the datum plane. A datum plane inside the body therefore gives that wall continued up to
//! the surface. (The countersink's cone starts at the datum plane.)
//!
//! **How far the run-on goes** (PF3220; SolidCraft's `hole_run_on`, #10695). Only the
//! material the datum sits in is the hole's to cut behind the datum plane, not material
//! across air. Where the body reaches no further than the resolution behind the plane (its
//! faces' certified ranges along the axis say so), the run-on reaches across the body's box,
//! as before, at no extra cost. Otherwise the body is met with the run-on's column (the first
//! wall's cylinder over the box's reach behind the plane) in one Boolean, and the column's
//! lumps are read:
//!
//! - an *entry* lump holds the datum's origin (in it or on its boundary): the material the
//!   datum sits in, or the entry face's own rise about the axis where that face is tilted or
//!   curved. It is drilled;
//! - every other lump is not the hole's (a plate across a gap, a body floating over the
//!   entry face, a wall beside the hole standing on that face). It is kept.
//!
//! With no kept lump the run-on reaches across the box. Otherwise it ends halfway between the
//! highest entry point and the lowest kept one (heights along the axis behind the plane, from
//! the faces' certified ranges, so the entry is wholly inside the tool and the kept lumps
//! wholly outside it); with no entry lump and a kept lump nearer than two resolution zones, it
//! ends on the datum plane. Kept material at or below the entry's top cannot be parted from it
//! by a plane across the axis: [`CutCause::RunOnBlocked`]. SolidCraft cuts such material out
//! of its tools instead; that is not built here.

use std::collections::BTreeSet;

use scx_bodyq::{PointClass, classify_point, face_range_along};
use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, Face, FaceSide, RegionId};
use scx_make::{Turn, revolve};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_record::{ReadError, Record, Sink, Source, WriteError, tags};

use crate::cut::{CutCause, CutError, Order, Quantity, fail, size, span_along, subtract};
use crate::error::Stage;
use crate::exit::Featured;
use crate::params::{Feature, Params};

tags! {
    /// A hole shape's kind, for the parameter record.
    enum ShapeKind: "hole_shape" {
        Simple = 0, "simple";
        Counterbore = 1, "counterbore";
        Countersink = 2, "countersink";
    }
}

tags! {
    /// A hole depth's kind, for the parameter record.
    enum DepthKind: "hole_depth" {
        Blind = 0, "blind";
        Through = 1, "through";
    }
}

/// The hole's walls (lengths in mm, the angle in radians).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Shape {
    /// A cylinder of `diameter`.
    Simple {
        /// The hole's diameter.
        diameter: f64,
    },
    /// A cylinder of `diameter` with a wider cylinder from the datum plane down to
    /// `bore_depth`, whose floor is a flat annulus.
    Counterbore {
        /// The hole's diameter.
        diameter: f64,
        /// The counterbore's diameter, wider than the hole's.
        bore_diameter: f64,
        /// How deep the counterbore goes, shallower than a blind hole's depth.
        bore_depth: f64,
    },
    /// A cylinder of `diameter` with a cone widening to `sink_diameter` at the datum plane.
    Countersink {
        /// The hole's diameter.
        diameter: f64,
        /// The cone's diameter at the datum plane, wider than the hole's.
        sink_diameter: f64,
        /// The cone's included angle, in `(0, pi)`.
        angle: f64,
    },
}

/// How far the hole goes.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Depth {
    /// To a flat floor this far below the datum plane (the full depth, counterbore or
    /// countersink included).
    Blind(f64),
    /// Out of the body's far side.
    Through,
}

/// A hole: where, what shape, how deep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hole {
    /// The datum plane's frame: origin on the hole's axis, `z` along the axis into the
    /// material. The frame's `x` axis places the tool's seam.
    pub at: Frame,
    /// The walls.
    pub shape: Shape,
    /// How far.
    pub depth: Depth,
}

impl Record for Hole {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.at.put(w)?;
        let (kind, sizes) = match self.shape {
            Shape::Simple { diameter } => (ShapeKind::Simple, [diameter, 0.0, 0.0]),
            Shape::Counterbore {
                diameter,
                bore_diameter,
                bore_depth,
            } => (
                ShapeKind::Counterbore,
                [diameter, bore_diameter, bore_depth],
            ),
            Shape::Countersink {
                diameter,
                sink_diameter,
                angle,
            } => (ShapeKind::Countersink, [diameter, sink_diameter, angle]),
        };
        w.tag(kind);
        for v in sizes {
            w.f64(v)?;
        }
        match self.depth {
            Depth::Blind(d) => {
                w.tag(DepthKind::Blind);
                w.f64(d)
            }
            Depth::Through => {
                w.tag(DepthKind::Through);
                w.f64(0.0)
            }
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = Frame::take(r)?;
        let kind = r.tag::<ShapeKind>()?;
        let (a, b, c) = (r.f64()?, r.f64()?, r.f64()?);
        let shape = match kind {
            ShapeKind::Simple => Shape::Simple { diameter: a },
            ShapeKind::Counterbore => Shape::Counterbore {
                diameter: a,
                bore_diameter: b,
                bore_depth: c,
            },
            ShapeKind::Countersink => Shape::Countersink {
                diameter: a,
                sink_diameter: b,
                angle: c,
            },
        };
        let depth = match r.tag::<DepthKind>()? {
            DepthKind::Blind => Depth::Blind(r.f64()?),
            DepthKind::Through => {
                r.f64()?;
                Depth::Through
            }
        };
        Ok(Self { at, shape, depth })
    }
}

impl Params for Hole {
    const FEATURE: Feature = Feature::Hole;
}

/// The profile (radius, height) of the tool from `-lead` to `end`.
fn profile(
    shape: Shape,
    lead: f64,
    end: f64,
    blind: bool,
    floor: f64,
) -> Result<Vec<(f64, f64)>, CutError> {
    let f = Feature::Hole;
    let bad = |c| fail(f, Stage::Params, c);
    match shape {
        Shape::Simple { diameter } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            Ok(vec![(0.0, -lead), (r, -lead), (r, end), (0.0, end)])
        }
        Shape::Counterbore {
            diameter,
            bore_diameter,
            bore_depth,
        } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            let rb = 0.5 * size(f, Quantity::BoreDiameter, bore_diameter, floor)?;
            let cb = size(f, Quantity::BoreDepth, bore_depth, floor)?;
            if rb <= r + floor {
                return Err(bad(CutCause::Order(Order::NotWider)));
            }
            if blind && cb >= end - floor {
                return Err(bad(CutCause::Order(Order::NotShallower)));
            }
            Ok(vec![
                (0.0, -lead),
                (rb, -lead),
                (rb, cb),
                (r, cb),
                (r, end),
                (0.0, end),
            ])
        }
        Shape::Countersink {
            diameter,
            sink_diameter,
            angle,
        } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            let rc = 0.5 * size(f, Quantity::SinkDiameter, sink_diameter, floor)?;
            if !(angle.is_finite() && angle > 0.0 && angle < core::f64::consts::PI) {
                return Err(bad(CutCause::Size {
                    what: Quantity::SinkAngle,
                    value: angle,
                }));
            }
            if rc <= r + floor {
                return Err(bad(CutCause::Order(Order::NotWider)));
            }
            let t = scx_num::fmath::tan(0.5 * angle);
            let cone = (rc - r) / t;
            if !(cone.is_finite() && cone > floor) || (blind && cone >= end - floor) {
                return Err(bad(CutCause::Order(Order::NotShallower)));
            }
            Ok(vec![(0.0, 0.0), (rc, 0.0), (r, cone), (r, end), (0.0, end)])
        }
    }
}

/// `body` with the hole cut: one revolved tool, one subtraction, then the contract.
/// The input is unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`](crate::FeatureError::Op) with a [`CutCause`]: a size that is not
/// finite and above the resolution, a counterbore or countersink not wider than the hole or
/// not shallower than a blind depth, and an angle outside `(0, pi)` at [`Stage::Params`]; an
/// unbounded body at [`Stage::Params`]; the tool's refusal at [`Stage::Make`]; the
/// subtraction's at [`Stage::Boolean`], where a hole that removes nothing is
/// [`CutCause::Misses`]. [`FeatureError::Contract`](crate::FeatureError::Contract) when the
/// result fails the contract.
pub fn hole(body: &Brep, hole: &Hole, cx: &mut Cx<'_>) -> Result<Featured<NoItems>, CutError> {
    let t = tool(body, hole, cx)?;
    subtract(Feature::Hole, body, &t, cx)
}

/// The hole's tool against `body`: the revolved profile, run on behind the datum plane as
/// the module says and, for a through hole, reaching across `body`'s box ahead of it.
/// [`hole`] subtracts it; a pattern unites many.
pub(crate) fn tool(body: &Brep, hole: &Hole, cx: &mut Cx<'_>) -> Result<Brep, CutError> {
    let f = Feature::Hole;
    let floor = cx.doc.resolution().zone().mm();
    let (lead, ahead) = span_along(f, body, hole.at.origin(), hole.at.z(), floor)?;
    let (end, blind) = match hole.depth {
        Depth::Blind(d) => (size(f, Quantity::Depth, d, floor)?, true),
        Depth::Through => (ahead, false),
    };
    let points = profile(hole.shape, lead, end, blind, floor)?;
    // The first wall's radius, where the tool runs on behind the datum plane.
    let points = match points.get(1) {
        Some(&(wall, h)) if h < 0.0 => {
            let lead = run_on(body, &hole.at, wall, lead, floor, cx)?;
            profile(hole.shape, lead, end, blind, floor)?
        }
        _ => points,
    };
    revolved(&points, &hole.at, cx)
}

/// The tool of `points` (radius, height along `at`'s z axis) revolved about that axis.
fn revolved(points: &[(f64, f64)], at: &Frame, cx: &mut Cx<'_>) -> Result<Brep, CutError> {
    let f = Feature::Hole;
    let segments = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect();
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| fail(f, Stage::Make, CutCause::Make(e.into())))?;
    // The revolve turns about its frame's y axis in its x, y plane: y is the hole's axis and
    // x the seam, so z is x cross y, the hole's y axis reversed.
    let (x, y) = (*at.x(), at.y());
    let place = Frame::new(at.origin(), Vec3::from(-y), x)
        .ok_or_else(|| fail(f, Stage::Params, CutCause::Frame))?;
    revolve(&region, &place, Turn::Full, cx)
        .map(|made| made.body)
        .map_err(|e| fail(f, Stage::Make, CutCause::Make(e)))
}

/// How far the tool runs on behind the datum plane `at` (see the module): `lead`, the reach
/// across `body`'s box, where nothing but the datum's own material lies behind the plane
/// within the first wall's `radius`; else halfway from the entry's top to the kept material's
/// lowest point. `zone` is the resolution's.
fn run_on(
    body: &Brep,
    at: &Frame,
    radius: f64,
    lead: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<f64, CutError> {
    let f = Feature::Hole;
    let query = |e| fail(f, Stage::Make, CutCause::Query(e));
    // Heights behind the plane: along -z, from the plane.
    let back = -at.z().as_vec();
    let base = back.dot(at.origin().to_vec());
    let behind = |face: Face<'_>| face_range_along(face, back).map(|r| r - Ivl::from(base));
    let mut reach = f64::NEG_INFINITY;
    for face in body.faces() {
        reach = reach.max(behind(face).map_err(query)?.hi);
    }
    if reach <= zone {
        return Ok(lead);
    }
    // perf: one Boolean of the body with the run-on's column, and a range read per face of
    // the result, on every hole whose body reaches behind its datum plane (PF3220).
    let column = revolved(
        &[(0.0, -lead), (radius, -lead), (radius, 0.0), (0.0, 0.0)],
        at,
        cx,
    )?;
    let met = boolean(body, &column, BooleanOp::Intersect, cx)
        .map_err(|e| fail(f, Stage::Make, CutCause::Boolean(e)))?
        .body;
    let mut budget = cx.budget();
    let mut entry: BTreeSet<RegionId> =
        match classify_point(&met, at.origin(), &mut budget, cx.stop).map_err(query)? {
            PointClass::In(r) => BTreeSet::from([r]),
            PointClass::On(e) => lumps_at(&met, e),
            // A class this crate does not read places the origin in no lump.
            _ => BTreeSet::new(),
        };
    entry.retain(|&r| met.lumps().any(|l| l == r));
    let (mut top, mut low) = (0.0_f64, f64::INFINITY);
    for lump in met.lumps() {
        let Some(region) = met.region(lump) else {
            continue;
        };
        let mut span: Option<Ivl> = None;
        for shell in region.shells() {
            for (face, _) in shell.faces() {
                let r = behind(face).map_err(query)?;
                span = Some(span.map_or(r, |s| Ivl::new(s.lo.min(r.lo), s.hi.max(r.hi))));
            }
        }
        let Some(span) = span else { continue };
        if entry.contains(&lump) {
            top = top.max(span.hi);
        } else {
            low = low.min(span.lo);
        }
    }
    if !low.is_finite() {
        return Ok(lead);
    }
    if low - top > 2.0 * zone {
        Ok(0.5 * (top + low))
    } else if entry.is_empty() {
        Ok(0.0)
    } else {
        Err(fail(f, Stage::Make, CutCause::RunOnBlocked))
    }
}

/// The lumps of `body` with `e` on their boundary.
fn lumps_at(body: &Brep, e: Entity) -> BTreeSet<RegionId> {
    let faces: Vec<_> = match e {
        Entity::Face(x) => vec![x],
        Entity::Edge(x) => body
            .edge(x)
            .into_iter()
            .flat_map(|x| x.fins().map(|fin| fin.face))
            .collect(),
        Entity::Vertex(x) => body
            .vertex(x)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
            .flat_map(|x| x.fins().map(|fin| fin.face))
            .collect(),
        _ => Vec::new(),
    };
    faces
        .into_iter()
        .filter_map(|x| body.face(x))
        .flat_map(|face| [FaceSide::Front, FaceSide::Back].map(|side| face.shell(side).region()))
        .map(scx_brep::Region::id)
        .collect()
}
