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
//! across air. Where no face of the body reaches into the run-on's column further than the
//! resolution behind the plane (its faces' certified ranges along the axis and across it say
//! so: SolidCraft's `boxes_apart`), the run-on reaches across the body's box, as before, at
//! no extra Boolean. Otherwise the body is met with the run-on's column (the first
//! wall's cylinder over the box's reach behind the plane) in one Boolean, and the column's
//! lumps are read:
//!
//! - an *entry* lump holds the datum's origin (in it or on its boundary): the material the
//!   datum sits in, or the entry face's own rise about the axis where that face is tilted or
//!   curved. It is drilled;
//! - where the origin lies in the body's air (the axis of a hole already drilled), a lump
//!   whose face on the datum plane closes round the origin (the origin is in that face's
//!   opening) and reaches the first wall all round (its outline is the column's cap circle) is
//!   the entry too: the material the datum would sit in but for a narrower hole. A datum on
//!   the floor of a narrower pocket sits on the body, not in its air, so the pocket's ring is
//!   kept, as a slot's walls are; so is a tube standing on the plane that stops short of the
//!   first wall, whatever lies ahead of the datum;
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
//!
//! So "a datum plane inside the body" continues the wall up to the surface only where the
//! origin is in material, on it, or in an opening the material on the datum plane closes
//! round. An origin in air that nothing closes round takes no run-on through rising
//! material beside it: a hole on a tilted or curved face, centred on a narrower hole already
//! drilled there, leaves the face's rise above the datum plane standing (the entry face's
//! own rise cannot be told from a wall beside the hole there; PF3220 "Not done (e)").

use std::collections::BTreeSet;

use scx_bodyq::{
    PointClass, box_along, classify_point, face_range_along, point_within_face_outline,
};
use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Entity, Face, FaceSide, RegionId};
use scx_curve::Curve;
use scx_make::{Turn, revolve};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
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
    // Across the axis: along the frame's x and y, from the axis.
    let (x, y) = (at.x().as_vec(), at.y().as_vec());
    let o = at.origin().to_vec();
    let across =
        |face: Face<'_>, d: Vec3| face_range_along(face, d).map(|r| r - Ivl::from(d.dot(o)));
    let wide = Ivl::new(-radius, radius);
    let mut rises = false;
    for face in body.faces() {
        // A face reaches the column only if its box does (SolidCraft's `boxes_apart`): it
        // rises past the resolution behind the plane, and its ranges across the axis meet
        // the first wall's. Material in the column above the resolution has its exit along
        // the axis's direction on such a face, so faces that fail cannot hold any. The face's
        // stored box is read first; the certified ranges (tighter on a curved face) only
        // where the box does not decide.
        let misses = |r: Ivl| r.hi < wide.lo || wide.hi < r.lo;
        if let Some(bx) = face.bounding_box() {
            let from = |d: Vec3| box_along(bx, d) - Ivl::from(d.dot(o));
            if from(back).hi <= zone || misses(from(x)) || misses(from(y)) {
                continue;
            }
        }
        if behind(face).map_err(query)?.hi <= zone
            || misses(across(face, x).map_err(query)?)
            || misses(across(face, y).map_err(query)?)
        {
            continue;
        }
        rises = true;
        break;
    }
    if !rises {
        return Ok(lead);
    }
    // perf: one Boolean of the body with the run-on's column, and a range read per face of
    // the result, on every hole whose body reaches into the column behind its datum plane
    // (PF3220; +6.7% on the slanted-hole test).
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
    let mut spans = Vec::new();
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
        if let Some(span) = span {
            spans.push((lump, span));
        }
    }
    let parted = |entry: &BTreeSet<RegionId>| {
        let (mut top, mut low) = (0.0_f64, f64::INFINITY);
        for (lump, span) in &spans {
            if entry.contains(lump) {
                top = top.max(span.hi);
            } else {
                low = low.min(span.lo);
            }
        }
        (top, low)
    };
    let (mut top, mut low) = parted(&entry);
    if entry.is_empty() && low.is_finite() && low - top <= 2.0 * zone {
        // The origin is in no lump. If it is in the body's air and material on the datum
        // plane closes round it (the axis of a hole already drilled), that material is the
        // datum's: see the module.
        entry = enclosing(body, &met, at, radius, zone, cx)?;
        (top, low) = parted(&entry);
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

/// The lumps of `met` (the body met with the run-on's column) that close round the datum's
/// origin on the datum plane, where that origin lies in `body`'s air: a lump with a face on
/// the plane (within the resolution's `zone` of it) whose outline holds the origin, so the
/// origin is in one of that face's openings, and whose outline is the column's cap circle
/// (every outer edge a circle of the first wall's `radius` about the axis), so the face
/// reaches the first wall all round. Empty where the origin is in or on `body`.
fn enclosing(
    body: &Brep,
    met: &Brep,
    at: &Frame,
    radius: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<RegionId>, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let mut budget = cx.budget();
    let o = at.origin();
    let in_air = match classify_point(body, o, &mut budget, cx.stop).map_err(query)? {
        PointClass::In(r) => body.region(r).is_some_and(|r| !r.is_solid()),
        // On the body, or a class this crate does not read: not in its air.
        _ => false,
    };
    let mut found = BTreeSet::new();
    if !in_air {
        return Ok(found);
    }
    let n = at.z().as_vec();
    let base = n.dot(o.to_vec());
    let tol = Length::from_mm(zone);
    for lump in met.lumps() {
        let Some(region) = met.region(lump) else {
            continue;
        };
        'faces: for shell in region.shells() {
            for (face, _) in shell.faces() {
                let r = face_range_along(face, n).map_err(query)? - Ivl::from(base);
                if r.lo < -zone || r.hi > zone {
                    continue;
                }
                // A tube or a boss standing on the plane that stops short of the first wall
                // is not the material the datum would sit in: material ahead of the datum
                // decides nothing about it (PF3220 review 2: E2b, E3).
                if !reaches_wall(face, at, radius, zone) {
                    continue;
                }
                let held = point_within_face_outline(met, face.id(), o, tol, &mut budget, cx.stop)
                    .map_err(query)?;
                if held.is_some() {
                    found.insert(lump);
                    break 'faces;
                }
            }
        }
    }
    Ok(found)
}

/// Whether `face`'s outer loop is the column's cap: every edge of it a circle of the first
/// wall's `radius` about the datum's axis (within `zone`), so the face reaches the wall all
/// round.
fn reaches_wall(face: Face<'_>, at: &Frame, radius: f64, zone: f64) -> bool {
    let Some(outer) = face.loops().next() else {
        return false;
    };
    let (o, n) = (at.origin().to_vec(), at.z().as_vec());
    let mut any = false;
    for u in outer.uses() {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = u.edge().shape()
        else {
            return false;
        };
        let d = c.frame().origin().to_vec() - o;
        let off_axis = (d - n * d.dot(n)).length();
        if (c.radius().mm() - radius).abs() > zone || off_axis > zone || d.dot(n).abs() > zone {
            return false;
        }
        any = true;
    }
    any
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
