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
//! the surface. The countersink's
//! first wall is its cone's rim, carried back as a cylinder (PF3184), so a countersink on a
//! tilted or curved face, or from a datum inside the body, meets the entry surface as the
//! other shapes do.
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
//! - an *entry* lump holds the datum's origin (in it, or on its boundary where the axis goes
//!   into the material there: PF3182): the material the datum sits in, or the entry face's
//!   own rise about the axis where that face is tilted or curved. It is drilled, up to where
//!   it first comes back after air along the axis (PF3181, below);
//! - where the origin is on the body's boundary and enters it, a lump with a piece of a start
//!   face, a face the datum sits on that leans against the axis there (the same surface,
//!   material on the same side, the piece leaning against the axis too), is that face's
//!   material inside the hole's footprint, the entry too, drilled whole, even where air (a
//!   slot, a groove, a T-slot's head under a lip) parts it from the material at the origin
//!   (PF3801, ruled 12-13: a hole clears everything inside its footprint on the start face,
//!   so a narrower hole drilled first does not change the result). A face at the datum lying
//!   across the axis (a wall standing there) is not a start face: a lump past a gap on its
//!   surface (a coplanar fin) is kept;
//! - where the origin lies in the body's air (the axis of a hole already drilled), a lump
//!   whose face on the datum plane closes round the origin (the origin is in that face's
//!   opening) and reaches the first wall all round (its outline is the column's cap circle) is
//!   the entry too: the material the datum would sit in but for a narrower hole. A datum on
//!   the floor of a narrower pocket sits on the body, not in its air, so the pocket's ring is
//!   kept, as a slot's walls are; so is a tube standing on the plane that stops short of the
//!   first wall, whatever lies ahead of the datum. Likewise, where the origin lies on a face's
//!   surface inside one of that face's openings, with the axis going into the material there
//!   (a tilted or curved face with a narrower hole already drilled through it about the
//!   axis), the datum sits on that face but for the narrower hole: a lump with a piece of
//!   that face (the same surface, material on the same side) is the face's own rise about the
//!   axis, the entry (PF3234). So does a face whose surface holds the origin where the
//!   narrower hole's opening is a notch across that face's edge or seam rather than an
//!   opening inside it (a crease through the origin, a bore's seam on the axis): the face
//!   meets that hole's rim, an edge it shares with a cylinder or cone about a line through
//!   the origin (PF3800). So do the faces of a crease through the origin that were cut open there
//!   by anything else, a square pilot say, where the opening is proved to close round the axis
//!   (issue #1378).
//!   A seam is not geometry, and a hole drilled first does not change the result. A wall
//!   beside the hole has no piece of the face the datum sits on, so it stays kept;
//! - every other lump is not the hole's (a plate across a gap, a body floating over the
//!   entry face, a wall beside the hole standing on that face, a piece of the start face's
//!   surface leaning with the axis, as a bore's far wall). It is kept: material
//!   across air is the hole's only where it is the start face's own (PF3220). A datum inside
//!   the material sits on no face, so a lump past air there is kept too.
//!
//! With no kept lump the run-on reaches across the box. Otherwise it ends halfway between the
//! highest entry point and the lowest kept one parted from it (heights along the axis behind
//! the plane, from the faces' certified ranges, so the entry is wholly inside the tool and
//! those kept lumps wholly outside it); with no entry lump and a kept lump nearer than two
//! resolution zones, it ends on the datum plane. Kept lumps reaching down to the entry's top
//! (within two zones) cannot be parted from it by a plane across the axis: they are cut out
//! of the tool, which then reaches as far as the rest allow (PF3183; SolidCraft's
//! `hole_run_on` cuts such material out of its tools too). The lumps are exact pieces of the
//! body, so the tool leaves them whole and nothing is sampled.
//!
//! **Re-entry** (PF3181). An entry lump may come back after air inside the column: a wall in
//! the column joining the entry to a plate across a gap, or a bore's far wall joined to the
//! entry round the bore. Its faces' parts whose normal out of the material leans along the
//! axis, toward the plane, have air just below them; the lowest such point past the zone is
//! where the lump comes back, read exactly (a plane leans one way; a cylinder square to the
//! axis and a sphere part their leaning points at their axis's or centre's height). The
//! lump is then drilled only up to the entry's own rise R, the height the material the origin
//! sits in (or the face it sits on) stands before it first leans toward the plane: the run-on
//! ends at R, so what comes back, and all of the lump above R (a wall joining it to the
//! entry beside the hole), is kept (PF3736; SolidCraft's `hole_run_on_clearing` keeps the
//! entry lump's piece above its rise, cut out of its tools). Only where the lump comes back
//! at or above R, though. Below it (a lip just over a tilted hole's face, a ball's lower rim
//! round a datum inside it) the lump is drilled whole, as before (PF3181 review, item 1). A
//! lump that only closes round the origin (below) is drilled whole too. A face of another
//! kind that leans both ways is not read (the lump is drilled whole through it, as before).
//! Another entry lump standing above the rise still refuses ([`CutCause::RunOnBlocked`]):
//! no plane across the axis parts the two.
//!
//! **Entering** (PF3182). A datum on the body enters it only where the axis goes into the
//! material there, read by the normals out of the material of the faces at the origin: on a
//! face, its normal leans against the axis or the axis lies in the face (within the angular
//! resolution at the first wall's radius, as main read it); on an edge or a vertex, some face
//! there leans against the axis or none leans away (a seam reads as its one face). A datum
//! with its axis pointing out of the material enters nothing; the material behind it is not
//! the hole's, so the tool starts at the datum plane and takes only what lies ahead of it
//! (nothing: [`CutCause::Misses`]).
//!
//! So "a datum plane inside the body" continues the wall up to the surface only where the
//! origin is in material, on it, or in an opening of the material on the datum plane or of a
//! face whose surface holds it. An origin in air that neither closes round takes no run-on
//! through rising material beside it.

use std::collections::{BTreeMap, BTreeSet};

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{
    BodyqError, BodyqRefusal, PointClass, box_along, classify_point_under, face_normal_angle,
    face_normal_at, face_range_along, face_uv, pick, point_within_face_outline,
};
use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Entity, EntityKind, Face, FaceId, FaceSide, PartError, RegionId};
use scx_curve::Curve;
use scx_make::{Defect, MakeError, Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_record::{ReadError, Record, Sink, Source, Tag as _, WriteError, tags};
use scx_surface::{Surface, same_surface};

use crate::cut::{CutCause, CutError, Order, Quantity, fail, size, span_along, subtract};
use crate::error::Stage;
use crate::exit::Featured;
use crate::opening::faces_round;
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
        let diameter = r.f64()?;
        let shape = match kind {
            ShapeKind::Simple => {
                r.unused_f64(ShapeKind::RECORD)?;
                r.unused_f64(ShapeKind::RECORD)?;
                Shape::Simple { diameter }
            }
            ShapeKind::Counterbore => Shape::Counterbore {
                diameter,
                bore_diameter: r.f64()?,
                bore_depth: r.f64()?,
            },
            ShapeKind::Countersink => Shape::Countersink {
                diameter,
                sink_diameter: r.f64()?,
                angle: r.f64()?,
            },
        };
        let depth = match r.tag::<DepthKind>()? {
            DepthKind::Blind => Depth::Blind(r.f64()?),
            DepthKind::Through => {
                r.unused_f64(DepthKind::RECORD)?;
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
            // Its first wall, the cone's rim, runs on behind the datum plane as the other
            // shapes' do (PF3184).
            if lead <= 0.0 {
                // No run-on (reach 0): the rim starts on the datum plane, no zero-length wall.
                return Ok(vec![(0.0, 0.0), (rc, 0.0), (r, cone), (r, end), (0.0, end)]);
            }
            Ok(vec![
                (0.0, -lead),
                (rc, -lead),
                (rc, 0.0),
                (r, cone),
                (r, end),
                (0.0, end),
            ])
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
    let mark = cx.scratch.owed_mark();
    let t = tool(body, hole, cx)?;
    subtract(Feature::Hole, body, &t, mark, cx)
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
    let Some(&(wall, _)) = points.get(1) else {
        return revolved(&points, &hole.at, cx);
    };
    let RunOn { reach, kept } = run_on(body, &hole.at, wall, lead, floor, cx)?;
    let made = revolved(
        &profile(hole.shape, reach, end, blind, floor)?,
        &hole.at,
        cx,
    )?;
    match kept {
        // perf: one more Boolean, only where kept material cannot be parted from the entry
        // by a plane across the axis (PF3183; refused before).
        Some(kept) => boolean(&made, &kept, BooleanOp::Subtract, cx)
            .map(|done| done.body)
            .map_err(|e| fail(f, Stage::Make, CutCause::Boolean(e))),
        None => Ok(made),
    }
}

/// How far a hole's tool runs on behind its datum plane, and the material behind the plane
/// inside its column that no plane across the axis parts from the entry: it is cut out of
/// the tool (PF3183).
struct RunOn {
    /// The run-on's reach behind the plane.
    reach: f64,
    /// The kept lumps of the body met with the run-on's column below that reach, if any.
    kept: Option<Brep>,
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
/// within the first wall's `radius`; else halfway from the entry's top to the parted kept
/// material's lowest point, with the kept material no plane parts from the entry to be cut
/// out of the tool. `zone` is the resolution's.
fn run_on(
    body: &Brep,
    at: &Frame,
    radius: f64,
    lead: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<RunOn, CutError> {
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
        return Ok(RunOn {
            reach: lead,
            kept: None,
        });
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
    cx.rest_on_nets(&met);
    let class = classify_point_under(&met, at.origin(), cx.settings.proofs, &mut budget, cx.stop)
        .map_err(query)?;
    let mut entry: BTreeSet<RegionId> = match class {
        PointClass::In(r) => BTreeSet::from([r]),
        // On the lumps' boundary: theirs only where the axis goes into the material there
        // (PF3182).
        PointClass::On(e) if enters(body, at, radius, zone, cx)? => lumps_at(&met, e),
        // A class this crate does not read places the origin in no lump.
        _ => BTreeSet::new(),
    };
    entry.retain(|&r| met.lumps().any(|l| l == r));
    let mut spans = Vec::new();
    // Each face's heights, read once: for the spans, re-entries and the entry's rise.
    let mut heights = BTreeMap::new();
    for lump in met.lumps() {
        let Some(region) = met.region(lump) else {
            continue;
        };
        let mut span: Option<Ivl> = None;
        for shell in region.shells() {
            for (face, _) in shell.faces() {
                let r = behind(face).map_err(query)?;
                heights.insert(face.id(), r);
                span = Some(span.map_or(r, |s| Ivl::new(s.lo.min(r.lo), s.hi.max(r.hi))));
            }
        }
        if let Some(span) = span {
            spans.push((lump, span));
        }
    }
    // The lumps that hold the origin (in or on them): only these read a re-entry.
    let held = entry.clone();
    if matches!(class, PointClass::On(_))
        && !entry.is_empty()
        && spans.iter().any(|(l, _)| !entry.contains(l))
    {
        // The start face (PF3801, ruled 12-13): the datum's origin is on the body and the
        // axis goes into the material there, so the material of the faces it sits on inside
        // the hole's footprint is the hole's, even past a slot or other air between: a lump
        // reaching the datum plane with a piece of such a face is the entry too, drilled
        // whole.
        // perf: a point class on the body and a normal read per face at the origin, then the
        // surface compares of `start_rises`, only where the column meets a lump besides the one at
        // the origin (PF3801).
        let mut budget = cx.budget();
        cx.rest_on_nets(body);
        let on_body =
            classify_point_under(body, at.origin(), cx.settings.proofs, &mut budget, cx.stop)
                .map_err(query)?;
        // Only the start faces (leaning against the axis): the origin's own lump already holds
        // the faces across it there (PF3801 review, P4).
        let mut on = sits_on(body, on_body, at, radius, zone, cx)?;
        on.retain(|s| !s.across);
        let more = start_rises(&met, body, &on, &spans, &entry, at, zone / radius, cx)?;
        entry.extend(more);
    }
    // The entry's own rise R, read once when a re-entry asks for it: `None` until then.
    let mut own: Option<f64> = None;
    // The entry's top, the run-on's cap where an entry lump comes back after air (PF3181)
    // and the kept lumps: an entry lump that comes back at or above its own rise is drilled
    // only up to that rise, all of it above kept (PF3736). `held` are the entry lumps that
    // hold the origin (in or on them); a lump that closes round it, or a start face's rise
    // past air (PF3801), keeps main's reading (drilled whole).
    let mut parted = |entry: &BTreeSet<RegionId>, held: &BTreeSet<RegionId>, cx: &mut Cx<'_>| {
        let (mut top, mut back_at, mut kept) = (0.0_f64, f64::INFINITY, Vec::new());
        for &(lump, span) in &spans {
            if entry.contains(&lump) {
                let mut again = None;
                if held.contains(&lump)
                    && let Some(u) = reentry(&met, lump, &heights, at, zone, cx)?
                {
                    let rise = match own {
                        Some(r) => r,
                        None => *own.insert(own_rise(body, &met, at, class, &heights, zone, cx)?),
                    };
                    // Below the entry's own rise keeping the lump above it would leave the
                    // mouth covered: keep main's reading there (PF3181 review, item 1).
                    if u + zone >= rise {
                        again = Some(rise);
                    }
                }
                if let Some(u) = again {
                    back_at = back_at.min(u);
                }
                top = top.max(again.map_or(span.hi, |u| span.hi.min(u)));
            } else {
                kept.push((lump, span.lo));
            }
        }
        Ok::<_, CutError>((top, back_at, kept))
    };
    let lowest = |kept: &[(RegionId, f64)]| kept.iter().fold(f64::INFINITY, |l, k| l.min(k.1));
    let (mut top, mut back_at, mut kept) = parted(&entry, &held, cx)?;
    if entry.is_empty() && lowest(&kept) - top <= 2.0 * zone {
        // The origin is in no lump. If it is in the body's air and material on the datum
        // plane, or a face whose surface holds it, closes round it (the axis of a hole
        // already drilled), that material is the datum's: see the module.
        entry = enclosing(body, &met, at, radius, zone, &spans, &heights, cx)?;
        (top, back_at, kept) = parted(&entry, &BTreeSet::new(), cx)?;
    }
    if entry.is_empty() && lowest(&kept) - top <= 2.0 * zone {
        // (The 2-zone bar is PF3220's: the parting plane sits halfway between the entry's top
        // and the lump's floor, so a gap over 2 zones keeps it more than one zone clear of both.)
        // No entry, and kept material on the datum plane: the tool starts there.
        return Ok(RunOn {
            reach: 0.0,
            kept: None,
        });
    }
    // Another entry lump standing above the rise where one comes back: no plane parts them.
    // (SolidCraft cuts the part above the rise out of its tools there; PF3736 follow-up.)
    if back_at < top {
        return Err(fail(f, Stage::Make, CutCause::RunOnBlocked));
    }
    // Kept lumps reaching down to the entry's top (within two zones) are cut out of the tool
    // (PF3183, SolidCraft's `hole_run_on` near pieces); the run-on ends halfway between the
    // entry's top and the others' lowest point, or reaches across the box.
    let (near, far): (Vec<_>, Vec<_>) = kept.iter().partition(|k| k.1 - top <= 2.0 * zone);
    let low = lowest(&far.into_iter().copied().collect::<Vec<_>>());
    let reach = if low.is_finite() {
        0.5 * (top + low)
    } else {
        lead
    };
    let reach = reach.min(back_at);
    if near.is_empty() {
        return Ok(RunOn { reach, kept: None });
    }
    let lumps: Vec<RegionId> = near.iter().map(|k| k.0).collect();
    let (kept, _) = met.part(&lumps, cx.doc).map_err(|e| {
        fail(
            f,
            Stage::Make,
            match e {
                PartError::TableFull(t) => CutCause::Make(MakeError::Full(t)),
                PartError::Unfinished(u) => {
                    CutCause::Make(MakeError::Defect(Defect::Finish(u.cause)))
                }
                // A removed (entry or parted) lump with no space around it: material filling
                // a kept lump's cavity, which no cut of the tool parts either.
                // `NotLump` is not reached (the lumps come from this body's own regions): typed,
                // no panic. `PartError` is non-exhaustive: a kind added later blocks it too.
                #[allow(clippy::match_same_arms)]
                PartError::Uncontained { .. } | PartError::NotLump { .. } => CutCause::RunOnBlocked,
                _ => CutCause::RunOnBlocked,
            },
        )
    })?;
    Ok(RunOn {
        reach,
        kept: Some(kept),
    })
}

/// Whether the hole's axis goes into `body`'s material at the datum's origin, which lies on
/// the boundary of the body met with the run-on's column (PF3182). Read by the normals out
/// of the material, at the origin, of the faces there, against the axis `z`; a lean whose
/// sine `s` moves the first wall's `radius` within `zone` (`|s| radius <= zone`, the angular
/// resolution at that radius) is the axis in the face:
///
/// - inside the material: it enters;
/// - on a face: it enters where the normal leans against the axis, or the axis lies in the
///   face (as main did: the coordinator's 12-13 ruling);
/// - on an edge or a vertex (a seam included): it enters where some face there leans
///   against the axis, or none leans away from it (the axis along every face there, as on
///   one face). A seam's one face gives the face's answer, wherever the seam lies.
///
/// A face with no normal at the origin (a pole, an apex) is read as entering, as before.
fn enters(
    body: &Brep,
    at: &Frame,
    radius: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let mut budget = cx.budget();
    let o = at.origin();
    let z = at.z().as_vec();
    let flat = zone / radius;
    cx.rest_on_nets(body);
    let faces = match classify_point_under(body, o, cx.settings.proofs, &mut budget, cx.stop)
        .map_err(query)?
    {
        PointClass::In(r) => return Ok(body.region(r).is_some_and(scx_brep::Region::is_solid)),
        PointClass::On(e @ (Entity::Face(_) | Entity::Edge(_) | Entity::Vertex(_))) => {
            faces_at(body, e)
        }
        _ => return Ok(true),
    };
    let (mut against, mut away) = (false, false);
    for face in faces {
        let Some(n) = face_normal_at(body, face, o, &mut budget, cx.stop).map_err(query)? else {
            return Ok(true);
        };
        let lean = n.dot(z);
        against |= lean < -flat;
        away |= lean > flat;
    }
    Ok(against || !away)
}

/// The entry's own rise behind the datum plane: how high the material the datum's origin
/// sits in, or the face it sits on, stands before it first leans toward the plane
/// (PF3181 review, item 1). A re-entry below it would leave the hole's mouth covered.
///
/// - Inside `body`'s material: where the axis first leaves it behind the origin, past the
///   zone (a ray along it through `met`, the body met with the run-on's column, whose cap on
///   the datum plane may pass through the origin), or the greatest rise of the faces it
///   leaves through, if more.
/// - On `body` (`class`, the origin's class in `met`, is `On`): the greatest rise of the
///   faces of `met` there.
///
/// A face's rise is its top, less a concave round face's part above its parting height,
/// which leans toward the plane ([`Lean::Round`]). Unbounded (no re-entry is read) where the
/// class is another or the ray leaves through nothing.
fn own_rise(
    body: &Brep,
    met: &Brep,
    at: &Frame,
    class: PointClass,
    heights: &BTreeMap<FaceId, Ivl>,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<f64, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let mut budget = cx.budget();
    let o = at.origin();
    // Inside the body's material, the origin is on the met body's boundary only where the
    // column's cap on the datum plane passes through it: that is not the entry's rise.
    cx.rest_on_nets(body);
    let inside = match classify_point_under(body, o, cx.settings.proofs, &mut budget, cx.stop)
        .map_err(query)?
    {
        PointClass::In(r) => body.region(r).is_some_and(scx_brep::Region::is_solid),
        _ => false,
    };
    let (faces, mut rise) = match class {
        _ if inside => {
            // perf: one point class on the body and one ray against the met body, only
            // where an entry lump comes back after air (PF3181 review, item 1).
            let hits = pick(
                met,
                o,
                -at.z().as_vec(),
                EntityKind::Face,
                Length::from_mm(0.0),
                &mut budget,
                cx.stop,
            )
            .map_err(query)?;
            let mut past = hits.iter().filter(|h| h.depth > zone).peekable();
            let Some(first) = past.peek().map(|h| h.depth) else {
                return Ok(f64::INFINITY);
            };
            let faces = past
                .take_while(|h| h.depth <= first + zone)
                .filter_map(|h| match h.entity {
                    Entity::Face(x) => Some(x),
                    _ => None,
                })
                .collect();
            (faces, first)
        }
        PointClass::On(e) => (faces_at(met, e), 0.0),
        _ => return Ok(f64::INFINITY),
    };
    for id in faces {
        let (Some(face), Some(&h)) = (met.face(id), heights.get(&id)) else {
            continue;
        };
        let top = match lean(face, h, at, zone)? {
            Lean::Round { p, radial } if radial < 0.0 => h.hi.min(p.hi).max(h.lo),
            _ => h.hi,
        };
        rise = rise.max(top);
    }
    Ok(rise)
}

/// The least height behind the datum plane, past the resolution's `zone`, at which `lump` of
/// `met` (the body met with the run-on's column) comes back after air along the axis
/// (PF3181): the lowest point of its faces' parts whose normal out of the material leans
/// along the axis, toward the plane, so that air lies just below them inside the column.
/// `None` where it never does: every line along the axis meets the lump in one stretch from
/// the plane, and the whole lump is the entry's.
fn reentry(
    met: &Brep,
    lump: RegionId,
    heights: &BTreeMap<FaceId, Ivl>,
    at: &Frame,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, CutError> {
    let Some(region) = met.region(lump) else {
        return Ok(None);
    };
    let mut least: Option<f64> = None;
    for shell in region.shells() {
        for (face, _) in shell.faces() {
            let Some(&h) = heights.get(&face.id()) else {
                continue;
            };
            if let Some(u) = underside(met, face, h, at, zone, cx)? {
                least = Some(least.map_or(u, |l| l.min(u)));
            }
        }
    }
    Ok(least)
}

/// How a face's normals out of the material lean along the hole's axis `z` (toward the
/// datum plane), read by the surface's form over the face's heights `h` behind the plane.
enum Lean {
    /// One way all over, by the sine `s` (a plane).
    Flat(f64),
    /// Within the zone of square to the axis all over: never leans (a wall along it).
    Square,
    /// Parted at height `p` (a cylinder square to the axis by its axis, a sphere, or a torus
    /// about an axis along the hole's, by its centre): convex (`radial > 0`) leans toward the plane below it, concave above it.
    Round {
        /// The parting height.
        p: Ivl,
        /// The sign of the normal out of the material against the radial direction.
        radial: f64,
    },
    /// Not read by form.
    Other,
}

/// Whether a lean of sine `s` toward the plane, over heights `h`, reaches across the axis
/// past the zone. A flat underside (`s = 1`) passes by the interval's outward rounding: its
/// `(1 - s s).sqrt()` is 0 to rounding, so `h`'s width (never exactly 0, as `Ivl` rounds
/// outward) times 1 exceeds it.
fn overhangs(h: Ivl, s: f64, zone: f64) -> bool {
    s > 0.0 && (h.hi - h.lo) * s > zone * (1.0 - s * s).sqrt()
}

/// [`Lean`] of `face`, whose heights behind the datum plane `at` are `h`.
fn lean(face: Face<'_>, h: Ivl, at: &Frame, zone: f64) -> Result<Lean, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let z = at.z().as_vec();
    let o = at.origin().to_vec();
    // The normal out of the material is the surface's along its sense, reversed where the
    // face's front is the material.
    let out = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    // The height of an axis or a centre `c` along unit `a` over the face, from the plane.
    let parting = |c: Vec3, a: Option<Vec3>| -> Result<Ivl, CutError> {
        let base = Ivl::from(-z.dot(c - o));
        Ok(match a {
            Some(a) => {
                let t = face_range_along(face, a).map_err(query)? - Ivl::from(a.dot(c));
                base + Ivl::from(-z.dot(a)) * t
            }
            None => base,
        })
    };
    Ok(match face.surface() {
        Surface::Plane(p) => Lean::Flat(p.normal(Point2::new(0.0, 0.0)).as_vec().dot(z) * out),
        Surface::Cylinder(c) => {
            // Its normals are square to its axis, so they lean toward the plane by at most
            // the sine of the axis's angle to the hole's (none for a wall along the axis,
            // as the run-on column's own).
            let a = c.frame().z().as_vec();
            let az = a.dot(z);
            if !overhangs(h, (1.0 - az * az).max(0.0).sqrt(), zone) {
                return Ok(Lean::Square);
            }
            let p = parting(c.frame().origin().to_vec(), Some(a))?;
            if p.hi - p.lo <= zone {
                Lean::Round {
                    p,
                    radial: out * c.sense().sign(),
                }
            } else {
                Lean::Other
            }
        }
        Surface::Sphere(c) => Lean::Round {
            p: parting(c.frame().origin().to_vec(), None)?,
            radial: out * c.sense().sign(),
        },
        Surface::Torus(c) => {
            // About an axis along the hole's, its normals' lean along the axis is the sine of
            // the tube's angle from its middle plane: parted at the centre's height, as a
            // sphere (PF3181 review, item 5: read by form, not by a proved angle interval).
            // Tilted so that its middle plane moves past the zone over the torus, it is not
            // read by form.
            let az = c.frame().z().as_vec().dot(z);
            let tilt = (1.0 - az * az).max(0.0).sqrt() * (c.major().mm() + c.minor().mm());
            if tilt <= zone {
                let p = parting(c.frame().origin().to_vec(), None)?;
                Lean::Round {
                    p: Ivl::new(p.lo - tilt, p.hi + tilt),
                    radial: out * c.sense().sign(),
                }
            } else {
                Lean::Other
            }
        }
        _ => Lean::Other,
    })
}

/// The lowest height behind the datum plane, past `zone`, of `face`'s points whose normal
/// out of the material leans along the axis (`z`, toward the plane): air lies just below
/// them. Exact by the surface's form ([`Lean`]) where the part is not the whole face. A face
/// whose lean over its height stays within `zone` across the axis does not lean (a wall
/// along the axis). Any other face counts only if its normals are proved to lean along the
/// axis all over (a proved angle interval); one that leans both ways is not read (the lump
/// is drilled whole through it, as before).
fn underside(
    met: &Brep,
    face: Face<'_>,
    h: Ivl,
    at: &Frame,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    // `h`: the face's heights behind the plane (along -z, from it).
    if h.hi <= zone {
        return Ok(None);
    }
    match lean(face, h, at, zone)? {
        Lean::Flat(s) => Ok(overhangs(h, s, zone).then_some(h.lo.max(zone))),
        Lean::Square => Ok(None),
        // A convex round surface leans toward the plane below its parting height, a
        // concave one above it.
        Lean::Round { p, radial } => Ok(if radial > 0.0 {
            (p.lo > zone && h.lo < p.lo - zone).then_some(h.lo.max(zone))
        } else {
            (h.hi > p.hi + zone).then_some(h.lo.max(p.lo).max(zone))
        }),
        Lean::Other => {
            // perf: a proved normal-angle interval over the face (subdivided where it is
            // curved), for each face of an entry lump not read by form (a cone, a tilted
            // torus, a blend or NURBS rise) that reaches past the zone behind the plane.
            let mut budget = cx.budget();
            let Some([lo, hi]) =
                face_normal_angle(met, face.id(), at.z().as_vec(), &mut budget, cx.stop)
                    .map_err(query)?
            else {
                return Ok(None);
            };
            let lean = scx_num::fmath::cos(lo);
            Ok((hi < FRAC_PI_2 && overhangs(h, lean, zone)).then_some(h.lo.max(zone)))
        }
    }
}

/// The lumps of `met` (the body met with the run-on's column) that the datum would sit in
/// but for a narrower hole, where its origin lies in `body`'s air:
///
/// - a lump with a face on the datum plane (within the resolution's `zone` of it) whose
///   outline holds the origin, so the origin is in one of that face's openings, and whose
///   outline is the column's cap circle (every outer edge a circle of the first wall's
///   `radius` about the axis), so the face reaches the first wall all round;
/// - the rise ([`start_rises`]) of a face of `body` the datum sits on but for the narrower hole
///   ([`sits_on`]: PF3234, PF3800).
///
/// `spans` and `heights` are the lumps' and faces' heights behind the plane, as `run_on`
/// read them. Empty where the origin is in or on `body`.
#[allow(clippy::too_many_arguments)]
fn enclosing(
    body: &Brep,
    met: &Brep,
    at: &Frame,
    radius: f64,
    zone: f64,
    spans: &[(RegionId, Ivl)],
    heights: &BTreeMap<FaceId, Ivl>,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<RegionId>, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let mut budget = cx.budget();
    let o = at.origin();
    cx.rest_on_nets(body);
    let class =
        classify_point_under(body, o, cx.settings.proofs, &mut budget, cx.stop).map_err(query)?;
    let in_air = match class {
        PointClass::In(r) => body.region(r).is_some_and(|r| !r.is_solid()),
        // On the body, or a class this crate does not read: not in its air.
        _ => false,
    };
    if !in_air {
        return Ok(BTreeSet::new());
    }
    let on = sits_on(body, class, at, radius, zone, cx)?;
    let mut found = start_rises(
        met,
        body,
        &on,
        spans,
        &BTreeSet::new(),
        at,
        zone / radius,
        cx,
    )?;
    let tol = Length::from_mm(zone);
    for &(lump, _) in spans {
        if found.contains(&lump) {
            continue;
        }
        let Some(region) = met.region(lump) else {
            continue;
        };
        'faces: for shell in region.shells() {
            for (face, _) in shell.faces() {
                let Some(&h) = heights.get(&face.id()) else {
                    continue;
                };
                if h.hi > zone || h.lo < -zone {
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

/// A face of `body` the datum sits on ([`sits_on`]).
#[derive(Clone, Copy)]
struct SitsOn<'b> {
    face: Face<'b>,
    /// The face lies across the axis at the origin (its normal out of the material within
    /// the angular resolution of square to it: a wall standing at the datum), rather than
    /// leaning against it (a start face).
    across: bool,
}

/// [`face_normal_at`], and `None` for a wall between two cells: material on both its sides, it
/// bounds nothing a datum could sit on.
fn bounding_normal_at(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BodyqError> {
    match face_normal_at(body, face, p, budget, stop) {
        Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { .. })) => Ok(None),
        n => n,
    }
}

/// The faces of `body` the datum sits on, by `class`, its origin's class in `body`, each with
/// the axis going into the material there (the face's normal out of the material at the
/// origin leans against the axis, or lies across it within the angular resolution: `enters`'
/// face rule). The faces leaning against the axis are the start faces, whose material inside
/// the footprint is the hole's wherever air parts it from the origin. A face lying across the
/// axis (a wall standing at the datum) is not a start face (PF3801 review, P4; as PF3220 keeps
/// walls standing on the start face): material past a gap on its plane (a coplanar fin beyond
/// it) is kept, and only its own pieces about a narrower hole's rim are the hole's
/// ([`rises_from`]).
///
/// - on the body (PF3801): the faces at the origin (a face, an edge's or a vertex's);
/// - in its air (PF3234), the faces it would sit on but for a narrower hole: faces whose
///   surface holds the origin in one of their openings, or on the rim of a notch the narrower
///   hole cuts across their edge or seam ([`on_rim`], PF3800); and the start faces whose opening
///   closes round the axis where they are taken as one over the creases between them, whatever
///   the shape of what was cut there ([`faces_round`], issue #1378).
///
/// Empty for any other class.
fn sits_on<'b>(
    body: &'b Brep,
    class: PointClass,
    at: &Frame,
    radius: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<Vec<SitsOn<'b>>, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let mut budget = cx.budget();
    let o = at.origin();
    let n = at.z().as_vec();
    let flat = zone / radius;
    let tol = Length::from_mm(zone);
    // The faces of an opening in none of them: beside `near`, where they close round the axis.
    let mut beside: Vec<Face<'b>> = Vec::new();
    let near: Vec<Face<'b>> = match class {
        PointClass::On(e) => faces_at(body, e)
            .into_iter()
            .filter_map(|x| body.face(x))
            .collect(),
        PointClass::In(r) if body.region(r).is_some_and(|r| !r.is_solid()) => {
            // perf: an adjacency read per body face (PF3800) and an outline read per body
            // face not on the rim, only on the enclosing path (PF3234; +0.18% / +0.31% on its
            // tests).
            let mut near = Vec::new();
            for face in body.faces() {
                // The pilot's opening inside the face's outline, or a notch across the face's
                // edge or seam with the face on the pilot's rim (PF3800). The rim is read
                // first: topology and the neighbours' surface axes, no geometry query.
                if on_rim(body, face, o, zone)
                    || point_within_face_outline(body, face.id(), o, tol, &mut budget, cx.stop)
                        .map_err(query)?
                        .is_some()
                {
                    near.push(face);
                } else {
                    beside.push(face);
                }
            }
            near
        }
        _ => return Ok(Vec::new()),
    };
    // How the face leans at the origin; `None` where its surface does not hold it.
    let mut lean = |face: Face<'_>| {
        let m = bounding_normal_at(body, face.id(), o, &mut budget, cx.stop).map_err(query)?;
        Ok::<_, CutError>(m.map(|m| m.dot(n)))
    };
    let mut on = Vec::new();
    for face in near {
        if let Some(lean) = lean(face)?.filter(|&l| l < flat) {
            on.push(SitsOn {
                face,
                across: lean >= -flat,
            });
        }
    }
    // perf: a normal read per body face, only on the enclosing path, and the walk only where a
    // start face is cut open at the origin.
    let mut opened = Vec::new();
    for face in beside {
        if lean(face)?.is_some_and(|l| l < -flat) {
            opened.push(face);
        }
    }
    if !opened.is_empty() {
        let start = on.iter().filter(|s| !s.across).map(|s| s.face.id());
        let start = start.chain(opened.iter().map(|f| f.id())).collect();
        let round = faces_round(body, &start, at, &mut budget, cx.stop).map_err(query)?;
        opened.retain(|f| round.contains(&f.id()));
        on.extend(opened.into_iter().map(|face| SitsOn {
            face,
            across: false,
        }));
    }
    Ok(on)
}

/// The lumps of `met` (the body met with the run-on's column), other than `skip`, that are
/// the rise of a face `on` of `body` the datum sits on ([`sits_on`]): a lump with a piece of
/// a start face that leans against the axis as the face does at the origin, or a piece of a
/// face across the axis inside that very face ([`rises_from`]).
/// That is the start face's material inside the hole's footprint, the hole's to drill even
/// past air between it and the origin (PF3801), however high a slot's or a T-slot's air
/// leaves it (a lip over a T-slot's head, PF3801 review, P1). A piece of the same surface
/// whose normal leans with the axis is that face's other side across a wider hole (the
/// opposite wall of a bore), not its rise (PF3234 review): kept. A wall, a boss or a plate
/// across a gap holds no piece of the face: kept (PF3220).
///
/// perf: per face of each such lump, a surface compare against each face `on`, and two
/// normal reads at one point where the surface is the same.
fn start_rises(
    met: &Brep,
    body: &Brep,
    on: &[SitsOn<'_>],
    spans: &[(RegionId, Ivl)],
    skip: &BTreeSet<RegionId>,
    at: &Frame,
    against: f64,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<RegionId>, CutError> {
    let mut found = BTreeSet::new();
    if on.is_empty() {
        return Ok(found);
    }
    for &(lump, _) in spans {
        if skip.contains(&lump) {
            continue;
        }
        let Some(region) = met.region(lump) else {
            continue;
        };
        'faces: for shell in region.shells() {
            for (face, _) in shell.faces() {
                if rises_from(met, face, body, on, at, against, cx)? {
                    found.insert(lump);
                    break 'faces;
                }
            }
        }
    }
    Ok(found)
}

/// Whether `face` of `met` (the body met with the run-on's column) is a piece of one of the
/// faces `on` of `body` that the datum sits on, or would but for a narrower hole (PF3234,
/// PF3801): on the same
/// surface ([`same_surface`] over the two faces' boxes, within the resolution), with its
/// material on the same side (the normals out of the material agree at a point of `face`,
/// which lies on the body face too), and that normal leaning against the axis `at.z()` past
/// `against` (the sine `zone / radius`, as [`sits_on`] reads the start faces): the exact
/// side rule (PF3801 review). Such a lump is that face's own rise about the axis; a piece
/// leaning with the axis (a bore's far wall, ahead of the datum across the bore) is not. For
/// a face lying across the axis (a wall at the datum notched by the narrower hole), the piece
/// must lie in that face itself (within its outline, to the resolution), not merely on its
/// surface: a fin past a gap on the wall's plane is kept (PF3801 review, P4).
fn rises_from(
    met: &Brep,
    face: Face<'_>,
    body: &Brep,
    on: &[SitsOn<'_>],
    at: &Frame,
    against: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    if on.is_empty() {
        return Ok(false);
    }
    let Some(mine) = face.bounding_box() else {
        return Ok(false);
    };
    let mut budget = cx.budget();
    let mut point = None;
    for &SitsOn { face: f, across } in on {
        let Some(over) = f.bounding_box().map(|b| b.union(mine)) else {
            continue;
        };
        if !same_surface(face.surface(), f.surface(), &over, cx.doc.resolution()) {
            continue;
        }
        let p = if let Some(p) = point {
            p
        } else {
            let c = face_uv(met, face.id(), mine.mid(), &mut budget, cx.stop)
                .map_err(query)?
                .point;
            *point.insert(c)
        };
        let (Some(a), Some(b)) = (
            bounding_normal_at(met, face.id(), p, &mut budget, cx.stop).map_err(query)?,
            bounding_normal_at(body, f.id(), p, &mut budget, cx.stop).map_err(query)?,
        ) else {
            continue;
        };
        if a.dot(b) <= 0.0 {
            continue;
        }
        let rises = if across {
            let tol = cx.doc.resolution().zone();
            point_within_face_outline(body, f.id(), p, tol, &mut budget, cx.stop)
                .map_err(query)?
                .is_some()
        } else {
            a.dot(at.z().as_vec()) < -against
        };
        if rises {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `face` of `body` meets the rim of a narrower hole drilled about a line through `o`
/// (PF3800): it shares an edge with another face whose surface is a cylinder or a cone about
/// an axis passing within `zone` of `o`, the wall of that hole (any axis line through `o`, in
/// any direction: a groove across the hole's axis counts as much as the pilot's own wall). Where that hole's opening
/// cuts across the face's edge or seam (a crease through `o`, a bore's seam at `o`), the face
/// holds no opening round `o` of its own, yet the datum sits on it but for that hole. Exact:
/// the faces' adjacency and the walls' stored axes. A face round the origin with no such
/// wall (a wall beside the hole, a face across a slot) does not meet it.
fn on_rim(body: &Brep, face: Face<'_>, o: Point3, zone: f64) -> bool {
    let about_o = |s: &Surface| {
        let f = match s {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            _ => return false,
        };
        let d = o.to_vec() - f.origin().to_vec();
        let z = f.z().as_vec();
        (d - z * d.dot(z)).length() <= zone
    };
    face.uses().any(|u| {
        u.edge().fins().any(|fin| {
            fin.face != face.id() && body.face(fin.face).is_some_and(|g| about_o(g.surface()))
        })
    })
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

/// The faces of `body` at `e`: the face itself, an edge's or a vertex's faces.
fn faces_at(body: &Brep, e: Entity) -> BTreeSet<FaceId> {
    match e {
        Entity::Face(x) => BTreeSet::from([x]),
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
        _ => BTreeSet::new(),
    }
}

/// The lumps of `body` with `e` on their boundary.
fn lumps_at(body: &Brep, e: Entity) -> BTreeSet<RegionId> {
    faces_at(body, e)
        .into_iter()
        .filter_map(|x| body.face(x))
        .flat_map(|face| [FaceSide::Front, FaceSide::Back].map(|side| face.shell(side).region()))
        .map(scx_brep::Region::id)
        .collect()
}
