// Written for solidcorex. Apache-2.0.
//! The equal chamfer of a bore's rim (or a boss's) that a modelled thread's groove crosses,
//! built as the cut by the chamfer's cone (row `PF2588`; SolidCraft's solidcore,
//! tangency-labs/solidcraft#12993, `solidcore-blend` `rim_cone` and `solidcore-ops`
//! `blend/rim_cone`, after the comparison pin).
//!
//! A modelled thread's helical groove meets the flat face round a bore (or a boss's flat end)
//! in curves that leave the crest's circle almost tangentially and run out to the groove's
//! root, so the rim is not one circle but a chain, and the flat face narrows to a point where
//! the groove's curves leave the crest's arc: no blend along the rim ends there (the corner
//! is [`crate::EndKind::AtSmooth`], row `BL10`). The chamfer cut there is the countersink of
//! the bore as it was before it was threaded: the cut by the cone at 45 degrees to the axis
//! through the circles the chamfer's distance in from the crest's circle along the flat face
//! and down the crest's cylinder, which trims the thread's first teeth. Two cuts commute, so
//! that cone's cut of the threaded part is the chamfered bore, threaded.
//!
//! [`plan`] decides where that construction applies and lays out the section; [`chamfer_by_cone`]
//! turns it, intersects, cuts and reads the result. It applies to picked edges that all lie in
//! one loop of a planar face, the rim, where:
//! - the rim has a convex arc of a circle about an axis square to the face, between the face
//!   and a circular cylinder about that axis of the circle's radius, and every such arc of
//!   the rim lies on a cylinder about the same axis whose material is on the same side:
//!   outside it (a bore) or inside it (a boss). The crest is the innermost of a bore's
//!   circles, the outermost of a boss's (a groove with a flat root leaves arcs of the root's
//!   circle too). A convex arc's side fixes the loop's kind (a bore's rim is a hole of the
//!   flat face, a boss's its outer loop), so the pin's separate test of the loop's kind
//!   against the side always agrees and is not repeated;
//! - the rim has at least one other edge, every other edge lies between the face and a
//!   thread's flank or root (a screw-swept wall about the crest's axis, or a cylinder or cone
//!   about that axis), and at least one of them is a screw-swept wall. A rim that is the
//!   crest's whole circle, or whose wall is split into several cylinder faces with nothing
//!   else on it, is the blend's own to build or refuse.
//!
//! The section is the chamfer's triangle carried on past the crest's cylinder and above the
//! flat face by an eighth of the distance, into the air there, so that the cut has no face on
//! the part's: what it takes off is the part's material within the ring the chamfer takes off
//! the bore as it was before it was threaded, [`RimCone::ring_volume`] at most. Whether the
//! section holds nothing else is [`RimCone::holds_only_the_ring`]'s to say, on the part's
//! material within it: its faces are the cone's and the rim's, and no other.
//!
//! A thread's own chamfered end ([`chamfer_end_by_cone`], row `PF2604`) is the same cut, laid
//! out from the thread rather than read from the rim's edges ([`RimCone::at_end`]): the
//! application knows the crest, the chamfer and the wall from the thread it made. What lies
//! within that section is the thread's own end, whatever surfaces it has, so it is not read for
//! material the chamfer would run into ([`Within::TheThreadsOwn`]); a chamfer of the rim after
//! the thread and the thread's chamfered end are one construction.

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use std::borrow::Cow;

use scx_brep::op::{Cx, Done, Outcome, Report, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, FaceSide};
use scx_curve::{Circle, Curve};
use scx_make::{MakeError, Turn, revolve};
use scx_mass::{MassError, RelAccuracy, volume};
use scx_num::budget::Exhausted;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, Section, Side, Support};
use scx_surface::{Definition, Motion, Surface, pcurve_of};

use crate::balance::{nested, noted, on_balance};
use crate::carry_on::{own, stopped, stops};
use crate::insert::{Blended, InsertError, MadeFace, NoItems};
use crate::past_opening::faces_of;
use crate::{BlendAsk, BlendOptions, Chamfer, Size};

/// The most two unit directions (the circles' axes, the flat face's normal, the cylinders'
/// and the screws' axes) may differ by for the plan to take them as one axis: the pin's
/// `rim_cone::SAME_AXIS`.
const SAME_AXIS: f64 = 1e-9;

/// How far the section reaches past the crest's cylinder and above the flat face, into the
/// air, as a share of the chamfer's distance: the pin's `rim_cone::MARGIN`.
const MARGIN: f64 = 0.125;

/// How far the part's material within the cone's section may exceed the chamfer's ring, as a
/// share of the ring: the volume's own accuracy (the pin's `rim_cone::RING_SLACK`).
const RING_SLACK: f64 = 1e-6;

/// The relative accuracy the material within the section is measured to: the pin's
/// `within.volume(1e-8)`.
const WITHIN_ACCURACY: f64 = 1e-8;

/// Why a threaded rim's chamfer, once [`plan`] has taken it, was not cut.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RimConeError {
    /// The part's material within the cone's section is not the ring the chamfer takes off
    /// the bore as it was before it was threaded: more than that ring, or bounded by a face
    /// that is neither the cone's nor the rim's (a counterbore's wall, a side of the part, a
    /// slot), so the chamfer runs off the flat face into the material (the pin's
    /// `Error::TooLarge` with `RoomReason::RunsIntoMaterial` and no size named).
    RunsIntoMaterial {
        /// The point of the cone's foot on the flat face at the middle of the crest's arc.
        at: Point3,
    },
    /// The cone's section holds none of the part.
    HoldsNone,
    /// The cut leaves none of the part.
    LeavesNone,
    /// The cut made no face on the cone.
    NoConeFace,
    /// The cone's section was not turned into a solid.
    Tool(MakeError),
    /// A Boolean of the part with the turned section did not finish.
    Boolean(BooleanError),
    /// The material within the section was not measured.
    Volume(MassError),
    /// The cone face's definition, as the chamfer of the crest's edge on the bore before it
    /// was threaded, was not made.
    Definition,
    /// A thread's end whose numbers make no section ([`chamfer_end_by_cone`]): a centre or
    /// axis not finite, an axis of no length, a radius, distance or depth not positive and
    /// finite, a wall not a number, or a boss's section that reaches its axis (the pin's
    /// `Error::Argument`).
    NoSection,
}

impl RimConeError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::RunsIntoMaterial { .. } | Self::NoSection => ErrorKind::Refused,
            Self::HoldsNone | Self::LeavesNone | Self::NoConeFace => ErrorKind::Unsupported,
            Self::Tool(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Volume(e) => e.kind(),
            Self::Definition => ErrorKind::Defect,
        }
    }
}

impl core::fmt::Display for RimConeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::RunsIntoMaterial { at } => write!(
                f,
                "the blend runs off a face into the material: the cone of the threaded rim's \
                 chamfer holds more of the part than the chamfer takes off (at {:.6}, {:.6}, {:.6})",
                at.x, at.y, at.z
            ),
            Self::HoldsNone => write!(
                f,
                "the cone of a threaded rim's chamfer holds none of the part"
            ),
            Self::LeavesNone => write!(
                f,
                "the cut of a threaded rim's chamfer leaves none of the part"
            ),
            Self::NoConeFace => write!(
                f,
                "the cut of a threaded rim's chamfer made no face on its cone"
            ),
            Self::Tool(e) => write!(f, "the cone of a threaded rim's chamfer is not made: {e}"),
            Self::Boolean(e) => write!(
                f,
                "the cut of a threaded rim's chamfer does not finish: {e}"
            ),
            Self::Volume(e) => write!(
                f,
                "the material within a threaded rim's cone is not measured: {e}"
            ),
            Self::Definition => write!(
                f,
                "the threaded rim's cone face is not defined as a chamfer"
            ),
            Self::NoSection => write!(
                f,
                "the thread end's chamfer makes no section: its centre, axis, radius, \
                 distances or wall are not a chamfer's"
            ),
        }
    }
}

/// The cone a chamfer of a threaded rim is cut by, turned from a section in the half plane of
/// the axis and [`RimCone::radial`]: `(rho, h)` is the point `centre + radial rho + axis h`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RimCone {
    /// The centre of the crest's circle, on the flat face's plane.
    pub(crate) centre: Point3,
    /// The axis: the flat face's outward unit normal.
    pub(crate) axis: Vec3,
    /// The unit direction square to the axis from the centre to the middle of an arc of the
    /// crest.
    pub(crate) radial: Vec3,
    /// The crest's radius: the circle the chamfer's distance runs from.
    pub(crate) radius: f64,
    /// The chamfer's distance along the flat face, from the crest's circle.
    pub(crate) distance: f64,
    /// The chamfer's distance down the crest's cylinder, from the flat face: the distance for
    /// an equal chamfer, at 45 degrees to the axis.
    pub(crate) depth: f64,
    /// Whether the cylinder is a bore (the material outside it), not a boss.
    pub(crate) bore: bool,
    /// The section `(rho, h)`: [`section_of`] of the radius, the distances and the side (its
    /// margins short of a shallow wall's far end for a thread's end, [`RimCone::at_end`]).
    pub(crate) section: [[f64; 2]; 3],
    /// The body's zone: how far apart two places, axes' points or radii may be for the plan to
    /// take them as one.
    pub(crate) zone: f64,
}

/// A thread's end to chamfer by its cone ([`chamfer_end_by_cone`]), as the application lays it
/// out from the thread it made (SolidCraft's `smlib_chamfer_end`; the pin's
/// `RimCone::at_end` arguments).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThreadEnd {
    /// The centre of the crest's circle, on (or within half the chamfer of) the end's flat
    /// face.
    pub centre: Point3,
    /// The end's flat face's outward normal: the thread's axis, pointing out of the part.
    pub axis: Vec3,
    /// The crest's radius at the end: the circle the chamfer's distance runs from (a bolt's
    /// major radius, a tapped hole's minor radius).
    pub radius: Length,
    /// The chamfer's foot along the end face from the crest: in from it on a boss, out from it
    /// in a bore.
    pub distance: Length,
    /// The chamfer's foot down the crest's wall from the end face: `distance` for 45 degrees to
    /// the axis, `distance / tan(angle)` at `angle` to it.
    pub depth: Length,
    /// Whether the material is outside the crest (a tapped hole), not inside it (a bolt).
    pub bore: bool,
    /// How far the crest's wall runs on from the end face (a shallow tapped hole's depth), so
    /// the section's margin stays short of half the wall left past the chamfer's foot; `None`
    /// where nothing is there (the pin's `f64::INFINITY`).
    pub wall: Option<Length>,
}

/// A thread's end chamfered by its cone ([`chamfer_end_by_cone`]): the body and the faces the cut
/// made on the cone (none where the part's own end already clears the cone).
#[derive(Debug, Clone)]
pub struct EndChamfered {
    /// The body, what changed and the work done. The cone's faces are made from nothing
    /// ([`scx_brep::Origin::Free`]): no edge was picked.
    pub done: Done<NoItems>,
    /// The faces of the result on the chamfer's cone.
    pub cone_faces: Vec<FaceId>,
}

impl Outcome for EndChamfered {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

impl RimCone {
    /// The point `(rho, h)` of the section's half plane.
    pub(crate) fn at(&self, [rho, h]: [f64; 2]) -> Point3 {
        self.centre + self.radial * rho + self.axis * h
    }

    /// The cone of the chamfer of a thread's end on `body`, laid out from `end` rather than
    /// from the rim's edges (the pin's `RimCone::at_end`). The crest's centre is moved onto the
    /// end's flat face where one lies within half the chamfer: the nearest plane of `body`
    /// square to the axis (the application's thread end may stand off the face by its own
    /// rounding). The section's margin is [`MARGIN`], or less where the wall runs on past the
    /// chamfer's foot by less than that margin twice over: no more than half the wall left, so
    /// the cut stays clear of a shallow hole's bottom. Any direction square to the axis is the
    /// section's radial one (it is turned a whole turn). The zone is the body's, as [`plan`]
    /// takes it (the pin's `max(brep_zone_tol_3d, 1e-9 size)`; scx's zone is the body's
    /// recorded accuracy, so the pin's floor of a billionth of the size is not repeated).
    ///
    /// `None` where the numbers make no section: a centre or axis not finite, an axis of no
    /// length, a radius, distance or depth not positive and finite, or a boss's section that
    /// reaches its axis.
    pub(crate) fn at_end(body: &Brep, end: &ThreadEnd) -> Option<Self> {
        let positive = |x: f64| x > 0.0 && x.is_finite();
        let (radius, distance, depth) = (end.radius.mm(), end.distance.mm(), end.depth.mm());
        if !(positive(radius) && positive(distance) && positive(depth)) {
            return None;
        }
        let wall = end.wall.map_or(f64::INFINITY, Length::mm);
        if wall.is_nan() {
            return None;
        }
        let (c, a) = (end.centre, end.axis);
        if ![c.x, c.y, c.z, a.x, a.y, a.z].iter().all(|x| x.is_finite()) {
            return None;
        }
        let axis = a.normalized()?.as_vec();
        // any direction square to the axis: the section is turned a whole turn
        let across = if axis.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
        let radial = (across - axis * across.dot(axis)).normalized()?.as_vec();
        let zone = body.resolution().zone().mm();
        // the end's flat face: the plane square to the axis nearest the centre, within half
        // the chamfer, on which the crest's circle lies
        let mut centre = c;
        let mut nearest = 0.5 * distance.min(depth);
        let mut offset = None;
        for f in body.faces() {
            let Surface::Plane(p) = f.surface() else {
                continue;
            };
            let (o, n) = (p.frame().origin(), Vec3::from(p.frame().z()));
            let along = (o - c).dot(axis);
            if n.cross(axis).length() <= SAME_AXIS && along.abs() <= nearest {
                nearest = along.abs();
                offset = Some(along);
            }
        }
        if let Some(along) = offset {
            centre += axis * along;
        }
        // the margin, short of half the wall left past the chamfer's foot on it
        let left = 0.5 * (wall - depth);
        let margin = if left > zone {
            MARGIN.min(left / depth)
        } else {
            MARGIN
        };
        let section = section_with(radius, distance, depth, end.bore, margin);
        if section.iter().any(|&[rho, _]| rho <= zone) {
            return None;
        }
        Some(Self {
            centre,
            axis,
            radial,
            radius,
            distance,
            depth,
            bore: end.bore,
            section,
            zone,
        })
    }

    /// The volume of the ring the chamfer takes off the bore (or boss) as it was before it was
    /// threaded: the triangle of the crest's circle and the chamfer's feet, `d h / 2`, turned
    /// about the axis at its centroid's radius `r +- d / 3` (Pappus). The cut takes off the
    /// part's material within it, so no more than this.
    pub(crate) fn ring_volume(&self) -> f64 {
        let (d, h) = (self.distance, self.depth);
        let centroid = if self.bore {
            self.radius + d / 3.0
        } else {
            self.radius - d / 3.0
        };
        core::f64::consts::PI * d * h * centroid
    }

    /// Whether `taken`, the volume of the part's material within the section turned about the
    /// axis, is the ring's: some, and no more than [`Self::ring_volume`] but for the volume's
    /// own accuracy ([`RING_SLACK`] of it). An upper bound only (the groove's air fills part
    /// of the ring); [`Self::holds_only_the_ring`] says what the material is.
    pub(crate) fn takes_only_the_ring(&self, taken: f64) -> bool {
        taken > 0.0 && taken <= self.ring_volume() * (1.0 + RING_SLACK)
    }

    /// Whether the direction `a` through the point `o` is the axis.
    fn about_axis(&self, o: Point3, a: Vec3) -> bool {
        a.cross(self.axis).length() <= SAME_AXIS
            && (o - self.centre).cross(self.axis).length() <= self.zone
    }

    /// Whether `surface` is the chamfer's cone: a cone about the axis whose radius is the
    /// chamfer's foot `r +- d` on the flat face's plane and the crest's `r` the depth down
    /// its wall.
    fn is_cone(&self, surface: &Surface) -> bool {
        let Surface::Cone(c) = surface else {
            return false;
        };
        let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
        if !self.about_axis(o, z) {
            return false;
        }
        // the cone's height runs along its frame's z in its sense
        let up = z * c.sense().sign();
        let radius_at = |p: Point3| (c.radius().mm() + c.slope() * (p - o).dot(up)).abs();
        let s = if self.bore { 1.0 } else { -1.0 };
        (radius_at(self.centre) - (self.radius + s * self.distance)).abs() <= self.zone
            && (radius_at(self.centre - self.axis * self.depth) - self.radius).abs() <= self.zone
    }

    /// Whether `surface` is one of the surfaces a threaded rim's ring is bounded by: the flat
    /// face's plane, a plane through the axis (a groove's square end), a cylinder about the
    /// axis on the material's side of the crest's (the crest's own, a flat root's), or a
    /// screw-swept wall about the axis (a thread's flank, or its root where it runs out).
    fn bounds_the_ring(&self, surface: &Surface) -> bool {
        match surface {
            Surface::Plane(p) => {
                let (o, n) = (p.frame().origin(), Vec3::from(p.frame().z()));
                (n.cross(self.axis).length() <= SAME_AXIS
                    && (o - self.centre).dot(self.axis).abs() <= self.zone)
                    || (n.dot(self.axis).abs() <= SAME_AXIS
                        && (o - self.centre).dot(n).abs() <= self.zone)
            }
            Surface::Cylinder(c) => {
                let rho = c.radius().mm();
                self.about_axis(c.frame().origin(), Vec3::from(c.frame().z()))
                    && if self.bore {
                        rho >= self.radius - self.zone
                    } else {
                        rho <= self.radius + self.zone
                    }
            }
            _ => screw_axis(surface).is_some_and(|(o, a)| self.about_axis(o, a)),
        }
    }

    /// Whether `within`, the part's material within the section turned about the axis, is the
    /// ring's alone: it has a face on the chamfer's cone, and every other face of it bounds
    /// the ring ([`Self::bounds_the_ring`]). A face of the section's margins (its flat end, its
    /// cylinder past the crest's) is material where the plan takes air, and a face of the part
    /// of any other kind is where the chamfer runs off the flat face; either way the cut would
    /// take off more than the chamfer.
    pub(crate) fn holds_only_the_ring(&self, within: &Brep) -> bool {
        let mut cone = false;
        for f in within.faces() {
            if self.is_cone(f.surface()) {
                cone = true;
            } else if !self.bounds_the_ring(f.surface()) {
                return false;
            }
        }
        cone
    }

    /// The faces of `b` on the chamfer's cone: the faces the cut made (one, or more where a
    /// groove cuts the cone's band through).
    pub(crate) fn cone_faces(&self, b: &Brep) -> Vec<FaceId> {
        b.faces()
            .filter(|f| self.is_cone(f.surface()))
            .map(scx_brep::Face::id)
            .collect()
    }
}

/// The section `(rho, h)` of the chamfer of a crest of radius `r`, of a bore or a boss, `d`
/// along the flat face and `depth` down the crest's cylinder: the chamfer's triangle (the
/// crest's circle, its foot `r +- d` on the flat face and its foot `depth` down the crest's
/// cylinder) carried on along its cone by `MARGIN d` past the cylinder, and `MARGIN depth`
/// above the face. Its corners are the corner past the cylinder below the foot on it, the
/// corner above the face past the foot on it, and the corner above the face past the
/// cylinder; the first two lie on the cone through both feet (the pin's `section_of`).
pub(crate) fn section_of(r: f64, d: f64, depth: f64, bore: bool) -> [[f64; 2]; 3] {
    section_with(r, d, depth, bore, MARGIN)
}

/// [`section_of`] carried on by `margin` (a share of `d` and `depth`) in place of [`MARGIN`]
/// (the pin's `section_with`).
fn section_with(r: f64, d: f64, depth: f64, bore: bool, margin: f64) -> [[f64; 2]; 3] {
    let (m, up) = (margin * d, margin * depth);
    let s = if bore { 1.0 } else { -1.0 };
    [
        [r - s * m, -(depth + up)],
        [r + s * (d + m), up],
        [r - s * m, up],
    ]
}

/// The axis (a point and the unit direction) of a screw-swept wall: a sweep by a screw
/// motion, as a modelled thread's flanks are. `None` for any other surface.
fn screw_axis(surface: &Surface) -> Option<(Point3, Vec3)> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let Definition::Sweep(s) = p.definition() else {
        return None;
    };
    match s.motion() {
        Motion::Screw(m) => Some((m.origin(), Vec3::from(m.axis()))),
        _ => None,
    }
}

/// Whether face `f` of `body` lies on a plane.
fn is_planar(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|face| matches!(face.surface(), Surface::Plane(_)))
}

/// Whether face `f` of `body` is a screw-swept wall.
fn is_screw_wall(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|face| screw_axis(face.surface()).is_some())
}

/// The edges of the loop of face `plane` that holds every edge of `picked`; `None` where no
/// loop holds them all.
fn rim_loop(body: &Brep, plane: FaceId, picked: &[EdgeId]) -> Option<Vec<EdgeId>> {
    let face = body.face(plane)?;
    face.loops().find_map(|lp| {
        let edges: Vec<EdgeId> = lp.uses().map(|u| u.edge().id()).collect();
        picked.iter().all(|p| edges.contains(p)).then_some(edges)
    })
}

/// Whether an edge of `rim`, a loop of the planar face `face`, borders a screw-swept wall.
fn borders_a_screw_wall(body: &Brep, face: FaceId, rim: &[EdgeId]) -> bool {
    rim.iter().any(|&e| {
        faces_of(body, e)
            .into_iter()
            .any(|wall| wall != face && is_screw_wall(body, wall))
    })
}

/// The edges of `edges` that make up a threaded rim's pick, where the rest are the thread's
/// own: some lie in one loop of a planar face that borders a screw-swept wall, and every other
/// one lies on a screw-swept wall (a thread's flank or crest edge). A chamfer's tangent chain
/// from a threaded rim runs on into the thread's crest edges, which leave the crest's arc
/// almost tangentially, a turn at a time down the whole thread; the rim's chamfer trims the
/// thread's first teeth whichever of them are picked, so it is the chamfer of the rim alone.
/// `None` where no such rim is picked, or an edge picked is neither the rim's nor the
/// thread's (the pin's `threaded_rim`). Topology and the faces' kinds only: no evaluation.
pub(crate) fn threaded_rim(body: &Brep, edges: &[EdgeId]) -> Option<Vec<EdgeId>> {
    for &start in edges {
        for face in faces_of(body, start) {
            if !is_planar(body, face) {
                continue;
            }
            let Some(rim) = rim_loop(body, face, &[start]) else {
                continue;
            };
            if !borders_a_screw_wall(body, face, &rim) {
                continue;
            }
            let mut on_rim = Vec::new();
            for &e in edges {
                if rim.contains(&e) {
                    on_rim.push(e);
                } else if !faces_of(body, e)
                    .into_iter()
                    .any(|f| is_screw_wall(body, f))
                {
                    return None;
                }
            }
            return Some(on_rim);
        }
    }
    None
}

/// An arc of a circle between a planar face square to its axis and a cylinder about the axis.
struct Arc3 {
    edge: EdgeId,
    centre: Point3,
    axis: Vec3,
    radius: f64,
    plane: FaceId,
    /// The planar face's outward unit normal.
    up: Vec3,
    /// Whether the cylinder is a bore's: its outward normal points to the axis.
    bore: bool,
    /// The unit direction square to the axis from the centre to the edge's middle.
    radial: Vec3,
}

/// Edge `e` as an [`Arc3`]: `None` where it is not an arc of a circle between a planar face
/// square to the circle's axis through its centre and a cylinder about that axis of its
/// radius, or is not convex (the pin's `arc_of`).
fn arc_of(
    body: &Brep,
    e: EdgeId,
    zone: f64,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Arc3>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(circle),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let (centre, axis, radius) = (
        circle.frame().origin(),
        Vec3::from(circle.frame().z()),
        circle.radius().mm(),
    );
    if !(radius > zone && radius.is_finite()) {
        return Ok(None);
    }
    let &[f0, f1] = faces_of(body, e).as_slice() else {
        return Ok(None);
    };
    let fits_cylinder = |f: FaceId| -> Option<scx_surface::Cylinder> {
        let Surface::Cylinder(c) = body.face(f)?.surface() else {
            return None;
        };
        let (o, a) = (c.frame().origin(), Vec3::from(c.frame().z()));
        (a.cross(axis).length() <= SAME_AXIS
            && (o - centre).cross(axis).length() <= zone
            && (c.radius().mm() - radius).abs() <= zone)
            .then_some(*c)
    };
    let fits_plane = |f: FaceId| -> Option<Vec3> {
        let Surface::Plane(p) = body.face(f)?.surface() else {
            return None;
        };
        let n = Vec3::from(p.frame().z());
        (n.cross(axis).length() <= SAME_AXIS
            && (p.frame().origin() - centre).dot(axis).abs() <= zone)
            .then_some(n)
    };
    let (plane, n, wall, cyl) = match (fits_plane(f0), fits_cylinder(f1)) {
        (Some(n), Some(c)) => (f0, n, f1, c),
        _ => match (fits_plane(f1), fits_cylinder(f0)) {
            (Some(n), Some(c)) => (f1, n, f0, c),
            _ => return Ok(None),
        },
    };
    let mut budget = cx.budget();
    let convex = crate::plan::convex(body, e, d, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.uncounted());
    if !convex.map_err(InsertError::Plan)? {
        return Ok(None);
    }
    let middle = circle.point(interval.min() + 0.5 * interval.length());
    let Some(up) = crate::chain::outward(body, plane, n) else {
        return Ok(None);
    };
    let to_middle = middle - centre;
    let Some(radial) = (to_middle - up * to_middle.dot(up)).normalized() else {
        return Ok(None);
    };
    let radial = radial.as_vec();
    // the cylinder's natural normal is away from its axis for a forward sense
    let natural = radial * cyl.sense().sign();
    let Some(out) = crate::chain::outward(body, wall, natural) else {
        return Ok(None);
    };
    // a bore's cylinder faces its axis, a boss's away from it
    let lean = out.dot(radial);
    if lean.is_nan() || lean.abs() < 0.5 {
        return Ok(None);
    }
    Ok(Some(Arc3 {
        edge: e,
        centre,
        axis,
        radius,
        plane,
        up,
        bore: lean < 0.0,
        radial,
    }))
}

/// What kind of wall beside the rim a face is, about the crest's axis.
enum Wall {
    /// A screw-swept wall about the axis: a thread's flank, or its root where it runs out.
    Screw,
    /// A cylinder or cone about the axis: a thread's root or crest.
    Coaxial,
    /// Any other face: no thread's.
    Other,
}

/// The kind of wall face `f` is about `cone`'s axis.
fn wall_of(body: &Brep, f: FaceId, cone: &RimCone) -> Wall {
    let Some(face) = body.face(f) else {
        return Wall::Other;
    };
    let surface = face.surface();
    if screw_axis(surface).is_some_and(|(o, a)| cone.about_axis(o, a)) {
        return Wall::Screw;
    }
    let frame = match surface {
        Surface::Cone(c) => c.frame(),
        Surface::Cylinder(c) => c.frame(),
        _ => return Wall::Other,
    };
    if cone.about_axis(frame.origin(), Vec3::from(frame.z())) {
        Wall::Coaxial
    } else {
        Wall::Other
    }
}

/// The equal chamfer of distance `d` of `edges` as a cut by its cone ([`RimCone`]), or `None`
/// where the construction does not apply (the module's note): edges not all in one loop of a
/// planar face beside the first, a loop with no arc of a crest, with arcs about different
/// axes or of both sides, with no edge but the crest's arcs, with an edge to a face other
/// than a thread's or with none to a screw-swept wall, or a distance not positive and finite
/// or that leaves a boss no axis inside the section (the pin's `plan`).
///
/// With the cone, the crest's arc it was found on: the edge the cone's faces are named by.
///
/// # Errors
///
/// The convexity reads' causes ([`InsertError::Plan`]), a stop or a spent budget.
pub(crate) fn plan(
    body: &Brep,
    edges: &[EdgeId],
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<(RimCone, EdgeId)>, InsertError> {
    if !(d > 0.0 && d.is_finite()) {
        return Ok(None);
    }
    let Some(&first) = edges.first() else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    for face in faces_of(body, first) {
        if !is_planar(body, face) {
            continue;
        }
        if let Some(plan) = plan_on(body, face, edges, d, zone, cx)? {
            return Ok(Some(plan));
        }
    }
    Ok(None)
}

/// [`plan`] on the planar face `plane`.
fn plan_on(
    body: &Brep,
    plane: FaceId,
    picked: &[EdgeId],
    d: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<(RimCone, EdgeId)>, InsertError> {
    let Some(rim) = rim_loop(body, plane, picked) else {
        return Ok(None);
    };
    let mut arcs = Vec::new();
    let mut others = Vec::new();
    for &e in &rim {
        match arc_of(body, e, zone, d, cx)? {
            Some(a) if a.plane == plane => arcs.push(a),
            _ => others.push(e),
        }
    }
    // a rim of arcs alone (the crest's whole circle, or a wall split into several cylinder
    // faces) is no thread's: the blend's own to build or refuse
    if others.is_empty() {
        return Ok(None);
    }
    // the crest: the innermost of a bore's circles, the outermost of a boss's, every arc about
    // one axis and of one side
    let Some((first, rest)) = arcs.split_first() else {
        return Ok(None);
    };
    let mut crest = first;
    for a in rest {
        let coaxial = a.axis.cross(crest.axis).length() <= SAME_AXIS
            && (a.centre - crest.centre).cross(crest.axis).length() <= zone
            && (a.centre - crest.centre).dot(crest.axis).abs() <= zone;
        if !coaxial || a.bore != crest.bore {
            return Ok(None);
        }
        if (a.radius < crest.radius) == crest.bore {
            crest = a;
        }
    }
    let (r, bore) = (crest.radius, crest.bore);
    let section = section_of(r, d, d, bore);
    if section.iter().any(|&[rho, _]| rho <= zone) {
        return Ok(None);
    }
    let cone = RimCone {
        centre: crest.centre,
        axis: crest.up,
        radial: crest.radial,
        radius: r,
        distance: d,
        depth: d,
        bore,
        section,
        zone,
    };
    // every other edge of the rim between the face and a thread's flank or root, and some
    // between the face and a screw-swept wall: a groove a thread cut
    let mut screw = false;
    for &e in &others {
        for face in faces_of(body, e) {
            if face == plane {
                continue;
            }
            match wall_of(body, face, &cone) {
                Wall::Screw => screw = true,
                Wall::Coaxial => {}
                Wall::Other => return Ok(None),
            }
        }
    }
    Ok(screw.then_some((cone, crest.edge)))
}

/// The one distance of `asks` where every ask is an equal chamfer of it on a chord section
/// and no setback is asked; `None` otherwise (the pin's `chamfer_by_cone` on `each`, one
/// distance for every edge).
pub(crate) fn one_distance(asks: &[BlendAsk], opts: &BlendOptions) -> Option<f64> {
    if !opts.setbacks.is_empty() {
        return None;
    }
    let mut d = None;
    for a in asks {
        let Size::Chamfer(Chamfer::Equal(l)) = a.size else {
            return None;
        };
        if a.section != Section::Chord || d.is_some_and(|x| x != l.mm()) {
            return None;
        }
        d = Some(l.mm());
    }
    d
}

/// The equal chamfer of `asks` on `body` as the cut by its cone ([`RimCone`]), where the
/// geometry is that construction's event: a rim a modelled thread's groove crosses ([`plan`]).
/// The blend refuses every such rim (the flat face narrows to a point where the groove's
/// curves leave the crest's arc tangentially, row `BL10`), so the event is read before it
/// runs, and where it holds this is the one construction tried: decided from the geometry, it
/// is no retry. A read of the topology and the faces' kinds alone ([`threaded_rim`]) comes
/// first, so a chamfer of any other edge costs no evaluation. The part's material within the
/// cone's section must be the ring the chamfer takes off the bore as it was before it was
/// threaded: some, no more than that ring ([`RimCone::takes_only_the_ring`]), and bounded by
/// the cone and the rim's faces alone ([`RimCone::holds_only_the_ring`]). The faces the cut
/// made (those on the cone) are each a [`MadeFace`] of the crest's arc, defined as the
/// chamfer of that arc on the bore before it was threaded (the pin's `chamfer_by_cone`).
///
/// `None`, nothing done, only where the construction does not apply: the asks are not equal
/// chamfers of one distance, or there is no plan.
///
/// # Errors
///
/// Once the plan applies, [`InsertError::RimCone`] for the cut's causes
/// ([`RimConeError`]); the plan's convexity reads' causes, a stop or a spent budget.
pub(crate) fn chamfer_by_cone(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(d) = one_distance(asks, opts) else {
        return Ok(None);
    };
    let edges: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    // an edge asked twice is the plan's to refuse ([`crate::PlanError::Twice`]), as the pin
    // refuses a repeat before its cone (`blend_impl_in`'s `repeated`)
    if edges
        .iter()
        .enumerate()
        .any(|(i, e)| edges.iter().take(i).any(|x| x == e))
    {
        return Ok(None);
    }
    let Some(on_rim) = threaded_rim(body, &edges) else {
        return Ok(None);
    };
    let Some((cone, crest)) = plan(body, &on_rim, d, cx)? else {
        return Ok(None);
    };
    let ask = asks
        .iter()
        .position(|a| a.edges.contains(&crest))
        .unwrap_or(0);
    // from here the plan applies: this is the rim's one construction, and where it does not
    // build that is the answer, refused with its own reason
    let mark = cx.scratch.owed_mark();
    let (done, faces) =
        cut_by_cone(body, &cone, Within::OnlyTheRing, cx).map_err(|e| refused(e, crest, cx))?;
    let blend = definition(body, &cone, crest, cx).ok_or(InsertError::RimCone {
        edge: crest,
        cause: RimConeError::Definition,
    })?;
    let made: Vec<MadeFace> = faces
        .into_iter()
        .map(|face| MadeFace {
            wedge: None,
            face,
            edge: crest,
            chain: 0,
            ask,
            blend: crate::MadeBlend::Rolled(blend.clone()),
        })
        .collect();
    let changes = own(done.changes, &made);
    let mut out = done.body;
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, Vec::new(), Vec::new(), done.report.work);
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// The chamfer of a thread's end on `body` as the cut by its cone ([`RimCone::at_end`]): the
/// crest's circle about `end.axis` through `end.centre` of `end.radius`, the chamfer's feet
/// `end.distance` along the end face and `end.depth` down the crest's wall (row `PF2604`;
/// SolidCraft's solidcore after the pin, tangency-labs/solidcraft#12993, `solidcore-ops`
/// `blend::chamfer_end_by_cone`, which SolidCraft's `smlib_chamfer_end` calls for a Thread's
/// chamfered start). The same cut as a chamfer of a threaded rim picked by its edges
/// ([`crate::blend`] routes those to it), so a thread's own chamfered end and a chamfer of its
/// rim after it are one construction; it builds on a threaded end and on a plain one alike.
/// What lies within the section is the thread's own end, laid out from the thread, so it is
/// not read for material the chamfer would run into ([`Within::TheThreadsOwn`]): no
/// intersection, no volume. Where the part's own end already clears the cone, the cut takes
/// nothing and no cone face is made; that is not refused.
///
/// # Errors
///
/// [`RimConeError::NoSection`] where the numbers make no section ([`RimCone::at_end`]);
/// [`RimConeError::LeavesNone`] where the cut leaves none of the part; the revolve's and the
/// Boolean's causes ([`RimConeError::Tool`], [`RimConeError::Boolean`]), a stop or a spent
/// budget among them (their [`RimConeError::kind`] says which).
pub fn chamfer_end_by_cone(
    body: &Brep,
    end: &ThreadEnd,
    cx: &mut Cx<'_>,
) -> Result<EndChamfered, RimConeError> {
    let cone = RimCone::at_end(body, end).ok_or(RimConeError::NoSection)?;
    let mark = cx.scratch.owed_mark();
    let (done, cone_faces) = cut_by_cone(body, &cone, Within::TheThreadsOwn, cx)?;
    let changes = own(done.changes, &[]);
    let mut out = done.body;
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, Vec::new(), Vec::new(), done.report.work);
    Ok(EndChamfered {
        done: Done::new(out, changes, report),
        cone_faces,
    })
}

/// What the part's material within a cone's section must be for its cut to be taken (the
/// pin's `Within`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Within {
    /// The ring the chamfer takes off, by its volume, and bounded by the rim's own faces alone
    /// ([`RimCone::holds_only_the_ring`]): a rim found by its edges, where nothing but those
    /// faces says the material is the thread's.
    OnlyTheRing,
    /// Whatever the thread left there: a thread's end laid out from the thread itself (its
    /// crest, its free end, the wall's length), where what lies within the section is the
    /// thread's and its end's, whatever surfaces they are (a taper's flanks, a runout's, a
    /// boss's extruded side, the end a part was made with).
    TheThreadsOwn,
}

/// A step's cause as the route's: a stop or a spent budget is the blend's, any other the
/// threaded rim's chamfer refused with it.
fn refused(cause: RimConeError, edge: EdgeId, cx: &Cx<'_>) -> InsertError {
    if stops(cause.kind()) {
        return stopped(cause.kind(), cx);
    }
    InsertError::RimCone { edge, cause }
}

/// The cut of `body` by `cone`'s section turned about its axis, its checks of the material
/// within it (`held` to the ring for a rim found by its edges), and the faces of the result on
/// the cone: the construction a threaded rim's chamfer and a thread's chamfered end share (the
/// pin's `cut_by_cone`). A rim's cut that makes no cone face is [`RimConeError::NoConeFace`];
/// a thread's end whose cone the part's own end already clears takes nothing more.
///
/// # Errors
///
/// The cut's causes ([`RimConeError`]).
fn cut_by_cone(
    body: &Brep,
    cone: &RimCone,
    held: Within,
    cx: &mut Cx<'_>,
) -> Result<(Done<scx_boolean::NoItems>, Vec<FaceId>), RimConeError> {
    // all of it on one budget, and in the report
    let mut budget = cx.budget();
    let since = cx.scratch.charged();
    let over = |Exhausted { limit }| RimConeError::Boolean(BooleanError::Exhausted { limit });
    let cutter = on_balance(&mut budget, cx, |cx| tool(cone, cx), |_| 0)
        .map_err(over)?
        .map_err(RimConeError::Tool)?;
    if held == Within::OnlyTheRing {
        let within = nested(&mut budget, cx, |cx| {
            boolean(body, &cutter, BooleanOp::Intersect, cx)
        })
        .map_err(RimConeError::Boolean)?
        .body;
        if within.faces().len() == 0 {
            return Err(RimConeError::HoldsNone);
        }
        let accuracy = RelAccuracy::new(WITHIN_ACCURACY).map_err(RimConeError::Volume)?;
        let taken = noted(&mut budget, cx, |budget, cx| {
            volume(&within, accuracy, cx.scratch, budget, cx.stop)
        });
        let taken = taken.map_err(RimConeError::Volume)?;
        if !(cone.takes_only_the_ring(taken.value) && cone.holds_only_the_ring(&within)) {
            return Err(RimConeError::RunsIntoMaterial {
                at: cone.at([cone.radius, 0.0]),
            });
        }
    }
    let mut done = nested(&mut budget, cx, |cx| {
        boolean(body, &cutter, BooleanOp::Subtract, cx)
    })
    .map_err(RimConeError::Boolean)?;
    done.report.work = cx.scratch.charged().saturating_sub(since);
    if done.body.faces().len() == 0 {
        return Err(RimConeError::LeavesNone);
    }
    let faces = cone.cone_faces(&done.body);
    if faces.is_empty() && held == Within::OnlyTheRing {
        return Err(RimConeError::NoConeFace);
    }
    Ok((done, faces))
}

/// The cone's section turned a whole turn about its axis: the ring the cut takes off, with its
/// margins in the air (the pin's `tool`).
///
/// # Errors
///
/// The revolve's.
fn tool(cone: &RimCone, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
    // the frame's x is the radial direction and its y the axis: the section's (rho, h)
    let frame = Frame::new(cone.centre, cone.radial.cross(cone.axis), cone.radial)
        .ok_or(MakeError::Defect(scx_make::Defect::PlaneFrame))?;
    let p = cone.section.map(|[rho, h]| Point2::new(rho, h));
    let [a, b, c] = p;
    let segs = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, a),
    ];
    let region = Region::new(segs, Vec::new(), cx.doc.resolution())?;
    Ok(revolve(&region, &frame, Turn::Full, cx)?.body)
}

/// The cone face's definition: the chamfer of the crest's edge on the bore (or boss) before it
/// was threaded, the chord between the flat face and the crest's cylinder whose rails are the
/// chamfer's feet, the circle `r +- d` on the face and the crest's circle `depth` down the
/// wall, along the crest's circle. The point whose feet those are stands `depth` off the face
/// and `d` off the cylinder. `None` where a support's rail or the definition is not made.
fn definition(body: &Brep, cone: &RimCone, crest: EdgeId, cx: &Cx<'_>) -> Option<Blend> {
    let res = cx.doc.resolution();
    let circle = |centre: Point3, radius: f64| -> Option<Curve> {
        let frame = Frame::new(centre, cone.axis, cone.radial)?;
        Some(Curve::Circle(
            Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?,
        ))
    };
    let s = if cone.bore { 1.0 } else { -1.0 };
    let wall_face = faces_of(body, crest).into_iter().find(|&f| {
        matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Cylinder(_))
        )
    })?;
    let plane_face = faces_of(body, crest)
        .into_iter()
        .find(|&f| is_planar(body, f))?;
    let over = Extent1d::new(0.0, core::f64::consts::TAU)?;
    let mut supports = Vec::with_capacity(2);
    for (f, rail) in [
        (
            plane_face,
            circle(cone.centre, cone.radius + s * cone.distance)?,
        ),
        (
            wall_face,
            circle(cone.centre - cone.axis * cone.depth, cone.radius)?,
        ),
    ] {
        let face = body.face(f)?;
        let surface = face.surface().clone();
        // the ball lies in the material: on the front where the front is solid
        let side = if face.shell(FaceSide::Front).region().is_solid() {
            Side::Front
        } else {
            Side::Back
        };
        let pc = pcurve_of(&rail, &surface, over, res).ok()?;
        supports.push(Support::new(Arc::new(surface), side, pc));
    }
    let supports: [Support; 2] = supports.try_into().ok()?;
    let spine = circle(cone.centre, cone.radius)?;
    Blend::new(
        supports,
        spine,
        scx_surface::blend::Size::Offsets([
            Length::from_mm(cone.depth),
            Length::from_mm(cone.distance),
        ]),
        Section::Chord,
    )
    .ok()
}

impl scx_brep::Located for RimConeError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::RunsIntoMaterial { at } => at.loci(),
            Self::Tool(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::Volume(c0) => c0.loci(),
            Self::HoldsNone
            | Self::LeavesNone
            | Self::NoConeFace
            | Self::Definition
            | Self::NoSection => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The section's corners, for d = 2 on r = 5 (margin 0.25): a bore's reach out to the foot
    /// on the face, 7, and in past the crest, 4.75; a boss's in to 3 and out past it, 5.25.
    /// The first two lie on the line through both feet at 45 degrees (rho - h = r + d for a
    /// bore, rho + h = r - d for a boss): the pin's
    /// `the_section_is_the_chamfers_triangle_and_its_margins`.
    #[test]
    fn the_section_is_the_chamfers_triangle_and_its_margins() {
        assert_eq!(
            section_of(5.0, 2.0, 2.0, true),
            [[4.75, -2.25], [7.25, 0.25], [4.75, 0.25]]
        );
        assert_eq!(
            section_of(5.0, 2.0, 2.0, false),
            [[5.25, -2.25], [2.75, 0.25], [5.25, 0.25]]
        );
        for [rho, h] in &section_of(5.0, 2.0, 2.0, true)[..2] {
            assert_eq!(rho - h, 7.0);
        }
        for [rho, h] in &section_of(5.0, 2.0, 2.0, false)[..2] {
            assert_eq!(rho + h, 3.0);
        }
    }

    fn cone(d: f64, bore: bool) -> RimCone {
        RimCone {
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            radial: Vec3::X,
            radius: 5.0,
            distance: d,
            depth: d,
            bore,
            section: section_of(5.0, d, d, bore),
            zone: 1e-9,
        }
    }

    /// The ring off a bore of r = 5 at d = 3: pi 9 (5 + 1) = 54 pi; off a boss: pi 9 (5 - 1) =
    /// 36 pi. Some material and up to the ring (and its accuracy) is the ring's; none, or a
    /// millionth more than the slack allows, is not: the pin's
    /// `the_ring_is_the_triangle_turned_at_its_centroid`.
    #[test]
    fn the_ring_is_the_triangle_turned_at_its_centroid() {
        let pi = core::f64::consts::PI;
        assert_eq!(cone(3.0, true).ring_volume(), 54.0 * pi);
        assert_eq!(cone(3.0, false).ring_volume(), 36.0 * pi);
        let c = cone(3.0, true);
        let ring = c.ring_volume();
        assert!(c.takes_only_the_ring(ring));
        assert!(c.takes_only_the_ring(ring * 0.5));
        assert!(!c.takes_only_the_ring(0.0));
        assert!(!c.takes_only_the_ring(-1.0));
        assert!(!c.takes_only_the_ring(ring * (1.0 + 2.0 * RING_SLACK)));
        assert!(!c.takes_only_the_ring(f64::NAN));
    }

    /// A chamfer 2 along the face and 4 down the wall (a thread's end at 26.57 degrees to the
    /// axis): the margins are an eighth of each, 0.25 out and 0.5 up, and the first two corners
    /// lie on the cone through the feet (7, 0) and (5, -4) of a bore, (3, 0) and (5, -4) of a
    /// boss: h = 2 (rho - 7) and h = 2 (3 - rho). Its ring is pi 2 4 (5 +- 2/3): the pin's
    /// `an_unequal_section_runs_on_the_cone_through_both_feet`.
    #[test]
    fn an_unequal_section_runs_on_the_cone_through_both_feet() {
        assert_eq!(
            section_of(5.0, 2.0, 4.0, true),
            [[4.75, -4.5], [7.25, 0.5], [4.75, 0.5]]
        );
        assert_eq!(
            section_of(5.0, 2.0, 4.0, false),
            [[5.25, -4.5], [2.75, 0.5], [5.25, 0.5]]
        );
        for [rho, h] in &section_of(5.0, 2.0, 4.0, true)[..2] {
            assert_eq!(*h, 2.0 * (rho - 7.0));
        }
        for [rho, h] in &section_of(5.0, 2.0, 4.0, false)[..2] {
            assert_eq!(*h, 2.0 * (3.0 - rho));
        }
        let mut c = cone(2.0, true);
        c.depth = 4.0;
        let pi = core::f64::consts::PI;
        assert!((c.ring_volume() - pi * 8.0 * (5.0 + 2.0 / 3.0)).abs() < 1e-12);
    }

    fn shaft() -> Brep {
        let doc = scx_brep::Document::default();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        scx_testkit::bodies::made::cylinder(
            &frame,
            Length::from_mm(5.0),
            Length::from_mm(20.0),
            &doc,
        )
        .unwrap()
        .body
    }

    fn end_of(centre: Point3, axis: Vec3, wall: Option<f64>) -> ThreadEnd {
        ThreadEnd {
            centre,
            axis,
            radius: Length::from_mm(5.0),
            distance: Length::from_mm(1.0),
            depth: Length::from_mm(1.0),
            bore: false,
            wall: wall.map(Length::from_mm),
        }
    }

    /// A thread's end on a d10 shaft 20 long: the end's cone where the numbers make a section,
    /// none where the centre or the axis is not finite or the axis has no length (the pin's
    /// `a_threads_end_needs_a_finite_centre_and_axis`); a radius, distance or depth not
    /// positive, a wall not a number, or a boss's section reaching its axis make none either.
    #[test]
    fn a_threads_end_needs_a_finite_centre_and_axis() {
        let b = shaft();
        let (top, up) = (Point3::new(0.0, 0.0, 20.0), Vec3::Z);
        let cone = RimCone::at_end(&b, &end_of(top, up, None)).expect("the end's cone");
        assert_eq!(cone.section, section_of(5.0, 1.0, 1.0, false));
        assert_eq!(cone.axis, Vec3::Z);
        assert!(cone.radial.dot(Vec3::Z).abs() < 1e-15);
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                RimCone::at_end(&b, &end_of(Point3::new(x, 0.0, 20.0), up, None)),
                None
            );
            assert_eq!(
                RimCone::at_end(&b, &end_of(top, Vec3::new(0.0, x, 1.0), None)),
                None
            );
        }
        assert_eq!(RimCone::at_end(&b, &end_of(top, Vec3::ZERO, None)), None);
        assert_eq!(RimCone::at_end(&b, &end_of(top, up, Some(f64::NAN))), None);
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let mut e = end_of(top, up, None);
            e.radius = Length::from_mm(bad);
            assert_eq!(RimCone::at_end(&b, &e), None, "radius {bad}");
            let mut e = end_of(top, up, None);
            e.distance = Length::from_mm(bad);
            assert_eq!(RimCone::at_end(&b, &e), None, "distance {bad}");
            let mut e = end_of(top, up, None);
            e.depth = Length::from_mm(bad);
            assert_eq!(RimCone::at_end(&b, &e), None, "depth {bad}");
        }
        // a boss of radius 1 chamfered 1: the section past the foot (an eighth on) crosses the
        // axis
        let mut e = end_of(top, up, None);
        e.radius = Length::from_mm(1.0);
        assert_eq!(RimCone::at_end(&b, &e), None);
    }

    /// The crest's centre given off the end face by less than half the chamfer is moved onto
    /// it, along the axis; given farther off, it is kept (no face near enough).
    #[test]
    fn a_threads_end_centre_is_moved_onto_the_nearest_end_face() {
        let b = shaft();
        for off in [0.3, -0.3, 1e-7] {
            let at = Point3::new(0.0, 0.0, 20.0 + off);
            let cone = RimCone::at_end(&b, &end_of(at, Vec3::Z, None)).unwrap();
            assert!(
                (cone.centre.z - 20.0).abs() < 1e-12,
                "off {off}: {:?}",
                cone.centre
            );
        }
        let at = Point3::new(0.0, 0.0, 20.6);
        let cone = RimCone::at_end(&b, &end_of(at, Vec3::Z, None)).unwrap();
        assert_eq!(cone.centre, at);
        // the bottom end, its outward normal down
        let at = Point3::new(0.0, 0.0, 0.2);
        let cone = RimCone::at_end(&b, &end_of(at, -Vec3::Z, None)).unwrap();
        assert!(cone.centre.z.abs() < 1e-12);
    }

    /// A shallow wall: 1.1 past the end face for a chamfer 1 down it leaves 0.1, so the margin
    /// is half of that, 0.05 of the depth, not an eighth; a wall at or short of the chamfer's
    /// foot, or none, keeps the eighth (the pin's `left > zone` rule).
    #[test]
    fn a_shallow_walls_section_stops_half_way_to_its_far_end() {
        let b = shaft();
        let top = Point3::new(0.0, 0.0, 20.0);
        let margin = |wall| {
            RimCone::at_end(&b, &end_of(top, Vec3::Z, wall))
                .unwrap()
                .section
        };
        let short = margin(Some(1.1));
        assert!((short[0][1] - -1.05).abs() < 1e-12, "{short:?}");
        assert!((short[1][0] - (4.0 - 0.05)).abs() < 1e-12, "{short:?}");
        assert_eq!(margin(None), section_of(5.0, 1.0, 1.0, false));
        assert_eq!(margin(Some(10.0)), section_of(5.0, 1.0, 1.0, false));
        assert_eq!(margin(Some(0.5)), section_of(5.0, 1.0, 1.0, false));
    }
}
