// Written for solidcorex. Apache-2.0.
//! The face draft (research 78 LO11): planar, cylindrical and conical faces turned by an angle
//! about their line or circle on a neutral plane, so that the part pulls free along a pull
//! direction, and the body closed around them by [`replace_faces`].
//!
//! Each drafted face's new surface is a closed form, with `n` the face's outward normal, `N`
//! the neutral plane's unit normal, `p` the unit pull and `theta` the angle:
//!
//! - **plane.** The face must hold the pull (`|n . p| <= PLANE_ACROSS_PULL`) and the pull
//!   must leave the neutral plane (`|p . N| >= PULL_ACROSS_PLANE`). The hinge is the face's
//!   line on the neutral plane; its existence is proved in interval arithmetic
//!   (`m = N - n (n . N)` with `m . N` proved positive to [`HINGE_CONDITION`]), as is the side
//!   the face leans to (the sign of `((n x N) x n) . p`). With `a` the hinge's unit direction
//!   oriented so that `l = a x n` leans with the pull, `sin alpha = l . p` and the new outward
//!   normal is `n cos phi + l sin phi` with `sin phi = sin theta / sin alpha`: the new normal
//!   meets the pull at exactly `sin theta`. A draft steeper than `alpha` is
//!   [`DraftRefusal::AngleTooSteep`].
//! - **cylinder and cone.** The axis must lie along the pull and cross the neutral plane. With
//!   `Z` the surface's effective axis (frame z times its sense), `s_p = sign(Z . p)` and
//!   `s = +1` for a pin (material on the axis side) or `-1` for a hole, the new half-angle is
//!   `half - s_p s theta` about the circle where the old surface meets the neutral plane:
//!   a pin narrows along the pull and a hole widens. Half-angle 0 is a cylinder; a half-angle
//!   at a quarter turn is [`DraftRefusal::ConeCloses`]. The frame's axes and the sense are
//!   kept, so the drafted surface keeps its source axis to the bit.
//!
//! - **NURBS face swept along the pull** (the side of an extruded spline outline, row
//!   `PF866`): the wall each point of its section on the neutral plane sweeps moving along
//!   the outward normal by `-h tan(theta)` at height `h`, a [`scx_surface::DraftWall`] whose
//!   certified net is the new surface (`wall` module). Any other NURBS face is
//!   [`DraftRefusal::NotSweptAlongPull`].
//!
//! Positive `theta` turns every outward normal toward the pull. Spheres and tori are
//! [`DraftRefusal::NotPlaneOrCone`]; a procedural face to be drafted is
//! [`DraftUnsupported::NotAnalytic`]. Its neighbours may be NURBS: [`replace_faces`] traces
//! those sections (`LO3n`).
//!
//! **A whole round wall contracting** (the pin's `contract_complete_cone`): one cylinder or
//! cone face that is its whole wall, between two plane ends, on a pin that the draft
//! narrows below its old surface at one end at least, is the body less the radial sweep
//! between the old and new surfaces, chosen by geometry before the build (`contract`
//! module): a face inside the sweep goes with it.
//!
//! **Break-through.** After [`replace_faces`] (which judges every face that shares a vertex
//! with a drafted face), each other face `g` is checked against each drafted face `D`:
//!
//! 1. where their boxes meet, the intersection of their surfaces over their uv boxes (the
//!    closed form when `g` is analytic; when `g` is NURBS (`LO11n`), the general method's
//!    trace held to the approximation tolerance, as [`replace_faces`] holds its sections) is
//!    cut where it crosses an edge of either face (a curve-surface intersection against the
//!    edge's other face, kept when the point lies on the edge; where that pair is a NURBS
//!    curve on a NURBS surface, the edge's own curve against the pair's other surface
//!    instead) and each piece's middle, each cut and each isolated point is tested against
//!    both faces' regions (`contains_uv`); a point on both is [`DraftRefusal::BreaksThrough`];
//! 2. a vertex of `g` strictly on different sides of `D`'s old and new surfaces (the swept
//!    band) whose foot falls on `D`'s new region is also [`DraftRefusal::BreaksThrough`]: `g`
//!    lies in the material the draft adds or takes away.
//!
//! The refusal names both faces and carries a certified lower bound on the angle at which
//! `D`'s new surface first reaches `g`'s box (`clear`), when one is proved. The pin tested
//! 17 points per edge of every face; the work here is one surface intersection per pair whose
//! boxes meet plus one curve-surface intersection per edge of the two faces.
//!
//! **A wall passed.** Where [`replace_faces`] does not close the gap (or make a section) at a
//! drafted face and a kept cylinder or cone, such as a notch's wall through the rim, and the
//! new surface is proved, in interval arithmetic, to pass the wall at their corner (no common
//! point on the corner's third face, a plane, and none within `clear` of the corner), the
//! refusal is [`DraftRefusal::MissesWall`], naming both (the pin's #24982). Only a failed
//! replacement is examined, so a draft that builds does no more work.
//!
//! [`replace_faces`]: crate::replace_faces

use core::f64::consts::FRAC_PI_2;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, FaceId, FaceSide, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection, IntersectionCurve};
use scx_ssi::general::Implicit;
use scx_ssi::general::axial;
use scx_surface::{
    Closed, Cone, CurveSurfaceHit, Cylinder, Plane, ProceduralError, Surface, SurfaceError,
    intersect_curve,
};

use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::motion::TANGENT_ANGLE;
use crate::replace::{
    Finish, Known, ReplaceRefusal, ReplaceUnsupported, Trace, Work, absent, is_analytic,
    loops_hold_read, replace_open,
};
use crate::roof::roof_draft;

mod contract;
mod covered;
mod wall;

#[cfg(test)]
mod tests;

/// The largest `|n . p|` of a planar face that holds the pull.
pub const PLANE_ACROSS_PULL: f64 = 1e-6;
/// The least `|p . N|` of a pull that leaves the neutral plane (and `|Z . N|` of an axis
/// that crosses it).
pub const PULL_ACROSS_PLANE: f64 = 1e-12;
/// The largest `||Z . p| - 1|` of an axis along the pull.
pub const AXIS_ALONG_PULL: f64 = 1e-9;
/// The widest relative enclosure of `m . N` that proves a hinge: `2^-20`.
pub const HINGE_CONDITION: f64 = 1.0 / 1_048_576.0;

/// The result kind of [`draft_faces`]: its report has nothing besides its work.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Drafted {}

/// Why a draft was refused. Each names the face.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DraftRefusal {
    /// The angle is not finite or not under a quarter turn.
    AngleOutOfRange,
    /// The face has solid on both sides or neither, so it has no outward normal.
    NoMaterialSide {
        /// The face.
        face: FaceId,
    },
    /// Not a plane, cylinder or cone (a sphere or a torus).
    NotPlaneOrCone {
        /// The face.
        face: FaceId,
    },
    /// The planar face does not hold the pull ([`PLANE_ACROSS_PULL`]).
    PlaneAcrossPull {
        /// The face.
        face: FaceId,
    },
    /// The pull lies in the neutral plane ([`PULL_ACROSS_PLANE`]).
    PullInNeutralPlane {
        /// The face.
        face: FaceId,
    },
    /// The planar face is parallel to the neutral plane, or its hinge is not proved to
    /// [`HINGE_CONDITION`].
    PlaneParallelToNeutral {
        /// The face.
        face: FaceId,
    },
    /// The hinge lies along the pull, so the face leans to neither side of it.
    HingeAlongPull {
        /// The face.
        face: FaceId,
    },
    /// The angle is steeper than the hinge allows: the new normal cannot meet the pull at
    /// `sin theta`.
    AngleTooSteep {
        /// The face.
        face: FaceId,
        /// A certified lower bound on the largest `|angle|` the hinge allows, when proved.
        clear: Option<f64>,
    },
    /// The axis of the cylinder or cone is not along the pull ([`AXIS_ALONG_PULL`]).
    AxisNotAlongPull {
        /// The face.
        face: FaceId,
    },
    /// The axis lies in the neutral plane.
    AxisInNeutralPlane {
        /// The face.
        face: FaceId,
    },
    /// The neutral plane meets the cone's axis at its apex (within the resolution) or past it.
    NeutralPlanePastApex {
        /// The face.
        face: FaceId,
    },
    /// The drafted cone's half-angle reaches a quarter turn.
    ConeCloses {
        /// The face.
        face: FaceId,
    },
    /// The NURBS face is not swept straight along the pull from a section across it, so it
    /// has no drafted wall (`wall` module).
    NotSweptAlongPull {
        /// The face.
        face: FaceId,
    },
    /// The swept face's drafted wall folds over its heights: the section's offset passes a
    /// radius of curvature on its side.
    WallFolds {
        /// The face.
        face: FaceId,
    },
    /// The swept face's drafted wall has no net the wall's shape allows: a row with no proved
    /// fit (its offset within [`scx_curve::offset_hermite::MIN_SPEED_RATIO`] of a fold, a fit
    /// not proved within the aim), or a generator tangent along the pull. The cause is the
    /// wall's own, of kind `Refused` (row `PF2645`).
    WallNet {
        /// The face.
        face: FaceId,
        /// The wall's refusal.
        cause: ProceduralError,
    },
    /// The drafted face's new surface meets `hole`, a face that shares no vertex with it,
    /// inside both faces, or `hole` lies in the band the draft sweeps.
    BreaksThrough {
        /// The drafted face.
        face: FaceId,
        /// The face it breaks into.
        hole: FaceId,
        /// A certified lower bound on the `|angle|` at which the new surface first reaches
        /// `hole`'s box, when proved: every smaller draft keeps clear of `hole`.
        clear: Option<f64>,
    },
    /// The drafted face's new surface passes `wall`, a kept cylinder or cone it crossed at
    /// `vertex` (a notch through the rim it bounds, passed leaning in or left inside the top
    /// leaning out): the corner there has no image, and `wall` would have to be cut back or
    /// closed (the pin's #24982).
    MissesWall {
        /// The drafted face.
        face: FaceId,
        /// The kept wall.
        wall: FaceId,
        /// Their corner.
        vertex: VertexId,
        /// A certified distance from `vertex`, mm, within which the new surface and `wall`
        /// have no common point.
        clear: f64,
    },
}

/// Valid drafts this build cannot do.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DraftUnsupported {
    /// A drafted face is not analytic or NURBS, or a face a drafted face's new surface may
    /// cross is procedural.
    NotAnalytic {
        /// The face.
        face: FaceId,
    },
    /// The fold check of a swept face's drafted wall did not decide within its pieces.
    WallUndecided {
        /// The face.
        face: FaceId,
    },
    /// A swept face's drafted wall's net is not certified within the approximation
    /// tolerance.
    WallNotCertified {
        /// The face.
        face: FaceId,
    },
    /// A swept face's drafted wall's net was not made within its budget or aim (a row of more
    /// spans than are built, a fit that ended past its aim): the cause is the wall's own, of
    /// kind `Unsupported` or `Exhausted` (row `PF2645`).
    WallNet {
        /// The face.
        face: FaceId,
        /// The wall's cause.
        cause: ProceduralError,
    },
    /// The general method's section of the drafted face's new surface with a NURBS face, or
    /// with an analytic face it has no closed form with, did not finish, or its certificate is
    /// looser than the approximation tolerance.
    Section {
        /// The drafted face.
        face: FaceId,
        /// The NURBS face.
        other: FaceId,
        /// Why.
        cause: SsiError,
    },
    /// Where the section of the drafted face and `other` crosses `edge` is a NURBS curve on
    /// a NURBS surface both ways (the section against the edge's other face, and the
    /// edge's curve against the pair's other surface): not built.
    EdgeCut {
        /// The drafted face.
        face: FaceId,
        /// The other face.
        other: FaceId,
        /// The edge.
        edge: scx_brep::EdgeId,
    },
    /// The drafted face's new surface is the other face's surface where their boxes meet.
    Coincident {
        /// The drafted face.
        face: FaceId,
        /// The other face.
        other: FaceId,
    },
    /// The drafted sides of a right prism meet over its floor and consume `top`, but the
    /// roof they make failed its check: a side whose face is not one ring, a corner off its
    /// plane, or faces that do not cover the floor once (`roof` module docs).
    Roof {
        /// The consumed top face.
        top: FaceId,
    },
}

/// `body` with each of `faces` drafted by `angle` (radians, positive turning the outward
/// normal toward `pull`) about its trace on `neutral`, and closed around them by
/// [`replace_faces`] (module docs). Angle 0 gives the body back as it was, after every face
/// is checked.
///
/// When the replacement refuses because the faces' new surfaces do not close a gap, and the
/// body is a right prism whose drafted sides meet over the floor before its top, the sides run
/// on to their ridges and the top is dropped: the roof (`roof` module docs).
///
/// The work in the report is [`replace_faces`]' plus the break-through check's surface and
/// curve-surface intersections.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`],
/// [`ReplaceRefusal::Repeated`] and [`LocalRefusal::Draft`] ([`DraftRefusal`]) for input the
/// draft does not take; [`LocalCause::Draft`] ([`DraftUnsupported`]) and
/// [`LocalCause::NoUvBox`] for faces not handled yet, and [`DraftUnsupported::Roof`] for a
/// roof that fails its check; every error of [`replace_faces`];
/// [`LocalError::Stopped`] when the stop flag was set.
///
/// [`replace_faces`]: crate::replace_faces
pub fn draft_faces(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    if !(angle.is_finite() && angle.abs() < FRAC_PI_2) {
        return Err(DraftRefusal::AngleOutOfRange.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let draft = Pull {
        normal: neutral.frame().z().as_vec(),
        origin: neutral.frame().origin(),
        dir: pull.as_vec(),
        angle,
        tol: body.resolution().xsect().mm(),
    };
    let (with, moves, leans, fits) = new_surfaces(body, faces, &draft)?;
    if angle == 0.0 {
        let (same, changes) = body
            .edit()
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        return Ok(Done::new(same, changes, Report::empty(0)));
    }
    // A whole round wall contracting: the body less its radial sweep (`contract`).
    if let Some(c) = contract::choose(body, &with)? {
        return contract::build(body, &c, cx);
    }
    // A recess through a drafted face's rim that the draft leans out past closes into a
    // pocket: the draft made without it, the pocket cut after (`covered`).
    let recesses = covered::choose(body, &with);
    if !recesses.is_empty() {
        return covered::build(body, &recesses, faces, cx, |b, cx| {
            draft_faces(b, faces, neutral, pull, angle, cx)
        });
    }
    // Smooth edges between a drafted wall and a drafted wall or plane have no transverse
    // section: given (`wall`).
    let known = Known {
        carry: None,
        given: wall::given_edges(body, &leans, &draft),
        records: BTreeMap::new(),
        fits,
        images: BTreeMap::new(),
        finish: Finish::Oriented,
        open: BTreeSet::new(),
        pinches: crate::replace::Pinches::Part,
    };
    let (replaced, touched) = match replace_open(body, &with, known, cx) {
        // The sides may meet and consume a face: the roof route (`roof` module docs).
        Err(
            e @ LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
                ..
            })),
        ) => {
            return match roof_draft(body, &with, neutral, pull, cx)? {
                Some(roof) => Ok(roof),
                None => {
                    Err(passed_wall(body, &with, &e)?.map_or(e, |m| DraftRefusal::from(m).into()))
                }
            };
        }
        Err(e) => {
            return Err(passed_wall(body, &with, &e)?.map_or(e, |m| DraftRefusal::from(m).into()));
        }
        Ok(r) => r,
    };
    // A face whose loops now cross is rebuilt from the stretches that bound it, the pin's
    // `resolve_crossing_loops` on its offset faces (`crossing` module docs), before the
    // checks read the body.
    let crossed: Vec<FaceId> = touched
        .iter()
        .copied()
        .filter(|&f| crate::crossing::loops_cross(&replaced.body, f))
        .collect();
    let (replaced, caps) = match crate::crossing::resolve_crossing_loops(
        &replaced.body,
        &touched,
        &BTreeSet::new(),
        cx,
    )? {
        Some(r) => {
            // The faces rebuilt: their surfaces cap the band the drafted faces sweep.
            let caps: Vec<Surface> = crossed
                .iter()
                .filter(|&&f| !crate::crossing::loops_cross(&r.body, f))
                .filter_map(|&f| r.body.face(f).map(|x| x.surface().clone()))
                .collect();
            let changes = replaced.changes.then(r.changes, &r.body, |o| o);
            let work = replaced.report.work.saturating_add(r.report.work);
            (Done::new(r.body, changes, Report::empty(work)), caps)
        }
        None => (replaced, Vec::new()),
    };
    // A curved face whose one loop now crosses itself (a boss's wall whose foot, carried
    // across by a drafted side, passes its own end rim) is rebuilt as by `replace_faces`
    // (PF1998); one of a kind not rebuilt is refused by `loops_hold` below.
    // perf: a face found crossing itself pays the meetings of each pair of its edges and one
    // section; the uv loops read here are taken by loops_hold where nothing was rebuilt.
    let (replaced, found) = crate::replace::themselves_resolved(replaced, &touched, cx)?;
    let checked = break_through(body, &replaced.body, &moves, angle, &caps, cx)?;
    // A break-through names the face and the hole; any other crossing of the faces' loops
    // is the replacement's own refusal.
    loops_hold_read(&replaced.body, &touched, &found.read)?;
    Ok(Done::new(
        replaced.body,
        replaced.changes,
        Report::empty(replaced.report.work + checked),
    ))
}

/// Each of `faces` with its new surface under the draft `draft`, its move for the
/// break-through bound, the leans of the drafted walls and rounds, and the certified fit
/// accuracies of the drafted walls' nets (row `PF2557`).
#[allow(clippy::type_complexity)]
fn new_surfaces(
    body: &Brep,
    faces: &[FaceId],
    draft: &Pull,
) -> Result<
    (
        Vec<(FaceId, Surface)>,
        Vec<(FaceId, Move)>,
        BTreeMap<FaceId, wall::Lean>,
        BTreeMap<FaceId, Accuracy>,
    ),
    LocalError,
> {
    let mut seen = BTreeSet::new();
    let mut with = Vec::with_capacity(faces.len());
    let mut moves = Vec::with_capacity(faces.len());
    let mut leans = BTreeMap::new();
    let mut fits = BTreeMap::new();
    for &f in faces {
        let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        if !seen.insert(f) {
            return Err(ReplaceRefusal::Repeated { face: f }.into());
        }
        let out = out_sign(body, f)?;
        let (surface, mv) = match face.surface() {
            Surface::Plane(p) => {
                let (s, mv) = plane_draft(p, out, draft, f)?;
                if let Surface::Plane(q) = &s
                    && let Some(lean) =
                        wall::Lean::plane(q.frame().x().as_vec(), q.frame().z().as_vec(), draft.dir)
                {
                    leans.insert(f, lean);
                }
                (s, mv)
            }
            Surface::Cylinder(c) => {
                let axial = Axial {
                    frame: *c.frame(),
                    radius: c.radius().mm(),
                    half: 0.0,
                    sense: c.sense(),
                };
                round_lean(cone_draft(&axial, out, draft, f)?, &mut leans, f)
            }
            Surface::Cone(c) => {
                let axial = Axial {
                    frame: *c.frame(),
                    radius: c.radius().mm(),
                    half: c.half_angle(),
                    sense: c.sense(),
                };
                round_lean(cone_draft(&axial, out, draft, f)?, &mut leans, f)
            }
            Surface::Sphere(_) | Surface::Torus(_) => {
                return Err(DraftRefusal::NotPlaneOrCone { face: f }.into());
            }
            Surface::Nurbs(n) => {
                let (s, mv, lean, fit) = wall::wall_draft(n, out, draft, f, body.resolution())?;
                leans.insert(f, lean);
                if let Some(fit) = fit {
                    fits.insert(f, fit);
                }
                (s, mv)
            }
            _ => return Err(DraftUnsupported::NotAnalytic { face: f }.into()),
        };
        with.push((f, surface));
        moves.push((f, mv));
    }
    Ok((with, moves, leans, fits))
}

/// The new surface of each of `faces` under the draft [`draft_faces`] makes with the same
/// arguments, in the order asked: what each drafted face moves onto, before the body is
/// closed around them.
///
/// # Errors
///
/// [`draft_faces`]' refusals of its input ([`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`],
/// [`ReplaceRefusal::Repeated`], [`LocalRefusal::Draft`]) and [`LocalCause::Draft`] for a face
/// not handled yet.
pub fn draft_surfaces(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: f64,
) -> Result<Vec<(FaceId, Surface)>, LocalError> {
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    if !(angle.is_finite() && angle.abs() < FRAC_PI_2) {
        return Err(DraftRefusal::AngleOutOfRange.into());
    }
    let draft = Pull {
        normal: neutral.frame().z().as_vec(),
        origin: neutral.frame().origin(),
        dir: pull.as_vec(),
        angle,
        tol: body.resolution().xsect().mm(),
    };
    Ok(new_surfaces(body, faces, &draft)?.0)
}

/// A drafted cylinder's or cone's surface and move, its lean recorded for the edges beside a
/// drafted wall (`wall`).
fn round_lean(
    (surface, mv): (Surface, Move),
    leans: &mut BTreeMap<FaceId, wall::Lean>,
    f: FaceId,
) -> (Surface, Move) {
    let lean = match &surface {
        Surface::Cylinder(c) => Some((*c.frame(), c.sense(), 0.0)),
        Surface::Cone(c) => Some((*c.frame(), c.sense(), c.slope())),
        _ => None,
    };
    if let Some((frame, sense, k)) = lean {
        let axis = frame.z().as_vec() * sense.sign();
        leans.insert(f, wall::Lean::round(frame.origin(), axis, k));
    }
    (surface, mv)
}

/// The draft's neutral plane, pull and angle.
struct Pull {
    /// `N`, unit.
    normal: Vec3,
    origin: Point3,
    /// `p`, unit.
    dir: Vec3,
    angle: f64,
    /// The body's intersection resolution, mm: a circle no wider is the apex.
    tol: f64,
}

/// A cylinder (half-angle 0) or cone.
struct Axial {
    frame: Frame,
    radius: f64,
    half: f64,
    sense: Sense,
}

/// How a drafted face's surface moved, for the break-through bound.
#[derive(Clone, Copy)]
enum Move {
    /// About `hinge`, from outward normal `n` toward `lean`, `sin alpha` enclosed.
    Plane {
        hinge: Point3,
        n: Vec3,
        lean: Vec3,
        sin_alpha: Ivl,
    },
    /// About the circle of radius `r0` at `centre` square to `up` (the axis along the
    /// pull), from the generator at `psi0` (the angle of `d rho / d h` along the pull);
    /// `s` is +1 for a pin.
    Cone {
        centre: Point3,
        up: Vec3,
        r0: f64,
        psi0: f64,
        s: f64,
    },
    /// A swept face's drafted wall (`wall`): no closed-form bound on where it first
    /// reaches a box.
    Wall,
}

/// +1 when the face's natural normal points out of the material, -1 when into it.
fn out_sign(body: &Brep, face: FaceId) -> Result<f64, LocalError> {
    out_side(body, face)?.ok_or_else(|| DraftRefusal::NoMaterialSide { face }.into())
}

/// +1 when the face's natural normal points out of the material, -1 when into it, and `None`
/// for a face with solid on both sides or neither (a sheet's).
pub(crate) fn out_side(body: &Brep, face: FaceId) -> Result<Option<f64>, LocalError> {
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    Ok(
        match (
            f.shell(FaceSide::Front).region().is_solid(),
            f.shell(FaceSide::Back).region().is_solid(),
        ) {
            (false, true) => Some(1.0),
            (true, false) => Some(-1.0),
            _ => None,
        },
    )
}

/// `Some(1)` or `Some(-1)` when every number in `x` has that sign.
fn proved_sign(x: Ivl) -> Option<f64> {
    if x.lo > 0.0 {
        Some(1.0)
    } else if x.hi < 0.0 {
        Some(-1.0)
    } else {
        None
    }
}

/// The planar face's new plane (module docs).
fn plane_draft(
    plane: &Plane,
    out: f64,
    d: &Pull,
    face: FaceId,
) -> Result<(Surface, Move), DraftRefusal> {
    let (big_n, p) = (d.normal, d.dir);
    let n = plane.frame().z().as_vec() * out;
    if n.dot(p).abs() > PLANE_ACROSS_PULL {
        return Err(DraftRefusal::PlaneAcrossPull { face });
    }
    if p.dot(big_n).abs() < PULL_ACROSS_PLANE {
        return Err(DraftRefusal::PullInNeutralPlane { face });
    }
    let parallel = DraftRefusal::PlaneParallelToNeutral { face };
    // the hinge proof, in intervals
    let (ni, bi, pi) = (n.map(Ivl::from), big_n.map(Ivl::from), p.map(Ivl::from));
    let along = ni.cross(bi);
    let m = bi - ni * ni.dot(bi);
    let mn = m.dot(bi);
    if !(mn.lo > 0.0 && mn.hi - mn.lo <= HINGE_CONDITION * mn.lo) {
        return Err(parallel);
    }
    let Some(lean) = proved_sign(along.cross(ni).dot(pi)) else {
        return Err(DraftRefusal::HingeAlongPull { face });
    };
    let axis = n.cross(big_n).normalized().ok_or(parallel)?.as_vec() * lean;
    let mf = big_n - n * n.dot(big_n);
    let o = plane.frame().origin();
    let hinge = o + mf * ((d.origin - o).dot(big_n) / mf.dot(big_n));
    if !hinge.is_finite() {
        return Err(parallel);
    }
    let lean_dir = axis.cross(n);
    let sin_alpha = lean_dir.map(Ivl::from).dot(pi);
    let sa = lean_dir.dot(p);
    let ratio = fmath::sin(d.angle) / sa;
    if !(sa > 0.0 && ratio.abs() <= 1.0) {
        let clear = (sin_alpha.lo > 0.0).then(|| round_down(fmath::asin(sin_alpha.lo.min(1.0))));
        return Err(DraftRefusal::AngleTooSteep { face, clear });
    }
    let (sp, cp) = fmath::sin_cos(fmath::asin(ratio));
    let normal = n * cp + lean_dir * sp;
    let frame = Frame::new(hinge, normal * out, axis).ok_or(parallel)?;
    let mv = Move::Plane {
        hinge,
        n,
        lean: lean_dir,
        sin_alpha,
    };
    Ok((Surface::Plane(Plane::new(frame)), mv))
}

/// The cylinder's or cone's new surface (module docs).
fn cone_draft(
    c: &Axial,
    out: f64,
    d: &Pull,
    face: FaceId,
) -> Result<(Surface, Move), DraftRefusal> {
    // `v`, along which the radius grows, runs along the frame's z times the sense.
    let z = c.frame.z().as_vec() * c.sense.sign();
    let along = z.dot(d.dir);
    if (along.abs() - 1.0).abs() > AXIS_ALONG_PULL {
        return Err(DraftRefusal::AxisNotAlongPull { face });
    }
    let sp = along.signum();
    let zn = z.dot(d.normal);
    if zn.abs() < PULL_ACROSS_PLANE {
        return Err(DraftRefusal::AxisInNeutralPlane { face });
    }
    let o = c.frame.origin();
    let v0 = (d.origin - o).dot(d.normal) / zn;
    let k = if c.half == 0.0 {
        0.0
    } else {
        fmath::tan(c.half)
    };
    let r0 = k * v0 + c.radius;
    // The apex's own height `-r / k` is a rounding away from the stored slope's, so a
    // circle within the resolution of a point is the apex.
    if r0.partial_cmp(&d.tol) != Some(core::cmp::Ordering::Greater) {
        return Err(DraftRefusal::NeutralPlanePastApex { face });
    }
    let s = if c.sense.sign() * out > 0.0 {
        1.0
    } else {
        -1.0
    };
    let half = c.half - sp * s * d.angle;
    if half.abs() >= FRAC_PI_2 {
        return Err(DraftRefusal::ConeCloses { face });
    }
    let centre = o + z * v0;
    let frame = Frame::from_axes(centre, c.frame.x().as_vec(), c.frame.z().as_vec())
        .map_err(|_| DraftRefusal::AxisInNeutralPlane { face })?;
    let surface = if half == 0.0 {
        Cylinder::new(frame, Length::from_mm(r0), c.sense).map(Surface::Cylinder)
    } else {
        Cone::new(frame, Length::from_mm(r0), half, c.sense).map(Surface::Cone)
    }
    .map_err(|_| DraftRefusal::ConeCloses { face })?;
    let mv = Move::Cone {
        centre,
        up: z * sp,
        r0,
        psi0: sp * c.half,
        s,
    };
    Ok((surface, mv))
}

/// Enclosed vectors, for [`missed_wall`]'s proofs.
type Iv3 = Vec3<Ivl>;

/// The surface of a drafted face or of the third face at its corner, enclosed.
#[derive(Clone, Copy)]
enum Carrier {
    /// The points `x` with `n . (x - point) = 0`.
    Plane {
        point: Iv3,
        n: Iv3,
    },
    Round(Round),
}

/// A cylinder or cone, enclosed: the points `x` whose distance from the axis is
/// `|r + t z|` at the height `z = axis . (x - origin)`. The enclosure of an
/// [`axial::Axial`] ([`Round::of`]), so the draft's proofs and the local reach read one form of
/// the surface.
#[derive(Clone, Copy)]
struct Round {
    origin: Iv3,
    /// Unit.
    axis: Iv3,
    r: Ivl,
    t: Ivl,
}

/// `v` over its length.
fn unit_ivl(v: Iv3) -> Iv3 {
    v * (Ivl::from(1.0) / v.dot(v).sqrt())
}

impl Carrier {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Plane(p) => Some(Self::Plane {
                point: p.frame().origin().to_vec().map(Ivl::from),
                n: p.frame().z().as_vec().map(Ivl::from),
            }),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                Round::of(&Implicit::of(s)?.axial()?).map(Self::Round)
            }
            _ => None,
        }
    }

    /// A normal of the surface at `p` on it.
    fn normal(&self, p: Iv3) -> Iv3 {
        match self {
            Self::Plane { n, .. } => *n,
            Self::Round(q) => {
                let w = p - q.origin;
                let z = w.dot(q.axis);
                w - q.axis * (z + q.t * (q.r + q.t * z))
            }
        }
    }
}

impl Round {
    /// The enclosure of the cylinder or cone `q` (the axial form the local reach reads,
    /// [`Implicit::axial`]): its axis made unit in intervals, its slope (the half angle's
    /// tangent, which `fmath::tan` rounds) widened by two units either way. `None` for a
    /// sphere.
    fn of(q: &axial::Axial) -> Option<Self> {
        let axial::Axial::Cone {
            origin,
            axis,
            radius,
            slope,
        } = *q
        else {
            return None;
        };
        #[allow(clippy::float_cmp)] // a cylinder's slope is exactly nought
        let t = if slope == 0.0 {
            Ivl::from(0.0)
        } else {
            Ivl::new(round_down(round_down(slope)), round_up(round_up(slope)))
        };
        Some(Self {
            origin: origin.map(Ivl::from),
            axis: unit_ivl(axis.map(Ivl::from)),
            r: Ivl::from(radius),
            t,
        })
    }

    /// The distance from the axis of every point at a height in `z`.
    fn rho(&self, z: Ivl) -> Ivl {
        let x = self.r + self.t * z;
        Ivl::new(x.mig(), x.mag())
    }

    /// Whether `self` and `other` are proved to have no common point within `reach` of `p` at
    /// the heights along `self`'s axis within `band` of `p`'s.
    ///
    /// At such a point each surface's distance from its own axis line is known, `other`'s up
    /// to the tilt between the axes; `self`'s circle and `other`'s, about lines `d` apart,
    /// share no point where `d` is over the sum of the radii or under their difference. With
    /// the axes within `e` of one line and the point within `l` of `other`'s origin, its
    /// height along one axis is within `e l` of that along the other, and the squares of its
    /// distances from the two lines through that origin are within `e l (2 + e) l`.
    fn apart(&self, other: &Carrier, p: Iv3, band: f64, reach: f64) -> bool {
        let z = (p - self.origin).dot(self.axis) + Ivl::new(-band, band);
        let mine = self.rho(z);
        match other {
            Carrier::Plane { point, n } => {
                // n . (x - point), x = origin + z axis + rho w, w unit and square to the axis
                let along = n.dot(self.axis);
                let across = *n - self.axis * along;
                let swing = (Ivl::from(mine.mag()) * across.dot(across).sqrt()).mag();
                let f = n.dot(self.origin - *point) + along * z + Ivl::new(-swing, swing);
                f.mig() > 0.0
            }
            Carrier::Round(q) => {
                let Some(sense) = proved_sign(q.axis.dot(self.axis)) else {
                    return false;
                };
                let sense = Ivl::from(sense);
                let off = q.axis - self.axis * sense;
                let e = Ivl::from(off.dot(off).sqrt().mag());
                let from = p - q.origin;
                let l = Ivl::from((from.dot(from).sqrt() + Ivl::from(reach)).mag());
                let shift = (e * l).mag();
                let between = q.origin - self.origin;
                let height = between.dot(self.axis);
                let theirs = q.rho((z - height) * sense + Ivl::new(-shift, shift));
                let lean = (e * l * (Ivl::from(2.0) + e) * l).mag();
                let (lean, square) = (Ivl::new(-lean, lean), theirs * theirs);
                let theirs = (square + lean).sqrt();
                let side = between - self.axis * height;
                let d = side.dot(side).sqrt();
                (mine + theirs).hi < d.lo || (mine - theirs).mig() > d.hi
            }
        }
    }

    /// A distance from `p` within which `self` and `other` are proved to have no common
    /// point: `size` halved until the proof holds, 64 times at most.
    fn clear(&self, other: &Carrier, p: Iv3, size: f64) -> Option<f64> {
        core::iter::successors(Some(size), |h| Some(0.5 * h))
            .take(64)
            .find(|&h| h.is_finite() && h > 0.0 && self.apart(other, p, h, h))
    }

    /// Whether `self` and `other` are proved to have no common point on the plane through
    /// `point` with normal `n`: anywhere, for a plane `other` (the line of the planes misses
    /// `self`), or within `reach` of `p` where the plane lies square to `self`'s axis.
    fn apart_on(&self, other: &Carrier, (point, n): (Iv3, Iv3), p: Iv3, reach: f64) -> bool {
        match other {
            Carrier::Plane { point: q, n: m } => {
                // the line's points are q + w0 + s d; `self`'s equation there is
                // a s^2 + 2 b s + c
                let d = n.cross(*m);
                let dd = d.dot(d);
                if !dd.is_positive() {
                    return false;
                }
                let w0 = m.cross(d) * (n.dot(point - *q) / dd) + (*q - self.origin);
                let (zd, z0) = (d.dot(self.axis), w0.dot(self.axis));
                let x0 = self.r + self.t * z0;
                let a = dd - zd * zd - self.t * zd * (self.t * zd);
                let b = w0.dot(d) - z0 * zd - x0 * self.t * zd;
                let c = w0.dot(w0) - z0 * z0 - x0 * x0;
                (b * b - a * c).hi < 0.0
            }
            Carrier::Round(_) => {
                let Some(sense) = proved_sign(n.dot(self.axis)) else {
                    return false;
                };
                // n . (x - p) = n . (point - p) on the plane, so the height is within this
                let off = n - self.axis * Ivl::from(sense);
                let tilt = off.dot(off).sqrt() * Ivl::from(reach);
                let band = Ivl::from(n.dot(point - p).mag()) + tilt;
                self.apart(other, p, band.mag(), reach)
            }
        }
    }
}

/// A moved face's new surface proved to pass a kept cylinder or cone wall it crossed at a
/// corner, so the corner has no image and the wall would have to be cut back or closed (the
/// pin's `reach::corner_refusal` and `side_misses_face`, #18252, #24982).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MissedWall {
    /// The moved face.
    pub face: FaceId,
    /// The kept wall.
    pub wall: FaceId,
    /// Their corner.
    pub vertex: VertexId,
    /// A certified distance from `vertex`, mm, within which the new surface and `wall` have
    /// no common point.
    pub clear: f64,
}

impl From<MissedWall> for DraftRefusal {
    fn from(m: MissedWall) -> Self {
        Self::MissesWall {
            face: m.face,
            wall: m.wall,
            vertex: m.vertex,
            clear: m.clear,
        }
    }
}

/// The wall passed where a replacement that failed with `e` failed at a corner the draft has
/// no image for ([`missed_wall`] on the faces `e` names): a gap that does not close or a
/// section not made. `None` where that is not shown: `e` stands.
fn passed_wall(
    body: &Brep,
    with: &[(FaceId, Surface)],
    e: &LocalError,
) -> Result<Option<MissedWall>, LocalError> {
    let named: BTreeSet<FaceId> = match e {
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose { faces })) => {
            faces.iter().copied().collect()
        }
        LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
            edge, ..
        })) => body
            .edge(*edge)
            .ok_or_else(|| absent((*edge).into()))?
            .fins()
            .map(|f| f.face)
            .collect(),
        _ => return Ok(None),
    };
    missed_wall(body, with, &named)
}

/// Of the faces `named` where a replacement of the faces of `with` on their new surfaces
/// failed, a moved face and a kept cylinder or cone crossing at a vertex of three faces whose
/// third is a plane, where the new surface and the wall are proved to have no common point on
/// the third face's plane and none within more than the resolution of the vertex: the corner
/// has no image (the pin's `reach::corner_refusal`, #18252). `None` where that is not shown.
///
/// # Errors
///
/// [`LocalError`] for a dangling id.
pub fn missed_wall(
    body: &Brep,
    with: &[(FaceId, Surface)],
    named: &BTreeSet<FaceId>,
) -> Result<Option<MissedWall>, LocalError> {
    let tol = body.resolution().xsect().mm();
    let moved = |f: FaceId| with.iter().find(|(g, _)| *g == f).map(|(_, s)| s);
    let old = |f: FaceId| body.face(f).and_then(|g| Carrier::of(g.surface()));
    for &wall in named {
        let Some(Carrier::Round(round)) = old(wall).filter(|_| moved(wall).is_none()) else {
            continue;
        };
        for &face in named {
            let (Some(new), Some(was)) = (moved(face).and_then(Carrier::of), old(face)) else {
                continue;
            };
            for vertex in face_vertices(body, face).intersection(&face_vertices(body, wall)) {
                let v = body
                    .vertex(*vertex)
                    .ok_or_else(|| absent((*vertex).into()))?;
                let around: BTreeSet<FaceId> = v
                    .edges()
                    .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                    .collect();
                let mut rest = around.iter().filter(|f| **f != face && **f != wall);
                let (Some(&third), None) = (rest.next(), rest.next()) else {
                    continue;
                };
                let third = moved(third).map_or_else(|| old(third), Carrier::of);
                let Some(Carrier::Plane { point, n }) = third else {
                    continue;
                };
                let p = v.point().to_vec().map(Ivl::from);
                let (a, b) = (was.normal(p), Carrier::Round(round).normal(p));
                let cross = a.cross(b);
                let least = Ivl::from(TANGENT_ANGLE * TANGENT_ANGLE) * a.dot(a) * b.dot(b);
                let crossed = cross.dot(cross).lo > least.hi;
                let Some(size) = body
                    .bounding_box()
                    .map(|b| b.min().distance(b.max()))
                    .filter(|_| crossed)
                else {
                    continue;
                };
                if !round.apart_on(&new, (point, n), p, size) {
                    continue;
                }
                if let Some(clear) = round.clear(&new, p, size).filter(|h| *h > tol) {
                    return Ok(Some(MissedWall {
                        face,
                        wall,
                        vertex: *vertex,
                        clear,
                    }));
                }
            }
        }
    }
    Ok(None)
}

/// The break-through check on the replaced body `new` (module docs): the work done.
fn break_through(
    old: &Brep,
    new: &Brep,
    moves: &[(FaceId, Move)],
    angle: f64,
    caps: &[Surface],
    cx: &mut Cx<'_>,
) -> Result<u64, LocalError> {
    let res = new.resolution();
    let mut budget = cx.budget();
    let mut work = Work {
        body: new,
        new: BTreeMap::new(),
        res,
        tol: res.xsect().mm(),
        budget: &mut budget,
        stop: cx.stop,
        calls: 0,
        carry: None,
        given: BTreeMap::new(),
        images: BTreeMap::new(),
        wide: BTreeMap::new(),
        no_wide: false,
        owed: Vec::new(),
        feet: crate::feet::Feet::default(),
        sampled: None,
        fits: BTreeMap::new(),
        noded: Vec::new(),
        node_runs: Vec::new(),
        held: crate::delete::Held::WORLD,
        open: BTreeSet::new(),
    };
    let drafted: BTreeSet<FaceId> = moves.iter().map(|(f, _)| *f).collect();
    for &(d, mv) in moves {
        let df = new.face(d).ok_or(LocalRefusal::NoFace(d))?;
        let near = face_vertices(new, d);
        let dbox = df.bounding_box();
        let old_surface = old
            .face(d)
            .ok_or(LocalRefusal::NoFace(d))?
            .surface()
            .clone();
        let signs = (out_sign(old, d)?, out_sign(new, d)?);
        for g in new.faces() {
            let gid = g.id();
            // a pair of drafted faces is checked once
            if gid == d || (drafted.contains(&gid) && gid < d) {
                continue;
            }
            let verts = face_vertices(new, gid);
            if !verts.is_disjoint(&near) {
                continue;
            }
            work.stop.check().map_err(|_| LocalError::Stopped)?;
            let gbox = g.bounding_box();
            let refuse = || -> LocalError {
                let clear = gbox.and_then(|b| clear_angle(&mv, &b, angle));
                DraftRefusal::BreaksThrough {
                    face: d,
                    hole: gid,
                    clear,
                }
                .into()
            };
            let meet = match (dbox, gbox) {
                (Some(a), Some(b)) => a.intersect(b).is_some(),
                _ => true,
            };
            if meet && sections_meet(&mut work, d, gid)? {
                return Err(refuse());
            }
            if in_band(&mut work, d, &old_surface, signs, gid, &verts, caps)? {
                return Err(refuse());
            }
        }
    }
    Ok(work.calls)
}

/// The vertices of the face's loops.
fn face_vertices(body: &Brep, face: FaceId) -> BTreeSet<VertexId> {
    body.face(face)
        .map_or_default(|f| f.uses().map(|u| u.start().id()).collect())
}

/// Whether `p` (on both surfaces) lies on face `f`'s region, its boundary included.
fn on_face(work: &mut Work<'_, '_>, f: FaceId, p: Point3) -> Result<bool, LocalError> {
    let body = work.body;
    let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    let (uv, _) = work.foot(face.surface(), p)?;
    Ok(matches!(
        face.contains_uv(uv),
        Some(UvSide::Inside | UvSide::Near) | None
    ))
}

/// Whether the surfaces of `d` and `g` meet inside both faces.
fn sections_meet(work: &mut Work<'_, '_>, d: FaceId, g: FaceId) -> Result<bool, LocalError> {
    let body = work.body;
    let (df, gf) = (
        body.face(d).ok_or(LocalRefusal::NoFace(d))?,
        body.face(g).ok_or(LocalRefusal::NoFace(g))?,
    );
    let nurbs =
        matches!(gf.surface(), Surface::Nurbs(_)) || matches!(df.surface(), Surface::Nurbs(_));
    if !nurbs && !is_analytic(gf.surface()) {
        return Err(DraftUnsupported::NotAnalytic { face: g }.into());
    }
    let ed = df.uv_box().ok_or(LocalCause::NoUvBox(d))?;
    let eg = gf.uv_box().ok_or(LocalCause::NoUvBox(g))?;
    work.calls += 1;
    // An analytic pair with no closed form here meets by the general method, as a pair with a
    // NURBS side does and as `replace` sections one (row `PF737`: a drafted cone beside a
    // boss's cylinder off its axis).
    let closed = if nurbs {
        Closed::General
    } else {
        analytic::intersect(
            df.surface(),
            &ed,
            gf.surface(),
            &eg,
            [Accuracy::ZERO; 2],
            work.res,
        )
    };
    let (curves, points) = match closed {
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            (curves, points.iter().map(|p| p.point).collect())
        }
        // Wholly or partly one surface (`Mixed`: an extrusion partly in a plane).
        Closed::Solved(Intersection::Coincident(_) | Intersection::Mixed { .. }) => {
            return Err(DraftUnsupported::Coincident { face: d, other: g }.into());
        }
        Closed::Solved(_) => return Ok(false),
        _ => match work.trace((df.surface(), &ed), (gf.surface(), &eg)) {
            Ok(Trace::Pieces { pieces, touches }) => (pieces, touches),
            Ok(Trace::Coincident) => {
                return Err(DraftUnsupported::Coincident { face: d, other: g }.into());
            }
            Err(SsiError::Stopped) => return Err(LocalError::Stopped),
            Err(cause) => {
                return Err(DraftUnsupported::Section {
                    face: d,
                    other: g,
                    cause,
                }
                .into());
            }
        },
    };
    let on_both = |work: &mut Work<'_, '_>, p: Point3| -> Result<bool, LocalError> {
        Ok(on_face(work, d, p)? && on_face(work, g, p)?)
    };
    for &p in &points {
        if on_both(work, p)? {
            return Ok(true);
        }
    }
    for piece in &curves {
        let mut cuts = Vec::new();
        for (f, pair) in [(d, g), (g, d)] {
            cuts.extend(edge_cuts(work, (d, g), f, pair, piece)?);
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let (t0, t1) = (piece.span.min(), piece.span.max());
        let mut at = t0;
        let mut tests = Vec::with_capacity(2 * cuts.len() + 1);
        for &t in cuts.iter().filter(|&&t| t > t0 && t < t1) {
            tests.push(0.5 * (at + t));
            tests.push(t);
            at = t;
        }
        tests.push(0.5 * (at + t1));
        for t in tests {
            if on_both(work, piece.curve.point(t))? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The parameters over `piece`'s span where it (on face `f`'s surface and `pair`'s) crosses
/// an edge of `f`: one curve-surface intersection per edge, against the surface of its other
/// face, the hits on the edge kept. Where that is a NURBS curve against a NURBS surface, the
/// edge's own curve is met with `pair`'s surface instead and the hits on the piece kept.
/// Seams and collapsed edges bound nothing in uv and are passed over. `(d, g)` name the
/// pair for a refusal.
fn edge_cuts(
    work: &mut Work<'_, '_>,
    (d, g): (FaceId, FaceId),
    f: FaceId,
    pair: FaceId,
    piece: &IntersectionCurve,
) -> Result<Vec<f64>, LocalError> {
    let body = work.body;
    let (c, span) = (&piece.curve, &piece.span);
    let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    let edges: BTreeSet<_> = face.uses().map(|u| u.edge().id()).collect();
    let near = 16.0 * work.tol;
    let mut cuts = Vec::new();
    for e in edges {
        let [a, b] = work.fins(e)?;
        let other = if a == f { b } else { a };
        if other == f {
            continue;
        }
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            continue;
        };
        let of = body.face(other).ok_or(LocalRefusal::NoFace(other))?;
        let se = of.uv_box().ok_or(LocalCause::NoUvBox(other))?;
        work.calls += 1;
        let hits =
            match intersect_curve(c, span, of.surface(), &se, work.res, work.budget, work.stop) {
                Err(SurfaceError::NurbsIntersection) => {
                    cuts.extend(edge_on_pair(
                        work,
                        (d, g),
                        e,
                        (curve, interval),
                        pair,
                        piece,
                    )?);
                    continue;
                }
                hits => hits?,
            };
        for h in hits {
            match h {
                CurveSurfaceHit::Point { t, point, .. } => {
                    let inv = curve.invert_within(point, None, work.budget, work.stop)?;
                    let foot = inv.foot();
                    if foot.distance <= near && within(curve, interval, foot.at, near) {
                        cuts.push(t);
                    }
                }
                CurveSurfaceHit::Overlap { t } => cuts.extend([t.min(), t.max()]),
            }
        }
    }
    Ok(cuts)
}

/// The parameters on `piece` where edge `e`'s curve meets the surface of face `pair` (the
/// pair's face across from the edge's): the points on the edge and on both surfaces, so on
/// the section; each kept when its foot on `piece` lies on it and within its span.
fn edge_on_pair(
    work: &mut Work<'_, '_>,
    (d, g): (FaceId, FaceId),
    e: scx_brep::EdgeId,
    (curve, interval): (&Curve, &Extent1d),
    pair: FaceId,
    piece: &IntersectionCurve,
) -> Result<Vec<f64>, LocalError> {
    let body = work.body;
    let pf = body.face(pair).ok_or(LocalRefusal::NoFace(pair))?;
    let se = pf.uv_box().ok_or(LocalCause::NoUvBox(pair))?;
    let near = 16.0 * work.tol;
    work.calls += 1;
    let hits = match intersect_curve(
        curve,
        interval,
        pf.surface(),
        &se,
        work.res,
        work.budget,
        work.stop,
    ) {
        Err(SurfaceError::NurbsIntersection) => {
            return Err(DraftUnsupported::EdgeCut {
                face: d,
                other: g,
                edge: e,
            }
            .into());
        }
        hits => hits?,
    };
    let mut points = Vec::new();
    for h in hits {
        match h {
            CurveSurfaceHit::Point { point, .. } => points.push(point),
            CurveSurfaceHit::Overlap { t } => {
                points.extend([curve.point(t.min()), curve.point(t.max())]);
            }
        }
    }
    let mut cuts = Vec::with_capacity(points.len());
    for p in points {
        let inverted = piece
            .curve
            .invert_within(p, Some(&piece.span), work.budget, work.stop)?;
        let foot = inverted.foot();
        if foot.distance <= near {
            cuts.push(foot.at);
        }
    }
    Ok(cuts)
}

/// Whether `t` (or a period's shift of it) is in `interval`, within `near` of length along
/// `curve`.
fn within(curve: &Curve, interval: &Extent1d, t: f64, near: f64) -> bool {
    let speed = curve
        .jet::<1>(t, Approach::Above)
        .d
        .first()
        .map_or(1.0, |v| v.length().max(f64::MIN_POSITIVE));
    let slack = near / speed;
    let shifts = match curve.domain() {
        scx_num::domain::ParamDomain::Periodic { period, .. } => [0.0, period, -period],
        _ => [0.0; 3],
    };
    shifts.iter().any(|s| interval.contains_value(t + s, slack))
}

/// Whether a vertex of `g` (the middle of its uv box for a face without one) lies strictly
/// between `d`'s old surface and its new one, over `d`'s new region; a vertex on one of the
/// `caps` (the surfaces of faces the crossing resolution rebuilt) is on the band's boundary.
fn in_band(
    work: &mut Work<'_, '_>,
    d: FaceId,
    old: &Surface,
    signs: (f64, f64),
    g: FaceId,
    verts: &BTreeSet<VertexId>,
    caps: &[Surface],
) -> Result<bool, LocalError> {
    let body = work.body;
    let points: Vec<Point3> = verts
        .iter()
        .filter_map(|v| body.vertex(*v).map(scx_brep::Vertex::point))
        .collect();
    // A vertex on a face the crossing resolution rebuilt lies on the band's cap, not
    // strictly inside it: that face's loops now bound it as the stretches do.
    let mut capped = Vec::with_capacity(points.len());
    for q in points {
        let mut on_cap = false;
        for s in caps {
            if work.foot(s, q)?.1 <= work.tol {
                on_cap = true;
                break;
            }
        }
        if !on_cap {
            capped.push(q);
        }
    }
    if capped.is_empty() && !verts.is_empty() {
        return Ok(false);
    }
    let mut points = capped;
    if points.is_empty() {
        let gf = body.face(g).ok_or(LocalRefusal::NoFace(g))?;
        if let Some(b) = gf.uv_box() {
            points.push(gf.surface().point(b.mid()));
        }
    }
    let new = body
        .face(d)
        .ok_or(LocalRefusal::NoFace(d))?
        .surface()
        .clone();
    let tol = work.tol;
    for q in points {
        let side = |work: &mut Work<'_, '_>, s: &Surface, sign: f64| {
            let (uv, _) = work.foot(s, q)?;
            let n = s
                .normal(uv, [Approach::Above; 2])
                .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec);
            Ok::<(f64, Point2), LocalError>(((q - s.point(uv)).dot(n) * sign, uv))
        };
        let (a, _) = side(work, old, signs.0)?;
        let (b, uv) = side(work, &new, signs.1)?;
        if a.abs() > tol && b.abs() > tol && a.signum() != b.signum() {
            let face = body.face(d).ok_or(LocalRefusal::NoFace(d))?;
            if matches!(face.contains_uv(uv), Some(UvSide::Inside | UvSide::Near)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The corners of a box.
fn corners(b: &Extent3d) -> [Point3; 8] {
    let (lo, hi) = (b.min(), b.max());
    core::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    })
}

/// A certified lower bound on the `|angle|` at which the drafted surface first reaches the
/// box `b`, sweeping from 0 toward `angle`; `None` when the old surface already passes
/// through the box or no bound is proved.
fn clear_angle(mv: &Move, b: &Extent3d, angle: f64) -> Option<f64> {
    let s = angle.signum();
    let cs = corners(b);
    match *mv {
        Move::Plane {
            hinge,
            n,
            lean,
            sin_alpha,
        } => {
            let (n, lean) = (n.map(Ivl::from), lean.map(Ivl::from));
            let hinge = hinge.to_vec().map(Ivl::from);
            let mut side = None;
            let mut r_min = f64::INFINITY;
            for c in cs {
                let q = c.to_vec().map(Ivl::from) - hinge;
                let (a, bb) = (q.dot(n), q.dot(lean));
                let sa = proved_sign(a)?;
                if *side.get_or_insert(sa) != sa {
                    return None;
                }
                // reached as phi turns toward s when -s a / b > 0
                if (Ivl::from(-s) * a * bb).hi < 0.0 || bb.mag() == 0.0 {
                    continue;
                }
                r_min = r_min.min((Ivl::from(a.mig()) / Ivl::from(bb.mag())).lo);
            }
            if !r_min.is_finite() {
                return None;
            }
            let r = Ivl::from(r_min);
            let sin_psi = r / (Ivl::from(1.0) + r * r).sqrt();
            let sin_theta = (sin_psi * sin_alpha).lo;
            (sin_theta > 0.0).then(|| round_down(fmath::asin(sin_theta.min(1.0))))
        }
        Move::Cone {
            centre,
            up,
            r0,
            psi0,
            s: pin,
        } => {
            let (up, centre) = (up.map(Ivl::from), centre.to_vec().map(Ivl::from));
            let mut h = Ivl::new(f64::INFINITY, f64::NEG_INFINITY);
            let mut rho_hi = 0.0_f64;
            for c in cs {
                let q = c.to_vec().map(Ivl::from) - centre;
                let hc = q.dot(up);
                let radial = q - up * hc;
                h = Ivl::new(h.lo.min(hc.lo), h.hi.max(hc.hi));
                rho_hi = rho_hi.max(radial.dot(radial).sqrt().hi);
            }
            proved_sign(h)?;
            let mid = b.mid().to_vec().map(Ivl::from) - centre;
            let radial = mid - up * mid.dot(up);
            let half_diag = round_up(round_up(0.5 * b.min().distance(b.max())));
            let rho_lo = round_down(radial.dot(radial).sqrt().lo - half_diag).max(0.0);
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for hh in [h.lo, h.hi] {
                for rho in [rho_lo, rho_hi] {
                    let sigma = (Ivl::from(rho) - Ivl::from(r0)) / Ivl::from(hh);
                    lo = lo.min(round_down(fmath::atan(sigma.lo)));
                    hi = hi.max(round_up(fmath::atan(sigma.hi)));
                }
            }
            if !(lo.is_finite() && hi.is_finite()) {
                return None;
            }
            let turn = (Ivl::from(psi0) - Ivl::new(lo, hi)) * Ivl::from(pin);
            (proved_sign(turn)? == s).then(|| turn.mig())
        }
        Move::Wall => None,
    }
}

impl From<DraftRefusal> for LocalError {
    fn from(r: DraftRefusal) -> Self {
        Self::Refused(LocalRefusal::Draft(r))
    }
}

impl From<DraftUnsupported> for LocalError {
    fn from(u: DraftUnsupported) -> Self {
        Self::Unsupported(LocalCause::Draft(u))
    }
}
