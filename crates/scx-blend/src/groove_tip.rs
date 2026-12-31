// Written for solidcorex. Apache-2.0.
//! The equal chamfer of both rims of a closing groove: two planar walls that meet in a
//! concave straight edge (the groove's root) and cut a sphere, so each wall's rim is an arc
//! of a circle and the two rims close in a tip at each end of the root (row `PF6109`, ruling
//! D95: Brett's option F, reviews 1220zzME, 1221zzNS).
//!
//! Near the tips the groove is narrower than the chamfer, and the two chamfers must close.
//! The law, one construction for the whole family, decided from the geometry (no switch on
//! the closing angle or the chamfer's size, no retry on a failed meeting):
//!
//! 1. Each rim's chamfer is its D59 section (the foot `s` in along the wall, the foot `s`
//!    along the sphere's great circle square to the rim, the chord between them: a cone about
//!    the wall's normal through the sphere's centre) run on past the tips along the same
//!    supports, the whole way round the rim's circle. Its removal is that section turned the
//!    whole way about the axis, a ring.
//! 2. The right rim's ring is kept on its own side of the walls' bisector plane through the
//!    root, the left one's on the other side, and the part loses their union: the two bevels
//!    trim each other on the bisector, and only their exposed parts cut. Where the kept ring
//!    empties past each tip the two bevels have met: that is the long mitre, the plain
//!    mitre where they meet close to the tip, as the blend builds it elsewhere (option A).
//!    Where a rim's sphere rail lies wholly on its own side ([`Rim::rail_clearance`], [`closings`]) the bevel
//!    never meets the other and runs on round the part until its two ends join at the far
//!    side, the rail closing on itself smoothly; that is warned
//!    ([`scx_brep::op::WarningKind::ChamferRanRound`]), from the rails before the cut.
//!    At the size where the rails just touch the bisector (`s*`, zzME) the two regions touch
//!    at one point: the volume is continuous through it.
//!
//! Built as that cut: each section, carried on into the air past its feet and the rim (by
//! [`MARGIN`] of the distance), is revolved the whole way, intersected with its half-space,
//! the two united and subtracted. The faces on the two cones are the made faces, each
//! defined as its rim's chamfer between the wall and the sphere.
//!
//! The two revolves, two blocks, four Booleans and the strip's soundness share one allowance
//! of work.
//!
//! Where the bevels have run round and their rails pass close either side of the bisector
//! (just past `s*`), a strip of the two cones' material only about twice the rails' clearance
//! wide is left between the ball's two pieces, and today's Boolean does not always cut it
//! soundly (row `PF6219`): where the ball's parametric pole lies within the cut away strip
//! and the rails pass one zone from it, it keeps the pole and runs both rails through it, a
//! vertex whose faces fall in two pieces (a pole by the strip, or a strip wider, is decided
//! since PF6263). Until that is fixed, the cut is assembled only where its strip is sound: the
//! result's vertices have connected links ([`scx_check::pinched`]) and no two of the strip's
//! faces (the ball's pieces and the cones) are found to cross or left undecided
//! ([`scx_check::faces_cross_pairs`], the room check's question asked of those faces only).
//! Otherwise the chamfer is refused there, [`GrooveTipError::Broken`] or
//! [`GrooveTipError::Unresolved`] at the place: never the unsound body, never another route
//! or another frame.
//!
//! Where it applies (topology first, then the faces' kinds): every asked edge an equal chamfer
//! of one distance, on a chord section, no setbacks; the asked edges all on one face, the
//! ball, and each on one of exactly two others, the walls; each wall's one loop holds its rim's
//! edges, all asked, and one edge not asked that it shares with the other wall, the root; the
//! ball's loop through the rims holds the two rims and only the ball's own edges besides (its
//! seam, a pole); the root's two ends are two distinct vertices, the tips; the part is those
//! three faces and no other (an isolated grooved ball: nothing else in a run-round bevel's
//! way); the ball is an analytic sphere the part lies inside and each wall an analytic plane,
//! the other wall's rim lying on its outer side (the root is concave); and the walls' bisector
//! holds the sphere's centre (mirror geometry: there the two cones meet on the bisector). NURBS
//! images of these faces are not read as the sphere and planes they may be.
//!
//! The same groove on a torus (a torus's tube), a rod or a net has no cone for a rim's chamfer: there
//! the law is built from each wall's whole-rim chamfer by the blend ([`host`], rows `PF6268`,
//! `PF6270`, `PF7999`), chosen up front from the host's kind: a torus, a cylinder, or a net that
//! closes both ways or runs straight, as their images do, read as the net it is (rows `PF6337`,
//! `PF6375`). A net that closes one way and comes to a point at both its ends, as the ball's image
//! does, is taken where the bevels run round and the part is the three faces alone (issue 1087);
//! where they stop at each other the blend's own mitre at the tips is the same body. Any other
//! chamfer (one rim, a coil's helicoidal walls) is the blend's.

mod host;
mod host_seam;
mod pieces;

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Mm, Report, Warning, WarningKind, settle};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Located, VertexId};
use scx_check::{CheckError, Finding, Undecided};
use scx_curve::{Circle, Curve, CurveError};
use scx_make::{MakeError, Turn, block, revolve};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_ssi::SsiError;
use scx_surface::blend::{Blend, Section, Side, Support};
use scx_surface::{Surface, SurfaceError, pcurve_of};

use crate::carry_on::{own, stopped, stops};
use crate::insert::{Blended, InsertError, MadeFace};
use crate::past_opening::faces_of;
use crate::{BlendAsk, BlendOptions};

/// How far the section reaches past its feet and the rim into the air, as a share of the
/// chamfer's distance: the threaded rim's cone section's margin (the pin's
/// `rim_cone::MARGIN`), the same construction's.
const MARGIN: f64 = 0.125;

/// The most two unit directions may differ by to be taken as one axis (the pin's
/// `rim_cone::SAME_AXIS`, as [`crate::rim_cone`] reads it).
const SAME_AXIS: f64 = 1e-9;

/// Why a closing groove's chamfer, once [`plan`] has taken it, was not cut.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum GrooveTipError {
    /// A rim's removal (its section revolved, or the half-space it is kept in) was not made.
    Tool(MakeError),
    /// A Boolean of the cut did not finish.
    Boolean(BooleanError),
    /// The cut leaves none of the part.
    LeavesNone,
    /// The cut made no face on a rim's cone.
    NoConeFace,
    /// A cone face's definition as its rim's chamfer was not made.
    Definition,
    /// On the host cut by one wall alone, not exactly one loop of the wall runs through the
    /// groove's rim, or (with its cause) whether one does was not decided.
    RimLoop(Option<CurveError>),
    /// The host's point nearest the wall's whole rim was not found on its net (row `PF7393`).
    HostFoot(SurfaceError),
    /// The part runs out through the sides of the slab one wall is cut by: the host comes back
    /// beside the wall's whole rim (row `PF7095`).
    SlabSide,
    /// A wall's net is not carried on over the slab the wall is cut by (row `PF7393`).
    WallNet,
    /// Other material stands on the rod where a bevel runs out on it, and the cut would go in under
    /// it (row `PF7999`).
    RunsUnder,
    /// The picked solid does not come apart from the body's others (row `PF7999`).
    OtherSolid,
    /// The groove is in a face that runs on smoothly into others, on nets that are not shown to be
    /// pieces of one: there is no one host to follow each wall's whole rim on (row `PF9081`).
    RingParted,
    /// A wall's whole-rim chamfer keeps one offset where its faces' angle changes along the
    /// rim, so its distance is not held (row `PF1992`).
    NotHeld,
    /// The host's own seam, which a wall's cut took out of its part, was not put back in their
    /// union: a cut that stood in for it did not come out (row `PF7095`).
    Seam,
    /// The cut's result is not sound at `at`: a vertex whose faces fall in more than one
    /// piece, or two of the strip's faces that cross (row `PF6219`, the Boolean on the thin
    /// strip past `s*`).
    Broken {
        /// The vertex, or a point of the crossing.
        at: Point3,
    },
    /// Whether two of the strip's faces cross was not decided (row `PF6219`).
    Unresolved {
        /// Where the intersector stopped, where it says.
        at: Option<Point3>,
    },
    /// A bevel's rail passes a pole of the host's net at `at` so near that the rail's trace in the
    /// net's parameters turns within the tolerance there (issue 1087).
    NearPole {
        /// The rail's point there.
        at: Point3,
    },
    /// A bevel's fitted net turns at a joint of its pieces, which the full check finds (issue 1087).
    Creased {
        /// The bevel's face, in the part its wall cuts alone.
        face: FaceId,
    },
    /// The strip's faces were not asked to the end: the work allowance or a stop.
    Check(CheckError),
}

impl GrooveTipError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Tool(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Check(e) => e.kind(),
            Self::RimLoop(Some(e)) => e.kind(),
            Self::HostFoot(e) => e.kind(),
            Self::LeavesNone | Self::NoConeFace | Self::Definition => ErrorKind::Defect,
            Self::RimLoop(None)
            | Self::SlabSide
            | Self::WallNet
            | Self::RunsUnder
            | Self::OtherSolid
            | Self::RingParted
            | Self::NotHeld
            | Self::Seam
            | Self::Broken { .. }
            | Self::NearPole { .. }
            | Self::Creased { .. }
            | Self::Unresolved { .. } => ErrorKind::Unsupported,
        }
    }
}

impl core::fmt::Display for GrooveTipError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Tool(e) => write!(f, "a rim's removal is not made: {e}"),
            Self::Boolean(e) => write!(f, "the cut does not finish: {e}"),
            Self::LeavesNone => write!(f, "the cut leaves none of the part"),
            Self::NoConeFace => write!(f, "the cut makes no face on a rim's cone"),
            Self::Definition => write!(f, "a cone face is not defined as its rim's chamfer"),
            Self::RimLoop(None) => {
                write!(
                    f,
                    "the host cut by one wall has no one loop through the rim"
                )
            }
            Self::RimLoop(Some(e)) => write!(f, "the rim's loop is not found: {e}"),
            Self::HostFoot(e) => write!(f, "the host is not read along the rim: {e}"),
            Self::SlabSide => write!(f, "the part runs out beside one wall's whole rim"),
            Self::RingParted => write!(
                f,
                "the grooved face is one of several pieces that are not shown to be one surface"
            ),
            Self::WallNet => write!(f, "a wall's net does not run on as far as its cut"),
            Self::RunsUnder => write!(f, "a bevel would cut in under what stands on the rod"),
            Self::OtherSolid => write!(
                f,
                "the picked solid does not come apart from the others of the body"
            ),
            Self::NotHeld => write!(f, "a wall's whole rim is not chamfered at one distance"),
            Self::Seam => write!(f, "the host's own seam is not put back"),
            Self::Broken { .. } => write!(f, "the cut is not sound where its strip is thin"),
            Self::NearPole { .. } => {
                write!(
                    f,
                    "a bevel's rail passes too near a pole of the grooved face"
                )
            }
            Self::Creased { .. } => write!(f, "a bevel's fitted face has a crease"),
            Self::Unresolved { .. } => {
                write!(f, "whether the cut's strip faces cross is not decided")
            }
            Self::Check(e) => write!(f, "the cut's strip is not asked to the end: {e}"),
        }
    }
}

impl Located for GrooveTipError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Tool(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::Broken { at } | Self::NearPole { at } => at.loci(),
            Self::Unresolved { at } => at.map_or_else(Vec::new, |p| p.loci()),
            Self::Creased { .. }
            | Self::Check(_)
            | Self::RimLoop(_)
            | Self::HostFoot(_)
            | Self::SlabSide
            | Self::WallNet
            | Self::RunsUnder
            | Self::OtherSolid
            | Self::RingParted
            | Self::NotHeld
            | Self::Seam
            | Self::LeavesNone
            | Self::NoConeFace
            | Self::Definition => Vec::new(),
        }
    }
}

/// The groove's faces and edges, read from the topology alone ([`groove`]).
struct Groove {
    /// A face the rims lie on: the one, or the first of those its surface is cut into.
    ball: FaceId,
    /// The two walls, each with its rim's edges (in the order asked).
    walls: [(FaceId, Vec<EdgeId>); 2],
    /// The root's two ends.
    tips: [VertexId; 2],
}

/// One rim's chamfer, laid out ([`rim`]): its section in the half-plane through the cone's
/// axis at the rim's middle.
struct Rim {
    /// The foot of the sphere's centre on the wall: the rim's centre.
    centre: Point3,
    /// The wall's unit normal into the material: the cone's axis.
    axis: Vec3,
    /// The unit direction in the wall from the centre to the rim's middle.
    radial: Vec3,
    /// The rim's radius.
    radius: f64,
    /// The foot on the wall's radius (`radius - s`).
    wall_foot: f64,
    /// The foot on the sphere: radius and height along the axis.
    ball_foot: [f64; 2],
    /// The sphere's centre's height along the axis.
    b: f64,
    /// The sphere's radius.
    big: f64,
    /// The unit normal of the walls' bisector plane towards this rim's side, and a point of
    /// the plane (a tip).
    keep: (Vec3, Point3),
    /// The body's zone.
    zone: f64,
}

impl Rim {
    /// The section's corners `(rho, h)`: the cone through both feet carried on `m` past each,
    /// the meeting of the sphere's tangents at the rim and at its foot carried out `m`, and
    /// the rim carried `m` out of the sphere and `m` along its tangent to the groove's side.
    /// Its two outer sides lie outside the sphere's tangents, so outside the sphere, and the
    /// side back to the cone lies below the wall, in the groove (module docs).
    fn section(&self, s: f64) -> [[f64; 2]; 4] {
        let m = MARGIN * s;
        let [fr, fh] = self.ball_foot;
        let (dr, dh) = (fr - self.wall_foot, fh);
        let len = fmath::hypot(dr, dh);
        let (ur, uh) = (dr / len, dh / len);
        let low = [self.wall_foot - ur * m, -uh * m];
        let past = [fr + ur * m, fh + uh * m];
        // the sphere's centre is at (0, b); the rim's radial (radius, -b) / big and the
        // foot's radial meet their tangents at their bisector, big / cos(half the arc) out
        let (rr, rh) = (self.radius / self.big, -self.b / self.big);
        let (gr, gh) = (fr / self.big, (fh - self.b) / self.big);
        let (br, bh) = (rr + gr, rh + gh);
        let bl = fmath::hypot(br, bh);
        let cos_half = bl / 2.0;
        let reach = self.big / cos_half + m;
        let corner = [br / bl * reach, self.b + bh / bl * reach];
        // out along the rim's radial, then down its tangent (towards -h)
        let (tr, th) = (-rh, rr);
        let (tr, th) = if th > 0.0 { (-tr, -th) } else { (tr, th) };
        let rim = [self.radius + rr * m + tr * m, rh * m + th * m];
        [low, past, corner, rim]
    }

    /// Where the rim's sphere rail (the circle of the sphere foot about the axis) comes
    /// nearest the walls' bisector, how far it stays on its own side there (signed: below 0
    /// it crosses), and the rounding of that figure (the copies' at the rail's size): the
    /// rail clearance `R sin((s - s*) / R)` of review 1221zzPP. `None` for a rim square to
    /// the bisector (its rail never comes nearer one side). Read by [`closings`].
    fn rail_clearance(&self) -> Option<(f64, f64, Point3)> {
        let (n, at) = self.keep;
        let [fr, fh] = self.ball_foot;
        let across = n - self.axis * n.dot(self.axis);
        let len = across.length();
        if len <= 0.0 {
            return None;
        }
        let middle = self.centre + self.axis * fh;
        let clear = (middle - at).dot(n) - fr * len;
        let size = (middle - Point3::ORIGIN).length() + fr + (at - Point3::ORIGIN).length();
        Some((
            clear,
            rounding_of_copies(size).mm(),
            middle - across * (fr / len),
        ))
    }

    /// Whether `surface` is this rim's cone: about its axis, through both feet.
    fn is_cone(&self, surface: &Surface) -> bool {
        let Surface::Cone(c) = surface else {
            return false;
        };
        let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
        if z.cross(self.axis).length() > SAME_AXIS
            || (o - self.centre).cross(self.axis).length() > self.zone
        {
            return false;
        }
        let up = z * c.sense().sign();
        let radius_at = |h: f64| {
            let p = self.centre + self.axis * h;
            (c.radius().mm() + c.slope() * (p - o).dot(up)).abs()
        };
        (radius_at(0.0) - self.wall_foot).abs() <= self.zone
            && (radius_at(self.ball_foot[1]) - self.ball_foot[0]).abs() <= self.zone
    }
}

/// The edges of face `f`'s loop that holds edge `e`.
fn loop_with(body: &Brep, f: FaceId, e: EdgeId) -> Option<Vec<EdgeId>> {
    body.face(f)?.loops().find_map(|lp| {
        let edges: Vec<EdgeId> = lp.uses().map(|u| u.edge().id()).collect();
        edges.contains(&e).then_some(edges)
    })
}

/// The closing groove the asked `edges` are both rims of (module docs), from the topology
/// alone; `None` where they are not.
fn groove(body: &Brep, edges: &[EdgeId]) -> Option<Groove> {
    let pairs: Vec<Vec<FaceId>> = edges.iter().map(|&e| faces_of(body, e)).collect();
    if pairs.iter().any(|p| p.len() != 2) {
        return None;
    }
    // the ball is one surface, in however many faces it is cut (row PF9081)
    let same = |f: FaceId, s: &Surface| body.face(f).is_some_and(|f| f.surface() == s);
    pairs.first()?.iter().find_map(|&ball| {
        let s = body.face(ball)?.surface();
        groove_on(body, edges, ball, &|f| same(f, s))
    })
}

/// [`groove`] whose ball is `ball` and the faces `on` tells of.
fn groove_on(
    body: &Brep,
    edges: &[EdgeId],
    ball: FaceId,
    on: &dyn Fn(FaceId) -> bool,
) -> Option<Groove> {
    let pairs: Vec<Vec<FaceId>> = edges.iter().map(|&e| faces_of(body, e)).collect();
    if !pairs
        .iter()
        .all(|p| p.len() == 2 && p.iter().any(|&f| on(f)))
    {
        return None;
    }
    let mut walls: Vec<(FaceId, Vec<EdgeId>)> = Vec::new();
    for (&e, p) in edges.iter().zip(&pairs) {
        let w = p.iter().copied().find(|&f| !on(f))?;
        match walls.iter_mut().find(|(f, _)| *f == w) {
            Some((_, rim)) => rim.push(e),
            None => walls.push((w, vec![e])),
        }
    }
    let [a, b]: [(FaceId, Vec<EdgeId>); 2] = walls.try_into().ok()?;
    // each wall's one loop: its rim, all asked, and the root it shares with the other wall
    let mut root = None;
    for (w, rim) in [&a, &b] {
        let face = body.face(*w)?;
        if face.loops().len() != 1 {
            return None;
        }
        let lp = loop_with(body, *w, *rim.first()?)?;
        let rest: Vec<EdgeId> = lp.iter().copied().filter(|e| !rim.contains(e)).collect();
        let &[r] = rest.as_slice() else {
            return None;
        };
        if lp.len() != rim.len() + 1 || edges.contains(&r) || root.is_some_and(|x| x != r) {
            return None;
        }
        let rf = faces_of(body, r);
        if !(rf.len() == 2 && rf.contains(&a.0) && rf.contains(&b.0)) {
            return None;
        }
        root = Some(r);
    }
    // the ball's loops through the rims hold the two rims and, besides them, only the ball's own
    // edges (its parameter seam, a pole, a cut between two faces of it), which the cut does not see
    let own = |e: &EdgeId| faces_of(body, *e).iter().all(|&f| on(f));
    for (&e, p) in edges.iter().zip(&pairs) {
        let lp = loop_with(body, p.iter().copied().find(|&f| on(f))?, e)?;
        if !lp.iter().all(|e| edges.contains(e) || own(e)) {
            return None;
        }
    }
    let root = body.edge(root?)?;
    let tips = [root.start().id(), root.end().id()];
    if tips[0] == tips[1] {
        return None;
    }
    Some(Groove {
        ball,
        walls: [a, b],
        tips,
    })
}

/// The middle point of edge `e`'s curve.
fn middle(body: &Brep, e: EdgeId) -> Option<Point3> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    Some(curve.point(interval.min() + 0.5 * interval.length()))
}

/// Face `f`'s surface where it is a plane or a sphere. A NURBS image is not read as either: it is
/// taken as the net it is ([`host::poled`]), so geometry promotion has no part in it.
fn analytic(body: &Brep, f: FaceId) -> Option<Surface> {
    let surface = body.face(f)?.surface();
    matches!(surface, Surface::Plane(_) | Surface::Sphere(_)).then(|| surface.clone())
}

/// The chamfer of distance `s` of the rim `rim` on wall `w`, its sphere `ball` (centre and
/// radius), the other wall's rim's middle `other`, and the tips; `None` where the wall is not
/// a plane, the root is not concave, or the numbers make no section.
#[allow(clippy::too_many_arguments)]
fn rim(
    body: &Brep,
    w: FaceId,
    plane: &Surface,
    edges: &[EdgeId],
    (c, big): (Point3, f64),
    other: Point3,
    other_normal: Vec3,
    tips: [Point3; 2],
    s: f64,
) -> Option<Rim> {
    let Surface::Plane(p) = plane else {
        return None;
    };
    let zone = body.resolution().zone().mm();
    let axis = -crate::chain::outward(body, w, Vec3::from(p.frame().z()))?;
    let o = p.frame().origin();
    // the other wall's rim lies on this wall's outer side: the root is concave
    if (other - o).dot(axis) >= -zone {
        return None;
    }
    let b = (c - o).dot(axis);
    let rho2 = big * big - b * b;
    if rho2 <= 0.0 || rho2.is_nan() {
        return None;
    }
    let radius = rho2.sqrt();
    if !(s > 0.0 && s < radius && s < big) {
        return None;
    }
    let centre = c - axis * b;
    let dirs = tips.map(|t| (t - centre).normalized().map(UnitVec3::as_vec));
    let [Some(d0), Some(d1)] = dirs else {
        return None;
    };
    let bis = (d0 + d1).normalized()?.as_vec();
    let cos_half = d0.dot(bis).clamp(-1.0, 1.0);
    let mid = middle(body, *edges.first()?)?;
    let m = (mid - centre).normalized()?.as_vec();
    // the rim is the arc through its edges: the short one about the tips' bisector, or the
    // long one about its opposite
    let radial = if m.dot(bis) >= cos_half { bis } else { -bis };
    let d = s / big;
    let (sin_d, cos_d) = fmath::sin_cos(d);
    let ball_foot = [
        radius * cos_d + b * sin_d,
        b * (1.0 - cos_d) + radius * sin_d,
    ];
    if !(ball_foot[1] > 0.0 && ball_foot[0] > 0.0) {
        return None;
    }
    let keep = ((axis - other_normal).normalized()?.as_vec(), tips[0]);
    Some(Rim {
        centre,
        axis,
        radial,
        radius,
        wall_foot: radius - s,
        ball_foot,
        b,
        big,
        keep,
        zone,
    })
}

/// The equal chamfer of `asks` on `body` as the cut of a closing groove's two rims (module
/// docs), where the geometry is that groove's; decided from the geometry before any build, so
/// it is no retry. `None`, nothing done, where it does not apply.
///
/// # Errors
///
/// Once the plan applies, [`InsertError::GrooveTip`] for the cut's causes
/// ([`GrooveTipError`]); a recognition's or the budget's causes, or a stop.
pub(crate) fn chamfer_closing_groove(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    // perf: topology only on any other chamfer; where an isolated mirror groove's topology
    // and analytic faces hold, two revolves, two blocks, four Booleans and the strip's
    // soundness ([`sound`], PF6219) on one allowance (PF6109)
    let Some(s) = crate::rim_cone::one_distance(asks, opts) else {
        return Ok(None);
    };
    let edges: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if edges
        .iter()
        .enumerate()
        .any(|(i, e)| edges.iter().take(i).any(|x| x == e))
    {
        return Ok(None);
    }
    // a ring in pieces of one net is chamfered on that net, and its faces put back on the pieces
    // (row PF9081, [`pieces`])
    if let Some(ring) = pieces::whole(body, &edges, cx)? {
        let made = on_one_surface(&ring.body, asks, &edges, s, opts, cx)?;
        return Ok(made.map(|made| ring.back(made, cx)));
    }
    // the blend carries a bevel on past its wall's own rim as it goes there, on no bound, where the
    // chamfer follows the wall's whole rim: 0.3 mm off it on a ring's far side
    if let Some(at) = pieces::parted(body, &edges, cx)? {
        return Err(refused(GrooveTipError::RingParted, at, cx));
    }
    on_one_surface(body, asks, &edges, s, opts, cx)
}

/// [`chamfer_closing_groove`] of `edges`, every one asked, at `s`, where the ball's faces are all
/// on one surface.
///
/// # Errors
///
/// [`chamfer_closing_groove`]'s.
fn on_one_surface(
    body: &Brep,
    asks: &[BlendAsk],
    edges: &[EdgeId],
    s: f64,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(g) = groove(body, edges) else {
        return Ok(None);
    };
    // a torus's or a rod's groove: the same law from the blend's own chamfers of each wall's whole
    // rim ([`host`], rows PF6268, PF6270, PF7999)
    // perf: PF6268, where it applies: two whole-rim chamfers, and eight Booleans on a slit that
    // mirrors the torus, five on a turned one; measured (release, build wall s, Sample / Prove, the
    // groove's own cut in it): untilted s 0.3 6.14 / 4.41 against the pin's 0.17 / 0.40, s 1.2
    // 1.49 / 2.28 against 1.01 / 1.79; turned 20 degrees, s 1.5, 1.52 / 2.19, which the pin refuses
    let zone = body.resolution().zone().mm();
    let host = body.face(g.ball).map(scx_brep::Face::surface);
    if let Some(ring) = host.filter(|s| host::rings(s)) {
        // a cut of the ring that runs into the groove is made again after the chamfer (row PF9081)
        let open = host_seam::uncrossed(body, ring, edges, cx);
        if let Some(open) = open.map_err(|e| refused(e, g.tips[0], cx))? {
            let Some(g) = groove(&open.body, edges) else {
                return Ok(None);
            };
            let Some(made) = host::option_f(&open.body, asks, &g, opts, cx)? else {
                return Ok(None);
            };
            let back = open.back(body, made, cx);
            return back.map(Some).map_err(|e| refused(e, g.tips[0], cx));
        }
    }
    // a rod is cut along its one face: with its rims on several, the cut is not made whole
    let one = |e: &EdgeId| faces_of(body, *e).contains(&g.ball);
    if host.is_some_and(|s| host::takes(s, zone))
        && (host.is_some_and(host::rings) || edges.iter().all(one))
    {
        return host::option_f(body, asks, &g, opts, cx);
    }
    // an isolated grooved ball: the ball and the two walls and no other face, so a bevel run
    // on round its circle meets nothing but them (no other cut or stock in its way)
    if body.faces().count() != 3 {
        return Ok(None);
    }
    // on nets the same law from the blend's own chamfers, where the bevels run round (issue 1087)
    if host.is_some_and(host::poled) {
        return host::option_f(body, asks, &g, opts, cx);
    }
    let Some(Surface::Sphere(sphere)) = analytic(body, g.ball) else {
        return Ok(None);
    };
    let (c, big) = (sphere.frame().origin(), sphere.radius().mm());
    let tips = [g.tips[0], g.tips[1]].map(|v| body.vertex(v).map(scx_brep::Vertex::point));
    let [Some(t0), Some(t1)] = tips else {
        return Ok(None);
    };
    // the part lies inside the sphere: the ball's outward normal at a rim's middle points away
    // from the centre
    let [(w0, rim0), (w1, rim1)] = &g.walls;
    let (Some(&e0), Some(&e1)) = (rim0.first(), rim1.first()) else {
        return Ok(None);
    };
    let Some(m0) = middle(body, e0) else {
        return Ok(None);
    };
    let Some(radial) = (m0 - c).normalized() else {
        return Ok(None);
    };
    let natural = radial.as_vec() * sphere.sense().sign();
    if crate::chain::outward(body, g.ball, natural)
        .is_none_or(|out| out.dot(radial.as_vec()) <= 0.0)
    {
        return Ok(None);
    }
    let mut planes = Vec::with_capacity(2);
    for (w, _) in &g.walls {
        match analytic(body, *w) {
            Some(p @ Surface::Plane(_)) => planes.push(p),
            _ => return Ok(None),
        }
    }
    let normals: Vec<Vec3> = g
        .walls
        .iter()
        .zip(&planes)
        .filter_map(|((w, _), p)| {
            let Surface::Plane(p) = p else { return None };
            crate::chain::outward(body, *w, Vec3::from(p.frame().z())).map(|n| -n)
        })
        .collect();
    let &[n0, n1] = normals.as_slice() else {
        return Ok(None);
    };
    let mids = [middle(body, e0), middle(body, e1)];
    let [Some(mid0), Some(mid1)] = mids else {
        return Ok(None);
    };
    let [plane0, plane1] = planes.as_slice() else {
        return Ok(None);
    };
    let laid = [
        rim(body, *w0, plane0, rim0, (c, big), mid1, n1, [t0, t1], s),
        rim(body, *w1, plane1, rim1, (c, big), mid0, n0, [t0, t1], s),
    ];
    let [Some(r0), Some(r1)] = laid else {
        return Ok(None);
    };
    // mirror geometry: the walls' bisector reflects one wall onto the other, and the cut is
    // trimmed on it. That is where the two bevels meet only where it also reflects the ball
    // onto itself (its centre on the plane); the sizes are equal (one distance asked). With
    // the centre off the plane the cones meet off it, and the route does not apply.
    let (n, at) = r0.keep;
    if (c - at).dot(n).abs() > r0.zone {
        return Ok(None);
    }
    // from here the plan applies: this is the groove's one construction, and where it does
    // not build that is the answer, refused with its own reason
    let tip = g.tips[0];
    // decided before the cut, from the rails alone: a bevel that runs on round its circle
    // is warned, never one whose meeting was not found
    let closings = closings([&r0, &r1]);
    let mark = cx.scratch.owed_mark();
    // one allowance for the whole construction: its two revolves, two blocks and four
    // Booleans each run on what the ones before left
    let mut budget = cx.budget();
    let done = cut(body, [&r0, &r1], s, &mut budget, cx).map_err(|e| refused(e, tip, cx))?;
    sound(&done.body, [&r0, &r1], &mut budget, cx).map_err(|e| refused(e, tip, cx))?;
    let mut made = Vec::new();
    for ((r, (w, rim_edges)), plane) in [&r0, &r1].into_iter().zip(&g.walls).zip(&planes) {
        let faces: Vec<FaceId> = done
            .body
            .faces()
            .filter(|f| r.is_cone(f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        if faces.is_empty() {
            return Err(refused(GrooveTipError::NoConeFace, tip, cx));
        }
        // the rim's edge at its middle names its faces
        let edge = rim_edges
            .iter()
            .copied()
            .max_by(|&a, &b| {
                let at = |e: EdgeId| {
                    middle(body, e).map_or(f64::NEG_INFINITY, |p| (p - r.centre).dot(r.radial))
                };
                at(a).total_cmp(&at(b))
            })
            .or_else(|| rim_edges.first().copied())
            .ok_or_else(|| refused(GrooveTipError::NoConeFace, tip, cx))?;
        let ask = asks
            .iter()
            .position(|a| a.edges.contains(&edge))
            .unwrap_or(0);
        let blend = definition(body, r, (*w, plane), g.ball, &sphere, cx)
            .ok_or_else(|| refused(GrooveTipError::Definition, tip, cx))?;
        made.extend(faces.into_iter().map(|face| MadeFace {
            wedge: None,
            face,
            edge,
            chain: 0,
            ask,
            blend: crate::MadeBlend::Rolled(blend.clone()),
        }));
    }
    let changes = own(done.changes, &made);
    let mut out = done.body;
    let mut warnings = settle(&mut out, cx.scratch, mark);
    warnings.extend(
        closings
            .into_iter()
            .filter_map(|(r, at)| ran_round(&out, r, at)),
    );
    let report = Report::new(warnings, Vec::new(), Vec::new(), budget.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// The rims whose bevels run on round and close on themselves, each with the point its rail
/// closes at (ruling D95, Brett's zzME addendum, review 1221zzPP): both or neither, the rims
/// being mirror images, decided once from their one symmetric clearance, the mean of the two
/// rails' signed clearances of the bisector ([`Rim::rail_clearance`]) enclosed by its
/// rounding and their difference (rounding too, in mirror geometry). A clearance resolved
/// above 0, however small, is two rails standing apart each on its own side, the strip of
/// the cones between them: two closures. One within its enclosure is the rails meeting the
/// bisector to the rounding of their coordinates, the tangency at `s*` (zzME: no warning
/// there); one below it, the rails crossing it and the bevels meeting in their mitre: none.
fn closings(rims: [&Rim; 2]) -> Vec<(&Rim, Point3)> {
    let [Some((c0, e0, a0)), Some((c1, e1, a1))] = rims.map(Rim::rail_clearance) else {
        return Vec::new();
    };
    let clear = 0.5 * (c0 + c1);
    let enclosure = e0.max(e1) + 0.5 * (c0 - c1).abs();
    if clear > enclosure {
        vec![(rims[0], a0), (rims[1], a1)]
    } else {
        Vec::new()
    }
}

/// The warning that rim `r`'s bevel ran on round and closed on itself at `at`: on the
/// result's edge between the rim's cone and another face that passes nearest `at` (the
/// closing rail), else on the cone's face nearest it.
fn ran_round(body: &Brep, r: &Rim, at: Point3) -> Option<Warning> {
    let near = |e: EdgeId| least(body, e, |p| (p - at).length()).map(|(d, _)| d);
    let cones: Vec<FaceId> = body
        .faces()
        .filter(|f| r.is_cone(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    let rail = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| {
            let faces = faces_of(body, e);
            faces.iter().any(|f| cones.contains(f)) && faces.iter().any(|f| !cones.contains(f))
        })
        .filter_map(|e| near(e).map(|d| (e, d)))
        .min_by(|a, b| a.1.total_cmp(&b.1));
    let entity = match rail {
        Some((e, d)) if d <= 1e3 * r.zone => Entity::Edge(e),
        _ => Entity::Face(*cones.first()?),
    };
    Some(closes_at(entity, at))
}

/// The warning that a bevel ran on round and closed on itself at `at`, on `entity`.
const fn closes_at(entity: Entity, at: Point3) -> Warning {
    Warning {
        entity,
        kind: WarningKind::ChamferRanRound {
            at: [Mm::new(at.x), Mm::new(at.y), Mm::new(at.z)],
        },
    }
}

/// The least of `f` over edge `e`'s curve and the point it is at: the least of 257 samples,
/// refined within a step either side by golden section. `None` for a collapsed edge.
fn least(body: &Brep, e: EdgeId, f: impl Fn(Point3) -> f64) -> Option<(f64, Point3)> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    let of = |t: f64| f(curve.point(t));
    let step = interval.length() / 256.0;
    let (lo, hi) = (interval.min(), interval.max());
    let best = (0..=256)
        .map(|i| lo + step * f64::from(i))
        .min_by(|&a, &b| of(a).total_cmp(&of(b)))?;
    let (mut a, mut b) = ((best - step).max(lo), (best + step).min(hi));
    let g = 0.618_033_988_749_895;
    for _ in 0..60 {
        let (c, d) = (b - g * (b - a), a + g * (b - a));
        if of(c) <= of(d) {
            b = d;
        } else {
            a = c;
        }
    }
    let refined = 0.5 * (a + b);
    let t = if of(refined) < of(best) {
        refined
    } else {
        best
    };
    Some((of(t), curve.point(t)))
}

/// A step's cause as the route's: a stop or a spent budget is the blend's, any other the
/// groove's chamfer refused with it.
fn refused(cause: GrooveTipError, vertex: VertexId, cx: &Cx<'_>) -> InsertError {
    let kind = match &cause {
        GrooveTipError::Tool(e) => Some(e.kind()),
        GrooveTipError::Boolean(e) => Some(e.kind()),
        GrooveTipError::Check(e) => Some(e.kind()),
        GrooveTipError::RimLoop(Some(e)) => Some(e.kind()),
        GrooveTipError::HostFoot(e) => Some(e.kind()),
        _ => None,
    };
    if let Some(k) = kind
        && stops(k)
    {
        return stopped(k, cx);
    }
    InsertError::GrooveTip { vertex, cause }
}

/// `body` less the union of the two rims' removals, each kept on its own side of the walls'
/// bisector (module docs).
fn cut(
    body: &Brep,
    rims: [&Rim; 2],
    s: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, GrooveTipError> {
    let [a, b] = rims;
    let ra = kept(a, s, budget, cx)?;
    let rb = kept(b, s, budget, cx)?;
    let both = booled(&ra, &rb, BooleanOp::Union, budget, cx)?.body;
    let done = booled(body, &both, BooleanOp::Subtract, budget, cx)?;
    if done.body.faces().len() == 0 {
        return Err(GrooveTipError::LeavesNone);
    }
    Ok(done)
}

/// Whether the cut `body` is sound where its strip is (module docs, row `PF6219`): every
/// vertex's faces in one piece, and no two of the strip's faces (the ball's pieces and the
/// two rims' cones) crossing or undecided. The pairs' work is charged to `budget` and noted
/// in the scratch, as [`booled`] charges a Boolean's.
///
/// # Errors
///
/// [`GrooveTipError::Broken`] at the first pinched vertex or crossing,
/// [`GrooveTipError::Unresolved`] at the first undecided pair, [`GrooveTipError::Check`] for a
/// spent allowance or a stop.
// perf: a walk over the records, and the strip's faces paired (the ball's pieces and the two
// cones: six pairs on the report's groove), once per closing-groove cut
fn sound(
    body: &Brep,
    rims: [&Rim; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), GrooveTipError> {
    if let Some(p) = scx_check::pinched(body).first() {
        let at = body.vertex(p.vertex).map(scx_brep::Vertex::point);
        return Err(GrooveTipError::Broken {
            at: at.unwrap_or(Point3::ORIGIN),
        });
    }
    let strip: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Sphere(_)) || rims.iter().any(|r| r.is_cone(f.surface()))
        })
        .map(scx_brep::Face::id)
        .collect();
    let pairs: Vec<(FaceId, FaceId)> = strip
        .iter()
        .enumerate()
        .flat_map(|(i, &a)| strip.iter().skip(i + 1).map(move |&b| (a.min(b), a.max(b))))
        .collect();
    let mut share = Budget::new(budget.remaining());
    let asked = scx_check::faces_cross_pairs(body, &pairs, &mut share, cx.stop);
    cx.scratch.note_charged(share.used());
    budget.record(share.used());
    let (found, undecided) = asked.map_err(GrooveTipError::Check)?;
    // a pair the share ran out on is undecided for the allowance, not for the geometry
    if !undecided.is_empty() && share.remaining() == 0 {
        return Err(GrooveTipError::Check(CheckError::Exhausted {
            limit: budget.limit(),
        }));
    }
    if let Some(at) = found.iter().find_map(|f| match f {
        Finding::FacesCross { witness, .. } => Some(*witness),
        _ => None,
    }) {
        return Err(GrooveTipError::Broken { at });
    }
    if let Some(u) = undecided.first() {
        let at = match u {
            Undecided::SsiRefused {
                cause: SsiError::Unresolved { at, .. },
                ..
            } => Some(*at),
            _ => None,
        };
        return Err(GrooveTipError::Unresolved { at });
    }
    Ok(())
}

/// Rim `r`'s removal kept on its side of the walls' bisector: its section turned the
/// whole way, within the half-space (a block reaching past the sphere).
fn kept(r: &Rim, s: f64, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<Brep, GrooveTipError> {
    let tool = cx
        .metered(budget, |cx| removal(r, s, cx))
        .map_err(GrooveTipError::Tool)?;
    let (n, at) = r.keep;
    // a cube on the plane, its side twice the sphere's diameter and the distance to the
    // centre over, centred on the foot of the sphere's centre on the plane
    let foot = r.centre + r.axis * r.b;
    let foot = foot - n * (foot - at).dot(n);
    let side = 2.0 * (2.0 * r.big + (foot - r.centre).length() + r.big);
    let frame = Frame::new(foot, n, r.radial).ok_or(GrooveTipError::Tool(MakeError::Defect(
        scx_make::Defect::PlaneFrame,
    )))?;
    let x = Vec3::from(frame.x());
    let y = Vec3::from(frame.y());
    let corner = foot - x * (side / 2.0) - y * (side / 2.0);
    let frame = Frame::new(corner, n, x).ok_or(GrooveTipError::Tool(MakeError::Defect(
        scx_make::Defect::PlaneFrame,
    )))?;
    let size = Length::from_mm(side);
    let half = cx
        .metered(budget, |cx| block(&frame, [size; 3], cx))
        .map_err(GrooveTipError::Tool)?
        .body;
    Ok(booled(&tool, &half, BooleanOp::Intersect, budget, cx)?.body)
}

/// The Boolean `op` of `a` and `b` on what `budget` has left, charging it the work the
/// Boolean reports (it meters its own budget, so the scratch does not carry that work) and
/// noting that work in the scratch.
///
/// # Errors
///
/// The Boolean's, and [`BooleanError::Exhausted`] once the work passes the limit.
fn booled(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, GrooveTipError> {
    let before = budget.used();
    let done = cx
        .metered(budget, |cx| boolean(a, b, op, cx))
        .map_err(GrooveTipError::Boolean)?;
    // the work the Boolean reports and its scratch did not carry: charged here and noted in
    // the scratch too, so a caller metering this route sees it once (as `scx_offset`'s stages)
    let noted = budget.used().saturating_sub(before);
    let extra = done.report.work.saturating_sub(noted);
    cx.scratch.note_charged(extra);
    budget.record(extra);
    if budget.used() > budget.limit() {
        return Err(GrooveTipError::Boolean(BooleanError::Exhausted {
            limit: budget.limit(),
        }));
    }
    Ok(done)
}

/// Rim `r`'s section ([`Rim::section`]) turned the whole way about its axis: the bevel run on
/// round the rim's circle both ways, kept by [`kept`] where it is exposed.
///
/// # Errors
///
/// The revolve's.
fn removal(r: &Rim, s: f64, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
    // the frame's x is the radial direction and its y the axis: the section's (rho, h)
    let frame = Frame::new(r.centre, r.radial.cross(r.axis), r.radial)
        .ok_or(MakeError::Defect(scx_make::Defect::PlaneFrame))?;
    let [a, b, c, d] = r.section(s).map(|[rho, h]| Point2::new(rho, h));
    let segs = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ];
    let region = Region::new(segs, Vec::new(), cx.doc.resolution())?;
    Ok(revolve(&region, &frame, Turn::Full, cx)?.body)
}

/// Rim `r`'s cone faces' definition: the chord between wall `w` (on `plane`) and the ball, whose rails
/// are the feet (the circle `s` in on the wall, the circle `s` along the sphere), along the
/// rim's circle. The point whose feet those are lies on the wall foot's normal and on the
/// sphere foot's radius. `None` where a rail's pcurve or the definition is not made.
fn definition(
    body: &Brep,
    r: &Rim,
    (w, plane): (FaceId, &Surface),
    ball: FaceId,
    sphere: &scx_surface::Sphere,
    cx: &Cx<'_>,
) -> Option<Blend> {
    let res = cx.doc.resolution();
    let circle = |centre: Point3, radius: f64| -> Option<Curve> {
        let frame = Frame::new(centre, r.axis, r.radial)?;
        Some(Curve::Circle(
            Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?,
        ))
    };
    let [fr, fh] = r.ball_foot;
    // the point (wall_foot, o_w) on the line from the centre (0, b) to the foot (fr, fh)
    let t = r.wall_foot / fr;
    let (o_w, o_s) = (r.b + t * (fh - r.b), r.big * (1.0 - t));
    if !(o_w > 0.0 && o_s > 0.0) {
        return None;
    }
    let over = Extent1d::new(0.0, core::f64::consts::TAU)?;
    // the ball framed on the rim's axis: its rail is then a parallel, clear of the poles,
    // where on the part's own frame it may run through one (at `s*` the report's groove's
    // rail passes the part's pole)
    let ball_on_axis = scx_surface::Sphere::new(
        Frame::new(sphere.frame().origin(), r.axis, r.radial)?,
        sphere.radius(),
        sphere.sense(),
    )
    .ok()?;
    let mut supports = Vec::with_capacity(2);
    for (f, surface, rail) in [
        (w, plane.clone(), circle(r.centre, r.wall_foot)?),
        (
            ball,
            Surface::Sphere(ball_on_axis),
            circle(r.centre + r.axis * fh, fr)?,
        ),
    ] {
        let face = body.face(f)?;
        let side = if face.shell(FaceSide::Front).region().is_solid() {
            Side::Front
        } else {
            Side::Back
        };
        let pc = pcurve_of(&rail, &surface, over, res).ok()?;
        supports.push(Support::new(Arc::new(surface), side, pc));
    }
    let supports: [Support; 2] = supports.try_into().ok()?;
    let spine = circle(r.centre, r.radius)?;
    Blend::new(
        supports,
        spine,
        scx_surface::blend::Size::Offsets([Length::from_mm(o_w), Length::from_mm(o_s)]),
        Section::Chord,
    )
    .ok()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_testkit::bodies::made;

    use super::*;
    use crate::{Chamfer, Size};

    /// The ball of radius 10 about the origin less a groove of walls leaning `half` degrees
    /// either side of `x = root[0]`, its root along `y` at `z = root[1]` (the tests'
    /// `grooved_at`), and the rims: its edges between the ball and a wall.
    fn grooved_at(half: f64, root: [f64; 2]) -> (Brep, Vec<EdgeId>) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let block = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
            let f = Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap();
            made::block(&f, [mm(40.0), mm(30.0), mm(40.0)], &doc)
                .unwrap()
                .body
        };
        let op =
            |a: &Brep, b: &Brep, o| boolean(a, b, o, &mut PlainCx::new().cx(&doc)).unwrap().body;
        let ball = made::sphere(
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            mm(10.0),
            &doc,
        )
        .unwrap()
        .body;
        let [rx, za] = root;
        let (s, c) = fmath::sin_cos(half.to_radians());
        let wa = block(
            [rx - 40.0 * c, -15.0, za + 40.0 * s],
            [s, 0.0, c],
            [c, 0.0, -s],
        );
        let wb = block([rx, -15.0, za], [-s, 0.0, c], [c, 0.0, s]);
        let body = op(
            &ball,
            &op(&wa, &wb, BooleanOp::Intersect),
            BooleanOp::Subtract,
        );
        let rims = body
            .edges()
            .filter(|e| {
                let on: Vec<bool> = e
                    .fins()
                    .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)))
                    .collect();
                on.len() == 2 && on.iter().filter(|&&k| k).count() == 1
            })
            .map(scx_brep::Edge::id)
            .collect();
        (body, rims)
    }

    /// The route's own answer for both rims of the groove chamfered `s`.
    fn planned(half: f64, root: [f64; 2], s: f64) -> Option<Blended> {
        let (body, edges) = grooved_at(half, root);
        let asks = [BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(s))),
            section: Section::Chord,
        }];
        let doc = Document::default();
        chamfer_closing_groove(
            &body,
            &asks,
            &BlendOptions::default(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
    }

    /// zzNS, zzOF: with the root moved off the ball's centre (to `x = 1`, `z = 7`, half 20,
    /// s 1) the walls' bisector no longer holds the centre and the route does not apply:
    /// `Ok(None)` from the route itself, not only no run round warned through the blend
    /// (a wrongly taken long mitre at s 1 would build with no warning). The same groove with
    /// its root over the centre is the route's.
    #[test]
    fn a_groove_off_the_centre_is_not_the_routes() {
        assert!(planned(20.0, [1.0, 7.0], 1.0).is_none());
        assert!(planned(20.0, [0.0, 7.0], 1.0).is_some());
    }
}
