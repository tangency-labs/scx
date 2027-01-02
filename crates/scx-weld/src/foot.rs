// Written for solidcorex. Apache-2.0.
//! The bead along a curved joint, or a straight one beside a curved face (row `LP1a`, the
//! pin's foot blend #15129, `blend::foot_blend`).
//!
//! At each station `t` of the joint (its point `R`, unit tangent `e`) each toe is the point
//! of its face's surface in the plane through `R` square to `e`, at the leg `z` from `R`, on
//! the face's side: Newton on `F1 = (P - R) · e`, `F2 = |P - R|² - z²` in the surface's
//! parameters ([`newton`]), from the point `R + b z` dropped on the surface (`b` the
//! direction into the face there) and then from the previous station's toe. The section at
//! a station is the chord between the toes, or the circular arc of the asked sagitta over
//! it ([`BeadArc`]), as rational rows across.
//!
//! The crown is one net through the stations' rows: each column's homogeneous points
//! interpolated cubic along the joint at the stations ([`net_through_rows`]), checked at
//! the midpoints between the stations against a station solved there (both toes and the
//! section's middle), the stations doubled until it holds to 0.01 mm. Its two sides are the
//! toes' curves. Each side face lies on its face's own surface between the joint, the toe's
//! curve and the rungs at the segment's ends (the surface's section in the station plane, a
//! line on a plane, else a cubic through toes at shares of the leg, checked against the
//! surface). An open joint is capped by plane ends; a closed one is built in four
//! segments, a ring. The body is laid out by [`scx_make::spline_body`] (the pin's one-face
//! construction of a strip, PF110 #25235, is its fitted loops). Where the segment
//! has no shaped end and its feet's series are enclosed (the [`net`] module, the pin's
//! `feet_series`), the net and the toes' curves are the pin's certified Hermite net
//! through the stations ([`Joint::chord_net`], [`Joint::arc_net`]), recorded certified to
//! its proved bound. Elsewhere, and for the rungs off a plane, they lie off their faces
//! between the stations: recorded sampled to the fit, owed [`Owed::FootNet`]. The toes are
//! proved over each segment before its stations are solved
//! (row `FB-b`, the [`proof`] module), and every station of the segment solves its feet from
//! the proved pieces ([`Joint::piece_foot`]); a shaped end's zone is proved under its leg law
//! to a quarter of the legs (PF591), its stations nearer the tip searched.
//!
//! The sagitta is read at 32 check stations ([`Joint::check_stations`]): each station's
//! bound, the least of them, as the pin's `sagitta_fit` reads it. Off a straight joint
//! between planes the sagitta is held to the bound's lower end enclosed over each span (the
//! [`bound`] module, the pin's `bound_over`), the stations' least the end it closes on. An arc is made only on
//! supports where that bound keeps it off the surface ([`Joint::arc_unproved`]): a plane the
//! other toe rises off, or the outside of a cylinder, a cone or a sphere.

use std::sync::{Arc, OnceLock};

use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, Entity, EntityKind, FaceId, FaceSide, UvSide};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve, spline_body};
use scx_num::budget::{Budget, Exhausted};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Plane, Surface};

use crate::bead::{Bead, BeadFaces, Joint as Asked, Material};
use crate::corner::{Rod, WallCut};
use crate::error::{BeadDefect, BeadError, BeadRefusal, BeadUnsupported};
use crate::onward::FacesWithHoles;
use crate::run::{self, BeadEnd, BeadRun, BeadSpan, Ramp};
use crate::section::{Crown, Legs};
use crate::stretch::{Cuts, cuts_on};

mod bound;
mod clear;
mod fold;
mod net;
mod proof;
mod size;

use net::Chord;
use proof::{LegLaw, Rims, SegmentProof, Strip};

/// Newton's steps per toe before it is given up (the pin's `NEWTON_STEPS`).
const NEWTON_STEPS: usize = 40;
/// The fit the crown net and the rungs are built to, mm (the pin's `WELD_FIT_TOLERANCE`):
/// checked at samples, not proved.
pub(crate) const FIT: f64 = 0.01;
/// Doublings of the net's stations before it is given up (the pin's `REFINEMENTS`).
const REFINEMENTS: usize = 9;
/// The segments a closed joint's ring is built in, each face under a turn.
const CLOSED_SEGMENTS: usize = 4;
/// A rung's first toes, doubled up to [`RUNG_POINTS_CAP`].
const RUNG_POINTS: usize = 4;
/// A rung's most toes.
const RUNG_POINTS_CAP: usize = 64;
/// The check stations the sagitta and the toes are read at, at least.
const CHECK_STATIONS: usize = 32;
/// The stations the inside corner is read at: `i / 10` of the joint, `i` 1 to 9.
const CORNER_STATIONS: usize = 10;

/// One of the joint's faces as the toes read it.
#[derive(Clone)]
struct Support<'a> {
    /// The part the face is of.
    body: &'a Brep,
    face: FaceId,
    surface: &'a Surface,
    domain: UvDomain,
    /// `+1` where the face lies on the left of the joint's direction about the surface's
    /// natural normal (`n × e` points into it), else `-1`.
    side: f64,
    /// The face's material is on its surface's front (the natural normal's) side.
    solid_front: bool,
    /// The leg on it, mm.
    leg: f64,
    /// The exact NURBS form the feet's proof encloses it through, where it has one there
    /// ([`proof::nurbs_form`]: a sphere or a torus).
    form: Option<Arc<NurbsSurface<3>>>,
    /// The faces a toe on `face` runs on onto past a split of it ([`crate::onward`]), each
    /// with its holes ([`crate::onward::hole_loops`], #29090), read the first time a toe is
    /// off `face` or its strip is proved, and shared by the joint's copies at other legs.
    onward: Arc<OnceLock<FacesWithHoles>>,
    /// The holes of `face` ([`crate::onward::hole_loops`], #29090): a toe over one is on the
    /// face. Read the first time a toe is off `face` or its strip is proved, and shared as
    /// `onward`.
    holes: Arc<OnceLock<Vec<usize>>>,
}

/// The joint read from the edge.
#[derive(Clone)]
struct Joint<'a> {
    /// The joint's edge; `None` for a joint between two faces ([`bead_between`]).
    edge: Option<EdgeId>,
    curve: &'a Curve,
    lo: f64,
    hi: f64,
    /// The edge starts and ends at one vertex over its whole curve: a ring.
    closed: bool,
    supports: [Support<'a>; 2],
    /// The interval's ends and the curve's knots between them.
    breaks: Vec<f64>,
    /// The spans the bead runs over, as the joint's parameters ([`Plan::within`]): a
    /// refusal's size is searched over them ([`Joint::segments`]).
    within: Vec<[f64; 2]>,
    /// The blocks a neighbour's wall cuts from the bead afterwards at an inside corner: a
    /// toe inside one counts as on its face ([`Joint::excused`]).
    cuts: Vec<WallCut>,
    /// The proof the fitted edges owe.
    owed: Owed,
}

/// How a straight joint between two planes came to the toes ([`crate::bead`]: the planar
/// section is read first, and a bead with spans or shaped ends is built here).
pub(crate) enum Planar {
    /// Any other joint, or legs leaving the planar section's toe obtuse: the sagitta is read
    /// at the check stations.
    No,
    /// The planar section's sagitta is below its closed-form bound: it is not read again.
    Fits,
    /// The planar section's sagitta is past its bound: this refusal, unless at its fit a span
    /// is too short for its shaped ends ([`Joint::ends_at_fit`]).
    Refused(BeadError),
}

/// Where the bead runs along the joint and how each span ends.
struct Plan {
    /// The spans as the joint's parameters, in order.
    within: Vec<[f64; 2]>,
    /// The shapes at each span's start and end.
    ends: [BeadEnd; 2],
    /// Whether the joint's start, its end, is joined at a corner: a span reaching it ends
    /// square there ([`BeadRun::squared_at`]).
    square: [bool; 2],
}

/// A piece of a span the bead is built in, over `[a, b]` of the joint: a shaped end's zone
/// with its leg law, or a piece at the whole legs.
#[derive(Debug, Clone, Copy)]
struct Piece {
    a: f64,
    b: f64,
    ramp: Option<Ramp>,
}

impl Piece {
    /// Whether the bead ends at its start (`at_end` false) or its end in a tip.
    fn tip(&self, at_end: bool) -> bool {
        self.ramp.is_some_and(|r| {
            if at_end {
                r.tip > r.full
            } else {
                r.tip < r.full
            }
        })
    }
}

/// A piece as built: the cuts at its start and end (indices into the build's cuts) and its
/// proof, a piece at the whole legs' (index into the build's proofs).
struct Seg {
    piece: Piece,
    near: usize,
    far: usize,
    proof: Option<usize>,
}

/// A station: the joint's point and unit tangent at `t`, each toe and its surface
/// parameters, and the joint's point's parameters on each surface.
#[derive(Debug, Clone, Copy)]
struct Station {
    root: Point3,
    tangent: Vec3,
    feet: [Point3; 2],
    uv: [Point2; 2],
    root_uv: [Point2; 2],
}

/// Why a toe was not found.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Miss {
    /// The surface has no toe there: Newton reached the other branch, a singular point, or
    /// the surface's rim.
    NoToe,
    /// Newton did not settle.
    NotConverged {
        residual: f64,
        step: f64,
        tolerance: f64,
    },
    /// The joint's point did not place on the surface, or its normal is not defined there.
    Stage,
    /// Solved from a proved piece ([`Joint::piece_foot`]): no piece covers the station, or
    /// the foot found is not the one the proof holds.
    NotProved,
}

/// Newton's end.
enum Newton {
    Found(Point3, Point2),
    WrongSide,
    Singular,
    NotConverged {
        residual: f64,
        step: f64,
        uv: Point2,
    },
}

/// A station's section as homogeneous rows across: the chord's two toes, or the arc's five
/// rows, `[x w, y w, z w, w]`.
type Row = Vec<[f64; 4]>;

/// The circular arc over a station's chord ([`foot`](self) module), in the station's plane.
struct BeadArc {
    centre: Point3,
    radius: f64,
    x: Vec3,
    y: Vec3,
    turn: f64,
}

impl BeadArc {
    /// The arc from `f1` to `f2` at `sagitta` (signed, positive convex), bulging along
    /// `convex` for a positive one, in the plane square to `along`; `None` for toes that
    /// meet or a `convex` along the chord or the edge.
    fn new(f1: Point3, f2: Point3, along: Vec3, convex: Vec3, sagitta: f64) -> Option<Self> {
        let chord = f2 - f1;
        let c_len = chord.length();
        let h = sagitta.abs();
        if !(c_len > 0.0 && h > 0.0) {
            return None;
        }
        let radius = (0.25 * c_len * c_len + h * h) / (2.0 * h);
        let turn = 4.0 * fmath::atan(2.0 * h / c_len);
        let c = chord.normalized()?.as_vec();
        let n = along.normalized()?.as_vec();
        let side = convex - c * convex.dot(c) - n * convex.dot(n);
        let toward = side.normalized()?.as_vec();
        let apex = f1 + chord * 0.5 + toward * sagitta;
        let centre = apex - toward * (sagitta.signum() * radius);
        let x = (f1 - centre).normalized()?.as_vec();
        let to_apex = apex - centre;
        let y = (to_apex - x * to_apex.dot(x)).normalized()?.as_vec();
        (radius.is_finite() && turn.is_finite()).then_some(Self {
            centre,
            radius,
            x,
            y,
            turn,
        })
    }

    fn point(&self, t: f64) -> Point3 {
        let (s, c) = fmath::sin_cos(t);
        self.centre + self.x * (self.radius * c) + self.y * (self.radius * s)
    }

    /// Two rational quadratic pieces, toe to apex to toe: `[toe, corner, apex, corner, toe]`
    /// with weights `[1, w, 1, w, 1]`, `w = cos(turn / 4)`.
    fn rows(&self) -> Row {
        let half = 0.5 * self.turn;
        let w = fmath::cos(0.5 * half);
        let corner = |t: f64| {
            let (s, c) = fmath::sin_cos(t);
            self.centre + (self.x * c + self.y * s) * (self.radius / w)
        };
        let h = |p: Point3, w: f64| [p.x * w, p.y * w, p.z * w, w];
        vec![
            h(self.point(0.0), 1.0),
            h(corner(0.5 * half), w),
            h(self.point(half), 1.0),
            h(corner(1.5 * half), w),
            h(self.point(self.turn), 1.0),
        ]
    }

    /// The arc as an exact circle from the first toe, over `[0, turn]`.
    fn curve(&self) -> Option<Curve> {
        let frame = Frame::new(self.centre, self.x.cross(self.y), self.x)?;
        Circle::new(frame, Length::from_mm(self.radius), Sense::Forward)
            .ok()
            .map(Curve::Circle)
    }
}

/// A bead's end where it meets others at a corner ([`crate::corner`]): the joint's point
/// there and its unit direction away from it, the toes, each support's unit natural normal
/// at the point, the faces, which supports are planes, which are flat within [`FIT`] (a
/// plane, or a NURBS surface proved within it of one: the pin's `CornerEnd::flat`), the
/// joint's length and the end's section rows (homogeneous, from the first support's toe to
/// the second's).
pub(crate) struct EndReading {
    pub root: Point3,
    pub away: Vec3,
    pub feet: [Point3; 2],
    pub root_normals: [Vec3; 2],
    pub faces: [FaceId; 2],
    pub planar: [bool; 2],
    pub flat: [bool; 2],
    pub rods: [Option<Rod>; 2],
    pub length: f64,
    pub rows: Vec<[f64; 4]>,
}

/// Whether `sup`'s face is flat within [`FIT`] (the pin's `CornerEnd::flat`, its surface's
/// `is_planar` within the weld's tolerance): a plane is; a NURBS surface is where
/// [`scx_surface::recognize`]'s certificate proves it within the fit of a plane over the
/// face's uv box (clipped to the surface's domain); any other surface is not. The pin
/// reads the B-spline's whole net's box; the face alone is what the corner's cut stands on.
///
/// # Errors
///
/// [`BeadError::Exhausted`] and [`BeadError::Stopped`] from the certificate.
fn flat_within_fit(sup: &Support<'_>, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, BeadError> {
    match sup.surface {
        Surface::Plane(_) => return Ok(true),
        Surface::Nurbs(_) => {}
        _ => return Ok(false),
    }
    let Some(face) = sup.body.face(sup.face) else {
        return Ok(false);
    };
    let dom = sup.surface.domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => (lo, hi),
    };
    let over = face.uv_box().and_then(|b| {
        let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
        let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
        Extent2d::from_bounds(u0, v0, u1, v1)
    });
    let (Some(over), Some(acc)) = (over, Accuracy::new(Length::from_mm(FIT))) else {
        return Ok(false);
    };
    match scx_surface::recognize(sup.surface, &over, acc, budget, cx.stop) {
        Ok(Some(scx_surface::Recognized {
            surface: Surface::Plane(_),
            deviation,
            ..
        })) => Ok(deviation <= acc.length()),
        Err(scx_surface::SurfaceError::Exhausted(e)) => Err(BeadError::Exhausted(e)),
        Err(scx_surface::SurfaceError::Stopped) => Err(BeadError::Stopped),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// The end of the bead along `asked.edge` of `body` at its start or end, at `crown`
/// ([`Joint::end_reading`]); legs not two distances are [`BeadUnsupported::CurvedJoint`].
pub(crate) fn end_of_edge(
    body: &Brep,
    asked: Asked,
    chain: &[EdgeId],
    crown: Crown,
    at_start: bool,
    cx: &Cx<'_>,
) -> Result<EndReading, BeadError> {
    let mut budget = cx.budget();
    let Legs::Distances(legs) = asked.legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint {
            edge: asked.edge,
        }));
    };
    let sagitta = legs_and_sagitta(legs, crown, cx.doc.resolution().zone())?;
    Joint::of_edge(body, asked, chain, &mut budget, cx)?.end_reading(
        at_start,
        sagitta,
        &mut budget,
        cx,
    )
}

/// The end of the bead between two faces ([`bead_between`]) at its start or end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn end_of_faces(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    legs: Legs,
    curve: &Curve,
    interval: Extent1d,
    crown: Crown,
    at_start: bool,
    cx: &Cx<'_>,
) -> Result<EndReading, BeadError> {
    let mut budget = cx.budget();
    let Legs::Distances(l) = legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::FacesLegs));
    };
    let sagitta = legs_and_sagitta(l, crown, cx.doc.resolution().zone())?;
    let (joint, _) = Joint::of_faces(parts, faces, legs, curve, interval, &mut budget, cx)?;
    joint.end_reading(at_start, sagitta, &mut budget, cx)
}

/// Which toes of the bead along `asked.edge` of `body` (its legs, two distances) lie over a
/// hole of their face over `run` (the pin's `FootBlend::strips_over_holes_on`, #29090):
/// [`Joint::strips_over_holes`]. `body` is only read.
///
/// # Errors
///
/// Those of the joint's reading; legs not two distances are
/// [`BeadUnsupported::CurvedJoint`].
pub(crate) fn holes_under_edge(
    body: &Brep,
    asked: Asked,
    run: &BeadRun,
    cx: &Cx<'_>,
) -> Result<[bool; 2], BeadError> {
    let mut budget = cx.budget();
    let joint = Joint::of_edge(body, asked, &[asked.edge], &mut budget, cx)?;
    let plan = joint.plan(run);
    joint.strips_over_holes(&plan.within, &mut budget, cx)
}

/// [`holes_under_edge`] for the bead between two faces ([`bead_between`]'s joint; the pin's
/// `FootBlend::strips_over_holes`). Both parts are only read.
///
/// # Errors
///
/// Those of the joint's reading ([`bead_between`]'s before the toes).
pub(crate) fn holes_under_faces(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    legs: Legs,
    (curve, interval): (&Curve, Extent1d),
    run: &BeadRun,
    cx: &Cx<'_>,
) -> Result<[bool; 2], BeadError> {
    let mut budget = cx.budget();
    let (joint, _) = Joint::of_faces(parts, faces, legs, curve, interval, &mut budget, cx)?;
    let plan = joint.plan(run);
    joint.strips_over_holes(&plan.within, &mut budget, cx)
}

/// The bead along `asked.edge` of `body` where the edge is not a line between two planes
/// ([`crate::bead`] says which errors).
#[allow(clippy::too_many_arguments)]
pub(crate) fn bead_along(
    body: &Brep,
    asked: Asked,
    chain: &[EdgeId],
    crown: Crown,
    run: &BeadRun,
    planar: Planar,
    cuts: &[WallCut],
    carry: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Bead, BeadError> {
    let zone = cx.doc.resolution().zone();
    let mut budget = cx.budget();
    let id = asked.edge;
    let Legs::Distances(legs) = asked.legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint {
            edge: id,
        }));
    };
    let sagitta = legs_and_sagitta(legs, crown, zone)?;
    let mut joint = Joint::of_edge(body, asked, chain, &mut budget, cx)?;
    joint.cuts = cuts.to_vec();
    let plan = joint.plan(run);
    joint.within.clone_from(&plan.within);
    let read = !matches!(planar, Planar::Fits);
    match planar {
        Planar::Refused(e) => return Err(joint.ends_at_fit(e, sagitta, &plan, &mut budget, cx)),
        Planar::No => joint.inside_corner(id, &mut budget, cx)?,
        // the planar bead read the corner
        Planar::Fits => {}
    }
    if let Err(refused) = joint.check(sagitta, &plan, read, &mut budget, cx) {
        // a toe off its flat face over a round: carried over it where nothing else shapes
        // the bead, the pin's retry ([`Joint::carried_after`])
        if let Some(bead) =
            joint.carried_after(&refused, (crown, run, carry), legs, &mut budget, cx)?
        {
            return Ok(bead);
        }
        return Err(joint.ends_at_fit(refused, sagitta, &plan, &mut budget, cx));
    }
    cx.stop.check()?;
    joint.build_carried(carry, sagitta, &plan, &mut budget, cx)
}

impl<'a> Joint<'a> {
    /// After the toes are `refused` off a flat face over a round (an edge break, a bend): the
    /// bead carried over it ([`carried_between`]) where nothing else shapes it (`(crown, run,
    /// carry)`: a flat crown, every span square at both ends, no wall cut, not carried past a
    /// mitre); intermittent spans are carried too, each its own extrusion. `None` where the
    /// refusal is another or the carry declines: the caller's refusal stands. This is the
    /// pin's own retry after the foot blend's toes are refused (`beads_together` then
    /// `carried_beads`, #27217, RD83): recorded owed [`Owed::PinRetry`] where it builds. An
    /// error of the carry itself is this call's.
    fn carried_after(
        &self,
        refused: &BeadError,
        (crown, run, carry): (Crown, &BeadRun, [f64; 2]),
        legs: [Length; 2],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Bead>, BeadError> {
        let toe_off = matches!(
            refused,
            BeadError::Refused(BeadRefusal::ToeOffFace { .. } | BeadRefusal::LegPastFace { .. })
        );
        let plain =
            crown == Crown::Flat && run.square_ended() && self.cuts.is_empty() && carry == [0.0; 2];
        let Some(interval) = Extent1d::new(self.lo, self.hi).filter(|_| toe_off && plain) else {
            return Ok(None);
        };
        let into = self.ways_in(budget, cx)?;
        let [s0, s1] = &self.supports;
        let bead = carried_between(
            [s0.body, s1.body],
            [s0.face, s1.face],
            legs,
            into,
            (self.curve, interval),
            run.spans(),
            cx,
            budget,
        )?;
        if bead.is_some() {
            cx.scratch.owe(Owed::PinRetry, None);
        }
        Ok(bead)
    }

    /// [`Joint::build`] with the bead carried `by[0]` past the joint's start and `by[1]` past
    /// its end along its own line (a mitre's, the pin's `FootBlend::carried_past`): the
    /// stations past the joint lie on the same planes (each support's surface, over every
    /// `uv`), so the toes there are the same plane geometry; toes and gates were checked on
    /// the joint itself before. The spans keep their places on the joint, a span reaching an
    /// end running on to the carried end. Nothing carried: [`Joint::build`].
    ///
    /// # Errors
    ///
    /// Those of [`Joint::build`]; [`BeadUnsupported::CarriedAlongToes`] for a joint that is
    /// closed or not straight between two planes.
    fn build_carried(
        &self,
        by: [f64; 2],
        sagitta: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Bead, BeadError> {
        if by == [0.0; 2] {
            return self.build(sagitta, plan, budget, cx);
        }
        let not = || BeadError::Unsupported(BeadUnsupported::CarriedAlongToes { edge: self.edge });
        let planes = self
            .supports
            .iter()
            .all(|s| matches!(s.surface, Surface::Plane(_)));
        let interval = Extent1d::new(self.lo, self.hi).ok_or_else(not)?;
        let approx = cx.doc.resolution().approx().mm();
        let line = self.curve.line_within(interval, approx);
        let (Some((start, dir)), true, false) = (line, planes, self.closed) else {
            return Err(not());
        };
        if !by.iter().all(|b| b.is_finite() && *b >= 0.0) {
            return Err(not());
        }
        let [before, after] = by;
        let length = (self.curve.point(self.hi) - start).dot(dir);
        let from = start - dir * before;
        let total = before + length + after;
        // unit speed: the carried line's parameter is the length from its start
        let carried_line =
            Curve::Line(Line::new(from, dir).map_err(|_| BeadError::Defect(BeadDefect::Frame))?);
        let gap = self.gap();
        let at = |t: f64| {
            if t <= self.lo + gap {
                0.0
            } else if t >= self.hi - gap {
                total
            } else {
                (self.curve.point(t) - from).dot(dir)
            }
        };
        let within: Vec<[f64; 2]> = plan.within.iter().map(|&[a, b]| [at(a), at(b)]).collect();
        let carried = Joint {
            curve: &carried_line,
            lo: 0.0,
            hi: total,
            closed: false,
            breaks: vec![0.0, total],
            within: within.clone(),
            ..self.clone()
        };
        let plan = Plan {
            within,
            ends: plan.ends,
            square: plan.square,
        };
        carried.build(sagitta, &plan, budget, cx)
    }

    /// The joint along `asked.edge` of `body` over `chain` ([`crate::bead::reach`], its
    /// first edge `asked.edge`), its legs two distances (else
    /// [`BeadUnsupported::CurvedJoint`]), the first along `asked.along`.
    fn of_edge(
        body: &'a Brep,
        asked: Asked,
        chain: &[EdgeId],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, BeadError> {
        let refused = |r| BeadError::Refused(r);
        let id = asked.edge;
        let edge = body
            .edge(id)
            .ok_or_else(|| refused(BeadRefusal::NoEdge { edge: id }))?;
        let Some((curve, interval, closed)) = crate::bead::reach(body, chain) else {
            return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
        };
        let Legs::Distances(legs) = asked.legs else {
            return Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint {
                edge: id,
            }));
        };
        let mut supports: Vec<Support<'_>> = Vec::with_capacity(2);
        // whether each is a sheet's face (no material on either side)
        let mut sheet: Vec<bool> = Vec::with_capacity(2);
        let pair = crate::bead::pair_uses(edge, &asked)?;
        for u in pair {
            budget.charge(1)?;
            let face = u.face();
            // a sheet's face takes its side toward the other face, below
            let (solid_front, open) = match Material::of(face) {
                Material::Front => (true, false),
                Material::Back => (false, false),
                Material::Neither => (false, true),
                Material::Both => return Err(refused(BeadRefusal::NotTwoFaces { edge: id })),
            };
            sheet.push(open);
            let surface = face.surface();
            supports.push(Support {
                body,
                face: face.id(),
                surface,
                domain: surface.domain(),
                // a forward use has its face on its left about the natural normal
                side: u.sense().sign(),
                solid_front,
                leg: 0.0,
                form: proof::nurbs_form(surface),
                onward: Arc::default(),
                holes: Arc::default(),
            });
        }
        let [mut first, mut second] = <[Support<'_>; 2]>::try_from(supports)
            .map_err(|_| refused(BeadRefusal::NotTwoFaces { edge: id }))?;
        if let Ok(open) = <[bool; 2]>::try_from(sheet.as_slice())
            && open.contains(&true)
        {
            let t = 0.5 * (interval.min() + interval.max());
            sheet_sides([&mut first, &mut second], open, (curve, t), id, budget, cx)?;
        }
        // no other face of the edge stands in the corner, read at the middle
        if edge.uses().len() > 2 {
            let t = 0.5 * (interval.min() + interval.max());
            let j = curve.jet::<1>(t, Approach::Above);
            let [d] = j.d;
            let station = || BeadError::Defect(BeadDefect::Station);
            let tangent = d.normalized().ok_or_else(station)?.as_vec();
            let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
            for (k, u) in pair.iter().enumerate() {
                if let Some(slot) = into.get_mut(k) {
                    *slot = use_into(*u, j.point, tangent, budget, cx)?.ok_or_else(station)?;
                }
            }
            // read after the corner is found inside, as the pin's `bead_pair` reads them: a
            // pair round material is left to the inside-corner refusal of the toes
            let mut inside = true;
            for (k, s) in [&first, &second].into_iter().enumerate() {
                let n = dropped(s.surface, j.point, None, budget, cx)?
                    .and_then(|uv| normal_at(s.surface, uv))
                    .ok_or_else(station)?;
                let towards = into.get(1 - k).copied().unwrap_or(n);
                inside &= match pair.get(k).map(|u| Material::of(u.face())) {
                    Some(Material::Front) => -n.dot(towards) > EFF_ZERO_RAD,
                    Some(Material::Back) => n.dot(towards) > EFF_ZERO_RAD,
                    _ => true,
                };
            }
            for u in edge.uses().filter(|_| inside) {
                let face = u.face();
                if face.id() == first.face
                    || face.id() == second.face
                    || Material::of(face) == Material::Both
                {
                    continue;
                }
                let other = use_into(u, j.point, tangent, budget, cx)?.ok_or_else(station)?;
                if crate::bead::in_corner(into[0], into[1], other) {
                    return Err(refused(BeadRefusal::FaceInCorner {
                        edge: id,
                        face: face.id(),
                    }));
                }
            }
        }
        let [l1, l2] = legs;
        first.leg = l1.mm();
        second.leg = l2.mm();
        let (lo, hi) = (interval.min(), interval.max());
        Ok(Joint {
            edge: Some(id),
            curve,
            lo,
            hi,
            closed,
            supports: [first, second],
            breaks: breaks(curve, lo, hi),
            within: vec![[lo, hi]],
            cuts: Vec::new(),
            owed: Owed::FootNet,
        })
    }
}

/// The unit direction into `u`'s face from its edge at `p`, square to the edge's unit
/// `tangent` (its curve's direction): `n × t` times the use's sense, `n` the face's natural
/// normal at `p`'s foot on it. `None` where the foot or the normal is not found.
pub(crate) fn use_into(
    u: scx_brep::Use<'_>,
    p: Point3,
    tangent: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, BeadError> {
    let surface = u.face().surface();
    let Some(uv) = dropped(surface, p, None, budget, cx)? else {
        return Ok(None);
    };
    Ok(normal_at(surface, uv)
        .and_then(|n| (n.cross(tangent) * u.sense().sign()).normalized())
        .map(scx_num::vector3d::UnitVec3::as_vec))
}

/// The sides of an edge joint's sheet faces (`open`; the pin's `bead_pair`, #24127): each
/// reads the side whose normal points toward the other face, at the joint's point `at` (its
/// curve and parameter), as [`crate::bead::sheet_side`]; the faces meeting in a tangent edge
/// there are refused as not an inside corner.
fn sheet_sides(
    supports: [&mut Support<'_>; 2],
    open: [bool; 2],
    at: (&Curve, f64),
    edge: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), BeadError> {
    let missing = || BeadError::Defect(BeadDefect::Station);
    let j = at.0.jet::<1>(at.1, Approach::Above);
    let [d] = j.d;
    let tangent = d.normalized().ok_or_else(missing)?.as_vec();
    let mut read = [(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)); 2];
    for (s, r) in supports.iter().zip(&mut read) {
        let uv = dropped(s.surface, j.point, None, budget, cx)?.ok_or_else(missing)?;
        let n = normal_at(s.surface, uv).ok_or_else(missing)?;
        *r = (n, n.cross(tangent) * s.side);
    }
    let [(n1, into1), (n2, into2)] = read;
    for ((s, (n, toward)), open) in supports
        .into_iter()
        .zip([(n1, into2), (n2, into1)])
        .zip(open)
    {
        if open {
            let out = crate::bead::sheet_side(n, toward)
                .ok_or(BeadError::Refused(BeadRefusal::NotInsideCorner { edge }))?;
            s.solid_front = out.dot(n) < 0.0;
        }
    }
    Ok(())
}

/// The stations [`bead_between`] reads the joint's sides and its inside corner at: `i / 10`
/// of the joint, `i` 0 to 10, its ends included (the pin's `of_faces`).
const SIDE_STATIONS: usize = 10;

/// Whether `t` lies in `domain` (any `t` in a periodic or endless direction).
fn in_domain(domain: &ParamDomain, t: f64) -> bool {
    match *domain {
        ParamDomain::Bounded(e) => t >= e.min() && t <= e.max(),
        ParamDomain::AtLeast { from, .. } => t >= from,
        ParamDomain::AtMost { to, .. } => t <= to,
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => t.is_finite(),
    }
}

/// The bead between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` along `curve` over
/// `interval`, a piece of the line where the two faces meet (the pin's
/// `FootBlend::of_faces`, #15130): a bead between two parts, or two faces of one part that
/// share no edge. The first leg runs along the first face. Both parts are only read.
///
/// Each toe's side is read from its own face at the middle of the joint: the side `s` of
/// `s (n × e)` (`n` the surface's normal, `e` the joint's tangent) heading to the other face's
/// outer side where the face lies beside the joint there, else the other
/// ([`Joint::side_beside`]). Then at 11 stations, the ends included, each toe heads to the
/// other face's outer side past the angle zero (an inside corner). Read at stations, not proved
/// between them: the bead's fitted edges are recorded owed [`Owed::FacesJoint`]. An opening of
/// either face under a span is found from where the joint meets the face's boundary, not at the
/// stations ([`Joint::on_faces_over`]), and refused. A joint whose ends meet within the
/// resolution's zone is a ring. The joint must lie on each surface within the zone at the
/// stations.
///
/// # Errors
///
/// Refused [`BeadRefusal::OtherDocument`], [`BeadRefusal::SameFace`],
/// [`BeadRefusal::JointCurve`], [`BeadRefusal::NoFace`], [`BeadRefusal::NoOuterSide`],
/// [`BeadRefusal::JointOffFace`], [`BeadRefusal::FacesNotInsideCorner`]; unsupported
/// [`BeadUnsupported::FacesLegs`]; then those of the toes' path, as [`bead_along`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bead_between(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    legs: Legs,
    curve: &Curve,
    interval: Extent1d,
    crown: Crown,
    run: &BeadRun,
    cuts: &[WallCut],
    carry: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Bead, BeadError> {
    let zone = cx.doc.resolution().zone();
    let mut budget = cx.budget();
    let Legs::Distances(l) = legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::FacesLegs));
    };
    let sagitta = legs_and_sagitta(l, crown, zone)?;
    let (mut joint, on) = Joint::of_faces(parts, faces, legs, curve, interval, &mut budget, cx)?;
    joint.cuts = cuts.to_vec();
    let plan = joint.plan(run);
    joint.on_faces_over(&plan.within, &on, &mut budget, cx)?;
    joint.within.clone_from(&plan.within);
    if let Err(refused) = joint.check(sagitta, &plan, true, &mut budget, cx) {
        // a toe off its flat face over a round: carried over it where nothing else shapes
        // the bead, the pin's retry ([`Joint::carried_after`])
        if let Some(bead) =
            joint.carried_after(&refused, (crown, run, carry), l, &mut budget, cx)?
        {
            return Ok(bead);
        }
        return Err(joint.ends_at_fit(refused, sagitta, &plan, &mut budget, cx));
    }
    cx.stop.check()?;
    joint.build_carried(carry, sagitta, &plan, &mut budget, cx)
}

/// The bead between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` along the straight
/// `curve` over `interval`, over `spans` (fractions of its length), a toe carried over the
/// round its flat face runs on into ([`crate::carry::carried`]), each face's room read in
/// closed form along its way in `into` over the spans ([`crate::carry::side_room`]). `None`
/// where the joint is not straight between two planes or the carry does not apply.
#[allow(clippy::too_many_arguments)]
fn carried_between(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    legs: [Length; 2],
    into: [Vec3; 2],
    (curve, interval): (&Curve, Extent1d),
    spans: &[BeadSpan],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Bead>, BeadError> {
    let approx = cx.doc.resolution().approx().mm();
    let Some((start, _)) = curve.line_within(interval, approx) else {
        return Ok(None);
    };
    let Some((len, along)) = (curve.point(interval.max()) - start).length_and_unit() else {
        return Ok(None);
    };
    let along = along.as_vec();
    // a straight joint's fractions of its length are fractions along it
    let places: Vec<[f64; 2]> = spans
        .iter()
        .map(|s| [s.from() * len, s.to() * len])
        .collect();
    let mut sides = Vec::with_capacity(2);
    for ((body, id), (way, leg)) in parts.into_iter().zip(faces).zip(into.into_iter().zip(legs)) {
        let Some(face) = body.face(id) else {
            return Ok(None);
        };
        if !matches!(face.surface(), Surface::Plane(_)) {
            return Ok(None);
        }
        let ends = (start, along);
        let room =
            crate::carry::side_room(body, id, ends, &places, (way, leg.mm()), legs, budget, cx)?;
        sides.push(crate::carry::CarrySide {
            body,
            face: id,
            into: way,
            leg: leg.mm(),
            room,
        });
    }
    let Ok(sides) = <[_; 2]>::try_from(sides) else {
        return Ok(None);
    };
    crate::carry::carried(sides, start, along, len, &places, cx, budget)
}

/// Whether `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` meet along `curve` over
/// `interval`, a piece of an edge that no boundary of theirs crosses
/// ([`crate::stretch::cuts_on`]), in an inside corner a bead can fill (the pin's
/// `FootBlend::of_faces` as its `joints_between` asks it). Each face has to lie immediately
/// beside the piece on its toe's side ([`Cuts::sides`] of `cuts`, each face's own).
///
/// # Errors
///
/// The budget's and the caller's stop, and a defect of the joint's reading; a refusal is the
/// answer that they do not meet.
pub(crate) fn faces_meet(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    curve: &Curve,
    interval: Extent1d,
    cuts: [&Cuts; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, BeadError> {
    let zone = cx.doc.resolution().zone().mm();
    let read = Joint::between_faces(parts, faces, curve, interval, budget, cx)
        .and_then(|mut joint| joint.read_sides(zone, cuts, budget, cx));
    match read {
        Ok(()) => Ok(true),
        Err(BeadError::Refused(_) | BeadError::Unsupported(_)) => Ok(false),
        Err(e) => Err(e),
    }
}

/// The angle (radians, in `(0, π)`) between `faces[0]` of `parts[0]` and `faces[1]` of
/// `parts[1]` at the middle of `curve` over `interval`, where they meet in an inside corner:
/// the angle between the directions from the joint into each face, square to it, on the
/// sides [`faces_meet`] reads (the pin's `angle_of` in `between_angle` and `meet_angle`).
///
/// # Errors
///
/// Those of [`faces_meet`].
pub(crate) fn faces_angle(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    curve: &Curve,
    interval: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<f64, BeadError> {
    let (joint, _) = Joint::sides_of_faces(parts, faces, curve, interval, budget, cx)?;
    let zone = cx.doc.resolution().zone().mm();
    let (root, tangent) = joint
        .root_at(0.5 * (joint.lo + joint.hi))
        .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
    let (_, a, _) = joint.read_support(0, root, tangent, None, zone, budget, cx)?;
    let (_, b, _) = joint.read_support(1, root, tangent, None, zone, budget, cx)?;
    let [s1, s2] = joint.supports.each_ref().map(|s| s.side);
    let (a, b) = (a * s1, b * s2);
    // from the sine and the cosine, so no rounding past 1 needs a clamp
    Ok(fmath::atan2(a.cross(b).length(), a.dot(b)))
}

impl<'a> Joint<'a> {
    /// The joint between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` along `curve`
    /// over `interval`, its sides read, and where each face's boundary meets it
    /// ([`bead_between`] says which errors).
    fn of_faces(
        parts: [&'a Brep; 2],
        faces: [FaceId; 2],
        legs: Legs,
        curve: &'a Curve,
        interval: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Self, [Cuts; 2]), BeadError> {
        let Legs::Distances(legs) = legs else {
            return Err(BeadError::Unsupported(BeadUnsupported::FacesLegs));
        };
        let (mut joint, cuts) = Self::sides_of_faces(parts, faces, curve, interval, budget, cx)?;
        let [first, second] = &mut joint.supports;
        let [l1, l2] = legs;
        first.leg = l1.mm();
        second.leg = l2.mm();
        Ok((joint, cuts))
    }

    /// [`Joint::of_faces`] before its legs are set (each 0, as [`Joint::of_edge`] reads its
    /// sides), with each face's cuts: whether the faces meet along `curve` in an inside corner,
    /// the pin's `FootBlend::of_faces` as `joints_between` asks it.
    fn sides_of_faces(
        parts: [&'a Brep; 2],
        faces: [FaceId; 2],
        curve: &'a Curve,
        interval: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Self, [Cuts; 2]), BeadError> {
        let mut joint = Self::between_faces(parts, faces, curve, interval, budget, cx)?;
        let cuts = joint.cuts_of_faces(budget, cx)?;
        let zone = cx.doc.resolution().zone().mm();
        joint.read_sides(zone, cuts.each_ref(), budget, cx)?;
        Ok((joint, cuts))
    }

    /// The joint between two faces along `curve` over `interval`, its sides not read.
    fn between_faces(
        parts: [&'a Brep; 2],
        faces: [FaceId; 2],
        curve: &'a Curve,
        interval: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, BeadError> {
        let refused = |r| BeadError::Refused(r);
        let res = cx.doc.resolution();
        if parts.iter().any(|b| b.resolution() != res) {
            return Err(refused(BeadRefusal::OtherDocument));
        }
        let zone = res.zone();
        let [p1, p2] = parts;
        if core::ptr::eq(p1, p2) && faces[0] == faces[1] {
            return Err(refused(BeadRefusal::SameFace { face: faces[0] }));
        }
        let (lo, hi) = (interval.min(), interval.max());
        let domain = curve.domain();
        let inside = lo.is_finite() && hi.is_finite() && lo < hi;
        if !(inside && in_domain(&domain, lo) && in_domain(&domain, hi)) {
            return Err(refused(BeadRefusal::JointCurve));
        }
        let mut supports: Vec<Support<'_>> = Vec::with_capacity(2);
        for (body, id) in parts.into_iter().zip(faces) {
            budget.charge(1)?;
            let face = body
                .face(id)
                .ok_or_else(|| refused(BeadRefusal::NoFace { face: id }))?;
            let solid = |side| face.shell(side).region().is_solid();
            // the face's outer side is the one on a void; a sheet's face (a void on both
            // sides) takes its front, its surface's natural normal's side, as the pin's
            // `of_faces` takes its upward use (a sheet turned over reads the other side)
            let solid_front = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
                (true, false) => true,
                (false, true | false) => false,
                (true, true) => return Err(refused(BeadRefusal::NoOuterSide { face: id })),
            };
            let surface = face.surface();
            supports.push(Support {
                body,
                face: id,
                surface,
                domain: surface.domain(),
                side: 1.0,
                solid_front,
                leg: 0.0,
                form: proof::nurbs_form(surface),
                onward: Arc::default(),
                holes: Arc::default(),
            });
        }
        let [first, second] = <[Support<'_>; 2]>::try_from(supports)
            .map_err(|_| BeadError::Defect(BeadDefect::Station))?;
        let joint = Joint {
            edge: None,
            curve,
            lo,
            hi,
            closed: curve.point(lo).distance(curve.point(hi)) <= zone.mm(),
            supports: [first, second],
            breaks: breaks(curve, lo, hi),
            within: vec![[lo, hi]],
            cuts: Vec::new(),
            owed: Owed::FacesJoint,
        };
        Ok(joint)
    }
}

/// `p` dropped on `surface` near `near`: its parameters, `None` where the search fails.
pub(crate) fn dropped(
    surface: &Surface,
    p: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Point2>, BeadError> {
    use scx_surface::SurfaceError;
    match surface.invert(p, near, None, budget, cx.stop) {
        Ok(inv) => Ok(Some(inv.foot().at)),
        Err(SurfaceError::Exhausted(e)) => Err(BeadError::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(BeadError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The surface's point and first partials at `uv`, all finite.
fn partials(surface: &Surface, uv: Point2) -> Option<(Point3, Vec3, Vec3)> {
    let j = surface.jet::<1>(uv, [Approach::Above; 2]);
    let (p, du, dv) = (j.point().to_point(), j.get(1, 0)?, j.get(0, 1)?);
    (p.is_finite() && du.is_finite() && dv.is_finite()).then_some((p, du, dv))
}

/// The unit natural normal `Su × Sv` at `uv`.
/// How far a plane's normal may lean off a cylinder's axis and still be read as square to it
/// ([`Joint::ruling_clear`]: the length of their cross product, unit vectors; the pin's
/// `SQUARE_TO_AXIS`).
const SQUARE_TO_AXIS: f64 = 1e-9;

pub(crate) fn normal_at(surface: &Surface, uv: Point2) -> Option<Vec3> {
    let (_, du, dv) = partials(surface, uv)?;
    Some(du.cross(dv).normalized()?.as_vec())
}

/// The toe on `surface` in the plane through `root` square to the unit `tangent`, at `z`
/// from `root`, on the branch along `b`: Newton on `F1 = (P - root) · tangent`,
/// `F2 = |P - root|² - z²` from `uv`.
#[allow(clippy::too_many_arguments)]
fn newton(
    surface: &Surface,
    root: Point3,
    tangent: Vec3,
    b: Vec3,
    z: f64,
    uv: Point2,
    tol: f64,
) -> Newton {
    let mut uv = uv;
    let mut residual = f64::INFINITY;
    let mut step = f64::INFINITY;
    for _ in 0..NEWTON_STEPS {
        let Some((p, du, dv)) = partials(surface, uv) else {
            return Newton::Singular;
        };
        let w = p - root;
        let f1 = w.dot(tangent);
        let f2 = w.dot(w) - z * z;
        residual = f1.abs().max(f2.abs() / z.max(f64::MIN_POSITIVE));
        if f1.abs() <= tol && f2.abs() <= tol * z {
            if w.dot(b) <= 0.0 {
                return Newton::WrongSide;
            }
            return Newton::Found(p, uv);
        }
        let (a11, a12) = (du.dot(tangent), dv.dot(tangent));
        let (a21, a22) = (2.0 * w.dot(du), 2.0 * w.dot(dv));
        let det = a11 * a22 - a12 * a21;
        if det.abs() <= f64::EPSILON * (a11.abs() + a12.abs()) * (a21.abs() + a22.abs()) {
            return Newton::Singular;
        }
        let su = (f1 * a22 - f2 * a12) / det;
        let sv = (a11 * f2 - a21 * f1) / det;
        step = fmath::hypot(su, sv);
        uv = Point2::new(uv.x - su, uv.y - sv);
    }
    Newton::NotConverged { residual, step, uv }
}

/// Whether `uv` is on or past a bounded end of `domain` (within `1e-6` of the direction's
/// span of a bounded one); a periodic or endless direction has no rim.
fn on_rim(domain: &UvDomain, uv: Point2) -> bool {
    let rim = |x: f64, d: &ParamDomain| match d {
        ParamDomain::Bounded(e) => {
            let (lo, hi) = (e.min(), e.max());
            let gap = 1e-6 * (hi - lo);
            (x - lo).abs() <= gap || (x - hi).abs() <= gap || x < lo || x > hi
        }
        ParamDomain::AtLeast { from, .. } => x <= *from,
        ParamDomain::AtMost { to, .. } => x >= *to,
        _ => false,
    };
    rim(uv.x, &domain.u) || rim(uv.y, &domain.v)
}

/// How far a joint's root may lie off a support and still have a toe taken on the rim of
/// the support's domain ([`rim_foot`]): a micrometre, the pin's `FOOT_ROOT_GAP` (chosen
/// there, not derived), far below what a weld is made or measured to and far above the
/// rounding a moved or read-back part keeps its edge on its faces to.
const FOOT_ROOT_GAP: f64 = 1e-6;

/// What [`rim_foot`] reads of a toe's solve (the pin's `RimEdge`): the support's domain,
/// the root and its parameters on the support, the station's unit tangent, the unit
/// direction into the face, the leg and the solve's tolerance.
pub(super) struct RimEdge<'a> {
    pub(super) domain: &'a UvDomain,
    pub(super) root: Point3,
    pub(super) root_uv: Point2,
    pub(super) tangent: Vec3,
    pub(super) b: Vec3,
    pub(super) z: f64,
    pub(super) tol: f64,
}

/// `x` held to the bounded ends of `d`; a periodic or endless direction is left as it is
/// (it has no rim, [`on_rim`]).
fn held_to(x: f64, d: &ParamDomain) -> f64 {
    match d {
        ParamDomain::Bounded(e) => x.max(e.min()).min(e.max()),
        ParamDomain::AtLeast { from, .. } => x.max(*from),
        ParamDomain::AtMost { to, .. } => x.min(*to),
        _ => x,
    }
}

/// The toe at `uv`, where its solve stopped on the rim of the support's domain, when the
/// toe lies past that rim by no more than the root lies off the support (the pin's
/// `rim_foot`, #25533's follow-up): a part moved, or written and read back, holds its edge
/// on its faces to its rounding, so a root at an end of the joint can lie past the face's
/// end by that much, and its toe with it.
///
/// The point returned is the support's point at `uv` held to the domain. It is judged by
/// how far it is from the toe the equations name: their Newton correction from that point,
/// as a length on the support (`|S_u su + S_v sv|`), is that distance to first order. The
/// point is the toe only where the root is within [`FOOT_ROOT_GAP`] of the support, that
/// correction is at most twice the root's gap plus the solve's tolerance, and the point lies
/// on the face's side; so a toe taken here is within `2 FOOT_ROOT_GAP + tol` of the
/// equations' toe. One judgement of the stopped point, not a second solve. Inside the domain
/// the toes stay solved to rounding: this reads only the rim.
///
/// Unlike the pin, a periodic or endless direction is not held to one period's box: it has
/// no rim, and holding it would move the point.
pub(super) fn rim_foot(
    surface: &Surface,
    edge: &RimEdge<'_>,
    uv: Point2,
) -> Option<(Point3, Point2)> {
    let (on, _, _) = partials(surface, edge.root_uv)?;
    let gap = on.distance(edge.root);
    if gap.is_nan() || gap > FOOT_ROOT_GAP {
        return None;
    }
    let uv = Point2::new(held_to(uv.x, &edge.domain.u), held_to(uv.y, &edge.domain.v));
    let (p, du, dv) = partials(surface, uv)?;
    // the equations and their Newton step at the point, as [`newton`] takes it
    let w = p - edge.root;
    let f1 = w.dot(edge.tangent);
    let f2 = w.dot(w) - edge.z * edge.z;
    let (a11, a12) = (du.dot(edge.tangent), dv.dot(edge.tangent));
    let (a21, a22) = (2.0 * w.dot(du), 2.0 * w.dot(dv));
    let det = a11 * a22 - a12 * a21;
    if det.abs() <= f64::EPSILON * (a11.abs() + a12.abs()) * (a21.abs() + a22.abs()) {
        return None;
    }
    let su = (f1 * a22 - f2 * a12) / det;
    let sv = (a11 * f2 - a21 * f1) / det;
    // how far the point is from the toe the equations name
    let off = (du * su + dv * sv).length();
    let near = off.is_finite() && off <= 2.0 * gap + edge.tol;
    (near && w.dot(edge.b) > 0.0).then_some((p, uv))
}

impl Joint<'_> {
    /// The joint's point and unit tangent at `t`.
    fn root_at(&self, t: f64) -> Option<(Point3, Vec3)> {
        let j = self.curve.jet::<1>(t, Approach::Above);
        let [d] = j.d;
        Some((j.point, d.normalized()?.as_vec()))
    }

    /// Each support's unit way into its face from the joint's middle, square to the joint,
    /// on the side [`Joint::read_sides`] read (as [`faces_angle`] reads them).
    fn ways_in(&self, budget: &mut Budget, cx: &Cx<'_>) -> Result<[Vec3; 2], BeadError> {
        let zone = cx.doc.resolution().zone().mm();
        let (root, tangent) = self
            .root_at(0.5 * (self.lo + self.hi))
            .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
        let (_, a, _) = self.read_support(0, root, tangent, None, zone, budget, cx)?;
        let (_, b, _) = self.read_support(1, root, tangent, None, zone, budget, cx)?;
        let [s1, s2] = self.supports.each_ref().map(|s| s.side);
        let unit = |v: Vec3| {
            v.normalized()
                .map(scx_num::vector3d::UnitVec3::as_vec)
                .ok_or(BeadError::Defect(BeadDefect::Station))
        };
        Ok([unit(a * s1)?, unit(b * s2)?])
    }

    /// Support `i`'s toe at the leg `z`, from the joint's direction into its face and then
    /// from `near`'s toe (its root's parameters and the toe's): the toe, its parameters and
    /// the root's.
    #[allow(clippy::too_many_arguments)]
    fn foot(
        &self,
        i: usize,
        root: Point3,
        tangent: Vec3,
        z: f64,
        near: Option<(Point2, Point2)>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<(Point3, Point2, Point2), Miss>, BeadError> {
        let Some(s) = self.supports.get(i) else {
            return Ok(Err(Miss::Stage));
        };
        let (near_root, near_foot) = (near.map(|n| n.0), near.map(|n| n.1));
        let Some(root_uv) = dropped(s.surface, root, near_root, budget, cx)? else {
            return Ok(Err(Miss::Stage));
        };
        let Some(n) = normal_at(s.surface, root_uv) else {
            return Ok(Err(Miss::Stage));
        };
        let b = n.cross(tangent) * s.side;
        let Some(b) = (b - tangent * b.dot(tangent)).normalized() else {
            return Ok(Err(Miss::Stage));
        };
        let b = b.as_vec();
        // to rounding: the toes are exact at their stations
        let tol = 1e-11 * (1.0 + root.max_dimension() + z);
        let first = dropped(s.surface, root + b * z, Some(root_uv), budget, cx)?;
        let mut miss: Option<Miss> = None;
        for start in [first, near_foot] {
            let Some(uv) = start else {
                miss = miss.or(Some(Miss::Stage));
                continue;
            };
            match newton(s.surface, root, tangent, b, z, uv, tol) {
                Newton::Found(p, w) => return Ok(Ok((p, w, root_uv))),
                Newton::WrongSide | Newton::Singular => miss = Some(Miss::NoToe),
                // stopped on the rim of the surface's domain: it ends within the leg, unless
                // the toe lies past the rim by no more than the root is off the support
                // ([`rim_foot`])
                Newton::NotConverged { uv, .. } if on_rim(&s.domain, uv) => {
                    let edge = RimEdge {
                        domain: &s.domain,
                        root,
                        root_uv,
                        tangent,
                        b,
                        z,
                        tol,
                    };
                    if let Some((p, w)) = rim_foot(s.surface, &edge, uv) {
                        return Ok(Ok((p, w, root_uv)));
                    }
                    miss = Some(Miss::NoToe);
                }
                Newton::NotConverged { residual, step, .. } => {
                    if miss != Some(Miss::NoToe) {
                        miss = Some(Miss::NotConverged {
                            residual,
                            step,
                            tolerance: tol,
                        });
                    }
                }
            }
        }
        Ok(Err(miss.unwrap_or(Miss::Stage)))
    }

    /// The station at `t` with the legs `legs`, or the first side's miss; with `proof`, each
    /// foot solved from its side's proved pieces ([`Joint::piece_foot`]).
    fn try_station(
        &self,
        t: f64,
        legs: [f64; 2],
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<Station, (usize, Miss)>, BeadError> {
        budget.charge(1)?;
        let Some((root, tangent)) = self.root_at(t) else {
            return Ok(Err((0, Miss::Stage)));
        };
        let mut s = Station {
            root,
            tangent,
            feet: [root; 2],
            uv: [Point2::new(0.0, 0.0); 2],
            root_uv: [Point2::new(0.0, 0.0); 2],
        };
        // a station the proof does not reach (a shaped end's zone near its tip) is searched
        let proof = proof.filter(|p| p.within[0] <= t && t <= p.within[1]);
        for (i, &z) in legs.iter().enumerate() {
            let near_root = near.and_then(|n| n.root_uv.get(i).copied());
            let made = if let Some(pieces) = proof.and_then(|p| p.sides.get(i)) {
                self.piece_foot(i, pieces, root, tangent, t, z, near_root, budget, cx)?
            } else {
                let near = near.and_then(|n| Some((*n.root_uv.get(i)?, *n.uv.get(i)?)));
                self.foot(i, root, tangent, z, near, budget, cx)?
            };
            match made {
                Ok((p, w, r)) => {
                    if let (Some(f), Some(u), Some(q)) =
                        (s.feet.get_mut(i), s.uv.get_mut(i), s.root_uv.get_mut(i))
                    {
                        (*f, *u, *q) = (p, w, r);
                    }
                }
                Err(miss) => return Ok(Err((i, miss))),
            }
        }
        Ok(Ok(s))
    }

    /// The station at `t` with the legs the law `law` gives there, a miss refused under
    /// that law ([`Joint::refusal`]).
    fn station(
        &self,
        t: f64,
        law: LegLaw,
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Station, BeadError> {
        match self.try_station(t, law.at(t), near, proof, budget, cx)? {
            Ok(s) => Ok(s),
            Err((i, miss)) => Err(self.refusal(t, i, law, miss, budget, cx)?),
        }
    }

    /// The refusal of side `i`'s miss at `t` under the leg law `law` (the pin's `refusal` and
    /// `law_refusal`): a foot whose solve did not settle is "no toe" where the face's section
    /// is proved not to reach the law's leg at a station ([`Joint::decided`]: in a shaped
    /// end's zone the leg there, not the weld's), and a toe missing under the joint's own
    /// legs names the leg on that side whose feet are proved ([`Joint::leg_fit`]), the weld's
    /// size in a zone too.
    ///
    /// # Errors
    ///
    /// Budget and stop, met while the size is searched.
    fn refusal(
        &self,
        t: f64,
        i: usize,
        law: LegLaw,
        miss: Miss,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        // the leg named is the weld's, in a shaped end's zone too (the pin's `miss_error`)
        let z = law.legs.get(i).copied().unwrap_or(0.0);
        let (t, miss) = self.decided(t, i, law, miss, budget, cx)?;
        let face = self.supports.get(i).map(|s| s.face);
        let leg = Length::from_mm(z);
        let at = self.curve.point(t);
        Ok(match (miss, face) {
            (Miss::NoToe, Some(face)) => {
                let fit = self.leg_size(t, i, law.legs, budget, cx)?;
                BeadError::Refused(BeadRefusal::NoToe { face, leg, at, fit })
            }
            (
                Miss::NotConverged {
                    residual,
                    step,
                    tolerance,
                },
                Some(face),
            ) => BeadError::Unsupported(BeadUnsupported::FootNotConverged {
                face,
                residual,
                step,
                tolerance,
            }),
            (Miss::NotProved, _) => BeadError::Defect(BeadDefect::FootOffProof),
            _ => BeadError::Defect(BeadDefect::Station),
        })
    }

    fn legs(&self) -> [f64; 2] {
        self.supports.each_ref().map(|s| s.leg)
    }

    /// Refuses an outside or tangent edge: at each of the corner stations the second face
    /// rises on the first one's air side.
    fn inside_corner(
        &self,
        edge: EdgeId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let mut near: [Option<Point2>; 2] = [None; 2];
        for i in 1..CORNER_STATIONS {
            let t = self.lo + (self.hi - self.lo) * i as f64 / CORNER_STATIONS as f64;
            let (root, tangent) = self
                .root_at(t)
                .ok_or(BeadError::Defect(BeadDefect::Station))?;
            let mut frames = [(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)); 2];
            for ((s, f), at) in self.supports.iter().zip(&mut frames).zip(&mut near) {
                let uv = dropped(s.surface, root, *at, budget, cx)?
                    .ok_or(BeadError::Defect(BeadDefect::Station))?;
                *at = Some(uv);
                let n = normal_at(s.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
                let into = n.cross(tangent) * s.side;
                let out = if s.solid_front { -n } else { n };
                *f = (into, out);
            }
            // each face rising on the other's air side, as the pin's `bead_pair` reads both
            let [(into1, out1), (into2, out2)] = frames;
            if out1.dot(into2) <= EFF_ZERO_RAD * into2.length()
                || out2.dot(into1) <= EFF_ZERO_RAD * into1.length()
            {
                return Err(BeadError::Refused(BeadRefusal::NotInsideCorner { edge }));
            }
        }
        Ok(())
    }

    /// Support `i`'s reading at `root` (tangent `tangent`): the root's parameters on its
    /// surface, `n × e` there, and the face's outward normal (out of its material); the
    /// joint off the surface by more than `tol` is refused.
    #[allow(clippy::too_many_arguments)]
    fn read_support(
        &self,
        i: usize,
        root: Point3,
        tangent: Vec3,
        near: Option<Point2>,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Point2, Vec3, Vec3), BeadError> {
        let sup = self
            .supports
            .get(i)
            .ok_or(BeadError::Defect(BeadDefect::Station))?;
        let off = || BeadError::Refused(BeadRefusal::JointOffFace { face: sup.face });
        let uv = dropped(sup.surface, root, near, budget, cx)?.ok_or_else(off)?;
        let (p, du, dv) = partials(sup.surface, uv).ok_or_else(off)?;
        if p.distance(root) > tol {
            return Err(off());
        }
        let n = du.cross(dv).normalized().ok_or_else(off)?.as_vec();
        let out = if sup.solid_front { -n } else { n };
        Ok((uv, n.cross(tangent), out))
    }

    /// Where each face's boundary, and that of the faces it runs on onto past a split, meets
    /// the joint ([`crate::stretch::cuts_on`]).
    ///
    /// # Errors
    ///
    /// Those of [`Self::onward_of`] and [`crate::stretch::cuts_on`].
    fn cuts_of_faces(&self, budget: &mut Budget, cx: &Cx<'_>) -> Result<[Cuts; 2], BeadError> {
        let over =
            Extent1d::new(self.lo, self.hi).ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
        let [first, second] = self.supports.each_ref().map(|sup| {
            let mut rims = vec![sup.face];
            rims.extend(Self::onward_of(sup, budget, cx)?.iter().map(|(f, _)| *f));
            cuts_on(sup.body, &rims, self.curve, over, budget, cx)
        });
        Ok([first?, second?])
    }

    /// The side support `i` lies on: `heading` (the way its toe has to go) where its face lies
    /// on that hand of a piece of the joint between two of `cuts`, the other where it lies only
    /// there, and `None` where it lies beside no piece. The pieces are read from the joint's
    /// middle outwards, so a joint asked over spans that leave an opening out has its side
    /// wherever the opening lies.
    fn side_beside(
        &self,
        i: usize,
        heading: f64,
        cuts: &Cuts,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<f64>, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(None);
        };
        if cuts.past_seam(self.hi) {
            // a piece over the seam of the closed edge it is asked of, as [`Cuts::pieces`] has it
            let [left, right] = cuts.sides(sup.body, self.curve, [self.lo, self.hi], budget, cx)?;
            let on = |left_hand: bool| if left_hand { left } else { right };
            return Ok(if on(heading > 0.0) {
                Some(heading)
            } else {
                on(heading <= 0.0).then_some(-heading)
            });
        }
        let middle = 0.5 * (self.lo + self.hi);
        let next = cuts.at.partition_point(|&t| t <= middle);
        let (below, above) = cuts.at.split_at(next);
        let mut above = above.iter().copied();
        let mut below = below.iter().rev().copied();
        let (mut lo, mut hi) = (middle, middle);
        let mut piece = below.next().zip(above.next());
        let mut up = true;
        let mut other = false;
        while let Some((a, b)) = piece {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            (lo, hi) = (lo.min(a), hi.max(b));
            let (a, b) = (a.max(self.lo), b.min(self.hi));
            if b - a > self.gap() {
                let [left, right] = cuts.sides(sup.body, self.curve, [a, b], budget, cx)?;
                let (held, beside) = if heading > 0.0 {
                    (left, right)
                } else {
                    (right, left)
                };
                if held {
                    return Ok(Some(heading));
                }
                other |= beside;
            }
            let mut step = |up: bool| {
                if up {
                    above.next().filter(|_| hi < self.hi).map(|t| (hi, t))
                } else {
                    below.next().filter(|_| lo > self.lo).map(|t| (t, lo))
                }
            };
            piece = step(up).or_else(|| step(!up));
            up = !up;
        }
        Ok(other.then_some(-heading))
    }

    /// Checks that both faces lie beside the joint, each on its support's side, all along the
    /// spans `within`: each piece between two of `cuts` ([`Self::cuts_of_faces`]) that a span
    /// reaches is read once ([`Cuts::sides`]), so an opening is found however narrow. A span
    /// that reaches into a piece by less than the zone does not reach it, and a piece at an end
    /// of an open joint no longer than four margins is the end's own rounding and is let be.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::JointOffFace`] with the face that is missing beside a piece; those of the
    /// reading.
    fn on_faces_over(
        &self,
        within: &[[f64; 2]],
        cuts: &[Cuts; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        for (sup, cuts) in self.supports.iter().zip(cuts) {
            let end = 4.0 * crate::stretch::margin(sup.body);
            let zone = crate::stretch::ONE_CUT * sup.body.resolution().zone().mm();
            budget.charge((cuts.at.len() + 2 * within.len()) as u64)?;
            // on a closed joint the spans are there a round on too, for the piece over its seam,
            // and the two that meet at the seam are one
            let mut spans = within.to_vec();
            if let (true, Some(&first), Some(&last)) = (cuts.ring, within.first(), within.last()) {
                let round = self.hi - self.lo;
                if self.is_ring(first) || self.meets_across_seam(within) {
                    spans.push([last[0], first[1] + round]);
                }
                spans.extend(within.iter().map(|s| s.map(|t| t + round)));
            }
            for [a, b] in cuts.pieces() {
                cx.stop.check().map_err(|_| BeadError::Stopped)?;
                budget.charge(spans.len() as u64)?;
                let at_end = !cuts.ring && (a == self.lo || b == self.hi);
                if at_end && crate::stretch::shorter(self.curve, a, b, end) {
                    continue;
                }
                let reached = spans
                    .iter()
                    .map(|&[from, to]| [a.max(from), b.min(to)])
                    .any(|[from, to]| to > from && !cuts.shorter(self.curve, [from, to], zone));
                if !reached {
                    continue;
                }
                let [left, right] = cuts.sides(sup.body, self.curve, [a, b], budget, cx)?;
                if !(if sup.side > 0.0 { left } else { right }) {
                    return Err(BeadError::Refused(BeadRefusal::JointOffFace {
                        face: sup.face,
                    }));
                }
            }
        }
        Ok(())
    }

    /// Reads each support's side ([`Self::side_beside`], on `cuts` of its face), then checks at
    /// the side stations that the joint lies on both surfaces and that each toe heads to the
    /// other face's outer side (the pin's `of_faces`, [`bead_between`]).
    fn read_sides(
        &mut self,
        tol: f64,
        cuts: [&Cuts; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let faces = self.supports.each_ref().map(|s| s.face);
        let off = |i: usize| {
            BeadError::Refused(BeadRefusal::JointOffFace {
                face: faces.get(i).copied().unwrap_or(faces[0]),
            })
        };
        let at = |j: usize| self.lo + (self.hi - self.lo) * j as f64 / SIDE_STATIONS as f64;
        let mid = 0.5 * (self.lo + self.hi);
        let (root, tangent) = self
            .root_at(mid)
            .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
        let r1 = self.read_support(0, root, tangent, None, tol, budget, cx)?;
        let r2 = self.read_support(1, root, tangent, None, tol, budget, cx)?;
        let mut sides = [1.0_f64; 2];
        for (i, ((side, cuts), ((_, a, _), (_, _, other)))) in sides
            .iter_mut()
            .zip(cuts)
            .zip([(r1, r2), (r2, r1)])
            .enumerate()
        {
            // a toe heads to the other face's outer side
            let heading = if a.dot(other) < 0.0 { -1.0 } else { 1.0 };
            *side = self
                .side_beside(i, heading, cuts, budget, cx)?
                .ok_or_else(|| off(i))?;
        }
        let [mut near1, mut near2] = [Some(r1.0), Some(r2.0)];
        for j in 0..=SIDE_STATIONS {
            cx.stop.check()?;
            let (root, tangent) = self
                .root_at(at(j))
                .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
            let r1 = self.read_support(0, root, tangent, near1, tol, budget, cx)?;
            let r2 = self.read_support(1, root, tangent, near2, tol, budget, cx)?;
            (near1, near2) = (Some(r1.0), Some(r2.0));
            for (side, ((_, a, _), (_, _, other))) in sides.iter().zip([(r1, r2), (r2, r1)]) {
                let into = a * *side;
                // the sine of the toe's heading off the other face, out of its material
                let rise = into
                    .normalized()
                    .zip(other.normalized())
                    .map(|(a, m)| a.as_vec().dot(m.as_vec()));
                if !rise.is_some_and(|r| r > EFF_ZERO_RAD) {
                    return Err(BeadError::Refused(BeadRefusal::FacesNotInsideCorner {
                        faces,
                    }));
                }
            }
        }
        for (sup, side) in self.supports.iter_mut().zip(sides) {
            sup.side = side;
        }
        Ok(())
    }

    /// Whether the joint is a line between two planes: the planar bead's, whose sagitta
    /// is read by its own bound ([`crate::bead`]), not a station's.
    fn straight(&self) -> bool {
        matches!(self.curve, Curve::Line(_))
            && self
                .supports
                .iter()
                .all(|s| matches!(s.surface, Surface::Plane(_)))
    }

    /// `run` on this joint: its spans as the joint's parameters, a fraction of the length
    /// placed by arc length from the interval's start.
    fn plan(&self, run: &BeadRun) -> Plan {
        let (lo, hi) = (self.lo, self.hi);
        let spans = run.spans();
        let total = if spans == [BeadSpan::WHOLE] {
            0.0
        } else {
            run::length(self.curve, &self.breaks, lo, hi)
        };
        let at = |f: f64| {
            if f <= 0.0 {
                lo
            } else if f >= 1.0 {
                hi
            } else {
                run::at_length(self.curve, &self.breaks, lo, hi, f * total, total)
            }
        };
        Plan {
            within: spans.iter().map(|s| [at(s.from()), at(s.to())]).collect(),
            ends: run.ends(),
            square: run.square_at(),
        }
    }

    /// The gap two of the joint's parameters are one within.
    fn gap(&self) -> f64 {
        1e-12 * (1.0 + self.lo.abs().max(self.hi.abs()))
    }

    /// Whether `span` is the whole of a closed joint: a ring, built in
    /// [`CLOSED_SEGMENTS`] segments with no ends.
    fn is_ring(&self, span: [f64; 2]) -> bool {
        let [lo, hi] = span;
        self.closed && (lo - self.lo).abs() <= self.gap() && (hi - self.hi).abs() <= self.gap()
    }

    /// Whether the spans `within` meet across a closed joint's seam: the first starts at
    /// the joint's start and the last ends at its end, the same station. Those two are one
    /// piece of the bead, with no end there; apart, each would end on the same section, as
    /// two spans meeting inside the joint would ([`BeadRun::new`] makes those one).
    fn meets_across_seam(&self, within: &[[f64; 2]]) -> bool {
        match (within.first(), within.last()) {
            (Some(&[from, _]), Some(&[_, to])) => {
                self.closed
                    && within.len() > 1
                    && (from - self.lo).abs() <= self.gap()
                    && (to - self.hi).abs() <= self.gap()
            }
            _ => false,
        }
    }

    /// Span `j`'s end shapes: `plan`'s, square where it meets another across the seam
    /// (`across`) and where it reaches a joint end joined at a corner (the pin's
    /// `FootBlend::span_shapes`). The build, the toes' laws and the ends' fit all read them
    /// here, so they agree.
    fn shapes(&self, plan: &Plan, j: usize, across: bool) -> [BeadEnd; 2] {
        let [start, end] = plan.ends;
        let [square_start, square_end] = plan.square;
        let Some(&[from, to]) = plan.within.get(j) else {
            return plan.ends;
        };
        let gap = self.gap();
        [
            if (across && j == 0) || (square_start && (from - self.lo).abs() <= gap) {
                BeadEnd::Square
            } else {
                start
            },
            if (across && j + 1 == plan.within.len()) || (square_end && (to - self.hi).abs() <= gap)
            {
                BeadEnd::Square
            } else {
                end
            },
        ]
    }

    /// How high the whole section at `t` stands from the root (along the direction to the
    /// chord's middle) and how far it reaches from it, closed form: the chord's most at a
    /// toe; the arc's at its ends or where its angle's sine and cosine peak ([`arc_max`]).
    /// The station is searched, not proved: it sets a zone's length, not a bound.
    fn section_size(
        &self,
        t: f64,
        sagitta: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(f64, f64), BeadError> {
        let s = self.station(t, LegLaw::whole(self.legs()), None, None, budget, cx)?;
        let [a, b] = s.feet;
        let mid = a + (b - a) * 0.5;
        let up = (mid - s.root)
            .normalized()
            .ok_or(BeadError::Defect(BeadDefect::Station))?
            .as_vec();
        if sagitta == 0.0 {
            let height = (a - s.root).dot(up).max((b - s.root).dot(up));
            let reach = a.distance(s.root).max(b.distance(s.root));
            return Ok((height.max(0.0), reach));
        }
        let arc = BeadArc::new(a, b, s.tangent, mid - s.root, sagitta)
            .ok_or(BeadError::Defect(BeadDefect::Net))?;
        let (c, r) = (arc.centre - s.root, arc.radius);
        let height = c.dot(up) + r * arc_max(arc.x.dot(up), arc.y.dot(up), arc.turn);
        let reach = c.dot(c) + r * r + 2.0 * r * arc_max(c.dot(arc.x), c.dot(arc.y), arc.turn);
        Ok((height.max(0.0), reach.max(0.0).sqrt()))
    }

    /// An open span's pieces in order: a shaped end's zone at each end that has one (its
    /// length by arc length: the section's height at that end for a taper, its reach for a
    /// round, at the sagitta `sagitta`), and the rest between (the pin's `span_segments`).
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::SpanShort`] where the two zones are longer than the span; those of
    /// the end sections' stations.
    fn span_segments(
        &self,
        sagitta: f64,
        span: [f64; 2],
        shapes: [BeadEnd; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Piece>, BeadError> {
        let [lo, hi] = span;
        if shapes == [BeadEnd::Square; 2] {
            return Ok(vec![Piece {
                a: lo,
                b: hi,
                ramp: None,
            }]);
        }
        budget.charge(1)?;
        let length = run::length(self.curve, &self.breaks, lo, hi);
        let [start, end] = shapes;
        let mut zones = [0.0_f64; 2];
        for (z, (t, shape)) in zones.iter_mut().zip([(lo, start), (hi, end)]) {
            if shape != BeadEnd::Square {
                let (height, reach) = self.section_size(t, sagitta, budget, cx)?;
                *z = if shape == BeadEnd::Taper {
                    height
                } else {
                    reach
                };
            }
        }
        let [zs, ze] = zones;
        if zs + ze > length * (1.0 + 1e-12) {
            return Err(BeadError::Refused(BeadRefusal::SpanShort {
                length: Length::from_mm(length),
                needs: Length::from_mm(zs + ze),
            }));
        }
        let at = |d: f64| run::at_length(self.curve, &self.breaks, lo, hi, d, length);
        let (m0, m1) = (at(zs), at(length - ze));
        let mut out = Vec::with_capacity(3);
        if start != BeadEnd::Square {
            out.push(Piece {
                a: lo,
                b: m0,
                ramp: Some(Ramp {
                    full: m0,
                    tip: lo,
                    shape: start,
                }),
            });
        }
        if m1 - m0 > 1e-9 * (hi - lo) {
            out.push(Piece {
                a: m0,
                b: m1,
                ramp: None,
            });
        }
        if end != BeadEnd::Square {
            out.push(Piece {
                a: m1,
                b: hi,
                ramp: Some(Ramp {
                    full: m1,
                    tip: hi,
                    shape: end,
                }),
            });
        }
        Ok(out)
    }

    /// The shaped ends' zones of `plan` with the whole legs, flat: a flat section's zone is
    /// the shortest of any sagitta (a concave arc leaves the most at the toes, a convex one
    /// raises it), so its share at each station the largest. A span whose zones are not
    /// made (too short for them, or a station refused) is left out: the build refuses it.
    fn toe_laws(
        &self,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Piece>, BeadError> {
        if plan.ends == [BeadEnd::Square; 2] {
            return Ok(Vec::new());
        }
        let across = self.meets_across_seam(&plan.within);
        let mut laws = Vec::new();
        for (j, &span) in plan.within.iter().enumerate() {
            if self.is_ring(span) {
                continue;
            }
            match self.span_segments(0.0, span, self.shapes(plan, j, across), budget, cx) {
                Ok(pieces) => laws.extend(pieces.into_iter().filter(|p| p.ramp.is_some())),
                Err(BeadError::Refused(_) | BeadError::Unsupported(_)) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(laws)
    }

    /// Whether every span of `plan` is long enough for its shaped ends at the sagitta
    /// `sagitta` (the pin's `ends_fit`, #23931): a zone depends on the sagitta, so a fit
    /// is checked before it is named ([`Self::ends_at_fit`]).
    fn ends_fit(
        &self,
        sagitta: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        if plan.ends == [BeadEnd::Square; 2] {
            return Ok(());
        }
        let across = self.meets_across_seam(&plan.within);
        for (j, &span) in plan.within.iter().enumerate() {
            if !self.is_ring(span) {
                self.span_segments(sagitta, span, self.shapes(plan, j, across), budget, cx)?;
            }
        }
        Ok(())
    }

    /// `refused`, unless it names a sagitta's fit at which a span is too short for its
    /// shaped ends: then that refusal, so a fit is named only where its retry builds (the
    /// pin's `ends_at_sagitta_fit`).
    fn ends_at_fit(
        &self,
        refused: BeadError,
        sagitta: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> BeadError {
        if plan.ends == [BeadEnd::Square; 2] {
            return refused;
        }
        let BeadError::Refused(BeadRefusal::BeadCutsFace { fit, .. }) = refused else {
            return refused;
        };
        match self.ends_fit(fit.mm().copysign(sagitta), plan, budget, cx) {
            Ok(()) => refused,
            Err(short) => short,
        }
    }

    /// The station at a tip `t`: the root, both toes on it, its parameters on each support
    /// (near `near`'s).
    fn tip_station(
        &self,
        t: f64,
        near: Option<&Station>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Station, BeadError> {
        let (root, tangent) = self
            .root_at(t)
            .ok_or(BeadError::Defect(BeadDefect::Station))?;
        let mut root_uv = [Point2::new(0.0, 0.0); 2];
        for (i, (s, uv)) in self.supports.iter().zip(&mut root_uv).enumerate() {
            let guess = near.and_then(|n| n.root_uv.get(i).copied());
            *uv = dropped(s.surface, root, guess, budget, cx)?
                .ok_or(BeadError::Defect(BeadDefect::Station))?;
        }
        Ok(Station {
            root,
            tangent,
            feet: [root; 2],
            uv: root_uv,
            root_uv,
        })
    }

    /// Refuses the arc of a shrunk section at `s` (its sagitta `h`) past the station's
    /// bound: the full section's check does not bound it, the toes' angles changing with
    /// the legs. Not read on a line between two planes, whose scaled section is the full
    /// one's shrunk about the root (the pin's `ramp_sagitta`).
    fn ramp_sagitta(&self, s: &Station, h: f64) -> Result<(), BeadError> {
        if h == 0.0 || self.straight() {
            return Ok(());
        }
        if h.abs() >= self.station_bound(s, h)? {
            return Err(BeadError::Refused(BeadRefusal::EndCutsFace { at: s.root }));
        }
        Ok(())
    }

    /// The stations the sagitta and the toes are checked at: at least [`CHECK_STATIONS`]
    /// over the joint and 4 between each two breaks; for spans (`within`, not the whole
    /// joint), only those inside them, and their ends, as the bead covers no more.
    fn check_stations(&self, within: &[[f64; 2]]) -> Vec<f64> {
        let spans = self.breaks.len().saturating_sub(1).max(1);
        let per = CHECK_STATIONS.div_ceil(spans).max(4);
        let mut ts = Vec::with_capacity(spans * per + 1);
        for pair in self.breaks.windows(2) {
            let &[lo, hi] = pair else { continue };
            ts.extend((0..per).map(|i| lo + (hi - lo) * i as f64 / per as f64));
        }
        ts.extend(self.breaks.last().copied());
        if within != [[self.lo, self.hi]] {
            ts.extend(within.iter().flatten().copied());
            ts.retain(|t| within.iter().any(|&[a, b]| (a..=b).contains(t)));
            ts.sort_by(f64::total_cmp);
            ts.dedup();
        }
        ts
    }

    /// At the check stations: each toe on its face (refused only where it is outside the
    /// face's trim at every period shift), and for an arc read here (`read`), the supports'
    /// proof of the arc ([`Self::arc_unproved`]) and the least bound on the sagitta
    /// ([`Self::station_bound`]). In a shaped end's zone ([`Self::toe_laws`]) the toes are
    /// read at the legs its law gives there, a station with a leg at or below the
    /// resolution's zone skipped (its toe is at the root), and the bound at the whole legs;
    /// a station not made there is skipped, the build refuses it (the pin's
    /// `toes_on_faces` and `sagitta_fit`); on a joint between faces it is refused here. On a
    /// joint between faces, then each toe's strip over the whole joint
    /// ([`Self::strips_on_faces`]). Last, a flat face is proved clear of the supports
    /// ([`Self::chord_clears`]).
    fn check(
        &self,
        sagitta: f64,
        plan: &Plan,
        read: bool,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let legs = self.legs();
        let laws = self.toe_laws(plan, budget, cx)?;
        let zone = cx.doc.resolution().zone().mm();
        let bound = read && sagitta != 0.0;
        let mut least = f64::INFINITY;
        // a flat face, read where the planar bead's section is not the bead's
        let flat = read && sagitta == 0.0 && self.chord_read();
        let mut chord = clear::Chord::Clear;
        let mut near: Option<Station> = None;
        for t in self.check_stations(&plan.within) {
            cx.stop.check()?;
            if let Some(ramp) = law_at(&laws, t) {
                let share = ramp.share(t);
                let scaled = legs.map(|z| z * share);
                if scaled.iter().all(|&z| z > zone) {
                    match self.try_station(t, scaled, near.as_ref(), None, budget, cx)? {
                        Ok(s) => {
                            self.toes_on_faces(&s, scaled, plan, budget, cx)?;
                            // (nothing else reads the chord here: open stays open)
                            if flat && !matches!(chord, clear::Chord::Cuts(..)) {
                                match self.chord_at(&s, zone, budget, cx)? {
                                    clear::Chord::Clear => {}
                                    other => chord = other,
                                }
                            }
                            near = Some(s);
                        }
                        // a joint between faces: a station with no toe is refused here, not
                        // left to the build, its size searched at the weld's legs (the pin's
                        // `toes_held` on two bodies)
                        Err((i, miss)) if self.edge.is_none() => {
                            let law = LegLaw {
                                legs,
                                ramp: Some(ramp),
                            };
                            let no_toe = matches!(miss, Miss::NoToe);
                            let refused = self.refusal(t, i, law, miss, budget, cx)?;
                            let refused = self.no_toe_chord(i, flat, refused, plan, budget, cx)?;
                            return Err(self.no_toe_room(i, no_toe, refused, plan, budget, cx)?);
                        }
                        Err(_) => {}
                    }
                }
                if bound
                    && let Ok(s) = self.try_station(t, legs, near.as_ref(), None, budget, cx)?
                {
                    least = least.min(self.arc_bound(&s, sagitta)?);
                    near = Some(s);
                }
                continue;
            }
            let s = match self.try_station(t, legs, near.as_ref(), None, budget, cx)? {
                Ok(s) => s,
                Err((i, miss)) => {
                    let no_toe = matches!(miss, Miss::NoToe);
                    let refused = self.refusal(t, i, LegLaw::whole(legs), miss, budget, cx)?;
                    let refused = self.no_toe_chord(i, flat, refused, plan, budget, cx)?;
                    return Err(self.no_toe_room(i, no_toe, refused, plan, budget, cx)?);
                }
            };
            self.toes_on_faces(&s, legs, plan, budget, cx)?;
            if flat
                && !matches!(chord, clear::Chord::Cuts(..))
                && let cuts @ clear::Chord::Cuts(..) = self.chord_at(&s, zone, budget, cx)?
            {
                chord = cuts;
            }
            if bound {
                least = least.min(self.arc_bound(&s, sagitta)?);
            }
            near = Some(s);
        }
        self.strips_on_faces(plan, budget, cx)?;
        self.toes_go_on(sagitta, &plan.within, budget, cx)?;
        if flat {
            self.chord_clears(chord, plan, &laws, budget, cx)?;
        }
        if bound && sagitta > 0.0 {
            self.toe_normals_clear(legs, plan, budget, cx)?;
        }
        if bound && !self.straight() {
            return self.sagitta_within(sagitta, plan, least, budget, cx);
        }
        if bound && sagitta.abs() >= least {
            let fit = if least > 0.0 { least.next_down() } else { 0.0 };
            return Err(BeadError::Refused(BeadRefusal::BeadCutsFace {
                asked: Length::from_mm(sagitta.abs()),
                fit: Length::from_mm(fit),
            }));
        }
        Ok(())
    }

    /// Refuses a sagitta above the one that fits over the spans of `plan` (the pin's
    /// `sagitta_within` and `sagitta_bound` off a straight joint between planes): the float
    /// below the least of the lower ends [`Self::bound_over`] encloses over each span, the
    /// bound at the check stations, `upper`, the one it closes on. A span where no lower end
    /// above 0 is enclosed is refused as not certified, its feet's proof's own refusal first.
    /// The fit is the least over all the spans (the pin's `sagitta_that_fits`), named once
    /// the feet are proved over each.
    fn sagitta_within(
        &self,
        sagitta: f64,
        plan: &Plan,
        upper: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let legs = self.legs();
        let mut fit = f64::INFINITY;
        for &span in &plan.within {
            match self.bound_over(legs, sagitta, span, upper, budget, cx)? {
                Ok((lower, _)) if lower > 0.0 => {
                    fit = fit.min(scx_num::interval::round_down(lower).max(0.0));
                }
                _ => {
                    let [a, b] = span;
                    let proof = self.prove_law(LegLaw::whole(legs), a, b, budget, cx)?;
                    return Err(BeadError::Unsupported(BeadUnsupported::NotCertified {
                        halvings: bound::BOUND_HALVINGS,
                        stations: proof.stations,
                    }));
                }
            }
        }
        if sagitta.abs() > fit {
            // the size is named only once the feet are proved over the spans, as the build
            // proves them: a size it could not build is not a fit (the pin's
            // `sagitta_that_fits` and `sagitta_within`, `prove_within`)
            for &[a, b] in &plan.within {
                self.prove_law(LegLaw::whole(legs), a, b, budget, cx)?;
            }
            return Err(BeadError::Refused(BeadRefusal::BeadCutsFace {
                asked: Length::from_mm(sagitta.abs()),
                fit: Length::from_mm(fit),
            }));
        }
        Ok(())
    }

    /// Refuses a toe of `s` (at the legs `legs`) outside its face, naming the largest leg on
    /// that side whose toes hold over `plan` ([`Joint::room`]).
    fn toes_on_faces(
        &self,
        s: &Station,
        legs: [f64; 2],
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        for (i, sup) in self.supports.iter().enumerate() {
            let (Some(&uv), Some(&at), Some(&leg)) = (s.uv.get(i), s.feet.get(i), legs.get(i))
            else {
                continue;
            };
            if !self.excused(at, legs) && Self::toe_outside(sup, uv, at, budget, cx)? {
                return Err(self.toe_off(i, leg, at, plan, budget, cx)?);
            }
        }
        Ok(())
    }

    /// On a joint between faces, `refused` (side `i`'s refusal at a check station, whose
    /// foot's solve itself found no toe where `no_toe`) with the leg it names searched on the
    /// faces too: from the leg its feet are found at down, the largest leg whose toes stay on
    /// the face and whose strip holds ([`Joint::room_from`]), so the leg named is one a retry
    /// passes (the pin's `toes_held` on two bodies, #25512). A "no toe" decided from a solve
    /// that did not settle, a refusal naming no leg, and any refusal on a joint along an
    /// edge are as they are.
    ///
    /// # Errors
    ///
    /// Those of [`Joint::room_from`].
    fn no_toe_room(
        &self,
        i: usize,
        no_toe: bool,
        refused: BeadError,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        if self.edge.is_some() || !no_toe {
            return Ok(refused);
        }
        let BeadError::Refused(BeadRefusal::NoToe {
            face,
            leg,
            at,
            fit: Some(fit),
        }) = refused
        else {
            return Ok(refused);
        };
        if fit.mm() <= 0.0 {
            return Ok(refused);
        }
        let lo = self.room_from(i, fit.mm(), plan, budget, cx)?;
        Ok(BeadError::Refused(BeadRefusal::NoToe {
            face,
            leg,
            at,
            fit: (lo > 0.0).then(|| Length::from_mm(lo)),
        }))
    }

    /// The refusal of a toe of support `i` at the leg `leg` off its face at `at`, naming the
    /// largest leg on that side whose toes hold over `plan` ([`Joint::room`]).
    fn toe_off(
        &self,
        i: usize,
        leg: f64,
        at: Point3,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        let face = self
            .supports
            .get(i)
            .ok_or(BeadError::Defect(BeadDefect::Station))?
            .face;
        let room = Length::from_mm(self.room(i, plan, budget, cx)?);
        Ok(BeadError::Refused(BeadRefusal::ToeOffFace {
            face,
            leg: Length::from_mm(leg),
            at,
            room,
        }))
    }

    /// On a joint between faces, once the toes at the check stations hold: each support's
    /// strip from the root to the toe proved on its face over the bead's spans at the full
    /// legs ([`Joint::strip_off_face`], the pin's `toes_on_bodies`), whatever the shaped ends
    /// (stricter than needed there, never looser, as the pin's). Nothing on a joint along an
    /// edge.
    fn strips_on_faces(
        &self,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        if self.edge.is_some() {
            return Ok(());
        }
        for (i, sup) in self.supports.iter().enumerate() {
            match self.strip_off_face(i, &plan.within, Rims::NotHoles, budget, cx)? {
                Strip::Held => {}
                Strip::Off(at) => return Err(self.toe_off(i, sup.leg, at, plan, budget, cx)?),
                Strip::Unproved(at) => return Err(self.strip_not_proved(i, at)),
            }
        }
        Ok(())
    }

    /// Which toes' strips lie over a hole of their face (the pin's `FootBlend::over_holes`,
    /// #29090): for each support, the strip from the root to its toe at its leg over the
    /// spans `within`, proved against the rims of its face's holes and of the holes of the
    /// faces its toe runs on onto past a split ([`Joint::strip_off_face`] with
    /// [`Rims::HolesOnly`]) only. `true` where a hole's rim lies in it, or the proof does not
    /// finish (so the weld tells of a hole it may be built over); a support whose faces have
    /// no hole is `false` at once. A hole that cuts the joint is a gap, not a hole under the
    /// toe: the joint stops at it, and its rim meets the strip only within the margin at the
    /// joint's end, which the proof clears.
    ///
    /// # Errors
    ///
    /// Those of [`Joint::strip_off_face`] and of the holes' reading.
    fn strips_over_holes(
        &self,
        within: &[[f64; 2]],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<[bool; 2], BeadError> {
        let mut over = [false; 2];
        for (i, (sup, slot)) in self.supports.iter().zip(&mut over).enumerate() {
            let own = Self::holes_of(sup, budget, cx)?;
            let onward = Self::onward_of(sup, budget, cx)?;
            if own.is_empty() && onward.iter().all(|(_, h)| h.is_empty()) {
                continue;
            }
            *slot = !matches!(
                self.strip_off_face(i, within, Rims::HolesOnly, budget, cx)?,
                Strip::Held
            );
        }
        Ok(over)
    }

    /// Refuses a convex arc where another face of the joint's part stands over the bead
    /// beyond a toe (the pin's `toe_normals_clear`): what the supports' own surfaces do not
    /// answer ([`Self::arc_unproved`]). Below the overhang bound the arc lies on the root's
    /// side of each toe's normal in the station's plane, and on the bead's side of each
    /// support's tangent there, so a face reaches it only across one of the toes' normals,
    /// between the toe and where the two normals meet (no farther than the chord, and the
    /// chord where they do not meet on the bead's side). At the check stations (sampled, as
    /// the toes on their faces are; a station not made is skipped, the build refuses it)
    /// each of those two segments is cast as a ray at the part ([`scx_bodyq::pick`]): the
    /// first face it meets past the toe, farther than the resolution's zone and not the
    /// support it starts on, must be the other support or lie beyond the segment. Nothing
    /// is read on a straight joint between two planes (the planar bead's) or a joint between
    /// two parts (as the pin's beads between two bodies).
    fn toe_normals_clear(
        &self,
        legs: [f64; 2],
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let [s1, s2] = &self.supports;
        let planar = matches!(self.curve, Curve::Line(_))
            && matches!(s1.surface, Surface::Plane(_))
            && matches!(s2.surface, Surface::Plane(_));
        if self.edge.is_none() || planar || !core::ptr::eq(s1.body, s2.body) {
            return Ok(());
        }
        let body = s1.body;
        let past = cx.doc.resolution().zone().mm();
        let station = || BeadError::Defect(BeadDefect::Station);
        let mut near: Option<Station> = None;
        for t in self.check_stations(&plan.within) {
            cx.stop.check()?;
            let Ok(s) = self.try_station(t, legs, near.as_ref(), None, budget, cx)? else {
                continue;
            };
            let [a, b] = s.feet;
            let chord = (b - a).length();
            let along = s.tangent.normalized().ok_or_else(station)?.as_vec();
            // each toe's normal in the station's plane, towards the side the other toe is on
            let mut normals = [along; 2];
            for (((m, sup), (&uv, &foot)), other) in normals
                .iter_mut()
                .zip(&self.supports)
                .zip(s.uv.iter().zip(&s.feet))
                .zip([b, a])
            {
                let n = normal_at(sup.surface, uv).ok_or_else(station)?;
                let mut unit = (n - along * n.dot(along))
                    .normalized()
                    .ok_or_else(station)?
                    .as_vec();
                if unit.dot(other - foot) < 0.0 {
                    unit = -unit;
                }
                *m = unit;
            }
            let [m1, m2] = normals;
            // where the two normals meet, a + s1 m1 = b + s2 m2: each segment's length
            let (across, turn) = (b - a, m1.cross(m2).dot(along));
            let reach = |product: Vec3| {
                let to_meet = product.dot(along) / turn;
                if to_meet.is_finite() && to_meet > 0.0 {
                    to_meet.min(chord)
                } else {
                    chord
                }
            };
            let segments = [
                (a, m1, reach(across.cross(m2)), s1.face, s2.face),
                (b, m2, reach(across.cross(m1)), s2.face, s1.face),
            ];
            near = Some(s);
            for (toe, normal, length, own, other) in segments {
                let hits = scx_bodyq::pick(
                    body,
                    toe,
                    normal,
                    EntityKind::Face,
                    Length::ZERO,
                    budget,
                    cx.stop,
                )
                .map_err(|e| match e {
                    BodyqError::Unsupported(cause) => {
                        BeadError::Unsupported(BeadUnsupported::FaceBeyondToeUnread { cause })
                    }
                    BodyqError::Exhausted { limit } => BeadError::Exhausted(Exhausted { limit }),
                    BodyqError::Cancelled => BeadError::Stopped,
                    // the ray is made from a station's toe and its unit normal
                    _ => station(),
                })?;
                let face_of = |h: &scx_bodyq::RayPicked| match h.entity {
                    Entity::Face(f) => Some(f),
                    _ => None,
                };
                // the faces met where the bead is kept: a face where it is cut afterwards is
                // passed over, and the next face along the ray still counts
                let mut met = hits.iter().filter(|h| {
                    h.depth > past
                        && face_of(h).is_some_and(|f| f != own)
                        && !self.excused(h.at, legs)
                });
                let Some(first) = met.next() else {
                    continue;
                };
                // (an edge or a vertex is a hit of each face there, at one depth)
                let at_support = face_of(first) == Some(other)
                    || met
                        .take_while(|h| h.depth <= first.depth + past)
                        .any(|h| face_of(h) == Some(other));
                if first.depth > length || at_support {
                    continue;
                }
                let Some(face) = face_of(first) else {
                    continue;
                };
                return Err(BeadError::Unsupported(BeadUnsupported::FaceBeyondToe {
                    face,
                    at: first.at,
                }));
            }
        }
        Ok(())
    }

    /// The bound on the sagitta at `s`, an arc on supports that do not prove it refused.
    fn arc_bound(&self, s: &Station, sagitta: f64) -> Result<f64, BeadError> {
        let unproved = self.arc_unproved(s);
        if let Some(face) = unproved.and_then(|i| self.supports.get(i)).map(|s| s.face) {
            return Err(BeadError::Unsupported(BeadUnsupported::ArcOnSupport {
                face,
            }));
        }
        self.station_bound(s, sagitta)
    }

    /// Whether the toe `p` of a bead of `legs` lies in one of the joint's cut blocks: it
    /// counts as on its face, as the cut removes it (the pin's excused toes).
    fn excused(&self, p: Point3, legs: [f64; 2]) -> bool {
        let slack = crate::corner::slack(legs);
        self.cuts.iter().any(|c| c.holds(p, slack))
    }

    /// The joint's end at its start (`at_start`) or its end as a corner reads it at the
    /// sagitta `sagitta` (the pin's `CornerEnd` and `end_section`): its station's feet by
    /// a search, not a proof's pieces.
    fn end_reading(
        &self,
        at_start: bool,
        sagitta: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<EndReading, BeadError> {
        let t = if at_start { self.lo } else { self.hi };
        let (rows, s) = self.section_rows(
            t,
            LegLaw::whole(self.legs()),
            sagitta,
            None,
            None,
            budget,
            cx,
        )?;
        let mut root_normals = [Vec3::new(0.0, 0.0, 0.0); 2];
        for ((n, sup), &uv) in root_normals.iter_mut().zip(&self.supports).zip(&s.root_uv) {
            *n = normal_at(sup.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
        }
        // perf: a NURBS support's face is read for a plane once per corner end (the
        // certificate's work); a plane is flat as it is, any other kind is not
        let mut flat = [false; 2];
        for (f, sup) in flat.iter_mut().zip(&self.supports) {
            *f = flat_within_fit(sup, budget, cx)?;
        }
        Ok(EndReading {
            root: s.root,
            away: if at_start { s.tangent } else { -s.tangent },
            feet: s.feet,
            root_normals,
            faces: self.supports.each_ref().map(|s| s.face),
            planar: self
                .supports
                .each_ref()
                .map(|s| matches!(s.surface, Surface::Plane(_))),
            flat,
            rods: self.supports.each_ref().map(|s| Rod::of(s.surface)),
            length: run::length(self.curve, &self.breaks, self.lo, self.hi),
            rows,
        })
    }

    /// Whether the toe `at` (at `uv` on `sup`'s surface) is off `sup`'s face: outside it at
    /// every whole-period shift ([`Self::toe_off_face`]) and not within coincidence of one
    /// of its edges, its boundary included as the pin's `face_holds` classifies at the zone,
    /// and off every face it runs on onto past a split of it ([`Self::onward_of`], their
    /// holes left out). A toe at a corner's end lies on the neighbouring wall's foot, the
    /// face's edge, which the uv test alone may read a rounding error outside. The edges are
    /// read only for a toe the uv test puts outside. A toe over a hole of the face
    /// ([`Self::holes_of`]) is on it (the pin's station toes, `face_holds_except`, #29090).
    pub(super) fn toe_outside(
        sup: &Support<'_>,
        uv: Point2,
        at: Point3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        if !Self::toe_off_face(sup, uv) {
            return Ok(false);
        }
        let holes = Self::holes_of(sup, budget, cx)?;
        if crate::onward::on_face_over_holes(sup.body, sup.face, holes, at, budget, cx.stop)? {
            return Ok(false);
        }
        let onward = Self::onward_of(sup, budget, cx)?;
        Ok(!crate::onward::held_on_any(
            sup.body, onward, at, budget, cx.stop,
        )?)
    }

    /// Whether the toe `at` (at `uv` on `sup`'s surface) is off `sup`'s face
    /// ([`Self::toe_off_face`]; over one of its holes is on it, [`Self::holes_of`], #29090)
    /// and off every face it runs on onto past a split of it ([`Self::onward_of`], the pin's
    /// `on_face` with `held_on_any`, #27211).
    pub(super) fn toe_off_any(
        sup: &Support<'_>,
        uv: Point2,
        at: Point3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        if !Self::toe_off_face(sup, uv) {
            return Ok(false);
        }
        let holes = Self::holes_of(sup, budget, cx)?;
        if !holes.is_empty()
            && scx_bodyq::face_contains_except(sup.body, sup.face, at, holes, budget, cx.stop)
                .map_err(crate::onward::of_bodyq)?
        {
            return Ok(false);
        }
        let onward = Self::onward_of(sup, budget, cx)?;
        Ok(!crate::onward::held_on_any(
            sup.body, onward, at, budget, cx.stop,
        )?)
    }

    /// The faces a toe on `sup`'s face runs on onto past a split of it ([`crate::onward`]),
    /// each with its holes ([`crate::onward::with_holes`]), read once per support (the pin's
    /// `FootBlend::onward` and `with_holes`, found the first time a toe is off its face).
    ///
    /// # Errors
    ///
    /// Those of [`crate::onward::onward`] and [`crate::onward::with_holes`].
    pub(super) fn onward_of<'s>(
        sup: &'s Support<'_>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<&'s [(FaceId, Vec<usize>)], BeadError> {
        if let Some(found) = sup.onward.get() {
            return Ok(found);
        }
        let faces = crate::onward::onward(sup.body, sup.face, budget, cx.stop)?;
        let found = crate::onward::with_holes(sup.body, &faces, budget, cx.stop)?;
        Ok(sup.onward.get_or_init(|| found))
    }

    /// The holes of `sup`'s face ([`crate::onward::hole_loops`], #29090), read once per
    /// support, the first time a toe is off its face or its strip is proved.
    ///
    /// # Errors
    ///
    /// Those of [`crate::onward::hole_loops`].
    pub(super) fn holes_of<'s>(
        sup: &'s Support<'_>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<&'s [usize], BeadError> {
        if let Some(found) = sup.holes.get() {
            return Ok(found);
        }
        let found = crate::onward::hole_loops(sup.body, sup.face, budget, cx.stop)?;
        Ok(sup.holes.get_or_init(|| found))
    }

    /// Whether the toe at `uv` lies outside `sup`'s face at every whole-period shift of a
    /// periodic surface's parameters.
    fn toe_off_face(sup: &Support<'_>, uv: Point2) -> bool {
        let Some(face) = sup.body.face(sup.face) else {
            return false;
        };
        let shifts = |d: &ParamDomain| match d {
            ParamDomain::Periodic { period, .. } => [-*period, 0.0, *period],
            _ => [0.0; 3],
        };
        let (su, sv) = (shifts(&sup.domain.u), shifts(&sup.domain.v));
        !su.iter().any(|&du| {
            sv.iter().any(|&dv| {
                face.contains_uv(Point2::new(uv.x + du, uv.y + dv)) != Some(UvSide::Outside)
            })
        })
    }

    /// The open bound on `|sagitta|` at the station `s`: with `c` the chord and `β_i` the
    /// angle at toe `i` between the chord and the face's direction back toward the joint in
    /// the station's plane, concave `(c / 2) tan(min β / 2)`; convex the overhang bound
    /// `(c / 2) tan((π / 2 - max β) / 2)`, 0 where a toe is square or obtuse.
    fn station_bound(&self, s: &Station, sagitta: f64) -> Result<f64, BeadError> {
        let [a, b] = s.feet;
        let mut toes = [0.0_f64; 2];
        for (i, (toe, other)) in toes.iter_mut().zip([b, a]).enumerate() {
            let (Some(sup), Some(&uv), Some(&foot)) =
                (self.supports.get(i), s.uv.get(i), s.feet.get(i))
            else {
                return Err(BeadError::Defect(BeadDefect::Station));
            };
            let n = normal_at(sup.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
            let mut d = n.cross(s.tangent);
            if d.dot(s.root - foot) < 0.0 {
                d *= -1.0;
            }
            let c = other - foot;
            *toe = fmath::atan2(c.cross(d).length(), c.dot(d));
        }
        let half = 0.5 * b.distance(a);
        let [b1, b2] = toes;
        Ok(if sagitta < 0.0 {
            half * fmath::tan(0.5 * b1.min(b2))
        } else {
            let lean = (core::f64::consts::FRAC_PI_2 - b1.max(b2)).max(0.0);
            half * fmath::tan(0.5 * lean)
        })
    }

    /// The first support on which an arc at `s` is not proved clear of the surface by the
    /// bound at its toe: a plane the other toe does not rise off on the bead's side, or a
    /// surface other than the outside of a cylinder, a cone or a sphere (in the station's
    /// plane their section bounds a convex region, on one side of each of its tangents).
    fn arc_unproved(&self, s: &Station) -> Option<usize> {
        for (i, sup) in self.supports.iter().enumerate() {
            let (Some(&uv), Some(&root_uv), Some(&foot), Some(&other)) = (
                s.uv.get(i),
                s.root_uv.get(i),
                s.feet.get(i),
                s.feet.get(1 - i),
            ) else {
                return Some(i);
            };
            match sup.surface {
                Surface::Plane(_) => {
                    let (Some(across), Some(&across_uv)) =
                        (self.supports.get(1 - i), s.root_uv.get(1 - i))
                    else {
                        return Some(i);
                    };
                    let (Some(n), Some(m)) = (
                        normal_at(sup.surface, uv),
                        normal_at(across.surface, across_uv),
                    ) else {
                        return Some(i);
                    };
                    // the other face's direction from the root, and the other toe, off the
                    // plane on one side (a NaN is not)
                    let rise = n.dot(m.cross(s.tangent) * across.side);
                    let lift = rise * n.dot(other - foot);
                    if lift.is_nan() || lift <= 0.0 {
                        return Some(i);
                    }
                    continue;
                }
                Surface::Cylinder(cylinder) => {
                    if let Some(clear) = self.ruling_clear(s, i, cylinder) {
                        if !clear {
                            return Some(i);
                        }
                        continue;
                    }
                }
                Surface::Cone(_) | Surface::Sphere(_) => {}
                _ => return Some(i),
            }
            let Some(at_root) = normal_at(sup.surface, root_uv) else {
                return Some(i);
            };
            let towards = if at_root.dot(other - s.root) < 0.0 {
                -1.0
            } else {
                1.0
            };
            let j = sup.surface.jet::<2>(uv, [Approach::Above; 2]);
            let (Some(du), Some(dv), Some(duu), Some(dvv)) =
                (j.get(1, 0), j.get(0, 1), j.get(2, 0), j.get(0, 2))
            else {
                return Some(i);
            };
            let Some(n) = du.cross(dv).normalized() else {
                return Some(i);
            };
            let n = n.as_vec() * towards;
            // the normal curvatures along u and along v, towards the bead where positive
            let (ku, kv) = (duu.dot(n) / du.dot(du), dvv.dot(n) / dv.dot(dv));
            let rounding = 1e-9 * ku.abs().max(kv.abs());
            let outside = ku <= rounding && kv <= rounding;
            if !(outside && (other - foot).dot(n) > 0.0) {
                return Some(i);
            }
        }
        None
    }

    /// Whether an arc at the station `s` is clear of support `i`, a cylinder, where the other
    /// support is a plane square to its axis (a bulkhead fitted square in a bent channel, the
    /// pin's B3 SM33, or a blind hole's floor, SM14); `None` where it is not that case, for [`Self::arc_unproved`] to read
    /// as before. The joint is then a circle square to the axis, so every station plane holds
    /// the axis and cuts the cylinder in two rulings. The one through the foot (and the root,
    /// on the same side of the axis) is the section's tangent there, read as a plane's: the
    /// other foot strictly on the side the other face leaves the root on. The other ruling, the
    /// far wall `2R` across, lies beyond the chord: an arc of at most half a circle (the
    /// overhang and concave bounds are under `c / 2`) stays within its chord of the foot, so a
    /// chord under `2R` keeps it short of that wall (the inequalities strict). Beyond the pin,
    /// the station's section is checked radial (its tangent square to the axis and to the
    /// root's radial line), else `None`. The pin's `FootBlend::ruling_clear` (#35311); its
    /// `1e-9` margins are the pin's.
    fn ruling_clear(&self, s: &Station, i: usize, cylinder: &Cylinder) -> Option<bool> {
        let (side, across) = (self.supports.get(i)?, self.supports.get(1 - i)?);
        if !matches!(across.surface, Surface::Plane(_)) {
            return None;
        }
        let (uv, across_uv, foot, other) = (
            *s.uv.get(i)?,
            *s.root_uv.get(1 - i)?,
            *s.feet.get(i)?,
            *s.feet.get(1 - i)?,
        );
        let m = normal_at(across.surface, across_uv)?;
        let frame = cylinder.frame();
        let axis = frame.z().as_vec();
        if m.cross(axis).length() > SQUARE_TO_AXIS {
            return None;
        }
        let Some(n) = normal_at(side.surface, uv) else {
            return Some(false);
        };
        let o = frame.origin();
        let radial = |p: Point3| {
            let off = p - o;
            off - axis * off.dot(axis)
        };
        let (at_foot, at_root) = (radial(foot), radial(s.root));
        // the station's plane holds the axis: the joint's tangent square to the axis and to
        // the root's radial line, within the pin's margin; else the read is left unresolved
        // (t2 1221zzPO: an approximate leader's section need not be radial)
        let (t_len, r_len) = (s.tangent.length(), at_root.length());
        let radial_section = s.tangent.dot(axis).abs() <= 1e-9 * t_len
            && s.tangent.dot(at_root).abs() <= 1e-9 * t_len * r_len;
        if !radial_section {
            return None;
        }
        // the foot on the root's ruling, not the far wall's
        let same_ruling = at_foot.dot(at_root) > 0.0;
        // the foot's ruling: the other foot strictly on the bead's side of it (a NaN is not)
        let rise = n.dot(m.cross(s.tangent) * across.side);
        let off_ruling = rise * n.dot(other - foot) > 0.0;
        // the far wall: the chord under the bore's width
        let short = foot.distance(other) < 2.0 * at_foot.length() * (1.0 - 1e-9);
        Some(same_ruling && off_ruling && short)
    }

    /// The station's section rows at the legs the law `law` gives at `t`: the chord's toes,
    /// or the arc's rows.
    #[allow(clippy::too_many_arguments)]
    fn section_rows(
        &self,
        t: f64,
        law: LegLaw,
        sagitta: f64,
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Row, Station), BeadError> {
        let s = self.station(t, law, near, proof, budget, cx)?;
        let [a, b] = s.feet;
        if sagitta == 0.0 {
            return Ok((vec![[a.x, a.y, a.z, 1.0], [b.x, b.y, b.z, 1.0]], s));
        }
        let convex = (a + (b - a) * 0.5) - s.root;
        let arc = BeadArc::new(a, b, s.tangent, convex, sagitta)
            .ok_or(BeadError::Defect(BeadDefect::Net))?;
        Ok((arc.rows(), s))
    }

    /// `a..b` split at the joint's breaks inside it, ends included.
    fn segment_breaks(&self, a: f64, b: f64) -> Vec<f64> {
        let gap = 1e-9 * (b - a);
        let mut breaks = vec![a];
        breaks.extend(
            self.breaks
                .iter()
                .copied()
                .filter(|&x| x > a + gap && x < b - gap),
        );
        breaks.push(b);
        breaks
    }

    /// The crown's net over `[a, b]`, its two sides (the toes' curves) and its bound where it
    /// is certified: stations doubled until the net holds to [`FIT`], each solved from the
    /// segment's proved feet `proof` (none: searched). Where the segment has no shaped end
    /// and its feet's series are enclosed the net is the certified Hermite net through the
    /// stations ([`Joint::chord_net`], [`Joint::arc_net`]), its bound proved; elsewhere it
    /// is interpolated through the rows and checked at the midpoints (sampled). With `ramp`,
    /// `a..b` is a shaped end's zone: the net's parameter is [`Ramp::params`]'s, each
    /// station's legs and sagitta the whole ones times its share there, the tip's section
    /// the root alone, and each arc read against its station's bound
    /// ([`Self::ramp_sagitta`]).
    #[allow(clippy::too_many_arguments)]
    fn segment(
        &self,
        a: f64,
        b: f64,
        sagitta: f64,
        proof: Option<&SegmentProof>,
        ramp: Option<Ramp>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(NurbsSurface<3>, [NurbsCurve<3>; 2], Option<f64>), BeadError> {
        let breaks = self.segment_breaks(a, b);
        let spans = breaks.len().saturating_sub(1).max(1);
        let legs = self.legs();
        // the legs at each station: the weld's times the zone's share there
        let law = LegLaw { legs, ramp };
        let share = |t: f64| ramp.map_or(1.0, |r| r.share(t));
        let station_of = |u: f64| ramp.map_or(u, |r| r.station_of(u));
        let across = if sagitta == 0.0 { 2 } else { 5 };
        // at least four stations, the cubic's least
        let mut count = 3_usize.div_ceil(spans).max(1);
        let mut worst = f64::INFINITY;
        let mut made = 0;
        for _ in 0..REFINEMENTS {
            cx.stop.check()?;
            let us = match ramp {
                Some(r) => r.params((count * spans).max(4)),
                None => spread(&breaks, count),
            };
            made = us.len();
            let mut rows = Vec::with_capacity(us.len());
            let mut tips = Vec::with_capacity(us.len());
            let mut solved: Vec<Station> = Vec::with_capacity(us.len());
            for &u in &us {
                let t = station_of(u);
                let f = share(t);
                if f == 0.0 {
                    let s = self.tip_station(t, solved.last(), budget, cx)?;
                    rows.push(vec![[s.root.x, s.root.y, s.root.z, 1.0]; across]);
                    tips.push(true);
                    solved.push(s);
                    continue;
                }
                let h = sagitta * f;
                let (row, s) = self.section_rows(t, law, h, solved.last(), proof, budget, cx)?;
                if ramp.is_some() {
                    self.ramp_sagitta(&s, h)?;
                }
                rows.push(row);
                tips.push(false);
                solved.push(s);
            }
            if ramp.is_some() {
                weigh_tips(&mut rows, &tips)?;
            }
            // the net certified where the segment has no shaped end (its net parameter is
            // the joint's, its legs and sagitta the weld's) and its feet's series are
            // enclosed; else the net through the rows, sampled. A joint between faces owes
            // more than the net (each toe's strip on its face, the rise's sign: the pin's
            // `toes_on_bodies`, `prove_rise`), so its net stays the sampled one
            let certified = match ramp {
                _ if self.owed != Owed::FootNet => Chord::NotEnclosed,
                Some(_) => Chord::NotEnclosed,
                None if sagitta == 0.0 => self.chord_net(legs, &us, &solved, FIT, budget, cx)?,
                None => self.arc_net(legs, &us, &solved, sagitta, FIT, budget, cx)?,
            };
            match certified {
                Chord::Net(net, feet, bound) => return Ok((net, feet, Some(bound))),
                Chord::Over(bound) => {
                    worst = bound;
                    count *= 2;
                    continue;
                }
                Chord::NotEnclosed => {}
            }
            let (net, feet) = net_through_rows(&us, &rows, sagitta)?;
            let crown = Surface::Nurbs(Arc::new(net));
            worst = 0.0;
            for (j, pair) in us.windows(2).enumerate() {
                let &[lo, hi] = pair else { continue };
                let u = 0.5 * (lo + hi);
                let t = station_of(u);
                let f = share(t);
                if f == 0.0 {
                    continue;
                }
                let h = sagitta * f;
                let (row, s) = self.section_rows(t, law, h, solved.get(j), proof, budget, cx)?;
                if ramp.is_some() {
                    self.ramp_sagitta(&s, h)?;
                }
                let point = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
                let (Some(first), Some(last)) = (row.first(), row.last()) else {
                    continue;
                };
                let middle = if sagitta == 0.0 {
                    point(first).midpoint(point(last))
                } else {
                    row.get(2).map_or_else(|| point(first), point)
                };
                for (v, want) in [(0.0, point(first)), (0.5, middle), (1.0, point(last))] {
                    let got = crown.point(Point2::new(u, v));
                    worst = worst.max(got.distance(want));
                }
            }
            if worst <= FIT {
                let Surface::Nurbs(net) = crown else {
                    return Err(BeadError::Defect(BeadDefect::Net));
                };
                let net = Arc::try_unwrap(net).unwrap_or_else(|a| (*a).clone());
                return Ok((net, feet, None));
            }
            count *= 2;
        }
        Err(BeadError::Unsupported(BeadUnsupported::NetPastCap {
            asked: FIT,
            reached: worst,
            stations: made,
        }))
    }

    /// Support `i`'s rung at the station `full` (at `t`): a line on a plane, else the cubic
    /// through toes at shares of the leg, doubled until it holds to [`FIT`] against the
    /// surface at samples; and whether it was fitted (off the surface between its toes).
    fn rung(
        &self,
        i: usize,
        t: f64,
        full: &Station,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Curve, Extent1d, bool), BeadError> {
        let net = BeadError::Defect(BeadDefect::Net);
        let (Some(sup), Some(&foot)) = (self.supports.get(i), full.feet.get(i)) else {
            return Err(net);
        };
        if matches!(sup.surface, Surface::Plane(_)) {
            let line = Line::through(full.root, foot).map_err(|_| net.clone())?;
            let ivl = Extent1d::new(0.0, 1.0).ok_or_else(|| net.clone())?;
            return Ok((Curve::Line(line), ivl, false));
        }
        let mut count = RUNG_POINTS;
        loop {
            cx.stop.check()?;
            let mut points = vec![full.root];
            for k in 1..=count {
                let share = k as f64 / count as f64;
                let legs = self.legs().map(|z| z * share);
                let s = self.station(t, LegLaw::whole(legs), Some(full), None, budget, cx)?;
                points.push(s.feet.get(i).copied().ok_or_else(|| net.clone())?);
            }
            let mut params = Vec::with_capacity(points.len());
            let mut run = 0.0;
            params.push(run);
            for pair in points.windows(2) {
                let &[p, q] = pair else { continue };
                run += p.distance(q);
                params.push(run);
            }
            let data: Vec<[f64; 3]> = points.iter().map(|p| p.to_array()).collect();
            let curve = interpolate(&data, &params, 3, &End::Point, &End::Point)
                .map_err(|_| net.clone())?
                .into_curve()
                .map_err(|_| net.clone())?;
            let ivl = curve.domain();
            let curve = Curve::Nurbs(Arc::new(curve));
            let samples = 2 * count;
            let mut worst = 0.0_f64;
            let mut near = None;
            for k in 1..samples {
                let p =
                    curve.point(ivl.min() + (ivl.max() - ivl.min()) * k as f64 / samples as f64);
                let uv = dropped(sup.surface, p, near, budget, cx)?.ok_or_else(|| net.clone())?;
                worst = worst.max(p.distance(sup.surface.point(uv)));
                near = Some(uv);
            }
            if worst <= FIT {
                return Ok((curve, ivl, true));
            }
            if count >= RUNG_POINTS_CAP {
                return Err(BeadError::Unsupported(BeadUnsupported::NetPastCap {
                    asked: FIT,
                    reached: worst,
                    stations: count,
                }));
            }
            count *= 2;
        }
    }

    /// The body: each span of `plan` cut into its segments (four for a ring; else a shaped
    /// end's zone at each end that has one and the rest between), each a crown net and two
    /// side faces, capped at each square end of an open span (none where two spans meet
    /// across a closed joint's seam). A zone ends in a tip, the root alone: its crown
    /// closes there on a collapsed edge, its side faces have no rung.
    #[allow(clippy::too_many_lines)]
    fn build(
        &self,
        sagitta: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Bead, BeadError> {
        let net_defect = || BeadError::Defect(BeadDefect::Net);
        let legs = self.legs();
        let across = self.meets_across_seam(&plan.within);
        let last = plan.within.len().saturating_sub(1);
        // the cuts (the joint's parameter, and whether a tip), the segments between and the
        // caps (a cut, and whether the span's end)
        let mut cuts: Vec<(f64, bool)> = Vec::new();
        let mut segs: Vec<Seg> = Vec::new();
        let mut caps: Vec<(usize, bool)> = Vec::new();
        for (j, &span) in plan.within.iter().enumerate() {
            let ring = self.is_ring(span);
            let shapes = self.shapes(plan, j, across);
            let pieces = if ring {
                let [lo, hi] = span;
                let at = |i: usize| lo + (hi - lo) * i as f64 / CLOSED_SEGMENTS as f64;
                (0..CLOSED_SEGMENTS)
                    .map(|i| Piece {
                        a: at(i),
                        b: at(i + 1),
                        ramp: None,
                    })
                    .collect()
            } else {
                self.span_segments(sagitta, span, shapes, budget, cx)?
            };
            let first = cuts.len();
            let start = pieces.first().ok_or_else(net_defect)?;
            cuts.push((start.a, start.tip(false)));
            for (k, p) in pieces.iter().enumerate() {
                let near = cuts.len() - 1;
                let far = if k + 1 < pieces.len() {
                    cuts.push((p.b, p.tip(true)));
                    cuts.len() - 1
                } else if ring {
                    first
                } else if across && j == last {
                    0
                } else {
                    cuts.push((p.b, p.tip(true)));
                    cuts.len() - 1
                };
                segs.push(Seg {
                    piece: *p,
                    near,
                    far,
                    proof: None,
                });
            }
            if !ring {
                let end = segs.last().map_or(first, |s| s.far);
                let capped = [!(across && j == 0), !(across && j == last)];
                for ((cut, at_end), (&c, &shape)) in [(first, false), (end, true)]
                    .into_iter()
                    .zip(capped.iter().zip(&shapes))
                {
                    if c && shape == BeadEnd::Square {
                        caps.push((cut, at_end));
                    }
                }
            }
        }
        let ramped = if segs.iter().any(|s| s.piece.ramp.is_some()) {
            Some(built(Owed::FootRamp)?)
        } else {
            None
        };
        let built = built(self.owed)?;
        // the feet proved over each segment first, a shaped end's zone under its leg law
        // (the pin's `prove_law`): every station of it is solved from them, but a zone's
        // nearer its tip than the proof reaches, which are searched
        let mut proofs = Vec::with_capacity(segs.len());
        for seg in &mut segs {
            cx.stop.check()?;
            let law = LegLaw {
                legs: self.legs(),
                ramp: seg.piece.ramp,
            };
            seg.proof = Some(proofs.len());
            proofs.push(self.prove_law(law, seg.piece.a, seg.piece.b, budget, cx)?);
        }
        let proof_of = |seg: &Seg| seg.proof.and_then(|i| proofs.get(i));
        let mut points: Vec<Point3> = Vec::with_capacity(3 * cuts.len());
        let mut collapsed: Vec<usize> = Vec::new();
        let mut edges: Vec<SplineEdge> = Vec::new();
        // per cut: its station, its first point, and its rung and section edges' indices
        // (none at a tip, which has its collapsed edge's index among the collapsed)
        let mut stations: Vec<Station> = Vec::with_capacity(cuts.len());
        let mut bases: Vec<usize> = Vec::with_capacity(cuts.len());
        let mut cut_edges: Vec<Result<[usize; 3], usize>> = Vec::with_capacity(cuts.len());
        let mut near: Option<Station> = None;
        for (c, &(t, tip)) in cuts.iter().enumerate() {
            cx.stop.check()?;
            let base = points.len();
            bases.push(base);
            if tip {
                let s = self.tip_station(t, near.as_ref(), budget, cx)?;
                points.push(s.root);
                cut_edges.push(Err(collapsed.len()));
                collapsed.push(base);
                stations.push(s);
                near = Some(s);
                continue;
            }
            // the cut's feet from the proved segment that starts there, else the one that
            // ends there
            let proof = segs
                .iter()
                .find(|s| s.near == c && s.proof.is_some())
                .or_else(|| segs.iter().find(|s| s.far == c && s.proof.is_some()))
                .and_then(proof_of);
            let s = self.station(t, LegLaw::whole(legs), near.as_ref(), proof, budget, cx)?;
            points.extend([s.root, s.feet[0], s.feet[1]]);
            let mut rungs = [0_usize; 2];
            for (i, r) in rungs.iter_mut().enumerate() {
                let (curve, interval, fitted) = self.rung(i, t, &s, budget, cx)?;
                *r = edges.len();
                edges.push(SplineEdge {
                    curve,
                    interval,
                    ends: [base, base + 1 + i],
                    accuracy: fitted.then(|| Arc::clone(&built)),
                });
            }
            let (curve, interval) = section_edge(&s, sagitta).ok_or_else(net_defect)?;
            let section = edges.len();
            edges.push(SplineEdge {
                curve,
                interval,
                ends: [base + 1, base + 2],
                accuracy: None,
            });
            cut_edges.push(Ok([rungs[0], rungs[1], section]));
            stations.push(s);
            near = Some(s);
        }
        // a cut's point `k` (0 the root, then each toe's): a tip's one point for all
        let p = |cut: usize, k: usize| -> Result<usize, BeadError> {
            let base = bases.get(cut).copied().ok_or_else(net_defect)?;
            Ok(match cut_edges.get(cut) {
                Some(Err(_)) => base,
                _ => base + k,
            })
        };
        // each segment's net, its root's edge and its toes' edges
        let mut made: Vec<(NurbsSurface<3>, usize, [usize; 2], [Extent1d; 2])> =
            Vec::with_capacity(segs.len());
        for seg in &segs {
            let Piece { a, b, ramp } = seg.piece;
            let (net, [foot1, foot2], bound) =
                self.segment(a, b, sagitta, proof_of(seg), ramp, budget, cx)?;
            let root = edges.len();
            edges.push(SplineEdge {
                curve: self.curve.clone(),
                interval: Extent1d::new(a, b).ok_or_else(net_defect)?,
                ends: [p(seg.near, 0)?, p(seg.far, 0)?],
                accuracy: None,
            });
            let proved = bound.map(certified).transpose()?;
            let accuracy = proved
                .as_ref()
                .or_else(|| ramped.as_ref().filter(|_| ramp.is_some()))
                .unwrap_or(&built);
            let mut foot_edges = [0_usize; 2];
            let domains = [foot1.domain(), foot2.domain()];
            for (k, (foot, e)) in [foot1, foot2].into_iter().zip(&mut foot_edges).enumerate() {
                *e = edges.len();
                edges.push(SplineEdge {
                    interval: foot.domain(),
                    curve: Curve::Nurbs(Arc::new(foot)),
                    ends: [p(seg.near, 1 + k)?, p(seg.far, 1 + k)?],
                    accuracy: Some(Arc::clone(accuracy)),
                });
            }
            made.push((net, root, foot_edges, domains));
        }
        let collapsed_edge = |k: usize| edges.len() + k;
        let mut faces: Vec<SplineFace> = Vec::new();
        let mut crowns_at = Vec::with_capacity(segs.len());
        let mut sides_at: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for (seg, (net, root, foot_edges, domains)) in segs.iter().zip(made) {
            let (Some(near_edges), Some(far_edges)) =
                (cut_edges.get(seg.near), cut_edges.get(seg.far))
            else {
                return Err(net_defect());
            };
            let Piece { a, b, ramp } = seg.piece;
            // the crown's loop runs counter-clockwise in (u, v): toe 1's curve at v = 0, the
            // far section (or tip), toe 2's curve back at v = 1, the near section (or tip)
            // back
            let mid = 0.5 * (a + b);
            let crown = Surface::Nurbs(Arc::new(net));
            let (cp, cu, cv) = partials(&crown, Point2::new(mid, 0.5)).ok_or_else(net_defect)?;
            let root_mid = self.curve.point(ramp.map_or(mid, |r| r.station_of(mid)));
            let front = if cu.cross(cv).dot(cp - root_mid) > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let end_of = |e: &Result<[usize; 3], usize>| match *e {
                Ok([_, _, section]) => section,
                Err(k) => collapsed_edge(k),
            };
            let (far_end, near_end) = (end_of(far_edges), end_of(near_edges));
            // in a zone the net closes to the tip: each use there is stated, an iso line
            let mut pcurves = Vec::new();
            if ramp.is_some() {
                let line = |o: (f64, f64), d: (f64, f64)| {
                    Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1))
                        .map(Curve2::Line)
                        .map_err(|_| net_defect())
                };
                let [d1, d2] = domains;
                pcurves.push(SplinePcurve {
                    edge: foot_edges[0],
                    sense: Sense::Forward,
                    pcurve: line((0.0, 0.0), (1.0, 0.0))?,
                    interval: d1,
                });
                pcurves.push(SplinePcurve {
                    edge: foot_edges[1],
                    sense: Sense::Reversed,
                    pcurve: line((0.0, 1.0), (1.0, 0.0))?,
                    interval: d2,
                });
                let unit = Extent1d::new(0.0, 1.0).ok_or_else(net_defect)?;
                for (e, u, sense) in [
                    (far_edges, b, Sense::Forward),
                    (near_edges, a, Sense::Reversed),
                ] {
                    if let Err(k) = *e {
                        pcurves.push(SplinePcurve {
                            edge: collapsed_edge(k),
                            sense,
                            pcurve: line((u, 0.0), (0.0, 1.0))?,
                            interval: unit,
                        });
                    }
                }
            }
            crowns_at.push(faces.len());
            faces.push(SplineFace {
                pcurves,
                surface: crown,
                front,
                loops: vec![vec![
                    (foot_edges[0], Sense::Forward),
                    (far_end, Sense::Forward),
                    (foot_edges[1], Sense::Reversed),
                    (near_end, Sense::Reversed),
                ]],
            });
            // each side face on its support: joint, far rung, toe's curve back, near rung
            // back runs counter-clockwise about `e × b = side · n` (no rung at a tip)
            for (i, sup) in self.supports.iter().enumerate() {
                let rung = |e: &Result<[usize; 3], usize>| match *e {
                    Ok(r) => r.get(i).copied(),
                    Err(_) => None,
                };
                let foot = foot_edges.get(i).copied().ok_or_else(net_defect)?;
                let mut ring = vec![(root, Sense::Forward)];
                ring.extend(rung(far_edges).map(|r| (r, Sense::Forward)));
                ring.push((foot, Sense::Reversed));
                ring.extend(rung(near_edges).map(|r| (r, Sense::Reversed)));
                let lp: Vec<(usize, Sense)> = if sup.side > 0.0 {
                    ring
                } else {
                    ring.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
                };
                if let Some(at) = sides_at.get_mut(i) {
                    at.push(faces.len());
                }
                faces.push(SplineFace {
                    pcurves: Vec::new(),
                    surface: sup.surface.clone(),
                    // the bead lies on the face's air side: outward from it is into the part
                    front: if sup.solid_front {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    loops: vec![lp],
                });
            }
        }
        let mut ends_at = Vec::with_capacity(caps.len());
        for (cut, at_end) in caps {
            let (Some(s), Some(&Ok([r1, r2, sec]))) = (stations.get(cut), cut_edges.get(cut))
            else {
                return Err(net_defect());
            };
            let [f1, f2] = s.feet;
            let frame = Frame::new(s.root, s.tangent, f1 - s.root).ok_or_else(net_defect)?;
            let lp = if (f1 - s.root).cross(f2 - s.root).dot(s.tangent) > 0.0 {
                vec![
                    (r1, Sense::Forward),
                    (sec, Sense::Forward),
                    (r2, Sense::Reversed),
                ]
            } else {
                vec![
                    (r2, Sense::Forward),
                    (sec, Sense::Reversed),
                    (r1, Sense::Reversed),
                ]
            };
            ends_at.push(faces.len());
            faces.push(SplineFace {
                pcurves: Vec::new(),
                surface: Surface::Plane(Plane::new(frame)),
                // the bead runs along the tangent from a start cap, to an end cap
                front: if at_end {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
                loops: vec![lp],
            });
        }
        let layout = SplineBody {
            collapsed,
            points,
            edges,
            faces,
            kind: BodyKind::Solid,
        };
        cx.stop.check()?;
        let made = spline_body(&layout, cx).map_err(|e| BeadError::Defect(BeadDefect::Build(e)))?;
        let ids = &made.faces.faces;
        let id = |k: usize| ids.get(k).copied().ok_or_else(net_defect);
        let ids_of = |at: &[usize]| at.iter().map(|&k| id(k)).collect::<Result<Vec<_>, _>>();
        let faces = BeadFaces {
            crowns: ids_of(&crowns_at)?,
            sides: [ids_of(&sides_at[0])?, ids_of(&sides_at[1])?],
            ends: ids_of(&ends_at)?,
        };
        Ok(Bead {
            done: Done::new(made.body, Changes::default(), Report::empty(budget.used())),
            faces,
            section: None,
        })
    }
}

/// The ramp of the shaped end's zone `laws` holds `t` in, if any.
fn law_at(laws: &[Piece], t: f64) -> Option<Ramp> {
    laws.iter()
        .find(|p| p.a.min(p.b) <= t && t <= p.a.max(p.b))
        .and_then(|p| p.ramp)
}

/// The most of `a cos θ + b sin θ` over `θ` in `[0, turn]`: at an end, or at the peak
/// `atan2(b, a)` where that lies inside.
fn arc_max(a: f64, b: f64, turn: f64) -> f64 {
    let (s, c) = fmath::sin_cos(turn);
    let ends = a.max(a * c + b * s);
    let mut peak = fmath::atan2(b, a);
    if peak < 0.0 {
        peak += core::f64::consts::TAU;
    }
    if peak <= turn {
        ends.max(fmath::hypot(a, b))
    } else {
        ends
    }
}

/// Gives each tip's row (`tips`; the root repeated, weights 1) the weights of the row next
/// to it, the next first, so the net's weights stay the arc's along the zone.
fn weigh_tips(rows: &mut [Row], tips: &[bool]) -> Result<(), BeadError> {
    for i in 0..rows.len() {
        if tips.get(i) != Some(&true) {
            continue;
        }
        let from = [i.checked_add(1), i.checked_sub(1)]
            .into_iter()
            .flatten()
            .find(|&j| tips.get(j) == Some(&false))
            .ok_or(BeadError::Defect(BeadDefect::Net))?;
        let weights: Vec<f64> = rows
            .get(from)
            .ok_or(BeadError::Defect(BeadDefect::Net))?
            .iter()
            .map(|h| h[3])
            .collect();
        let row = rows.get_mut(i).ok_or(BeadError::Defect(BeadDefect::Net))?;
        for (h, w) in row.iter_mut().zip(weights) {
            *h = [h[0] * w, h[1] * w, h[2] * w, w];
        }
    }
    Ok(())
}

/// The stations over `breaks`: each stretch split evenly into `count`, and the last break.
fn spread(breaks: &[f64], count: usize) -> Vec<f64> {
    let mut ts = Vec::with_capacity(breaks.len() * count + 1);
    for pair in breaks.windows(2) {
        let &[lo, hi] = pair else { continue };
        ts.extend((0..count).map(|i| lo + (hi - lo) * i as f64 / count as f64));
    }
    ts.extend(breaks.last().copied());
    ts
}

/// The station's section edge from toe 1 to toe 2: the chord, or the arc as an exact
/// circle.
fn section_edge(s: &Station, sagitta: f64) -> Option<(Curve, Extent1d)> {
    let [a, b] = s.feet;
    if sagitta == 0.0 {
        return Some((
            Curve::Line(Line::through(a, b).ok()?),
            Extent1d::new(0.0, 1.0)?,
        ));
    }
    let arc = BeadArc::new(a, b, s.tangent, (a + (b - a) * 0.5) - s.root, sagitta)?;
    Some((arc.curve()?, Extent1d::new(0.0, arc.turn)?))
}

/// The rational net through the rows at the stations `ts`: each column's homogeneous points
/// interpolated cubic along `u`, across degree 1 (the chord) or 2 in two pieces (the arc);
/// and its sides, the toes' curves (their weights 1).
fn net_through_rows(
    ts: &[f64],
    rows: &[Row],
    sagitta: f64,
) -> Result<(NurbsSurface<3>, [NurbsCurve<3>; 2]), BeadError> {
    let net = || BeadError::Defect(BeadDefect::Net);
    let across = if sagitta == 0.0 { 2 } else { 5 };
    let mut columns = Vec::with_capacity(across);
    for j in 0..across {
        let data: Vec<[f64; 4]> = rows
            .iter()
            .map(|r| r.get(j).copied().ok_or_else(net))
            .collect::<Result<_, _>>()?;
        columns.push(interpolate(&data, ts, 3, &End::Point, &End::Point).map_err(|_| net())?);
    }
    let first = columns.first().ok_or_else(net)?;
    let u = first.knot_vector().clone();
    let count = first.points().len();
    let mut weighted = Vec::with_capacity(count * across);
    let mut weights = Vec::with_capacity(count * across);
    for i in 0..count {
        for c in &columns {
            let &[x, y, z, w] = c.points().get(i).ok_or_else(net)?;
            if w.is_nan() || w <= 0.0 {
                return Err(net());
            }
            weighted.push([x, y, z]);
            weights.push(w);
        }
    }
    let v = if sagitta == 0.0 {
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
    } else {
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0])
    }
    .map_err(|_| net())?;
    let surface = NurbsSurface::from_homogeneous(
        u.clone(),
        v,
        Net::new(count, across, weighted).map_err(|_| net())?,
        Net::new(count, across, weights).map_err(|_| net())?,
    )
    .map_err(|_| net())?;
    // the toes' columns, their weights 1: the cubic through the toes themselves
    let side = |c: &scx_nurbs::fit::Spline<4>| {
        let points: Vec<[f64; 3]> = c.points().iter().map(|&[x, y, z, _]| [x, y, z]).collect();
        NurbsCurve::new(u.clone(), points, None).map_err(|_| net())
    };
    let sides = [
        side(columns.first().ok_or_else(net)?)?,
        side(columns.last().ok_or_else(net)?)?,
    ];
    Ok((surface, sides))
}

/// The accuracy recorded on a fitted edge, a toe's curve or a rung off a plane: the fit it
/// was built to, checked at samples, owed `owed`'s proof ([`Owed::FootNet`] along an edge,
/// [`Owed::FacesJoint`] between faces).
fn built(owed: Owed) -> Result<Arc<Recorded>, BeadError> {
    let acc = Accuracy::new(Length::from_mm(FIT)).ok_or(BeadError::Defect(BeadDefect::Net))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Sampled { owed },
    }))
}

/// The accuracy recorded on a toe's curve where the crown's net is certified
/// ([`Joint::chord_net`], [`Joint::arc_net`]): the net's side lies within `bound` of the
/// true toe's curve, which lies on its support, and on the crown itself.
fn certified(bound: f64) -> Result<Arc<Recorded>, BeadError> {
    let bound = Length::from_mm(bound);
    let acc = Accuracy::new(bound).ok_or(BeadError::Defect(BeadDefect::Net))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound,
            method: Method::Taylor,
            reads: Reads::NONE,
        }),
    }))
}

/// The legs checked (finite, above the resolution's `zone`) and the crown as a signed
/// sagitta, positive convex.
fn legs_and_sagitta(legs: [Length; 2], crown: Crown, zone: Length) -> Result<f64, BeadError> {
    let refused = |r| BeadError::Refused(r);
    for d in legs {
        if !d.mm().is_finite() {
            return Err(refused(BeadRefusal::Size { value: d.mm() }));
        }
        if d.mm() <= zone.mm() {
            return Err(refused(BeadRefusal::BelowResolution {
                length: d,
                floor: zone,
            }));
        }
    }
    Ok(match crown {
        Crown::Flat => 0.0,
        // pending: the toes' build of two halves (the pin's `split_halves` nets)
        Crown::Halves(_) => return Err(BeadError::Unsupported(BeadUnsupported::HalvesAlongToes)),
        Crown::Convex(h) | Crown::Concave(h) => {
            if !(h.mm().is_finite() && h.mm() > zone.mm()) {
                return Err(refused(BeadRefusal::Crown { sagitta: h }));
            }
            if matches!(crown, Crown::Convex(_)) {
                h.mm()
            } else {
                -h.mm()
            }
        }
    })
}

/// The interval's ends and `curve`'s knots strictly between them.
fn breaks(curve: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let gap = 1e-9 * (hi - lo);
    let mut out = vec![lo];
    if let Curve::Nurbs(n) = curve {
        let mut last = lo;
        for &k in n.knots() {
            if k > lo + gap && k < hi - gap && k > last {
                out.push(k);
                last = k;
            }
        }
    }
    out.push(hi);
    out
}

#[cfg(test)]
mod rim_tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;

    use super::{FOOT_ROOT_GAP, RimEdge, on_rim, rim_foot};

    /// The plane z = 0 over x, y in [0, 10] as a bilinear NURBS patch (u along x, v along y),
    /// whose domain is bounded: the rim is the patch's edge.
    fn patch() -> Surface {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 10.0, 0.0],
                [10.0, 0.0, 0.0],
                [10.0, 10.0, 0.0],
            ],
        )
        .unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), points, None).unwrap()))
    }

    /// The pin's `rim_foot` (with `a_bead_on_a_turned_tee_is_the_bead_in_place`): a joint along
    /// y whose end lies `gap` past the patch's far edge y = 10, a toe at the leg 3 along +x. The
    /// station's plane y = 10 + gap misses the patch, so the solve stops on its rim. The rim
    /// point (8, 10, 0) is the toe to within the gap (its correction is the gap, under twice
    /// the gap plus the tolerance) while the root is within `FOOT_ROOT_GAP` of the patch; past
    /// that, or on the side away from the face, it is no toe.
    #[test]
    fn a_toe_past_the_rim_by_the_roots_gap_is_the_rims_point() {
        let s = patch();
        let domain = s.domain();
        let stopped = Point2::new(0.8, 1.0);
        assert!(on_rim(&domain, stopped));
        let (z, tol) = (3.0, 1e-11 * 14.0);
        for (gap, b, want) in [
            (3e-9, Vec3::X, true),
            (0.9 * FOOT_ROOT_GAP, Vec3::X, true),
            (2.0 * FOOT_ROOT_GAP, Vec3::X, false),
            (3e-9, -Vec3::X, false),
        ] {
            let edge = RimEdge {
                domain: &domain,
                root: Point3::new(5.0, 10.0 + gap, 0.0),
                root_uv: Point2::new(0.5, 1.0),
                tangent: Vec3::Y,
                b,
                z,
                tol,
            };
            let got = rim_foot(&s, &edge, Point2::new(0.8, 1.0 + 1e-3));
            match (got, want) {
                (Some((p, uv)), true) => {
                    assert!(
                        p.distance(Point3::new(8.0, 10.0, 0.0)) <= 1e-12,
                        "{gap}: {p:?}"
                    );
                    assert_eq!(uv, stopped, "{gap}: held to the domain");
                }
                (None, false) => {}
                other => panic!("gap {gap}, b {b:?}: {other:?}"),
            }
        }
    }

    /// Off the rim's tolerance: the root on the patch, the rim point on the face's side but
    /// far from the toe (the solve stopped at u = 0.6, 1 from the root; the toe at 3, u = 0.8;
    /// the correction 4) is no toe.
    #[test]
    fn a_rim_point_far_from_the_toe_is_no_toe() {
        let s = patch();
        let domain = s.domain();
        let edge = RimEdge {
            domain: &domain,
            root: Point3::new(5.0, 10.0, 0.0),
            root_uv: Point2::new(0.5, 1.0),
            tangent: Vec3::Y,
            b: Vec3::X,
            z: 3.0,
            tol: 1e-11 * 14.0,
        };
        assert_eq!(rim_foot(&s, &edge, Point2::new(0.6, 1.0)), None);
    }
}
