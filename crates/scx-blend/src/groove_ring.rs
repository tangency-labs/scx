// Written for solidcorex. Apache-2.0.
//! The round where a ball sits in a ring groove, rolled past the groove's sharp rim
//! ([`crate::groove_rim`], row PF6362), written straight into the body's faces (no Boolean:
//! its region's rim would run along the body's own rim).
//!
//! The round is a torus band about the groove's axis: the ball of radius `r` inside the tube
//! and outside the sphere, its centre's circle in closed form. Its two contact circles take
//! the place of the edge on the wall and on the sphere ([`Work::clip`]): each face keeps what
//! lies past its circle, seams split where they cross it. Where the wall's circle runs off the
//! wall over the rim, the wall is left in one face per rim corner, and the rim's pieces between
//! the crossings are
//!
//! - **rolled past** ([`crate::EdgeOverflow::RollPast`]): dropped, the outer face cut by the
//!   round's section with it, certified ([`scx_ssi::general::intersect`]). The round is one
//!   face, its own seam at a rim corner's azimuth, where the wall always stays
//!   ([`crate::groove_rim::Groove::limit`]);
//! - **kept** (the default): the ball rolls on them. The round is one torus face over each piece
//!   of wall left and, over each run of the rim, the ball rolling on the sphere and the rim
//!   ([`crate::groove_net`]), its foot on the sphere in the circle's place there; it joins the
//!   torus smoothly, in the section where the contact reaches the rim. On an outer face flat
//!   along the axis the rim is taken in closed form; on any other (row `PF6827`: a NURBS side,
//!   geometry promotion disabled) the ball turns about the edge's own stored curve
//!   ([`crate::groove_net::OnCurve`]), where that face is proved to turn away from it.
//!
//! A rim **rounded** before (row `PF6364`) is rolled on in the same way under either option: the
//! ball leaves the wall over the smooth edge of the rim's round, touches that round
//! ([`crate::groove_net`], its lead) and comes back. The contact on it takes the place of the
//! dropped pieces of that edge in the round's own face ([`Work::onto_rounds`]).
//!
//! A rim rounded **in the same blend** (row `PF6364`): the junction goes first (t2, 12-21), so
//! where the two rounds meet it is the rim's ball that gives way, rolling on the flat face and
//! on the junction's round in the wall's place ([`crate::groove_net::OnRing`]). The other
//! rounds are blended first, then the junction is written into them: its torus whole
//! ([`Work::merge`]), and each rim round it reaches cut in two at the sections where its ball
//! leaves the wall, the rolled piece between them ([`merged`]).
//!
//! The rim crosses the contact circle at a shallow angle, so on a flat face the crossings are
//! taken in the half plane where the circle itself, in closed form, meets the flat face (or the
//! ball on it its round); elsewhere they are the
//! edge's with the circle's plane. Every one is certified ([`intersect_curve`]); an undecided
//! one is refused ([`RollWhy::NotExact`]).

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, SQRT_2, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanError, analytic_reading};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    ShellId, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line, Line2, bezier_controls};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{Blend, Section, Side, Support};
use scx_surface::{
    Cone, Contact as Meets, CurveSurfaceHit, Cylinder, Definition, PcurveAim, PcurveFit,
    PcurveFitError, Plane, SideMargins, Surface, SurfaceError, Torus, extend_by_margin,
    extend_by_side_margins, fit_pcurve, intersect_curve,
};

use crate::crease_trim::Creased;
use crate::groove_net::{Flat, OnCurve, OnRim, OnRing, RimNet, RimSpan, Rolling};
use crate::groove_rim::{Groove, Joint};
use crate::{BlendAsk, InsertError, Plan, RollWhy, TraceError};
use chord::Asked;

mod apart;
mod chord;
mod corner_crease;
mod used_up;

/// The surfaces' normals read from above in both directions.
const ABOVE: [scx_nurbs::Approach; 2] = [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above];

/// An edge written on a contact circle or across a face: its curve, its ends (in its own
/// sense) and its span.
#[derive(Clone)]
struct Arc1 {
    id: EdgeId,
    curve: Curve,
    ends: [VertexId; 2],
    over: Extent1d,
}

/// A contact circle about the groove's axis: its frame's x at the round's seam, and the
/// distance from the axis past which the face is kept (`out`) or short of which it is.
struct Contact {
    curve: Curve,
    frame: Frame,
    radius: f64,
    height: f64,
    /// The radius at which the face's meridian passes the circle's plane again.
    other: f64,
    /// Past every point of the face from the axis at this height.
    reach: f64,
    /// The meridian's point the kept side runs from, and its direction there, in
    /// `(rho, height)`.
    keep: [f64; 2],
}

impl Contact {
    fn meridian(&self, p: Point3) -> ([f64; 2], f64) {
        let w = p - self.frame.origin();
        let (x, y) = (
            w.dot(Vec3::from(self.frame.x())),
            w.dot(Vec3::from(self.frame.y())),
        );
        (
            [(x * x + y * y).sqrt(), w.dot(Vec3::from(self.frame.z()))],
            wrap(fmath::atan2(y, x)),
        )
    }

    /// Above zero on the kept side of the circle, along the face's meridian.
    fn side(&self, p: Point3) -> f64 {
        let ([rho, h], _) = self.meridian(p);
        (rho - self.radius) * self.keep[0] + (h - self.height) * self.keep[1]
    }

    fn azimuth(&self, p: Point3) -> f64 {
        self.meridian(p).1
    }
}

/// `a` in `[0, 2 pi)`.
fn wrap(a: f64) -> f64 {
    let b = a.rem_euclid(TAU);
    if b >= TAU { 0.0 } else { b }
}

/// `a` in `[-pi, pi)`.
fn near(a: f64) -> f64 {
    wrap(a + PI) - PI
}

/// What [`clip`] leaves on a face's contact circle: its arcs on the face, counterclockwise
/// from the seam's azimuth, the vertex at that azimuth, and the edges of the face that went.
struct Clipped {
    arcs: Vec<Arc1>,
    start: VertexId,
    dropped: Vec<EdgeId>,
}

/// The ball's foot on the sphere over one run of the kept rim: it takes the contact circle's
/// place on the sphere there.
struct Rail {
    curve: Curve,
    over: Extent1d,
    /// The azimuths it runs between, ascending in `[0, 2 pi]`, and the vertices there.
    at: [f64; 2],
    ends: [VertexId; 2],
    /// How far it is at most off the sphere.
    gap: f64,
    /// Its edges, once the sphere's face is cut.
    arcs: Vec<Arc1>,
}

impl Rail {
    fn holds(&self, azimuth: f64) -> bool {
        let [a, b] = self.at;
        a < azimuth && azimuth < b
    }
}

/// What the ball turns about over a run.
enum Turn {
    /// The rim of this flat face, or its round's centre line, by offsets along the face.
    Flat(Flat),
    /// The rim edges' stored curves at this outer face, by their own parameters.
    Stored(FaceId, OnCurve),
}

/// A run of the kept rim on one outer face, by ascending offset along it.
struct Run {
    turn: Turn,
    /// The offsets it spans, the vertices there, and its edges.
    over: Extent1d,
    ends: [VertexId; 2],
    rim: Vec<RimPiece>,
}

impl Run {
    fn face(&self) -> FaceId {
        match &self.turn {
            Turn::Flat(f) => f.face,
            Turn::Stored(f, _) => *f,
        }
    }

    fn flat(&self) -> Option<&Flat> {
        match &self.turn {
            Turn::Flat(f) => Some(f),
            Turn::Stored(..) => None,
        }
    }
}

/// A dropped edge of the wall's: the face across it (the flat one, or its round), the offsets
/// it spans, ascending, and its vertices there.
struct RimPiece {
    edge: EdgeId,
    face: FaceId,
    at: [f64; 2],
    /// How far an offset read from the edge's parameter is from its point's ([`pieces`]): 0 on a
    /// flat face, whose offsets are read from the points themselves.
    slip: f64,
    /// How far the pieces the net is made on are from the edge's stored curve ([`pieces`]).
    cut: f64,
    ends: [VertexId; 2],
}

/// The ball's contact on the rim's round over a run: its edges, each with its face, and the
/// pieces of the edges between two of those faces no face uses any more.
struct Crests {
    arcs: Vec<(Arc1, FaceId)>,
    joints: Vec<EdgeId>,
}

/// What the ball turns on where the wall has run out.
enum On {
    /// The sharp rim at this flat face.
    Rim(FaceId),
    /// The rim's round, this face; the contact on it by the edge's own angle.
    Round(FaceId, Curve2),
    /// The junction's round, by the rim's ball.
    Ring(Box<OnRingAt>),
}

/// Where the rim's ball rolls on the junction's round.
struct OnRingAt {
    /// The rim's round it is a piece of.
    round: FaceId,
    flat: Flat,
    /// The junction's round, and the contact on it by the offsets `over`.
    torus: Surface,
    rail: Curve2,
    over: Extent1d,
}

/// The round in the half plane through the axis, `(rho, height)` from the tube circle's centre:
/// the ball's centre and its feet on the wall and on the sphere; or the chord between those feet,
/// the centre then the point on both feet's normals.
struct Meridian {
    centre: [f64; 2],
    wall: [f64; 2],
    ball: [f64; 2],
    /// The sphere's centre's height and radius.
    sphere: (f64, f64),
    /// The edge rounded.
    edge: [f64; 2],
    profile: Profile,
}

/// What a junction's section is between its feet.
#[derive(Clone, Copy, Debug)]
enum Profile {
    /// The arc of the ball of this radius.
    Ball(f64),
    /// The chord, its centre these distances off the sphere and off the wall.
    Chord([f64; 2]),
}

impl Meridian {
    /// Of `g`'s round of radius `r` at the edge through `from`: the ball inside the tube by
    /// `r` and outside the sphere by `r`, on the edge's side.
    fn of(g: &Groove, r: f64, from: Point3) -> Option<Self> {
        let (s, big) = g.ball;
        let sh = (s - g.centre).dot(g.axis);
        let (dt, ds) = (g.minor - r, big + r);
        let gap = (g.major * g.major + sh * sh).sqrt();
        let along = (ds * ds - dt * dt + gap * gap) / (2.0 * gap);
        let off = ds * ds - along * along;
        if !(dt > 0.0 && off > 0.0) {
            return None;
        }
        let off = off.sqrt();
        // from the sphere's centre towards the tube's, and square to it
        let (ux, uy) = (g.major / gap, -sh / gap);
        let w = from - g.centre;
        let h0 = w.dot(g.axis);
        let at = |sign: f64| {
            [
                along * ux - sign * off * uy,
                sh + along * uy + sign * off * ux,
            ]
        };
        let c = at(if h0 >= sh + along * uy { 1.0 } else { -1.0 });
        let (k, m) = (g.minor / dt, big / ds);
        Some(Self {
            centre: c,
            wall: [g.major + (c[0] - g.major) * k, c[1] * k],
            ball: [c[0] * m, sh + (c[1] - sh) * m],
            sphere: (sh, big),
            edge: [(w - g.axis * h0).length(), h0],
            profile: Profile::Ball(r),
        })
    }

    /// The round's torus, its frame's x along `x`.
    fn torus(&self, g: &Groove, x: Vec3, r: f64) -> Option<Torus> {
        let at = Frame::new(g.centre + g.axis * self.centre[1], g.axis, x)?;
        let [major, minor] = [self.centre[0], r].map(Length::from_mm);
        Torus::new(at, major, minor, Sense::Forward).ok()
    }

    /// The chord's unit direction from the foot on the sphere to the one on the wall, and its
    /// length; `None` where the two are one.
    fn way(&self) -> Option<([f64; 2], f64)> {
        let d = [self.wall[0] - self.ball[0], self.wall[1] - self.ball[1]];
        let l = fmath::hypot(d[0], d[1]);
        (l > 0.0).then(|| ([d[0] / l, d[1] / l], l))
    }

    /// The face's surface about the axis, its frame's x along `x`: the round's torus, or the
    /// chord's cone, its heights from the foot on the sphere (a cylinder where the feet are as
    /// far from the axis). `None` for a level chord, whose plane has no way round for a seam.
    fn surface(&self, g: &Groove, x: Vec3) -> Option<Surface> {
        if let Profile::Ball(r) = self.profile {
            return self.torus(g, x, r).map(Surface::Torus);
        }
        let ([out, up], _) = self.way()?;
        let at = Frame::new(g.centre + g.axis * self.ball[1], g.axis, x)?;
        let radius = Length::from_mm(self.ball[0]);
        if up == 0.0 {
            return None;
        }
        if out == 0.0 {
            let c = Cylinder::new(at, radius, Sense::Forward).ok()?;
            return Some(Surface::Cylinder(c));
        }
        let half = fmath::atan(out / up);
        let c = Cone::new(at, radius, half, Sense::Forward).ok()?;
        Some(Surface::Cone(c))
    }

    /// Where `p` lies on the section, by [`Self::section`]'s parameter: the angle about the
    /// round's tube circle, or the distance along the chord from the sphere.
    fn along(&self, p: [f64; 2]) -> Option<f64> {
        if let Profile::Ball(_) = self.profile {
            let c = self.centre;
            return Some(wrap(fmath::atan2(p[1] - c[1], p[0] - c[0])));
        }
        let (e, _) = self.way()?;
        Some((p[0] - self.ball[0]) * e[0] + (p[1] - self.ball[1]) * e[1])
    }

    /// The section's curve in the half plane of the frame's x.
    fn section(&self, g: &Groove, x: Vec3) -> Option<Curve> {
        let at = |p: [f64; 2]| g.centre + g.axis * p[1] + x * p[0];
        match self.profile {
            Profile::Ball(r) => {
                let y = g.axis.cross(x);
                let frame = Frame::new(at(self.centre), y * -1.0, x)?;
                let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
                Some(Curve::Circle(c))
            }
            Profile::Chord(_) => {
                let (e, _) = self.way()?;
                let line = Line::new(at(self.ball), x * e[0] + g.axis * e[1]).ok()?;
                Some(Curve::Line(line))
            }
        }
    }

    /// The whole turn of the face's `surface` about the axis over the section's `vs`.
    fn band(&self, surface: &Surface, vs: Extent1d) -> Option<Extent2d> {
        if let Surface::Torus(t) = surface {
            return band(t, vs);
        }
        let (e, _) = self.way()?;
        let [a, b] = [vs.min() * e[1], vs.max() * e[1]];
        Extent2d::from_bounds(0.0, a.min(b), 1.0, a.max(b))
    }

    /// The height at which the section, run on, is `rho` from the axis: the round's on its side
    /// towards the wall.
    fn height(&self, g: &Groove, rho: f64) -> Option<f64> {
        match self.profile {
            Profile::Ball(r) => {
                let d = rho - self.centre[0];
                let s = (r - d) * (r + d);
                (s > 0.0).then(|| self.centre[1] + g.up * s.sqrt())
            }
            Profile::Chord(_) => {
                let (e, _) = self.way()?;
                (e[0] > 0.0).then(|| self.ball[1] + (rho - self.ball[0]) * e[1] / e[0])
            }
        }
    }

    /// How far any point of the section is at most from another.
    fn reach(&self) -> f64 {
        match self.profile {
            Profile::Ball(r) => 2.0 * r,
            Profile::Chord(_) => {
                fmath::hypot(self.wall[0] - self.ball[0], self.wall[1] - self.ball[1])
            }
        }
    }

    /// The contact circle through `p`, whose face's meridian passes its plane again at radius
    /// `other`, its frame's x along `x`.
    fn contact(&self, g: &Groove, x: Vec3, p: [f64; 2], other: f64) -> Option<Contact> {
        let frame = Frame::new(g.centre + g.axis * p[1], g.axis, x)?;
        Some(Contact {
            curve: Curve::Circle(Circle::new(frame, Length::from_mm(p[0]), Sense::Forward).ok()?),
            frame: Frame::new(g.centre, g.axis, x)?,
            radius: p[0],
            height: p[1],
            other,
            reach: 2.0 * (g.major + g.minor + self.sphere.1 + self.sphere.0.abs()),
            keep: [p[0] - self.edge[0], p[1] - self.edge[1]],
        })
    }
}

/// What the junction's round does where the wall runs out under it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PastWall {
    /// The ball rolls on the rim, or on its round.
    Keep,
    /// The round goes on past a sharp rim.
    RollPast,
    /// The round goes on, and the rim's own round, of the same blend, rolls on it.
    RimGivesWay,
}

/// The chains of `plan` a blend takes in two passes, the junctions in grooves whose rim's
/// round they reach ([`merged`]).
#[derive(Clone, Debug)]
pub(crate) struct Merging {
    /// The junctions' chains, each with the edges of its own groove's rim whose rounds its
    /// round reaches.
    pub(crate) junctions: BTreeMap<usize, Vec<EdgeId>>,
}

impl Merging {
    /// Whether `a` and `b` are an edge of a junction of `plan` and an edge of the rim whose round
    /// gives way to that junction's, not to another's: their bands' meeting is no bound of
    /// either size.
    pub(crate) fn gives_way(&self, plan: &Plan, [a, b]: [EdgeId; 2]) -> bool {
        self.junctions.iter().any(|(&k, rims)| {
            let junction = |e: EdgeId| {
                let chain = plan.chains().get(k);
                chain.is_some_and(|c| c.chain().links().iter().any(|l| l.covers(e)))
            };
            (junction(a) && rims.contains(&b)) || (junction(b) && rims.contains(&a))
        })
    }
}

/// The junctions of `plan` whose round reaches the round of the groove's own rim, asked in the
/// same blend: the two balls touch the wall at one point somewhere, equality included. `None`
/// where there is none.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where the junction's round reaches the sharp rim itself, past the
/// round of it: the rim's ball would roll on the junction's rolling round, which no case is
/// derived for. [`InsertError::Exhausted`], [`InsertError::Stopped`].
pub(crate) fn merging(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Merging>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let one = one_point(*cx.doc, plan);
    let round = |c: &crate::Planned| match asks.get(c.ask()) {
        Some(BlendAsk {
            size: crate::size::Size::Radius(r),
            section: Section::Circle,
            ..
        }) => Some(r.mm()),
        _ => None,
    };
    let mut junctions = BTreeMap::new();
    for (chain, c) in plan.chains().iter().enumerate() {
        if c.bend() != crate::Bend::Concave {
            continue;
        }
        let (Some(r), Some(g)) = (round(c), Groove::of(body, plan, c, tol)) else {
            continue;
        };
        let Some(first) = c.chain().links().first().map(crate::chain::Link::lead) else {
            continue;
        };
        let flats = flats(body, &g, tol, budget, cx)?;
        let Some(m) = middle(body, first).and_then(|p| Meridian::of(&g, r, p)) else {
            continue;
        };
        let mut rims = Vec::new();
        for rim in plan
            .chains()
            .iter()
            .filter(|x| x.bend() == crate::Bend::Convex)
        {
            let Some(l) = round(rim) else { continue };
            for e in rim
                .chain()
                .links()
                .iter()
                .flat_map(|x| x.pieces().iter())
                .filter_map(|e| body.edge(e))
            {
                let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                if !on.contains(&g.face) || !g.beside(e.start().point()) {
                    continue;
                }
                let flat = on
                    .iter()
                    .find_map(|f| flats.get(f))
                    .filter(|f| f.lead <= 0.0);
                if flat.is_some_and(|f| {
                    let off = f.off - l;
                    off > 0.0 && Flat { off, lead: l, ..*f }.reach(m.wall[0], one).is_some()
                }) {
                    rims.push(e.id());
                }
            }
        }
        if rims.is_empty() {
            continue;
        }
        if let Some((limit, at)) = g.reaches_rim(&flats) {
            let named = limit - crate::plan::FIT_MARGIN * tol;
            if r > named {
                let site = crate::insert::FitSite {
                    face: g.face,
                    at: Some(at),
                    from: None,
                };
                return Err(InsertError::too_large_at(first, named, Some(site)));
            }
        }
        junctions.insert(chain, rims);
    }
    Ok((!junctions.is_empty()).then_some(Merging { junctions }))
}

/// How near two points of a round's rails are one, here as where a round is written into its
/// faces in the usual way ([`crate::insert::vertex_reach`], with the largest bound of the
/// plan's runs): past it that way keeps the wall between two contacts, within it it does not.
fn one_point(doc: scx_brep::Document, plan: &Plan) -> f64 {
    let runs = plan.chains().iter().filter_map(|c| c.trace());
    let tol = doc.resolution().approx().mm();
    let bound = runs
        .flat_map(crate::trace::Trace::runs)
        .map(|run| run.reaching(tol, run.bound()));
    let bound = bound.fold(0.0, f64::max);
    crate::insert::vertex_reach(tol, bound)
}

/// Whether every chain of `plan` is a groove's ([`crate::groove_rim::takes`]) and the round of
/// one only meets a rim, or the round of a rim, in single points: written by [`write`] too,
/// whichever side of the rim its trace is read on.
///
/// # Errors
///
/// [`InsertError::Exhausted`], [`InsertError::Stopped`].
pub(crate) fn meets(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let (tol, one) = (cx.doc.resolution().approx().mm(), one_point(*cx.doc, plan));
    if !crate::groove_rim::takes(body, plan, tol) {
        return Ok(false);
    }
    for c in plan.chains() {
        let (Some(g), Some(first)) = (Groove::of(body, plan, c, tol), c.chain().links().first())
        else {
            continue;
        };
        let Some(asked) = asks.get(c.ask()).and_then(Asked::of) else {
            continue;
        };
        let round = middle(body, first.lead()).and_then(|p| asked.meridian(&g, p));
        let Some(m) = round else { continue };
        let flats = flats(body, &g, tol, budget, cx)?;
        if flats.values().any(|f| f.reach(m.wall[0], one) == Some(0.0)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Writes the junctions of `with` into `first`, the body `plan`'s other rounds made, `rounds`
/// their faces: the rim's rounds give way to them. The body, its changes from `first` and the
/// new faces, each piece of the rim's rounds that rolls on a junction's round among them.
///
/// # Errors
///
/// [`write`]'s.
pub(crate) fn merged(
    first: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    with: &Merging,
    rounds: &[crate::MadeFace],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    write_chains(
        first,
        plan,
        asks,
        PastWall::RimGivesWay,
        &with.junctions.keys().copied().collect::<Vec<_>>(),
        rounds,
        budget,
        cx,
    )
}

/// The parts every step reads.
struct Work<'a, 'c, 'd> {
    draft: &'a mut Draft,
    tol: f64,
    /// Within it two points are one, and two contacts meet ([`one_point`]).
    one: f64,
    budget: &'a mut Budget,
    cx: &'a mut Cx<'c>,
    bad: &'d InsertError,
    /// Where the wall's seam cuts an outer face in two on the rim, by the vertex there
    /// ([`Groove::joints`]).
    joints: BTreeMap<VertexId, Joint>,
}

/// The rounds of every chain of `plan`, each a groove's ([`crate::groove_rim::takes`], which
/// the caller has asked), its rim kept (`keep`) or rolled past.
///
/// # Errors
///
/// [`InsertError::TooLarge`] naming the size whose contact reaches a corner of the rim;
/// [`InsertError::Unrolled`] ([`RollWhy::Concave`]) where the rim is kept and the ball would
/// roll on it off a face not flat along the axis, ([`RollWhy::NotExact`]) where a face's loops do not close or a
/// crease is not traced as one certified arc; [`InsertError::Exhausted`],
/// [`InsertError::Stopped`].
pub(crate) fn write(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    keep: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let past = if keep {
        PastWall::Keep
    } else {
        PastWall::RollPast
    };
    let all: Vec<usize> = (0..plan.chains().len()).collect();
    write_chains(body, plan, asks, past, &all, &[], budget, cx)
}

/// [`write`] of `chains` only, into a body whose other rounds are `rounds`.
#[allow(clippy::too_many_arguments)]
fn write_chains(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    past: PastWall,
    chains: &[usize],
    rounds: &[crate::MadeFace],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let doc = *cx.doc;
    let tol = doc.resolution().approx().mm();
    let one = one_point(doc, plan);
    let bad = match plan.overflows().first() {
        Some(o) => InsertError::Unrolled {
            overflow: Box::new(*o),
            why: RollWhy::NotExact,
        },
        None => InsertError::Crease {
            chain: 0,
            cause: crate::crease::CreaseError::NoRound,
        },
    };
    let mut draft = body.edit();
    let mut made = Vec::new();
    for &chain in chains {
        let c = plan.chains().get(chain).ok_or_else(|| bad.clone())?;
        let edges: Vec<EdgeId> = c
            .chain()
            .links()
            .iter()
            .flat_map(|l| l.pieces().iter())
            .collect();
        let first = *edges.first().ok_or_else(|| bad.clone())?;
        let ask = asks.get(c.ask()).ok_or_else(|| bad.clone())?;
        let Some(asked) = Asked::of(ask) else {
            return Err(bad);
        };
        let r = asked.size();
        // a chamfer keeps its size and is cut by the outer faces under either option
        let chord = !matches!(asked, Asked::Round(_));
        let past = if chord && past == PastWall::Keep {
            PastWall::RollPast
        } else {
            past
        };
        let from = middle(body, first).ok_or_else(|| bad.clone())?;
        let groove = Groove::of(body, plan, c, tol).ok_or_else(|| bad.clone())?;
        // rolled past, any outer face is cut as it is, a NURBS one as stored, or refused by what
        // the cut does there ([`Work::creases`])
        let flats = flats(body, &groove, tol, budget, cx)?;
        let joints = groove.joints(body, &flats, tol, budget, cx.stop)?;
        let to = |q| asked.to_wall(&groove, from, q);
        let (limit, corner) = groove
            .limit(body, &flats, &joints, tol, to)
            .ok_or_else(|| bad.clone())?;
        let mut named = limit - crate::plan::FIT_MARGIN * tol;
        // near the corners and past them: where the strip of wall left at every one is within a
        // point's width the round ends on the rim or past it; else some wall stands
        let mut used_up = None;
        if r > named && past != PastWall::RimGivesWay {
            // reads the rim, writes nothing over a seam
            let mut w = Work {
                joints: BTreeMap::new(),
                draft: &mut draft,
                tol,
                one,
                budget,
                cx,
                bad: &bad,
            };
            if let Some(rim) = w.rim(body, &groove, &flats, &edges)? {
                let widest = match asked {
                    Asked::Equal(_) => chord::farthest(&groove, flats.values(), from, one)
                        .ok_or_else(|| bad.clone())?,
                    Asked::Round(_) | Asked::BallChord(_) => groove.widest(),
                };
                let m = asked.meridian(&groove, from);
                match w.wall_left(&groove, &rim, m.as_ref())? {
                    used_up::Left::None => {
                        let mut most = widest;
                        if past == PastWall::Keep {
                            most = w.kept_to(&groove, &rim)?.unwrap_or(f64::INFINITY);
                        }
                        named = most - crate::plan::FIT_MARGIN * tol;
                        used_up = Some(rim);
                    }
                    used_up::Left::All => named = r,
                    used_up::Left::Some => {}
                }
            }
        }
        if r > named {
            let site = crate::insert::FitSite {
                face: groove.face,
                at: Some(corner),
                from: None,
            };
            return Err(InsertError::too_large_at(first, named, Some(site)));
        }
        // a round off the wall where its chain starts has no trace: its ball between the wall
        // continued and the sphere, in closed form
        let blend = if let Some(run) = c.trace().and_then(|t| t.runs().first()) {
            run.blend().clone()
        } else {
            // kept on a rim past which no ball touches the wall, the ball at a corner's own
            let own = match (asked.meridian(&groove, from), &used_up) {
                (Some(m), _) => Some(m),
                (None, Some(rim)) => rim.first().and_then(|s| {
                    let v = body.vertex(s.start())?.point();
                    used_up::corner_meridian(&groove, v, r, from)
                }),
                (None, None) => None,
            };
            let own = own.ok_or_else(|| bad.clone())?;
            rolled(
                body,
                plan,
                (&groove, &own),
                first,
                (r, ask.section),
                budget,
                (cx.doc.resolution(), cx.stop),
            )?
            .ok_or_else(|| bad.clone())?
        };
        let mut w = Work {
            joints,
            draft: &mut draft,
            tol,
            one,
            budget,
            cx,
            bad: &bad,
        };
        let m = asked.meridian(&groove, from);
        let reached = |rounded: bool| {
            let mut of = flats.values().filter(|f| (f.lead > 0.0) == rounded);
            m.as_ref()
                .is_some_and(|m| of.any(|f| f.crosses(m.wall[0], one).is_some()))
        };
        // a rounded rim is rolled on under either option; beside a sharp one rolled past, no
        // one face holds the round
        let rounded = reached(true);
        if rounded && (chord || (past == PastWall::RollPast && reached(false))) {
            return Err(concave(&bad));
        }
        // the rim kept where its outer face is not a flat one: on its stored curve, some wall
        // left beside it (past every corner the rim's faces are known, [`Work::rim`]). Off the wall
        // with neither, no rim is known to be rolled on and the size that stays is looked for
        let stored = match &m {
            Some(m)
                if past == PastWall::Keep && used_up.is_none() && !rounded && !reached(false) =>
            {
                w.leaves(&groove, &flats, m)?
            }
            _ => None,
        };
        if flats.is_empty() && past != PastWall::RollPast && stored.is_none() {
            return Err(concave(&bad));
        }
        let whole = || m.as_ref().ok_or_else(|| bad.clone());
        // where the contacts only meet, nothing is rolled on: the round is whole, and the wall
        // in one face between each two of the points ([`Work::clip`])
        let faces = if let Some(rim) = &used_up {
            if past == PastWall::Keep {
                w.keep_all(body, &groove, rim, &edges, r)?
            } else {
                vec![(w.past_all(body, &groove, rim, &edges, whole()?)?, None)]
            }
        } else if past == PastWall::RimGivesWay && rounded {
            w.merge(body, &groove, &flats, &edges, r)?
        } else if rounded || stored.is_some() || (past == PastWall::Keep && reached(false)) {
            w.keep(body, &groove, &flats, &edges, r, stored)?
        } else {
            vec![(
                w.round(body, &groove, &flats, &edges, whole()?, corner)?,
                None,
            )]
        };
        for (face, rim) in faces {
            let blend = match rim {
                None => crate::MadeBlend::Rolled(blend.clone()),
                Some(On::Rim(flat)) => {
                    on_rim(body, &groove, &blend, first, flat).ok_or_else(|| bad.clone())?
                }
                // the rim's own round, by its chain
                Some(On::Ring(at)) => {
                    let of = rounds.iter().find(|m| m.face == at.round);
                    let of = of.ok_or_else(|| bad.clone())?;
                    let blend = on_ring(&groove, of, &at).ok_or_else(|| bad.clone())?;
                    made.push(crate::MadeFace {
                        face,
                        blend,
                        ..of.clone()
                    });
                    continue;
                }
                Some(On::Round(face, rail)) => {
                    on_round(body, &groove, &blend, face, rail).ok_or_else(|| bad.clone())?
                }
            };
            made.push(crate::MadeFace {
                wedge: None,
                face,
                edge: first,
                chain,
                ask: c.ask(),
                blend,
            });
        }
    }
    let vertices: BTreeSet<VertexId> = made
        .iter()
        .filter_map(|m| draft.face(m.face))
        .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
        .filter_map(|u| draft.edge(u.edge))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    for v in vertices {
        crate::insert::cover_ends(&mut draft, doc.resolution().zone().mm(), v);
    }
    let (done, changes) = draft.finish(&doc).map_err(|_| bad.clone())?;
    if crate::crease::solids(&done) != crate::crease::solids(body) {
        return Err(bad);
    }
    Ok((done, changes, made, Vec::new()))
}

/// An edge between the two pieces of an outer face the wall's seam cuts, run on past the wall
/// into the groove ([`Work::meet_seams`]).
struct RunOn {
    /// Where the round meets it.
    end: VertexId,
    /// Its use on each piece's surface carried on, from the wall to there.
    uses: [(FaceId, EdgeUse); 2],
}

impl RunOn {
    /// Its use on the piece `f`.
    fn on(&self, f: FaceId) -> Option<&EdgeUse> {
        self.uses.iter().find(|(x, _)| *x == f).map(|(_, u)| u)
    }
}

impl Work<'_, '_, '_> {
    /// Writes one groove's round; its face.
    fn round(
        &mut self,
        body: &Brep,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        edges: &[EdgeId],
        m: &Meridian,
        corner: Point3,
    ) -> Result<FaceId, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let w = corner - g.centre;
        let x = crate::crease::unit(w - g.axis * w.dot(g.axis)).ok_or_else(bad)?;
        let (on_wall, on_ball) = (m.wall, m.ball);
        let wall_at = m
            .contact(g, x, on_wall, 2.0 * g.major - on_wall[0])
            .ok_or_else(bad)?;
        let ball_at = m.contact(g, x, on_ball, -on_ball[0]).ok_or_else(bad)?;
        let ball_face = self.ball_face(body, g, first)?;
        // the round's torus about the axis, or the chamfer's cone
        let torus = m.surface(g, x).ok_or_else(bad)?;
        // by the seam's own parameter
        let v_wall = m.along(on_wall).ok_or_else(bad)?;
        let v_ball = m.along(on_ball).ok_or_else(bad)?;

        let sides_from = self.draft.face(g.face).ok_or_else(bad)?.record().clone();
        let wall = self.clip(g.face, edges, &wall_at, flats, &mut [], first)?;
        let ball = self.clip(ball_face, edges, &ball_at, flats, &mut [], first)?;
        let vs = Extent1d::new(v_wall.min(v_ball), v_wall.max(v_ball)).ok_or_else(bad)?;
        let over = m.band(&torus, vs).ok_or_else(bad)?;
        let round = (&torus, m.reach());
        let (cut, on) = self.meet_seams(&wall.dropped, round, over)?;
        let creases = self.creases(body, &wall, (&cut, &on), round, over, g, first)?;
        let a = wall.arcs.first().ok_or_else(bad)?;
        let sides = self.sides(&torus, &sides_from, a, first)?;
        let own = (m.wall, sides);
        let id = self.ring(g, m, x, [&wall, &ball], &creases, own, first)?;
        let gone = wall.dropped.iter().chain(&ball.dropped).chain(&cut);
        self.clear(edges.iter().chain(gone))?;
        for v in on.keys() {
            crate::insert::cover_ends(self.draft, self.cx.doc.resolution().zone().mm(), *v);
        }
        Ok(id)
    }

    /// Brings each edge between the two pieces of an outer face the wall's seam cuts
    /// ([`Groove::joints`]) to where the round meets it, both the rim's edges at its vertex being
    /// `dropped`: the round's section with the face is then one edge in each piece, the two
    /// ending there. Where the round crosses the edge, it is cut, and the piece from there to
    /// the wall goes with the rim's (the first answer). Where it meets the edge past the wall,
    /// the section dipping from the rim into the groove, the edge runs on to it (the second).
    fn meet_seams(
        &mut self,
        dropped: &[EdgeId],
        (torus, reach): (&Surface, f64),
        band: Extent2d,
    ) -> Result<(Vec<EdgeId>, BTreeMap<VertexId, RunOn>), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let (mut gone, mut on) = (Vec::new(), BTreeMap::new());
        for (v, joint) in self.joints.clone() {
            let past = |f: &FaceId| {
                dropped.iter().any(|e| {
                    self.draft
                        .edge(*e)
                        .is_some_and(|e| e.ends().contains(&v) && e.fins().any(|x| x.face == *f))
                })
            };
            if !joint.faces().iter().all(past) {
                continue;
            }
            let e = self.draft.edge(joint.edge).ok_or_else(bad)?;
            let at_start = e.ends()[0] == v;
            let EdgeShape::Curve { curve, interval } = e.geometry().shape.clone() else {
                return Err(bad());
            };
            match self.on_band(&curve, interval, torus, band)?.as_slice() {
                [] => {
                    on.insert(v, self.run_on(v, &joint, (torus, reach), band)?);
                }
                [t] => {
                    let (_, tail) = self.draft.split_edge(joint.edge, *t).map_err(|_| bad())?;
                    gone.push(if at_start { joint.edge } else { tail });
                }
                _ => return Err(bad()),
            }
        }
        Ok((gone, on))
    }

    /// `fbox`, the outer face `f`'s box carried on past it, held to the side the wall's seam cuts
    /// the face at ([`Groove::joints`]): past the edge there it is the other piece that the round
    /// meets, so this one's section ends on that edge. A NURBS face is carried on every way, a
    /// blend's across its section alone.
    fn up_to_joint(&self, f: FaceId, fbox: Extent2d) -> Option<Extent2d> {
        match self.joints.values().find_map(|j| j.on(f)) {
            Some(stand) => stand.keep(fbox),
            None => Some(fbox),
        }
    }

    /// Where `curve` over `interval` crosses the round's `band`, ascending; refused where it
    /// touches it or runs along it.
    fn on_band(
        &mut self,
        curve: &Curve,
        interval: Extent1d,
        torus: &Surface,
        band: Extent2d,
    ) -> Result<Vec<f64>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let hits = intersect_curve(
            curve,
            &interval,
            torus,
            &band,
            self.cx.doc.resolution(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            SurfaceError::Exhausted(x) => InsertError::Exhausted(x),
            SurfaceError::Stopped => InsertError::Stopped,
            _ => bad(),
        })?;
        hits.into_iter()
            .map(|h| match h {
                CurveSurfaceHit::Point {
                    t,
                    contact: Meets::Crossing,
                    ..
                } => Ok(t),
                _ => Err(bad()),
            })
            .collect()
    }

    /// The edge `joint` between the two pieces of one outer face, run on from its vertex
    /// `v` on the rim to where the round first meets it: along the first piece's surface, carried
    /// on past the rim ([`past_the_rim`]), on the parameter line the edge runs along
    /// ([`Joint`]). Refused where the new edge does not run along the second piece's line as
    /// well, on that piece's surface carried on.
    fn run_on(
        &mut self,
        v: VertexId,
        joint: &Joint,
        (torus, reach): (&Surface, f64),
        band: Extent2d,
    ) -> Result<RunOn, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let [(first, line), (second, mate)] = joint.sides;
        let faces = [first, second];
        let carried = |f: FaceId| -> Option<(Surface, Extent2d)> {
            let face = self.draft.face(f)?;
            Some(past_the_rim(&face.record().surface, face.uv_box()?, reach))
        };
        let [(surface, over), (other, _)] = [
            carried(faces[0]).ok_or_else(bad)?,
            carried(faces[1]).ok_or_else(bad)?,
        ];
        let net = match &surface {
            Surface::Nurbs(n) => Arc::clone(n),
            Surface::Procedural(p) => p
                .exact_net()
                .map(|_| Arc::clone(p.shared_net()))
                .ok_or_else(bad)?,
            _ => return Err(bad()),
        };
        // the edge's end on the first piece, and its way there
        let edge = self.draft.edge(joint.edge).ok_or_else(bad)?;
        let at_start = edge.ends()[0] == v;
        let (at, way) = self
            .draft
            .face(faces[0])
            .ok_or_else(bad)?
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .find(|u| u.edge == joint.edge)
            .and_then(|u| {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    return None;
                };
                let (t, side, sign) = if at_start {
                    (interval.min(), scx_nurbs::Approach::Above, -1.0)
                } else {
                    (interval.max(), scx_nurbs::Approach::Below, 1.0)
                };
                let jet = curve.jet::<1>(t, side);
                let [d] = jet.d;
                Some((jet.point, Vec2::new(d.x * sign, d.y * sign)))
            })
            .ok_or_else(bad)?;
        // along the line: its own parameter
        let free = |x: f64, y: f64| match line.axis {
            ParamAxis::U => y,
            ParamAxis::V => x,
        };
        let (from, way) = (free(at.x, at.y), free(way.x, way.y));
        if way == 0.0 {
            return Err(bad());
        }
        let row = net.iso(line.axis, line.at).map_err(|_| bad())?;
        let row = Curve::Nurbs(Arc::new(row));
        let up = way > 0.0;
        let (lo, hi) = (over.min(), over.max());
        let far = if up {
            free(hi.x, hi.y)
        } else {
            free(lo.x, lo.y)
        };
        let beyond = Extent1d::new(from.min(far), from.max(far)).ok_or_else(bad)?;
        let met = self.on_band(&row, beyond, torus, band)?;
        let t = *if up { met.first() } else { met.last() }.ok_or_else(bad)?;
        let end = self.draft.add_vertex(VertexRecord::new(row.point(t)))?;
        let ends = if up { [v, end] } else { [end, v] };
        let between = Extent1d::new(from.min(t), from.max(t)).ok_or_else(bad)?;
        let arc = self.edge(&row, between, ends, Origin::Edge(joint.edge))?;
        let away = if up { Sense::Forward } else { Sense::Reversed };
        let uses = [
            (faces[0], self.on(&surface, &arc, away)?),
            (faces[1], self.on(&other, &arc, away)?),
        ];
        let UseGeom::Pcurve { curve, interval } = &uses[1].1.geom else {
            return Err(bad());
        };
        if !mate.holds(curve, *interval, &other, self.tol) {
            return Err(bad());
        }
        Ok(RunOn { end, uses })
    }

    /// The round's face, one band of its torus (a chamfer's, of its cone) all the way round the
    /// axis, its seam at the frame's `x`: the wall's circle where the wall stands and `creases` between, and the
    /// sphere's circle. `top` is the seam's end off the sphere, `sides` the face's.
    #[allow(clippy::too_many_arguments)]
    fn ring(
        &mut self,
        g: &Groove,
        m: &Meridian,
        x: Vec3,
        [wall, ball]: [&Clipped; 2],
        creases: &[(Arc1, EdgeUse)],
        (top, sides): ([f64; 2], [ShellId; 2]),
        first: EdgeId,
    ) -> Result<FaceId, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let torus = m.surface(g, x).ok_or_else(bad)?;
        let v_wall = m.along(top).ok_or_else(bad)?;
        let v_ball = m.along(m.ball).ok_or_else(bad)?;
        let vs = Extent1d::new(v_wall.min(v_ball), v_wall.max(v_ball)).ok_or_else(bad)?;
        // the round's loop: the wall's circle and the creases counterclockwise, the seam, the
        // sphere's circle back, the seam back
        let mut uses = Vec::new();
        let mut at = wall.start;
        let mut arcs = wall.arcs.iter().peekable();
        let mut left: Vec<&(Arc1, EdgeUse)> = creases.iter().collect();
        loop {
            if let Some(a) = arcs.next_if(|a| a.ends[0] == at) {
                uses.push(self.on(&torus, a, Sense::Forward)?);
                at = a.ends[1];
            } else if let Some(k) = left.iter().position(|(a, _)| a.ends.contains(&at)) {
                let (a, u) = left.swap_remove(k);
                let forward = a.ends[0] == at;
                let mut u = u.clone();
                u.sense = if forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                uses.push(u);
                at = if forward { a.ends[1] } else { a.ends[0] };
            } else {
                return Err(bad());
            }
            if at == wall.start {
                break;
            }
        }
        if arcs.next().is_some() || !left.is_empty() {
            return Err(bad());
        }
        // the seam: the section at the frame's x
        let section = m.section(g, x).ok_or_else(bad)?;
        let from_wall = v_wall < v_ball;
        let ends = if from_wall {
            [wall.start, ball.start]
        } else {
            [ball.start, wall.start]
        };
        let seam = self.edge(&section, vs, ends, Origin::Edge(first))?;
        let (down, up) = if from_wall {
            (Sense::Forward, Sense::Reversed)
        } else {
            (Sense::Reversed, Sense::Forward)
        };
        uses.push(self.on(&torus, &seam, down)?);
        for a in ball.arcs.iter().rev() {
            uses.push(self.on(&torus, a, Sense::Reversed)?);
        }
        uses.push(self.on(&torus, &seam, up)?);
        if !crate::insert::fit_loop(&mut uses, 0, &torus) {
            return Err(bad());
        }
        crate::insert::turn_outer(&mut uses, &torus, g.face)?;
        let id = self
            .draft
            .add_face(FaceRecord::new(torus, sides, vec![LoopRecord::new(uses)]))?;
        self.draft.derive(id, Origin::Edge(first))?;
        Ok(id)
    }

    /// The face across the edge rounded from the wall: the sphere's.
    fn ball_face(&self, body: &Brep, g: &Groove, e: EdgeId) -> Result<FaceId, InsertError> {
        body.edge(e)
            .and_then(|e| e.fins().map(|f| f.face).find(|f| *f != g.face))
            .ok_or_else(|| self.bad.clone())
    }

    /// The sides of a face on `surface` smooth to the wall (`from`) along `a`.
    fn sides(
        &mut self,
        surface: &Surface,
        from: &FaceRecord,
        a: &Arc1,
        first: EdgeId,
    ) -> Result<[ShellId; 2], InsertError> {
        let normal = |s: &Surface, u: &EdgeUse| match &u.geom {
            UseGeom::Pcurve { curve, .. } => s.normal(curve.point(a.over.mid()), ABOVE),
            UseGeom::Point(_) => None,
        };
        let here = self.on(surface, a, Sense::Forward)?;
        let there = self.on(&from.surface, a, Sense::Forward)?;
        let (Some(here), Some(there)) = (normal(surface, &here), normal(&from.surface, &there))
        else {
            return Err(InsertError::Side { edge: first });
        };
        let [front, back] = from.sides;
        Ok(if Vec3::from(here).dot(Vec3::from(there)) >= 0.0 {
            [front, back]
        } else {
            [back, front]
        })
    }

    /// Removes those of `edges` no face uses any more, and their vertices left alone.
    fn clear<'e>(&mut self, edges: impl Iterator<Item = &'e EdgeId>) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let gone: BTreeSet<EdgeId> = edges.copied().collect();
        let mut ends = BTreeSet::new();
        for e in gone {
            let edge = self.draft.edge(e).ok_or_else(bad)?;
            if edge.fins().next().is_some() {
                continue;
            }
            ends.extend(edge.ends());
            self.draft.remove_edge(e).ok_or_else(bad)?;
        }
        for v in ends {
            if self
                .draft
                .vertex(v)
                .is_some_and(|v| v.edges().next().is_none())
            {
                self.draft.remove_vertex(v).ok_or_else(bad)?;
            }
        }
        Ok(())
    }

    /// Writes one groove's round with its rim kept: its faces, each rolled on the rim with the
    /// flat face whose rim that is.
    fn keep(
        &mut self,
        body: &Brep,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        edges: &[EdgeId],
        r: f64,
        stored: Option<Vec3>,
    ) -> Result<Vec<(FaceId, Option<On>)>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let from = middle(body, first).ok_or_else(bad)?;
        let m = Meridian::of(g, r, from).ok_or_else(bad)?;
        // azimuth 0 at the end of a run on the rim, a vertex of every face there
        let x = flats
            .values()
            .find_map(|f| {
                let t = f.crosses(m.wall[0], self.one)?;
                Some(f.out * f.off + f.along * t)
            })
            .or(stored)
            .and_then(crate::crease::unit)
            .ok_or_else(|| concave(self.bad))?;
        let wall_at = m
            .contact(g, x, m.wall, 2.0 * g.major - m.wall[0])
            .ok_or_else(bad)?;
        let ball_at = m.contact(g, x, m.ball, -m.ball[0]).ok_or_else(bad)?;
        let ball_face = self.ball_face(body, g, first)?;
        let wall_from = self.draft.face(g.face).ok_or_else(bad)?.record().clone();
        let wall = self.clip(g.face, edges, &wall_at, flats, &mut [], first)?;
        let runs = self.runs(g, flats, &wall, r)?;

        // the ball on each run, and the sections it leaves and joins the torus in, by their
        // vertices on the rim
        let mut nets: Vec<(Run, RimNet)> = Vec::with_capacity(runs.len());
        let mut rails: Vec<Rail> = Vec::with_capacity(runs.len());
        let mut sections: BTreeMap<VertexId, Arc1> = BTreeMap::new();
        for run in runs {
            let up = m.wall[1].signum();
            let (within, stop) = (0.25 * self.tol, self.cx.stop);
            let net =
                match &run.turn {
                    Turn::Flat(flat) => OnRim::new(g, *flat, r, up, run.over)
                        .ok_or_else(bad)?
                        .net(g.centre, run.over, within, self.budget, stop)?,
                    Turn::Stored(_, on) => on.net(g.centre, run.over, within, self.budget, stop)?,
                };
            let net = net.ok_or_else(bad)?;
            let mut feet = [run.ends[0]; 2];
            for ((foot, v), section) in feet.iter_mut().zip(run.ends).zip(&net.ends) {
                let curve = Curve::Nurbs(Arc::clone(section));
                *foot = self.draft.add_vertex(VertexRecord::new(curve.point(0.0)))?;
                let over = Extent1d::new(0.0, 1.0).ok_or_else(bad)?;
                let arc = self.edge(&curve, over, [*foot, v], Origin::Edge(first))?;
                if sections.insert(v, arc).is_some() {
                    return Err(bad());
                }
            }
            let azimuth = |v: VertexId| {
                let a = self.draft.vertex(v).map(|v| wall_at.azimuth(v.point()));
                a.ok_or_else(bad)
            };
            let [a, b] = [azimuth(run.ends[0])?, azimuth(run.ends[1])?];
            let zero = |a: f64| near(a).abs() * wall_at.radius <= self.tol;
            let at = [if zero(a) { 0.0 } else { a }, if zero(b) { TAU } else { b }];
            if at[0] >= at[1] {
                return Err(bad());
            }
            rails.push(Rail {
                curve: Curve::Nurbs(Arc::clone(&net.rail)),
                over: run.over,
                at,
                ends: feet,
                gap: net.gap,
                arcs: Vec::new(),
            });
            nets.push((run, net));
        }
        let ball = self.clip(ball_face, edges, &ball_at, flats, &mut rails, first)?;

        let mut faces = Vec::new();
        // the torus over each piece of the wall left
        let round_at = Frame::new(g.centre + g.axis * m.centre[1], g.axis, x).ok_or_else(bad)?;
        let torus = Surface::Torus(
            Torus::new(
                round_at,
                Length::from_mm(m.centre[0]),
                Length::from_mm(r),
                Sense::Forward,
            )
            .map_err(|_| bad())?,
        );
        let mut sides = None;
        for piece in wall
            .arcs
            .chunk_by(|a, b| a.ends[1] == b.ends[0] && !sections.contains_key(&b.ends[0]))
        {
            let (Some(a), Some(z)) = (piece.first(), piece.last()) else {
                continue;
            };
            let (Some(back), Some(down)) = (sections.get(&a.ends[0]), sections.get(&z.ends[1]))
            else {
                return Err(bad());
            };
            let (back, down) = (back.clone(), down.clone());
            let mut uses = Vec::new();
            for a in piece {
                uses.push(self.on(&torus, a, Sense::Forward)?);
            }
            uses.push(self.on(&torus, &down, Sense::Reversed)?);
            // the sphere's circle back, between the two feet
            let (lo, hi) = (back.ends[0], down.ends[0]);
            let from = ball.arcs.iter().position(|a| a.ends[0] == lo);
            let to = ball.arcs.iter().position(|a| a.ends[1] == hi);
            let under = from
                .zip(to)
                .and_then(|(p, q)| ball.arcs.get(p..=q))
                .ok_or_else(bad)?;
            for a in under.iter().rev() {
                uses.push(self.on(&torus, a, Sense::Reversed)?);
            }
            uses.push(self.on(&torus, &back, Sense::Forward)?);
            let own = match sides {
                Some(s) => s,
                None => self.sides(&torus, &wall_from, a, first)?,
            };
            sides = Some(own);
            let id = self.face(&torus, uses, own, g.face, first)?;
            faces.push((id, None));
        }
        let sides = sides.ok_or_else(bad)?;
        let smooth = FaceRecord::new(torus, sides, Vec::new());
        let mut joints: Vec<EdgeId> = Vec::new();
        for ((run, net), rail) in nets.iter().zip(&rails) {
            let surface = Surface::Nurbs(Arc::clone(&net.surface));
            let mut uses = Vec::new();
            let mut on = On::Rim(run.face());
            if run.flat().is_some_and(|f| f.lead > 0.0) {
                let Crests {
                    arcs: crests,
                    joints: ends,
                } = self.onto_rounds(run, net, first)?;
                joints.extend(ends);
                for (a, _) in &crests {
                    let along = line(
                        a,
                        Sense::Forward,
                        Point2::new(0.0, 1.0),
                        Vec2::new(1.0, 0.0),
                    );
                    uses.push(along.ok_or_else(bad)?);
                }
                let (a, face) = crests.first().ok_or_else(bad)?;
                on = On::Round(*face, self.by_angle(body, g, first, run, *face, a)?);
            } else {
                for e in &run.rim {
                    uses.push(self.on_net(g, run, net, e)?);
                }
            }
            let end = |k: usize| run.ends.get(k).and_then(|v| sections.get(v));
            let (Some(back), Some(down)) = (end(0), end(1)) else {
                return Err(bad());
            };
            let across = Vec2::new(0.0, 1.0);
            let far = Point2::new(run.over.max(), 0.0);
            let start = Point2::new(run.over.min(), 0.0);
            uses.push(line(down, Sense::Reversed, far, across).ok_or_else(bad)?);
            for a in rail.arcs.iter().rev() {
                let along = line(a, Sense::Reversed, Point2::ORIGIN, Vec2::new(1.0, 0.0));
                uses.push(along.ok_or_else(bad)?);
            }
            uses.push(line(back, Sense::Forward, start, across).ok_or_else(bad)?);
            let back = back.clone();
            let sides = self.sides(&surface, &smooth, &back, first)?;
            let id = self.face(&surface, uses, sides, g.face, first)?;
            faces.push((id, Some(on)));
        }
        let gone = edges.iter().chain(&wall.dropped).chain(&ball.dropped);
        self.clear(gone.chain(&joints))?;
        Ok(faces)
    }

    /// Writes one groove's round with its rim's own round giving way: its torus, and over each
    /// run where the wall is gone the rim's ball rolling on it and on the flat face, in the
    /// place of the middle of the rim's round.
    fn merge(
        &mut self,
        body: &Brep,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        edges: &[EdgeId],
        r: f64,
    ) -> Result<Vec<(FaceId, Option<On>)>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let from = middle(body, first).ok_or_else(bad)?;
        let m = Meridian::of(g, r, from).ok_or_else(bad)?;
        // azimuth 0 at the end of a run, a vertex of the round there
        let x = flats
            .values()
            .find_map(|f| {
                let t = f.crosses(m.wall[0], self.one)?;
                Some(f.out * f.off + f.along * t)
            })
            .and_then(crate::crease::unit)
            .ok_or_else(bad)?;
        let wall_at = m
            .contact(g, x, m.wall, 2.0 * g.major - m.wall[0])
            .ok_or_else(bad)?;
        let ball_at = m.contact(g, x, m.ball, -m.ball[0]).ok_or_else(bad)?;
        let ball_face = self.ball_face(body, g, first)?;
        let wall_from = self.draft.face(g.face).ok_or_else(bad)?.record().clone();
        let wall = self.clip(g.face, edges, &wall_at, flats, &mut [], first)?;
        let runs = self.runs(g, flats, &wall, r)?;
        let ball = self.clip(ball_face, edges, &ball_at, flats, &mut [], first)?;
        let torus = Surface::Torus(m.torus(g, x, r).ok_or_else(bad)?);

        let mut gone: Vec<EdgeId> = Vec::new();
        let mut creases = Vec::new();
        let mut faces = Vec::new();
        for run in runs {
            let flat = *run.flat().ok_or_else(bad)?;
            let on = OnRing {
                flat,
                axis: g.axis,
                circle: m.centre,
                r,
                up: m.wall[1].signum(),
            };
            let within = 0.25 * self.tol;
            let net = on
                .net(g.centre, run.over, within, self.budget, self.cx.stop)?
                .ok_or_else(bad)?;
            let rail = Curve::Nurbs(Arc::clone(&net.rail));
            let foot = self.edge(&rail, run.over, run.ends, Origin::Edge(first))?;
            let on_torus = self.on(&torus, &foot, Sense::Forward)?;
            let (id, dropped) = self.give_way(g, &run, &net, &foot)?;
            creases.push((foot, on_torus.clone()));
            gone.extend(dropped);
            let UseGeom::Pcurve { curve: rail, .. } = on_torus.geom else {
                return Err(bad());
            };
            let at = OnRingAt {
                round: run.rim.first().ok_or_else(bad)?.face,
                flat,
                torus: torus.clone(),
                rail,
                over: run.over,
            };
            faces.push((id, Some(On::Ring(Box::new(at)))));
        }
        let a = wall.arcs.first().ok_or_else(bad)?;
        let sides = self.sides(&torus, &wall_from, a, first)?;
        let own = (m.wall, sides);
        let id = self.ring(g, &m, x, [&wall, &ball], &creases, own, first)?;
        faces.insert(0, (id, None));
        let old = edges.iter().chain(&wall.dropped).chain(&ball.dropped);
        self.clear(old.chain(&gone))?;
        Ok(faces)
    }

    /// Puts `net` in the place of the middle of the rim's round over `run`, its side on the
    /// junction's round written as `foot`: the rim's round is cut at the net's two end sections
    /// and the flat face's edge between them replaced by the net's. The new face, and the edges
    /// no face uses any more.
    fn give_way(
        &mut self,
        g: &Groove,
        run: &Run,
        net: &RimNet,
        foot: &Arc1,
    ) -> Result<(FaceId, Vec<EdgeId>), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mut rounds: Vec<FaceId> = run.rim.iter().map(|p| p.face).collect();
        rounds.dedup();
        let from = Origin::Face(*rounds.first().ok_or_else(bad)?);
        let flat = *run.flat().ok_or_else(bad)?;
        // the rim's rounds' edges on the flat face
        let top = |w: &Self| -> Vec<(EdgeId, Curve, Extent1d)> {
            let Some(f) = w.draft.face(flat.face) else {
                return Vec::new();
            };
            let uses = f.record().loops.iter().flat_map(|l| &l.uses);
            uses.filter_map(|u| w.draft.edge(u.edge))
                .filter(|e| e.fins().any(|x| rounds.contains(&x.face)))
                .filter_map(|e| match e.geometry().shape.clone() {
                    EdgeShape::Curve { curve, interval } => Some((e.id(), curve, interval)),
                    EdgeShape::Collapsed => None,
                })
                .collect()
        };
        // each end section, from the wall's vertex to the flat face's edge at the same offset
        let mut sections: Vec<Arc1> = Vec::with_capacity(2);
        let ends = [run.over.min(), run.over.max()].into_iter().zip(run.ends);
        for ((t, low), section) in ends.zip(&net.ends) {
            let plane = Frame::new(g.centre + flat.along * t, flat.along, flat.out);
            let plane = plane.ok_or_else(bad)?;
            let mut at = None;
            for (e, curve, interval) in top(self) {
                let reach = 4.0 * (g.major + g.minor);
                for (s, _) in self.meets(&curve, interval, plane, reach)? {
                    if at.replace((e, s)).is_some() {
                        return Err(bad());
                    }
                }
            }
            let (e, s) = at.ok_or_else(bad)?;
            let (high, _) = self.draft.split_edge(e, s).map_err(|_| bad())?;
            let over = Extent1d::new(0.0, 1.0).ok_or_else(bad)?;
            let curve = Curve::Nurbs(Arc::clone(section));
            sections.push(self.edge(&curve, over, [low, high], from)?);
        }
        let [back, down] = <[Arc1; 2]>::try_from(sections).map_err(|_| bad())?;
        let mut gone: Vec<EdgeId> = top(self)
            .into_iter()
            .filter(|(_, c, over)| {
                let t = (c.point(over.mid()) - g.centre).dot(flat.along);
                run.over.min() < t && t < run.over.max()
            })
            .map(|(e, _, _)| e)
            .collect();
        let crest = Curve::Nurbs(Arc::clone(&net.crest));
        let high = self.edge(&crest, run.over, [back.ends[1], down.ends[1]], from)?;
        self.replace(flat.face, &gone, &high)?;
        // the edges between two of the rim's rounds go whole: from the wall to the flat face
        for p in run.rim.windows(2) {
            let [p, q] = p else { continue };
            if p.face == q.face {
                continue;
            }
            let v = self.draft.vertex(p.ends[1]).ok_or_else(bad)?;
            let joint = v.edges().find(|e| {
                let on = |f: FaceId| e.fins().any(|x| x.face == f);
                on(p.face) && on(q.face)
            });
            gone.push(joint.ok_or_else(bad)?.id());
        }
        gone.extend(run.rim.iter().map(|p| p.edge));
        let was = {
            let f = rounds.first().and_then(|f| self.draft.face(*f));
            f.ok_or_else(bad)?.record().clone()
        };
        for f in &rounds {
            self.cut_round(*f, &gone, [&back, &down])?;
        }

        let surface = Surface::Nurbs(Arc::clone(&net.surface));
        let (along, across) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        let (lo, hi) = (run.over.min(), run.over.max());
        let uses = [
            line(foot, Sense::Forward, Point2::ORIGIN, along),
            line(&down, Sense::Forward, Point2::new(hi, 0.0), across),
            line(&high, Sense::Reversed, Point2::new(0.0, 1.0), along),
            line(&back, Sense::Reversed, Point2::new(lo, 0.0), across),
        ];
        let uses = uses.into_iter().collect::<Option<Vec<_>>>();
        let mut uses = uses.ok_or_else(bad)?;
        let edge = *gone.last().ok_or_else(bad)?;
        let sides = self.sides(&surface, &was, &back, edge)?;
        if !crate::insert::fit_loop(&mut uses, 0, &surface) {
            return Err(bad());
        }
        crate::insert::turn_outer(&mut uses, &surface, flat.face)?;
        let record = FaceRecord::new(surface, sides, vec![LoopRecord::new(uses)]);
        let id = self.draft.add_face(record)?;
        self.draft.derive(id, from)?;
        Ok((id, gone))
    }

    /// Cuts the rim's round `face` where its uses of `gone` go: each run of its uses left is
    /// closed by one of `sections` into a face of its own.
    fn cut_round(
        &mut self,
        face: FaceId,
        gone: &[EdgeId],
        sections: [&Arc1; 2],
    ) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let rec = self.draft.face(face).ok_or_else(bad)?.record().clone();
        let [l] = rec.loops.as_slice() else {
            return Err(bad());
        };
        let is_gone = |u: &EdgeUse| gone.contains(&u.edge);
        let k = l.uses.iter().position(is_gone).ok_or_else(bad)?;
        let mut uses = l.uses.clone();
        uses.rotate_left(k);
        let mut loops = Vec::new();
        for left in uses.split(is_gone).filter(|x| !x.is_empty()) {
            let end = |u: Option<&EdgeUse>, last: bool| {
                let u = u.ok_or_else(bad)?;
                let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                let forward = u.sense == Sense::Forward;
                Ok::<_, InsertError>(if forward == last { b } else { a })
            };
            let (a, b) = (end(left.first(), false)?, end(left.last(), true)?);
            let closing = sections.into_iter().find_map(|s| {
                if s.ends == [b, a] {
                    Some((s, Sense::Forward))
                } else {
                    (s.ends == [a, b]).then_some((s, Sense::Reversed))
                }
            });
            let (s, sense) = closing.ok_or_else(bad)?;
            let mut own = left.to_vec();
            own.push(self.on(&rec.surface, s, sense)?);
            if !crate::insert::fit_loop(&mut own, 0, &rec.surface) {
                return Err(bad());
            }
            loops.push(LoopRecord::new(own));
        }
        let mut loops = loops.into_iter();
        let kept = loops.next().ok_or_else(bad)?;
        self.draft
            .edit_face(face, |r| r.loops = vec![kept])
            .ok_or_else(bad)?;
        for l in loops {
            let mut r = rec.clone();
            r.loops = vec![l];
            let id = self.draft.add_face(r)?;
            self.draft.derive(id, Origin::Face(face))?;
        }
        Ok(())
    }

    /// A new face of the round, its one loop `uses`.
    fn face(
        &mut self,
        surface: &Surface,
        mut uses: Vec<EdgeUse>,
        sides: [ShellId; 2],
        wall: FaceId,
        first: EdgeId,
    ) -> Result<FaceId, InsertError> {
        if !crate::insert::fit_loop(&mut uses, 0, surface) {
            return Err(self.bad.clone());
        }
        crate::insert::turn_outer(&mut uses, surface, wall)?;
        let record = FaceRecord::new(surface.clone(), sides, vec![LoopRecord::new(uses)]);
        let id = self.draft.add_face(record)?;
        self.draft.derive(id, Origin::Edge(first))?;
        Ok(id)
    }

    /// The runs of the rim the wall's circle has left, each on one flat face.
    fn runs(
        &self,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        wall: &Clipped,
        r: f64,
    ) -> Result<Vec<Run>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mut pieces: Vec<(Flat, RimPiece)> = Vec::new();
        let mut stored: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>> = BTreeMap::new();
        for e in &wall.dropped {
            let edge = self.draft.edge(*e).ok_or_else(bad)?;
            // the wall's own seam is on no other face
            let Some(face) = edge.fins().map(|f| f.face).next() else {
                continue;
            };
            let Some(flat) = flats.get(&face).copied() else {
                // the pieces the wall's seam cut one face into are one run, by the first
                let cut = self.joints.values().find(|j| j.on(face).is_some());
                let by = cut.map_or(face, |j| j.sides[0].0);
                stored.entry(by).or_default().push((*e, face));
                continue;
            };
            let [a, b] = edge.ends();
            let at = |v: VertexId| {
                let p = self.draft.vertex(v).map(scx_brep::Vertex::point);
                p.map(|p| flat.offset(p - g.centre)).ok_or_else(bad)
            };
            let (s, t) = (at(a)?, at(b)?);
            let (at, ends) = if s < t {
                ([s, t], [a, b])
            } else {
                ([t, s], [b, a])
            };
            let edge = *e;
            pieces.push((
                flat,
                RimPiece {
                    edge,
                    face,
                    at,
                    slip: 0.0,
                    cut: 0.0,
                    ends,
                },
            ));
        }
        pieces.sort_by(|(f, p), (g, q)| {
            let by_face = f.face.cmp(&g.face);
            by_face.then(p.at[0].total_cmp(&q.at[0]))
        });
        let mut out: Vec<Run> = Vec::new();
        for (flat, piece) in pieces {
            if let Some(run) = out.last_mut()
                && run.face() == flat.face
                && run.ends[1] == piece.ends[0]
            {
                run.over = Extent1d::new(run.over.min(), piece.at[1]).ok_or_else(bad)?;
                run.ends[1] = piece.ends[1];
                run.rim.push(piece);
            } else {
                out.push(Run {
                    turn: Turn::Flat(flat),
                    over: Extent1d::new(piece.at[0], piece.at[1]).ok_or_else(bad)?,
                    ends: piece.ends,
                    rim: vec![piece],
                });
            }
        }
        for (face, edges) in stored {
            self.stored_runs(g, face, edges, r, &mut out)?;
        }
        Ok(out)
    }

    /// The runs of the rim's dropped edges `left` at the outer face `face`, each edge with the
    /// piece of it there (the wall's seam may cut it, [`Groove::joints`]), by their stored
    /// curves one after another, scaled to run on at one speed. Refused as [`RollWhy::Concave`]
    /// where the ball is not between the wall's normal and the face's.
    fn stored_runs(
        &self,
        g: &Groove,
        face: FaceId,
        mut left: Vec<(EdgeId, FaceId)>,
        r: f64,
        out: &mut Vec<Run>,
    ) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mut normals: Option<Vec3<Ivl>> = None;
        for (e, on) in &left {
            let n = self.outward(g, *on, &[*e])?;
            normals = Some(normals.map_or(n, |m| {
                Vec3::new(m.x.hull(n.x), m.y.hull(n.y), m.z.hull(n.z))
            }));
        }
        let normals = normals.ok_or_else(bad)?;
        // the edge's ends and speeds there by ascending azimuth, whether that is its own sense
        let ends = |e: EdgeId| -> Option<([VertexId; 2], [f64; 2], bool)> {
            let edge = self.draft.edge(e)?;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return None;
            };
            let ([a, b], over) = (edge.ends(), [interval.min(), interval.max()]);
            let [p, q] = over.map(|t| curve.point(t) - g.centre);
            let speeds = over.map(|t| curve.jet::<1>(t, scx_nurbs::Approach::Above).d[0].length());
            let [s, t] = speeds;
            Some(if g.axis.dot(p.cross(q)) > 0.0 {
                ([a, b], [s, t], true)
            } else {
                ([b, a], [t, s], false)
            })
        };
        while !left.is_empty() {
            let all: Vec<_> = left
                .iter()
                .map(|(e, _)| ends(*e))
                .collect::<Option<_>>()
                .ok_or_else(bad)?;
            // the edge no other one runs into
            let k = all
                .iter()
                .position(|(v, ..)| !all.iter().any(|(w, ..)| w[1] == v[0]))
                .ok_or_else(bad)?;
            let (mut at, mut rate, mut speed) = (0.0, 1.0, None::<f64>);
            let (mut spans, mut rim): (Vec<RimSpan>, Vec<RimPiece>) = (Vec::new(), Vec::new());
            let mut next = Some(k);
            while let Some(k) = next {
                let (e, face) = left.swap_remove(k);
                let (v, [s0, s1], forward) = ends(e).ok_or_else(bad)?;
                if let Some(last) = speed {
                    rate *= s0 / last;
                }
                speed = Some(s1);
                let Some(EdgeShape::Curve { curve, interval }) =
                    self.draft.edge(e).map(|x| x.geometry().shape.clone())
                else {
                    return Err(bad());
                };
                let to = at + rate * (interval.max() - interval.min());
                let (own, slip, cut) =
                    pieces(&curve, interval, (at, rate, forward), normals).ok_or_else(bad)?;
                spans.extend(own);
                rim.push(RimPiece {
                    edge: e,
                    face,
                    at: [at, to],
                    slip,
                    cut,
                    ends: v,
                });
                at = to;
                next = left
                    .iter()
                    .position(|(x, _)| ends(*x).is_some_and(|(w, ..)| w[0] == v[1]));
            }
            let ends = [
                rim.first().ok_or_else(bad)?.ends[0],
                rim.last().ok_or_else(bad)?.ends[1],
            ];
            let on = OnCurve::new(g, spans, r).ok_or_else(|| concave(self.bad))?;
            out.push(Run {
                over: on.run().ok_or_else(bad)?,
                turn: Turn::Stored(face, on),
                ends,
                rim,
            });
        }
        Ok(())
    }

    /// The normals of the outer face `face`, or a positive multiple of each, out of the
    /// material, over all of it.
    ///
    /// Out is the side the wall's void is not on: the wall's normal into the groove and the
    /// face's leave the edge's material between them, so where a point of the rim moves along
    /// the wall away from the ball it goes out through the face.
    fn outward(
        &self,
        g: &Groove,
        face: FaceId,
        edges: &[EdgeId],
    ) -> Result<Vec3<Ivl>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let f = self.draft.face(face).ok_or_else(bad)?;
        let fbox = f.uv_box().ok_or_else(bad)?;
        let n = f.record().surface.normal_over(fbox);
        let n = n.ok_or_else(|| concave(self.bad))?;
        let e = edges
            .first()
            .and_then(|e| self.draft.edge(*e))
            .ok_or_else(bad)?;
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            return Err(bad());
        };
        // along the wall from the sphere towards the rim, square to the wall's normal
        let q = curve.point(interval.mid()) - g.centre;
        let x = crate::crease::unit(q - g.axis * q.dot(g.axis)).ok_or_else(bad)?;
        let wall = crate::crease::unit(x * g.major - q).ok_or_else(bad)?;
        let away = q - (g.ball.0 - g.centre);
        let along = away - wall * away.dot(wall);
        let toward = n.dot(along.map(Ivl::from));
        if toward.is_positive() {
            Ok(n)
        } else if (Ivl::from(0.0) - toward).is_positive() {
            Ok(n * Ivl::from(-1.0))
        } else {
            Err(concave(self.bad))
        }
    }

    /// Where the contact of `m` leaves the wall over the rim of an outer face that is not one of
    /// `flats`: from the axis to one such point; `None` where it does not.
    fn leaves(
        &mut self,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        m: &Meridian,
    ) -> Result<Option<Vec3>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let any = Frame::toward_first(g.centre, g.axis, &[Vec3::X, Vec3::Y]).ok_or_else(bad)?;
        let x = Vec3::from(any.x());
        let other = 2.0 * g.major - m.wall[0];
        let at = m.contact(g, x, m.wall, other).ok_or_else(bad)?;
        let edges: BTreeSet<EdgeId> = {
            let wall = self.draft.face(g.face).ok_or_else(bad)?;
            wall.record()
                .loops
                .iter()
                .flat_map(|l| l.uses.iter().map(|u| u.edge))
                .collect()
        };
        for e in edges {
            let edge = self.draft.edge(e).ok_or_else(bad)?;
            let across = edge.fins().map(|f| f.face).find(|f| *f != g.face);
            let EdgeShape::Curve { curve, interval } = edge.geometry().shape.clone() else {
                continue;
            };
            let p = curve.point(interval.mid());
            // the sphere's edges and the wall's seams bound no rim
            let ball = ((p - g.ball.0).length() - g.ball.1).abs() <= self.tol;
            if across.is_none_or(|f| flats.contains_key(&f)) || ball || !g.beside(p) {
                continue;
            }
            if let Some(t) = self.crossings(&curve, interval, &at, None)?.first() {
                return Ok(Some({
                    let w = curve.point(*t) - g.centre;
                    w - g.axis * w.dot(g.axis)
                }));
            }
        }
        Ok(None)
    }

    /// Writes the ball's contact on the rim's round over `run` into that round's faces, in the
    /// place of the dropped edges: its edges, each with its face, and the pieces of the edges
    /// between two of them no face uses any more. Where the round is several
    /// faces (cut at the wall's seam), the edge between two is cut where the contact crosses
    /// it, in its own plane, and its end on the wall goes.
    fn onto_rounds(
        &mut self,
        run: &Run,
        net: &RimNet,
        first: EdgeId,
    ) -> Result<Crests, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let crest = Curve::Nurbs(Arc::clone(&net.crest));
        let mut out = Vec::new();
        let mut gone: Vec<EdgeId> = run.rim.iter().map(|p| p.edge).collect();
        let mut joints = Vec::new();
        let mut from = (run.over.min(), run.ends[0]);
        let mut parts: Vec<(FaceId, Extent1d, [VertexId; 2])> = Vec::new();
        for p in run.rim.windows(2) {
            let [p, q] = p else { continue };
            if p.face == q.face {
                continue;
            }
            let joint = self
                .draft
                .vertex(p.ends[1])
                .ok_or_else(bad)?
                .edges()
                .find(|e| {
                    let on = |f: FaceId| e.fins().any(|x| x.face == f);
                    on(p.face) && on(q.face)
                })
                .map(scx_brep::Edge::id)
                .ok_or_else(bad)?;
            let (s, v, end) = self.cut_joint(joint, p.ends[1], &crest, run, net)?;
            gone.push(end);
            joints.push(end);
            let over = Extent1d::new(from.0, s).ok_or_else(bad)?;
            parts.push((p.face, over, [from.1, v]));
            from = (s, v);
        }
        let last = run.rim.last().ok_or_else(bad)?.face;
        let over = Extent1d::new(from.0, run.over.max()).ok_or_else(bad)?;
        parts.push((last, over, [from.1, run.ends[1]]));
        for (face, over, ends) in parts {
            let arc = self.edge(&crest, over, ends, Origin::Edge(first))?;
            self.replace(face, &gone, &arc)?;
            out.push((arc, face));
        }
        Ok(Crests { arcs: out, joints })
    }

    /// Cuts the edge `joint` between two faces of the rim's round where `crest` crosses it: the
    /// crest's parameter there, the new vertex, and the piece ending at `on_wall`.
    fn cut_joint(
        &mut self,
        joint: EdgeId,
        on_wall: VertexId,
        crest: &Curve,
        run: &Run,
        net: &RimNet,
    ) -> Result<(f64, VertexId, EdgeId), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let e = self.draft.edge(joint).ok_or_else(bad)?;
        let at_start = e.ends()[0] == on_wall;
        let off = e
            .geometry()
            .accuracy
            .as_ref()
            .map_or(self.tol, |r| r.acc.length().mm().max(self.tol));
        let EdgeShape::Curve { curve, interval } = e.geometry().shape.clone() else {
            return Err(bad());
        };
        // the section's plane, by its ends and middle
        let [p, q, m] = [interval.min(), interval.max(), interval.mid()].map(|t| curve.point(t));
        let x = crate::crease::unit(q - p).ok_or_else(bad)?;
        let z = crate::crease::unit(x.cross(m - p)).ok_or_else(bad)?;
        let plane = Frame::new(p, z, x).ok_or_else(bad)?;
        let reach = 4.0 * (q - p).length();
        for (s, point) in self.meets(crest, run.over, plane, reach)? {
            let scx_curve::Inversion::Inside(f) = curve
                .invert_within(point, Some(&interval), self.budget, self.cx.stop)
                .map_err(|e| match e {
                    CurveError::Exhausted(x) => InsertError::Exhausted(x),
                    CurveError::Stopped => InsertError::Stopped,
                    _ => bad(),
                })?
            else {
                continue;
            };
            if (curve.point(f.at) - point).length() > net.gap + off + self.tol {
                continue;
            }
            let (v, tail) = self.draft.split_edge(joint, f.at).map_err(|_| bad())?;
            return Ok((s, v, if at_start { joint } else { tail }));
        }
        Err(bad())
    }

    /// Puts `arc` in `face`'s loop in the place of the uses of `gone`, one run between the
    /// arc's ends.
    fn replace(&mut self, face: FaceId, gone: &[EdgeId], arc: &Arc1) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let rec = self.draft.face(face).ok_or_else(bad)?.record().clone();
        let mut loops = rec.loops;
        let is_gone = |u: &EdgeUse| gone.contains(&u.edge);
        let mut hit = loops.iter_mut().filter(|l| l.uses.iter().any(is_gone));
        let (Some(l), None) = (hit.next(), hit.next()) else {
            return Err(bad());
        };
        let n = l.uses.len();
        let at = |i: usize| l.uses.get(i % n).is_some_and(is_gone);
        let k = (0..n).find(|&k| at(k) && !at(k + n - 1)).ok_or_else(bad)?;
        l.uses.rotate_left(k);
        let many = l.uses.iter().take_while(|u| is_gone(u)).count();
        if l.uses.iter().skip(many).any(is_gone) {
            return Err(bad());
        }
        let u = l.uses.first().ok_or_else(bad)?;
        let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
        let from = if u.sense == Sense::Forward { a } else { b };
        let sense = if from == arc.ends[0] {
            Sense::Forward
        } else if from == arc.ends[1] {
            Sense::Reversed
        } else {
            return Err(bad());
        };
        let put = self.on(&rec.surface, arc, sense)?;
        l.uses.splice(..many, [put]);
        if !crate::insert::fit_loop(&mut l.uses, 0, &rec.surface) {
            return Err(bad());
        }
        self.draft
            .edit_face(face, |r| r.loops = loops)
            .ok_or_else(bad)
    }

    /// The contact on the round `face` by the parameter of the edge rounded, `first`, a circle
    /// about the axis: the seed of the definition's foot there, linear between stations.
    fn by_angle(
        &mut self,
        body: &Brep,
        g: &Groove,
        first: EdgeId,
        run: &Run,
        face: FaceId,
        a: &Arc1,
    ) -> Result<Curve2, InsertError> {
        const STATIONS: u32 = 16;
        let refused = self.bad;
        let bad = || refused.clone();
        let surface = {
            let f = self.draft.face(face).ok_or_else(bad)?;
            f.record().surface.clone()
        };
        let UseGeom::Pcurve { curve, .. } = self.on(&surface, a, Sense::Forward)?.geom else {
            return Err(bad());
        };
        let Some(EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        }) = body.edge(first).map(|e| e.shape().clone())
        else {
            return Err(bad());
        };
        let (o, zero, quarter) = (
            c.frame().origin(),
            Vec3::from(c.frame().x()),
            // the way the circle's own parameter runs
            Curve::Circle(c).point(std::f64::consts::FRAC_PI_2) - c.frame().origin(),
        );
        let flat = *run.flat().ok_or_else(bad)?;
        let angle = |t: f64| {
            let w = g.centre + flat.out * flat.off + flat.along * t - o;
            fmath::atan2(w.dot(quarter) / c.radius().mm(), w.dot(zero))
        };
        // on the edge's turn at the run's middle, and from there on without a jump
        let middle = near(angle(a.over.mid()) - interval.mid()) + interval.mid();
        let mut at: Vec<(f64, [f64; 2])> = Vec::new();
        for k in 0..=STATIONS {
            let share = f64::from(k) / f64::from(STATIONS);
            let t = a.over.min() + (a.over.max() - a.over.min()) * share;
            let angle = near(angle(t) - middle) + middle;
            let uv = curve.point(t);
            at.push((angle, [uv.x, uv.y]));
        }
        seeded(at).ok_or_else(bad)
    }

    /// The use of the rim's edge `e` on its run's net, at `v = 1`: the edge's offset along the
    /// flat is a spline of the edge's own knots, so the two run in step.
    fn on_net(
        &mut self,
        g: &Groove,
        run: &Run,
        net: &RimNet,
        piece: &RimPiece,
    ) -> Result<EdgeUse, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let e = piece.edge;
        let edge = self.draft.edge(e).ok_or_else(bad)?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(bad());
        };
        let off = edge
            .geometry()
            .accuracy
            .as_ref()
            .map_or(self.tol, |r| r.acc.length().mm().max(self.tol));
        // the net's side is the edge's own curve, its parameter scaled
        let Some(flat) = run.flat() else {
            let forward = edge.ends() == piece.ends;
            let sense = if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let geom = UseGeom::Pcurve {
                curve: in_step(*interval, piece.at, forward).ok_or_else(bad)?,
                interval: *interval,
            };
            let mut u = EdgeUse::new(e, sense, geom);
            // beside the net's gap: the way along the rim the scaling's rounding makes, how far
            // the pieces are from the stored curve, and the rounding of a point of either
            let p = curve.point(interval.mid());
            let size = p.x.abs().max(p.y.abs()).max(p.z.abs()) + g.major + g.minor;
            let scaled = Ivl::from(piece.slip) * Ivl::from(net.speed)
                + Ivl::from(piece.cut)
                + Ivl::from(256.0 * f64::EPSILON * size);
            if !scaled.is_finite() || scaled.mag() > 0.25 * self.tol {
                return Err(bad());
            }
            let bound = (Ivl::from(net.gap) + scaled).mag();
            u.bound = crate::insert::use_bound(Some(bound)).map_err(|_| bad())?;
            return Ok(u);
        };
        let offset = |p: Point3| (p - g.centre).dot(flat.along);
        let sense = if offset(curve.point(interval.min())) < offset(curve.point(interval.max())) {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let Curve::Nurbs(n) = curve else {
            return Err(bad());
        };
        let points = n
            .points()
            .iter()
            .map(|&[x, y, z]| [offset(Point3::new(x, y, z)), 1.0])
            .collect();
        let knots = KnotVector::new(n.degree(), n.knots().to_vec()).map_err(|_| bad())?;
        let flat =
            NurbsCurve::new(knots, points, n.weights().map(<[f64]>::to_vec)).map_err(|_| bad())?;
        let mut u = EdgeUse::new(
            e,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(flat)),
                interval: *interval,
            },
        );
        // the edge is within `off` of the exact rim, whose point at the same offset is no
        // farther than that and what the rim runs over it
        let bound = off * (1.0 + net.speed) + net.gap;
        u.bound = crate::insert::use_bound(Some(bound)).map_err(|_| bad())?;
        Ok(u)
    }
    fn edge(
        &mut self,
        curve: &Curve,
        over: Extent1d,
        ends: [VertexId; 2],
        from: Origin,
    ) -> Result<Arc1, InsertError> {
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            ends,
        ))?;
        self.draft.derive(id, from)?;
        Ok(Arc1 {
            id,
            curve: curve.clone(),
            ends,
            over,
        })
    }

    /// The use of `a` on `surface`.
    fn on(&mut self, surface: &Surface, a: &Arc1, sense: Sense) -> Result<EdgeUse, InsertError> {
        let fit = fit_pcurve(
            &a.curve,
            surface,
            a.over,
            PcurveAim::within(self.tol),
            self.cx.doc.resolution(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            PcurveFitError::Exhausted(x) => InsertError::Exhausted(x),
            PcurveFitError::Stopped => InsertError::Stopped,
            _ => self.bad.clone(),
        })?;
        let mut u = EdgeUse::new(
            a.id,
            sense,
            UseGeom::Pcurve {
                curve: fit.curve(),
                interval: a.over,
            },
        );
        u.bound = match &fit {
            PcurveFit::Fitted(f) => crate::insert::use_bound(Some(f.bound)),
            PcurveFit::Exact(pc) => {
                let res = self.cx.doc.resolution();
                crate::insert::form_bound(surface, pc, &a.curve, a.over, res)
            }
        }
        .map_err(|_| self.bad.clone())?;
        Ok(u)
    }

    /// Cuts `face` along the contact circle `at`, whose kept side takes the loops, or along
    /// `rails` over their azimuths: the face's edges are split where they cross it, the pieces
    /// short of it go, and its arcs on the face close the loops left. A face left in several
    /// loops over a rim broken, or met in a point, is one face each.
    fn clip(
        &mut self,
        face: FaceId,
        junction: &[EdgeId],
        at: &Contact,
        flats: &BTreeMap<FaceId, Flat>,
        rails: &mut [Rail],
        first: EdgeId,
    ) -> Result<Clipped, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mine: BTreeSet<EdgeId> = {
            let f = self.draft.face(face).ok_or_else(bad)?;
            f.record()
                .loops
                .iter()
                .flat_map(|l| l.uses.iter().map(|u| u.edge))
                .filter(|e| !junction.contains(e))
                .collect()
        };
        let mut marks: Vec<(f64, VertexId)> = Vec::new();
        let mut met: BTreeSet<VertexId> = BTreeSet::new();
        let mut on_rails: Vec<Vec<(f64, VertexId)>> = vec![Vec::new(); rails.len()];
        let mut dropped: Vec<EdgeId> = Vec::new();
        // the azimuths over which the circle runs off the face, over the rim: middle and ends
        let mut off: Vec<[f64; 3]> = Vec::new();
        for e in mine {
            let Some(EdgeShape::Curve { curve, interval }) =
                self.draft.edge(e).map(|x| x.geometry().shape.clone())
            else {
                continue;
            };
            let across = self
                .draft
                .edge(e)
                .and_then(|x| x.fins().map(|f| f.face).find(|f| *f != face));
            let flat = across.and_then(|f| flats.get(&f));
            let mut roots: Vec<(f64, Option<(usize, f64)>)> = self
                .crossings(&curve, interval, at, flat)?
                .into_iter()
                .filter(|t| {
                    let a = at.azimuth(curve.point(*t));
                    !rails.iter().any(|r| r.holds(a))
                })
                .map(|t| (t, None))
                .collect();
            for (k, rail) in rails.iter().enumerate() {
                for (t, s) in self.crossings_on_rail(
                    &curve,
                    interval,
                    rail,
                    (at.reach, Vec3::from(at.frame.z())),
                )? {
                    roots.push((t, Some((k, s))));
                }
            }
            roots.sort_by(|a, b| a.0.total_cmp(&b.0));
            // the point where the circle only meets the edge: a vertex of both
            let touch = flat.is_some_and(|f| f.reach(at.radius, self.one) == Some(0.0));
            if touch {
                let ends = self.draft.edge(e).ok_or_else(bad)?.ends();
                roots.retain(|(t, _)| {
                    let end = [interval.min(), interval.max()].iter().position(|x| x == t);
                    if let Some(v) = end.and_then(|k| ends.get(k)) {
                        met.insert(*v);
                    }
                    end.is_none()
                });
            }
            let mut knots = vec![interval.min()];
            knots.extend(roots.iter().map(|r| r.0));
            knots.push(interval.max());
            // cut from the far end, so the edge itself stays the first piece
            let mut ids = Vec::with_capacity(knots.len());
            for (t, rail) in roots.iter().rev() {
                let (v, tail) = self.draft.split_edge(e, *t).map_err(|_| self.bad.clone())?;
                match rail {
                    None if touch => _ = met.insert(v),
                    None => marks.push((at.azimuth(curve.point(*t)), v)),
                    Some((k, s)) => on_rails.get_mut(*k).ok_or_else(bad)?.push((*s, v)),
                }
                ids.push(tail);
            }
            ids.push(e);
            ids.reverse();
            for (id, k) in ids.into_iter().zip(knots.windows(2)) {
                let &[a, b] = k else { continue };
                if self.kept(curve.point(0.5 * (a + b)), at, rails)? {
                    continue;
                }
                dropped.push(id);
                if across.is_some() {
                    off.push([0.5 * (a + b), a, b].map(|t| at.azimuth(curve.point(t))));
                }
            }
        }
        for v in &met {
            let p = self.draft.vertex(*v).ok_or_else(bad)?.point();
            marks.push((at.azimuth(p), *v));
        }
        for r in rails.iter() {
            marks.extend(r.at.map(wrap).into_iter().zip(r.ends));
        }
        marks.sort_by(|a, b| a.0.total_cmp(&b.0));
        // the round's seam, at azimuth 0: a vertex there already, or a new one
        let close = |a: f64| near(a).abs() * at.radius <= self.one;
        let start = if let Some(k) = marks.iter().position(|m| close(m.0)) {
            marks.remove(k).1
        } else {
            self.draft
                .add_vertex(VertexRecord::new(at.curve.point(0.0)))?
        };
        let mut knots = vec![(0.0, start)];
        knots.extend(marks);
        knots.push((TAU, start));
        let mut arcs = Vec::new();
        for k in knots.windows(2) {
            let &[(a, va), (b, vb)] = k else { continue };
            // the vertex two rails share, marked by both
            if va == vb && (b - a) * at.radius <= self.one {
                continue;
            }
            let m = 0.5 * (a + b);
            let past = rails.iter().any(|r| r.holds(m))
                || off.iter().any(|&[c, p, q]| {
                    let (d, p, q) = (near(m - c), near(p - c), near(q - c));
                    // the wall's seam cuts the rim where the arc's middle may lie: a tie is within
                    p.min(q) - 1e-9 <= d && d <= p.max(q) + 1e-9
                });
            if past {
                continue;
            }
            let over = Extent1d::new(a, b).ok_or_else(|| self.bad.clone())?;
            arcs.push(self.edge(&at.curve, over, [va, vb], Origin::Edge(first))?);
        }
        let mut all = arcs.clone();
        for (rail, mut on) in rails.iter_mut().zip(on_rails) {
            on.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut knots = vec![(rail.over.min(), rail.ends[0])];
            knots.extend(on);
            knots.push((rail.over.max(), rail.ends[1]));
            for k in knots.windows(2) {
                let &[(a, va), (b, vb)] = k else { continue };
                let over = Extent1d::new(a, b).ok_or_else(|| self.bad.clone())?;
                let arc = self.edge(&rail.curve, over, [va, vb], Origin::Edge(first))?;
                rail.arcs.push(arc);
            }
            all.extend(rail.arcs.iter().cloned());
        }
        let broken = !off.is_empty() || !met.is_empty();
        self.reloop(face, junction, at, &all, &dropped, (&met, broken))?;
        Ok(Clipped {
            arcs,
            start,
            dropped,
        })
    }

    /// Whether the face's point `p` is on the kept side of its boundary: of the contact circle,
    /// or, over a rail's azimuths, of the rail there.
    fn kept(&mut self, p: Point3, at: &Contact, rails: &[Rail]) -> Result<bool, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let (q, a) = at.meridian(p);
        let Some(rail) = rails.iter().find(|r| r.holds(a)) else {
            return Ok(at.side(p) >= 0.0);
        };
        let f = &at.frame;
        let out = p - f.origin();
        let z = Vec3::from(f.z());
        let x = crate::crease::unit(out - z * out.dot(z)).ok_or_else(bad)?;
        let plane = Frame::new(f.origin(), z.cross(x), x).ok_or_else(bad)?;
        for (_, on) in self.meets(&rail.curve, rail.over, plane, at.reach)? {
            if (on - f.origin()).dot(x) > 0.0 {
                let ([rho, h], _) = at.meridian(on);
                return Ok((q[0] - rho) * at.keep[0] + (q[1] - h) * at.keep[1] >= 0.0);
            }
        }
        Err(bad())
    }

    /// Where `curve` over `interval` crosses the plane of `frame` (its x and y), each parameter
    /// and point; refused where it touches the plane or lies in it, or a root is not decided.
    fn meets(
        &mut self,
        curve: &Curve,
        interval: Extent1d,
        frame: Frame,
        reach: f64,
    ) -> Result<Vec<(f64, Point3)>, InsertError> {
        let over =
            Extent2d::from_bounds(-reach, -reach, reach, reach).ok_or_else(|| self.bad.clone())?;
        let hits = intersect_curve(
            curve,
            &interval,
            &Surface::Plane(Plane::new(frame)),
            &over,
            self.cx.doc.resolution(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            SurfaceError::Exhausted(x) => InsertError::Exhausted(x),
            SurfaceError::Stopped => InsertError::Stopped,
            _ => self.bad.clone(),
        })?;
        hits.into_iter()
            .map(|h| match h {
                CurveSurfaceHit::Point {
                    t,
                    point,
                    contact: Meets::Crossing,
                    ..
                } => Ok((t, point)),
                _ => Err(self.bad.clone()),
            })
            .collect()
    }

    /// Where the edge `curve` over `interval`, on the circle's face, crosses the contact circle,
    /// ascending: on `flat`, the face across, where the circle meets it in closed form (an end
    /// of the edge only where the two meet in that one point); else the
    /// edge's crossings of the circle's plane on the circle's side of the face's meridian.
    fn crossings(
        &mut self,
        curve: &Curve,
        interval: Extent1d,
        at: &Contact,
        flat: Option<&Flat>,
    ) -> Result<Vec<f64>, InsertError> {
        let bad = self.bad;
        let bad = || bad.clone();
        let (o, z) = (at.frame.origin(), Vec3::from(at.frame.z()));
        let planes: Vec<Frame> = if let Some(f) = flat {
            let t = match f.reach(at.radius, self.one) {
                None => return Ok(Vec::new()),
                Some(0.0) => vec![0.0],
                Some(t) => vec![-t, t],
            };
            t.into_iter()
                .map(|t| Frame::new(o, z.cross(f.out * f.off + f.along * t), z).ok_or_else(bad))
                .collect::<Result<_, _>>()?
        } else {
            let x = Vec3::from(at.frame.x());
            vec![Frame::new(o + z * at.height, z, x).ok_or_else(bad)?]
        };
        let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
        // where the circle only meets the edge, the point is one of both, an end as well
        let touch = flat.is_some_and(|f| f.reach(at.radius, self.one) == Some(0.0));
        let mut out = Vec::new();
        for plane in planes {
            for (t, point) in self.meets(curve, interval, plane, at.reach)? {
                // the face's meridian passes there twice: the other point is not the circle's
                let ([rho, h], _) = at.meridian(point);
                let other = if flat.is_some() {
                    (h - at.height).abs() >= (h + at.height).abs()
                } else {
                    (rho - at.radius).abs() >= (rho - at.other).abs()
                };
                // a crossing at the edge's own end splits nothing
                let end = ends.iter().position(|e| (point - *e).length() <= self.one);
                match end {
                    _ if other => {}
                    None => out.push(t),
                    Some(0) if touch => out.push(interval.min()),
                    Some(_) if touch => out.push(interval.max()),
                    Some(_) => {}
                }
            }
        }
        out.sort_by(f64::total_cmp);
        Ok(out)
    }

    /// Where the sphere's edge `curve` over `interval`, a circle, crosses `rail`: its parameter
    /// and the rail's, the rail's crossings of the circle's plane.
    fn crossings_on_rail(
        &mut self,
        curve: &Curve,
        interval: Extent1d,
        rail: &Rail,
        (reach, axis): (f64, Vec3),
    ) -> Result<Vec<(f64, f64)>, InsertError> {
        let bad = self.bad;
        let bad = || bad.clone();
        let Curve::Circle(c) = curve else {
            // the foot of the round across the groove, or its seam on the sphere: proved clear
            // of the rail by their heights, by more than a crossing is taken within below
            let within = scx_num::interval::round_up(rail.gap + self.tol);
            return if apart::apart([curve, &rail.curve], axis, within) {
                Ok(Vec::new())
            } else {
                Err(bad())
            };
        };
        let mut out = Vec::new();
        for (s, point) in self.meets(&rail.curve, rail.over, *c.frame(), reach)? {
            let scx_curve::Inversion::Inside(f) = curve
                .invert_within(point, Some(&interval), self.budget, self.cx.stop)
                .map_err(|e| match e {
                    CurveError::Exhausted(x) => InsertError::Exhausted(x),
                    CurveError::Stopped => InsertError::Stopped,
                    _ => bad(),
                })?
            else {
                continue;
            };
            if (curve.point(f.at) - point).length() <= rail.gap + self.tol {
                out.push((f.at, s));
            }
        }
        Ok(out)
    }

    /// Closes `face`'s kept uses with the circle's `arcs`, run in the sense of the edge they
    /// replace. At a vertex of `met` the circle only meets the face's edges: a loop turns there
    /// from one to the other, so the face is left in one piece between each two.
    fn reloop(
        &mut self,
        face: FaceId,
        junction: &[EdgeId],
        at: &Contact,
        arcs: &[Arc1],
        dropped: &[EdgeId],
        (met, broken): (&BTreeSet<VertexId>, bool),
    ) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let rec = self.draft.face(face).ok_or_else(bad)?.record().clone();
        // the way round the axis the edge's uses run here
        let turn = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .find(|u| junction.contains(&u.edge))
            .and_then(|u| {
                let e = self.draft.edge(u.edge)?;
                let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                    return None;
                };
                let m = interval.mid();
                let d = (interval.max() - m) * 0.125;
                let up = near(at.azimuth(curve.point(m + d)) - at.azimuth(curve.point(m))) > 0.0;
                Some(up == (u.sense == Sense::Forward))
            })
            .ok_or_else(bad)?;
        let sense = if turn {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        // each item: its use, its ends in that use's sense, and the item after it in its loop
        // where that is kept
        let mut items: Vec<(EdgeUse, [VertexId; 2], Option<usize>)> = Vec::new();
        for l in &rec.loops {
            let n = l.uses.len();
            let base = items.len();
            let kept: Vec<bool> = l
                .uses
                .iter()
                .map(|u| !junction.contains(&u.edge) && !dropped.contains(&u.edge))
                .collect();
            let mut place = Vec::with_capacity(n);
            let mut next = base;
            for k in &kept {
                place.push(k.then_some(next));
                next += usize::from(*k);
            }
            for (k, u) in l.uses.iter().enumerate() {
                if !kept.get(k).copied().unwrap_or(false) {
                    continue;
                }
                let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                let ends = if u.sense == Sense::Forward {
                    [a, b]
                } else {
                    [b, a]
                };
                // at a point the circle meets, the loop turns onto it
                let after = place.get((k + 1) % n).copied().flatten();
                items.push((u.clone(), ends, after.filter(|_| !met.contains(&ends[1]))));
            }
        }
        let old = items.len();
        for a in arcs {
            let u = self.on(&rec.surface, a, sense)?;
            let ends = if turn { a.ends } else { [a.ends[1], a.ends[0]] };
            items.push((u, ends, None));
        }
        let mut free: BTreeSet<usize> = (0..items.len()).collect();
        let mut loops: Vec<LoopRecord> = Vec::new();
        while let Some(head) = free.pop_first() {
            let mut lp = Vec::new();
            let mut k = head;
            loop {
                let (u, ends, after) = items.get(k).ok_or_else(bad)?;
                lp.push(u.clone());
                let starts = |j: &usize| items.get(*j).is_some_and(|x| x.1[0] == ends[1]);
                // a kept use runs on in its loop, or onto the circle; an arc onto a kept use
                // that leaves the circle, or the next arc
                let next = after.or_else(|| {
                    let on_arc = (old..items.len()).find(starts);
                    let on_kept = (0..old)
                        .find(|j| starts(j) && !items.iter().take(old).any(|x| x.2 == Some(*j)));
                    if k < old { on_arc } else { on_kept.or(on_arc) }
                });
                let next = next.ok_or_else(bad)?;
                if next == head {
                    break;
                }
                if !free.remove(&next) {
                    return Err(bad());
                }
                k = next;
            }
            if !crate::insert::fit_loop(&mut lp, 0, &rec.surface) {
                return Err(bad());
            }
            loops.push(LoopRecord::new(lp));
        }
        if !broken {
            return self
                .draft
                .edit_face(face, |r| r.loops = loops)
                .ok_or_else(|| self.bad.clone());
        }
        let mut loops = loops.into_iter();
        let kept = loops.next().ok_or_else(bad)?;
        self.draft
            .edit_face(face, |r| r.loops = vec![kept])
            .ok_or_else(|| self.bad.clone())?;
        for l in loops {
            let mut r = rec.clone();
            r.loops = vec![l];
            let id = self.draft.add_face(r)?;
            self.draft.derive(id, Origin::Face(face))?;
        }
        Ok(())
    }

    /// The outer faces' new edges: each run of the rim's dropped pieces in an outer face's
    /// loop replaced by the round's section with that face. Each with its use on the round.
    ///
    /// A face smooth to the wall where the round leaves it is refused ([`RollWhy::Concave`]): the
    /// ball rolls on over it and does not cut it. The section dips from the wall's rim into the
    /// groove, off the face, where the face has no other edge to run out over. `cut` are the
    /// pieces of the edges between two pieces of one face that go too, and `on` those edges run
    /// on past the wall, by their vertex on the rim ([`Self::meet_seams`]): a run ending at
    /// either ends inside the face, not on the wall.
    #[allow(clippy::too_many_arguments)]
    fn creases(
        &mut self,
        body: &Brep,
        wall: &Clipped,
        (cut, on): (&[EdgeId], &BTreeMap<VertexId, RunOn>),
        (torus, reach): (&Surface, f64),
        band: Extent2d,
        g: &Groove,
        first: EdgeId,
    ) -> Result<Vec<(Arc1, EdgeUse)>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let outer: BTreeSet<FaceId> = wall
            .dropped
            .iter()
            .filter_map(|e| self.draft.edge(*e))
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        let mut out = Vec::new();
        for f in outer {
            let (surface, fbox, mut loops) = {
                let face = self.draft.face(f).ok_or_else(bad)?;
                let rec = face.record();
                let own = face.uv_box().ok_or_else(bad)?;
                let (surface, fbox) = past_the_rim(&rec.surface, own, reach);
                let fbox = self.up_to_joint(f, fbox).ok_or_else(bad)?;
                (surface, fbox, rec.loops.clone())
            };
            for l in &mut loops {
                let gone = |u: &EdgeUse| wall.dropped.contains(&u.edge) || cut.contains(&u.edge);
                if !l.uses.iter().any(gone) {
                    continue;
                }
                let k = l.uses.iter().position(|u| !gone(u)).ok_or_else(bad)?;
                l.uses.rotate_left(k);
                let mut put: Vec<EdgeUse> = Vec::with_capacity(l.uses.len());
                // a run of dropped pieces: its ends, and its first and last use
                let mut run: Option<([VertexId; 2], [&EdgeUse; 2])> = None;
                // one more turn than uses, to close a run at the loop's end
                for u in l.uses.iter().map(Some).chain([None]) {
                    if let Some(u) = u.filter(|u| gone(u)) {
                        let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                        let [a, b] = if u.sense == Sense::Forward {
                            [a, b]
                        } else {
                            [b, a]
                        };
                        run = Some(match run {
                            Some(([from, _], [start, _])) => ([from, b], [start, u]),
                            None => ([a, b], [u, u]),
                        });
                        continue;
                    }
                    if let Some((mut ends, [start, end])) = run.take() {
                        let ons = ends.map(|v| on.get(&v));
                        for (u, at_start, on) in [(start, true, ons[0]), (end, false, ons[1])] {
                            if on.is_none() && !cut.contains(&u.edge) {
                                self.sharp_at(g, &surface, u, at_start)?;
                            }
                        }
                        // out along an edge run on, and back along one
                        let [out_on, back_on] = ons.map(|x| x.and_then(|x| x.on(f)));
                        for (v, on) in ends.iter_mut().zip(ons) {
                            *v = on.map_or(*v, |x| x.end);
                        }
                        put.extend(out_on.cloned());
                        let (arc, on_round, on_face) = self.crease(
                            body,
                            [torus, &surface],
                            [band, fbox],
                            f,
                            (ends, false),
                            first,
                        )?;
                        out.push((arc, on_round));
                        put.push(on_face);
                        put.extend(back_on.map(|u| {
                            let mut u = u.clone();
                            u.sense = u.sense.reversed();
                            u
                        }));
                    }
                    put.extend(u.cloned());
                }
                if !crate::insert::fit_loop(&mut put, 0, &surface) {
                    return Err(bad());
                }
                l.uses = put;
            }
            self.draft
                .edit_face(f, |r| {
                    r.surface = surface;
                    r.loops = loops;
                })
                .ok_or_else(|| self.bad.clone())?;
        }
        Ok(out)
    }

    /// Refuses a round past the wall where the outer face on `surface` runs on smoothly from it
    /// ([`leaves_sharp`]).
    fn sharp_at(
        &mut self,
        g: &Groove,
        surface: &Surface,
        u: &EdgeUse,
        start: bool,
    ) -> Result<(), InsertError> {
        match leaves_sharp(g, surface, u, start) {
            Some(true) => Ok(()),
            Some(false) => Err(concave(self.bad)),
            None => Err(self.bad.clone()),
        }
    }

    /// The round's section with the outer face `f` between `ends` (in its loop's sense): the
    /// edge, its use on the round and its use on the face. `partly` where the two run on past
    /// `ends` and the part between is taken; else a section that runs on is refused.
    fn crease(
        &mut self,
        body: &Brep,
        [torus, surface]: [&Surface; 2],
        [band, fbox]: [Extent2d; 2],
        f: FaceId,
        (ends, partly): ([VertexId; 2], bool),
        first: EdgeId,
    ) -> Result<(Arc1, EdgeUse, EdgeUse), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let res = self.cx.doc.resolution();
        let floor = Accuracy::new(res.zone()).ok_or_else(bad)?;
        let acc = body
            .face(f)
            .and_then(scx_brep::Face::accuracy)
            .unwrap_or(floor);
        // a blend's face is its net, on the same parameters
        // perf: PF7078: a round no chamfer carried on ends is refused after this trace, not
        // before it: chamfer 0.2, round 1.4 rolled past with the groove's seam at 45 degrees,
        // 0.61G -> 1.21G instructions under Sample, 5.28G -> 5.87G under Prove
        let net = match surface {
            Surface::Procedural(p) => p.exact_net().map(|_| Arc::clone(p.shared_net())),
            _ => None,
        };
        let net = net.map(Surface::Nurbs);
        let traced = scx_ssi::general::intersect(
            torus,
            &band,
            net.as_ref().unwrap_or(surface),
            &fbox,
            [floor, acc],
            res,
            res.approx(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            scx_ssi::SsiError::Budget(x) => InsertError::Exhausted(x),
            scx_ssi::SsiError::Stopped => InsertError::Stopped,
            _ => bad(),
        })?;
        // what the tracing owes, a node's arm that was read among it: which branches there are, which
        // the edge's own certificate does not say (row PF8202)
        for owed in traced.debts() {
            self.draft.note(Basis::Sampled { owed });
        }
        let place = |v: VertexId| self.draft.vertex(v).map(scx_brep::Vertex::point);
        let (Some(p), Some(q)) = (place(ends[0]), place(ends[1])) else {
            return Err(bad());
        };
        for b in &traced.branches {
            let d = b.curve.domain();
            let over = Extent1d::new(d.min(), d.max()).ok_or_else(bad)?;
            let curve = Curve::Nurbs(Arc::clone(&b.curve));
            let (s, e) = (curve.point(d.min()), curve.point(d.max()));
            let stated = b.certificate.curve.cert(Reads::NONE);
            // only which branch it is and which way it runs; the vertices cover the gaps. The rim's
            // curve crosses the contact circle at a shallow angle, so its own error is
            // several times larger along the circle
            let reach = 8.0 * res.zone().mm() + stated.bound.mm();
            let fits =
                |x: Point3, y: Point3| (x - s).length() <= reach && (y - e).length() <= reach;
            let (over, forward) = if fits(p, q) {
                (over, true)
            } else if fits(q, p) {
                (over, false)
            } else if partly && let Some(part) = self.part(&curve, over, [p, q], reach)? {
                part
            } else {
                continue;
            };
            let own = if forward { ends } else { [ends[1], ends[0]] };
            let held = curve.clone();
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: over,
                },
                own,
            );
            g.accuracy = Accuracy::new(stated.bound).map(|acc| {
                Arc::new(Recorded {
                    acc,
                    basis: Basis::Certified(stated),
                })
            });
            let id = self.draft.add_edge(g)?;
            self.draft.derive(id, Origin::Edge(first))?;
            let [on_round, on_face] = &b.pcurves;
            let on = |k: usize, pcurve: &Curve2, sense: Sense| -> Result<EdgeUse, InsertError> {
                let mut u = EdgeUse::new(
                    id,
                    sense,
                    UseGeom::Pcurve {
                        curve: pcurve.clone(),
                        interval: over,
                    },
                );
                if let Some(scx_ssi::general::OnSurface::Within(w)) =
                    b.certificate.on_surface.get(k)
                {
                    u.bound = crate::insert::use_bound(Some(w.mm() * (1.0 + f64::EPSILON)))
                        .map_err(|_| self.bad.clone())?;
                }
                Ok(u)
            };
            let along = if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let arc = Arc1 {
                id,
                curve: held,
                ends: own,
                over,
            };
            return Ok((
                arc,
                on(0, on_round, Sense::Forward)?,
                on(1, on_face, along)?,
            ));
        }
        Err(bad())
    }
}

/// Whether the outer face on `surface` leaves the wall at an edge, not smoothly: at the start
/// (`start`) or the end of `u`, the face's use of a dropped piece of the rim. `None` where a
/// normal cannot be read.
///
/// The face's normal is the one on the piece's own side: where a surface knot passes through
/// the point, from the side the piece's pcurve comes from. Where the piece runs along a
/// parameter line, the two sides of the line must have one normal: with two the face has a
/// crease there, which of them the round meets is not decided, and the answer is no.
fn leaves_sharp(g: &Groove, surface: &Surface, u: &EdgeUse, start: bool) -> Option<bool> {
    use scx_nurbs::Approach::{Above, Below};
    /// The share of the pcurve's speed under which it runs along a parameter line.
    const ALONG: f64 = 1e-6;
    /// The sine under which two sides' normals are one: their own rounding.
    const ONE_NORMAL: f64 = 1e-9;
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let first = start == (u.sense == Sense::Forward);
    let (t, side, into) = if first {
        (interval.min(), Above, 1.0)
    } else {
        (interval.max(), Below, -1.0)
    };
    let jet = curve.jet::<1>(t, side);
    let [d] = jet.d;
    let speed = fmath::hypot(d.x, d.y);
    let sides = |d: f64| match d * into {
        d if d > ALONG * speed => vec![Above],
        d if d < -ALONG * speed => vec![Below],
        _ => vec![Above, Below],
    };
    let mut normals = Vec::new();
    for a in sides(d.x) {
        for b in sides(d.y) {
            normals.push(Vec3::from(surface.normal(jet.point, [a, b])?));
        }
    }
    let n = *normals.first()?;
    let one = |m: &Vec3| n.dot(*m) > 0.0 && n.cross(*m).length() <= ONE_NORMAL;
    if !normals.iter().all(one) {
        return Some(false);
    }
    let w = surface.point(jet.point) - g.centre;
    let x = crate::crease::unit(w - g.axis * w.dot(g.axis))?;
    let wall = crate::crease::unit(w - x * g.major)?;
    Some(wall.cross(n).length() > crate::touching_faces::TANGENT)
}

impl Work<'_, '_, '_> {
    /// The part of `curve` between the points `ends`, each within `reach` of it, and whether it
    /// runs from the first to the second; `None` where one is not on it.
    fn part(
        &mut self,
        curve: &Curve,
        over: Extent1d,
        ends: [Point3; 2],
        reach: f64,
    ) -> Result<Option<(Extent1d, bool)>, InsertError> {
        let mut at = [0.0; 2];
        for (t, p) in at.iter_mut().zip(ends) {
            let near = |t: f64| (curve.point(t) - p).length() <= reach;
            if let Some(end) = [over.min(), over.max()].into_iter().find(|t| near(*t)) {
                *t = end;
                continue;
            }
            let found = curve
                .invert_within(p, Some(&over), self.budget, self.cx.stop)
                .map_err(|e| match e {
                    CurveError::Exhausted(x) => InsertError::Exhausted(x),
                    CurveError::Stopped => InsertError::Stopped,
                    _ => self.bad.clone(),
                })?;
            match found {
                scx_curve::Inversion::Inside(f) if near(f.at) => *t = f.at,
                _ => return Ok(None),
            }
        }
        let [a, b] = at;
        Ok(Extent1d::new(a.min(b), a.max(b))
            .filter(|_| a != b)
            .map(|o| (o, a < b)))
    }
}

/// The use of `a` on a net along one of its sides, exact: at `at` plus `way` times the edge's
/// own parameter.
fn line(a: &Arc1, sense: Sense, at: Point2, way: Vec2) -> Option<EdgeUse> {
    let curve = Curve2::Line(Line2::new(at, way).ok()?);
    Some(EdgeUse::new(
        a.id,
        sense,
        UseGeom::Pcurve {
            curve,
            interval: a.over,
        },
    ))
}

/// The pcurve on a net's side `v = 1` of an edge over `interval`, whose ends are at offsets
/// `at`, ascending, the edge running with them where `forward`. A segment held by its two ends:
/// the edge's parameter is read from the interval's own start, however far that is from 0.
fn in_step(interval: Extent1d, at: [f64; 2], forward: bool) -> Option<Curve2> {
    let [a, b] = at;
    let [from, to] = if forward { [a, b] } else { [b, a] };
    let (lo, hi) = (interval.min(), interval.max());
    let knots = KnotVector::new(1, vec![lo, lo, hi, hi]).ok()?;
    let on = NurbsCurve::new(knots, vec![[from, 1.0], [to, 1.0]], None).ok()?;
    Some(Curve2::Nurbs(Arc::new(on)))
}

/// The Bezier pieces of `curve` over `interval`, their parameter from `at` at `rate` a unit of
/// the curve's own, run backwards unless `forward`: the ball's spans at a face of normals `out`.
/// With them, how far at most the offset [`in_step`] gives a parameter is from the one at which
/// the pieces have the same point, and how far a point of a piece is from the curve's there
/// ([`strays`]). `None` where either is not known.
fn pieces(
    curve: &Curve,
    interval: Extent1d,
    (at, rate, forward): (f64, f64, bool),
    out: Vec3<Ivl>,
) -> Option<(Vec<RimSpan>, f64, f64)> {
    /// The least width, offset and weight whose rounding is a share of themselves, with room for
    /// the products the pcurve's and the curve's evaluation take; its inverse bounds them above.
    const LEAST: f64 = 1e-100;
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let place = |t: f64| {
        at + rate
            * if forward {
                t - interval.min()
            } else {
                interval.max() - t
            }
    };
    // each piece's offsets and the pcurve's are both affine in the curve's parameter, so they
    // are farthest apart at a knot
    let ends = [place(interval.min()), place(interval.max())];
    let [first, last] = ends.map(Ivl::from);
    let (lo, hi) = (Ivl::from(interval.min()), Ivl::from(interval.max()));
    let slip = |t: f64| {
        let share = (Ivl::from(t) - lo) / (hi - lo);
        (Ivl::from(place(t)) - (first + (last - first) * share)).mag()
    };
    // and the pcurve's own evaluation: two products of a share and an offset, neither
    // negative, over the width, each step rounded to a share of itself
    let ordinary = |x: f64| (LEAST..=1.0 / LEAST).contains(&x);
    let offset = |x: f64| x == 0.0 || ordinary(x);
    if !(ordinary(interval.max() - interval.min()) && ends.into_iter().all(offset)) {
        return None;
    }
    let evaluated = 16.0 * f64::EPSILON * ends[0].max(ends[1]);
    let (mut apart, mut cut) = (0.0_f64, 0.0_f64);
    let mut spans = Vec::new();
    // on a span whose points have one weight the curve is the polynomial of those points, whose
    // series the net reads far tighter than a rational one's; what that moves is in `strays`
    let bare = n
        .weights()
        .and_then(|_| NurbsCurve::new(n.knot_vector().clone(), n.points().to_vec(), None).ok());
    for (k, knots) in n.knots().windows(2).enumerate() {
        let &[a, b] = knots else { continue };
        // the part of the span the edge takes
        let (lo, hi) = (a.max(interval.min()), b.min(interval.max()));
        if lo >= hi {
            continue;
        }
        apart = apart.max(slip(a)).max(slip(b));
        let one = |w: &[f64]| w.windows(2).all(|p| matches!(p, [a, b] if a == b));
        let own = match n.weights() {
            Some(w) => w.get(k.checked_sub(n.degree())?..=k)?,
            None => &[],
        };
        // past these a product of a weight and a point is no longer a rounding from exact
        if !own.iter().all(|w| ordinary(*w)) {
            return None;
        }
        // the polynomial's weight 1 is the points' one
        let (from, scale) = match (&bare, own.first()) {
            (Some(bare), Some(&w)) if one(own) => (bare, w),
            _ => (n.as_ref(), 1.0),
        };
        let (mut at, weights) = middles(from, k)?;
        let mut weights = from.weights().map(|_| weights);
        let ([a, b], [lo, hi]) = if forward {
            ([place(a), place(b)], [place(lo), place(hi)])
        } else {
            at.reverse();
            if let Some(w) = &mut weights {
                w.reverse();
            }
            ([place(b), place(a)], [place(hi), place(lo)])
        };
        let degree = n.degree();
        let mut u = vec![a; degree + 1];
        u.extend(std::iter::repeat_n(b, degree + 1));
        let piece = NurbsCurve::new(KnotVector::new(degree, u).ok()?, at, weights).ok()?;
        cut = cut.max(strays(n, k, &piece, scale, forward)?);
        spans.push(RimSpan {
            curve: Curve::Nurbs(Arc::new(piece)),
            over: Extent1d::new(lo, hi)?,
            out,
        });
    }
    if !forward {
        spans.reverse();
    }
    // each from exactly where the last ends
    for k in 1..spans.len() {
        let from = spans.get(k - 1)?.over.max();
        let s = spans.get_mut(k)?;
        s.over = Extent1d::new(from, s.over.max())?;
    }
    let slip = Ivl::from(apart) + Ivl::from(evaluated);
    (slip.is_finite() && cut.is_finite()).then(|| (spans, slip.mag(), cut))
}

/// The Bezier control points and weights of `n` on its knot span `span`: the middles of the
/// enclosures of its own ([`bezier_controls`]). `None` for a weight not proved positive.
fn middles(n: &NurbsCurve<3>, span: usize) -> Option<(Vec<[f64; 3]>, Vec<f64>)> {
    let about = *n.points().get(span)?;
    let point = |(row, w): ([Ivl; 3], Ivl)| {
        let own = w.mid();
        let mut p = about;
        for (x, r) in p.iter_mut().zip(&row) {
            *x += r.mid() / own;
        }
        (w.is_positive() && own > 0.0).then_some((p, own))
    };
    let rows = bezier_controls(n, span, about)?;
    rows.into_iter().map(point).collect()
}

/// How far at most the one Bezier piece `made` is from `n` on `n`'s knot span `span`, share for
/// share, `made` run backwards unless `forward` and its weights times `scale` those of `n` there.
///
/// `n` is the curve its points are read from, its stored numerators over its weights. `made` is
/// read in two ways, and the answer is of both: a point from its stored numerators `H'`, and one
/// with derivatives, as the net's series take it, from its weights and points `w' P'`, of which
/// `H'` is the rounded product. With `N`, `w` the numerator and weight of `n` about a point,
/// `N'`, `w'` those of `made`, `N'` over both, and `p' = N' / w'`, the difference is
/// `((N - N') - p' (w - w')) / w`: each difference is in the hull of its rows', `p'` in that of
/// its rows' quotients, and `w` is over the least of its rows.
/// `None` for a weight not proved positive, or where a row is not finite.
fn strays(
    n: &NurbsCurve<3>,
    span: usize,
    made: &NurbsCurve<3>,
    scale: f64,
    forward: bool,
) -> Option<f64> {
    let about = *n.points().get(span)?;
    let mut rows = bezier_controls(n, span, about)?;
    if !forward {
        rows.reverse();
    }
    if rows.len() != made.points().len() {
        return None;
    }
    let scale = Ivl::from(scale);
    let (mut far, mut off, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut least = f64::INFINITY;
    for (i, (row, w)) in rows.into_iter().enumerate() {
        let (stored, own) = match (made.weighted_points(), made.weights()) {
            (Some(h), Some(w)) => (h.get(i)?, Ivl::from(*w.get(i)?)),
            _ => (made.points().get(i)?, Ivl::from(1.0)),
        };
        let theirs = own * scale;
        if !(w.is_positive() && theirs.is_positive()) {
            return None;
        }
        let points = stored.iter().zip(made.points().get(i)?);
        let (mut from, mut apart) = ([0.0; 3], [0.0; 3]);
        let pairs = from.iter_mut().zip(&mut apart);
        for (((f, d), ((x, p), o)), r) in pairs.zip(points.zip(&about)).zip(&row) {
            let o = Ivl::from(*o);
            let x = (Ivl::from(*x) - own * o).hull(own * (Ivl::from(*p) - o));
            *f = (x / own).mag();
            *d = (*r - x * scale).mag();
        }
        far = far.max(scx_num::interval::norm3_upper(apart));
        reach = reach.max(scx_num::interval::norm3_upper(from));
        off = off.max((w - theirs).mag());
        least = least.min(w.mig());
    }
    let gap = (Ivl::from(far) + Ivl::from(reach) * Ivl::from(off)) / Ivl::from(least);
    gap.is_finite().then(|| gap.mag())
}

/// The refusal `bad` as the one that has the caller look for the size that stays on the wall.
fn concave(bad: &InsertError) -> InsertError {
    match bad {
        InsertError::Unrolled { overflow, .. } => InsertError::Unrolled {
            overflow: overflow.clone(),
            why: RollWhy::Concave,
        },
        e => e.clone(),
    }
}

/// An outer face's surface over its box `fbox` and what lies past the box: the round's section
/// with the face dips past the rim's piece, by less than `d`, the section's own size. A plane is cut
/// on past its face as it is; a NURBS face is continued as the same surface on its own
/// parameters ([`extend_by_margin`]), so its other uses stand, and so is a blend's (a rim's
/// chamfer, row `PF7078`) across its section, the side the round is on.
fn past_the_rim(surface: &Surface, fbox: Extent2d, d: f64) -> (Surface, Extent2d) {
    match surface {
        Surface::Plane(_) => {
            let wide = Extent2d::from_bounds(
                fbox.x_min() - d,
                fbox.y_min() - d,
                fbox.x_max() + d,
                fbox.y_max() + d,
            );
            (surface.clone(), wide.unwrap_or(fbox))
        }
        Surface::Nurbs(_) => extend_by_margin(surface, fbox, d),
        Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
            let across = SideMargins {
                u_min: 0.0,
                u_max: 0.0,
                v_min: d,
                v_max: d,
            };
            extend_by_side_margins(surface, fbox, across)
        }
        _ => (surface.clone(), fbox),
    }
}

/// What `own` is read as where it is another surface's NURBS form. With geometry promotion
/// disabled (PF6194) nothing is, nor is a face whose reading fails.
fn read_as(
    own: &Surface,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Surface>, InsertError> {
    if !cx.promotes() {
        return Ok(None);
    }
    match analytic_reading(own, cx.doc.resolution(), budget, cx.stop) {
        // a flat face's net has no pole, so its side is proved whole
        Ok(r) => Ok(r
            .filter(scx_surface::Recognized::side_reaches_ends)
            .map(|r| r.surface)),
        Err(BooleanError::Exhausted { limit }) => Err(Exhausted { limit }.into()),
        Err(BooleanError::Cancelled) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The flat faces along `g`'s axis across its wall's edges, a NURBS one read as its plane where
/// the operation promotes geometry, and the rounds of the rims there ([`rounded`]), each by its
/// face across the wall's edge.
fn flats(
    body: &Brep,
    g: &Groove,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeMap<FaceId, Flat>, InsertError> {
    let mut out = BTreeMap::new();
    let Some(wall) = body.face(g.face) else {
        return Ok(out);
    };
    let across: BTreeSet<FaceId> = wall
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| [e.start(), e.end()].iter().all(|v| g.beside(v.point())))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| *f != g.face)
        .collect();
    let mut plane = |f: FaceId| -> Result<Option<Flat>, InsertError> {
        let Some(own) = body.face(f).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let read = read_as(own, budget, cx)?;
        let Surface::Plane(p) = read.as_ref().unwrap_or(own) else {
            return Ok(None);
        };
        let n = Vec3::from(p.frame().z());
        let off = (p.frame().origin() - g.centre).dot(n);
        if n.dot(g.axis).abs() > crate::fill_past_rim::SQUARE || off.abs() <= tol {
            return Ok(None);
        }
        let out = n * off.signum();
        Ok(Some(Flat {
            off: off.abs(),
            lead: 0.0,
            face: f,
            wall: [g.major, g.minor],
            out,
            along: g.axis.cross(out),
        }))
    };
    for f in across {
        if let Some(flat) = plane(f)? {
            out.insert(f, flat);
            continue;
        }
        let Some(face) = body.face(f) else { continue };
        let Surface::Procedural(round) = face.surface() else {
            continue;
        };
        let beside: BTreeSet<FaceId> = face
            .uses()
            .flat_map(|u| u.edge().fins())
            .map(|x| x.face)
            .filter(|x| *x != f && *x != g.face)
            .collect();
        let mut found = Vec::new();
        for p in beside {
            found.extend(plane(p)?);
        }
        if let Some(x) = rounded(round, g, &found, cx.promotes()) {
            out.insert(f, x);
        }
    }
    Ok(out)
}

/// The one of `flats` whose rim with `g`'s wall `round` is the round of, by the ball its
/// definition rolls; `None` where the definition is no ball of one size between the two.
///
/// The size, the two supports and the side of each the ball lies on are the definition's own,
/// so nothing is measured on the face: a ball of radius `l` in the material touches the wall
/// with its centre `minor + l` from the tube's circle and the flat face with its centre
/// `off - l` from the axis. That is the curve [`crate::groove_net`] turns about, and the round
/// is the tube of radius `l` about it: a ball whose centre lies `r + l` from the curve, square
/// to it, is tangent to the tube. (The face itself is that tube within its net's own bound,
/// which it states.)
///
/// The supports are the groove's faces themselves, by [`torus_off`] and [`plane_off`]: the two
/// bounds together, over everything the ball touches, are no more than the rounding of moving
/// a body with its faces and its definitions each on its own ([`moved_off`]). A support merely
/// near the face is another surface and is not read as it; nor is one that two flat faces beside
/// the round answer to, whose rim it is being undecided.
fn rounded(
    round: &scx_surface::Procedural,
    g: &Groove,
    flats: &[Flat],
    promotes: bool,
) -> Option<Flat> {
    let Definition::Blend(b) = round.definition() else {
        return None;
    };
    let (blend, place) = (b.base().blend(), b.place());
    let own = crate::turn::circle_of(blend)?;
    let [scale, _, _] = place.axis_lengths();
    let lead = own * scale;
    let (mut on_wall, mut on_flat) = (None, None);
    for s in blend.supports() {
        let surface = match s.surface() {
            x @ (Surface::Torus(_) | Surface::Plane(_)) => x,
            _ => s.analytic().filter(|_| promotes)?,
        };
        if !s.leads().is_empty() {
            return None;
        }
        // one foot anywhere on the support, and the ball's centre over it
        let foot = surface.point(Point2::ORIGIN);
        let n = Vec3::from(surface.normal(Point2::ORIGIN, ABOVE)?);
        let centre = place.apply(foot + n * (s.side().sign() * own)) - g.centre;
        match surface.transformed(place).ok()?.0 {
            Surface::Torus(t) => {
                let up = centre.dot(g.axis);
                let from_tube = (centre - g.axis * up).length() - g.major;
                let away = (from_tube * from_tube + up * up).sqrt();
                // which side of the wall: the other's centre is `2 lead` nearer
                if (away - (g.minor + lead)).abs() >= lead {
                    return None;
                }
                on_wall = Some(torus_off(&t, g));
            }
            Surface::Plane(p) => {
                let mut same = flats.iter().filter_map(|f| {
                    let off = plane_off(&p, g, f, lead);
                    let inside = (centre.dot(f.out) - (f.off - lead)).abs() < lead;
                    (inside && off <= moved_off(g)).then_some((f, off))
                });
                on_flat = Some(same.next()?);
                if same.next().is_some() {
                    return None;
                }
            }
            _ => return None,
        }
    }
    let ((flat, plane), wall) = on_flat.zip(on_wall)?;
    if plane + wall > moved_off(g) || lead >= flat.off {
        return None;
    }
    Some(Flat {
        off: flat.off - lead,
        lead,
        ..*flat
    })
}

/// How far a point of either of the tori `t` and `g`'s wall is at most from the other: the
/// shifts of the centre and of the two radii and the turn of the circle, added.
fn torus_off(t: &Torus, g: &Groove) -> f64 {
    // a circle turned by an angle under a quarter turn moves by `2 sin(angle / 2)` radii
    let turned = Vec3::from(t.frame().z()).cross(g.axis).length() * SQRT_2;
    (t.frame().origin() - g.centre).length()
        + (t.major().mm() - g.major).abs()
        + (t.minor().mm() - g.minor).abs()
        + turned * g.major
}

/// How far the plane `p` is at most from the flat face `f`, over every point a ball of radius
/// `lead` on `g`'s wall touches: the shift at the groove's centre and the turn over the reach
/// from it, added, wherever `p`'s own origin is.
fn plane_off(p: &Plane, g: &Groove, f: &Flat, lead: f64) -> f64 {
    let n = Vec3::from(p.frame().z());
    let n = n * n.dot(f.out).signum();
    let shift = (g.centre - p.frame().origin()).dot(n) + f.off;
    shift.abs() + (n - f.out).length() * (g.major + g.minor + 2.0 * lead)
}

/// The most two copies of one of `g`'s faces, moved each on its own, stand apart: rounding of
/// the sums and products of [`MOVES`] moves, at the size of the groove and of its place.
fn moved_off(g: &Groove) -> f64 {
    let place = (g.centre - Point3::ORIGIN).length();
    MOVES * 16.0 * f64::EPSILON * (place + g.major + g.minor)
}

/// The moves [`moved_off`] allows for.
const MOVES: f64 = 64.0;

/// The middle point of edge `e`.
fn middle(body: &Brep, e: EdgeId) -> Option<Point3> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
        EdgeShape::Collapsed => None,
    }
}

/// The definition of `g`'s round of radius `r` along the edge `e`, a circle: the ball between
/// the wall and the sphere, its feet on the two contact circles over the edge's own angles;
/// `None` where they do not give one.
///
/// # Errors
///
/// [`InsertError::Exhausted`], [`InsertError::Stopped`]: never taken for a shape not built.
fn rolled(
    body: &Brep,
    plan: &Plan,
    (g, m): (&Groove, &Meridian),
    e: EdgeId,
    (r, section): (f64, Section),
    budget: &mut Budget,
    (res, stop): (Resolution, &Stop),
) -> Result<Option<Blend>, InsertError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(None);
    };
    let Curve::Circle(c) = curve else {
        return Ok(None);
    };
    let reading = match crate::chain::read(body, e, interval.min(), budget, stop) {
        Ok(x) => x,
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let Ok((sides, _)) = crate::chain::decide_sides(body, e, &reading, r) else {
        return Ok(None);
    };
    let mut supports = Vec::with_capacity(2);
    let mut offsets = Vec::with_capacity(2);
    for (f, side) in reading.faces.into_iter().zip(sides) {
        let Some(own) = body.face(f).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let wall = f == g.face;
        let foot = if wall { m.wall } else { m.ball };
        if let Profile::Chord([on_ball, on_wall]) = m.profile {
            offsets.push(Length::from_mm(if wall { on_wall } else { on_ball }));
        }
        let Some(rail) = Frame::new(
            g.centre + g.axis * foot[1],
            Vec3::from(c.frame().z()),
            Vec3::from(c.frame().x()),
        )
        .and_then(|at| Circle::new(at, Length::from_mm(foot[0]), c.sense()).ok()) else {
            return Ok(None);
        };
        let on = match fit_pcurve(
            &Curve::Circle(rail),
            own,
            *interval,
            PcurveAim::within(res.approx().mm()),
            res,
            budget,
            stop,
        ) {
            Ok(fit) => fit.curve(),
            Err(PcurveFitError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PcurveFitError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        };
        let own = Arc::new(own.clone());
        supports.push(match plan.stand_in_of(f) {
            None => Support::new(own, side, on),
            Some(claim) => Support::standing_for(own, side, on, claim.clone()),
        });
    }
    let Ok(supports) = <[Support; 2]>::try_from(supports) else {
        return Ok(None);
    };
    let size = match offsets.as_slice() {
        &[a, b] if a != b => scx_surface::blend::Size::Offsets([a, b]),
        _ => scx_surface::blend::Size::Constant(Length::from_mm(r)),
    };
    Ok(Blend::new(supports, curve.clone(), size, section).ok())
}

/// The definition of a face the ball rolls on the sphere and on the wall's rim at the face
/// `flat`, named by the input body's edge there.
fn on_rim(
    body: &Brep,
    g: &Groove,
    blend: &Blend,
    first: EdgeId,
    flat: FaceId,
) -> Option<crate::MadeBlend> {
    let rim = body
        .face(g.face)?
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|f| f.face == flat))?
        .id();
    let curve = |e: EdgeId| match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, .. } => Some(curve.clone()),
        EdgeShape::Collapsed => None,
    };
    let wall = body.face(g.face)?.surface();
    // a trace may hold the wall continued: the sphere's is the support on its own face
    let ball = crate::on_edge::faces_of(body, first)
        .into_iter()
        .find(|f| *f != g.face)
        .and_then(|f| body.face(f))?
        .surface();
    let mut supports = blend.supports().iter();
    let support = supports
        .clone()
        .find(|s| s.surface() == ball)
        .or_else(|| supports.find(|s| s.surface() != wall))?;
    Some(crate::MadeBlend::OnEdge(crate::EdgeRoll {
        support: support.clone(),
        rim,
        rim_curve: curve(rim)?,
        spine: curve(first)?,
        size: blend.size().clone(),
        section: blend.section(),
        round: None,
    }))
}

/// The definition of a face the rim's ball rolls on its flat face and on the junction's round:
/// the rim's round `of` with that round in the wall's place, its contact there by the rim's own
/// parameter.
fn on_ring(g: &Groove, of: &crate::MadeFace, at: &OnRingAt) -> Option<crate::MadeBlend> {
    const STATIONS: u32 = 16;
    let blend = of.blend.rolled()?;
    let [a, b] = blend.supports().clone();
    // the flat face's support is the one whose surface is flat along the axis there
    let flat = |s: &Support| {
        let n = s.surface().normal(Point2::ORIGIN, ABOVE);
        matches!(
            s.analytic().unwrap_or_else(|| s.surface()),
            Surface::Plane(_)
        ) && n.is_some_and(|n| Vec3::from(n).cross(at.flat.out).length() <= SAME_WAY)
    };
    let on_flat = match (flat(&a), flat(&b)) {
        (true, false) => a,
        (false, true) => b,
        _ => return None,
    };
    let spine = blend.spine().single()?.clone();
    let over = match (on_flat.rail(), &spine) {
        (Curve2::Nurbs(n), _) => n.domain(),
        (_, Curve::Nurbs(n)) => n.domain(),
        _ => return None,
    };
    let offset = |s: f64| (spine.point(s) - g.centre).dot(at.flat.along);
    let (lo, hi) = (over.min(), over.max());
    let grows = offset(lo) < offset(hi);
    // the rim's parameter at an offset, by halving: the offset runs one way along the rim
    let place = |t: f64| {
        let (mut p, mut q) = (lo, hi);
        for _ in 0..f64::MANTISSA_DIGITS {
            let m = 0.5 * (p + q);
            if (offset(m) < t) == grows {
                p = m;
            } else {
                q = m;
            }
        }
        0.5 * (p + q)
    };
    // the wall's seam may cut the rim: the part of the run on this piece of it
    let ends = [offset(lo), offset(hi)];
    let from = at.over.min().max(ends[0].min(ends[1]));
    let to = at.over.max().min(ends[0].max(ends[1]));
    if from >= to {
        return None;
    }
    let stations = (0..=STATIONS).map(|k| {
        let t = from + (to - from) * (f64::from(k) / f64::from(STATIONS));
        let uv = at.rail.point(t);
        (place(t), [uv.x, uv.y])
    });
    let rail = seeded(stations.collect())?;
    // at the tube's outermost point, where the way out of the tube is the way from the axis
    let n = Vec3::from(at.torus.normal(Point2::ORIGIN, ABOVE)?);
    let p = at.torus.point(Point2::ORIGIN) - g.centre;
    let side = if n.dot(p) > 0.0 {
        Side::Front
    } else {
        Side::Back
    };
    let ring = Support::new(Arc::new(at.torus.clone()), side, rail);
    Blend::new(
        [ring, on_flat],
        spine,
        blend.size().clone(),
        blend.section(),
    )
    .ok()
    .map(crate::MadeBlend::Rolled)
}

/// The most the normals of one flat face, read off two bodies, differ.
const SAME_WAY: f64 = 1e-9;

/// The curve through `at`, a parameter and a point each, linear between them.
fn seeded(mut at: Vec<(f64, [f64; 2])>) -> Option<Curve2> {
    at.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut knots = vec![at.first()?.0];
    knots.extend(at.iter().map(|p| p.0));
    knots.push(at.last()?.0);
    let knots = KnotVector::new(1, knots).ok()?;
    let points = at.iter().map(|p| p.1).collect();
    let n = NurbsCurve::new(knots, points, None).ok()?;
    Some(Curve2::Nurbs(Arc::new(n)))
}

/// The definition of a face the ball rolls on the sphere and on the rim's round `face`, its
/// contact there `rail` by the edge's own parameter.
fn on_round(
    body: &Brep,
    g: &Groove,
    blend: &Blend,
    face: FaceId,
    rail: Curve2,
) -> Option<crate::MadeBlend> {
    let [a, b] = blend.supports().clone();
    let own = body.face(g.face)?;
    let (wall, ball) = if a.surface() == own.surface() {
        (a, b)
    } else {
        (b, a)
    };
    let round = body.face(face)?;
    // the ball lies on the void's side of the wall, and of its round, smooth to it
    let same = round.record().sides == own.record().sides;
    let side = match (wall.side(), same) {
        (s, true) => s,
        (Side::Front, false) => Side::Back,
        (Side::Back, false) => Side::Front,
    };
    let support = Support::new(Arc::new(round.surface().clone()), side, rail);
    let spine = blend.spine().single()?.clone();
    Blend::new(
        [support, ball],
        spine,
        blend.size().clone(),
        blend.section(),
    )
    .ok()
    .map(crate::MadeBlend::Rolled)
}

/// The torus's whole turn about its axis between the section's angles `vs` (radians), in the
/// torus's own parameters, which are turns.
fn band(t: &Torus, vs: Extent1d) -> Option<Extent2d> {
    let [lo, hi] = [vs.min(), vs.max()].map(|v| t.from_step(Point2::new(0.0, v)).y);
    Extent2d::from_bounds(0.0, lo, 1.0, hi)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::math::Affine;
    use scx_surface::Procedural;
    use scx_testkit::bodies::made;

    use super::*;

    /// The 20 mm cube turned down to radius 11, less the torus (12, 5) about z, its upper rim
    /// rounded 1: the round on the cube's face at `x = 10`.
    fn rim_round() -> Procedural {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let cube = made::block(&at(-10.0, -10.0, -10.0), [mm(20.0); 3], &doc).unwrap();
        let cylinder = made::cylinder(&at(0.0, 0.0, -11.0), mm(11.0), mm(22.0), &doc).unwrap();
        let ring = made::torus(&at(0.0, 0.0, 0.0), mm(12.0), mm(5.0), &doc).unwrap();
        let waist = boolean(&cube.body, &cylinder.body, BooleanOp::Intersect, &mut cx).unwrap();
        let body = boolean(&waist.body, &ring.body, BooleanOp::Subtract, &mut cx).unwrap();
        let body = body.body;
        let on = |f: FaceId, torus: bool| {
            let s = body.face(f).unwrap().surface();
            matches!(s, Surface::Torus(_)) == torus
        };
        let edges = body.edges().filter(|e| {
            let of: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            of.iter().any(|f| on(*f, true))
                && of.iter().any(|f| on(*f, false))
                && e.start().point().z > 0.0
        });
        let ask = BlendAsk {
            edges: edges.map(scx_brep::Edge::id).collect(),
            size: crate::Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let done = crate::blend_with(&body, &[ask], &crate::BlendOptions::default(), &mut cx);
        let done = done.unwrap().done.body;
        let beside = |f: &scx_brep::Face<'_>| {
            f.uses().all(|u| {
                let e = u.edge();
                [e.start(), e.end()].iter().all(|v| v.point().x > 8.0)
            })
        };
        let found = done.faces().filter(beside).find_map(|f| match f.surface() {
            Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
                Some(p.as_ref().clone())
            }
            _ => None,
        });
        found.unwrap()
    }

    /// Row PF7080 (t2 1230J): a rim's round gives way to the junction in its own groove, and its
    /// meeting with another junction's round bounds both. The part of [`rim_round`] with its ball
    /// of radius 10, both rims and both junctions rounded 1: over the ball's middle and under it
    /// each junction's round reaches the round of the rim beside it (from 0.6687 on), and not the
    /// one across the groove.
    #[test]
    fn a_rims_round_gives_way_to_the_junction_beside_it_alone() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let cube = made::block(&at(-10.0, -10.0, -10.0), [mm(20.0); 3], &doc).unwrap();
        let cylinder = made::cylinder(&at(0.0, 0.0, -11.0), mm(11.0), mm(22.0), &doc).unwrap();
        let ring = made::torus(&at(0.0, 0.0, 0.0), mm(12.0), mm(5.0), &doc).unwrap();
        let ball = made::sphere(&at(0.0, 0.0, 0.0), mm(10.0), &doc).unwrap();
        let body = boolean(&cube.body, &cylinder.body, BooleanOp::Intersect, &mut cx).unwrap();
        let body = boolean(&body.body, &ring.body, BooleanOp::Subtract, &mut cx).unwrap();
        let body = boolean(&body.body, &ball.body, BooleanOp::Union, &mut cx).unwrap();
        let body = body.body;
        let edges = |junction: bool, up: bool| -> Vec<EdgeId> {
            let pick = |e: &scx_brep::Edge<'_>| {
                let on = |f: fn(&Surface) -> bool| {
                    e.fins().any(|x| f(body.face(x.face).unwrap().surface()))
                };
                let sphere = on(|s| matches!(s, Surface::Sphere(_)));
                let outer = on(|s| !matches!(s, Surface::Sphere(_) | Surface::Torus(_)));
                on(|s| matches!(s, Surface::Torus(_)))
                    && (if junction { sphere } else { outer })
                    && (e.start().point().z > 0.0) == up
            };
            body.edges().filter(pick).map(scx_brep::Edge::id).collect()
        };
        let ask = |edges: &[EdgeId]| BlendAsk {
            edges: edges.to_vec(),
            size: crate::Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let of = [true, false].map(|up| (edges(true, up), edges(false, up)));
        let asks: Vec<BlendAsk> = of.iter().flat_map(|(j, r)| [ask(j), ask(r)]).collect();
        let mut budget = Budget::unlimited();
        let tol = doc.resolution().approx();
        let plan = crate::plan::plan_after(
            &body,
            &asks,
            crate::plan::Earlier::default(),
            tol,
            &mut budget,
            &stop,
            cx.settings.proofs.into(),
            cx.promotes(),
        );
        let plan = plan.unwrap();
        let with = merging(&body, &plan, &asks, &mut budget, &cx)
            .unwrap()
            .unwrap();
        assert_eq!(with.junctions.len(), 2);
        for (i, (junction, _)) in of.iter().enumerate() {
            for (k, (_, rim)) in of.iter().enumerate() {
                let gives = rim.iter().any(|&r| with.gives_way(&plan, [junction[0], r]));
                assert_eq!(gives, i == k, "junction {i}, rim {k}");
                let back = rim.iter().any(|&r| with.gives_way(&plan, [r, junction[0]]));
                assert_eq!(back, gives);
            }
        }
    }

    fn groove(centre: Point3, axis: Vec3) -> Groove {
        Groove {
            face: FaceId::from_raw(0),
            centre,
            axis,
            major: 12.0,
            minor: 5.0,
            ball: (centre, 10.0),
            up: 1.0,
        }
    }

    fn flat(g: &Groove, off: f64, out: Vec3) -> Flat {
        Flat {
            off,
            lead: 0.0,
            face: FaceId::from_raw(1),
            wall: [g.major, g.minor],
            out,
            along: g.axis.cross(out),
        }
    }

    /// The round is the rim's of the groove and the flat face it was made on, and of no other
    /// merely near them: a flat face shifted, or tilted about the ball's own foot so that the
    /// two agree there, a groove whose centre, axis or radius is off, each by less than the
    /// document's zone; nor of either of two flat faces it answers to alike.
    #[test]
    fn a_rims_round_is_read_only_on_its_own_supports() {
        let round = rim_round();
        let g = groove(Point3::ORIGIN, Vec3::Z);
        let own = flat(&g, 10.0, Vec3::X);
        let got = rounded(&round, &g, &[own], true).unwrap();
        assert!((got.off - 9.0).abs() < 1e-12 && (got.lead - 1.0).abs() < 1e-12);

        let near = 2e-6;
        assert!(rounded(&round, &g, &[flat(&g, 10.0 + near, Vec3::X)], true).is_none());
        for tilt in [Vec3::Z, Vec3::Y] {
            // through the foot the definition's plane has at the middle of the cube's face
            let foot = Vec3::new(10.0, 0.0, 27.0_f64.sqrt());
            let out = crate::crease::unit(Vec3::X + tilt * 1e-7).unwrap();
            let tilted = flat(&g, foot.dot(out), out);
            assert!(rounded(&round, &g, &[tilted], true).is_none(), "{tilt:?}");
        }
        for moved in [Vec3::X, Vec3::Y, Vec3::Z] {
            let g = groove(Point3::ORIGIN + moved * near, Vec3::Z);
            assert!(rounded(&round, &g, &[own], true).is_none(), "{moved:?}");
        }
        let turned = crate::crease::unit(Vec3::Z + Vec3::Y * 1e-7).unwrap();
        let wider = Groove {
            major: g.major + near,
            ..groove(Point3::ORIGIN, Vec3::Z)
        };
        let deeper = Groove {
            minor: g.minor + near,
            ..groove(Point3::ORIGIN, Vec3::Z)
        };
        for g in [groove(Point3::ORIGIN, turned), wider, deeper] {
            assert!(rounded(&round, &g, &[own], true).is_none(), "{g:?}");
        }

        let twin = Flat {
            face: FaceId::from_raw(2),
            ..own
        };
        assert!(rounded(&round, &g, &[own, twin], true).is_none());
        // another side of the cube is no candidate
        let side = flat(&g, 10.0, Vec3::Y);
        assert!(rounded(&round, &g, &[side, own], true).is_some());
        assert!(rounded(&round, &g, &[side], true).is_none());
    }

    /// Moved with its faces, each on its own: still the same supports.
    #[test]
    fn a_moved_rims_round_keeps_its_supports() {
        let round = Surface::Procedural(Arc::new(rim_round()));
        let axis = Vec3::new(0.3, -0.5, 0.8);
        let turn = Affine::rotation(Point3::new(3.0, 1.0, -7.0), axis, 1.234).unwrap();
        let shift = Affine::translation(Vec3::new(4_100.0, -270.0, 95.0));
        let to = |p: Point3| shift.apply(turn.apply(p));
        let moved = round.transformed(&turn).unwrap().0;
        let moved = moved.transformed(&shift).unwrap().0;
        let Surface::Procedural(round) = &moved else {
            panic!("{moved:?}");
        };
        let g = groove(to(Point3::ORIGIN), turn.apply_vec(Vec3::Z));
        let own = flat(&g, 10.0, turn.apply_vec(Vec3::X));
        let got = rounded(round, &g, &[own], true).unwrap();
        assert!((got.off - 9.0).abs() < 1e-9 && (got.lead - 1.0).abs() < 1e-9);
        assert!(rounded(round, &g, &[flat(&g, 10.0 + 2e-6, own.out)], true).is_none());
    }

    /// A C0 knot (`u = 0`) of the outer face passes through the rim: on the wall's tangent
    /// plane below it, along the axis above. The face is sharp to the wall for a piece that
    /// leaves above the knot and smooth for one that leaves below, however the piece is run
    /// through. A piece along the knot is refused: its two sides have two normals, also where
    /// each of the two is sharp to the wall.
    #[test]
    fn a_knot_through_the_rim_is_read_on_the_pieces_own_side() {
        let g = groove(Point3::ORIGIN, Vec3::Z);
        // on the wall, whose normal there is (-0.8, 0, 0.6)
        let p = Point3::new(8.0, 0.0, 3.0);
        let face = |below: Vec3| {
            let rows = [p - below, p, p + Vec3::Z];
            let net = rows
                .iter()
                .flat_map(|q| [*q - Vec3::Y, *q + Vec3::Y])
                .map(|q| [q.x, q.y, q.z]);
            let net = scx_nurbs_surface::Net::new(3, 2, net.collect()).unwrap();
            let u = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
            let s = scx_nurbs_surface::NurbsSurface::new(u, v, net, None).unwrap();
            Surface::Nurbs(Arc::new(s))
        };
        // the piece from `from` in the way `way`, asked at its start: as it is, used the other
        // way about, and with its pcurve drawn the other way
        let asked = |s: &Surface, from: Point2, way: Vec2| {
            let used = |at: Point2, way: Vec2, sense: Sense| {
                EdgeUse::new(
                    EdgeId::from_raw(0),
                    sense,
                    UseGeom::Pcurve {
                        curve: Curve2::Line(Line2::new(at, way).unwrap()),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                )
            };
            let on = used(from, way, Sense::Forward);
            let back = used(from, way, Sense::Reversed);
            let drawn_back = used(from + way, -way, Sense::Reversed);
            let got = [(&on, true), (&back, false), (&drawn_back, true)];
            let got = got.map(|(u, start)| leaves_sharp(&g, s, u, start));
            assert!(got.iter().all(|x| *x == got[0]), "{way:?}: {got:?}");
            got[0]
        };
        let knot = Point2::new(0.0, 0.0);
        let smooth_below = face(Vec3::new(0.6, 0.0, 0.8));
        for v in [-0.5, 0.0, 0.5] {
            assert_eq!(asked(&smooth_below, knot, Vec2::new(0.5, v)), Some(true));
            assert_eq!(asked(&smooth_below, knot, Vec2::new(-0.5, v)), Some(false));
        }
        let sharp_below = face(Vec3::new(1.0, 0.0, 1.0));
        for way in [Vec2::new(0.0, 0.5), Vec2::new(0.0, -0.5)] {
            assert_eq!(asked(&smooth_below, knot, way), Some(false));
            assert_eq!(asked(&sharp_below, knot, way), Some(false));
            // the same run beside the knot has one normal
            let beside = Point2::new(0.25, 0.0);
            assert_eq!(asked(&sharp_below, beside, way), Some(true));
        }
        for u in [-0.5, 0.5] {
            assert_eq!(asked(&sharp_below, knot, Vec2::new(u, 0.0)), Some(true));
        }
    }

    /// The rim's height on the wall at `x = 10`: `(10 - 12)^2 + z^2 = 5^2`.
    fn height() -> f64 {
        21.0_f64.sqrt()
    }

    /// A straight edge through `points` at `x = 10`, given by `(y, z - height())`, its knots at
    /// `knots`.
    fn edge(points: &[[f64; 2]], knots: &[f64]) -> (Curve, Extent1d) {
        let (first, last) = (knots[0], knots[knots.len() - 1]);
        let mut all = vec![first];
        all.extend(knots);
        all.push(last);
        let at = points.iter().map(|[y, z]| [10.0, *y, height() + z]);
        let n = NurbsCurve::new(KnotVector::new(1, all).unwrap(), at.collect(), None).unwrap();
        let over = Extent1d::new(first, last).unwrap();
        (Curve::Nurbs(Arc::new(n)), over)
    }

    /// The ball 1.1 on `spans` of the rim, their outer face looking along x, and its net to
    /// 2.5e-6; `None` where that is not proved.
    fn rolled_on(spans: Vec<RimSpan>) -> (OnCurve, Option<RimNet>) {
        let on = OnCurve::new(&groove(Point3::ORIGIN, Vec3::Z), spans, 1.1).unwrap();
        let (run, mut budget) = (on.run().unwrap(), Budget::unlimited());
        let net = on.net(Point3::ORIGIN, run, 2.5e-6, &mut budget, &Stop::new());
        (on, net.unwrap())
    }

    /// The rim bends by a slope at a point, inside one edge or between two: the ball's section
    /// turns there about the point, its foot by 0.88 times the slope, and the net has one of
    /// the two sections. Just past the point it is that far off the ball, which its gap must
    /// say, or the net is refused.
    #[test]
    fn a_bend_of_the_rim_is_counted_in_the_nets_gap() {
        let out = Vec3::X.map(Ivl::from);
        let h = 0.0002;
        for (slope, built) in [(0.0, true), (1e-7, true), (0.01, false)] {
            let points = [[-h, slope * h], [0.0, 0.0], [h, 0.0]];
            let (whole, over) = edge(&points, &[-h, 0.0, h]);
            let inside = pieces(&whole, over, (0.0, 1.0, true), out).unwrap().0;
            let mut between = Vec::new();
            for (k, at) in [(0, 0.0), (1, h)] {
                let (one, over) = edge(&points[k..k + 2], &[0.0, h]);
                between.extend(pieces(&one, over, (at, 1.0, true), out).unwrap().0);
            }
            for spans in [inside, between] {
                assert_eq!(spans.len(), 2);
                let (on, net) = rolled_on(spans);
                assert_eq!(net.is_some(), built, "{slope}");
                let Some(net) = net else { continue };
                let u = h + 1e-8;
                let foot = on.foot(u).unwrap();
                let surface = Surface::Nurbs(net.surface);
                let off = (surface.point(Point2::new(u, 0.0)) - foot).length();
                assert!((off - 0.88 * slope).abs() < 0.01 * slope + 1e-13, "{off:e}");
                assert!(off <= net.gap, "{slope}: {off:e} over {:e}", net.gap);
            }
        }
    }

    /// Two edges of the rim in one line, the second's own parameter from 0 or from 2^40, at the
    /// first's speed or a third of it, drawn with the run or against it: the net's side at the
    /// second's pcurve is the edge, at both ends and between.
    #[test]
    fn an_edges_pcurve_holds_far_from_the_parameters_origin() {
        let out = Vec3::X.map(Ivl::from);
        let (a, b) = (1.0 / 32_768.0, 1.0 / 512.0);
        let y = [-0.5 * (a + b), 0.5 * (a - b), 0.5 * (a + b)];
        let first = edge(&[[y[0], 0.0], [y[1], 0.0]], &[0.0, a]);
        for from in [0.0, 1_099_511_627_776.0] {
            for (slower, forward) in [(1.0, true), (1.0, false), (3.0, true), (3.0, false)] {
                let ends = if forward { [y[1], y[2]] } else { [y[2], y[1]] };
                let (curve, over) = edge(&ends.map(|y| [y, 0.0]), &[from, from + slower * b]);
                let (mut spans, ..) = pieces(&first.0, first.1, (0.0, 1.0, true), out).unwrap();
                let (own, slip, cut) =
                    pieces(&curve, over, (a, 1.0 / slower, forward), out).unwrap();
                spans.extend(own);
                let net = rolled_on(spans).1.unwrap();
                let at = [a, a + (1.0 / slower) * (over.max() - over.min())];
                let pcurve = in_step(over, at, forward).unwrap();
                let within = net.gap + slip * net.speed + cut + 256.0 * f64::EPSILON * 30.0;
                assert!(within < 1e-9, "{within:e}");
                let surface = Surface::Nurbs(net.surface);
                for t in [over.min(), over.mid(), over.max()] {
                    let off = (surface.point(pcurve.point(t)) - curve.point(t)).length();
                    assert!(off <= within, "{from} {slower} {forward}: {off:e}");
                }
            }
        }
    }

    /// A degree 2 edge from inside its first span's heavy weight, `2^53` beside 1: at its start
    /// `w = 2.5` and `y = -0.003 / 2.5`. A knot raised with the factor `1 - alpha` has `w = 3`
    /// there and the piece 1.3e-4 mm away. The pieces are the stored curve within their bound,
    /// taken whole or trimmed, with the run or against it.
    #[test]
    fn a_piece_beside_a_heavy_weight_is_the_stored_curve() {
        let heavy = 9_007_199_254_740_992.0;
        let knots = vec![-heavy, -heavy, -heavy, 0.0, 1.5, 1.5, 1.5];
        let points = [-0.003, -0.002, 0.0, 0.001].map(|y| [10.0, y, height()]);
        let weights = vec![1.0, heavy, 1.0, 1.0];
        let knots = KnotVector::new(2, knots).unwrap();
        let n = NurbsCurve::new(knots, points.to_vec(), Some(weights)).unwrap();
        let curve = Curve::Nurbs(Arc::new(n));
        let out = Vec3::X.map(Ivl::from);
        for (from, to) in [(0.0, 1.5), (0.25, 1.25)] {
            let over = Extent1d::new(from, to).unwrap();
            for forward in [true, false] {
                let (spans, slip, cut) = pieces(&curve, over, (0.0, 1.0, forward), out).unwrap();
                assert!(slip < 1e-13 && cut < 1e-13, "{slip:e} {cut:e}");
                let [span] = spans.as_slice() else {
                    panic!("{} spans", spans.len());
                };
                for k in 0..=16 {
                    let t = from + (to - from) * f64::from(k) / 16.0;
                    let at = if forward { t - from } else { to - t };
                    // from above at the knot, the span the edge is on
                    let own = curve.jet::<1>(t, scx_nurbs::Approach::Above).point;
                    let off = (span.curve.point(at) - own).length();
                    assert!(off <= cut + 1e-14, "{t} {forward}: {off:e} over {cut:e}");
                    if t == 0.0 {
                        assert!((own.y + 0.0012).abs() < 1e-15, "{}", own.y);
                    }
                }
            }
        }
    }

    /// Points of one weight, 1 or not, are the polynomial's: the pieces are those of the curve
    /// with no weights, which the net's series are tight on.
    #[test]
    fn a_curve_of_one_weight_is_its_polynomial() {
        let points = [-0.003, -0.002, 0.0, 0.001].map(|y| [10.0, y, height()]);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let (over, out) = (Extent1d::new(0.0, 2.0).unwrap(), Vec3::X.map(Ivl::from));
        let cut = |w: Option<f64>| {
            let weights = w.map(|w| vec![w; 4]);
            let n = NurbsCurve::new(knots.clone(), points.to_vec(), weights).unwrap();
            let spans = pieces(&Curve::Nurbs(Arc::new(n)), over, (0.0, 1.0, true), out);
            let spans = spans.unwrap().0.into_iter().map(|s| s.curve);
            spans.collect::<Vec<_>>()
        };
        let bare = cut(None);
        assert_eq!(bare.len(), 2);
        assert_eq!(cut(Some(1.0)), bare);
        assert_eq!(cut(Some(3.0)), bare);
    }

    /// The points of one weight are not the curve where the products of the two are not exact: a
    /// line of weights `2^-1060`, whose stored numerators give `y = 0.0009765625` at its start
    /// for a point at 0.001. No interval encloses numbers that small, so its distance from its
    /// polynomial is not known and an edge of such weights is refused. At a weight that can be
    /// enclosed that same distance, 2.34375e-5, is what [`strays`] answers.
    #[test]
    fn a_curve_of_one_weight_strays_from_its_points() {
        let w = f64::from_bits(1 << 14);
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let line = |y: f64, w: Option<[f64; 2]>| {
            let points = vec![[10.0, y, 4.0], [10.0, 0.002, 4.0]];
            NurbsCurve::new(knots.clone(), points, w.map(|w| w.to_vec())).unwrap()
        };
        let (n, bare) = (line(0.001, Some([w; 2])), line(0.001, None));
        // a point alone is read from the stored numerators, one with derivatives from the points
        let start = |n: &NurbsCurve<3>| Curve::Nurbs(Arc::new(n.clone())).point(0.0).y;
        assert_eq!((start(&n), start(&bare)), (0.000_976_562_5, 0.001));
        assert_eq!(strays(&n, 1, &bare, w, true), None);
        let moved = 0.001 - 0.000_976_562_5;
        for (y, off) in [(0.001, 0.0), (0.000_976_562_5, moved)] {
            let got = strays(&line(y, Some([3.0; 2])), 1, &bare, 3.0, true).unwrap();
            assert!((off..off + 1e-12).contains(&got), "{y}: {got:e}");
        }
        let (over, out) = (Extent1d::new(0.0, 1.0).unwrap(), Vec3::X.map(Ivl::from));
        for (weights, builds) in [([w, w], false), ([w, 1.5 * w], false), ([3.0, 3.0], true)] {
            let curve = Curve::Nurbs(Arc::new(line(0.001, Some(weights))));
            let got = pieces(&curve, over, (0.0, 1.0, true), out);
            assert_eq!(got.is_some(), builds, "{weights:?}");
        }
    }

    /// A piece of unequal weights has two readings where a product of a weight and a point is
    /// not exact: a point alone from the rounded products, one with derivatives from the weights
    /// and points. The bound holds both, with the run and against it, and is no less than the
    /// products' own roundings over the weights. Far from the origin, where those are largest
    /// beside the piece: the points are 0.1 apart at 1e6.
    #[test]
    fn a_pieces_two_readings_are_both_in_its_bound() {
        let at = |x: f64, y: f64| [1e6 + x, y - 1e6, 4.3];
        let points = vec![at(0.1, 0.1), at(0.2, 0.3), at(0.1, 0.4)];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let n = NurbsCurve::new(knots, points, Some(vec![1.1, 0.7, 1.3])).unwrap();
        let curve = Curve::Nurbs(Arc::new(n));
        let (over, out) = (Extent1d::new(0.0, 1.0).unwrap(), Vec3::X.map(Ivl::from));
        for forward in [true, false] {
            let (spans, _, cut) = pieces(&curve, over, (0.0, 1.0, forward), out).unwrap();
            let [RimSpan { curve: made, .. }] = spans.as_slice() else {
                panic!("{} spans", spans.len());
            };
            let Curve::Nurbs(net) = made else {
                panic!("{made:?}");
            };
            // how far each control point's two readings are apart
            let weighted = net.weighted_points().unwrap().iter();
            let rows = weighted.zip(net.points()).zip(net.weights().unwrap());
            let mut rounded = 0.0_f64;
            for ((h, p), &w) in rows {
                for (h, p) in h.iter().zip(p) {
                    let (product, rest) = scx_num::eft::two_prod(*p, w);
                    assert_eq!(product.to_bits(), h.to_bits());
                    rounded = rounded.max(rest.abs() / w);
                }
            }
            assert!(rounded > 1e-11, "{rounded:e}");
            assert!(cut >= rounded && cut < 1e-8, "{cut:e} under {rounded:e}");
            let own = 256.0 * f64::EPSILON * 1.5e6;
            for k in 0..=16 {
                let t = f64::from(k) / 16.0;
                let u = if forward { t } else { 1.0 - t };
                let want = curve.point(t);
                let jet = made.jet::<1>(u, scx_nurbs::Approach::Above).point;
                for got in [made.point(u), jet] {
                    let off = (got - want).length();
                    assert!(off <= cut + own, "{t} {forward}: {off:e} over {cut:e}");
                }
            }
        }
    }

    /// Offsets or a width too small for a rounding to be a share of them, or too large to
    /// multiply, are refused: the pcurve's evaluation has no bound there.
    #[test]
    fn an_edge_of_an_exceptional_width_is_refused() {
        let out = Vec3::X.map(Ivl::from);
        for width in [1e-310, 1e200] {
            let (curve, over) = edge(&[[0.0, 0.0], [1.0, 0.0]], &[0.0, width]);
            assert!(
                pieces(&curve, over, (0.0, 1.0, true), out).is_none(),
                "{width:e}"
            );
        }
    }
}
