// Written for solidcorex. Apache-2.0.
//! The crease trim (research 80, rows `BL36c`, `BL36d`, `BL36e`): where a rail leaves its face
//! partway ([`Overflow::Leaves`]), or the round is wider than a face it rolls on
//! ([`Overflow::Off`]) and the analytic roll-over does not take it, the round runs on past
//! the face's edge and is cut where it meets the body's other faces (the creases), keeping
//! what lies in the material. An `Off` chain has no trace, so its round's definition is
//! built here from the edge and its two planes (the rails continued along the edge).
//!
//! **The pin's method.** The pin's `fillet_overflow` (its `TrimAtCreases` path) builds the
//! round's sheet on the supports continued past their faces' edges, sections it by the body's
//! faces, keeps the pieces in the material, extends the supports to the new boundary and sews
//! the sheet in. The blending literature (Vida, Martin and Várady's survey; Hoschek and
//! Lasser's blending chapter) names the same rule: a round's cross-section is kept and the
//! round is trimmed by the faces it runs into.
//!
//! **Here.** The same order of work as one Boolean per round: each round's region `W`, the
//! solid between its section and the edge it rounds, swept along the edge and cut at its
//! ends, is taken away from the body, `B \ W_1 \ W_2 ...`. The boundary of the result is the
//! round continued to where it meets the body's faces (the section by the creases), only the
//! part in the material kept, the supports run on to it: the trimmed sheet sewn in, built by
//! the Boolean that sections and sews every other body. The round keeps its definition (the
//! run's supports, size and section), so [`MadeFace::blend`](crate::MadeFace::blend) stays the
//! definition the face is.
//!
//! **Concave (row `BL36d`, the pin's WR-631 finite wall).** Where every chain of an overflow
//! is concave, the region lies in the air at the edge and the round adds it: the body is
//! `B u W_1 u W_2 ...`, the same regions joined instead of taken away. The round is cut where
//! it meets the body's other faces as before: what of `W` lies in the material already adds
//! nothing, so the round runs on to the creases with the faces it meets. A concave chain is
//! taken with end planes and mitres only; a run-on past an end face, an end gap, a cliff end,
//! a mix of bends, or [`meet`]'s entry stays refused ([`RollWhy::Concave`]). A concave turned
//! round is taken only where its rail runs off a plane square to the axis across convex rims
//! onto planar walls square to that plane (row PF2225, the pin's #28050 keep-surface
//! overflow): each wall, continued up into the void, trims the round, its turned region kept
//! behind it ([`fill_walls`]); any other stays refused.
//!
//! **Taken.** Every chain of the plan convex (or every one concave, above), every link a line edge between two planes, the
//! ask a circular round or a chord. A NURBS edge proved a line and a NURBS face proved a
//! plane (a loft's flat walls, row `BL16n`, module `flat`) count as the line and the plane;
//! such faces are put on their planes before the Booleans, which do not meet a NURBS face
//! with a plane lying on it. `W` is the section (the wedge corner, the two feet and
//! the arc or chord between them) extruded along the edge and cut by one plane at each end:
//!
//! - where two rounds of one size meet at a turn of three edges, or a chain runs on from one
//!   link to the next, the mitre plane through the vertex halving the turn, normal
//!   `d1 - d2` for the edges' directions away from it. It is taken only where the two
//!   sections are mirror images in it (certified to the model's resolution), so the two
//!   regions meet on the plane with one face between them;
//! - where the chain ends on a face at a vertex of three edges (an end face), that face's
//!   plane.
//!
//! **A cylinder wall (row `PT17`, the pin's `continued_surface`, tangency-labs/smlib@db4a655).**
//! Either support of a round on a straight edge, or both, may be a cylinder whose axis runs
//! along the edge (a [`Wall`]), the other a plane. Every section square to the edge is then the same:
//! the wall is one circle through the edge, continued as itself past its face as the pin
//! continues a cylinder. The ball lies `r` off the plane and `R - r` from the axis where the
//! plane runs into the wall's circle (`R + r` where it runs outside), the nearer of the two
//! such balls past the edge; `W`'s side on the wall is the circle's short arc from the edge
//! to the foot, so `W` is still that section run along the edge, its surfaces the planes,
//! the wall's cylinder and the round's. A wall is not mirrored at a turn, not cut by another
//! round's wall and not proved apart from another region; a wall that runs on smoothly into
//! the next face is the rollover's ([`RollWhy::Rollover`]). A chord on a wall (a chamfer) is the
//! line between the feet of the ball its offsets place, as across two planes; a chord width
//! is the feet's distance there, so its ball is bisected on that distance ([`wall_width`]), not
//! read off the wedge at the edge. On two walls the ball lies `R -+ r` from each axis, where
//! the two circles meet nearest the edge inside its wedge, and both of `W`'s sides are arcs
//! ([`two_walls`]). About a circular edge's axis a sphere or torus is a wall in every plane
//! through the axis (the sphere's great circle, the torus's tube; [`meridian`]), the section
//! turned with the edge, its side on the wall an arc. A cone holding a straight edge as a
//! ruling, the other support a plane, is no extrusion: under a round or a chamfer it is
//! [`RollWhy::ConeWall`], which [`crate::cone_wall`] builds where it can (rows `PT17`,
//! `PF1290`).
//!
//! **Turned (row `BL36e`).** A circular edge between faces coaxial with it (planes square
//! to its axis, coaxial cylinders and cones) has the same section in every plane through
//! the axis, so `W` is that section turned about the axis through the edge's sweep (a whole
//! turn for a whole circle): its round is the exact torus, and its chord the exact cone,
//! plane or cylinder. Each end is cut by its end face's plane: one through the axis ends the
//! turn there; another (the pin's tangent end, a plane square to the radius) keeps the side
//! towards the arc's middle, taken only where the section lies wholly past it at the vertex
//! and wholly before it at the far end, and each rail off its own face crosses it on an
//! edge at the vertex. A mitre between turned rounds is taken only in a plane through the
//! axis. Because the region turns through the material about the axis, it may reach another
//! feature there: a face it cuts that is not the edge's, one across a face the round is off,
//! one a rail leaves onto, or one at the edge's ends is refused ([`RollWhy::Blocked`]).
//!
//! **An end section off its end face** ([`Overflow::End`], row `PF819`). A lip, a boss or a
//! notch of the end face stands in the corner the blend cuts off ([`crate::end_fits`]). The
//! region is the same, cut at the end face's plane, so what stands on the corner stays over
//! it, its foot a face of its own where it hung over the part cut off. Refused where the
//! round would share an edge with a face that is not its own or at its ends (a pocket it
//! opens, [`RollWhy::Blocked`]).
//!
//! **An end that runs out beside another round** (rows `PF899`, `PF984`, pin #12342). A wall
//! stands on a ledge, and the round of the ledge's edge is wide enough to pass under the wall:
//! its rail runs out at the ledge's end ([`EndKind::RunsOut`]). Alone it is capped on the
//! ledge's plane and leaves the wall's underside there, in the pin and here, with no crease
//! trim. Beside a round that needs the trim it is capped on that plane too ([`ran_out`]), as
//! the pin does: its `overflow_first` takes the overflowing round first, trimmed at its
//! creases, and the round that runs out in a second pass on that body, capped on the end
//! face's plane like any rail that runs out, whatever of the wall's underside the first round
//! left. The two regions lie on either side of the plane (`apart`, [`back_to_back`]), so the
//! body is the same in either order.
//!
//! **Two rounds that run out on one face from either side** (row `PF978`, pin #12342 with the
//! wall's round 1 and the ledge's 5). With no overflow in the plan, the wall's round runs out on
//! the ledge's top from above and the ledge's round from below: each section runs past the face,
//! and the face's edge the one would run on along is the edge the other's end trims, which the
//! insert does not build ([`InsertError::PastFace`]). The case is decided once, before anything
//! is inserted ([`meet`]): two chains end [`EndKind::RunsOut`] at two vertices of three edges
//! whose end face is one plane, every chain passes the checks here, and every two regions are
//! proved apart or meet back to back on that face (`apart`). Each region is then capped on the
//! face's plane, as the pin caps a rail that runs out alone, and taken away in the body's order
//! of the edges, whatever the order of the asks. The pin reaches the same body by its overflow
//! passes (`overflow_first`): the ledge's round, which overflows alone, goes first and is
//! trimmed at its creases and capped; the wall's round goes second on that body, trimmed and
//! capped the same way. The two regions lie on either side of the plane, so the order does not
//! change the body, and what each leaves on the plane (the ledge's top, the wall's underside)
//! meets the other's only where the two caps' arcs cross. Where the test fails the insert
//! answers as before. The Boolean builds the near-coincident sizes just past 3 and 4 (rows
//! `PF983`, `PF991`), so it answers there as anywhere else.
//!
//! **Two regions on either side of one end face** (row `PF989`, pin #12342 with the wall's
//! round 1 and the ledge's 7). Wherever two rounds' cuts lie on one planar end face, coplanar
//! and facing apart ([`back_to_back`]), each region lies in its own closed half-space of that
//! plane, so the two share only the plane, whichever entry made the cuts: here the ledge's round,
//! exactly as wide as the base, is off its face ([`Overflow::Off`]) and the wall's round runs
//! on that face too.
//!
//! **Pieces.** A region that leaves more separate solids than the body had (a boss that
//! stood on the part cut off alone, a wall cut through) is refused ([`RollWhy::Loose`]).
//! A region that takes the whole part (a knife edge's chamfer past where its chord keeps
//! nothing, whose limit [`crate::keeps_nothing`] did not read) is refused
//! ([`RollWhy::KeepsNothing`]); the insert names the faces' fit.
//!
//! **A knife edge on a wall** (row `PF1078`, pin #15250). Where the plane and the wall leave the
//! edge together (a cusp, no wedge), the ball of the asked size is the trace's cusp seed
//! ([`crate::trace`]'s `in_cusp`: an equal chamfer's distance), placed off the plane on the
//! wall's axis side and outside its circle ([`walled`]); `W` is then the wall's section as above.
//!
//! **Certified.** Every surface is exact: the planes, and the run's cylinder (a turned
//! round's torus, or a linear law's cone) for a circular round; the Boolean's sections and its
//! classification certify the rest. Nothing is fitted except the certified net of a curved
//! law's round ([`crate::crease_net`], row `PF1092`, ruled 12-05), the same [`Blend`] net the
//! trace route builds for that round: its rails, ruled faces, planes and end rows stay exact,
//! and the volume it removes is within the net's bound times the round's area of the true
//! envelope's. A route that would need any other fitted surface is not taken.
//! A NURBS line or plane is read only under a proof: the convex hull of its control points,
//! and [`scx_surface::recognize`]'s certificate within the approximation tolerance.
//!
//! **Refused by name** ([`RollWhy`]): a concave chain outside the concave case above
//! ([`RollWhy::Concave`]), a chain with no trace ([`RollWhy::Chain`]), an edge neither a line
//! nor a circle, a NURBS curve not proved a line among them ([`RollWhy::NotLine`]), a support
//! not a plane, a NURBS face proved one or a wall above, or one whose vertices would move past the
//! tolerance when put on its plane (for a circle: not coaxial, [`RollWhy::NotPlane`]), another section or size
//! ([`RollWhy::Section`]), a corner that is no turn of two rounds or end face
//! ([`RollWhy::Corner`]), a vertex not of three edges ([`RollWhy::Crowded`]), rounds that do
//! not mirror at their turn ([`RollWhy::NotMirror`]), an edge too short for its two end
//! planes ([`RollWhy::Short`]), a face the round is off running on smoothly into the next
//! ([`RollWhy::Rollover`], the pin's tangent rollover, a different definition), and another
//! overflow in the plan or another chain rounding an edge of the face a round is off, unless
//! every two regions are proved apart (`apart`, row `PF836`: [`RollWhy::Interacts`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, Fact, Incidences, boolean, boolean_given};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, Origins, UvSide, VertexId,
};

use scx_curve::{Circle, Curve, Line};
use scx_local::LocalError;
use scx_make::{MakeError, Span, Turn, extrude, polyhedron, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::{
    Blend, ExactRound, Law, LawRound, Measure, NetError, Section, Support, linear,
};
use scx_surface::{Definition, ProceduralError, Surface, pcurve_of};

use crate::chain::{decide_sides, read};
use crate::crease_end::EndWall;
use crate::flat::{Flats, line_of};
use crate::overflow::past_cap;
use crate::region_writer::RegionError;
use crate::trace::in_cusp;
use crate::{
    Bend, BlendAsk, CornerKind, EndKind, InsertError, MadeFace, MadeFill, Overflow, Plan,
    PlanError, RollWhy, Size, WallCause, law_at_wedge,
};

/// Why a crease trim the checks took did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CreaseError {
    /// A round's region was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// A round's region has no face on the round's surface: a defect.
    NoRound,
    /// The NURBS faces proved planes were not put on their planes (row `BL16n`).
    Flatten(LocalError),
    /// A curved law's net was not made ([`crate::crease_net`]).
    Net(NetError),
    /// A curved law's net is no procedural surface.
    Surface(ProceduralError),
    /// A curved law's region is not written ([`crate::crease_net`]): a refusal where its
    /// faces' geometry gives it no exact form or does not close a solid.
    Region(RegionError),
    /// Stopped.
    Stopped,
}

impl CreaseError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::NoRound => ErrorKind::Defect,
            Self::Region(e) => e.kind(),
            Self::Flatten(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Surface(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }
}

impl core::fmt::Display for CreaseError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Make(e) => write!(f, "a round's region is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::NoRound => write!(f, "a round's region has no face on the round"),
            Self::Flatten(e) => write!(f, "the faces read as planes are not put on them: {e}"),
            Self::Net(e) => write!(f, "a curved law's net is not made: {e}"),
            Self::Surface(e) => write!(f, "a curved law's net is no surface: {e}"),
            Self::Region(e) => write!(f, "a curved law's region is not written: {e}"),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

/// The plan's first [`Overflow::Leaves`] the crease trim is for: every overflow a rail
/// leaving and one of them not past a cap. `None` leaves the plan to [`crate::plan_overflow`].
pub(crate) fn leaves(body: &Brep, plan: &Plan) -> Option<Overflow> {
    let all = plan.overflows();
    if !all
        .iter()
        .all(|o| matches!(o, Overflow::Leaves { .. } | Overflow::Off { .. }))
    {
        return None;
    }
    all.iter().copied().find(|o| match o {
        Overflow::Leaves { chain, run, leave } => !past_cap(body, plan, *chain, *run, leave),
        Overflow::Off { .. } => true,
        Overflow::Unsettled { .. } | Overflow::End { .. } => false,
    })
}

/// The section of one round at the edge's start, and the round's surface.
struct Round {
    chain: usize,
    edge: EdgeId,
    ask: usize,
    /// The edge's start point and unit direction.
    start: Point3,
    dir: Vec3,
    /// The vectors from the edge to the feet, square to it.
    feet: [Vec3; 2],
    /// The circle's centre and radius from the edge, for a circular round.
    circle: Option<(Vec3, f64)>,
    /// The ends: the edge's start and end vertices.
    ends: [VertexId; 2],
    /// The edge's faces, in the order of `feet`.
    faces: [FaceId; 2],
    /// The round's definition, for a chain off its face from the start (no trace to take it
    /// from): the supports are the faces' planes, each rail the edge's copy through a foot.
    blend: Option<Blend>,
    /// For a circular edge, the turn it runs about (`start`, `dir`, `feet` and `circle` are
    /// then those at the edge's start).
    turned: Option<Turned>,
    /// Each support that is a cylinder along the straight edge ([`Wall`]), in the supports'
    /// order: the round stands on it continued past its face (the pin's `continued_surface`,
    /// row `PT17`). Either, or both.
    walls: [Option<Wall>; 2],
    /// A linear radius law's round ([`Taper`], row `PF1092`): `feet` and `circle` are then
    /// those at the edge's start, scaled along the edge about the cone's apex.
    taper: Option<Taper>,
    /// For a turned round, whether its ball is off each face (in the order of `feet`): the
    /// face the plan names off, and the other judged by the pin's own judge
    /// ([`turned_off`]). Unread for other rounds.
    off: [bool; 2],
}

/// The round of a linear radius law between two planes along a straight edge (row
/// `PF1092`): the pin's round is the union of its balls (WR-685), the cone through their
/// touch circles ([`scx_surface::blend::Blend::exact`], row `BL56c`). The balls' centres run
/// on a line that meets the edge where the law is zero, the cone's apex, so every section
/// square to the edge is the start's scaled about that point: by `1 + grow x` at `x` along
/// the edge.
#[derive(Clone, Copy)]
enum Taper {
    /// A linear law's: its exact cone.
    Cone {
        /// The section's scale per unit length along the edge, past 1 at the start.
        grow: f64,
        /// The edge's length.
        len: f64,
        /// The round's cone.
        cone: scx_surface::Cone,
    },
    /// A curved rolling-ball law's (row `PF1092`, ruled 12-05) or a cross-section law's (row
    /// `PF1746`): the certified net of the round's [`Blend`], the same surface the trace
    /// route builds ([`crate::crease_net`]). Every section square to the edge is the start's
    /// scaled by `law(x) / r0` about the edge.
    Net {
        /// The law, on the spine's parameter (the length from the edge's start).
        law: Law,
        /// The law at the start.
        r0: f64,
        /// The edge's length.
        len: f64,
        /// The net's sections lie square to the edge (a cross-section law's); else they are a
        /// rolling ball's touch circles, leaning by the law's rate.
        square: bool,
    },
}

impl Taper {
    /// The edge's length.
    fn len(&self) -> f64 {
        match *self {
            Self::Cone { len, .. } | Self::Net { len, .. } => len,
        }
    }

    /// The most the section is scaled over the edge: a bound for a net's (its largest
    /// Bernstein value bounds the law).
    fn most(&self) -> f64 {
        match *self {
            Self::Cone { grow, len, .. } => (1.0 + grow * len).max(1.0),
            Self::Net { law, r0, .. } => (law.largest() / r0).max(1.0),
        }
    }
}

impl Round {
    /// Whether either support is a [`Wall`].
    fn walled(&self) -> bool {
        self.walls.iter().any(Option::is_some)
    }

    /// How much larger than at the start the section is at `x` along the edge.
    fn scale(&self, x: f64) -> f64 {
        match self.taper {
            None => 1.0,
            Some(Taper::Cone { grow, .. }) => 1.0 + grow * x,
            Some(Taper::Net { law, r0, .. }) => law.at(x) / r0,
        }
    }

    /// Rail `k`: its point at the edge's start and its direction per unit length along the
    /// edge (the foot's scaled copy runs on with the section). A net's rail is curved: this is
    /// its chord from the start to the end, exact at both ends' sections, which is where its
    /// cuts are (a net's round is cut only square to the edge, [`region`]).
    fn rail(&self, k: usize) -> (Point3, Vec3) {
        let foot = self
            .feet
            .get(k)
            .copied()
            .unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        let grow = match self.taper {
            Some(Taper::Cone { grow, .. }) => grow,
            Some(t @ Taper::Net { len, .. }) if len > 0.0 => (self.scale(t.len()) - 1.0) / len,
            None | Some(Taper::Net { .. }) => 0.0,
        };
        (self.start + foot, self.dir + foot * grow)
    }
}

/// A round's support that is a cylinder whose axis runs along the straight edge: in every
/// section square to the edge it is one circle through the edge, so the region between the
/// round and its supports is still that section run along the edge, the wall's side an arc.
#[derive(Clone, Copy)]
struct Wall {
    /// Which support (an index into `feet` and `faces`).
    k: usize,
    /// The vector from the edge's start to the axis, square to the edge.
    centre: Vec3,
    radius: f64,
}

/// The turn of a circular edge: the section is the same in every plane through the axis,
/// turned with the edge.
#[derive(Clone, Copy)]
struct Turned {
    centre: Point3,
    /// The unit axis, the edge running right-handed about it.
    axis: Vec3,
    radius: f64,
    /// The angle from the edge's start to its end.
    sweep: f64,
    /// The edge is a whole circle.
    whole: bool,
}

impl Turned {
    /// `w` turned by `angle` about the axis.
    fn turn(&self, w: Vec3, angle: f64) -> Vec3 {
        let (s, c) = (fmath::sin(angle), fmath::cos(angle));
        let a = self.axis;
        w * c + a.cross(w) * s + a * (a.dot(w) * (1.0 - c))
    }

    /// The angle of the vertex `v` of `r` along the edge: 0 at its start.
    fn angle(&self, r: &Round, v: VertexId) -> f64 {
        if r.ends[0] == v { 0.0 } else { self.sweep }
    }
}

/// `r`'s section where it reaches its end vertex `v`: the direction of the edge away from
/// `v`, the feet and the circle's centre there.
fn at_end(r: &Round, v: VertexId) -> (Vec3, [Vec3; 2], Option<(Vec3, f64)>) {
    let Some(t) = r.turned else {
        let (d, x) = if r.ends[0] == v {
            (r.dir, 0.0)
        } else {
            (-r.dir, r.taper.map_or(0.0, |t| t.len()))
        };
        let k = r.scale(x);
        return (
            d,
            r.feet.map(|f| f * k),
            r.circle.map(|(c, rad)| (c * k, rad * k)),
        );
    };
    let angle = t.angle(r, v);
    let dir = t.turn(r.dir, angle);
    let d = if r.ends[0] == v { dir } else { -dir };
    (
        d,
        r.feet.map(|f| t.turn(f, angle)),
        r.circle.map(|(c, rad)| (t.turn(c, angle), rad)),
    )
}

/// One end plane of a round's region: through `at`, keeping `(p - at) . normal >= 0`.
#[derive(Clone, Copy)]
struct Cut {
    at: Point3,
    normal: Vec3,
    /// The end face the region runs on through, past the body ([`line_cap`]'s run-on): the
    /// Boolean then trims the round at the creases beyond it.
    past: Option<FaceId>,
    /// A face of the round a rail runs off across a cliff at this end (the pin's cliff
    /// overflow, `fillet_cliff_overflow`, row `BL16-rest`): the face ends short of the rail
    /// along the end face's edge, so the region runs on past it and the faces it changes are
    /// checked after the Boolean ([`ran_past`]).
    cliff: Option<FaceId>,
    /// The planar end face whose plane this is.
    on: Option<FaceId>,
    /// At a turn whose rounds do not mirror: the part of the region past this plane.
    gap: Option<Gap>,
    /// At a turn of two circular rounds of unequal radii ([`crossed`]): the neighbour and the
    /// reach of the two regions' common part.
    crossing: Option<Crossing>,
    /// At a convex turn whose rounds do not mirror ([`TurnWalls::convex`], row `PF1959`): the
    /// neighbour whose wall this plane is. Each region is cut on the other's wall, so the two
    /// are taken away in either order.
    wall: Option<EdgeId>,
    /// At a vertex of four edges capped on one planar end face alone ([`short_face`]), the
    /// other end face where it is curved: the order of the two was read from its tangent plane
    /// at the vertex, so the region must leave it whole (checked after the Boolean, [`take`]).
    /// Capped on a curved end face ([`end_wall`]), the planar one beside it, alike.
    beside: Option<FaceId>,
    /// At a vertex of four edges whose rails reach a curved end face first ([`end_wall`],
    /// rows PF1997, PF2014): the plane stands past the vertex where the face's surface ends
    /// every line of the region, and the region less the solid that surface bounds (or kept
    /// inside it) is the round ended on that face's surface continued
    /// ([`crate::crease_end`]).
    end_wall: Option<EndWall>,
}

/// At a turn of two circular rounds of unequal radii ([`crossed`], row `PF1438`): the
/// region is cut on the neighbour's wall, and the two regions' common part, each run on past
/// the vertex, is joined to the first one's ([`corner_piece`]).
#[derive(Clone, Copy)]
struct Crossing {
    /// The neighbour's edge.
    with: EdgeId,
    /// How far from the vertex, along either round, the two regions may still meet
    /// ([`Gap::reach`]'s bound).
    reach: f64,
}

/// The part of a round's region past the neighbour's wall at a turn of two rounds whose walls
/// lean differently ([`uneven`], row `PF837`): in the neighbour's wedge, on this round's own
/// side of the plane through the crossing of the two blend surfaces.
#[derive(Clone, Copy)]
struct Gap {
    /// The corner.
    vertex: VertexId,
    /// The neighbour's edge.
    with: EdgeId,
    /// The wedge: from its apex (the vertex) to the neighbour's foot on its own wall, and past
    /// its foot on the shared face.
    wedge: [Vec3; 3],
    /// The neighbour's direction away from the vertex.
    along: Vec3,
    /// The plane through the crossing, its normal to this round's side.
    at: Point3,
    normal: Vec3,
    /// How far from the vertex, along either round, the two prisms may still meet, with room:
    /// with `s` the longest foot and `a` the angle between the edges, a point of both is
    /// `p d1 + x = q d2 + y` with `|x| <= s` and `|y| <= 2 s`, so `|p|` and `|q|` are within
    /// `3 s / sin a`.
    reach: f64,
}

impl Gap {
    /// The corners of the wedge between the crossing's plane and a square end past the reach
    /// of both prisms, and past that plane's corners.
    fn corners(&self, v: Point3) -> Option<[Point3; 6]> {
        let den = self.along.dot(self.normal);
        let at = self
            .wedge
            .map(|w| (self.at - (v + w)).dot(self.normal) / den);
        // the far end is away from the neighbour's edge
        let far = at.into_iter().fold(0.0, f64::min) - self.reach;
        if !far.is_finite() || at.iter().any(|t| !t.is_finite()) {
            return None;
        }
        let mut out = [v; 6];
        for (j, (w, t)) in self.wedge.iter().zip(at).enumerate() {
            *out.get_mut(j)? = v + *w + self.along * t;
            *out.get_mut(j + 3)? = v + *w + self.along * far;
        }
        Some(out)
    }
}

/// What [`crease`] answers: the body, its changes, the made faces and fills (none).
type Creased = (Brep, Changes, Vec<MadeFace>, Vec<MadeFill>);

/// `Err(why)` out of a check.
type Check<T> = Result<T, RollWhy>;

pub(crate) fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// The plan's chains, each round taken away from `body` (module docs).
///
/// # Errors
///
/// [`InsertError::Unrolled`] for `overflow` with the [`RollWhy`] where a check refuses;
/// [`InsertError::Crease`] where a region is not made or a Boolean does not finish;
/// [`InsertError::Plan`] where an edge cannot be read.
pub(crate) fn crease(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let ready = match prepare(body, plan, asks, overflow, Entry::Overflow, budget, cx) {
        Ok(r) => r,
        // a round on a plane and a cone wall, decided from the geometry in closed form before
        // any march, with no cause to refuse or with its centres folding back past an end of
        // the edge (row PT17): its region is no sweep, so the solid between its exact sheet
        // and the edge is taken away ([`crate::cone_wall`], which refuses a fold on the edge
        // itself); the refusal stands where that is not built. A route chosen from the
        // geometry, not a second try: nothing before it was built
        Err(
            e @ InsertError::Unrolled {
                why:
                    RollWhy::ConeWall {
                        cause: None | Some(WallCause::Folds { .. }),
                        ..
                    },
                ..
            },
        ) => {
            let fold = match &e {
                InsertError::Unrolled {
                    why:
                        RollWhy::ConeWall {
                            cause: Some(WallCause::Folds { t, centre }),
                            ..
                        },
                    ..
                } => Some((*t, *centre)),
                _ => None,
            };
            // over a chain of more than one link, with no fold (row PF2558, ruled 12-09): the
            // pin's own route, its sheet traced past the faces, trimmed at the creases and
            // sewn in ([`crate::crease_sheet::sheet_trim`]); one-link walls keep their closed
            // form. Chosen from the plan's chain, not a second try
            if fold.is_none()
                && let [planned] = plan.chains()
                && planned.chain().links().len() > 1
            {
                return crate::crease_sheet::sheet_trim(body, asks, budget, cx)?.ok_or(e);
            }
            return crate::cone_wall::cone_wall(body, plan, asks, fold, budget, cx)?.ok_or(e);
        }
        // a wall no closed form takes (PF1302): the same region from the traced sheet, with no
        // fold decided up front (a fold on or short of the edge leaves the trace short of its
        // ends, and the refusal stands); a route chosen from the supports' kinds, not a retry
        Err(
            e @ InsertError::Unrolled {
                why: RollWhy::TracedWall { .. },
                ..
            },
        ) => {
            return crate::cone_wall::cone_wall(body, plan, asks, None, budget, cx)?.ok_or(e);
        }
        Err(e) => return Err(e),
    };
    take(body, plan, asks, ready, budget, cx)
}

/// How the crease trim was entered: by an overflow of the plan or of the ends, or by
/// [`meet`]'s test, which also asks every two regions to be proved apart or to meet back to
/// back on the one end face both run out on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Entry {
    Overflow,
    Meet,
}

/// The rounds and their regions, every check passed: what [`take`] takes away.
struct Ready {
    overflow: Overflow,
    rounds: Vec<Round>,
    regions: Vec<(Brep, FaceId)>,
    /// The end faces each region runs on through, by round.
    cuts_of: Vec<[Option<(FaceId, VertexId)>; 2]>,
    /// The faces each region runs off across a cliff, by round (row `BL16-rest`).
    cliffs_of: Vec<[Option<FaceId>; 2]>,
    /// The end faces beside each region's cap it must leave whole, with their vertex
    /// ([`Cut::beside`]).
    besides_of: Vec<[Option<(FaceId, VertexId)>; 2]>,
    flats: Flats,
    tol: f64,
    /// Every chain concave: the regions are added to the body, not taken away (row `BL36d`).
    fill: bool,
    /// The walls each region is kept behind, by round ([`fill_walls`]).
    walls_of: Vec<Vec<FillWall>>,
}

/// Rounds whose rails run out on one planar end face from either side (row `PF978`, pin
/// #12342 wall 1 with ledge 5): with no overflow in the plan, two chains end
/// [`EndKind::RunsOut`] at two vertices of three edges whose end face is one plane. Each
/// section runs past the face (the `PT10c` run-on), and the face's edge at one end is the
/// edge the other end trims, which the insert does not build ([`InsertError::PastFace`]).
/// Where two such ends meet ([`met_ends`]), the route is the crease trim's, decided here up
/// front as the pin decides its `trim_at_creases` from the session's section ends before
/// trimming: every chain is the crease trim's (straight circular rounds and chords of line
/// edges between planes) and every two regions are proved apart or meet back to back on that
/// face, the body less each region, as [`crease`]; its refusals are the answer (row `PF1219`:
/// no fallback to the insert's routed path). `None` where no two such ends meet, or a chain
/// is concave (the regions are taken away, never added, on this entry): the insert then
/// answers as before.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`] from the test;
/// [`InsertError::Unrolled`] from the crease's checks; [`InsertError::Crease`] where a
/// Boolean does not finish, and the refusals of the checks after the Booleans, as [`crease`].
pub(crate) fn meet(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    // the meeting ends' regions are taken away: a plan with a concave chain is not the crease
    // trim's here (`prepare`'s first check for this entry), decided from the plan's bends
    if plan
        .chains()
        .iter()
        .any(|planned| planned.bend() != Bend::Convex)
    {
        return Ok(None);
    }
    let tol = cx.doc.resolution().approx().mm();
    let Some(overflow) = met_ends(body, plan, tol) else {
        return Ok(None);
    };
    let ready = prepare(body, plan, asks, overflow, Entry::Meet, budget, cx)?;
    take(body, plan, asks, ready, budget, cx).map(Some)
}

/// The first of two [`EndKind::RunsOut`] ends of different chains on one planar end face
/// ([`meet`]), as the [`Overflow::End`] of the first, or `None`. `None` too where a chain's
/// edge is neither a line (a NURBS one proved a line within `tol`) nor a circle (row
/// PF1906): such a chain is not the crease trim's ([`RollWhy::NotLine`]), so the route is
/// the insert's, which builds ends apart on the face as rounds of any edge. The pin's
/// `trim_at_creases` trims any blend's sheet; this crease trim takes only those rounds.
fn met_ends(body: &Brep, plan: &Plan, tol: f64) -> Option<Overflow> {
    if !plan.overflows().is_empty() {
        return None;
    }
    let crease_shaped = |e: EdgeId| {
        body.edge(e).is_some_and(|edge| match edge.shape() {
            EdgeShape::Curve { curve, interval } => match curve {
                Curve::Line(_) | Curve::Circle(_) => true,
                Curve::Nurbs(_) => line_of(curve, *interval, tol).is_some(),
                _ => false,
            },
            EdgeShape::Collapsed => false,
        })
    };
    if !plan
        .chains()
        .iter()
        .all(|p| p.chain().links().iter().all(|l| crease_shaped(l.edge())))
    {
        return None;
    }
    let mut ends: Vec<(usize, VertexId, FaceId)> = Vec::new();
    for c in plan.corners() {
        if c.kind() != CornerKind::End(EndKind::RunsOut) {
            continue;
        }
        let ([e], Some(vx)) = (c.blended(), body.vertex(c.vertex())) else {
            continue;
        };
        // a round rolled over onto the face beyond (row PF80) is on that face, which the
        // trim's round between the edge's own faces is not (row PF1186, the pin's #18411)
        if plan.rolled_over().iter().any(|r| r.edge == *e) {
            continue;
        }
        let Some(chain) = plan
            .chains()
            .iter()
            .position(|p| p.chain().links().iter().any(|l| l.edge() == *e))
        else {
            continue;
        };
        let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        es.sort_unstable();
        es.dedup();
        let Some(g) = end_face(body, *e, &es) else {
            continue;
        };
        if !matches!(
            body.face(g).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        ) {
            continue;
        }
        if ends
            .iter()
            .any(|&(o, w, f)| o != chain && w != c.vertex() && f == g)
        {
            let (chain, vertex, face) = *ends.iter().find(|&&(o, _, f)| o != chain && f == g)?;
            return Some(Overflow::End {
                chain,
                vertex,
                face,
                met: None,
            });
        }
        ends.push((chain, c.vertex(), g));
    }
    None
}

/// The one face at a vertex of three edges `es` that is not one of edge `e`'s faces.
fn end_face(body: &Brep, e: EdgeId, es: &[EdgeId]) -> Option<FaceId> {
    if es.len() != 3 {
        return None;
    }
    let ours: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
    let mut theirs: Vec<FaceId> = es
        .iter()
        .filter(|x| **x != e)
        .filter_map(|x| body.edge(*x))
        .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !ours.contains(f))
        .collect();
    theirs.sort_unstable();
    theirs.dedup();
    match theirs[..] {
        [g] => Some(g),
        _ => None,
    }
}

/// The chain of an overflow.
const fn overflow_chain(o: &Overflow) -> usize {
    match *o {
        Overflow::Leaves { chain, .. }
        | Overflow::Off { chain, .. }
        | Overflow::Unsettled { chain, .. }
        | Overflow::End { chain, .. } => chain,
    }
}

/// Row `PF1204`: whether the crease trim, entered by `overflow`, a leave past its planar end
/// face ([`Plan::beyond`]), refuses that leave at its rounds' sections or end cuts: an end cut
/// with a gap (an uneven turn) or a run-on past the end face, or any other refusal of the
/// rounds and cuts before a region is made ([`cut_rounds`]). Such a leave runs out at its end
/// face instead ([`crate::plan::plan_run_out`]), decided here before anything is built, as the
/// pin decides an end face's trim from the corner's rails up front (`fillet_corner/p3.rs`
/// `adjust_topology_nx2_with`). Reads only: sections and cut planes, no region or Boolean.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out, the call is stopped or an edge is not read.
pub(crate) fn beyond_refused(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    match cut_rounds(body, plan, asks, overflow, Entry::Overflow, budget, cx) {
        // a cone wall's refusal may still be built by [`crate::cone_wall`] ([`crease`])
        Ok(_)
        | Err(InsertError::Unrolled {
            why: RollWhy::ConeWall { .. } | RollWhy::TracedWall { .. },
            ..
        }) => Ok(false),
        Err(InsertError::Unrolled { .. }) => Ok(true),
        Err(e) => Err(e),
    }
}

/// The crease trim's rounds and their end cuts, every check of them passed ([`prepare`]'s
/// first half).
struct Cuts {
    rounds: Vec<Round>,
    ends_of: Vec<[Option<Cut>; 2]>,
    /// The walls each round's region is kept behind, by round ([`fill_walls`]).
    walls_of: Vec<Vec<FillWall>>,
    flats: Flats,
    fill: bool,
    /// A chain whose round is off a face another chain rounds: the regions are proved apart.
    near: Option<usize>,
}

/// Every check of the crease trim's rounds and end cuts, entered by `overflow`: no region yet.
fn cut_rounds(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    entry: Entry,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cuts, InsertError> {
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    let tol = cx.doc.resolution().approx().mm();
    // a rail leaving past its planar end face: refused here, it runs out at the end face
    // instead (row BL23), so the run-on ([`line_cap`]) is not taken
    let beyond = matches!(
        overflow,
        Overflow::Leaves { chain, run, leave } if plan.beyond(chain, run, &leave)
    );
    let mut rounds = Vec::new();
    let mut flats = Flats::default();
    // every chain concave (row `BL36d`): the regions are added. Only an overflow's own
    // chains, every one concave, are taken so; a mix of bends is refused as before.
    let fill = entry == Entry::Overflow
        && plan
            .chains()
            .iter()
            .all(|planned| planned.bend() == Bend::Concave);
    let bend = if fill { Bend::Concave } else { Bend::Convex };
    let mut walls_of: Vec<Vec<FillWall>> = Vec::new();
    for (chain, planned) in plan.chains().iter().enumerate() {
        if planned.bend() != bend {
            return Err(refuse(RollWhy::Concave));
        }
        // a chain with no trace is one off its face from the start (its blend made here)
        let off = plan
            .overflows()
            .iter()
            .any(|o| matches!(o, Overflow::Off { chain: c, .. } if *c == chain));
        if planned.trace().is_none() && !off {
            return Err(refuse(RollWhy::Chain));
        }
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        for link in planned.chain().links() {
            budget.charge(1)?;
            let mut r = match section(
                body,
                chain,
                planned.ask(),
                ask,
                link.edge(),
                off,
                &mut flats,
                budget,
                cx,
            )? {
                Ok(r) => r,
                Err(why) => return Err(refuse(why)),
            };
            if r.turned.is_some() {
                r.off = turned_off(body, plan, &r, ask, budget, cx)?;
            }
            // a concave turned round is taken only where its rail runs off a plane square to
            // the axis across convex rims onto planar walls, which trim it (row PF2225, the
            // pin's #28050); otherwise not: its region's checks (`strayed`) read what a
            // Boolean took away
            let walls = if fill && r.turned.is_some() {
                match fill_walls(body, &r, tol) {
                    Some(w) => w,
                    None => return Err(refuse(RollWhy::Concave)),
                }
            } else {
                Vec::new()
            };
            walls_of.push(walls);
            rounds.push(r);
        }
    }
    // a law's round is taken alone and away (row `PF1092`): its region is not compared with
    // another's, mitred, or added
    if rounds.iter().any(|r| r.taper.is_some()) && (rounds.len() > 1 || fill) {
        return Err(refuse(RollWhy::Section));
    }
    // entered by [`meet`]'s test, the regions are taken away in the body's order of their
    // edges, whatever the order of the asks
    if entry == Entry::Meet {
        // (never a concave entry, so no walls to keep in order with the rounds)
        rounds.sort_by_key(|r| r.edge);
    }
    // a face a round is off that runs on smoothly into the next face is rolled over there,
    // not cut at a crease
    for o in plan.overflows() {
        if let Overflow::Off { edge, face, .. } = o
            && let Some(x) = smooth_edge(body, plan, *face, *edge, budget, cx)?
        {
            // a face beyond that does not carry the ball (row `PF80`): no ball of the size.
            // A wall runs on into its own cylinder continued, which carries the ball: it is
            // the rollover's
            let wall = rounds.iter().any(|r| {
                r.walls
                    .iter()
                    .flatten()
                    .any(|w| r.faces.get(w.k) == Some(face))
            });
            return Err(refuse(match plan.folded_onto(*edge, *face) {
                Some(beyond) if !wall => RollWhy::Folds { face: beyond },
                _ => RollWhy::Rollover { edge: x },
            }));
        }
    }
    // a face a round is off whose other edge another chain rounds: the two rounds may meet
    // over the face (a narrow flat both swallow), which their two cut regions do not build,
    // so the regions are proved apart below
    let mut near = None;
    for o in plan.overflows() {
        let Overflow::Off { chain, edge, face } = o else {
            continue;
        };
        let Some(f) = body.face(*face) else {
            continue;
        };
        let bounds: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
        for (c, other) in plan.chains().iter().enumerate() {
            if c == *chain {
                continue;
            }
            budget.charge(1)?;
            if other
                .chain()
                .links()
                .iter()
                .any(|l| l.edge() != *edge && bounds.contains(&l.edge()))
            {
                near = near.or(Some(c));
            }
        }
    }
    // each round's end cuts
    let mut ends_of: Vec<[Option<Cut>; 2]> = Vec::with_capacity(rounds.len());
    for r in &rounds {
        let mut cuts = [None; 2];
        // a whole circle's region is its section turned a whole turn: no ends to cut
        let whole = r.turned.is_some_and(|t| t.whole);
        for (k, v) in r.ends.into_iter().enumerate() {
            if whole {
                break;
            }
            // the tangent planes at a crowded end vertex's curved faces ([`short_face`])
            let tangents = curved_tangents(body, r, v, budget, cx.stop)?;
            let cut: Cut = loop {
                // an end face written as a NURBS surface is read (`flat`) when a cut first
                // asks for it, and the cut tried again
                match end_cut(body, plan, &rounds, r, v, &flats, &tangents, tol) {
                    Ok(c) => break c,
                    Err(RollWhy::NotPlane { face }) if !flats.tried(face) => {
                        flats.plane(body, face, r.chain, budget, cx)?;
                        // a face that is not a NURBS surface (a cylinder, a cone) is never
                        // read, so it never counts as tried: asking again would loop for
                        // good. Its refusal stands.
                        if !flats.tried(face) {
                            return Err(refuse(RollWhy::NotPlane { face }));
                        }
                    }
                    Err(why) => return Err(refuse(why)),
                }
            };
            // a corner of unequal walls on a rail leaving past its planar end face: the rail
            // runs out at the end face (row BL23), as the pin runs it out there before its
            // corner fills the gap, so the gap is not filled here (row PF985)
            // a concave round is cut at end planes and mitres only: a run-on past the end
            // face, a gap's part or a cliff are read for a region taken away
            // a wall cut (row `PF1959`) is read for a region taken away too
            if fill
                && (cut.past.is_some()
                    || cut.gap.is_some()
                    || cut.cliff.is_some()
                    || cut.wall.is_some())
            {
                return Err(refuse(RollWhy::Concave));
            }
            if beyond && let Some(g) = cut.gap {
                return Err(refuse(RollWhy::NotMirror { vertex: g.vertex }));
            }
            // a run-on past the end face: every edge at the vertex convex, so the body
            // lies behind the end face there
            // (a turned round's short end, row PF2306: [`turned_short_run_on`])
            if let Some(g) = cut.past
                && (beyond
                    || !(convex_edges_at(body, v, r, budget, cx)?
                        || turned_short_run_on(body, r, v, g, budget, cx)?))
            {
                return Err(refuse(RollWhy::Cap { vertex: v }));
            }
            if let Some(slot) = cuts.get_mut(k) {
                *slot = Some(cut);
            }
        }
        ends_of.push(cuts);
    }
    Ok(Cuts {
        rounds,
        ends_of,
        walls_of,
        flats,
        fill,
        near,
    })
}

/// Every check of the crease trim, and the regions: no Boolean yet.
fn prepare(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    entry: Entry,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Ready, InsertError> {
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    let tol = cx.doc.resolution().approx().mm();
    let Cuts {
        rounds,
        ends_of,
        walls_of,
        flats,
        fill,
        near,
    } = cut_rounds(body, plan, asks, overflow, entry, budget, cx)?;
    // entered by [`meet`]'s test, every two regions are proved apart or meet back to back
    let near = near.or_else(|| (entry == Entry::Meet).then_some(overflow_chain(&overflow)));
    if let Some(chain) = near
        && !all_apart(&rounds, &ends_of, cx.doc.resolution().zone().mm(), budget)?
    {
        return Err(refuse(RollWhy::Interacts { chain }));
    }
    // each round's region, cut at both ends
    let mut regions = Vec::with_capacity(rounds.len());
    // the end faces each region runs on through, by round
    let mut cuts_of: Vec<[Option<(FaceId, VertexId)>; 2]> = Vec::with_capacity(rounds.len());
    // the faces each region runs off across a cliff, by round (row BL16-rest)
    let mut cliffs_of: Vec<[Option<FaceId>; 2]> = Vec::with_capacity(rounds.len());
    // the curved end faces each region leaves whole, by round
    let mut besides_of: Vec<[Option<(FaceId, VertexId)>; 2]> = Vec::with_capacity(rounds.len());
    let ends_cuts = ends_of.clone();
    for ((r, cuts), walls) in rounds.iter().zip(ends_of).zip(&walls_of) {
        budget.charge(1)?;
        let made = if let Some(t) = r.turned {
            turned_region(r, &t, &cuts, walls, budget, cx)
        } else {
            let [Some(c0), Some(c1)] = cuts else {
                return Err(refuse(RollWhy::Short { edge: r.edge }));
            };
            region(r, &[c0, c1], budget, cx)
        };
        // a region that is not made, run on or not, answers its own cause (row PF1965: a
        // run-on's was named `Cap`, which hid it)
        let made = match made {
            Ok(Ok(w)) => w,
            Ok(Err(why)) => return Err(refuse(why)),
            Err(cause) => {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause,
                });
            }
        };
        regions.push(made);
        let mut pasts = [None; 2];
        for ((slot, v), c) in pasts.iter_mut().zip(r.ends).zip(cuts) {
            *slot = c.and_then(|c| c.past).map(|g| (g, v));
        }
        cuts_of.push(pasts);
        let mut besides = [None; 2];
        for ((slot, v), c) in besides.iter_mut().zip(r.ends).zip(cuts) {
            *slot = c.and_then(|c| c.beside).map(|g| (g, v));
        }
        besides_of.push(besides);
        // a region off a face across its cliff runs off both faces it rounds: the faces
        // across either one's edges are its creases
        let cliff = cuts.iter().flatten().any(|c| c.cliff.is_some());
        cliffs_of.push(if cliff { r.faces.map(Some) } else { [None; 2] });
    }
    // two circular rounds of unequal radii at a turn ([`crossed`]): their common part past
    // the corner joined to the first one's region, once
    let mut regions = regions;
    for (i, r) in rounds.iter().enumerate() {
        for (k, c) in ends_cuts.get(i).into_iter().flatten().enumerate() {
            let Some(rb) = c.and_then(|c| c.crossing) else {
                continue;
            };
            let Some(&v) = r.ends.get(k) else {
                continue;
            };
            let Some(j) = rounds.iter().position(|o| o.edge == rb.with) else {
                continue;
            };
            let ob = ends_cuts
                .get(j)
                .into_iter()
                .flatten()
                .flatten()
                .find_map(|c| c.crossing.filter(|b| b.with == r.edge));
            let (Some(ob), Some(o)) = (ob, rounds.get(j)) else {
                return Err(refuse(RollWhy::NotMirror { vertex: v }));
            };
            if j < i {
                continue;
            }
            budget.charge(1)?;
            // the cut's point is the vertex ([`crossed`])
            let at = c.map_or(r.start, |c| c.at);
            let piece = match corner_piece((r, rb), (o, ob), at, budget, cx) {
                Ok(Ok(p)) => p,
                Ok(Err(why)) => return Err(refuse(why)),
                Err(cause) => {
                    return Err(InsertError::Crease {
                        chain: r.chain,
                        cause,
                    });
                }
            };
            let Some((w, _)) = regions.get(i) else {
                continue;
            };
            let joined = boolean(w, &piece, BooleanOp::Union, cx)
                .map_err(|e| InsertError::Crease {
                    chain: r.chain,
                    cause: CreaseError::Boolean(e),
                })?
                .body;
            let tol = cx.doc.resolution().approx().mm();
            let Some(round) = joined.faces().find(|f| on_round(r, f.surface(), tol)) else {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause: CreaseError::NoRound,
                });
            };
            let id = round.id();
            if let Some(slot) = regions.get_mut(i) {
                *slot = (joined, id);
            }
        }
    }
    Ok(Ready {
        overflow,
        rounds,
        regions,
        cuts_of,
        cliffs_of,
        besides_of,
        flats,
        tol,
        fill,
        walls_of,
    })
}

/// The tangent contacts of region `w` (its round face `round`, a blend net) with `at`, the
/// body the region is taken from: each edge of the round that lies on one of `r`'s planar
/// supports, on each face of `at` on that plane. The supports are planes the round was
/// built tangent to, its rails on them (`crease_net::law_rail`); the Boolean proves each.
///
/// Only a circle section is stated: the ball's arc is tangent to its supports to the first
/// order, the contact the Boolean proves (the net's rows past the rim's two off the plane).
/// A Gⁿ section meets them to a higher order (row PF1753), which that proof does not take
/// (its third row lies on the plane too, read as no tangent contact), and a chord crosses
/// them; a conic's net is not known to keep its third row off. None of those is stated, and
/// their pairs are traced as before.
fn tangent_facts(body: &Brep, r: &Round, w: &Brep, round: FaceId, at: &Brep) -> Incidences {
    let Some(face) = w.face(round) else {
        return Incidences::NONE;
    };
    let Surface::Procedural(p) = face.surface() else {
        return Incidences::NONE;
    };
    let Definition::Blend(b) = p.definition() else {
        return Incidences::NONE;
    };
    if b.base().blend().section() != Section::Circle {
        return Incidences::NONE;
    }
    let zone = at.resolution().zone().mm();
    let mut facts = Vec::new();
    for support in r.faces {
        let Some(s) = body.face(support).map(|f| f.surface().clone()) else {
            continue;
        };
        let Surface::Plane(plane) = &s else {
            continue;
        };
        let (o, z) = (plane.frame().origin(), *plane.frame().z());
        for u in face.uses() {
            let edge = u.edge();
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
                continue;
            };
            // The rail is the law's polynomial on the support (`law_rail`): its control
            // points lie on the plane.
            let Curve::Nurbs(n) = curve else {
                continue;
            };
            let on = n.points().iter().all(|q| {
                let d = Point3::new(q[0], q[1], q[2]) - o;
                d.dot(z).abs() <= zone
            });
            if !on {
                continue;
            }
            // The region's side face from the rail to its stand-off (`crease_net`'s ruled
            // face, a NURBS net one span across) stands on the support along the rail,
            // crossing it there: stated too (SD7), as its trace only finds the rail again.
            let sides: Vec<FaceId> = w
                .faces()
                .filter(|g| g.id() != round && matches!(g.surface(), Surface::Nurbs(_)))
                .filter(|g| g.uses().any(|v| v.edge().id() == edge.id()))
                .map(scx_brep::Face::id)
                .collect();
            for f in at.faces() {
                if f.surface() == &s {
                    facts.push(Fact::TangentAlong {
                        operand: Operand::from_raw(1),
                        edge: edge.id(),
                        own: round,
                        face: f.id(),
                    });
                    for &own in &sides {
                        facts.push(Fact::CrossesAlong {
                            operand: Operand::from_raw(1),
                            edge: edge.id(),
                            own,
                            face: f.id(),
                        });
                    }
                }
            }
        }
    }
    facts.into_iter().collect()
}

/// The Booleans of [`crease`]: each region of `ready` taken away from `body`, and the checks
/// of what they changed.
fn take(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    ready: Ready,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let Ready {
        overflow,
        rounds,
        regions,
        cuts_of,
        cliffs_of,
        besides_of,
        flats,
        tol,
        fill,
        walls_of,
    } = ready;
    let op = if fill {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    // the Booleans, in plan order, their changes composed into one edit of `body`
    // (step `i`'s region is the composed edit's operand `i + 1`)
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    // the NURBS faces read as planes put on them, so the Booleans meet planes: refused where
    // a vertex would move past the tolerance (two such planes near parallel)
    if let (with, Some(chain)) = flats.proved() {
        cx.stop.check()?;
        // The lines shared with faces left nets are kept where they are proved on both, not
        // traced (row PF838).
        let given = crate::flat::kept_lines(body, &with, tol);
        let done = scx_local::replace_faces_given(body, &with, given, cx).map_err(|e| {
            InsertError::Crease {
                chain,
                cause: CreaseError::Flatten(e),
            }
        })?;
        for (face, _) in &with {
            budget.charge(1)?;
            if moved(body, &done.body, *face, tol) {
                return Err(refuse(RollWhy::NotPlane { face: *face }));
            }
        }
        at = done.body;
        changes = Some(done.changes);
    }
    let mut table = Vec::with_capacity(rounds.len());
    for (i, (r, (w, round))) in rounds.iter().zip(&regions).enumerate() {
        budget.charge(1)?;
        cx.stop.check()?;
        let pasts = cuts_of.get(i).copied().unwrap_or([None; 2]);
        let ran_on = pasts.iter().flatten().map(|(_, v)| *v).next();
        // The region's rails lie on the supports, its round tangent to them there: stated
        // to the Boolean, which proves each such pair meets only along its rail and does not
        // trace it (row AR-24; PF1215, SD7: the trace of that tangent contact was most of a
        // curved law's cost).
        // perf: PF1215 (SD7): a curved law past a cliff still costs 2.30x the pin's op (cubic
        // 2, 4, 9, 11; quadratic 2, 6, 11 1.41x) with the crossing facts; the rest is the
        // region's net (`to_nurbs`, about 27%), the block's edges against the round (about
        // 20%), the balls' fold proofs (about 17%) and the transverse pairs.
        let facts = tangent_facts(body, r, w, *round, &at);
        // a Boolean that does not finish, run on or not, answers its own typed cause (row
        // PF1965: a run-on's was named `Cap`, which hid an `SsiPair` refusal)
        let done = match boolean_given(&at, w, op, &facts, cx) {
            Ok(done) => done,
            Err(e) => {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause: CreaseError::Boolean(e),
                });
            }
        };
        // a region that takes the whole part keeps nothing (the pin's
        // `OverflowKeepsNothing`), whatever else it cuts
        if solids(&done.body) == 0 {
            return Err(refuse(RollWhy::KeepsNothing { edge: r.edge }));
        }
        let walls = walls_of.get(i).map_or(&[][..], Vec::as_slice);
        if r.turned.is_some()
            && let Some(face) = strayed(body, plan, r, walls, &done.changes)
        {
            return Err(refuse(RollWhy::Blocked { face }));
        }
        // a run-on that changed a face farther off answers the refusal it had before
        if let Some(v) = ran_on
            && ran_past(
                body,
                plan,
                r,
                &pasts.map(|p| p.map(|(g, _)| g)),
                &done.changes,
            )
            .is_some()
        {
            return Err(refuse(RollWhy::Cap { vertex: v }));
        }
        // a region run off a face across its cliff that changed a face farther off: the
        // roll's refusal (row BL16-rest)
        if let Some(face) = ran_past(
            body,
            plan,
            r,
            &cliffs_of.get(i).copied().unwrap_or([None; 2]),
            &done.changes,
        ) {
            return Err(refuse(RollWhy::Blocked { face }));
        }
        // a region capped on one end face alone beside a curved one, decided from that face's
        // tangent plane at the vertex: had the round met the curved face, the Boolean would
        // have changed it, and the end is crowded after all (row `LB54`)
        for (g, v) in besides_of
            .get(i)
            .copied()
            .unwrap_or([None; 2])
            .into_iter()
            .flatten()
        {
            let f = &done.changes.faces;
            if f.replaced
                .iter()
                .map(|(id, _)| *id)
                .chain(f.split.iter().map(|s| s.from))
                .chain(f.removed.iter().copied())
                .any(|id| id == g)
            {
                return Err(refuse(RollWhy::Crowded { vertex: v }));
            }
        }
        // a concave round's region adds only its round: a face left of the region alone, not
        // its round (its side on a support past the face's edge, over a pocket or past a rim),
        // is a lip standing where the body is not, which the pin refuses ("adds material")
        if fill && lip(&done.changes, *round) {
            return Err(refuse(RollWhy::Concave));
        }
        // what stood only on the part taken away is not left loose (row PF819); where the
        // body came apart across a strip thinner than the resolution, the strip is named with
        // the size that keeps it (row PF1290, the pin's `strip_below_resolution`, #2404)
        if solids(&done.body) > solids(&at) {
            if let Some(strip) = strip_below_resolution(body, &at, (w, *round), r, budget, cx)? {
                return Err(refuse(RollWhy::StripBelowResolution {
                    edge: r.edge,
                    strip,
                    fits: strip_fit(body, asks, &rounds),
                }));
            }
            return Err(refuse(RollWhy::Loose { edge: r.edge }));
        }
        let k = u32::try_from(i + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(k)
            } else {
                o
            }
        };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, renumber),
        });
        table.push((*round, r.edge));
        at = done.body;
    }
    let (changes, round_faces) = own(changes.unwrap_or_default(), &table);
    let made = made_faces(plan, &rounds, &changes, &round_faces);
    if matches!(overflow, Overflow::End { .. })
        && let Some(face) = opened(body, &at, &rounds, &changes, &made)
    {
        return Err(refuse(RollWhy::Blocked { face }));
    }
    Ok((at, changes, made, Vec::new()))
}

/// The made faces: those the rounds' surfaces left in `changes`, by the edge each was made
/// along.
fn made_faces(
    plan: &Plan,
    rounds: &[Round],
    changes: &Changes,
    round_faces: &BTreeSet<FaceId>,
) -> Vec<MadeFace> {
    let mut by_edge: BTreeMap<EdgeId, &Round> = BTreeMap::new();
    for r in rounds {
        by_edge.insert(r.edge, r);
    }
    let mut made = Vec::new();
    for (face, origins) in &changes.faces.created {
        if !round_faces.contains(face) {
            continue;
        }
        let Some(r) = origins.iter().find_map(|o| match o {
            Origin::Edge(e) => by_edge.get(e).copied(),
            _ => None,
        }) else {
            continue;
        };
        let blend = plan
            .chains()
            .get(r.chain)
            .and_then(crate::Planned::trace)
            .and_then(|t| t.runs().iter().find(|run| run.edge() == r.edge))
            .map(|run| run.blend().clone())
            .or_else(|| r.blend.clone());
        if let Some(blend) = blend {
            made.push(MadeFace {
                face: *face,
                edge: r.edge,
                chain: r.chain,
                ask: r.ask,
                blend: crate::MadeBlend::Rolled(blend),
            });
        }
    }
    made
}

/// Where a closed rail of a whole turn stands from a plane ([`tangent_ring`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Clearance {
    /// Proved clear of the plane, on the kept side, by more than the tolerance.
    Clear,
    /// Proved to reach it: within the tolerance of it (a touch) or across it.
    Reaches,
    /// Within rounding of the tolerance: neither proved.
    Undecided,
}

/// A closed concave round at a tangent cliff whose rail on one support never reaches the
/// cliff (row `FC12-1`, 88 "FC12-1 as built"): a frustum boss on a plate whose foot touches
/// the plane cliff `cliff` at `vertex`, the boss leaning away from it above. The cliff's plane
/// cuts the round from the rail on the plate back to the same rail over the round, never
/// meeting the rail on the wall, so the cut is no rib from rail end to rail end (the cut
/// route, [`crate::geom`], refuses it: `RibNeedsGeneral`). The pin builds it by its crease
/// trim (`tangent_cliff_join` feeding its cliff overflow: the round run on past the vertex and
/// cut at the open end by the end face's plane), and so does this: the round's region turned
/// a whole turn ([`turned_region`]), kept on the side of the cliff's plane that the axis is
/// on (a planar [`Cut`], as at row `PF819`'s end plane), and added to the body (the chain is
/// concave). One rule for a convex rim (the floor stops at the cliff) and a concave one (a
/// block stands past it, where the pin's `tangent_cliff_join` refuses): past the plane the
/// region lies in the air the cliff falls into, or in the block.
///
/// Decided up front from the geometry: each rail is a circle about the axis, and its least
/// signed distance from the plane toward the kept side is a closed form. Taken where one rail
/// is proved clear of the plane by more than the tolerance and the other proved to reach it.
/// `None` (the cut route) where both reach it (a cylinder boss: its wall rail touches the
/// cliff at the touching point), for a section this module does not turn, and for any plan
/// but one closed concave chain. Refused ([`InsertError::CliffTouch`]) where a rail lies
/// within rounding of the tolerance.
///
/// # Errors
///
/// [`InsertError::CliffTouch`] as above; [`InsertError::Corner`] where the region adds a face
/// besides its round off the cliff's plane (a lip) or leaves a loose solid;
/// [`InsertError::Crease`] where the region or the Boolean is not made.
pub(crate) fn tangent_ring(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    vertex: VertexId,
    cliff: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    let [link] = planned.chain().links() else {
        return Ok(None);
    };
    if planned.bend() != Bend::Concave {
        return Ok(None);
    }
    let ask = asks
        .get(planned.ask())
        .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
    let mut flats = Flats::default();
    // a section this module does not turn is the cut route's: read before anything is built,
    // so a choice of route, not a retry
    let Ok(r) = section(
        body,
        0,
        planned.ask(),
        ask,
        link.edge(),
        false,
        &mut flats,
        budget,
        cx,
    )?
    else {
        return Ok(None);
    };
    let Some(t) = r.turned.filter(|t| t.whole) else {
        return Ok(None);
    };
    if r.taper.is_some() || r.walled() {
        return Ok(None);
    }
    let Some(Surface::Plane(p)) = body.face(cliff).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    let Some(n) = unit(Vec3::from(p.normal(Point2::new(0.0, 0.0)))) else {
        return Ok(None);
    };
    let Some(at) = body.vertex(vertex).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let tol = cx.doc.resolution().approx().mm();
    let reach = r.feet.iter().map(|f| f.length()).fold(0.0, f64::max);
    // the rounding of the closed forms below: a few units in the last place of the largest
    // length they read
    let scale = t.centre.to_vec().length() + at.to_vec().length() + t.radius + reach;
    let eps = 16.0 * f64::EPSILON * scale;
    // the kept side: the axis's (the edge touches the plane from there)
    let axis_side = n.dot(t.centre - at);
    // a NaN reads as not clear
    if axis_side.abs().partial_cmp(&(tol + eps)) != Some(core::cmp::Ordering::Greater) {
        return Ok(None);
    }
    let m = if axis_side > 0.0 { n } else { -n };
    let tilt = (m - t.axis * m.dot(t.axis)).length();
    let clearance = |foot: Vec3| {
        let q = r.start + foot;
        let c = t.centre + t.axis * (q - t.centre).dot(t.axis);
        let d = m.dot(c - at) - (q - c).length() * tilt;
        if d > tol + eps {
            Clearance::Clear
        } else if d < tol - eps {
            Clearance::Reaches
        } else {
            Clearance::Undecided
        }
    };
    let [f0, f1] = r.feet;
    match [clearance(f0), clearance(f1)] {
        [Clearance::Clear, Clearance::Reaches] | [Clearance::Reaches, Clearance::Clear] => {}
        rails if rails.contains(&Clearance::Undecided) => {
            return Err(InsertError::CliffTouch { vertex, cliff });
        }
        _ => return Ok(None),
    }
    budget.charge(1)?;
    cx.stop.check()?;
    let corner = InsertError::Corner {
        vertex,
        kind: CornerKind::Join(crate::JoinKind::Cliff),
    };
    let cut = Cut {
        at,
        normal: m,
        past: None,
        cliff: None,
        on: Some(cliff),
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
    };
    let region = turned_region(&r, &t, &[Some(cut), None], &[], budget, cx)
        .map_err(|cause| InsertError::Crease { chain: 0, cause })?;
    let Ok((w, round)) = region else {
        return Err(corner);
    };
    let done = boolean(body, &w, BooleanOp::Union, cx).map_err(|e| InsertError::Crease {
        chain: 0,
        cause: CreaseError::Boolean(e),
    })?;
    // a face of the region alone, other than its round and its side on the cliff's plane
    // (which runs the cliff on over the round), is a lip standing where the body is not
    let on_cliff = |f: FaceId| {
        done.body.face(f).is_some_and(|x| match x.surface() {
            Surface::Plane(q) => {
                let o = q.point(Point2::new(0.0, 0.0));
                let qn = Vec3::from(q.normal(Point2::new(0.0, 0.0)));
                qn.cross(n).length() <= eps && n.dot(o - at).abs() <= tol
            }
            _ => false,
        })
    };
    let lipped = done.changes.faces.created.iter().any(|(f, origins)| {
        let mut theirs = origins.iter().map(|o| match o {
            Origin::Operand(k, Entity::Face(g)) if k.raw() == 1 => Some(*g),
            _ => None,
        });
        origins.iter().next().is_some()
            && theirs.all(|g| g.is_some_and(|g| g != round))
            && !on_cliff(*f)
    });
    if lipped || solids(&done.body) != solids(body) {
        return Err(corner);
    }
    let (changes, round_faces) = own(done.changes, &[(round, r.edge)]);
    let made = made_faces(plan, std::slice::from_ref(&r), &changes, &round_faces);
    Ok(Some((done.body, changes, made, Vec::new())))
}

/// A face of `body` that a made face of `out` shares an edge with and that is not one of a
/// round's faces or at one of its ends: the round opened a pocket or a cavity there (row
/// `PF819`), which the room check ([`crate::room`]) refuses of a round trimmed on its own
/// faces.
fn opened(
    body: &Brep,
    out: &Brep,
    rounds: &[Round],
    changes: &Changes,
    made: &[MadeFace],
) -> Option<FaceId> {
    let ends = rounds
        .iter()
        .flat_map(|r| r.ends)
        .filter_map(|v| body.vertex(v))
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(|e| e.fins().map(|f| f.face));
    let own: BTreeSet<FaceId> = rounds.iter().flat_map(|r| r.faces).chain(ends).collect();
    made.iter()
        .filter_map(|m| out.face(m.face))
        .flat_map(|f| f.uses().flat_map(|u| u.edge().fins().map(|x| x.face)))
        .flat_map(|g| match changes.faces.origins(g) {
            Some(from) => from
                .iter()
                .filter_map(|o| match o {
                    Origin::Face(f) => Some(*f),
                    _ => None,
                })
                .collect(),
            None => vec![g],
        })
        .find(|f| !own.contains(f))
}

/// Whether the union that added a concave round's region (operand 1, its round `round`) made
/// a face of the region's alone other than the round: a side of the region the body does not
/// cover.
fn lip(changes: &Changes, round: FaceId) -> bool {
    changes.faces.created.iter().any(|(_, origins)| {
        let mut theirs = origins.iter().map(|o| match o {
            Origin::Operand(k, Entity::Face(f)) if k.raw() == 1 => Some(*f),
            _ => None,
        });
        origins.iter().next().is_some() && theirs.all(|f| f.is_some_and(|f| f != round))
    })
}

/// The edge of `at` whose strip of the body a region took away (row `PF1290`, the pin's
/// `strip_below_resolution`, #2404): at its quarter points it lies within the coincidence
/// distance of the region's round ([`scx_num::units::coincident`]: the resolution, or the
/// edge's or the round's recorded accuracy where larger) but off it by more than the two
/// accuracies and the points' rounding, its foot on the round's face, on the side the round
/// keeps (away from the edge `r` rounds). An edge on the round (the pin's crease, below its
/// body's tolerance) is no strip: a boss that touches the round along it hangs on by that edge
/// alone, and stays [`RollWhy::Loose`]. The strip between that edge and
/// the round is then thinner than the part resolves: its two sides are one place, so the
/// region takes it with what it cuts off and the body comes apart. `None` where no edge runs
/// so, the refusal staying [`RollWhy::Loose`].
///
/// Asked only once the Boolean left more solids than the body had, so it changes no body
/// and costs nothing where a round builds. Differs from the pin: the pin asks before the
/// trim, of any edge between the body's tolerance and the trim's off the sheet, and so refuses
/// strips scx resolves (a chamfer leaving a strip 2.1e-5 high, over the resolution of 1e-5,
/// builds its closed form here). A blended edge needs no exclusion: it lies the section's
/// depth (the size, at least eight zones by [`crate::SizeError::BelowResolution`]) off its
/// round. A search that fails inside names no strip.
fn strip_below_resolution(
    body: &Brep,
    at: &Brep,
    (w, round): (&Brep, FaceId),
    r: &Round,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<EdgeId>, InsertError> {
    let Some(face) = w.face(round) else {
        return Ok(None);
    };
    let s = face.surface();
    let stop = cx.stop;
    // the gap of `p` off the round and its signed side along the round's normal; `None` where
    // the foot lies off the face or is undecided (a failed search is refused, row `PF1555`)
    let drop = |p: Point3, budget: &mut Budget| -> Result<Option<(f64, f64)>, InsertError> {
        // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
        let Some(inv) = crate::foot::on_surface(s.invert(p, None, None, budget, stop))? else {
            return Ok(None);
        };
        let foot = inv.into_foot();
        if face.contains_uv(foot.at) == Some(UvSide::Outside) {
            return Ok(None);
        }
        let n = s.normal(foot.at, [Approach::Above; 2]);
        Ok(n.map(|n| (foot.distance, (p - s.point(foot.at)).dot(Vec3::from(n)))))
    };
    let at_k = |g: scx_brep::Edge<'_>, k: f64| match g.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(interval.min() + (interval.max() - interval.min()) * k))
        }
        EdgeShape::Collapsed => None,
    };
    let Some(m) = body.edge(r.edge).and_then(|g| at_k(g, 0.5)) else {
        return Ok(None);
    };
    let Some((_, taken)) = drop(m, budget)? else {
        return Ok(None);
    };
    let zone = at.resolution().zone().mm();
    let face_acc = face.accuracy().map_or(0.0, |x| x.length().mm());
    for g in at.edges() {
        budget.charge(1)?;
        let edge_acc = g.accuracy().map_or(0.0, |x| x.acc.length().mm());
        let reach = zone.max(face_acc).max(edge_acc);
        let mut along = true;
        for k in [0.25, 0.5, 0.75] {
            let Some(p) = at_k(g, k) else {
                along = false;
                break;
            };
            match drop(p, budget)? {
                Some((gap, side))
                    if gap <= reach
                        && gap > face_acc + edge_acc + rounding(p)
                        && side * taken < 0.0 => {}
                _ => {
                    along = false;
                    break;
                }
            }
        }
        if along {
            return Ok(Some(g.id()));
        }
    }
    Ok(None)
}

/// The rounding of a point's coordinates: sixteen units of rounding of its largest, as a
/// distance computed from it may be off by.
fn rounding(p: Point3) -> f64 {
    16.0 * f64::EPSILON * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()))
}

/// The size a strip refusal names (the pin's `note_fit_of_the_strip`): the least size of the
/// rounds' asks that are no law, less the pin's fit margin, a thousand of the first blended
/// edge's tolerance (here its recorded accuracy, or the resolution where that is within it).
/// `None` where every ask is a law (the pin names none where no constant ball rolls). The
/// pin's margin, not a proof that the size builds: a fit is sampled ([`crate::FIT_BASIS`]).
fn strip_fit(body: &Brep, asks: &[BlendAsk], rounds: &[Round]) -> Option<f64> {
    /// The pin's fit margin, in the blended edge's tolerances (`note_fit_of_the_strip`).
    const MARGIN: f64 = 1000.0;
    let size = rounds
        .iter()
        .filter_map(|r| asks.get(r.ask))
        .filter(|a| !matches!(a.size, Size::Law(_)))
        .map(|a| a.size.scale().mm())
        .reduce(f64::min)?;
    let first = body.edge(rounds.first()?.edge)?;
    let tol = body
        .resolution()
        .zone()
        .mm()
        .max(first.accuracy().map_or(0.0, |x| x.acc.length().mm()));
    Some((size - MARGIN * tol).max(0.0))
}

/// The body's separate solids.
pub(crate) fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// The round's definition of `edge` alone, its supports the edge's faces as the round
/// stands on them (a chain whose trace kept no run, research 80 `BL15t`); `None` where the
/// section is not one this module reads.
///
/// # Errors
///
/// A spent budget or a stop, or a reading of the edge that fails.
pub(crate) fn blend_of(
    body: &Brep,
    ask_index: usize,
    ask: &BlendAsk,
    edge: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Blend>, InsertError> {
    let mut flats = Flats::default();
    Ok(
        section(body, 0, ask_index, ask, edge, true, &mut flats, budget, cx)?
            .ok()
            .and_then(|r| r.blend),
    )
}

/// The round of `edge`: its section from the edge's faces and the ask's size.
#[allow(clippy::too_many_arguments)]
fn section(
    body: &Brep,
    chain: usize,
    ask_index: usize,
    ask: &BlendAsk,
    edge: EdgeId,
    off: bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Check<Round>, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(Err(RollWhy::NotLine { edge }));
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Err(RollWhy::NotLine { edge }));
    };
    let tol = cx.doc.resolution().approx().mm();
    // a line runs from its start along its direction; a circle turns about its axis, the
    // section the same in every plane through the axis where each face is a line there
    let (start, dir, turned) = match curve {
        Curve::Line(_) | Curve::Nurbs(_) => {
            // a NURBS curve only where it is proved a line (`flat`)
            let Some((start, dir)) = line_of(curve, *interval, tol) else {
                return Ok(Err(RollWhy::NotLine { edge }));
            };
            (start, dir, None)
        }
        Curve::Circle(c) => {
            let axis: Vec3 = c.frame().z().into();
            let axis = axis * c.sense().sign();
            let sweep = interval.max() - interval.min();
            let whole = (sweep - std::f64::consts::TAU).abs() <= 1e-12 * std::f64::consts::TAU;
            if !(sweep > 0.0 && sweep <= std::f64::consts::TAU * (1.0 + 1e-12)) {
                return Ok(Err(RollWhy::NotLine { edge }));
            }
            let start = c.point(interval.min());
            let Some(x0) = unit(start - c.frame().origin()) else {
                return Ok(Err(RollWhy::NotLine { edge }));
            };
            let t = Turned {
                centre: c.frame().origin(),
                axis,
                radius: c.radius().mm(),
                sweep: if whole { std::f64::consts::TAU } else { sweep },
                whole,
            };
            (start, axis.cross(x0), Some(t))
        }
        _ => return Ok(Err(RollWhy::NotLine { edge })),
    };
    let reading = read(body, edge, interval.mid(), budget, cx.stop)
        .map_err(|cause| InsertError::Plan(PlanError::trace(ask_index, cause)))?;
    // each face's surface as the round stands on it: a plane (a NURBS one proved a plane,
    // `flat`), or for a circle one about its axis
    let mut on = Vec::with_capacity(2);
    let mut walls = [None; 2];
    let mut cone = None;
    let mut traced = None;
    for (k, f) in reading.faces.into_iter().enumerate() {
        let s = match turned {
            None => match flats.plane(body, f, chain, budget, cx)? {
                Some(p) => Some(Surface::Plane(p)),
                // a cylinder along the edge, under a round: a wall, the other support a plane
                // or a wall too
                None => match body.face(f).map(scx_brep::Face::surface) {
                    Some(s @ Surface::Cylinder(cy))
                        if matches!(ask.section, Section::Circle | Section::Chord) =>
                    {
                        along(cy, start, dir, tol).and_then(|(centre, radius)| {
                            *walls.get_mut(k)? = Some(Wall { k, centre, radius });
                            Some(s.clone())
                        })
                    }
                    // a cone holding the edge as a ruling, under a round or a chord: a cone
                    // wall, the other support a plane ([`cone_wall`])
                    Some(s @ Surface::Cone(c))
                        if matches!(ask.section, Section::Circle | Section::Chord)
                            && ruling(c, curve, *interval, tol) =>
                    {
                        cone = Some((k, f, *c));
                        Some(s.clone())
                    }
                    // a NURBS or procedural wall (an extruded profile's, a loft's) holding the
                    // straight edge, under a round: continued past its face as itself, the
                    // round's region traced (PF1302, [`crate::cone_wall`])
                    Some(s @ (Surface::Nurbs(_) | Surface::Procedural(_)))
                        if matches!(ask.section, Section::Circle) =>
                    {
                        traced.get_or_insert(f);
                        Some(s.clone())
                    }
                    _ => None,
                },
            },
            // or a sphere or torus about the axis: a wall in every plane through it
            Some(t) => match body.face(f).map(scx_brep::Face::surface) {
                Some(s) if about_axis(&t, s, tol) => Some(s.clone()),
                Some(s) if matches!(ask.section, Section::Circle | Section::Chord) => {
                    meridian(&t, s, start, tol).and_then(|(centre, radius)| {
                        *walls.get_mut(k)? = Some(Wall { k, centre, radius });
                        Some(s.clone())
                    })
                }
                _ => None,
            },
        };
        let Some(s) = s else {
            return Ok(Err(RollWhy::NotPlane { face: f }));
        };
        on.push(s);
    }
    // a wall no closed form takes along the straight edge (a NURBS or procedural one under a
    // round, or a cone whose other support is not a plane, under a round or a chord): the
    // pin's cliff side patch on the side face continued past it
    // (`create_cliff_roll_over_side_fg`, PF1302); the region is the traced sheet's
    // ([`crate::cone_wall`], which writes a chamfer's chord as it does on a plane and a cone,
    // PF1290, PF1996), decided here from the supports' kinds
    let other_cone = cone.filter(|&(k, _, _)| !matches!(on.get(1 - k), Some(Surface::Plane(_))));
    if let Some(face) = traced
        .filter(|_| matches!(ask.size, Size::Radius(_)))
        .or_else(|| other_cone.map(|(_, f, _)| f))
    {
        return Ok(Err(RollWhy::TracedWall { face }));
    }
    if let Some((k, f, c)) = cone {
        let [n0, n1] = reading.n;
        let wall = OnCone {
            face: f,
            cone: c,
            plane: if k == 0 { n1 } else { n0 },
            start,
            dir,
            len: (curve.point(interval.max()) - curve.point(interval.min())).length(),
            span: [interval.min(), interval.max()],
            into: reading.into,
        };
        return match on.get(1 - k) {
            Some(Surface::Plane(_)) => Ok(Err(cone_wall(ask, edge, reading.faces, k, &wall))),
            _ => Ok(Err(RollWhy::NotPlane { face: f })),
        };
    }
    let [ia, ib] = reading.into;
    let wedge = fmath::acos(ia.dot(ib).clamp(-1.0, 1.0));
    // a curvature section (`Section::Smooth`, the pin's `Blend::Curvature`) has no closed
    // form: on a straight edge between planes its region is the certified net's, as a
    // cross-section law's ([`Taper::Net`], rows `PF1746`, `PF1753`)
    let (circle, smooth) = match ask.section {
        Section::Circle => (true, false),
        Section::Chord => (false, false),
        Section::Smooth { .. } if turned.is_none() && walls.iter().all(Option::is_none) => {
            (false, true)
        }
        _ => return Ok(Err(RollWhy::Section)),
    };
    let len = (curve.point(interval.max()) - curve.point(interval.min())).length();
    // a radius law (row `PF1092`): one whose value does not vary is its constant size; a
    // linear one of the pin's round (the union of its balls) on a straight edge between
    // planes is its cone ([`Taper`]), on the spine's parameter (the length from the edge's
    // start); a curved one, or a cross-section law of any degree (row `PF1746`), the net.
    // Any other law stays refused.
    let mut law = None;
    let constant;
    let size = match &ask.size {
        Size::Law(l) => {
            let ends = [e.start().id(), e.end().id()];
            let span = interval.max() - interval.min();
            let on_spine = l
                .on(edge, [interval.min(), interval.max()], ends)
                .ok()
                .filter(|_| len > 0.0)
                .and_then(|x| {
                    let k = span / len;
                    Law::new(
                        x.measure(),
                        x.round(),
                        x.values(),
                        (x.origin() - interval.min()) / k,
                        x.scale() * k,
                    )
                    .ok()
                });
            let Some(x) = on_spine else {
                return Ok(Err(RollWhy::Section));
            };
            if x.varies() {
                if !(turned.is_none()
                    && walls.iter().all(Option::is_none)
                    && ask.section == Section::Circle
                    && x.measure() == Measure::Radius)
                {
                    return Ok(Err(RollWhy::Section));
                }
                law = Some(x);
                &ask.size
            } else {
                let v = Length::from_mm(x.values().first().copied().unwrap_or(0.0));
                constant = match x.measure() {
                    Measure::Radius => Size::Radius(v),
                    Measure::ChordWidth => Size::ChordWidth(v),
                };
                &constant
            }
        }
        size => size,
    };
    // a knife edge on a wall (a cusp: the faces leave the edge together, no wedge to read the
    // size across), decided up front from the reading: the ball of the asked size that fits
    // between the plane and the wall's circle, as the trace seeds it ([`in_cusp`]), placed on
    // the two by [`walled`]; the sides' reading failing is its own typed refusal
    // (no wedge: as `Size::at_wedge` reads one)
    let wedged = wedge.is_finite() && wedge > 0.0 && wedge <= std::f64::consts::PI;
    let cusp = !wedged && law.is_none() && walls.iter().any(Option::is_some);
    let at = if cusp {
        let (_, gap) = decide_sides(body, edge, &reading, size.scale().mm()).map_err(|cause| {
            InsertError::Plan(PlanError::Trace {
                ask: ask_index,
                cause,
            })
        })?;
        match gap.and_then(|gap| in_cusp(size, ask.section, gap)) {
            Some(at) => at,
            None => return Ok(Err(RollWhy::Section)),
        }
    } else {
        let at = match law {
            Some(x) => law_at_wedge(x, edge, 0.0, wedge),
            None => size.at_wedge(edge, reading.faces, wedge, ask.section),
        };
        let Ok(at) = at else {
            return Ok(Err(RollWhy::Section));
        };
        // a chamfer beside a wall that bends in the section is measured on its curve (row
        // PF2094, [`crate::chamfer_section`]), as the trace measures it; sizes with no chamfer
        // there are refused as the trace refuses them
        match (law, walls.iter().any(Option::is_some)) {
            (None, true) => {
                match crate::chamfer_section::measured(body, edge, &reading, wedge, size, |_| None)
                {
                    Ok((Some(c), _)) => crate::size::AtWedge {
                        size: scx_surface::blend::Size::Offsets(c.offsets.map(Length::from_mm)),
                        offsets: c.offsets,
                        setbacks: c.setbacks,
                    },
                    Ok((None, _)) => at,
                    Err(_) => return Ok(Err(RollWhy::Section)),
                }
            }
            _ => at,
        }
    };
    // the section's growth per unit length: the law's value at the edge's end over its start's
    let grow = match law {
        Some(x) => {
            let (r0, r1) = (x.at(0.0), x.at(len));
            if !(r0 > 0.0 && r1 > 0.0) {
                return Ok(Err(RollWhy::Section));
            }
            (r1 / r0 - 1.0) / len
        }
        None => 0.0,
    };
    let [sa, sb] = at.setbacks;
    // the directions into the faces, read at the edge's middle, carried to its start: a
    // circle's in the plane through the axis there, turned back by half the sweep
    let back = |w: Vec3| match turned {
        Some(t) => t.turn(w, -0.5 * t.sweep),
        None => w,
    };
    if let Some(t) = turned {
        // each direction lies in the plane through the axis at the middle
        let mid = t.turn(dir, 0.5 * t.sweep);
        if ia.dot(mid).abs() > 1e-9 || ib.dot(mid).abs() > 1e-9 {
            return Ok(Err(RollWhy::NotPlane {
                face: reading.faces[0],
            }));
        }
    }
    let (ia, ib) = (back(ia), back(ib));
    let mut feet = [ia * sa, ib * sb];
    let mut circle = if circle {
        let [r, r1] = at.offsets;
        let Some(bis) = unit(ia + ib) else {
            return Ok(Err(RollWhy::Section));
        };
        let half = fmath::sin(0.5 * wedge);
        if !(half > 0.0 && (r - r1).abs() <= 1e-12 * r.max(1.0)) {
            return Ok(Err(RollWhy::Section));
        }
        Some((bis * (r / half), r))
    } else {
        None
    };
    // on a wall, the ball (a chord's offsets' meet) is placed on the plane and the wall's
    // circle, or on the two walls' circles; a chord width is the feet's distance there, not
    // across the edge's wedge
    if walls.iter().any(Option::is_some) {
        let offsets = match ask.size {
            Size::ChordWidth(width) => match wall_width(walls, [ia, ib], width.mm()) {
                Some(r) => [r; 2],
                None => return Ok(Err(RollWhy::Section)),
            },
            _ => at.offsets,
        };
        let Some((at_feet, centre)) = walled(walls, [ia, ib], offsets, cusp) else {
            return Ok(Err(RollWhy::Section));
        };
        feet = at_feet;
        circle = circle.map(|_| (centre, offsets[0]));
    }
    // a circle's section lies on the axis's one side
    if let Some(t) = turned {
        let x0 = unit(start - t.centre).unwrap_or(dir);
        let least = feet
            .iter()
            .map(|f| t.radius + f.dot(x0))
            .fold(t.radius, f64::min);
        if least <= tol {
            return Ok(Err(RollWhy::Section));
        }
    }
    let blend = if off || law.is_some() || smooth {
        let most = 1.0_f64.max(1.0 + grow * len);
        let reach = most * (2.0 * sa.max(sb) + at.offsets[0].max(at.offsets[1]));
        let (sides, _) = decide_sides(body, edge, &reading, at.offsets[0].max(at.offsets[1]))
            .map_err(|cause| InsertError::Plan(PlanError::trace(ask_index, cause)))?;
        let rails: Vec<Option<(Curve, Option<Extent1d>)>> = feet
            .iter()
            .map(|foot| match law {
                // the rail is the foot's scaled copy, a line through the cone's apex
                Some(x) if linear(x.values()) => Line::new(start + *foot, dir + *foot * grow)
                    .ok()
                    .map(|l| (Curve::Line(l), Extent1d::new(-reach, len + reach))),
                // or a curved law's, the polynomial `start + dir x + foot law(x) / law(0)`
                Some(x) => {
                    let over = Extent1d::new(-reach, len + reach);
                    over.and_then(|o| crate::crease_net::law_rail(start, dir, *foot, &x, o))
                        .map(|c| (c, over))
                }
                None => rail(curve, *interval, start, dir, *foot, reach, turned),
            })
            .collect();
        let mut supports = Vec::with_capacity(2);
        for ((s, rail), side) in on.iter().zip(rails).zip(sides) {
            let pc = match rail {
                Some((c, Some(over))) => pcurve_of(&c, s, over, cx.doc.resolution()).ok(),
                _ => None,
            };
            let Some(pc) = pc else {
                return Ok(Err(RollWhy::NotExact));
            };
            supports.push(Support::new(Arc::new(s.clone()), side, pc));
        }
        let Ok(supports) = <[Support; 2]>::try_from(supports) else {
            return Ok(Err(RollWhy::NotExact));
        };
        let spine = match turned {
            Some(_) => curve.clone(),
            None => match Line::new(start, dir) {
                Ok(l) => Curve::Line(l),
                Err(_) => return Ok(Err(RollWhy::NotExact)),
            },
        };
        match Blend::new(supports, spine, at.size, ask.section) {
            Ok(b) => Some(b),
            Err(_) => return Ok(Err(RollWhy::NotExact)),
        }
    } else {
        None
    };
    let taper = match (law, &blend) {
        // a curvature section of constant size: the net, every section square to the edge
        // the start's; the law only carries that size
        // perf: SD135: a curvature r4 under a lip builds at 30.7G per op against the pin's 1.75G
        // (17.6x; refused before PF1753), almost all of it in NURBS enclosures (the
        // certified net and the crease Boolean), not in the rim contact's proof
        (None, Some(b)) if smooth => {
            let r = size.scale().mm();
            let Ok(x) = Law::new(Measure::Radius, LawRound::CrossSection, &[r, r], 0.0, 1.0) else {
                return Ok(Err(RollWhy::Section));
            };
            if b.exact().is_some() || r.is_nan() || r <= 0.0 {
                return Ok(Err(RollWhy::NotExact));
            }
            Some(Taper::Net {
                law: x,
                r0: r,
                len,
                square: true,
            })
        }
        (None, _) => None,
        (Some(_), Some(b)) => match b.exact() {
            Some(ExactRound::Cone(cone)) => Some(Taper::Cone { grow, len, cone }),
            // a curved law (no cone): the certified net, where no ball folds over the edge
            None => {
                let (Some(x), Some(run)) = (law, Extent1d::new(0.0, len)) else {
                    return Ok(Err(RollWhy::NotExact));
                };
                let folds = b
                    .balls_fold(run, cx.stop)
                    .map_err(|_| InsertError::Stopped)?;
                // a linear rolling-ball law is its cone (above); a cross-section law's
                // sections are square to the edge, linear or not
                let rolling = x.round() == LawRound::RollingBall;
                if (rolling && linear(x.values())) || folds.is_some() {
                    return Ok(Err(RollWhy::Section));
                }
                Some(Taper::Net {
                    law: x,
                    r0: x.at(0.0),
                    len,
                    square: !rolling,
                })
            }
            _ => return Ok(Err(RollWhy::NotExact)),
        },
        (Some(_), None) => return Ok(Err(RollWhy::NotExact)),
    };
    Ok(Ok(Round {
        chain,
        edge,
        ask: ask_index,
        start,
        dir,
        feet,
        circle,
        ends: [e.start().id(), e.end().id()],
        faces: reading.faces,
        blend,
        turned,
        walls,
        taper,
        off: [false; 2],
    }))
}

/// Whether the edge `curve` over `interval` is a ruling of `cone`: its two ends and its
/// middle within `tol` of the cone's nappe (a line meets a cone in at most two points unless
/// it lies on it, and a line on a cone is a ruling). A point's distance from the nappe, where
/// the nappe's radius at its height is not negative, is its meridian distance from the
/// generator, `|rho - (r0 + k h)| / sqrt(1 + k^2)`, in closed form.
fn ruling(cone: &scx_surface::Cone, curve: &Curve, interval: Extent1d, tol: f64) -> bool {
    let frame = cone.frame();
    let z: Vec3 = frame.z().into();
    let z = z * cone.sense().sign();
    let (r0, k) = (cone.radius().mm(), cone.slope());
    let slant = (1.0 + k * k).sqrt();
    matches!(curve, Curve::Line(_))
        && [interval.min(), interval.mid(), interval.max()]
            .into_iter()
            .all(|t| {
                let q = curve.point(t) - frame.origin();
                let h = q.dot(z);
                let rho = (q - z * h).length();
                let at = r0 + k * h;
                at >= 0.0 && (rho - at).abs() <= tol * slant
            })
}

/// A straight edge between a plane and a cone holding it as a ruling ([`cone_wall`]).
struct OnCone {
    /// The cone's face.
    face: FaceId,
    /// Its cone.
    cone: scx_surface::Cone,
    /// The plane's normal at the edge (either way).
    plane: Vec3,
    /// The edge's start and unit direction.
    start: Point3,
    dir: Vec3,
    /// Its length, and its parameter at each end.
    len: f64,
    span: [f64; 2],
    /// The directions into the two faces, square to the edge.
    into: [Vec3; 2],
}

/// The refusal of a round or a chamfer on the plane and the cone wall along the straight
/// `edge` ([`RollWhy::ConeWall`]); `k` is the cone's index among `faces`. A chamfer's chord
/// joins the feet of the ball at its offsets (row `PF1290`), as across two planes, and the
/// cone's tangent plane is one plane along the ruling, so the offsets are the same all along
/// the edge. The ball's centres lie on the plane and the cone (the same axis and
/// half-angle), each offset by the ball's offset from it, whose meet is a conic, a hyperbola
/// for an edge on a ruling, in a plane holding the edge's direction. Where that conic's station
/// along the edge is least or greatest within the run the trace marches, the edge
/// lengthened by the WR-609 reach past each end (twice the setback plus the radius), the
/// centres fold back there and no ball touches both faces beyond: the refusal is
/// [`WallCause::Folds`] at once, decided before any march. Otherwise there is no cause:
/// only the region (a pipe about the hyperbola, stitched rather than extruded) is not built.
/// Nothing is traced for the refusal; the region's build traces the run.
fn cone_wall(ask: &BlendAsk, edge: EdgeId, faces: [FaceId; 2], k: usize, wall: &OnCone) -> RollWhy {
    let face = wall.face;
    // a law's round is not taken on a cone wall
    if matches!(ask.size, Size::Law(_)) {
        return RollWhy::NotPlane { face };
    }
    let [ia, ib] = wall.into;
    // the tangent plane of a cone is one plane along a ruling, so the wedge, and with it a
    // chamfer's offsets, is the same all along the edge (row PF1290)
    let wedge = fmath::acos(ia.dot(ib).clamp(-1.0, 1.0));
    let Ok(at) = ask.size.at_wedge(edge, faces, wedge, ask.section) else {
        return RollWhy::Section;
    };
    // the ball's offsets from the plane and from the cone: a round's radius twice, or a
    // chamfer's offsets, whose ball's feet the chord joins
    let (Some(&rp), Some(&rc)) = (at.offsets.get(1 - k), at.offsets.get(k)) else {
        return RollWhy::Section;
    };
    let Some(bis) = unit(ia + ib) else {
        return RollWhy::Section;
    };
    let reach = 2.0 * at.setbacks[0].max(at.setbacks[1]) + at.offsets[0].max(at.offsets[1]);
    if let Some((u, centre)) = folds(wall, bis, [rp, rc])
        .into_iter()
        .flatten()
        .flatten()
        .find(|&(u, least, _)| {
            if least {
                u > -reach
            } else {
                u < wall.len + reach
            }
        })
        .map(|(u, _, centre)| (u, centre))
    {
        let [t0, t1] = wall.span;
        return RollWhy::ConeWall {
            face,
            cause: Some(WallCause::Folds {
                t: t0 + (t1 - t0) * u / wall.len,
                centre,
            }),
        };
    }
    RollWhy::ConeWall { face, cause: None }
}

/// The stations along the edge of `wall` (from its start) where the centres of a ball of
/// radius `r` fold back, each with whether it is the least station on its branch (no ball
/// before it) or the greatest (none after), and the ball's centre there. The ball lies
/// toward `bis`, between the faces.
///
/// In the offset plane, `c = c0 + u d + v e` (`d` the edge's direction, `e` square to it),
/// the offset cone (`rho = r_off + k h`, radius at height `h` along the axis) is the conic
/// `g(u, v) = |q|^2 - h^2 - (r_off + k h)^2 = 0`, `q = c - O`, on its nappe
/// `r_off + k h > 0`. The station `u` is extreme where `dg/dv = 0`, a line; on it `g` is a
/// quadratic in one unknown, solved in closed form. `None` where the conic has no such line.
/// `[r, rc]`: the ball's offset from the plane and from the cone (a round's radius twice; a
/// chamfer's two offsets, row PF1290).
fn folds(wall: &OnCone, bis: Vec3, [r, rc]: [f64; 2]) -> Option<[Option<(f64, bool, Point3)>; 2]> {
    let cone = &wall.cone;
    let frame = cone.frame();
    let z: Vec3 = frame.z().into();
    let z = z * cone.sense().sign();
    let o = frame.origin();
    let k = cone.slope();
    let kk = 1.0 + k * k;
    let side = |n: Vec3| if bis.dot(n) < 0.0 { -1.0 } else { 1.0 };
    // the cone's outward normal at the edge's middle: `w - k z`, `w` radial
    let mid = wall.start + wall.dir * (0.5 * wall.len) - o;
    let w = unit(mid - z * mid.dot(z))?;
    let r_off = cone.radius().mm() + side(w - z * k) * rc * kk.sqrt();
    let np = unit(wall.plane)?;
    let d = wall.dir;
    let e = unit(np.cross(d))?;
    let q0 = wall.start + np * (side(np) * r) - o;
    let (h0, hd, he) = (q0.dot(z), d.dot(z), e.dot(z));
    let m = h0 * kk + k * r_off;
    // g = A u^2 + 2 B u v + C v^2 + 2 D u + 2 E v + F
    let (a, b, c) = (1.0 - kk * hd * hd, -kk * hd * he, 1.0 - kk * he * he);
    let (dl, el) = (q0.dot(d) - hd * m, q0.dot(e) - he * m);
    let at0 = r_off + k * h0;
    let f = q0.dot(q0) - h0 * h0 - at0 * at0;
    let g =
        |u: f64, v: f64| a * u * u + 2.0 * b * u * v + c * v * v + 2.0 * dl * u + 2.0 * el * v + f;
    // dg/dv = 0: B u + C v + E = 0, through p0 along (-C, B)
    let nn = b * b + c * c;
    if nn.is_nan() || nn <= 0.0 {
        return None;
    }
    let (pu, pv) = (-el * b / nn, -el * c / nn);
    let (wu, wv) = (-c, b);
    // g(p0 + s w) = qa s^2 + 2 qb s + qc
    let qa = a * wu * wu + 2.0 * b * wu * wv + c * wv * wv;
    let qb = wu * (a * pu + b * pv + dl) + wv * (b * pu + c * pv + el);
    let qc = g(pu, pv);
    let roots = if qa == 0.0 {
        [(qb != 0.0).then(|| -qc / (2.0 * qb)), None]
    } else {
        let disc = qb * qb - qa * qc;
        if disc < 0.0 {
            return Some([None; 2]);
        }
        let sq = disc.sqrt();
        [Some((-qb - sq) / qa), Some((-qb + sq) / qa)]
    };
    Some(roots.map(|s| {
        let s = s?;
        let (u, v) = (pu + s * wu, pv + s * wv);
        // on the nappe the ball's cone offset lies on, and a true turn of the station there
        let on = r_off + k * (h0 + u * hd + v * he) > 0.0;
        let gu = a * u + b * v + dl;
        let centre = wall.start + np * (side(np) * r) + d * u + e * v;
        (on && gu != 0.0).then_some((u, -c / gu > 0.0, centre))
    }))
}

/// The cylinder `cy` as a wall of the straight edge through `start` along `dir` ([`Wall`]):
/// its axis along the edge and the edge on it within `tol`. The vector from `start` to the
/// axis, square to the edge, and the radius.
fn along(cy: &scx_surface::Cylinder, start: Point3, dir: Vec3, tol: f64) -> Option<(Vec3, f64)> {
    let axis: Vec3 = cy.frame().z().into();
    if axis.cross(dir).length() > 1e-9 {
        return None;
    }
    let off = cy.frame().origin() - start;
    let centre = off - dir * off.dot(dir);
    let radius = cy.radius().mm();
    ((centre.length() - radius).abs() <= tol).then_some((centre, radius))
}

/// The feet and the centre of a round on a plane and the wall `w` whose offsets from the
/// two supports are `offsets` (in the supports' order: a ball's radius twice, or a chord's
/// two offsets, whose meet its feet are dropped from), in the section square to the edge,
/// from the edge (`into`: the directions into the two faces there, the wall's its
/// tangent). The plane is the line along its direction; the centre lies its offset `r` off
/// it towards the wall's side, and `R - q` from the axis where the plane runs into the
/// wall's circle (`R + q` where it runs outside), `q` the wall's offset. Of the two such
/// centres the one whose foot on the plane is nearest past the edge, as the plane's round's
/// is; its foot on the wall is on the line from the axis through it. `None` where there is
/// none (an offset as wide as the wall). On two walls, [`two_walls`].
///
/// At a `cusp` (a knife edge: the wall leaves the edge along the plane, so its tangent gives
/// no side) the centre lies off the plane on the side of the wall's axis, outside its circle
/// (`R + q`): the material lies between the plane and the circle, which it leaves tangent.
fn walled(
    walls: [Option<Wall>; 2],
    into: [Vec3; 2],
    offsets: [f64; 2],
    cusp: bool,
) -> Option<([Vec3; 2], Vec3)> {
    let w = match walls {
        [Some(a), Some(b)] => return two_walls([a, b], into, offsets),
        [Some(w), None] | [None, Some(w)] => w,
        [None, None] => return None,
    };
    let (k, j) = (w.k, 1 - w.k);
    let (dp, dw) = (*into.get(j)?, *into.get(k)?);
    let (r, q) = (*offsets.get(j)?, *offsets.get(k)?);
    let n = if cusp {
        unit(w.centre - dp * w.centre.dot(dp))?
    } else {
        unit(dw - dp * dw.dot(dp))?
    };
    let d = if !cusp && dp.dot(w.centre) > 0.0 {
        w.radius - q
    } else {
        w.radius + q
    };
    if d.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // |n r + dp t - centre| = d
    let u = n * r - w.centre;
    let b = u.dot(dp);
    let disc = b * b - (u.dot(u) - d * d);
    if disc.partial_cmp(&0.0) == Some(core::cmp::Ordering::Less) || disc.is_nan() {
        return None;
    }
    let sq = disc.sqrt();
    let t = [-b - sq, -b + sq]
        .into_iter()
        .filter(|t| *t > 0.0)
        .fold(f64::INFINITY, f64::min);
    if !t.is_finite() {
        return None;
    }
    let c = n * r + dp * t;
    let mut feet = [dp * t; 2];
    *feet.get_mut(k)? = w.centre + unit(c - w.centre)? * w.radius;
    Some((feet, c))
}

/// The centre of a round on two walls `w` (in the supports' order) whose offsets from them
/// are `offsets`, in the section square to the edge from the edge (`into`: the walls'
/// tangents there): `R - q` from each wall's axis where the other wall runs into its circle
/// from the edge, `R + q` where it runs outside (as [`walled`] reads it for a plane). Of the
/// two points where those circles meet, the one inside the edge's wedge nearest the edge;
/// each foot is on the line from its wall's axis through it. `None` where the circles do not
/// meet (an offset as wide as a wall, or no ball of the size between the walls).
fn two_walls(w: [Wall; 2], into: [Vec3; 2], offsets: [f64; 2]) -> Option<([Vec3; 2], Vec3)> {
    let d = |k: usize| -> Option<f64> {
        let wk = w.get(k)?;
        let q = *offsets.get(k)?;
        let other = *into.get(1 - k)?;
        let d = if other.dot(wk.centre) > 0.0 {
            wk.radius - q
        } else {
            wk.radius + q
        };
        (d > 0.0).then_some(d)
    };
    let (da, db) = (d(0)?, d(1)?);
    let [wa, wb] = w;
    let e = wb.centre - wa.centre;
    let l = e.length();
    if l.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // along the axes' line from the first axis, and square to it in the section
    let a = (da * da - db * db + l * l) / (2.0 * l);
    let h2 = da * da - a * a;
    if h2.partial_cmp(&0.0) == Some(core::cmp::Ordering::Less) || h2.is_nan() {
        return None;
    }
    let [ia, ib] = into;
    let mid = ia + ib;
    let across = unit(mid - e * (mid.dot(e) / (l * l)))?;
    let base = wa.centre + e * (a / l);
    let h = h2.sqrt();
    let c = [base + across * h, base - across * h]
        .into_iter()
        .filter(|c| c.dot(mid) > 0.0)
        .min_by(|p, q| p.length().total_cmp(&q.length()))?;
    let foot = |wk: &Wall| Some(wk.centre + unit(c - wk.centre)? * wk.radius);
    Some(([foot(&wa)?, foot(&wb)?], c))
}

/// The radius of the round on a plane and the wall `w` ([`walled`]) whose feet lie `width`
/// apart (the pin's chord-width round, its feet on the supports themselves): the feet's
/// distance grows with the radius, so the root is bisected between 0 and the first
/// doubling past it, to adjacent floats. `None` where no ball that fits reaches it.
fn wall_width(walls: [Option<Wall>; 2], into: [Vec3; 2], width: f64) -> Option<f64> {
    let apart = |r: f64| walled(walls, into, [r; 2], false).map(|([a, b], _)| (a - b).length());
    // a radius whose ball does not fit counts as past the root: the bisection then ends on
    // the widest that fits, refused below if it falls short
    let past = |r: f64| apart(r).is_none_or(|d| d >= width);
    let (mut lo, mut hi) = (0.0_f64, width);
    while !past(hi) {
        lo = hi;
        hi *= 2.0;
        if !hi.is_finite() {
            return None;
        }
    }
    loop {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if past(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    apart(hi).filter(|d| *d >= width).map(|_| hi)
}

/// Whether `s` is a surface the section of a circular edge about `t`'s axis may stand on:
/// a plane square to the axis, or a cylinder or cone about it (each a line in every plane
/// through the axis).
/// Whether a vertex of `face` lies farther than `tol` from where it was in `before`.
pub(crate) fn moved(before: &Brep, after: &Brep, face: FaceId, tol: f64) -> bool {
    let Some(f) = before.face(face) else {
        return true;
    };
    f.uses().any(|u| {
        let e = u.record().edge;
        let ends = |b: &Brep| b.edge(e).map(|e| [e.start().point(), e.end().point()]);
        match (ends(before), ends(after)) {
            (Some(a), Some(b)) => a.iter().zip(&b).any(|(p, q)| {
                let d = (*p - *q).length();
                d.is_nan() || d > tol
            }),
            _ => true,
        }
    })
}

fn about_axis(t: &Turned, s: &Surface, tol: f64) -> bool {
    let on_axis = |f: &Frame| on_axis(t, f, tol);
    match s {
        Surface::Plane(p) => {
            let z: Vec3 = p.frame().z().into();
            z.cross(t.axis).length() <= 1e-9
        }
        Surface::Cylinder(c) => on_axis(c.frame()),
        Surface::Cone(c) => on_axis(c.frame()),
        _ => false,
    }
}

/// Whether `f`'s z axis is `t`'s axis, within `tol` across it.
fn on_axis(t: &Turned, f: &Frame, tol: f64) -> bool {
    let z: Vec3 = f.z().into();
    let off = f.origin() - t.centre;
    let across = off - t.axis * off.dot(t.axis);
    z.cross(t.axis).length() <= 1e-9 && across.length() <= tol
}

/// A sphere or torus `s` about `t`'s axis as a [`Wall`] of the circular edge starting at
/// `start`: in the plane through the axis there it is one circle through the edge (the
/// sphere's great circle, the torus's tube on the edge's side of the axis), the same in every
/// such plane, so the section is still one, turned with the edge. The vector from `start` to
/// that circle's centre, and its radius; `None` for another surface or one not through the
/// edge within `tol`.
fn meridian(t: &Turned, s: &Surface, start: Point3, tol: f64) -> Option<(Vec3, f64)> {
    let (o, radius) = match s {
        Surface::Sphere(sp) if on_axis(t, sp.frame(), tol) => {
            (sp.frame().origin(), sp.radius().mm())
        }
        Surface::Torus(to) if on_axis(t, to.frame(), tol) => {
            let o = to.frame().origin();
            let w = start - o;
            let out = unit(w - t.axis * w.dot(t.axis))?;
            (o + out * to.major().mm(), to.minor().mm())
        }
        _ => return None,
    };
    let centre = o - start;
    ((centre.length() - radius).abs() <= tol).then_some((centre, radius))
}

/// The rail through `foot` (from the edge's start, square to it): the edge's copy moved by
/// it (a line), or the circle about the same axis through it (the same parameter), and the
/// span its pcurve is taken over, the edge's run on by `reach` each way.
fn rail(
    curve: &Curve,
    interval: Extent1d,
    start: Point3,
    dir: Vec3,
    foot: Vec3,
    reach: f64,
    turned: Option<Turned>,
) -> Option<(Curve, Option<Extent1d>)> {
    match (curve, turned) {
        (_, None) => {
            let len = (curve.point(interval.max()) - curve.point(interval.min())).length();
            let line = Line::new(start + foot, dir).ok()?;
            Some((Curve::Line(line), Extent1d::new(-reach, len + reach)))
        }
        (Curve::Circle(c), Some(t)) => {
            let x0 = unit(c.point(interval.min()) - t.centre)?;
            let (drho, dh) = (foot.dot(x0), foot.dot(t.axis));
            let z: Vec3 = c.frame().z().into();
            let x: Vec3 = c.frame().x().into();
            let frame = Frame::new(t.centre + t.axis * dh, z, x)?;
            let rail = Circle::new(frame, Length::from_mm(t.radius + drho), c.sense()).ok()?;
            let over = if t.whole {
                Some(interval)
            } else {
                let room = 0.45 * (std::f64::consts::TAU - t.sweep);
                let pad = (reach / t.radius).min(room);
                Extent1d::new(interval.min() - pad, interval.max() + pad)
            };
            Some((Curve::Circle(rail), over))
        }
        _ => None,
    }
}

/// The least sine of the angle between two faces' normals across an edge that is not
/// smooth.
const SMOOTH: f64 = 1e-6;

/// An edge of `face` other than `rounded` across which the face runs on smoothly into the
/// next (normals parallel at the edge's middle, the faces continuing each other). An edge at
/// an end of `rounded` where it runs on tangentially into an edge not asked
/// ([`EndKind::AtSmooth`]) is not one: the round is cut there by its section through that
/// vertex ([`section_cut`]), the pin's section end in a cliff overflow, where the pin rolls
/// nothing over (#2406), so nothing of the face past that edge is reached. Nor is an edge at
/// a plain join of `rounded`'s chain (every edge not asked there smooth): the face past it is
/// the next link's support, cut by that link's own region (row `PF1299`, #10843: a plate's
/// whole top outline rounded past its thickness, its side walls running on into the corners'
/// cylinder walls). Nor is an edge at an end of `rounded` on its end faces
/// ([`EndKind::OnEndFace`]): the face past it is the end face, which the end's cut reaches
/// (row `PF1854`, #10843: the plate's side top edge rounded alone past the thickness, its
/// side wall running on into the corners' cylinders, its end faces).
fn smooth_edge(
    body: &Brep,
    plan: &Plan,
    face: FaceId,
    rounded: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<EdgeId>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let section_ends: Vec<VertexId> = body.edge(rounded).map_or_else(Vec::new, |e| {
        [e.start().id(), e.end().id()]
            .into_iter()
            .filter(|v| {
                matches!(
                    plan.corner(*v).map(crate::Corner::kind),
                    Some(
                        CornerKind::End(EndKind::AtSmooth { .. } | EndKind::OnEndFace)
                            | CornerKind::Join(crate::JoinKind::Plain)
                    )
                )
            })
            .collect()
    });
    let mut es: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
    es.sort_unstable();
    es.dedup();
    for x in es {
        if x == rounded {
            continue;
        }
        let at_section = body.edge(x).is_some_and(|e| {
            section_ends.contains(&e.start().id()) || section_ends.contains(&e.end().id())
        });
        if at_section {
            continue;
        }
        let Some(EdgeShape::Curve { interval, .. }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        budget.charge(1)?;
        let Ok(rd) = read(body, x, interval.mid(), budget, cx.stop) else {
            continue;
        };
        let [n0, n1] = rd.n;
        let [b0, b1] = rd.into;
        if n0.cross(n1).length() <= SMOOTH * n0.length() * n1.length() && b0.dot(b1) <= 0.0 {
            return Ok(Some(x));
        }
    }
    Ok(None)
}

/// The plane cutting `r`'s region at its end vertex `v` (module docs).
#[allow(clippy::too_many_arguments)]
fn end_cut(
    body: &Brep,
    plan: &Plan,
    rounds: &[Round],
    r: &Round,
    v: VertexId,
    flats: &Flats,
    tangents: &[(FaceId, Vec3)],
    tol: f64,
) -> Check<Cut> {
    let Some(vx) = body.vertex(v) else {
        return Err(RollWhy::Crowded { vertex: v });
    };
    let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    // an end on two end faces at a vertex of four edges, cut by one of them alone (row
    // PF1436, [`short_face`]; a turned round's, row PF2306, [`turned_short_face`]); any other
    // vertex of more than three edges is crowded
    let short = es.len() == 4
        && r.taper.is_none()
        && plan.corner(v).map(crate::Corner::kind) == Some(CornerKind::End(EndKind::OnEndFace));
    if es.len() != 3 && !short {
        return Err(RollWhy::Crowded { vertex: v });
    }
    let at = vx.point();
    // the other round at v: a turn's other edge, or the chain's next link
    let other = rounds
        .iter()
        .find(|o| o.edge != r.edge && o.chain == r.chain && o.ends.contains(&v));
    let corner = plan.corner(v);
    // a law's round is cut on its end faces' planes only: a mitre, a gap, a run-out's cap,
    // a curved end face or a run-on past it compare sections of one size
    let law = r.taper.is_some();
    match corner.map(crate::Corner::kind) {
        Some(CornerKind::Turn) | None if law => Err(RollWhy::Section),
        Some(CornerKind::Turn) | None => {
            let Some(o) = other.or_else(|| {
                let c = corner?;
                let e2 = c.blended().iter().find(|e| **e != r.edge)?;
                rounds.iter().find(|o| o.edge == *e2)
            }) else {
                return Err(RollWhy::Corner { vertex: v });
            };
            // decided once, from the geometry: rounds mirrored in a plane are cut on it
            // ([`mitre`]); two circular rounds of unequal radii are never mirrored. Otherwise,
            // where the two share one face and each foot on it lies on one side of the other's
            // wall ([`TurnWalls`]), a convex turn is cut on the walls
            // ([`TurnWalls::wall_cut`], row `PF1959`) and a reflex one is a gap ([`uneven`])
            // or, for unequal radii, a crossing ([`crossed`])
            let walls = turn_walls(r, o, tol);
            let uneq = unequal(r, o, v);
            let mirror = if uneq {
                Err(RollWhy::NotMirror { vertex: v })
            } else {
                mitre(r, o, v, at, tol)
            };
            match (mirror, walls) {
                (Ok(cut), _) => Ok(cut),
                (Err(_), Some(w)) if w.convex => Ok(w.wall_cut(o, at)),
                (Err(why), Some(w)) if uneq => crossed(r, o, at, &w).ok_or(why),
                (Err(why), Some(w)) => uneven(o, at, &w, tol).ok_or(why),
                (Err(why), None) => Err(why),
            }
        }
        Some(CornerKind::End(kind @ (EndKind::OnEndFace | EndKind::RunsOut))) => {
            // the face at v that is neither of the edge's
            let ours: Vec<FaceId> = body
                .edge(r.edge)
                .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
            let mut theirs: Vec<FaceId> = es
                .iter()
                .filter(|e| **e != r.edge)
                .filter_map(|e| body.edge(*e))
                .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|f| !ours.contains(f))
                .collect();
            theirs.sort_unstable();
            theirs.dedup();
            let g = match theirs.as_slice() {
                [g] if !short => g,
                // the round is capped on the plane of the face it ends on alone, through the
                // body under the other face: its rail on the support away from that face
                // meets the plane inside its own face
                // a turned round's end: the one face whose plane runs along the axis (row
                // PF2306)
                [f0, f1] if short && let Some(t) = r.turned => {
                    let (g, n) = turned_short_face(body, r, &t, v, [*f0, *f1], tol)
                        .ok_or(RollWhy::Crowded { vertex: v })?;
                    return turned_cap(plan, r, &t, &es, body, (v, g), at, n, tol);
                }
                [f0, f1] if short => {
                    return short_face(body, r, v, at, [*f0, *f1], tangents, tol)
                        .and_then(|(g, n, flat)| {
                            let other = if g == *f0 { *f1 } else { *f0 };
                            let curved = !matches!(
                                body.face(other).map(scx_brep::Face::surface),
                                Some(Surface::Plane(_))
                            );
                            if !flat {
                                return end_wall(body, r, v, at, g, Some(other));
                            }
                            plane_cap(r, v, at, g, n).map(|c| Cut {
                                beside: curved.then_some(other),
                                ..c
                            })
                        })
                        .ok_or(RollWhy::Crowded { vertex: v });
                }
                _ if short => return Err(RollWhy::Crowded { vertex: v }),
                _ => return Err(RollWhy::Corner { vertex: v }),
            };
            let p = match body.face(*g).map(scx_brep::Face::surface) {
                Some(Surface::Plane(p)) => Some(p),
                _ => flats.get(*g),
            };
            // a rail that runs out there and runs on into its face past the vertex ends on the
            // end face continued (row `PF837`, [`runs_into`]); any other run-out is capped on
            // the end face's plane ([`ran_out`], row `PF984`). A NURBS end face is read
            // first, as below, to see whether the rail runs into it.
            if kind == EndKind::RunsOut
                && p.is_none()
                && r.turned.is_none()
                && matches!(
                    body.face(*g).map(scx_brep::Face::surface),
                    Some(Surface::Nurbs(_))
                )
                && !flats.tried(*g)
            {
                return Err(RollWhy::NotPlane { face: *g });
            }
            let into = kind == EndKind::RunsOut
                && r.turned.is_none()
                && p.is_some_and(|p| {
                    let n: Vec3 = p.frame().z().into();
                    (0..2).any(|k| runs_into(body, r, k, &es, at, (*g, n), tol))
                });
            // a run-out's cap on the end face's plane holds any section; a rail run on into
            // the end face, or a curved end face, compares sections of one size
            if law && (into || p.is_none()) {
                return Err(RollWhy::Section);
            }
            // a chamfer wider than its end face runs on across it and is capped where that face
            // ends (row PF2702, beyond the pin: [`crate::narrow_end`]): a plane cut past `v`,
            // its region reaching no farther than the end face's own edge from `v`
            if let (None, (d, feet, None)) = (r.turned, at_end(r, v)) {
                let ([f0, f1], [g0, g1]) = (feet, r.faces);
                let sec = crate::narrow_end::EndSection {
                    vertex: (v, at),
                    out: -d,
                    feet: [(f0, g0), (f1, g1)],
                    edge: r.edge,
                };
                if let Some(cap) = crate::narrow_end::run_out(body, &sec, *g, tol) {
                    return Ok(Cut {
                        at: cap.at,
                        normal: cap.normal,
                        past: None,
                        cliff: None,
                        on: cap.on,
                        gap: None,
                        crossing: None,
                        wall: None,
                        beside: None,
                        end_wall: None,
                    });
                }
            }
            if kind == EndKind::RunsOut && !into {
                return ran_out(body, r, (v, at), *g);
            }
            let Some(p) = p else {
                // a NURBS end face is read first (the caller's `NotPlane` turn): one that is
                // a plane is capped on, not run on past
                let unread = matches!(
                    body.face(*g).map(scx_brep::Face::surface),
                    Some(Surface::Nurbs(_))
                ) && !flats.tried(*g);
                if r.turned.is_none() && !unread {
                    return curved_cap(plan, r, &es, body, v, at, *g, tol);
                }
                return Err(RollWhy::NotPlane { face: *g });
            };
            let n: Vec3 = p.frame().z().into();
            match r.turned {
                None => line_cap(plan, r, &es, body, (v, into), at, (*g, n), tol),
                Some(t) => turned_cap(plan, r, &t, &es, body, (v, *g), at, n, tol),
            }
        }
        // the edge runs on tangentially into an edge not asked: the pin's section end in a
        // cliff overflow ([`section_cut`])
        Some(CornerKind::End(EndKind::AtSmooth { .. })) => Ok(section_cut(r, v, at)),
        // a plain join of the chain's links (row `PF1299`, #10843): the two rounds share their
        // section there (one size, supports continuing each other), so each is cut by that
        // section's plane, square to its edge, keeping its own side: the two regions meet on
        // it, as at a mitre with no turn
        Some(CornerKind::Join(crate::JoinKind::Plain)) if other.is_some() && !law => {
            Ok(section_cut(r, v, at))
        }
        Some(_) => Err(RollWhy::Corner { vertex: v }),
    }
}

/// Of the two end faces `faces` at the straight round `r`'s end vertex `v` (at `at`; a
/// vertex of four edges, the two faces sharing an edge there), the one whose plane both
/// rails reach first coming along the edge towards `v`, more than `tol` before the other's
/// (row PF1436). The round then ends on that face alone: the rail that leaves onto the
/// other face is cut back to its plane, and the cut, between points of the rails before the
/// other plane and the vertex on it, stays on the near side of that plane, so the edge the
/// two faces share never meets the round between its rails. This is the straight-line form
/// of the insert's short rail (row `PF820`, `geom.rs` `short`; the pin's cliff overflow,
/// `fillet_cliff_overflow.rs`), which the crease trim meets where a boss on the far end face
/// sends the round there (an [`Overflow::End`]). The face, its plane's normal and whether it
/// is planar (a curved one is capped on its surface, [`end_wall`]); `None` where neither
/// plane is reached first by both rails, or a rail runs along a plane.
fn short_face(
    body: &Brep,
    r: &Round,
    v: VertexId,
    at: Point3,
    faces: [FaceId; 2],
    tangents: &[(FaceId, Vec3)],
    tol: f64,
) -> Option<(FaceId, Vec3, bool)> {
    let (d, _, _) = at_end(r, v);
    // a planar face's plane; a curved one's tangent plane at `v` ([`curved_tangents`]), which
    // decides the order
    let normals = faces.map(|f| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some((Vec3::from(p.frame().z()), true)),
        _ => tangents
            .iter()
            .find(|(g, _)| *g == f)
            .map(|(_, n)| (*n, false)),
    });
    let [Some((n0, flat0)), Some((n1, flat1))] = normals else {
        return None;
    };
    // how far back from `v` along the edge rail `k` meets the plane of normal `n` through `at`
    let back = |k: usize, n: Vec3| -> Option<f64> {
        let (o, rd) = r.rail(k);
        let den = n.dot(rd);
        (den.abs() > 1e-9).then(|| (o + rd * (n.dot(at - o) / den) - at).dot(d))
    };
    let mut first = [true; 2];
    for k in 0..2 {
        let (b0, b1) = (back(k, n0)?, back(k, n1)?);
        first[0] &= b0 > b1 + tol;
        first[1] &= b1 > b0 + tol;
    }
    match first {
        [true, false] => Some((faces[0], n0, flat0)),
        [false, true] => Some((faces[1], n1, flat1)),
        _ => None,
    }
}

/// Of the two planar end faces `faces` at the turned round `r`'s end vertex `v` (a vertex of
/// four edges), the one that caps the turn (row PF2306: a boss's rim round off its
/// short wall, ending where the boss stands on a plate, at the plate's side and its top).
/// Turning about the axis carries a plane square to the axis onto itself, so such a plane
/// never ends the turned region; it is passed over where the whole section lies on one side
/// of it at `v` (the support plane continued, as the plate's top continues the boss's
/// underside). The other face's plane must run along the axis, the planes [`turned_cap`]
/// takes. Its plane and unit normal; `None` for a curved face, two planes of the same kind,
/// or a square plane the section crosses.
fn turned_short_face(
    body: &Brep,
    r: &Round,
    t: &Turned,
    v: VertexId,
    faces: [FaceId; 2],
    tol: f64,
) -> Option<(FaceId, Vec3)> {
    let normals = faces.map(|f| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some(Vec3::from(p.frame().z())),
        _ => None,
    });
    let [Some(n0), Some(n1)] = normals else {
        return None;
    };
    let square = |n: Vec3| n.cross(t.axis).length() <= 1e-9;
    let along = |n: Vec3| n.dot(t.axis).abs() <= 1e-9;
    let (g, n, across) = match (square(n0), square(n1)) {
        (true, false) if along(n1) => (faces[1], n1, n0),
        (false, true) if along(n0) => (faces[0], n0, n1),
        _ => return None,
    };
    // the section (the edge's point, the feet and the arc between them, which lies in the
    // triangle the feet's tangents make with the edge's point) on one side of the square plane
    let (_, feet, _) = at_end(r, v);
    let heights = [0.0, across.dot(feet[0]), across.dot(feet[1])];
    let below = heights.iter().all(|h| *h <= tol);
    let above = heights.iter().all(|h| *h >= -tol);
    (below || above).then_some((g, n))
}

/// The unit normals at the end vertex `v` of the round `r` of each curved face there that is
/// not one of `r`'s own, where `v` has four edges ([`short_face`]'s two end faces, one of them
/// curved: row `LB54`): each face's surface read at the vertex's foot on it. Empty at any
/// other vertex, or where a face's foot is not found (the end is then crowded).
///
/// # Errors
///
/// A spent budget or a stop.
fn curved_tangents(
    body: &Brep,
    r: &Round,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(FaceId, Vec3)>, InsertError> {
    let Some(vx) = body.vertex(v) else {
        return Ok(Vec::new());
    };
    let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    if es.len() != 4 || r.turned.is_some() || r.taper.is_some() {
        return Ok(Vec::new());
    }
    let mut faces: Vec<FaceId> = es
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !r.faces.contains(f))
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let at = vx.point();
    let mut out = Vec::with_capacity(faces.len());
    for f in faces {
        let Some(s) = body.face(f).map(scx_brep::Face::surface) else {
            continue;
        };
        if matches!(s, Surface::Plane(_)) {
            continue;
        }
        budget.charge(1)?;
        let Some(inv) = crate::foot::on_surface(s.invert(at, None, None, budget, stop))? else {
            continue;
        };
        if let Some(n) = s.normal(inv.foot().at, [Approach::Above; 2]) {
            out.push((f, n.as_vec()));
        }
    }
    Ok(out)
}

/// The cap on the planar end face `g` of the straight round `r` whose rail runs out at `v`
/// (rows `PF899`, `PF978`, `PF984`; module docs): `g`'s plane ([`plane_cap`]), as the pin caps a
/// rail that runs out, in its second pass on the body the overflowing rounds left
/// (`overflow_first`). What `r`'s section has past the plane is left standing; another round
/// may take it or not. Refused ([`RollWhy::Corner`]) for a turned round or an edge along the
/// plane.
fn ran_out(body: &Brep, r: &Round, (v, at): (VertexId, Point3), g: FaceId) -> Check<Cut> {
    let refused = RollWhy::Corner { vertex: v };
    let Some(Surface::Plane(p)) = body.face(g).map(scx_brep::Face::surface) else {
        return Err(refused);
    };
    if r.turned.is_some() {
        return Err(refused);
    }
    plane_cap(r, v, at, g, p.frame().z().into()).ok_or(refused)
}

/// The straight round `r` capped at its end vertex `v` (at `at`) on the plane of end face
/// `g`, normal `n`, keeping the side the edge runs on to: the pin's cap where a rail runs out
/// ([`meet`]). `None` where the edge lies along the plane.
fn plane_cap(r: &Round, v: VertexId, at: Point3, g: FaceId, n: Vec3) -> Option<Cut> {
    let (d, _, _) = at_end(r, v);
    let s = n.dot(d);
    (s.abs() > 1e-6).then_some(Cut {
        at,
        normal: if s > 0.0 { n } else { -n },
        past: None,
        cliff: None,
        on: Some(g),
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
    })
}

/// The cut of the straight round `r` at its end vertex `v` (at `at`, a vertex of four edges)
/// whose rails reach the curved end face `g` first ([`short_face`], rows PF1997, PF2014): the
/// round ends on `g`'s surface continued, as the pin cuts a round at an open end by the end
/// face's surface continued as itself (`cut_fillet_at_open_end` with `continued_surface`).
/// The region is not run on past `g` ([`run_on`]): past the end face lies the rest of the
/// body (here the upright whose end it is), which a run-on region would cut. It is cut
/// instead by the plane square to the edge where `g`'s surface ends every line of the
/// region along the edge, then less the solid that surface bounds, or kept inside it, as the
/// edge runs outside or inside it ([`crate::crease_end`], in [`region`]). The section's hull
/// is the triangle of the edge and the feet, widened on a wall support by the wall's bulge
/// as [`region`]'s slab is. The other end face `other`, where there is one, must be left
/// whole ([`Cut::beside`]). Only a straight round of one section is taken, on a cylinder,
/// cone, sphere or torus (on its tube's outer half); another surface, or a surface that does
/// not end every line of the region, is `None` (the end is crowded, as before).
fn end_wall(
    body: &Brep,
    r: &Round,
    v: VertexId,
    at: Point3,
    g: FaceId,
    other: Option<FaceId>,
) -> Option<Cut> {
    let s = body.face(g).map(scx_brep::Face::surface)?;
    if r.turned.is_some() || r.taper.is_some() {
        return None;
    }
    let (d, [fa, fb], _) = at_end(r, v);
    let bulge = bulge(r)?;
    // the section's hull: the triangle of the edge and the feet, or on a wall support the
    // parallelogram on them widened by the bulge
    let hull = if bulge > 0.0 {
        let (ua, ub) = (unit(fa)?, unit(fb)?);
        let (sa, sb) = (fa.length() + bulge, fb.length() + bulge);
        [
            (ua + ub) * -bulge,
            ua * sa - ub * bulge,
            ua * sa + ub * sb,
            ub * sb - ua * bulge,
        ]
    } else {
        [Vec3::new(0.0, 0.0, 0.0), fa, fb, fb]
    };
    let (wall, plane) = EndWall::cut(s, at, d, hull)?;
    Some(Cut {
        at: at + d * plane,
        normal: d,
        past: None,
        cliff: None,
        on: None,
        gap: None,
        crossing: None,
        wall: None,
        beside: other,
        end_wall: Some(wall),
    })
}

/// How far a wall support's arc stands out of the section's parallelogram along either side
/// (0 on plane supports): its sagitta over its chord, the foot, over the sine of the angle
/// between the feet. `None` where the feet run together.
fn bulge(r: &Round) -> Option<f64> {
    let (ua, ub) = (unit(r.feet[0])?, unit(r.feet[1])?);
    let mut bulge = 0.0_f64;
    for w in r.walls.iter().flatten() {
        let chord = r.feet.get(w.k).map_or(0.0, |f| f.length());
        let sag = w.radius - (w.radius * w.radius - 0.25 * chord * chord).max(0.0).sqrt();
        let sin = ua.cross(ub).length();
        if sin.partial_cmp(&1e-9) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        bulge = bulge.max(sag / sin);
    }
    Some(bulge)
}

/// The cut of `r` at its end vertex `v` (at `at`) where its edge runs on tangentially into an
/// edge not asked ([`EndKind::AtSmooth`]): the plane through the vertex square to the edge,
/// keeping the round's side. The pin's section end in a cliff overflow (WR-674, WR-706:
/// `fillet_cliff_overflow::section_end`, the open end `drop_end_rib` notes there): the round
/// is cut by its section through the vertex and closed by the flat face from that section to
/// the vertex (`section_end_face`), here the region's own face on the plane, which the
/// Boolean leaves as that flat face. A turned round's plane holds its axis.
fn section_cut(r: &Round, v: VertexId, at: Point3) -> Cut {
    let (d, _, _) = at_end(r, v);
    Cut {
        at,
        normal: d,
        past: None,
        cliff: None,
        on: None,
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
    }
}

/// Whether the two cuts lie on one planar end face, each keeping its own side of it.
fn back_to_back(a: &Cut, b: &Cut, gap: f64) -> bool {
    a.on.is_some()
        && a.on == b.on
        && a.normal == -b.normal
        && (a.at - b.at).dot(a.normal).abs() <= gap * a.normal.length()
}

/// The end face's plane (normal `n`) as the cap of the straight round `r` at `v`.
///
/// The end face is the cap where each rail ends on it or has left its face before `v`: a
/// rail ends on it where it meets its plane on one of the face's own edges at `v` (the pin's
/// "the rail reaches its face's end there"); a rail that left its face (a Leaves of the plan
/// on this chain, before `v`) is past its face. With `into` (the plan's rail runs out at `v`,
/// [`EndKind::RunsOut`]) a rail that runs on into its face past `v` ends there too
/// ([`runs_into`]); otherwise such a rail runs on as below.
///
/// A rail still on its face past the end face's plane makes the cap depend on more than the
/// vertex. For a chamfer (a chamfer over a neighbouring chamfer wider than it) the region
/// runs on through the end face, as the pin's crease trim continues the sheet past its faces
/// and trims it where it meets the body (`fillet_overflow`'s `TrimAtCreases`, row `PT7`):
/// the region is cut square to the edge past the body's box, so the Boolean trims the flat
/// sheet at the creases beyond the end face. Taken only where every edge at `v` is convex
/// (the body lies behind the end face there, checked by [`crease`]); the faces the run-on
/// changes are checked after the Boolean ([`ran_past`]); so does a circular round, unless the
/// vertex is smooth ([`smooth`], a shallow crease), where it ends instead on the plane through
/// the crease ([`crease_end`]).
#[allow(clippy::too_many_arguments)]
fn line_cap(
    plan: &Plan,
    r: &Round,
    es: &[EdgeId],
    body: &Brep,
    (v, into): (VertexId, bool),
    at: Point3,
    (g, n): (FaceId, Vec3),
    tol: f64,
) -> Check<Cut> {
    let (d, _, _) = at_end(r, v);
    let s = n.dot(d);
    if s.abs().partial_cmp(&1e-6) != Some(std::cmp::Ordering::Greater) {
        return Err(RollWhy::Corner { vertex: v });
    }
    let mut runs_on = false;
    let mut cliff = None;
    for k in 0..2 {
        let (o, rd) = r.rail(k);
        let q = o + rd * (n.dot(at - o) / n.dot(rd));
        if on_end(body, r, es, q, tol)
            || left(plan, r, k, o, at, d, tol)
            || (into && runs_into(body, r, k, es, at, (g, n), tol))
        {
            continue;
        }
        match r.faces.get(k).copied() {
            Some(f) if cliff.is_none() && off_cliff(body, r, es, (f, g), at, (o, q), tol) => {
                cliff = Some(f);
            }
            _ => runs_on = true,
        }
    }
    if !runs_on {
        return Ok(Cut {
            at,
            normal: if s > 0.0 { n } else { -n },
            past: None,
            cliff,
            on: Some(g),
            gap: None,
            crossing: None,
            wall: None,
            beside: None,
            end_wall: None,
        });
    }
    // run on: square to the edge, past every point of the body; a circular round at a
    // smooth vertex (a shallow crease) ends on the plane through the crease instead (a
    // law's round, whose section changes along the edge, runs on)
    if r.taper.is_none() && r.circle.is_some() && smooth(body, r, es, v, d) {
        return crease_end(r, es, body, at, (g, d, n), tol).ok_or(RollWhy::Cap { vertex: v });
    }
    run_on(r, body, v, at, g)
}

/// Whether the rail `k` of the straight round `r` meets the end face `g`'s plane (normal `n`)
/// past the vertex `at` on the line of the edge between its face and `g`, away from that edge:
/// the face turns back there (the top round an opening), and the round ends in it on the end
/// face continued (the pin's `make_extension_face`, row `PF837`).
fn runs_into(
    body: &Brep,
    r: &Round,
    k: usize,
    es: &[EdgeId],
    at: Point3,
    (g, n): (FaceId, Vec3),
    tol: f64,
) -> bool {
    let (Some(foot), Some(f)) = (r.feet.get(k), r.faces.get(k)) else {
        return false;
    };
    let o = r.start + *foot;
    let q = o + r.dir * (n.dot(at - o) / n.dot(r.dir));
    es.iter().filter(|e| **e != r.edge).any(|e| {
        let Some(edge) = body.edge(*e) else {
            return false;
        };
        let mut faces = edge.fins().map(|x| x.face);
        if !(faces.clone().any(|x| x == *f) && faces.any(|x| x == g)) {
            return false;
        }
        let (a, b) = (edge.start().point(), edge.end().point());
        let far = if (a - at).length() <= tol { b } else { a };
        // both faces are planes, so their edge is a line
        let Some(c) = unit(at - far) else {
            return false;
        };
        let w = q - at;
        w.dot(c) > tol && (w - c * w.dot(c)).length() <= tol
    })
}

/// Whether the edge of the straight round `r` runs on at `v` into another edge of one of its
/// faces, leaving `v` opposite to `d` (the edge's direction into the round) within the pin's
/// fillet tangency of 10 degrees: the pin's End at a smooth vertex (`EndAtSmoothVertex`, its
/// tangency tolerance unset), where the round stops at the first end of a face it rolls on
/// ([`crease_end`], #15437). Elsewhere (a chamfer's slant edge beside a round larger than the
/// chamfer, #18204) the pin's crease trim runs the round on and the body trims it
/// ([`run_on`]).
fn smooth(body: &Brep, r: &Round, es: &[EdgeId], v: VertexId, d: Vec3) -> bool {
    let len = d.length();
    if len.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return false;
    }
    let d = d * (1.0 / len);
    es.iter().filter(|e| **e != r.edge).any(|e| {
        body.edge(*e).is_some_and(|edge| {
            edge.fins().any(|f| r.faces.contains(&f.face))
                && crate::runout::leaving(body, *e, v).is_some_and(|t| {
                    t.dot(d) < 0.0 && t.cross(d).length() <= crate::corner::PIN_TANGENCY_SIN
                })
        })
    })
}

/// The run-on cut of `r` at `v`: square to the edge past every point of the body, the end
/// face `g` the region runs through (checked after the Boolean, [`ran_past`]).
fn run_on(r: &Round, body: &Brep, v: VertexId, at: Point3, g: FaceId) -> Check<Cut> {
    let cap = RollWhy::Cap { vertex: v };
    let (d, _, _) = at_end(r, v);
    let Some(b) = body.bounding_box() else {
        return Err(cap);
    };
    // a law's section at its larger end
    let most = r.taper.map_or(1.0, |t| t.most());
    let size = most * r.feet[0].length().max(r.feet[1].length());
    let reach = (at - b.mid()).length() + (b.max() - b.min()).length() + 2.0 * size + 1.0;
    // a net's law is a polynomial read past the edge's end only as far as the region must
    // run: just past the body's box (its corners' farthest beyond the end plane), as the
    // region is cut by the creases beyond
    let reach = match r.taper {
        Some(Taper::Net { .. }) => {
            let (lo, hi) = (b.min(), b.max());
            let mut far: f64 = 0.0;
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                far = far.max((at - c).dot(d));
            }
            far + 0.1 * size
        }
        _ => reach,
    };
    if !reach.is_finite() {
        return Err(cap);
    }
    Ok(Cut {
        at: at - d * reach,
        normal: d,
        past: Some(g),
        cliff: None,
        on: None,
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
    })
}

/// The curved end face `g` (no plane to cap on) of the straight round `r` at `v`: the region
/// is carried on past the edge's end as far as the part goes ([`run_on`]), and the Boolean
/// cuts it on `g`'s own surface. Where a rail left its face before `v` (no plane past `g` to
/// stop it) that is the pin's crease trim (`fillet_overflow`'s `TrimAtCreases`) as for a
/// planar end face ([`line_cap`], row `BL16-rest`). Where every rail ends on `g`, the round
/// ends on `g`'s surface: the pin's Nx1 end there, or at an open end its cut by the end
/// face's surface continued as itself (`cut_fillet_at_open_end` with `continued_surface`,
/// tangency-labs/smlib@db4a655); the Boolean's cut on `g` is that section, exact where `g`
/// is. Either way the run-on is taken only where every edge at `v` is convex (the body lies
/// behind `g` there, checked by the caller) and changes no face past `g` ([`ran_past`]).
///
/// Where the edge runs outside the solid `g`'s surface bounds and that surface ends every
/// line of the region (a hole's wall: a pocket's edge clipped by a through bore, row
/// `PF3043`), the body lies all around that solid, so a run-on would cross it and cut the
/// body beyond. The round ends on the surface there instead, as at a vertex of four edges:
/// the region stops inside the solid and is taken less it ([`end_wall`]).
/// (`_plan`, `_es` and `_tol` are its caller's, kept so the call in `end_cut` is unchanged.)
#[allow(clippy::too_many_arguments)]
fn curved_cap(
    _plan: &Plan,
    r: &Round,
    _es: &[EdgeId],
    body: &Brep,
    v: VertexId,
    at: Point3,
    g: FaceId,
    _tol: f64,
) -> Check<Cut> {
    // perf: end_wall is asked first at every curved end, and now builds five cases main ran
    // on (`cylinder_end_overflow`'s four, `crease_curved_end`'s pin case): their whole tests
    // cost 5% to 43% more (+0.39G to +2.41G instructions, docs/research/88 PF3039/PF3043
    // review fixes); SD row to be filed
    if let Some(cut) = end_wall(body, r, v, at, g, None)
        && cut.end_wall.is_some_and(|w| !w.inside)
    {
        return Ok(cut);
    }
    run_on(r, body, v, at, g)
}

/// The open end of the circular round `r` at a crease `v` (row `PT7b`): an edge `c` at `v`
/// between the end face `g` and one of the round's faces `F`, crossed there by `F`'s rail.
/// The round ends on the plane through `v` that holds `c` and is otherwise square to the edge
/// (normal `d` less its part along `c`, `d` the edge's direction into the round): `F`'s rail
/// reaches its face's end on `c` there, the other rail is still on its face. `None` where no
/// such edge is crossed by its rail on it, or where that plane is the end face's own (normal
/// `n`; a rail running on there is not a shallow crease's).
fn crease_end(
    r: &Round,
    es: &[EdgeId],
    body: &Brep,
    at: Point3,
    (g, d, n): (FaceId, Vec3, Vec3),
    tol: f64,
) -> Option<Cut> {
    let above = |x: f64, eps: f64| x.partial_cmp(&eps) == Some(std::cmp::Ordering::Greater);
    for e in es.iter().filter(|e| **e != r.edge) {
        let Some(edge) = body.edge(*e) else {
            continue;
        };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if !faces.contains(&g) {
            continue;
        }
        let Some(k) = r.faces.iter().position(|f| faces.contains(f)) else {
            continue;
        };
        let (a, b) = (edge.start().point(), edge.end().point());
        let c = b - a;
        let len = c.length();
        if !above(len, tol) {
            continue;
        }
        let c = c * (1.0 / len);
        let m = d - c * d.dot(c);
        let ml = m.length();
        if !above(ml, 1e-6) {
            continue;
        }
        let m = m * (1.0 / ml);
        // the plane through the crease is the end face's own: not a shallow crease
        if !above(m.cross(n).length(), 1e-9) {
            continue;
        }
        // F's rail, through its foot at v along the edge, meets the plane on c
        let o = r.start + *r.feet.get(k)?;
        let dm = d.dot(m);
        if !above(dm.abs(), 1e-9) {
            continue;
        }
        let q = o + d * ((at - o).dot(m) / dm);
        if !near_segment(q, a, b, tol) {
            continue;
        }
        return Some(Cut {
            at,
            normal: m,
            past: None,
            cliff: None,
            on: None,
            gap: None,
            crossing: None,
            wall: None,
            beside: None,
            end_wall: None,
        });
    }
    None
}

/// Whether the rail of `r` on face `f` runs off `f` across a cliff at the end vertex `at`
/// of end face `g` (row `BL16-rest`; the pin's cliff overflow, `fillet_cliff_overflow`
/// `cut_fillet_at_open_end`, whose open end is cut by a planar end face): the rail crosses
/// `g`'s plane at `q` on the line of the edge between `f` and `g` at the vertex, and the
/// rail (through `o`) lies past that edge's far end already at the vertex's station, so `f`
/// ends short of the rail there. A rail on `f` at the vertex that only crosses `g`'s plane
/// past the edge's end (a shallow crease, [`crease_end`]) is not off a cliff.
fn off_cliff(
    body: &Brep,
    r: &Round,
    es: &[EdgeId],
    (f, g): (FaceId, FaceId),
    at: Point3,
    (o, q): (Point3, Point3),
    tol: f64,
) -> bool {
    // along the rail through `o` and `q` (a law's leans with its section)
    let rd = if r.taper.is_some() { q - o } else { r.dir };
    let uu = rd.dot(rd);
    if uu.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return false;
    }
    let pv = o + rd * ((at - o).dot(rd) / uu);
    es.iter().filter(|e| **e != r.edge).any(|e| {
        let Some(edge) = body.edge(*e) else {
            return false;
        };
        if !matches!(edge.shape(), EdgeShape::Curve { curve, .. } if matches!(curve, Curve::Line(_)))
        {
            return false;
        }
        let mut faces = edge.fins().map(|x| x.face);
        if !(faces.clone().any(|x| x == f) && faces.any(|x| x == g)) {
            return false;
        }
        let (a, b) = (edge.start().point(), edge.end().point());
        let far = if (a - at).length() <= tol { b } else { a };
        let c = far - at;
        let len2 = c.dot(c);
        if len2 <= tol * tol {
            return false;
        }
        let t = (q - at).dot(c) / len2;
        let off = q - (at + c * t);
        let tv = (pv - at).dot(c) / len2;
        t > 1.0 && off.dot(off) <= tol * tol && tv > 1.0 && (pv - far).length() > tol
    })
}

/// Whether `q` lies on one of the edges `es` at the vertex other than `r`'s own.
fn on_end(body: &Brep, r: &Round, es: &[EdgeId], q: Point3, tol: f64) -> bool {
    es.iter().filter(|e| **e != r.edge).any(|e| {
        body.edge(*e)
            .is_some_and(|e| near_segment(q, e.start().point(), e.end().point(), tol))
    })
}

/// The end face's plane (normal `n`) as the cap of the turned round `r` at `v` (module
/// docs): a plane through the axis ends the region where the edge ends; a plane along the
/// axis is taken where it leaves the whole section before it at the edge's other end and
/// cuts each circle of the section once between there and the angle the region is run on
/// to past `v` ([`run_past`]: none where the whole section is past the plane at `v`). A
/// section that straddles the plane at `v` (a convex corner whose end face meets the edge
/// at a slant, #19967's notched arc) runs on past `v` through the end face `g`, as a line's
/// run-on does, and the faces it changes are checked after the Boolean ([`ran_past`]).
/// Each rail ends on the end face at one of its edges at `v` or is off its face, as for a
/// line.
#[allow(clippy::too_many_arguments)]
fn turned_cap(
    plan: &Plan,
    r: &Round,
    t: &Turned,
    es: &[EdgeId],
    body: &Brep,
    (v, g): (VertexId, FaceId),
    at: Point3,
    n: Vec3,
    tol: f64,
) -> Check<Cut> {
    let angle = t.angle(r, v);
    let other = t.sweep - angle;
    let tangent = t.turn(r.dir, angle);
    let through = n.cross(tangent).length() <= 1e-9;
    if !through && n.dot(t.axis).abs() > 1e-9 {
        return Err(RollWhy::Corner { vertex: v });
    }
    // the side kept: the edge's middle
    let w = r.start - t.centre;
    let mid = t.centre + t.turn(w, 0.5 * t.sweep);
    let side = n.dot(mid - at);
    if side.abs() <= tol {
        return Err(RollWhy::Corner { vertex: v });
    }
    let n = if side > 0.0 { n } else { -n };
    let mut past = None;
    if !through {
        // the section at the other end on the kept side; else (row PF2306) somewhere along
        // the sweep, the cut then kept to its own part of the turn ([`turned_region`])
        if !section_kept(r, t, other, at, n, tol)
            && (t.whole || kept_turns(r, t, at, n, tol, vec![(0.0, t.sweep)]).is_empty())
        {
            return Err(RollWhy::Cap { vertex: v });
        }
        let run = run_past(r, t, angle, at, n, tol).ok_or(RollWhy::Cap { vertex: v })?;
        if run > 0.0 {
            past = Some(g);
        }
    }
    for (k, foot) in r.feet.into_iter().enumerate() {
        if r.off.get(k).copied().unwrap_or(false) {
            continue;
        }
        let Some(q) = crossing(t, w + foot, angle, at, n) else {
            return Err(RollWhy::Cap { vertex: v });
        };
        // a rail run on past `v` through the end face that leaves its face onto another
        // before it reaches the plane (#19967's V then the chain: the bottom rail runs onto
        // the V's bevel past `P`) runs on there, as a line's rail does ([`line_cap`]); the
        // region is cut by the plane and the faces it changes are checked after the Boolean
        // ([`ran_past`])
        let runs_on = past.is_some() && leaves_past(plan, r, t, k, (angle, q), tol);
        if !(runs_on || on_end(body, r, es, q, tol)) {
            return Err(RollWhy::Cap { vertex: v });
        }
    }
    Ok(Cut {
        at,
        normal: n,
        past,
        cliff: None,
        on: None,
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
    })
}

/// Whether the turned round `r`'s section turned to `angle` (from the edge's start) lies on
/// the kept side of the plane through `at` with unit normal `n` (towards the side kept), to
/// `tol`: its corners (the edge's point and the feet; the arc lies in the triangle the
/// feet's tangents make with the edge's point).
fn section_kept(r: &Round, t: &Turned, angle: f64, at: Point3, n: Vec3, tol: f64) -> bool {
    let w = r.start - t.centre;
    [Vec3::new(0.0, 0.0, 0.0), r.feet[0], r.feet[1]]
        .into_iter()
        .all(|c| n.dot(t.centre + t.turn(w + c, angle) - at) >= -tol)
}

/// The parts of `spans` (turns from the edge's start, within the sweep) where the turned round
/// `r`'s whole section lies on the kept side of the plane through `at` with unit normal `n`
/// (towards the side kept, along the axis), to `tol`. Closed form, as [`run_past`]: turned by
/// `s`, a point `x` out from the axis is `x (p cos s + q sin s) + k` from the plane, so each of
/// the section's least and greatest reach ([`section_reach`]) is kept over one arc of turns
/// about `atan2(q, p)`, and the section is kept where both are.
fn kept_turns(
    r: &Round,
    t: &Turned,
    at: Point3,
    n: Vec3,
    tol: f64,
    spans: Vec<(f64, f64)>,
) -> Vec<(f64, f64)> {
    let w = r.start - t.centre;
    let Some(x0) = unit(w - t.axis * w.dot(t.axis)) else {
        return Vec::new();
    };
    let y0 = t.axis.cross(x0);
    let tau = core::f64::consts::TAU;
    let (p, q, k) = (x0.dot(n), y0.dot(n), (t.centre - at).dot(n));
    let mut spans = spans;
    for x in section_reach(r, w, x0) {
        let amp = fmath::hypot(x * p, x * q);
        // kept where amp cos(s - phi) >= -k - tol
        let c = if amp > 0.0 {
            (-k - tol) / amp
        } else if k >= -tol {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        if c <= -1.0 {
            continue;
        }
        if c >= 1.0 || c.is_nan() {
            return Vec::new();
        }
        let (phi, delta) = (fmath::atan2(x * q, x * p), fmath::acos(c));
        let arcs = [-tau, 0.0, tau].map(|o| (phi + o - delta, phi + o + delta));
        spans = spans
            .iter()
            .flat_map(|&(a, b)| {
                arcs.iter()
                    .map(move |&(c, d)| (a.max(c), b.min(d)))
                    .filter(|(a, b)| a < b)
            })
            .collect();
    }
    spans
}

/// How far (radians) the turned round `r`'s region runs on past its end at `angle` (0 or
/// the sweep) before the plane through `at` (unit normal `n`, towards the side kept, square
/// to the axis: [`turned_cap`]) leaves its whole section behind: 0 where it already does at
/// `angle`, `None` where part of the section never crosses the plane before the region would
/// close on itself. Both the section straddling the end face at `v` (a slanted end face,
/// row `PF1886`, #19967's notched arc) and the section not yet reaching it (an end plane
/// along the axis past a round rolled fully over a curved face, row `PF1890`: the pin's
/// `process_full_roll_over` with the cliff's side faces extended,
/// `create_cliff_roll_over_side_fg`) take this run-on.
///
/// Closed form: the section lies in a plane through the axis, so each of its points is a
/// signed distance `x` out from the axis along the section's own direction `x0`, and turned
/// by `a` its distance to the plane is `x (x0(a) . n) + k`: linear in `x`. The section is
/// past the plane at a turn exactly when its least and greatest `x` are ([`section_reach`]),
/// so the run is the later of those two circles' first crossings, each where
/// `x (p cos a + q sin a) + k` changes sign.
fn run_past(r: &Round, t: &Turned, angle: f64, at: Point3, n: Vec3, tol: f64) -> Option<f64> {
    let w = r.start - t.centre;
    let x0 = unit(w - t.axis * w.dot(t.axis))?;
    let y0 = t.axis.cross(x0);
    let out = if angle > 0.0 { 1.0 } else { -1.0 };
    let tau = core::f64::consts::TAU;
    let room = tau - t.sweep;
    let (p, q, k) = (x0.dot(n), y0.dot(n), (t.centre - at).dot(n));
    let mut run: f64 = 0.0;
    for x in section_reach(r, w, x0) {
        // distance at turn s from the start: a cos s + b sin s + k
        let (a, b) = (x * p, x * q);
        if a * fmath::cos(angle) + b * fmath::sin(angle) + k <= tol {
            continue;
        }
        let amp = fmath::hypot(a, b);
        if !(amp.is_finite() && amp > 0.0) || (k / amp).abs() >= 1.0 {
            return None;
        }
        let (phi, delta) = (fmath::atan2(b, a), fmath::acos(-k / amp));
        // the two roots, as turns past the end in the outward sense, the first one
        let first = [phi + delta, phi - delta]
            .map(|s| ((s - angle) * out).rem_euclid(tau))
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        if !(first.is_finite() && first < room) {
            return None;
        }
        run = run.max(first);
    }
    (run < room).then_some(run)
}

/// The least and greatest signed distance out from the axis (along `x0`, the section
/// plane's direction away from the axis at the edge's start, `w` the edge's start from the
/// axis's centre) over the turned round `r`'s section: over its corners (the edge's point
/// and the feet) and, on each of its arcs (a circular round's, and a wall's on a sphere or
/// torus), the arc's points nearest and farthest from the axis where they lie within the
/// short arc between its ends.
fn section_reach(r: &Round, w: Vec3, x0: Vec3) -> [f64; 2] {
    let edge = Vec3::new(0.0, 0.0, 0.0);
    let [fa, fb] = r.feet;
    let x = |c: Vec3| (w + c).dot(x0);
    let mut lo = x(edge).min(x(fa)).min(x(fb));
    let mut hi = x(edge).max(x(fa)).max(x(fb));
    let mut arc = |c: Vec3, rad: f64, from: Vec3, to: Vec3| {
        let (u, v) = (from - c, to - c);
        let normal = u.cross(v);
        for d in [x0, -x0] {
            if u.cross(d).dot(normal) > 0.0 && d.cross(v).dot(normal) > 0.0 {
                let e = x(c + d * rad);
                lo = lo.min(e);
                hi = hi.max(e);
            }
        }
    };
    if let Some((c, rad)) = r.circle {
        arc(c, rad, fa, fb);
    }
    for wl in r.walls.iter().flatten() {
        arc(
            wl.centre,
            wl.radius,
            edge,
            r.feet.get(wl.k).copied().unwrap_or(edge),
        );
    }
    [lo, hi]
}

/// A face of `body` a turned round's region cut (`changes`) that it has no business with:
/// not one of the edge's faces, a face across a face the round is off (where the region runs
/// on to), a face a rail leaves onto (the crease it is cut at), a wall of an opening the rail
/// of a whole turn runs over ([`openings`]), or a face at one of the edge's ends. Its region turns through the material about
/// the axis, so it may reach another feature there (a second hole, a boss), whose faces the
/// trim does not certify.
fn strayed(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    walls: &[FillWall],
    changes: &Changes,
) -> Option<FaceId> {
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let mut ok: Vec<FaceId> = r.faces.to_vec();
    for (k, f) in r.faces.iter().enumerate() {
        if !r.off.get(k).copied().unwrap_or(false) {
            continue;
        }
        if let Some(face) = body.face(*f) {
            for u in face.uses() {
                ok.extend(faces_of(u.record().edge));
            }
        }
    }
    for v in r.ends {
        if let Some(x) = body.vertex(v) {
            for e in x.edges() {
                ok.extend(faces_of(e.id()));
            }
        }
    }
    // the faces a rail leaves onto: the creases the round runs on to and is cut at
    ok.extend(plan.overflows().iter().filter_map(|o| match o {
        Overflow::Leaves { chain, leave, .. } if *chain == r.chain => Some(leave.onto),
        _ => None,
    }));
    ok.extend(openings(body, plan, r));
    // the walls a concave round is kept behind, its region added up against them
    ok.extend(walls.iter().map(|w| w.face));
    let f = &changes.faces;
    f.replaced
        .iter()
        .map(|(id, _)| *id)
        .chain(f.split.iter().map(|s| s.from))
        .chain(f.removed.iter().copied())
        .find(|id| body.face(*id).is_some() && !ok.contains(id))
}

/// The walls of the openings a rail of the whole circle `r` runs over (row `PF676`): the
/// faces across the loop it leaves its face through, where that is another loop than the
/// rounded edge's. Such a rail comes back onto its face through the same loop, and the plan
/// names only the face it left onto: an opening of several walls (two holes that overlap) is
/// left over one and come back to from another, and the round is cut at each.
fn openings(body: &Brep, plan: &Plan, r: &Round) -> Vec<FaceId> {
    if !r.turned.is_some_and(|t| t.whole) {
        return Vec::new();
    }
    let mut out = Vec::new();
    for o in plan.overflows() {
        let Overflow::Leaves { chain, leave, .. } = o else {
            continue;
        };
        let Some(face) = r.faces.get(leave.rail).filter(|_| *chain == r.chain) else {
            continue;
        };
        let Some(face) = body.face(*face) else {
            continue;
        };
        for l in face.loops() {
            let has = |e: EdgeId| l.uses().any(|u| u.record().edge == e);
            if !has(leave.edge) || has(r.edge) {
                continue;
            }
            for u in l.uses() {
                if let Some(x) = body.edge(u.record().edge) {
                    out.extend(x.fins().map(|f| f.face));
                }
            }
        }
    }
    out
}

/// A face of `body` a run-on region (one cut past an end face `pasts`, [`line_cap`]) changed
/// that is none of: the edge's faces, a face at one of the edge's ends, the end face run
/// through, or a face across one of its edges, nor a face a rail of `r`'s chain leaves onto
/// (the crease it is cut at, as [`strayed`] allows) or one across that face's edges (the
/// rest of the crease the region cuts along the edge), nor a face the round is wider than
/// (an [`Overflow::Off`] of its chain) or one across that face's edges (row `PF2007`). The
/// run-on carries the round on through the end face to the creases beyond it, the pin's
/// crease trim; a face farther off is another feature the prism reached, which the trim does
/// not take.
fn ran_past(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    pasts: &[Option<FaceId>; 2],
    changes: &Changes,
) -> Option<FaceId> {
    if pasts.iter().all(Option::is_none) {
        return None;
    }
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let mut ok: Vec<FaceId> = r.faces.to_vec();
    for v in r.ends {
        if let Some(x) = body.vertex(v) {
            for e in x.edges() {
                ok.extend(faces_of(e.id()));
            }
        }
    }
    let onto = plan.overflows().iter().filter_map(|o| match o {
        Overflow::Leaves { chain, leave, .. } if *chain == r.chain => Some(leave.onto),
        _ => None,
    });
    // a face the chain's round is wider than (an `Off`): the region runs on across its edges
    // to the creases beyond, as along the edge (row `PF2007`: a front top round over a
    // groove behind the front, run on through the plate's corner cylinders)
    // perf: those cases cost 1.1x to 3.5x the pin's op, all in the region's Boolean, SD196
    let off = plan.overflows().iter().filter_map(|o| match o {
        Overflow::Off { chain, face, .. } if *chain == r.chain => Some(*face),
        _ => None,
    });
    for g in pasts.iter().flatten().copied().chain(onto).chain(off) {
        ok.push(g);
        if let Some(face) = body.face(g) {
            for u in face.uses() {
                ok.extend(faces_of(u.record().edge));
            }
        }
    }
    let f = &changes.faces;
    f.replaced
        .iter()
        .map(|(id, _)| *id)
        .chain(f.split.iter().map(|s| s.from))
        .chain(f.removed.iter().copied())
        .find(|id| body.face(*id).is_some() && !ok.contains(id))
}

/// Whether every edge at `v` other than `rounded` is convex, or smooth with neither face
/// bending out past the other's tangent plane ([`bulges_not`]): the body lies behind the end
/// face there either way (row `PF1854`, #10843: a plate's side wall running on smoothly into
/// its corner's cylinder, the cylinder the end face of a round of the side's top edge).
fn convex_edges_at(
    body: &Brep,
    v: VertexId,
    r: &Round,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let size = r.feet[0].length().max(r.feet[1].length());
    let Some(x) = body.vertex(v) else {
        return Ok(false);
    };
    let mut es: Vec<EdgeId> = x.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    for e in es.into_iter().filter(|e| *e != r.edge) {
        budget.charge(1)?;
        match crate::plan::character(body, e, size, budget, cx.stop) {
            Ok(crate::plan::Character::Sharp(Bend::Convex)) => {}
            Ok(crate::plan::Character::Smooth) if bulges_not(body, e, size, budget, cx)? => {}
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            // a concave edge, a smooth one bending outward, or one with no bend
            Ok(_) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether the turned round `r`'s run-on past its end face `g` at `v` (a vertex of four edges,
/// [`turned_short_face`]) keeps clear of the body beyond, though not every edge at `v` is
/// convex (row PF2306): the faces at `v` are the round's two, `g` and one more, `s`, a plane
/// continuing one of the round's planar supports (the plate's top past the boss's underside)
/// across a convex edge with `g`. The section lies on its support's side of that plane, so
/// the run-on, kept on the round's side of `g`, meets the body only where the round's own
/// faces bound it; the faces the Boolean changes are checked after it ([`ran_past`]).
fn turned_short_run_on(
    body: &Brep,
    r: &Round,
    v: VertexId,
    g: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    if r.turned.is_none() {
        return Ok(false);
    }
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let ours = faces_of(r.edge);
    let Some(x) = body.vertex(v) else {
        return Ok(false);
    };
    let mut es: Vec<EdgeId> = x.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    if es.len() != 4 {
        return Ok(false);
    }
    let mut rest: Vec<FaceId> = es
        .iter()
        .flat_map(|e| faces_of(*e))
        .filter(|f| *f != g && !ours.contains(f))
        .collect();
    rest.sort_unstable();
    rest.dedup();
    let [s] = rest.as_slice() else {
        return Ok(false);
    };
    let normal = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some(Vec3::from(p.frame().z())),
        _ => None,
    };
    let Some(ns) = normal(*s) else {
        return Ok(false);
    };
    if !ours
        .iter()
        .filter_map(|f| normal(*f))
        .any(|n| n.cross(ns).length() <= 1e-9)
    {
        return Ok(false);
    }
    let size = r.feet[0].length().max(r.feet[1].length());
    for e in es {
        let fs = faces_of(e);
        if !(fs.contains(s) && fs.contains(&g)) {
            continue;
        }
        budget.charge(1)?;
        return match crate::plan::character(body, e, size, budget, cx.stop) {
            Ok(crate::plan::Character::Sharp(Bend::Convex)) => Ok(true),
            Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => Err(InsertError::Stopped),
            Ok(_) | Err(_) => Ok(false),
        };
    }
    Ok(false)
}

/// Whether, at the middle of the smooth edge `e`, neither face bends out of the material
/// going away from the edge into it: each face's normal curvature across the edge, about its
/// outward normal, is no more than [`SMOOTH`] over `size` (a plane none, a convex cylinder's
/// negative). Then the faces lie on the material's side of their shared tangent plane near
/// the edge, as two faces across a convex edge do. A seam of one face, or an edge not read,
/// is not one.
fn bulges_not(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(EdgeShape::Curve { interval, .. }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(false);
    };
    let rd = match read(body, e, interval.mid(), budget, cx.stop) {
        Ok(rd) => rd,
        Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(false),
    };
    for k in 0..2 {
        let (Some(f), Some(uv), Some(n), Some(into)) = (
            rd.faces.get(k).and_then(|f| body.face(*f)),
            rd.uv.get(k),
            rd.n.get(k),
            rd.into.get(k),
        ) else {
            return Ok(false);
        };
        let s = f.surface();
        let (Some(sn), Some(bend)) = (
            s.normal(*uv, [Approach::Above; 2]),
            s.normal_curvature(*uv, [Approach::Above; 2], *into),
        ) else {
            return Ok(false);
        };
        // the read's normal points out of the material where the material is behind it
        let out = if f.shell(scx_brep::FaceSide::Front).region().is_solid() {
            -*n
        } else {
            *n
        };
        let along = if sn.as_vec().dot(out) < 0.0 {
            -bend.along
        } else {
            bend.along
        };
        if along * size > SMOOTH {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the turned round `r`'s ball is off each of its faces (in the order of `feet`),
/// decided before its end cuts: off a face the plan names ([`off_face`]), and where the plan
/// names one face of a chain off its face from the start (the trace stops at the first foot
/// off, [`crate::TraceError::StartsOutside`]), the other judged by the pin's judge of a ball
/// off its face, at every section between the edge's ends ([`crate::fit::wholly_off_face`],
/// the pin's `untraced_round_leaves_its_face`, #18506, whose rail classification takes each
/// rail alone). A quarter washer's outer top arc rounded wider than both its faces
/// (row `PF1967`): both rails off, the region turned to the end planes through the axis.
///
/// # Errors
///
/// A stop or a spent budget.
fn turned_off(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[bool; 2], InsertError> {
    let mut off = [0, 1].map(|k| off_face(body, plan, r, k));
    if off == [false; 2] || off == [true; 2] {
        return Ok(off);
    }
    let Size::Radius(size) = &ask.size else {
        return Ok(off);
    };
    let own = size.mm();
    let Some((ball, _)) = crate::insert::edge_ball(body, r.edge, own, budget, cx.stop)? else {
        return Ok(off);
    };
    let Some(blended) = body.edge(r.edge) else {
        return Ok(off);
    };
    let accuracy = crate::chain::accuracy(body, blended);
    for (k, o) in off.iter_mut().enumerate() {
        let (false, Some(face)) = (*o, r.faces.get(k)) else {
            continue;
        };
        let Some(rail) = ball.faces.iter().position(|f| f == face) else {
            continue;
        };
        *o = crate::fit::wholly_off_face(body, &ball, rail, own, accuracy, budget, cx.stop)?;
    }
    Ok(off)
}

/// Whether the plan has `r`'s chain off its `k`th face: the face the plan names off, or one
/// it runs on into smoothly at a plain join of the chain's links (row `PF1299`, #10843: the
/// plan names one face of a closed outline's walls, the first link's, and the ball is off
/// every wall it runs on into, a side's plane and a corner's cylinder alike).
fn off_face(body: &Brep, plan: &Plan, r: &Round, k: usize) -> bool {
    let Some(face) = r.faces.get(k).copied() else {
        return false;
    };
    let mut off: Vec<FaceId> = plan
        .overflows()
        .iter()
        .filter_map(|o| match o {
            Overflow::Off { chain, face: f, .. } if *chain == r.chain => Some(*f),
            _ => None,
        })
        .collect();
    let Some(links) = plan.chains().get(r.chain).map(|c| c.chain().links()) else {
        return off.contains(&face);
    };
    let link_edges: Vec<EdgeId> = links.iter().map(crate::Link::edge).collect();
    let plain = |v: VertexId| {
        plan.corner(v).map(crate::Corner::kind) == Some(CornerKind::Join(crate::JoinKind::Plain))
    };
    // each pass crosses one more join; a chain has no more joins than links
    for _ in 0..links.len() {
        if off.contains(&face) {
            return true;
        }
        let mut next = Vec::new();
        for f in &off {
            let Some(fx) = body.face(*f) else { continue };
            for u in fx.uses() {
                let x = u.record().edge;
                let Some(ex) = body.edge(x) else { continue };
                if link_edges.contains(&x) || !(plain(ex.start().id()) || plain(ex.end().id())) {
                    continue;
                }
                next.extend(ex.fins().map(|fin| fin.face).filter(|g| !off.contains(g)));
            }
        }
        if next.is_empty() {
            break;
        }
        off.extend(next);
    }
    off.contains(&face)
}

/// Where the circle about `t`'s axis through `t.centre + w` meets the plane through `at`
/// square to `n`, nearest the angle `near` (from `w`): `None` where it does not.
fn crossing(t: &Turned, w: Vec3, near: f64, at: Point3, n: Vec3) -> Option<Point3> {
    let h = w.dot(t.axis);
    let across = w - t.axis * h;
    let rho = across.length();
    let u = unit(across)?;
    let s = t.axis.cross(u);
    let (a, b) = (rho * u.dot(n), rho * s.dot(n));
    let c = (at - t.centre - t.axis * h).dot(n);
    let amp = fmath::hypot(a, b);
    if amp.is_nan() || amp <= 1e-12 {
        return None;
    }
    let ratio = c / amp;
    if ratio.abs() > 1.0 + 1e-9 {
        return None;
    }
    let phi = fmath::atan2(b, a);
    let delta = fmath::acos(ratio.clamp(-1.0, 1.0));
    let tau = std::f64::consts::TAU;
    let gap = |x: f64| {
        let d = (x - near).rem_euclid(tau);
        d.min(tau - d)
    };
    let (x, y) = (phi + delta, phi - delta);
    let best = if gap(x) <= gap(y) { x } else { y };
    Some(t.centre + t.turn(w, best))
}

/// Whether the rail of `r` through `o` (along `r.dir`) leaves its face before the vertex
/// `at`, `d` pointing from `at` back along the edge: a Leaves of the plan on `r`'s chain
/// with its point on that rail, on the edge's side of `at`.
fn left(plan: &Plan, r: &Round, k: usize, o: Point3, at: Point3, d: Vec3, tol: f64) -> bool {
    let face = r.faces.get(k).copied();
    plan.overflows().iter().any(|ov| match ov {
        Overflow::Off { chain, face: f, .. } if *chain == r.chain => face == Some(*f),
        Overflow::Leaves { chain, leave, .. } if *chain == r.chain => {
            let w = leave.point - o;
            let (_, rd) = r.rail(k);
            let u = unit(rd).unwrap_or(r.dir);
            let off = w - u * w.dot(u);
            off.dot(off).sqrt() <= tol + leave.bound && (leave.point - at).dot(d) > tol
        }
        _ => false,
    })
}

/// Whether the rail `k` of the turned round `r` leaves its face past its end at `angle` (0
/// or the sweep) and before it reaches `q`, its crossing with the end plane: a Leaves of the
/// plan on `r`'s chain with its point on the rail's circle, turned from the end away from the
/// edge by less than `q` is, across an edge the plan does not blend.
fn leaves_past(
    plan: &Plan,
    r: &Round,
    t: &Turned,
    k: usize,
    (angle, q): (f64, Point3),
    tol: f64,
) -> bool {
    let Some(foot) = r.feet.get(k).copied() else {
        return false;
    };
    let w = r.start - t.centre + foot;
    let h = w.dot(t.axis);
    let across = w - t.axis * h;
    let rho = across.length();
    let Some(u) = unit(across) else {
        return false;
    };
    let s = t.axis.cross(u);
    // past the end: on past the sweep at the end, back past 0 at the start
    let out = if angle > 0.0 { 1.0 } else { -1.0 };
    let tau = std::f64::consts::TAU;
    // the turn of `p` past the end, in (-pi, pi], and its distance off the rail's circle
    let past = |p: Point3| {
        let x = p - t.centre;
        let z = x.dot(t.axis) - h;
        let flat = x - t.axis * x.dot(t.axis);
        let off = fmath::hypot(flat.length() - rho, z);
        let a = fmath::atan2(flat.dot(s), flat.dot(u));
        let d = (out * (a - angle)).rem_euclid(tau);
        (if d > std::f64::consts::PI { d - tau } else { d }, off)
    };
    let (to_q, _) = past(q);
    if to_q <= 0.0 {
        return false;
    }
    plan.overflows().iter().any(|o| match o {
        Overflow::Leaves { chain, leave, .. } if *chain == r.chain => {
            // a rail run on across an edge the plan also blends cuts into that edge's own
            // blend (the pin's one feature at #19967's 1.2: `TooLarge`, bands overlapping)
            let blended = plan
                .chains()
                .iter()
                .any(|c| c.chain().links().iter().any(|l| l.edge() == leave.edge));
            let (a, off) = past(leave.point);
            !blended && off <= tol + leave.bound && a > 0.0 && a < to_q
        }
        _ => false,
    })
}

/// Whether `q` lies within `tol` of the segment `a`-`b`.
fn near_segment(q: Point3, a: Point3, b: Point3, tol: f64) -> bool {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let t = if len2 > 0.0 {
        ((q - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let off = q - (a + ab * t);
    off.dot(off) <= tol * tol
}

/// The mitre plane of `r` and `o` at `v`, certified: `o`'s section is `r`'s mirrored in it.
fn mitre(r: &Round, o: &Round, v: VertexId, at: Point3, tol: f64) -> Check<Cut> {
    // a round on a wall is not mirrored: the walls' circles are not compared
    if r.walled() || o.walled() {
        return Err(RollWhy::NotMirror { vertex: v });
    }
    let (d1, rf, rc) = at_end(r, v);
    let (d2, of, oc) = at_end(o, v);
    let Some(m) = unit(d1 - d2) else {
        return Err(RollWhy::NotMirror { vertex: v });
    };
    // a turned round's region ends on the plane through its axis at `v` only: the plane
    // square to its edge there
    for (x, d) in [(r, d1), (o, d2)] {
        if x.turned.is_some() && m.cross(d).length() > 1e-9 {
            return Err(RollWhy::NotMirror { vertex: v });
        }
    }
    let mirror = |x: Vec3| x - m * (2.0 * x.dot(m));
    let near = |a: Vec3, b: Vec3| (a - b).length() <= tol;
    let [fa, fb] = rf.map(mirror);
    let [ga, gb] = of;
    let feet = (near(fa, ga) && near(fb, gb)) || (near(fa, gb) && near(fb, ga));
    let circles = match (rc, oc) {
        (Some((c1, r1)), Some((c2, r2))) => near(mirror(c1), c2) && (r1 - r2).abs() <= tol,
        (None, None) => true,
        _ => false,
    };
    if !(feet && circles) {
        return Err(RollWhy::NotMirror { vertex: v });
    }
    Ok(Cut {
        at,
        normal: m,
        past: None,
        cliff: None,
        on: None,
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
    })
}

/// Whether every two rounds' regions are proved apart ([`apart`]), their end cuts `ends`:
/// the Booleans then take each away on its own, in any order.
fn all_apart(
    rounds: &[Round],
    ends: &[[Option<Cut>; 2]],
    gap: f64,
    budget: &mut Budget,
) -> Result<bool, InsertError> {
    let mut seen: Vec<(&Round, [Cut; 2])> = Vec::with_capacity(rounds.len());
    for (r, cuts) in rounds.iter().zip(ends) {
        let [Some(c0), Some(c1)] = *cuts else {
            return Ok(false);
        };
        for (o, theirs) in &seen {
            budget.charge(1)?;
            if !apart((r, &[c0, c1]), (o, theirs), gap) {
                return Ok(false);
            }
        }
        seen.push((r, [c0, c1]));
    }
    Ok(true)
}

/// Whether the regions of two straight rounds, each between its end cuts, are proved apart:
/// - the two are cut by one plane, each kept on its own side (the mitre where they meet, or
///   one planar end face both end on from either side, [`back_to_back`], row `PF989`), so
///   they share a face there and nothing else; or
/// - a plane lies between them, with more than `gap` left. A region lies in the prism on its
///   section's triangle (the edge and its two feet, the round bulging towards the edge) cut
///   at both ends, run-ons past the body among them, so in the hull of that prism's six
///   corners ([`region`] refuses cuts that cross inside it). The normals of both prisms'
///   sides and ends are tried, the corners' heights bounded by intervals.
///
/// A turned round is not read: its region may pass a plane through its axis again.
fn apart((r, rc): (&Round, &[Cut; 2]), (o, oc): (&Round, &[Cut; 2]), gap: f64) -> bool {
    if r.turned.is_some() || o.turned.is_some() || r.walled() || o.walled() {
        return false;
    }
    if rc.iter().any(|a| {
        oc.iter()
            .any(|b| (a.at == b.at && a.normal == -b.normal) || back_to_back(a, b, gap))
    }) {
        return true;
    }
    // a turn whose rounds do not mirror: the gap is split by one plane, and outside it each
    // round is on the other's wall's far side ([`uneven`])
    let with = |c: &[Cut; 2], e: EdgeId| c.iter().any(|c| c.gap.is_some_and(|g| g.with == e));
    if with(rc, o.edge) && with(oc, r.edge) {
        return true;
    }
    // two circular rounds of unequal radii at a turn: each cut on the other's wall, their
    // common part taken once ([`crossed`])
    let crossing =
        |c: &[Cut; 2], e: EdgeId| c.iter().any(|c| c.crossing.is_some_and(|x| x.with == e));
    if crossing(rc, o.edge) && crossing(oc, r.edge) {
        return true;
    }
    // two rounds at a convex turn, each cut on the other's wall ([`TurnWalls::wall_cut`]):
    // neither region takes anything of the body past the other's wall, so the two are taken
    // away in either order
    let on_wall = |c: &[Cut; 2], e: EdgeId| c.iter().any(|c| c.wall == Some(e));
    if on_wall(rc, o.edge) && on_wall(oc, r.edge) {
        return true;
    }
    let sides = |x: &Round, c: &[Cut; 2]| {
        let [a, b] = x.feet;
        [
            c[0].normal,
            c[1].normal,
            x.dir.cross(a),
            x.dir.cross(b),
            x.dir.cross(b - a),
        ]
    };
    sides(r, rc).into_iter().chain(sides(o, oc)).any(|n| {
        let Some(n) = unit(n) else {
            return false;
        };
        let (Some((r0, r1)), Some((o0, o1))) = (heights(r, rc, n), heights(o, oc, n)) else {
            return false;
        };
        r0 - o1 > gap || o0 - r1 > gap
    })
}

/// Bounds on the heights along `n` of the prism on `r`'s section triangle between `cuts`.
fn heights(r: &Round, cuts: &[Cut; 2], n: Vec3) -> Option<(f64, f64)> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let (start, dir, up) = (iv(r.start.to_vec()), iv(r.dir), iv(n));
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for foot in [Vec3::new(0.0, 0.0, 0.0), r.feet[0], r.feet[1]] {
        let q = start + iv(foot);
        for c in cuts {
            // on along the edge from the ridge's point to the cut
            let m = iv(c.normal);
            let t = (iv(c.at.to_vec()) - q).dot(m) / dir.dot(m);
            let h = q.dot(up) + t * dir.dot(up);
            if !h.is_finite() {
                return None;
            }
            (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
            // a crossing's cut: the corner piece joined to the region runs on past the plane
            // by its reach ([`corner_piece`])
            if let Some(x) = c.crossing {
                let back = if r.dir.dot(c.normal) > 0.0 { -1.0 } else { 1.0 };
                let h = q.dot(up) + (t + Ivl::from(back * x.reach)) * dir.dot(up);
                if !h.is_finite() {
                    return None;
                }
                (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
            }
        }
    }
    for c in cuts {
        let Some(gap) = c.gap else {
            continue;
        };
        for q in gap.corners(c.at)? {
            let h = iv(q.to_vec()).dot(up);
            (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
        }
    }
    Some((lo, hi))
}

/// Two straight rounds `r` and `o` at a turn: their end sections at the common vertex, the
/// face they share and each one's wall (its other support), read once for every cut that
/// does not mirror ([`uneven`], [`crossed`], [`TurnWalls::wall_cut`]).
#[derive(Clone, Copy)]
struct TurnWalls {
    v: VertexId,
    d1: Vec3,
    d2: Vec3,
    rf: [Vec3; 2],
    of: [Vec3; 2],
    rc: Option<(Vec3, f64)>,
    oc: Option<(Vec3, f64)>,
    /// `r`'s foot on the shared face and on its wall.
    rt: Vec3,
    rw: Vec3,
    /// `o`'s foot on the shared face and on its wall.
    ot: Vec3,
    ow: Vec3,
    /// `o`'s wall plane's normal, towards `r`'s edge.
    n: Vec3,
    /// The shared face leaves each wall towards the other round's edge (each wall's foot of
    /// the shared face lies on the side of the other edge): a convex corner on the shared
    /// face. Otherwise it leaves both away from it (the face turns back at the vertex, a
    /// reflex corner).
    convex: bool,
}

/// The [`TurnWalls`] of `r` and `o`; `None` for a turned or walled round, rounds that share
/// no face or both, or feet on the shared face not both on one side of the other's wall.
fn turn_walls(r: &Round, o: &Round, tol: f64) -> Option<TurnWalls> {
    if r.turned.is_some() || o.turned.is_some() || r.walled() || o.walled() {
        return None;
    }
    let v = r.ends.into_iter().find(|v| o.ends.contains(v))?;
    let (d1, rf, rc) = at_end(r, v);
    let (d2, of, oc) = at_end(o, v);
    let mut shared = (0..2).flat_map(|i| (0..2).map(move |j| (i, j)));
    let (i, j) = shared.find(|(i, j)| r.faces.get(*i) == o.faces.get(*j))?;
    if shared.any(|(i, j)| r.faces.get(i) == o.faces.get(j)) {
        return None;
    }
    let (rt, rw) = (*rf.get(i)?, *rf.get(1 - i)?);
    let (ot, ow) = (*of.get(j)?, *of.get(1 - j)?);
    // a wall's plane, its normal to the other round's edge, and the height of the other
    // round's foot on the shared face over it
    let wall = |d: Vec3, w: Vec3, top: Vec3, other: Vec3| {
        let n = unit(d.cross(w))?;
        let n = if n.dot(other) > 0.0 { n } else { -n };
        (n.dot(other) > 1e-6).then_some((n, n.dot(top)))
    };
    let (n, h1) = wall(d2, ow, ot, d1)?;
    let (_, h2) = wall(d1, rw, rt, d2)?;
    let convex = if h1 > tol && h2 > tol {
        true
    } else if h1 < -tol && h2 < -tol {
        false
    } else {
        return None;
    };
    Some(TurnWalls {
        v,
        d1,
        d2,
        rf,
        of,
        rc,
        oc,
        rt,
        rw,
        ot,
        ow,
        n,
        convex,
    })
}

impl TurnWalls {
    /// The end of `r` at a convex turn (`at`) whose rounds do not mirror (row `PF1959`, from
    /// PR #1): `r`'s region is cut on `o`'s wall plane, keeping the material side. Both walls
    /// bound the body's convex corner at the vertex, so the body near it lies on the kept side
    /// of both: the cut takes nothing of the body from `r`'s region, it only closes the region
    /// past the body. Taking the two regions away leaves `B \ (W1 u W2)`, whatever the order:
    /// the two rounds run on to where their sheets cross and meet there in a crease, the
    /// pin's mitre (its `Turn::Mitre`), for any radii.
    fn wall_cut(&self, o: &Round, at: Point3) -> Cut {
        Cut {
            at,
            normal: self.n,
            past: None,
            cliff: None,
            on: None,
            gap: None,
            crossing: None,
            wall: Some(o.edge),
            beside: None,
            end_wall: None,
        }
    }
}

/// The end of the straight round `r` at a turn (`at`) where the round `o`'s wall leans
/// otherwise, so no plane mirrors one onto the other (row `PF837`; the pin's mitre gap, WR-644):
/// `r`'s region ends on `o`'s wall, and past it fills its part of the gap, the points in both
/// rounds' prisms, up to the plane through the crossing of the two blend surfaces.
///
/// That plane is proved to hold the crossing:
/// - two rounds of one radius whose axes meet: two equal cylinders cross in the two planes
///   through the point the axes meet at, square to the axes' plane, that halve their
///   directions. Taken is the one the axes run off from on two sides, by the two edges'
///   directions away from the vertex, so neither the edges' order nor a turn changes it;
/// - two chamfers: the plane through their crossing line and the vertex.
///
/// Taken where the two share one face that turns back at the vertex (each round's foot on it
/// lies past the other's wall), so the two prisms meet only in the gap.
fn uneven(o: &Round, at: Point3, w: &TurnWalls, tol: f64) -> Option<Cut> {
    if w.convex {
        return None;
    }
    let TurnWalls {
        v,
        d1,
        d2,
        rf,
        of,
        rc,
        oc,
        rt,
        rw,
        ot,
        ow,
        n,
        ..
    } = *w;
    // the point of the lines p + s d1 and q + t d2 (from the vertex), where they meet
    let meet = |p: Vec3, q: Vec3| {
        let x = d1.cross(d2);
        let x2 = x.dot(x);
        if x2 <= 1e-12 {
            return None;
        }
        let a = p + d1 * ((q - p).cross(d2).dot(x) / x2);
        let b = q + d2 * ((q - p).cross(d1).dot(x) / x2);
        ((a - b).length() <= tol).then_some(a)
    };
    let (m, through) = match (rc, oc) {
        (Some((c1, r1)), Some((c2, r2))) if (r1 - r2).abs() <= f64::EPSILON * r1 => {
            (unit(d1 - d2)?, meet(c1, c2)?)
        }
        (None, None) => {
            let line = d1.cross(rw - rt).cross(d2.cross(ow - ot));
            let m = unit(unit(line)?.cross(meet(rt, ot)?))?;
            (
                if m.dot(d1) > 0.0 { m } else { -m },
                Vec3::new(0.0, 0.0, 0.0),
            )
        }
        _ => return None,
    };
    if !(m.dot(d1) > 1e-6 && m.dot(d2) < -1e-6) {
        return None;
    }
    let longest = (rf.iter().chain(&of)).fold(0.0_f64, |m, f| m.max(f.length()));
    Some(Cut {
        at,
        normal: n,
        past: None,
        cliff: None,
        on: None,
        gap: Some(Gap {
            vertex: v,
            with: o.edge,
            wedge: [Vec3::new(0.0, 0.0, 0.0), ot * 2.0, ow],
            along: d2,
            at: at + through,
            normal: m,
            reach: 3.1 * longest / d1.cross(d2).length(),
        }),
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
    })
}

/// Whether `r` and `o` are circular rounds of unequal radii at their common vertex `v`.
fn unequal(r: &Round, o: &Round, v: VertexId) -> bool {
    match (at_end(r, v).2, at_end(o, v).2) {
        (Some((_, r1)), Some((_, r2))) => (r1 - r2).abs() > f64::EPSILON * r1.max(r2),
        _ => false,
    }
}

/// The end of the straight circular round `r` at a turn (`at`) where the circular round `o`
/// of another radius meets it (row `PF1438`; the pin's crease trim at an uneven rim corner:
/// the sloped basin's front rim round 4 and right rim round 3, 50.271551536 off, 13 faces). No
/// plane mirrors one section onto the other, and the pin's two sheets meet along their
/// crossing curve, with no corner patch and no mitre plane.
///
/// **The body.** With `W1`, `W2` the two regions run on past the vertex and `F1+`, `F2+` the
/// sides of the two walls (each round's support that is not the shared face) away from the
/// material, what is taken is `(W1 n F2+) u (W2 n F1+) u (W1 n W2)`:
/// - in front of the neighbour's wall each region is taken as at an [`uneven`] corner, cut on
///   that wall (the neighbour's ball lies wholly behind its wall, which it touches);
/// - behind both walls a point is taken only where it is in both regions: there each sheet is
///   trimmed by the other along their crossing curve, the higher one bounding what is left,
///   and each wall is run on to the other's sheet, as the pin extends the supports to the new
///   boundary before it sews the sheets in.
///
/// That is the [`uneven`] corner's form with the crossing left whole: there the two regions'
/// common part is split by the plane through the crossing of two equal cylinders and each
/// half joined to its own round; two cylinders of unequal radii cross in no plane, so the
/// common part ([`corner_piece`]) is joined, whole, to the first round's region. It lies in
/// both regions, so the body is the same whichever takes it.
///
/// Taken, as [`uneven`], where the two share one face that turns back at the vertex (each
/// round's foot on it lies past the other's wall), so the regions meet only at the corner.
fn crossed(r: &Round, o: &Round, at: Point3, w: &TurnWalls) -> Option<Cut> {
    if w.convex || r.taper.is_some() || o.taper.is_some() {
        return None;
    }
    let TurnWalls {
        d1, d2, rf, of, n, ..
    } = *w;
    let sin = d1.cross(d2).length();
    if sin.partial_cmp(&1e-6) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let longest = (rf.iter().chain(&of)).fold(0.0_f64, |m, f| m.max(f.length()));
    Some(Cut {
        at,
        normal: n,
        past: None,
        cliff: None,
        on: None,
        gap: None,
        crossing: Some(Crossing {
            with: o.edge,
            reach: 3.1 * longest / sin,
        }),
        wall: None,
        beside: None,
        end_wall: None,
    })
}

/// The two regions' common part at a turn of two circular rounds of unequal radii
/// ([`crossed`]): each region within its reach of the vertex either way (where the two prisms
/// may meet, [`Gap::reach`]), run on past its end there, and the two intersected.
fn corner_piece(
    (r, rb): (&Round, Crossing),
    (o, ob): (&Round, Crossing),
    at: Point3,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let past = |x: &Round, reach: f64, cx: &mut Cx<'_>, budget: &mut Budget| {
        let plane = |at: Point3, normal: Vec3| Cut {
            at,
            normal,
            past: None,
            cliff: None,
            on: None,
            gap: None,
            crossing: None,
            wall: None,
            beside: None,
            end_wall: None,
        };
        // the start cut keeps what is past it along the edge, the end cut what is before it:
        // the prism within the reach of the vertex either way
        let cuts = [
            plane(at - x.dir * reach, x.dir),
            plane(at + x.dir * reach, -x.dir),
        ];
        region(x, &cuts, budget, cx)
    };
    let a = match past(r, rb.reach, cx, budget)? {
        Ok((a, _)) => a,
        Err(why) => return Ok(Err(why)),
    };
    let b = match past(o, ob.reach, cx, budget)? {
        Ok((b, _)) => b,
        Err(why) => return Ok(Err(why)),
    };
    Ok(Ok(boolean(&a, &b, BooleanOp::Intersect, cx)
        .map_err(CreaseError::Boolean)?
        .body))
}

/// `slab` with the parts of `r`'s region past its neighbours' walls ([`Gap`]) joined to it.
fn with_gaps(
    r: &Round,
    slab: Brep,
    cuts: &[Cut; 2],
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let mut slab = slab;
    for c in cuts {
        let Some(gap) = c.gap else {
            continue;
        };
        let Some(corners) = gap.corners(c.at) else {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        };
        let rings = oriented(
            &corners,
            vec![
                vec![0, 1, 2],
                vec![3, 4, 5],
                vec![0, 1, 4, 3],
                vec![1, 2, 5, 4],
                vec![2, 0, 3, 5],
            ],
        );
        let wedge = polyhedron(&corners, &rings, cx)
            .map_err(CreaseError::Make)?
            .body;
        slab = boolean(&slab, &wedge, BooleanOp::Union, cx)
            .map_err(CreaseError::Boolean)?
            .body;
    }
    Ok(Ok(slab))
}

/// `r`'s region between `cuts` and the face of it on the round, or the check that refuses.
fn region(
    r: &Round,
    cuts: &[Cut; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    match r.taper {
        Some(Taper::Cone { grow, cone, .. }) => return cone_region(r, grow, &cone, cuts, cx),
        Some(Taper::Net { law, square, .. }) => {
            // the region is cut by each end's plane, square to the edge or not (row PF1437)
            let Some(blend) = &r.blend else {
                return Ok(Err(RollWhy::NotExact));
            };
            return crate::crease_net::net_region(
                &crate::crease_net::NetRound {
                    start: r.start,
                    dir: r.dir,
                    feet: r.feet,
                    law,
                    square,
                    blend,
                },
                [(cuts[0].at, cuts[0].normal), (cuts[1].at, cuts[1].normal)],
                budget,
                cx,
            );
        }
        None => {}
    }
    let doc = cx.doc;
    let [fa, fb] = r.feet;
    let size = fa.length().max(fb.length());
    let (Some(ua), Some(ub)) = (unit(fa), unit(fb)) else {
        return Ok(Err(RollWhy::Section));
    };
    // a wall's arc lies within its sagitta of its chord, the foot: that far out along either
    // side of the parallelogram ([`bulge`])
    let Some(bulge) = bulge(r) else {
        return Ok(Err(RollWhy::Section));
    };
    // a parallelogram about the section, a little wider: the slab's lines along the edge
    let eps = 0.05 * size + bulge;
    let (sa, sb) = (fa.length(), fb.length());
    let quad = [
        ua * -eps + ub * -eps,
        ua * (sa + eps) + ub * -eps,
        ua * (sa + eps) + ub * (sb + eps),
        ua * -eps + ub * (sb + eps),
    ];
    let mut corners = Vec::with_capacity(8);
    let mut ts = [[0.0_f64; 2]; 4];
    for (j, q) in quad.iter().enumerate() {
        let base = r.start + *q;
        for (k, c) in cuts.iter().enumerate() {
            let den = r.dir.dot(c.normal);
            let t = (c.at - base).dot(c.normal) / den;
            if !(den.abs() > 1e-9 && t.is_finite()) {
                return Ok(Err(RollWhy::Short { edge: r.edge }));
            }
            if let Some(slot) = ts.get_mut(j).and_then(|x| x.get_mut(k)) {
                *slot = t;
            }
        }
    }
    // the start cut keeps what is past it along the edge, the end cut what is before it.
    // Where the two cross within the parallelogram (row `PF1151`: an edge shorter than its
    // round, whose end mitre meets its start face inside the section, the neighbour's round
    // taking the rest), the slab is the part where the end is past the start
    let clear = ts
        .iter()
        .all(|t| (t[1] - t[0]).partial_cmp(&eps) == Some(std::cmp::Ordering::Greater));
    let rings = if clear {
        for k in 0..2 {
            for (q, t) in quad.iter().zip(&ts) {
                corners.push(r.start + *q + r.dir * t.get(k).copied().unwrap_or(0.0));
            }
        }
        oriented(
            &corners,
            vec![
                vec![0, 1, 2, 3],
                vec![4, 5, 6, 7],
                vec![0, 1, 5, 4],
                vec![1, 2, 6, 5],
                vec![2, 3, 7, 6],
                vec![3, 0, 4, 7],
            ],
        )
    } else {
        match crossed_slab(r, &quad, &ts, doc.resolution().zone().mm()) {
            Some((c, rings)) => {
                corners = c;
                rings
            }
            None => return Ok(Err(RollWhy::Short { edge: r.edge })),
        }
    };
    let slab = polyhedron(&corners, &rings, cx)
        .map_err(CreaseError::Make)?
        .body;
    let slab = match with_gaps(r, slab, cuts, cx)? {
        Ok(slab) => slab,
        Err(why) => return Ok(Err(why)),
    };
    // the section in the frame at the edge's start, x along the first foot
    let Some(frame) = Frame::new(r.start, r.dir, ua) else {
        return Ok(Err(RollWhy::Section));
    };
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let local = |w: Vec3| Point2::new(w.dot(x), w.dot(y));
    let (p, a, b) = (Point2::ORIGIN, local(fa), local(fb));
    let mid = match r.circle {
        Some((c, _)) => {
            let c2 = local(c);
            let (u, w) = (a - c2, b - c2);
            let turn = u.x * w.y - u.y * w.x;
            let sense = if turn > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, a, b, sense)
        }
        None => Segment::line(a, b),
    };
    // each side from the edge to a foot: a line on a plane, the short arc on a wall
    let side = |k: usize, from: Point2, to: Point2| match r.walls.get(k).copied().flatten() {
        Some(w) => {
            let c2 = local(w.centre);
            let (u, v) = (from - c2, to - c2);
            let sense = if u.x * v.y - u.y * v.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, from, to, sense)
        }
        None => Segment::line(from, to),
    };
    let segs = vec![side(0, p, a), mid, side(1, b, p)];
    let reg =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| CreaseError::Make(e.into()))?;
    let (lo, hi) = ts
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
            (lo.min(t[0].min(t[1])), hi.max(t[0].max(t[1])))
        });
    // a gap's part is within its reach of the vertex, along this edge too
    let gaps = cuts.iter().filter_map(|c| c.gap.map(|g| g.reach));
    let pad = 1.0 + gaps.fold(size, f64::max);
    let span = Span::new(Length::from_mm(lo - pad), Length::from_mm(hi + pad));
    let prism = extrude(&reg, &frame, span, cx)
        .map_err(CreaseError::Make)?
        .body;
    let mut w = boolean(&prism, &slab, BooleanOp::Intersect, cx)
        .map_err(CreaseError::Boolean)?
        .body;
    // an end on a curved end face ([`end_wall`]): less the solid its surface bounds, or kept
    // inside it, made as long as the region along its axis
    for (c, (far, v)) in cuts.iter().zip(cuts.iter().rev().zip(r.ends)) {
        let Some(e) = c.end_wall else {
            continue;
        };
        if !e.holds(far.at, far.normal) {
            return Ok(Err(RollWhy::Crowded { vertex: v }));
        }
        let Some(b) = w.bounding_box() else {
            return Ok(Err(RollWhy::Section));
        };
        let Some(solid) = e.solid.made(&b, cx).map_err(CreaseError::Make)? else {
            return Ok(Err(RollWhy::Section));
        };
        let op = if e.inside {
            BooleanOp::Intersect
        } else {
            BooleanOp::Subtract
        };
        w = boolean(&w, &solid, op, cx)
            .map_err(CreaseError::Boolean)?
            .body;
    }
    let round = w
        .faces()
        .find(|f| on_round(r, f.surface(), doc.resolution().approx().mm()));
    let Some(round) = round else {
        return Err(CreaseError::NoRound);
    };
    let id = round.id();
    Ok(Ok((w, id)))
}

/// The apex of `c`, the unit axis from it along the nappe that holds `c`'s circle, and the
/// radius's growth per unit length along that axis.
pub(crate) fn apex_axis(c: &scx_surface::Cone) -> Option<(Point3, Vec3, f64)> {
    let k = c.slope();
    if !(k.is_finite() && k != 0.0) {
        return None;
    }
    let va = -c.radius().mm() / k;
    let apex = c.point(Point2::new(0.0, va));
    let v1 = va + k.signum();
    let on_axis = c.point(Point2::new(0.0, v1)) + (c.point(Point2::new(0.5, v1)) - Point3::ORIGIN);
    let mid = Point3::ORIGIN + (on_axis - Point3::ORIGIN) * 0.5;
    Some((apex, unit(mid - apex)?, k.abs()))
}

/// A linear law's round's region (row `PF1092`, [`Taper`]): in each section square to the
/// edge, the triangle of a point just outside the corner (back off both supports by a
/// twentieth of the section's size, as [`region`]'s slab) and the two points where the
/// chord through the feet meets the sides continued past the corner, less the round's cone;
/// cut at both ends. The section scales about the apex along the edge, so each side of the
/// triangle sweeps a plane. The chord's plane crosses the cone along the two rails; the
/// sides stand off the supports, clear of the cone (it touches each support along its rail
/// from the corner's side), so the Boolean meets no tangency. What the triangle has off the
/// supports lies outside the corner, where the body has nothing for the region to take.
fn cone_region(
    r: &Round,
    grow: f64,
    cone: &scx_surface::Cone,
    cuts: &[Cut; 2],
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let doc = cx.doc;
    let [fa, fb] = r.feet;
    let (sa, sb) = (fa.length(), fb.length());
    let (Some(ua), Some(ub)) = (unit(fa), unit(fb)) else {
        return Ok(Err(RollWhy::Section));
    };
    if !(sa > 0.0 && sb > 0.0) {
        return Ok(Err(RollWhy::Section));
    }
    let Some((apex, w, k)) = apex_axis(cone) else {
        return Ok(Err(RollWhy::NotExact));
    };
    // the corner point stays on the apex's far side along the cone's axis (a steep law leans
    // the axis towards the corner): within half the way there
    let base = (r.start - apex).dot(w);
    let lean = (ua + ub).dot(w);
    let mut e = 0.05 * sa.max(sb);
    if lean > 0.0 {
        e = e.min(0.5 * base / lean);
    }
    if e.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Ok(Err(RollWhy::Section));
    }
    let tri = [
        (ua + ub) * -e,
        ua * (sa * (1.0 + e / sb)) - ub * e,
        ub * (sb * (1.0 + e / sa)) - ua * e,
    ];
    // each corner's line along the edge, from the start, and where each end plane cuts it
    let mut corners = Vec::with_capacity(6);
    for c in cuts {
        for w in tri {
            let (o, d) = (r.start + w, r.dir + w * grow);
            let den = d.dot(c.normal);
            let x = (c.at - o).dot(c.normal) / den;
            if !(den.abs() > 1e-9 && x.is_finite() && r.scale(x) > 0.0) {
                return Ok(Err(RollWhy::Short { edge: r.edge }));
            }
            corners.push(o + d * x);
        }
    }
    // the start cut keeps what is past it along the edge, the end cut what is before it
    for j in 0..3 {
        let (Some(p0), Some(p1)) = (corners.get(j), corners.get(j + 3)) else {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        };
        if (*p1 - *p0).dot(r.dir).partial_cmp(&e) != Some(std::cmp::Ordering::Greater) {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        }
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
    );
    let slab = polyhedron(&corners, &rings, cx)
        .map_err(CreaseError::Make)?
        .body;
    // the cone, solid, between two planes square to its axis on either side of the slab
    let (lo, hi) = corners
        .iter()
        .map(|p| (*p - apex).dot(w))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
            (lo.min(h), hi.max(h))
        });
    if !(lo > 0.0 && hi.is_finite()) {
        return Ok(Err(RollWhy::Section));
    }
    let (h0, h1) = (0.5 * lo, 2.0 * hi - 0.5 * lo);
    let across = if w.dot(r.dir).abs() < 0.9 { r.dir } else { ua };
    let Some(x) = unit(across - w * across.dot(w)) else {
        return Ok(Err(RollWhy::Section));
    };
    let Some(frame) = Frame::new(apex, x.cross(w), x) else {
        return Ok(Err(RollWhy::Section));
    };
    let (p0, p1) = (Point2::new(0.0, h0), Point2::new(0.0, h1));
    let (q0, q1) = (Point2::new(h0 * k, h0), Point2::new(h1 * k, h1));
    let segs = vec![
        Segment::line(p0, q0),
        Segment::line(q0, q1),
        Segment::line(q1, p1),
        Segment::line(p1, p0),
    ];
    let reg =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| CreaseError::Make(e.into()))?;
    let solid = revolve(&reg, &frame, Turn::Full, cx)
        .map_err(CreaseError::Make)?
        .body;
    let w_body = boolean(&slab, &solid, BooleanOp::Subtract, cx)
        .map_err(CreaseError::Boolean)?
        .body;
    let round = w_body
        .faces()
        .find(|f| on_round(r, f.surface(), doc.resolution().approx().mm()));
    let Some(round) = round else {
        return Err(CreaseError::NoRound);
    };
    let id = round.id();
    Ok(Ok((w_body, id)))
}

/// [`region`]'s slab where its two cuts cross within the parallelogram `quad` (offsets
/// from `r.start`, `ts` each corner's parameters along the edge on the start and end cuts,
/// row `PF1151`): the parallelogram clipped to where the end is past the start, a prism
/// between the cuts whose two caps share the crossing line. Its corners and rings, or `None`
/// when no part of it is more than `tol` long along the edge.
fn crossed_slab(
    r: &Round,
    quad: &[Vec3; 4],
    ts: &[[f64; 2]; 4],
    tol: f64,
) -> Option<(Vec<Point3>, Vec<Vec<usize>>)> {
    // the clipped polygon: each corner's offset and parameters on the two cuts (`t` is
    // affine over the plane of the parallelogram, so the crossing is where it changes sign)
    let mut poly: Vec<(Vec3, [f64; 2])> = Vec::with_capacity(6);
    let next = quad.iter().zip(ts).cycle().skip(1);
    for ((q, t), (qn, tn)) in quad.iter().zip(ts).zip(next) {
        let (d, dn) = (t[1] - t[0], tn[1] - tn[0]);
        if d >= 0.0 {
            poly.push((*q, *t));
        }
        if (d > 0.0 && dn < 0.0) || (d < 0.0 && dn > 0.0) {
            let s = d / (d - dn);
            let at = |a: f64, b: f64| a + (b - a) * s;
            let tm = 0.5 * (at(t[0], tn[0]) + at(t[1], tn[1]));
            poly.push((*q + (*qn - *q) * s, [tm, tm]));
        }
    }
    // a crossing within `tol` of a corner is that corner
    let mut kept: Vec<(Vec3, [f64; 2])> = Vec::with_capacity(poly.len());
    for v in poly {
        if kept.last().is_none_or(|l| (l.0 - v.0).length() > tol) {
            kept.push(v);
        }
    }
    if kept.len() > 1
        && let (Some(f), Some(l)) = (kept.first(), kept.last())
        && (f.0 - l.0).length() <= tol
    {
        kept.pop();
    }
    let longest = kept.iter().map(|v| v.1[1] - v.1[0]).fold(0.0_f64, f64::max);
    if kept.len() < 3 || longest.partial_cmp(&tol) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    // each corner on the start cut and on the end cut, one point where the two meet
    let mut corners = Vec::with_capacity(2 * kept.len());
    let mut ends: Vec<[usize; 2]> = Vec::with_capacity(kept.len());
    for (q, [t0, t1]) in &kept {
        let lo = corners.len();
        if t1 - t0 > tol {
            corners.push(r.start + *q + r.dir * *t0);
            corners.push(r.start + *q + r.dir * *t1);
            ends.push([lo, lo + 1]);
        } else {
            corners.push(r.start + *q + r.dir * (0.5 * (t0 + t1)));
            ends.push([lo, lo]);
        }
    }
    let mut rings = vec![
        ends.iter().map(|e| e[0]).collect::<Vec<_>>(),
        ends.iter().map(|e| e[1]).collect::<Vec<_>>(),
    ];
    for (e, en) in ends.iter().zip(ends.iter().cycle().skip(1)) {
        let mut side: Vec<usize> = Vec::with_capacity(4);
        for i in [e[0], en[0], en[1], e[1]] {
            if side.last() != Some(&i) && side.first() != Some(&i) {
                side.push(i);
            }
        }
        if side.len() >= 3 {
            rings.push(side);
        }
    }
    let rings = oriented(&corners, rings);
    Some((corners, rings))
}

/// `w` less what lies on the far side of the plane through `foot` square to the unit `n`
/// (kept: the side `n` points to), by a box of half-width `big` about `foot` (`e1` square to
/// `n`).
fn keep_side(
    w: &Brep,
    foot: Point3,
    n: Vec3,
    e1: Vec3,
    big: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, CreaseError> {
    let e2 = n.cross(e1);
    let mut corners = Vec::with_capacity(8);
    for lift in [0.0, big] {
        for (s1, s2) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            corners.push(foot + e1 * (s1 * big) + e2 * (s2 * big) + n * lift);
        }
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2, 3],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ],
    );
    let half = polyhedron(&corners, &rings, cx)
        .map_err(CreaseError::Make)?
        .body;
    Ok(boolean(w, &half, BooleanOp::Intersect, cx)
        .map_err(CreaseError::Boolean)?
        .body)
}

/// A planar wall a concave turned round's rail runs past ([`fill_walls`]): a point on it, its
/// outward unit normal, and its face.
#[derive(Clone, Copy, Debug)]
struct FillWall {
    at: Point3,
    normal: Vec3,
    face: FaceId,
}

/// The walls that trim a concave turned round whose rail runs off its face (row PF2225, the
/// pin's `concave_blend_walls_past`, #28050): on each of the round's faces that is a plane
/// square to the axis, every other face across one of its edges whose plane the rail's circle
/// reaches past. Each such wall is a plane square to the face, the edge's circle and the
/// other foot's circle lie wholly behind it (so the rim is convex and the round stands on
/// the face where it starts), and the round is the whole ring less what lies past the walls,
/// continued up into the void. `None` (refused as before) where a wall the rail reaches is
/// not so, or no wall is reached.
///
/// The pin decides per rail end where its trace leaves the face, and tries the trimmed
/// round first, then (on any failure) the untrimmed one; here the walls are read from the
/// face's own edges up front and the trimmed round is the only one taken (no retry).
fn fill_walls(body: &Brep, r: &Round, tol: f64) -> Option<Vec<FillWall>> {
    let t = r.turned?;
    let behind = |c: Point3, rho: f64, at: Point3, n: Vec3| {
        let along = n.dot(t.axis);
        let across = (n - t.axis * along).length();
        (c - at).dot(n) + rho * across <= -tol
    };
    // the circle about the axis through `q`: its centre and radius
    let circle = |q: Point3| {
        let c = t.centre + t.axis * (q - t.centre).dot(t.axis);
        (c, (q - c).length())
    };
    let mut walls: Vec<FillWall> = Vec::new();
    for (k, f) in r.faces.iter().enumerate() {
        let face = body.face(*f)?;
        let Surface::Plane(p) = face.surface() else {
            continue;
        };
        if Vec3::from(p.frame().z()).cross(t.axis).length() > crate::fill_past_rim::SQUARE {
            continue;
        }
        let (rail_c, rail_r) = circle(r.start + r.feet.get(k).copied()?);
        let other = r.feet.get(1 - k).copied()?;
        let (foot_c, foot_r) = circle(r.start + other);
        for u in face.uses() {
            let e = u.record().edge;
            if e == r.edge {
                continue;
            }
            for g in body.edge(e)?.fins().map(|x| x.face) {
                if g == *f || walls.iter().any(|w| w.face == g) {
                    continue;
                }
                let gf = body.face(g)?;
                let reach = match (gf.surface(), crate::runout::outward(body, g)) {
                    (Surface::Plane(q), Some(n)) => {
                        let at = q.frame().origin();
                        let past = !behind(rail_c, rail_r, at, n);
                        (past, Some((at, n)))
                    }
                    // a curved face across: the rail must stay clear of its edge (not read)
                    _ => (true, None),
                };
                let (past, plane) = reach;
                if !past {
                    continue;
                }
                let (at, n) = plane?;
                if n.dot(t.axis).abs() > crate::fill_past_rim::SQUARE
                    || !behind(t.centre, t.radius, at, n)
                    || !behind(foot_c, foot_r, at, n)
                {
                    return None;
                }
                walls.push(FillWall {
                    at,
                    normal: n,
                    face: g,
                });
            }
        }
    }
    (!walls.is_empty()).then_some(walls)
}

/// The turned round `r`'s region (module docs): its section, in the plane through the axis
/// at the edge's start, turned about the axis through the edge's sweep (a whole turn for a
/// whole circle), and kept on the near side of each end cut that is not a plane through the
/// axis (the turn ends on those).
fn turned_region(
    r: &Round,
    t: &Turned,
    cuts: &[Option<Cut>; 2],
    walls: &[FillWall],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let doc = cx.doc;
    let tol = doc.resolution().approx().mm();
    let w = r.start - t.centre;
    let Some(x0) = unit(w - t.axis * w.dot(t.axis)) else {
        return Ok(Err(RollWhy::Section));
    };
    // the region's plane: x out from the axis at the start, y along the axis
    let Some(frame) = Frame::new(t.centre, x0.cross(t.axis), x0) else {
        return Ok(Err(RollWhy::Section));
    };
    let local = |q: Vec3| Point2::new(q.dot(x0), q.dot(t.axis));
    let [fa, fb] = r.feet;
    let (p, a, b) = (local(w), local(w + fa), local(w + fb));
    let mid = match r.circle {
        Some((c, _)) => {
            let c2 = local(w + c);
            let (u, v) = (a - c2, b - c2);
            let sense = if u.x * v.y - u.y * v.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, a, b, sense)
        }
        None => Segment::line(a, b),
    };
    // each side from the edge to a foot: a line on a plane, cylinder or cone, the short arc
    // on a sphere or torus
    let side = |k: usize, from: Point2, to: Point2| match r.walls.get(k).copied().flatten() {
        Some(wl) => {
            let c2 = local(w + wl.centre);
            let (u, v) = (from - c2, to - c2);
            let sense = if u.x * v.y - u.y * v.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, from, to, sense)
        }
        None => Segment::line(from, to),
    };
    let segs = vec![side(0, p, a), mid, side(1, b, p)];
    let reg =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| CreaseError::Make(e.into()))?;
    // each end run on past its vertex where its cut leaves the section straddling the end
    // face there ([`turned_cap`], [`run_past`])
    let mut ran = [0.0_f64; 2];
    if !t.whole {
        for ((k, cut), slot) in cuts.iter().enumerate().zip(&mut ran) {
            let Some(c) = cut.as_ref().filter(|c| c.past.is_some()) else {
                continue;
            };
            let end = if k == 0 { 0.0 } else { t.sweep };
            match run_past(r, t, end, c.at, c.normal, tol) {
                Some(x) => *slot = x,
                None => return Ok(Err(RollWhy::Short { edge: r.edge })),
            }
        }
    }
    // a cut along the axis whose plane would clip the region at the edge's other end too
    // (row PF2306: a boss's rim arc the long way round a plate's corner, ending on two of the
    // plate's sides) is kept to its own part: the region is turned in two parts split where
    // both cuts keep the whole section, each cut by its own end's plane, and the parts joined
    let along = |k: usize, c: &Cut| {
        let end = if k == 0 { 0.0 } else { t.sweep };
        c.normal.cross(t.turn(r.dir, end)).length() > 1e-9
    };
    let split = !t.whole
        && cuts.iter().enumerate().any(|(k, c)| {
            c.as_ref().is_some_and(|c| {
                let other = if k == 0 { t.sweep } else { 0.0 };
                along(k, c) && !section_kept(r, t, other, c.at, c.normal, tol)
            })
        });
    let (from, to) = (-ran[0], t.sweep + ran[1]);
    // the split: the middle of the longest stretch of the sweep where both cuts keep the whole
    // section ([`kept_turns`]; [`turned_cap`] proved each keeps it somewhere)
    let middle = if split {
        let mut spans = vec![(0.0, t.sweep)];
        for c in cuts.iter().flatten() {
            spans = kept_turns(r, t, c.at, c.normal, tol, spans);
        }
        let Some((a, b)) = spans
            .into_iter()
            .max_by(|x, y| (x.1 - x.0).total_cmp(&(y.1 - y.0)))
        else {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        };
        0.5 * (a + b)
    } else {
        0.5 * t.sweep
    };
    let halves: &[(Turn, &[usize])] = if t.whole {
        &[(Turn::Full, &[0, 1])]
    } else if split {
        &[
            (Turn::Partial { from, to: middle }, &[0]),
            (Turn::Partial { from: middle, to }, &[1]),
        ]
    } else {
        &[(Turn::Partial { from, to }, &[0, 1])]
    };
    // each cut along the axis: a box on its kept side, about the region
    let size = fa.length().max(fb.length());
    let big = 2.0 * (t.radius + 2.0 * size) + 1.0;
    let mut joined: Option<Brep> = None;
    for (turn, ks) in halves {
        let mut half = revolve(&reg, &frame, *turn, cx)
            .map_err(CreaseError::Make)?
            .body;
        for &k in *ks {
            let Some(c) = cuts.get(k).and_then(Option::as_ref) else {
                continue;
            };
            if !along(k, c) {
                continue;
            }
            let n = c.normal;
            let Some(e1) = unit(t.axis.cross(n)).or_else(|| unit(x0.cross(n))) else {
                return Ok(Err(RollWhy::Short { edge: r.edge }));
            };
            let foot = t.centre - n * (t.centre - c.at).dot(n);
            half = keep_side(&half, foot, n, e1, big, cx)?;
        }
        joined = Some(match joined {
            None => half,
            Some(w0) => {
                boolean(&w0, &half, BooleanOp::Union, cx)
                    .map_err(CreaseError::Boolean)?
                    .body
            }
        });
    }
    let Some(mut w_body) = joined else {
        return Err(CreaseError::NoRound);
    };
    // each wall a concave round is kept behind ([`fill_walls`]): a box on its inner side
    for wall in walls {
        let n = -wall.normal;
        let Some(e1) = unit(t.axis.cross(n)).or_else(|| unit(x0.cross(n))) else {
            return Ok(Err(RollWhy::Concave));
        };
        let foot = t.centre - n * (t.centre - wall.at).dot(n);
        w_body = keep_side(&w_body, foot, n, e1, big, cx)?;
    }
    // the round's face: the torus (or the chord's cone, plane or cylinder) through the feet
    // and the section's middle, each taken at another angle
    let middle = match r.circle {
        Some((c, rad)) => {
            let m = unit((fa + fb) * 0.5 - c).unwrap_or(fa);
            c + m * rad
        }
        None => (fa + fb) * 0.5,
    };
    let samples =
        [(fa, 0.3), (middle, 0.5), (fb, 0.7)].map(|(f, s)| t.centre + t.turn(w + f, s * t.sweep));
    let mut round = None;
    for f in w_body.faces() {
        let s = f.surface();
        let kind = matches!(
            (s, r.circle),
            (Surface::Torus(_), Some(_))
                | (
                    Surface::Cone(_) | Surface::Plane(_) | Surface::Cylinder(_),
                    None
                )
        );
        if !kind {
            continue;
        }
        let mut on = true;
        for q in samples {
            let d = s
                .invert(q, None, None, budget, cx.stop)
                .map_or(f64::INFINITY, |i| i.foot().distance);
            on &= d <= tol;
        }
        if on {
            round = Some(f.id());
            break;
        }
    }
    let Some(id) = round else {
        return Err(CreaseError::NoRound);
    };
    Ok(Ok((w_body, id)))
}

/// Whether `s` is `r`'s round: its cylinder, or its chord's plane.
fn on_round(r: &Round, s: &Surface, tol: f64) -> bool {
    let [fa, fb] = r.feet;
    if let Some(t) = r.taper {
        // a law's cone: the same apex, axis and opening (a net's region names its round)
        let (Surface::Cone(k), Taper::Cone { cone, .. }) = (s, t) else {
            return false;
        };
        return match (apex_axis(k), apex_axis(&cone)) {
            (Some((a, w, m)), Some((b, v, n))) => {
                (a - b).length() <= tol
                    && w.cross(v).length() <= 1e-9
                    && w.dot(v) > 0.0
                    && (m - n).abs() <= 1e-9 * n.max(1.0)
            }
            _ => false,
        };
    }
    match (s, r.circle) {
        (Surface::Cylinder(cy), Some((c, rad))) => {
            let axis: Vec3 = cy.frame().z().into();
            let off = cy.frame().origin() - (r.start + c);
            let across = off - r.dir * off.dot(r.dir);
            axis.cross(r.dir).length() <= 1e-9
                && across.length() <= tol
                && (cy.radius().mm() - rad).abs() <= tol
        }
        (Surface::Plane(p), None) => {
            let n: Vec3 = p.frame().z().into();
            let Some(want) = unit((fb - fa).cross(r.dir)) else {
                return false;
            };
            n.cross(want).length() <= 1e-9
                && (p.frame().origin() - (r.start + fa)).dot(want).abs() <= tol
        }
        _ => false,
    }
}

/// `rings` each turned to run counter-clockwise seen from outside the convex hull of
/// `corners`.
pub(crate) fn oriented(corners: &[Point3], rings: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    let n = corners.len().max(1) as f64;
    let centre = corners.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, c| {
        acc + (*c - Point3::ORIGIN)
    }) / n;
    rings
        .into_iter()
        .map(|mut ring| {
            let pts: Vec<Point3> = ring
                .iter()
                .filter_map(|i| corners.get(*i).copied())
                .collect();
            let mut normal = Vec3::new(0.0, 0.0, 0.0);
            let mut mid = Vec3::new(0.0, 0.0, 0.0);
            for (i, a) in pts.iter().enumerate() {
                let b = pts.get((i + 1) % pts.len()).copied().unwrap_or(*a);
                normal += (*a - Point3::ORIGIN).cross(b - Point3::ORIGIN);
                mid += *a - Point3::ORIGIN;
            }
            let mid = mid / pts.len().max(1) as f64;
            if normal.dot(mid - centre) < 0.0 {
                ring.reverse();
            }
            ring
        })
        .collect()
}

/// The composed Booleans' changes as the blend's own: region `i`'s round face (operand
/// `i + 1`, `table[i]`) is made along its edge, and so is every other face of the region
/// the result keeps (row `PF2647`): its cut at an end, on the end face carried on, is the
/// blend's cap, which the pin's history gives the blended edge too (its face log names every
/// face its End builds for the edge's fillet). The rest of each region (its edges and
/// vertices) is new, and the regions' coincidences are dropped (the blend has no other
/// operand).
pub(crate) fn own(mut c: Changes, table: &[(FaceId, EdgeId)]) -> (Changes, BTreeSet<FaceId>) {
    let map = |o: &Origin| match *o {
        Origin::Operand(op, Entity::Face(f)) => op
            .index()
            .checked_sub(1)
            .and_then(|i| table.get(i))
            .filter(|(round, _)| *round == f)
            .map_or(Origin::Free, |(_, e)| Origin::Edge(*e)),
        Origin::Operand(..) => Origin::Free,
        o => o,
    };
    let fix = |os: &Origins| Origins::new(os.iter().map(map).collect());
    let taken = |t: &mut Vec<Origin>| {
        let mut out: Vec<Origin> = t.iter().map(map).collect();
        out.sort_unstable();
        out.dedup();
        *t = out;
    };
    // a face is made along its region's edge, whichever of the region's faces it is
    let made = |o: &Origin| match *o {
        Origin::Operand(op, Entity::Face(_)) => op
            .index()
            .checked_sub(1)
            .and_then(|i| table.get(i))
            .map_or(Origin::Free, |(_, e)| Origin::Edge(*e)),
        o => map(&o),
    };
    // the faces that are pieces of a round, before the caps join them
    let rounds: BTreeSet<FaceId> = c
        .faces
        .created
        .iter()
        .filter(|(_, os)| os.iter().any(|o| matches!(map(o), Origin::Edge(_))))
        .map(|(f, _)| *f)
        .collect();
    // a round's piece keeps its round's edge alone; only the region's other faces (the caps)
    // take their region's edge
    for (f, os) in &mut c.faces.created {
        *os = if rounds.contains(f) {
            fix(os)
        } else {
            Origins::new(os.iter().map(made).collect())
        };
    }
    for (_, os) in &mut c.edges.created {
        *os = fix(os);
    }
    for (_, os) in &mut c.vertices.created {
        *os = fix(os);
    }
    for m in &mut c.faces.merged {
        taken(&mut m.taken);
    }
    for m in &mut c.edges.merged {
        taken(&mut m.taken);
    }
    for m in &mut c.vertices.merged {
        taken(&mut m.taken);
    }
    c.faces.coincident.clear();
    c.edges.coincident.clear();
    c.vertices.coincident.clear();
    (c, rounds)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;

    use super::*;

    /// A chamfer of leg 1 under the edge from `x0` to `x0 + 10` along x at `y`, its feet
    /// towards `side` in y and down, cut square at both ends.
    fn chamfer(body: &Brep, x0: f64, y: f64, side: f64) -> (Round, [Cut; 2]) {
        let at = |x: f64| Point3::new(x, y, 0.0);
        let (edge, face) = (body.edges().next().unwrap(), body.faces().next().unwrap());
        let cut = |x: f64, n: f64| Cut {
            at: at(x),
            normal: Vec3::new(n, 0.0, 0.0),
            past: None,
            cliff: None,
            on: None,
            gap: None,
            crossing: None,
            wall: None,
            beside: None,
            end_wall: None,
        };
        let r = Round {
            chain: 0,
            edge: edge.id(),
            ask: 0,
            start: at(x0),
            dir: Vec3::new(1.0, 0.0, 0.0),
            feet: [Vec3::new(0.0, side, 0.0), Vec3::new(0.0, 0.0, -1.0)],
            circle: None,
            ends: [edge.start().id(), edge.end().id()],
            faces: [face.id(); 2],
            blend: None,
            turned: None,
            walls: [None; 2],
            taper: None,
            off: [false; 2],
        };
        (r, [cut(x0, 1.0), cut(x0 + 10.0, -1.0)])
    }

    #[test]
    fn regions_that_touch_are_not_apart() {
        let doc = scx_brep::Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_make::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &mut cx)
            .unwrap()
            .body;
        let gap = doc.resolution().zone().mm();
        let one = chamfer(&body, 0.0, 0.0, 1.0);
        let is = |x0: f64, y: f64| {
            let two = chamfer(&body, x0, y, -1.0);
            let got = apart((&one.0, &one.1), (&two.0, &two.1), gap);
            assert_eq!(got, apart((&two.0, &two.1), (&one.0, &one.1), gap));
            got
        };
        // across from each other, their feet 0.5 over, on one line, and past it
        assert!(!is(0.0, 1.5));
        assert!(!is(0.0, 2.0));
        assert!(!is(0.0, 2.0 + 0.5 * gap));
        assert!(is(0.0, 2.0 + 2.0 * gap));
        // end to end
        assert!(!is(10.0, 1.5));
        assert!(is(10.0 + 2.0 * gap, 1.5));
    }
}
