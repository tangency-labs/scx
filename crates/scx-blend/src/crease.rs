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
//! behind it ([`fill_walls`]); any other stays refused. A chamfer wider than a side that then
//! bends away goes on over the bend to where its flat lands ([`landing`], issue #3223).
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
//! opens, [`RollWhy::Blocked`]), but for the chamfer or round at a hole's mouth
//! ([`crate::mouth_strip`], row PF14096).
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
//! A region that takes the whole part is refused ([`RollWhy::KeepsNothing`]); the insert
//! names the faces' fit.
//!
//! **A knife edge on a wall** (row `PF1078`, pin #15250). Where the plane and the wall leave the
//! edge together (a cusp, no wedge), a round's ball of the asked size is the trace's cusp seed
//! ([`crate::trace`]'s `in_cusp`), and a chamfer's offsets are those whose feet are its
//! distances along the faces from the edge (row `PF5657`, `crate::chamfer_section::knife_at`);
//! either is placed off the plane on the wall's axis side and outside its circle ([`walled`]);
//! `W` is then the wall's section as above.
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

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Bound;
use std::sync::Arc;

use scx_base::union_find::{join, root};
use scx_boolean::{BooleanError, BooleanOp, Fact, Incidences, NoItems, boolean, boolean_given};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, Operand, Origin, Origins,
    UvSide, VertexId,
};

use scx_curve::{Circle, Curve, CurveError, Line};
use scx_local::LocalError;
use scx_make::{MakeError, Span, Turn, extrude, polyhedron, revolve};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Place, Region, Segment};
use scx_surface::blend::{
    Blend, ExactRound, Law, LawRound, Measure, NetError, Section, SmoothOrder, Support, linear,
};
use scx_surface::{Closest, Definition, ProceduralError, Surface, pcurve_of};

pub(crate) mod ceiling;
mod clear;
mod end_piece;
mod end_reads;
mod landing;
mod lone;
mod narrow_run;
mod tip;

use crate::balance::{nested, swept};
use crate::chain::{decide_sides, read};
use crate::crease_end::{Band, EndSolid, EndWall, Foot};
use crate::flat::{Flats, Halt, line_of};
use crate::floor_section::CarriedOn;
use crate::foot::{near_edge, off_faces};
use crate::foot_on_foot::{Beside, Paced};
use crate::narrow_end::{BeyondWhy, rest_of_wall, turns_back};
use crate::opposite::pay;
use crate::outline::{DIR_TOL, arc_about, arc_covers};
use crate::overflow::past_cap;
use crate::past_wall::Meets;
use crate::region_writer::RegionError;
use crate::room::touched;
use crate::set_aside::Way;
use crate::swath::{Rim, Swath, Trace};
use crate::trace::in_cusp;
use crate::{
    Bend, BlendAsk, CornerEvent, CornerKind, CornerRoute, EndKind, InsertError, MadeCorner,
    MadeFace, Overflow, Plan, PlanError, RollWhy, Size, TurnKind, WallCause, law_at_wedge,
};

mod nets;
mod over_edge;
pub(crate) mod over_ends;
mod over_round;
mod own_seam;
mod passed;
pub(crate) mod past_plate;
mod past_rims;
pub(crate) use lone::{Lone, Under};
pub(crate) use nets::Nets;
pub(crate) use over_round::{over_round, wall_gone};
mod past_touch;
mod rings;
pub(crate) mod rising;
mod sides;
pub(crate) use over_edge::over_edge;
pub(crate) use rings::{rims_touch, rings, rings_meet};
mod square_rim;
mod tied_end;
mod walls_past;
pub(crate) use end_piece::past_its_piece;
pub(crate) use end_reads::EndLinks;
use end_reads::{along_line, below_corner, three_edges};
pub(crate) use past_rims::plate;
use square_rim::{SquareRim, square_rim};
pub(crate) use tip::Tip;

/// Why a crease trim the checks took did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CreaseError {
    /// A round's region was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// The cut of two crossing rounds did not finish beside a rim's seam (#4243).
    RidgeSeam {
        /// The picked rim.
        edge: EdgeId,
        /// Its vertex, where the round's seam starts.
        vertex: VertexId,
        /// The other rim and vertex where both seams cut the ridge beside this crossing.
        other: Option<(EdgeId, VertexId)>,
        /// The original refusal of the cut.
        cause: Box<BooleanError>,
    },
    /// A round's region has no face on the round's surface: a defect.
    NoRound,
    /// The part under a top its blend takes whole runs past the ends of the blend's solid
    /// ([`crate::used_up`], row `PF8743`): not built.
    PastEnds,
    /// The side `face` past the end of a round's edge is not shown to turn out from the edge or in, so
    /// where the round ends is not known (row `PF9250`).
    SideUnread {
        /// The side.
        face: FaceId,
    },
    /// The NURBS faces proved planes were not put on their planes (row `BL16n`).
    Flatten(LocalError),
    /// A curved law's net was not made ([`crate::crease_net`]).
    Net(NetError),
    /// A curved law's net is no procedural surface.
    Surface(ProceduralError),
    /// A curved law's region is not written ([`crate::crease_net`]): a refusal where its
    /// faces' geometry gives it no exact form or does not close a solid.
    Region(RegionError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// Stopped.
    Stopped,
}

impl From<Exhausted> for CreaseError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl CreaseError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::RidgeSeam { cause, .. } => cause.kind(),
            Self::NoRound => ErrorKind::Defect,
            Self::PastEnds => ErrorKind::Unsupported,
            Self::SideUnread { .. } => ErrorKind::Refused,
            Self::Region(e) => e.kind(),
            Self::Flatten(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Surface(e) => e.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The insert's error for this: its own where the call was stopped or its budget ran out, which
    /// no caller takes for a refusal, else what `named` makes of it.
    pub(crate) fn or(self, named: impl FnOnce(Self) -> InsertError) -> InsertError {
        match self {
            Self::Exhausted(e) => InsertError::Exhausted(e),
            Self::Stopped => InsertError::Stopped,
            cause => named(cause),
        }
    }
}

impl core::fmt::Display for CreaseError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Make(e) => write!(f, "a round's region is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::RidgeSeam {
                edge,
                vertex,
                other,
                cause,
            } => {
                write!(
                    f,
                    "the two rounds cross near the seam on {edge} at {vertex}"
                )?;
                if let Some((rim, start)) = other {
                    write!(f, " and the seam on {rim} at {start}")?;
                }
                write!(f, ", and the cut did not finish: {cause}")
            }
            Self::NoRound => write!(f, "a round's region has no face on the round"),
            Self::PastEnds => write!(f, "the part runs past the ends of the blend's solid"),
            Self::SideUnread { .. } => write!(
                f,
                "whether the side past the edge's end turns out from it or in is not read"
            ),
            Self::Flatten(e) => write!(f, "the faces read as planes are not put on them: {e}"),
            Self::Net(e) => write!(f, "a curved law's net is not made: {e}"),
            Self::Surface(e) => write!(f, "a curved law's net is no surface: {e}"),
            Self::Region(e) => write!(f, "a curved law's region is not written: {e}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

/// The plan's first [`Overflow::Leaves`] the crease trim is for: every overflow a rail
/// leaving and one of them not past a cap. `None` leaves the plan to [`crate::plan_overflow`].
/// A plan that rests on a ball's turn ([`Plan::rests_on_ball`]) is not for it: the trim takes the
/// chains away in turn, so its corners are mitres.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn leaves(
    body: &Brep,
    plan: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Overflow>, Halt> {
    let all = plan.overflows();
    if plan.rests_on_ball()
        || !all
            .iter()
            .all(|o| matches!(o, Overflow::Leaves { .. } | Overflow::Off { .. }))
    {
        return Ok(None);
    }
    for o in all {
        let takes = match o {
            Overflow::Leaves { chain, run, leave } => {
                !past_cap(body, plan, (*chain, *run, leave), budget, stop)?
            }
            Overflow::Off { .. } => true,
            Overflow::Unsettled { .. }
            | Overflow::End { .. }
            | Overflow::Crosses { .. }
            | Overflow::UsesUp { .. }
            | Overflow::Touches { .. }
            | Overflow::Cusp { .. } => false,
        };
        if takes {
            return Ok(Some(*o));
        }
    }
    Ok(None)
}

/// The section of one round at the edge's start, and the round's surface.
#[derive(Clone)]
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
    /// For an equal-distance chamfer, the inset on either support. The two feet can
    /// round to slightly different lengths at different starts of the same circle.
    equal_chamfer: Option<f64>,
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
    /// For a turned chamfer or round that stops on a [`Floor`] past a short face, that face's far
    /// point and where the chord or arc meets the floor there, from the edge ([`chord_floors`], row `PF7856`),
    /// in the order of `feet`: the section stops at the floor.
    floors: [Option<[Vec3; 2]>; 2],
    /// The warning on a chamfer beside a wall that bends, its faces bending on an exact
    /// section but read on the straight section at other sizes than asked
    /// ([`crate::chamfer_section::Exact::note`], row `PF4830`): noted on the operation only
    /// where the crease trim builds ([`take`]).
    note: Option<scx_brep::op::Warning>,
    /// The arcs of one circle this one round runs along, each with its chain and ask (row
    /// `PF6404`, [`rings`]); empty for the round of `edge` alone.
    arcs: Vec<(usize, EdgeId, usize)>,
    /// The faces beyond `edge`'s own such a round may change (row `PF6404`): the balls of its
    /// arcs and the walls between them. A foot's round: the blends its floor runs on up into, and the
    /// faces beside those (row `PF10873`, [`fill_walls`]).
    across: Vec<FaceId>,
    /// The smooth edges of its supports the trim has an answer for ([`over_round`], row `PF12262`).
    beside: Vec<over_round::Beside>,
    /// For a concave chamfer on a side shorter than its setback, where its flat lands past the
    /// side's rim ([`landing`]), in the order of `feet`: the region's section ends there.
    landed: [landing::Landing; 2],
}

/// The round of a linear radius law between two planes along a straight edge (row
/// `PF1092`): the pin's round is the union of its balls (WR-685), the cone through their
/// touch circles ([`scx_surface::blend::Blend::exact`], row `BL56c`). The balls' centres run
/// on a line that meets the edge where the law is zero, the cone's apex, so every section
/// square to the edge is the start's scaled about that point: by `1 + grow x` at `x` along
/// the edge.
#[derive(Clone)]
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

    /// Whether the section changes along the edge. A smooth section's net of one size (a G2
    /// round between planes, [`section`]) does not: its every section is the start's, as a
    /// circular round's is, so its ends are cut as that round's are (row PF5189).
    fn varies(&self) -> bool {
        match self {
            Self::Cone { .. } => true,
            Self::Net { law, .. } => law.varies(),
        }
    }

    /// The most the section is scaled over the edge: a bound for a net's (its largest
    /// Bernstein value bounds the law).
    fn most(&self) -> f64 {
        match self {
            Self::Cone { grow, len, .. } => (1.0 + grow * len).max(1.0),
            Self::Net { law, r0, .. } => (law.largest() / r0).max(1.0),
        }
    }
}

impl Round {
    /// Whether the flat lands past either side's rim ([`landing`]).
    fn lands(&self) -> bool {
        self.landed.iter().any(|l| l.end().is_some())
    }

    /// The corners of a straight round's section from its edge: the edge's own, the feet, and
    /// where a flat goes on past a foot the rims it goes over and where it lands.
    fn corners(&self) -> impl Iterator<Item = Vec3> + '_ {
        let landed = self.landed.iter().flat_map(|l| l.over.iter().copied());
        [Vec3::new(0.0, 0.0, 0.0), self.feet[0], self.feet[1]]
            .into_iter()
            .chain(landed)
    }

    /// Whether either support is a [`Wall`].
    fn walled(&self) -> bool {
        self.walls.iter().any(Option::is_some)
    }

    /// Where the tangents at both ends of the section's arc on `wall` meet, from the edge: the arc,
    /// the shorter one from the edge to the foot, lies in the triangle of the three points. `None`
    /// where it is half its circle.
    fn bulge(&self, wall: &Wall) -> Option<Vec3> {
        let (c, foot) = (wall.centre, *self.feet.get(wall.k)?);
        let along = unit(foot - c * (foot.dot(c) / c.dot(c)))?;
        // the edge and the foot stand as far from the point
        Some(along * (foot.dot(foot) / (2.0 * along.dot(foot))))
    }

    /// How much larger than at the start the section is at `x` along the edge.
    fn scale(&self, x: f64) -> f64 {
        match &self.taper {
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
        let grow = match &self.taper {
            Some(Taper::Cone { grow, .. }) => *grow,
            Some(t @ Taper::Net { len, .. }) if *len > 0.0 => (self.scale(t.len()) - 1.0) / len,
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
            (-r.dir, r.taper.as_ref().map_or(0.0, Taper::len))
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
    /// along the end face's edge, or the face goes on beside that edge's line past its far
    /// vertex ([`crate::turned_back`]), so the region runs on past it and the faces it changes
    /// are checked after the Boolean ([`ran_past`]).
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
    /// The turned round's end face is a plane along the axis touching the edge at the vertex
    /// ([`turned_cap`], row PF3983): the plane cuts nothing, and the region ends where it is
    /// run on to past the vertex ([`run_past`]), its whole section then out past that plane.
    touches: bool,
    /// The end face whose plane this is, of a turned round, where it touches the edge at the vertex and the
    /// round stops on it all the same: the region is kept on the side of the edge's middle
    /// ([`parts_body`]).
    against: Option<FaceId>,
    /// The plane is a ledge's ([`crate::free_cap::ledge_plane`], row PF6136): what stands in the
    /// corner there is cut with it ([`Ledged`]).
    ledge: bool,
    /// The proof the cut owes where a rail was let past the end face by a leave found at samples
    /// ([`leaves_turned`]): the body made rests on it.
    owed: Option<Owed>,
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

impl Cut {
    /// The cut's plane, kept on the side of its normal, where that plane alone ends the region:
    /// `None` for one the region runs on through, or that a surface, a wall or a neighbour's
    /// region ends with it.
    fn plain(&self) -> Option<(Point3, Vec3)> {
        (self.past.is_none()
            && self.cliff.is_none()
            && self.gap.is_none()
            && self.crossing.is_none()
            && self.wall.is_none()
            && self.beside.is_none()
            && self.end_wall.is_none()
            && !self.touches)
            .then_some((self.at, self.normal))
    }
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
type Creased = (Brep, Changes, Vec<MadeFace>, Vec<MadeCorner>);

/// `Err(why)` out of a check.
type Check<T> = Result<T, RollWhy>;

/// Why [`end_cut`] gives no cut.
#[derive(Debug)]
enum NoCut {
    /// The round's end is refused.
    Why(RollWhy),
    /// The budget ran out or the call was stopped.
    Halt(Halt),
}

impl From<RollWhy> for NoCut {
    fn from(why: RollWhy) -> Self {
        Self::Why(why)
    }
}

impl From<BeyondWhy> for NoCut {
    fn from(why: BeyondWhy) -> Self {
        match why {
            BeyondWhy::Read(face) => Self::Why(RollWhy::NotPlane { face }),
            BeyondWhy::Halt(halt) => Self::Halt(halt),
        }
    }
}

impl From<Halt> for NoCut {
    fn from(halt: Halt) -> Self {
        Self::Halt(halt)
    }
}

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
    crease_stopped(body, plan, asks, overflow, (&[], &[]), budget, cx)
}

/// [`crease`] of a plan whose corners are routed (`routes`): two concave rounds whose turn is the
/// mitre on the face may meet on that mitre past the face's rim too (row PF10771).
///
/// # Errors
///
/// [`crease`]'s.
pub(crate) fn crease_routed(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    routes: &[(VertexId, CornerRoute)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    sides::pay(routes.len(), budget, cx.stop)?;
    let mitre = CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre));
    let mitred = routes.iter().filter(|(_, r)| *r == mitre);
    let given = Given {
        mitred: mitred.map(|(v, _)| *v).collect(),
        ..Given::default()
    };
    crease_given(body, plan, asks, overflow, &given, budget, cx)
}

/// [`crease`] with each round's region kept on the open side of the walls `stops` gives it
/// ([`PastSide::stop`], row PF4948), a chamfer's section cut at its `floors` ([`Floor`]).
///
/// # Errors
///
/// [`crease`]'s.
pub(crate) fn crease_stopped(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    (stops, floors): (&[(EdgeId, StopWall)], &[Floor]),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let given = Given {
        stops,
        floors,
        mitred: BTreeSet::new(),
    };
    crease_given(body, plan, asks, overflow, &given, budget, cx)
}

/// What the insert has decided of a plan before the crease trim takes it.
#[derive(Default)]
struct Given<'a> {
    /// The walls over a round's end it stops on ([`crease_stopped`]).
    stops: &'a [(EdgeId, StopWall)],
    /// The floors a chamfer's section is cut at.
    floors: &'a [Floor],
    /// The turns whose two rounds meet on their mitre ([`crease_routed`]).
    mitred: BTreeSet<VertexId>,
}

/// [`crease`] of what is `given`.
fn crease_given(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    given: &Given<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    // a ring of rounds on one net, whose rails leave it across its rim (row PF7501): no closed
    // form reads a turned section off a net, so the pin's own route takes it, its sheet traced
    // past the rim with its corners in it ([`crate::crease_sheet::ring_trim`]). Chosen from the
    // plan and the face's kind before anything is built
    if given.stops.is_empty()
        && let Some(face) = crate::crease_sheet::net_ring(body, plan, asks)
    {
        let why = RollWhy::NetRing { face };
        return crate::crease_sheet::ring_trim(body, asks, face, budget, cx)?.ok_or_else(|| {
            InsertError::Unrolled {
                overflow: Box::new(overflow),
                why,
            }
        });
    }
    let entry = Entry::Overflow;
    let ready = match prepare(body, plan, asks, overflow, (entry, given), budget, cx) {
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
        ) if !rolled_apart(body, plan) => {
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
                return crate::crease_sheet::sheet_trim(
                    body,
                    asks,
                    plan.reads(cx.settings.proofs),
                    budget,
                    cx,
                )?
                .ok_or(e);
            }
            return crate::cone_wall::cone_wall(body, plan, asks, (fold, None), false, budget, cx)?
                .ok_or(e);
        }
        // a wall no closed form takes (PF1302): the same region from the traced sheet, with no
        // fold decided up front (a fold on or short of the edge leaves the trace short of its
        // ends, and the refusal stands); a route chosen from the supports' kinds, not a retry
        Err(
            e @ InsertError::Unrolled {
                why: RollWhy::TracedWall { .. },
                ..
            },
        ) if !rolled_apart(body, plan) => {
            // a chamfer beside a net is held to its distances (row PF6003); one on a cone wall
            // came this way before it, and keeps the pin's fixed offsets
            let held = !matches!(&e, InsertError::Unrolled { why: RollWhy::TracedWall { face }, .. }
                if body.face(*face).is_some_and(|f| matches!(f.surface(), Surface::Cone(_))));
            // the end asked for on a curved face is run on through (row PF14120)
            let through = match overflow {
                Overflow::End { vertex, face, .. } => body
                    .face(face)
                    .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
                    .then_some(vertex),
                _ => None,
            };
            let ends = (None, through);
            return crate::cone_wall::cone_wall(body, plan, asks, ends, held, budget, cx)?.ok_or(e);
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
    /// What is taken from the body, one Boolean each ([`Tool`]).
    tools: Vec<Tool>,
    /// The end faces each region runs on through, by round.
    cuts_of: Vec<[Option<(FaceId, VertexId)>; 2]>,
    /// The faces each region runs off across a cliff, by round (row `BL16-rest`).
    cliffs_of: Vec<[Option<FaceId>; 2]>,
    /// The end faces beside each region's cap it must leave whole, with their vertex
    /// ([`Cut::beside`]).
    besides_of: Vec<[Option<(FaceId, VertexId)>; 2]>,
    /// The end faces whose planes touch a turned round's edge ([`Cut::touches`]), by round: its region
    /// leaves the body through them alone ([`past_touch`]).
    touches_of: Vec<[Option<FaceId>; 2]>,
    /// The rounds' ends on the closed form of a net end face ([`Cuts::net_ends`]).
    net_ends: Vec<NetEnd>,
    /// The ledges the regions are cut on, by round.
    ledges_of: Vec<[Option<Ledged>; 2]>,
    flats: Flats,
    tol: f64,
    /// Every chain concave: the regions are added to the body, not taken away (row `BL36d`).
    fill: bool,
    /// The walls each region is kept behind, by round ([`fill_walls`]).
    walls_of: Vec<Vec<FillWall>>,
    /// What the rounds run past a crease by that is left on the end before it (row PF7049).
    tips: Vec<Tip>,
    /// Each end of a round with the one it shares its section with ([`sides::pairs`]).
    pairs: BTreeMap<sides::End, sides::End>,
    /// The rounds whose region runs on past an end on several faces, with where it may stand there
    /// ([`over_ends`]).
    several_of: BTreeMap<usize, Vec<over_ends::Reach>>,
    /// The planes that end a round and are left off past a joint ([`walls_past`]).
    dropped: Vec<walls_past::Dropped>,
}

impl Ready {
    /// Convex rounds of analytic faces whose `tools` end on nothing but their own planes.
    fn plain(overflow: Overflow, rounds: Vec<Round>, tools: Vec<Tool>, tol: f64) -> Self {
        Self {
            overflow,
            rounds,
            tools,
            cuts_of: Vec::new(),
            cliffs_of: Vec::new(),
            besides_of: Vec::new(),
            touches_of: Vec::new(),
            net_ends: Vec::new(),
            ledges_of: Vec::new(),
            flats: Flats::default(),
            tol,
            fill: false,
            walls_of: Vec::new(),
            tips: Vec::new(),
            pairs: BTreeMap::new(),
            several_of: BTreeMap::new(),
            dropped: Vec::new(),
        }
    }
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
    let gap = cx.doc.resolution().zone().mm();
    let Some(overflow) = met_ends(body, plan, tol, gap) else {
        return Ok(None);
    };
    let ready = prepare(
        body,
        plan,
        asks,
        overflow,
        (Entry::Meet, &Given::default()),
        budget,
        cx,
    )?;
    take(body, plan, asks, ready, budget, cx).map(Some)
}

/// Blends one of whose ends lies on a planar end face narrower than the blend, its rail run out
/// past that face ([`EndKind::RunsOut`]) and the cap past it ([`crate::narrow_end`], row
/// `PF8133`): the route is the crease trim's, whose end cut is that cap, decided here up front
/// from the sections; its refusals are the answer. A rail that goes on to leave its face is an
/// overflow already ([`leaves`]) and takes the same trim, so the end does not turn on how far
/// the trace ran past the vertex. `None` where no end is such a one.
///
/// Where the trim is not for the plan the blend is refused (row `PF8578`): the insert has no such
/// cap, and cut on the end face's plane carried on it takes too much. So where a concave chain
/// meets a convex one at a vertex, which keeps both in one build (one apart from them waits for a
/// second pass, row `PF8295`, `insert::overflow_first`), and where `routed`, a corner of the plan
/// is not one the trim cuts (a setback). Most such plans never get here: they are blended on the
/// part filled to the end face's foot ([`crate::past_opening::past_bevel`], row `PF8811`).
///
/// # Errors
///
/// As [`crease`]; [`RollWhy::NarrowEnd`].
// perf: PF8578: the run-out ends' topology read on every plan that comes here, as PF8133 did on
// convex ones; where an end face runs on past one, its section
pub(crate) fn past_narrow(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routed: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let Some(overflow) = narrow(body, plan, asks, budget, cx)? else {
        return Ok(None);
    };
    let tol = cx.doc.resolution().approx().mm();
    if !routed
        && plan.chains().iter().all(|c| c.bend() == Bend::Convex)
        && crease_shaped(body, plan, tol)
    {
        return crease(body, plan, asks, overflow, budget, cx).map(Some);
    }
    let Overflow::End { face, .. } = overflow else {
        return Ok(None);
    };
    Err(InsertError::Unrolled {
        overflow: Box::new(overflow),
        why: RollWhy::NarrowEnd { face },
    })
}

/// The first run-out end of a convex chain of `plan` that is capped past an end face narrower
/// than its blend ([`crate::narrow_end::run_out`]), read from the sections; `None` where there
/// is none. Whether the plan also overflows, or holds concave chains, is the caller's to ask.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn narrow(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Overflow>, InsertError> {
    let links = &mut EndLinks::default();
    let ends = narrow_ends(body, plan, asks, Reach::RunsOut, links, budget, cx)?;
    Ok(ends.first().map(NarrowEnd::overflow))
}

/// Which ends [`narrow_ends`] reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Reach {
    /// The first whose rail runs out past the vertex ([`EndKind::RunsOut`]).
    RunsOut,
    /// Every one, also where the rail goes on and leaves its face past the vertex.
    Every,
}

/// An end of a convex chain on an end face narrower than its blend, and the cap past it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct NarrowEnd {
    chain: usize,
    /// The chain's edge ending there.
    pub(crate) edge: EdgeId,
    /// Its end vertex.
    pub(crate) vertex: VertexId,
    /// The end face.
    pub(crate) face: FaceId,
    /// The end face's outward normal.
    pub(crate) normal: Vec3,
    /// The unit direction the edge runs out in.
    pub(crate) out: Vec3,
    /// The faces beside the edge.
    pub(crate) sides: [FaceId; 2],
    /// The cap.
    pub(crate) cap: crate::narrow_end::RunOut,
    /// Whether the edge is a line and the blend of one size along it.
    pub(crate) even: bool,
    /// Set where the blend ends on another face, `cap.on`, and `face` is the one below it that its
    /// rail runs down to ([`low_ends`]); `vertex` is then the corner of the two and the blend's side.
    /// The two sides from there of the piece of `face` the blend reaches: along its edge with
    /// `cap.on`, and down its edge with the blend's side.
    pub(crate) low: Option<[Vec3; 2]>,
}

impl NarrowEnd {
    /// The end as an overflow of the plan.
    pub(crate) const fn overflow(&self) -> Overflow {
        Overflow::End {
            chain: self.chain,
            vertex: self.vertex,
            face: self.face,
            met: None,
        }
    }
}

/// The ends of `plan` as [`narrow`] reads them, those of `reach`.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn narrow_ends(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    reach: Reach,
    links: &mut EndLinks,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<NarrowEnd>, InsertError> {
    let mut found = Vec::new();
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = Flats::default();
    for c in plan.corners() {
        let ([e], Some(vx)) = (c.blended(), body.vertex(c.vertex())) else {
            continue;
        };
        let v = c.vertex();
        let ends = match reach {
            Reach::RunsOut => c.kind() == CornerKind::End(EndKind::RunsOut),
            Reach::Every => matches!(
                c.kind(),
                CornerKind::End(EndKind::RunsOut | EndKind::OnEndFace)
            ),
        };
        if !ends || plan.meets(*e, v) {
            continue;
        }
        let paid = &mut |n| crate::flat::pay(n, budget, cx.stop);
        // perf: PF12152: the edges at the end and at the ends of those, paid
        let Some(es) = three_edges(body, v, paid)? else {
            continue;
        };
        let Some(g) = end_face(body, *e, &es) else {
            continue;
        };
        if !crate::narrow_end::runs_past(body, *e, v, g, tol) {
            continue;
        }
        let (chains, rolled) = links.of(plan, paid)?;
        let Some(&chain) = chains.get(e).filter(|_| !rolled.contains(e)) else {
            continue;
        };
        let Some(ask) = plan.chains().get(chain).map(crate::Planned::ask) else {
            continue;
        };
        // what lies past the end face is read at the far ends of its edges here
        for x in es.iter().filter(|x| *x != e).filter_map(|x| body.edge(*x)) {
            for w in x.ends().into_iter().filter(|w| *w != v) {
                for y in body.vertex(w).iter().flat_map(|w| w.edges()) {
                    paid(1)?;
                    for _ in y.fins() {
                        paid(1)?;
                    }
                }
            }
        }
        let Some(asked) = asks.get(ask) else {
            continue;
        };
        // a curved end face cuts the blend itself, whatever lies past it
        let Some(normal) = flats.outward(body, g, budget, cx)? else {
            continue;
        };
        // perf: PF8133: where a run-out's end face runs on past the vertex, its section read
        budget.charge(1)?;
        let nets = Nets::default();
        let Ok(r) = section(
            body, chain, ask, asked, *e, false, &nets, &mut flats, budget, cx,
        )?
        else {
            continue;
        };
        let cap = loop {
            match narrow_cap(
                body,
                plan,
                &r,
                (v, vx.point()),
                g,
                (&flats, cx.promotes()),
                tol,
                (&mut *budget, cx.stop),
            ) {
                Ok(cap) => break cap,
                Err(BeyondWhy::Halt(h)) => return Err(h.into()),
                Err(BeyondWhy::Read(face)) => {
                    flats.plane(body, face, chain, budget, cx)?;
                    if !flats.tried(face) {
                        break None;
                    }
                }
            }
        };
        if let Some(cap) = cap {
            found.push(NarrowEnd {
                chain,
                edge: *e,
                vertex: v,
                face: g,
                normal,
                out: -at_end(&r, v).0,
                sides: r.faces,
                cap,
                even: r.taper.is_none() && r.turned.is_none(),
                low: None,
            });
            if reach == Reach::RunsOut {
                break;
            }
        }
    }
    Ok(found)
}

/// The low ends of `plan` (row `PF12078`): a convex blend along a line ends on a flat face `E` that
/// it meets nowhere past, but `E` is lower than the blend is deep. Its rail, on the side `G` they
/// share, runs down past `E`'s corner there and on over the one face `F` below it, which draws back
/// behind `E`. Each is told as the narrow end of `F`, capped on `E`'s plane carried on: what lies
/// between the two is what the part lacks there.
///
/// Told from the section at the end: the rail meets `E`'s plane on the line of the edge `E` shares with
/// `G`, past that edge's far corner or on it. `F` is flat and faces out along the run-out, and leaves the corner
/// along `G` behind `E`'s plane. Its edges with `E` and `G` are lines that run on past what the blend
/// reaches of them ([`NarrowEnd::low`]).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF12078: on a plan with a rail that leaves its face: the section of each chain's end and the edges there
pub(crate) fn low_ends(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    links: &mut EndLinks,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<NarrowEnd>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let (mut flats, nets) = (Flats::default(), Nets::default());
    let mut found = Vec::new();
    for c in plan.corners() {
        let paid = &mut |n| crate::flat::pay(n, budget, cx.stop);
        paid(1)?;
        let v = c.vertex();
        let ([e], Some(vx)) = (c.blended(), body.vertex(v)) else {
            continue;
        };
        if !matches!(
            c.kind(),
            CornerKind::End(EndKind::RunsOut | EndKind::OnEndFace)
        ) || plan.meets(*e, v)
        {
            continue;
        }
        let Some(es) = three_edges(body, v, paid)? else {
            continue;
        };
        let Some(end) = end_face(body, *e, &es) else {
            continue;
        };
        let (chains, _) = links.of(plan, paid)?;
        let Some((chain, planned)) = chains
            .get(e)
            .and_then(|&k| Some((k, plan.chains().get(k)?)))
        else {
            continue;
        };
        let Some(asked) = asks.get(planned.ask()) else {
            continue;
        };
        let Some(n) = flats.outward(body, end, budget, cx)? else {
            continue;
        };
        let ask = planned.ask();
        let Ok(r) = section(
            body, chain, ask, asked, *e, false, &nets, &mut flats, budget, cx,
        )?
        else {
            continue;
        };
        if r.turned.is_some() || r.taper.is_some() {
            continue;
        }
        let (d, feet, _) = at_end(&r, v);
        let (at, out) = (vx.point(), -d);
        let across = n.dot(out);
        if across <= SMOOTH {
            continue;
        }
        for (foot, side) in feet.into_iter().zip(r.faces) {
            // where the rail meets the end face's plane, on the line of the edge the two faces share
            let rail = foot - out * (foot.dot(n) / across);
            let far = vx.edges().filter(|x| x.id() != *e).find_map(|x| {
                let on = |f: FaceId| x.fins().any(|u| u.face == f);
                let [a, b] = x.ends();
                (on(end) && on(side)).then_some(if a == v { b } else { a })
            });
            let Some((corner, q)) = far.and_then(|w| Some((w, body.vertex(w)?.point()))) else {
                continue;
            };
            let edge = q - at;
            // a rail that ends on that corner fills the face as deep as the blend
            if (rail - edge).dot(edge) < -tol * edge.length() {
                continue;
            }
            let paid = &mut |n| crate::flat::pay(n, budget, cx.stop);
            let Some((face, [with_end, with_side])) =
                below_corner(body, corner, [end, side], paid)?
            else {
                continue;
            };
            let Some(along) = along_line(body, with_end, corner, tol, paid)? else {
                continue;
            };
            let Some(down) = along_line(body, with_side, corner, tol, paid)? else {
                continue;
            };
            let Some(normal) = flats.outward(body, face, budget, cx)? else {
                continue;
            };
            // the face draws back: its edge with the side leaves the corner behind the end face
            if normal.dot(out) <= SMOOTH || down.dot(n) > 0.0 {
                continue;
            }
            // the piece of that face to fill over: half way from what the blend reaches to the two edges'
            // ends, so that nothing at those ends is touched
            let half = |full: Vec3, least: f64| {
                let long = full.length();
                (least < long - tol).then(|| full * (f64::midpoint(least.max(0.0), long) / long))
            };
            // the other rail's end on the end face, from the corner, in the two edges' directions
            let Some(other) = r.faces.into_iter().zip(feet).find(|(f, _)| *f != side) else {
                continue;
            };
            let foot2 = other.1 - out * (other.1.dot(n) / across);
            let up = n.cross(edge);
            let wide = foot2.dot(up) / along.dot(up) * along.length();
            // where the rail crosses the face below
            let deep = (foot - edge) - out * ((foot - edge).dot(normal) / normal.dot(out));
            let (Some(across_low), Some(down)) = (half(along, wide), half(down, deep.length()))
            else {
                continue;
            };
            found.push(NarrowEnd {
                chain,
                edge: *e,
                vertex: corner,
                face,
                normal,
                out,
                sides: r.faces,
                cap: crate::narrow_end::RunOut {
                    at,
                    normal: -n,
                    on: Some(end),
                },
                even: true,
                low: Some([across_low, down]),
            });
        }
    }
    Ok(found)
}

/// The cap of the straight blend `r` run on across its end face `g` at `v`
/// ([`crate::narrow_end::run_out`]); `None` for a turned round, or an end that meets another
/// chamfer of the same request, which is cut on the end face's plane, the corner of both (row
/// PF7628): a cap past it would stand proud of the other chamfer. `None` too on a curved wall that the
/// edge runs into the hollow of (row PF11201: a notch that narrows down, less deep than the
/// chamfer): the body stands all round that hollow, and a cap past the wall's foot would leave a step
/// in it. The blend ends on the wall carried on, as a round does.
///
/// # Errors
///
/// A NURBS face to read as a plane first; the budget's and the stop's.
fn narrow_cap(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    (v, at): (VertexId, Point3),
    g: FaceId,
    flats: (&Flats, bool),
    tol: f64,
    paid: (&mut Budget, &Stop),
) -> Result<Option<crate::narrow_end::RunOut>, BeyondWhy> {
    if r.turned.is_some() || plan.meets(r.edge, v) {
        return Ok(None);
    }
    let (d, [f0, f1], circle) = at_end(r, v);
    let [g0, g1] = r.faces;
    let sec = crate::narrow_end::EndSection {
        vertex: (v, at),
        out: -d,
        feet: [(f0, g0), (f1, g1)],
        edge: r.edge,
        round: circle.is_some(),
    };
    let narrow = crate::narrow_end::run_out(body, &sec, g, flats, tol, paid)?;
    let hollow = |cap: &crate::narrow_end::RunOut| {
        cap.on.is_none()
            && end_wall(body, r, v, at, g, None)
                .is_some_and(|c| c.end_wall.is_some_and(|w| !w.inside))
    };
    Ok(narrow.filter(|cap| !hollow(cap)))
}

/// Concave turned rounds whose rail runs off a plane square to the axis across a convex rim
/// partway along an arc and back onto it (row PF6346: a box standing on a sphere, its foot
/// rounds' rails over the box's top edge where the sphere rises highest under it, the pin's
/// `concave_blend_walls_past`): the trace runs from end to end on the face's surface, so the
/// plan has no overflow, but the rail leaves the face between the arc's ends ([`fill_walls`]
/// reads it in closed form from the face's own rims). The route is the crease trim's, decided
/// here up front from the plan and the sections, before anything is built: every chain
/// concave, every edge the trim's, and some round's rail past a wall. Its refusals are the
/// answer (no fallback to the insert's routed path). `None` where no rail reaches a wall, or
/// a section is not the trim's: the insert then answers as before.
///
/// # Errors
///
/// As [`crease`].
pub(crate) fn walled_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    if !plan.overflows().is_empty()
        || plan
            .chains()
            .iter()
            .any(|planned| planned.bend() != Bend::Concave)
        || !plan.chains().iter().any(|p| {
            // the walls are read past circles only: a plan of lines reads no section
            p.chain().links().iter().any(|l| {
                // a pair's edges are on one curve
                body.edge(l.lead()).is_some_and(|e| {
                    matches!(
                        e.shape(),
                        EdgeShape::Curve {
                            curve: Curve::Circle(_),
                            ..
                        }
                    )
                })
            })
        })
        || !crease_shaped(body, plan, tol)
    {
        return Ok(None);
    }
    let Some(overflow) = walled_off(body, plan, asks, tol, budget, cx)? else {
        return Ok(None);
    };
    let ready = prepare(
        body,
        plan,
        asks,
        overflow,
        (Entry::Overflow, &Given::default()),
        budget,
        cx,
    )?;
    take(body, plan, asks, ready, budget, cx).map(Some)
}

/// Where the blend `ask` (the `i`-th) on the circular edge `edge` alone touches its face `face`, in
/// the section through the edge's start: the same in every section, for faces coaxial with the edge.
/// `None` where the edge's section is not turned, or not the trim's to read.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn turned_contact(
    body: &Brep,
    (i, ask): (usize, &BlendAsk),
    edge: EdgeId,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Point3>, InsertError> {
    budget.charge(1)?;
    let mut flats = Flats::default();
    let nets = Nets::default();
    let Ok(r) = section(body, 0, i, ask, edge, false, &nets, &mut flats, budget, cx)? else {
        return Ok(None);
    };
    if r.turned.is_none() {
        return Ok(None);
    }
    let at = r.faces.iter().position(|f| *f == face);
    Ok(at.and_then(|k| r.feet.get(k)).map(|foot| r.start + *foot))
}

/// The first turned arc of `plan` whose rail runs past a wall between its ends ([`walled_fill`]),
/// as the [`Overflow::Off`] of its face; `None` where none does or a section is not read.
fn walled_off(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Overflow>, InsertError> {
    let joins = sides::plain_joins(plan, budget, cx.stop)?;
    let blended = Blended::of(plan, budget, cx.stop)?;
    let mut flats = Flats::default();
    for (chain, planned) in plan.chains().iter().enumerate() {
        let Some(ask) = asks.get(planned.ask()) else {
            return Ok(None);
        };
        // the edges of a pair a seam parts each have their own section (row PF7118)
        for edge in planned
            .chain()
            .links()
            .iter()
            .flat_map(|l| l.pieces().iter())
        {
            budget.charge(1)?;
            let section = section(
                body,
                chain,
                planned.ask(),
                ask,
                edge,
                false,
                &Nets::default(),
                &mut flats,
                budget,
                cx,
            )?;
            let Ok(r) = section else {
                return Ok(None);
            };
            if r.turned.is_none_or(|t| t.whole) {
                continue;
            }
            let face = match fill_walls(body, (plan, &blended), &r, &joins, tol, budget, cx.stop)? {
                // the face the rail runs off: the plane whose rims the walls stand on
                Fill::Walls(walls) => r.faces.iter().copied().find(|f| {
                    walls.iter().any(|w| {
                        body.face(w.face).is_some_and(|g| {
                            g.uses().any(|u| {
                                body.edge(u.record().edge)
                                    .is_some_and(|e| e.fins().any(|x| x.face == *f))
                            })
                        })
                    })
                }),
                // a rim reached and not resolved: the trim's to refuse, naming the edge and face
                // ([`prepare`]), never the insert's to build past
                Fill::Crossed(f) => Some(f),
                Fill::Unread | Fill::Stays => None,
            };
            if let Some(face) = face
                && !only_touches(body, &blended, &r, tol, budget, cx)?
            {
                return Ok(Some(Overflow::Off { chain, edge, face }));
            }
        }
    }
    Ok(None)
}

/// The first of two [`EndKind::RunsOut`] ends of different chains on one planar end face
/// ([`meet`]) whose regions there are not proved apart by more than `gap` ([`apart_on`], row
/// PF3369) and are not the two halves of a full round ([`full_round_halves`], row PF5201), as
/// the [`Overflow::End`] of the first, or `None`. `None` too where a chain's edge is neither a line (a NURBS one
/// proved a line within `tol`) nor a circle (row PF1906): such a chain is not the crease
/// trim's ([`RollWhy::NotLine`]), so the route is the insert's, which builds ends apart on the
/// face as rounds of any edge. The pin's `trim_at_creases` trims any blend's sheet; this
/// crease trim takes only those rounds.
fn met_ends(body: &Brep, plan: &Plan, tol: f64, gap: f64) -> Option<Overflow> {
    if !plan.overflows().is_empty() || !crease_shaped(body, plan, tol) {
        return None;
    }
    let mut ends: Vec<(usize, VertexId, FaceId, Option<EndSection>)> = Vec::new();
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
            .position(|p| p.chain().links().iter().any(|l| l.covers(*e)))
        else {
            continue;
        };
        let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        es.sort_unstable();
        es.dedup();
        let Some(g) = end_face(body, *e, &es) else {
            continue;
        };
        let Some(Surface::Plane(plane)) = body.face(g).map(scx_brep::Face::surface) else {
            continue;
        };
        let n = Vec3::from(plane.normal(Point2::new(0.0, 0.0)));
        // the two ends meet where the one's region on the end face reaches the other's (row
        // PF3369): PF978's ledge round, as wide as the ledge or wider, runs on under the
        // wall's vertex, and the edge one section runs past along is the edge the other end
        // trims. Ends whose regions are proved apart there (a notch's two upright rounds on
        // its floor) are each capped on its plane by the insert, as a run-out alone. Decided
        // from the sections, not from how the face's boundary is cut into edges (a split
        // edge, a seam vertex); a section that cannot be read is not proved apart, so it
        // keeps the crease trim's route. Two halves of a full round (row PF5201,
        // [`full_round_halves`]) only touch: each is capped as a run-out alone, as just below
        // the full round
        let here = end_section(body, plan, chain, *e, c.vertex(), n, tol);
        let meets = |&(o, w, f, there): &(usize, VertexId, FaceId, Option<EndSection>)| {
            o != chain
                && w != c.vertex()
                && f == g
                && !matches!((&here, there), (Some(a), Some(b))
                    if apart_on(a, &b, n, gap) || full_round_halves(a, &b, n, gap))
        };
        if let Some(&(chain, vertex, face, _)) = ends.iter().find(|x| meets(x)) {
            return Some(Overflow::End {
                chain,
                vertex,
                face,
                met: None,
            });
        }
        ends.push((chain, c.vertex(), g, here));
    }
    None
}

/// Whether every edge of `plan`'s chains is one the crease trim's rounds take: a line (a
/// NURBS edge proved a line within `tol`) or a circle (row PF1906). The trim's other checks
/// (the faces, the ends) are its own, made when it is entered.
pub(crate) fn crease_shaped(body: &Brep, plan: &Plan, tol: f64) -> bool {
    let shaped = |e: EdgeId| {
        body.edge(e).is_some_and(|edge| match edge.shape() {
            EdgeShape::Curve { curve, interval } => match curve {
                Curve::Line(_) | Curve::Circle(_) => true,
                Curve::Nurbs(_) => line_of(curve, *interval, tol).is_some(),
                _ => false,
            },
            EdgeShape::Collapsed => false,
        })
    };
    plan.chains().iter().all(|p| {
        p.chain()
            .links()
            .iter()
            .all(|l| l.pieces().iter().all(shaped))
    })
}

/// A run-out end's section on its end face's plane ([`end_section`]): the triangle of the
/// edge's point and its rails' points carried onto the plane, and `slack`, a bound on how far
/// the round's region crosses the plane outside the triangle (row PF3452).
#[derive(Debug, Clone, Copy)]
struct EndSection {
    tri: [Point3; 3],
    slack: f64,
    /// Whether [`full_round_halves`] may read a foot of this section as another's: not on a
    /// sphere support, whose slack is mostly its sagitta. That bounds where the side runs
    /// between its ends, never how near two ends are (row PF5936).
    shares: bool,
}

/// The section of chain `chain`'s round of edge `e` at its run-out end `v` (the edge's point
/// and its traced rails' points at the edge's parameter there), carried along the edge onto
/// the end face's plane through `v` (normal `n`): the round's region crosses that plane
/// inside this triangle widened by its [`EndSection::slack`], the round bulging towards the
/// edge. `None` where the chain has no trace, no run of `e`, a point is not finite (an edge
/// along the plane), or the slack is not bounded ([`section_slack`]): such a section is not
/// proved apart from any other.
fn end_section(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    e: EdgeId,
    v: VertexId,
    n: Vec3,
    tol: f64,
) -> Option<EndSection> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (t, side) = if edge.end().id() == v && edge.start().id() != v {
        (interval.max(), Approach::Below)
    } else {
        (interval.min(), Approach::Above)
    };
    let p = body.vertex(v)?.point();
    let d = curve.tangent_dir(t, side)?.as_vec();
    let run = plan
        .chains()
        .get(chain)?
        .trace()?
        .runs()
        .iter()
        .find(|r| r.covers(e))?;
    let [s0, s1] = run.blend().supports();
    let rails = [s0, s1].map(|s| s.surface().point(s.rail().point(t)));
    let on = |q: Point3| q - d * ((q - p).dot(n) / d.dot(n));
    let tri = [p, on(rails[0]), on(rails[1])];
    if !tri
        .iter()
        .all(|q| q.x.is_finite() && q.y.is_finite() && q.z.is_finite())
    {
        return None;
    }
    // a size that varies along the edge (row PF3534): the sections the plane cuts are not
    // translates of the one at the end
    let law = match run.blend().size() {
        scx_surface::blend::Size::Law(l) if l.varies() => Some(l),
        _ => None,
    };
    let ends = Ends {
        t,
        interval: *interval,
        law,
    };
    let slack = section_slack(curve, ends, tol, [s0, s1], p, d, n, rails)?;
    let shares = ![s0, s1]
        .iter()
        .any(|s| matches!(s.surface(), Surface::Sphere(_)));
    Some(EndSection { tri, slack, shares })
}

/// Where a run-out section stands on its edge ([`section_slack`]): the edge's parameter `t`
/// at the end, the edge's `interval`, and the round's size law where it varies (row
/// PF3534), read on the same parameter as the rails.
#[derive(Debug, Clone, Copy)]
struct Ends<'a> {
    t: f64,
    interval: Extent1d,
    law: Option<&'a Law>,
}

/// How the region of a round about a straight edge or a circle sweeps past its section at
/// the edge's end ([`section_slack`]).
#[derive(Debug, Clone, Copy)]
enum Sweep {
    /// Along the line's direction: a prism, every section a translate of the one at the end.
    Prism,
    /// About the circle's axis (its centre and unit normal): a solid of revolution.
    Revolution(Point3, Vec3),
}

/// A bound on how far the region of the round with supports `supports` (rails' points
/// `rails` at the end), about edge curve `curve` ending at `p` with unit direction `d`,
/// crosses the end plane (normal `n`) outside the section triangle [`end_section`] carries
/// onto it (row PF3452). Two terms, both proved for the kinds taken, `None` for any other:
/// - the bulge of a support's own section between the edge and its rail past the triangle's
///   straight side: zero on a plane, and on a cylinder about the line the sagitta of the
///   side's chord on the circle of its radius (the side spans the minor arc: a round's
///   contact runs less than a half turn round a cylinder), widened by `1 / |d.n|` where the
///   plane cuts the prism aslant. A round of revolution takes supports whose meridians are
///   lines (planes square to the axis, coaxial cylinders and cones): no bulge; and a sphere
///   centred on the axis, whose meridians are great circles: the side's sagitta (row PF5936);
/// - the carry along the edge: none along a line (the rails are lines along it); about a
///   circle, a point carried a distance `s` along the tangent stands off its circle of
///   radius `rho` by at most `s^2 / (2 rho)`, which the plane, met at a sine of at least
///   `|d.n| - s / rho` along that turn, moves by at most that over the sine; plus the rails'
///   points' distance off the end's meridian half-plane, times `s / rho`.
///
/// Both terms hold for a size that does not vary. A size law that varies (row PF3534) moves
/// the feet of the sections the plane cuts off those of the end's section: along a line
/// between two planes every section is the end's scaled about the edge's point by the law's
/// ratio, which [`law_carry`] bounds; any other sweep or support kind with a varying law is
/// proved only where the plane holds the end's section (every rail's carry `s` is zero),
/// and `None` otherwise.
///
/// Rounded up: sixteen units of rounding of the points ([`rounding`]) on top.
#[allow(clippy::too_many_arguments)]
fn section_slack(
    curve: &Curve,
    ends: Ends<'_>,
    tol: f64,
    supports: [&Support; 2],
    p: Point3,
    d: Vec3,
    n: Vec3,
    rails: [Point3; 2],
) -> Option<f64> {
    let interval = ends.interval;
    let sine = d.dot(n).abs();
    let par =
        |a: Vec3, b: Vec3| a.cross(b).length() <= 16.0 * f64::EPSILON * a.length() * b.length();
    let sweep = match curve {
        Curve::Line(_) => Sweep::Prism,
        Curve::Nurbs(_) if line_of(curve, interval, tol).is_some() => Sweep::Prism,
        Curve::Circle(c) => Sweep::Revolution(c.frame().origin(), c.frame().z().as_vec()),
        _ => return None,
    };
    // whether a frame's z axis is the revolution's axis, within the rounding of its origin
    let coaxial = |f: &Frame, o: Point3, z: Vec3| {
        let off = f.origin() - o;
        par(f.z().as_vec(), z) && off.cross(z).length() <= rounding(f.origin()) + rounding(o)
    };
    let mut bulge = 0.0_f64;
    let mut planes = true;
    for (s, r) in supports.into_iter().zip(rails) {
        planes &= matches!(s.surface(), Surface::Plane(_));
        let side = (r - p) - d * (r - p).dot(d);
        let b = match (sweep, s.surface()) {
            (Sweep::Prism, Surface::Plane(pl)) => {
                let m = pl.normal(Point2::new(0.0, 0.0)).as_vec();
                (m.dot(d).abs() <= 16.0 * f64::EPSILON).then_some(0.0)?
            }
            (Sweep::Prism, Surface::Cylinder(cy)) if par(cy.frame().z().as_vec(), d) => {
                let (rad, l) = (cy.radius().mm(), side.length());
                (l < 2.0 * rad).then(|| rad - (rad * rad - 0.25 * l * l).sqrt())?
            }
            (Sweep::Revolution(_, z), Surface::Plane(pl)) => {
                par(pl.normal(Point2::new(0.0, 0.0)).as_vec(), z).then_some(0.0)?
            }
            (Sweep::Revolution(o, z), Surface::Cylinder(cy)) => {
                coaxial(cy.frame(), o, z).then_some(0.0)?
            }
            (Sweep::Revolution(o, z), Surface::Cone(co)) => {
                coaxial(co.frame(), o, z).then_some(0.0)?
            }
            // a sphere centred on the axis (row PF5936: a dimple's sphere, its round turned
            // about the line through its centre square to a notch's wall): the edge's point
            // and the rail's lie on one meridian half-plane, which cuts the sphere in half a
            // great circle from pole to pole, so the side between them is a minor arc,
            // standing off its chord by at most the sagitta. A sphere off the axis, or a rail
            // off that half-plane, has no such bound here
            (Sweep::Revolution(o, z), Surface::Sphere(sp)) => {
                let c = sp.frame().origin();
                let out = |q: Point3| (q - o) - z * (q - o).dot(z);
                let aside = (r - p).dot(d).abs();
                let held = (c - o).cross(z).length() <= rounding(c) + rounding(o)
                    && aside <= tol
                    && out(r).dot(out(p)) > 0.0;
                let (rad, l) = (sp.radius().mm(), (r - p).length());
                (held && l < 2.0 * rad).then(|| rad - (rad * rad - 0.25 * l * l).sqrt() + aside)?
            }
            _ => return None,
        };
        bulge = bulge.max(b);
    }
    let mut slack = bulge / sine;
    if let Sweep::Revolution(o, z) = sweep {
        // distance off the axis, and off the end's meridian half-plane through `p`
        let radial = |q: Point3| {
            let w = q - o;
            (w - z * w.dot(z)).length()
        };
        let meridian = z.cross(d);
        let rho = [p, rails[0], rails[1]]
            .into_iter()
            .map(radial)
            .fold(f64::INFINITY, f64::min);
        let s = rails
            .iter()
            .map(|&r| ((r - p).dot(n) / d.dot(n)).abs())
            .fold(0.0_f64, f64::max);
        let off = rails
            .iter()
            .map(|&r| (r - p).dot(meridian).abs())
            .fold(0.0_f64, f64::max);
        let turn = sine - s / rho;
        if !(rho > 0.0 && turn > 0.0) {
            return None;
        }
        slack += s * s / (2.0 * rho) / turn + off * s / rho / sine;
    }
    if let Some(law) = ends.law {
        let speed = match (sweep, curve) {
            (Sweep::Prism, Curve::Line(l)) if planes => Some(l.direction().length()),
            _ => None,
        };
        slack += match speed {
            Some(speed) => {
                let h = rails
                    .iter()
                    .map(|&r| ((r - p) - d * (r - p).dot(d)).length())
                    .fold(0.0_f64, f64::max);
                law_carry(law, ends.t, interval, speed, sine, h)?
            }
            // the plane holds the end's section: it cuts no other station
            None if rails.iter().all(|&r| (r - p).dot(n) == 0.0) => 0.0,
            None => return None,
        };
    }
    let round = rounding(p) + rails.iter().map(|&r| rounding(r)).fold(0.0, f64::max);
    let slack = (slack + round) * (1.0 + 16.0 * f64::EPSILON);
    slack.is_finite().then_some(slack)
}

/// How far the sections a plane (at sine `sine` to a line edge) cuts from the round of a
/// varying size `law` between two planes cross outside the end's section carried onto it
/// (row PF3534). The end at the edge's parameter `t` in `interval`, the line's speed `speed`
/// (length per unit of `t`), and `h` the end's farthest foot from the edge.
///
/// Between two planes along a line every station's section is the triangle of the edge's
/// point and its feet, each foot along a fixed direction square to the edge at a distance
/// proportional to the law's value, so the section at `t'` is the end's scaled about the
/// edge's point by `L(t') / L(t)`. A point of it on the plane stands `|t' - t| speed` along
/// the edge from the end's station, at most `(h / L(t)) L_max cos / sine` (its offset in the
/// section times the plane's slope, `L_max` the law's largest value over the edge), and
/// lies `(h / L(t)) |L(t') - L(t)|` square to the edge from the end's section translated
/// there, which carries onto the plane within that over `sine`. `|L(t') - L(t)|` is at most
/// the law's largest rate over the stations reached ([`Law::rate`], an enclosure) times
/// `|t' - t|`. `None` where the law is zero at the end (its ratio unbounded) or a figure is
/// not finite.
fn law_carry(law: &Law, t: f64, interval: Extent1d, speed: f64, sine: f64, h: f64) -> Option<f64> {
    let at = law.at(t);
    if !(at > 0.0 && speed > 0.0 && sine > 0.0) {
        return None;
    }
    let ratio = h / at;
    let largest = law.range(interval.min(), interval.max())?.hi;
    let cos = (1.0 - sine * sine).max(0.0).sqrt();
    let dt = ratio * largest * cos / sine / speed;
    let lo = (t - dt).max(interval.min()).min(t);
    let hi = (t + dt).min(interval.max()).max(t);
    let rate = law.rate(Ivl::new(lo, hi));
    let carry = ratio * rate.lo.abs().max(rate.hi.abs()) * dt / sine;
    carry.is_finite().then_some(carry)
}

/// Whether two end sections on one plane (normal `n`) are proved apart by more than `gap`:
/// on an axis in the plane square to one of their triangles' sides, their extents leave more
/// than `gap` and both sections' slack ([`EndSection::slack`], row PF3452) between them (two
/// convex polygons that overlap or touch have no such axis). The rounding of the dot
/// products is in the slack.
fn apart_on(a: &EndSection, b: &EndSection, n: Vec3, gap: f64) -> bool {
    separated(a, b, n, gap + a.slack + b.slack)
}

/// Whether two end sections on one plane (normal `n`) are the two halves of a full round (row
/// PF5201, user case `two_pillars`): rounds of a face's two parallel edges at half its width,
/// whose rails on that face are one line, so their sections share that rail's point and touch
/// there only. Read as [`apart_on`] reads its sections, within `gap` and both slacks: a rail
/// point of each within that of the other's, and an axis on which their extents overlap by no
/// more than that (they touch, back to back across the shared foot). The pin builds these as
/// it builds the pair just below the full round, each end capped on its end face as a run-out
/// alone (the face between taken whole, the concave edge each cut at the shared foot); so do
/// the insert's ends, the same route on both sides of `t/2`. A pair past the full round
/// overlaps by more and is not such. Sections on a sphere are never read so
/// ([`EndSection::shares`]).
fn full_round_halves(a: &EndSection, b: &EndSection, n: Vec3, gap: f64) -> bool {
    let margin = gap + a.slack + b.slack;
    let foot = a.tri[1..]
        .iter()
        .any(|p| b.tri[1..].iter().any(|q| (*p - *q).length() <= margin));
    a.shares && b.shares && foot && separated(a, b, n, -margin)
}

/// Whether, on an axis in the plane (normal `n`) square to a side of either triangle, the two
/// sections' extents leave more than `margin` between them (a negative `margin`: overlap by
/// less than its size).
fn separated(a: &EndSection, b: &EndSection, n: Vec3, margin: f64) -> bool {
    let sides = |t: &[Point3; 3]| {
        let [p, q, r] = *t;
        [q - p, r - q, p - r]
    };
    let span = |t: &[Point3; 3], m: Vec3| {
        t.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                let h = q.to_vec().dot(m);
                (lo.min(h), hi.max(h))
            })
    };
    sides(&a.tri).into_iter().chain(sides(&b.tri)).any(|s| {
        let Some(m) = unit(n.cross(s)) else {
            return false;
        };
        let ((a0, a1), (b0, b1)) = (span(&a.tri, m), span(&b.tri, m));
        a0 - b1 > margin || b0 - a1 > margin
    })
}

/// A rail of a convex chain that runs off its face past the far end of the face's side edge
/// ([`past_sides`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct PastSide {
    /// The overflow the crease trim takes the chain by.
    pub(crate) overflow: Overflow,
    /// The asked edge.
    pub(crate) edge: EdgeId,
    /// Its end there.
    pub(crate) vertex: VertexId,
    /// The ask's position.
    pub(crate) ask: usize,
    /// The face the rail runs off.
    pub(crate) face: FaceId,
    /// The edge of that face, past the side edge's far end, the rail leaves it across.
    pub(crate) across: EdgeId,
    /// The side edge's far end.
    pub(crate) far: Point3,
    /// Where the rail meets the end face's plane.
    pub(crate) at: Point3,
    /// The part of the blend's size at which its rail passes through `far`, where the section's
    /// two sides are straight, so that it scales about the edge; `None` otherwise.
    pub(crate) reaches: Option<f64>,
    /// The wall past the side edge, carried on through the face; `None` where it is no plane,
    /// or the face runs on past that plane too.
    pub(crate) stop: Option<StopWall>,
}

/// A planar wall a blend's region is kept on the open side of ([`PastSide::stop`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct StopWall {
    wall: Continued,
    face: FaceId,
}

/// Each end of a convex chain, at a vertex of three edges, whose rail runs off its face `F`
/// past the far end of `F`'s side edge there (row `PF4948`; the pin's
/// `mixed_end_runs_with_ops`, #30062): the edge runs into a planar wall `g`, so the side edge
/// `F` and `g` share is concave, and `F` ends short of where the rail reaches `g`'s plane (the
/// top edge of a second wall across the corner, or `F`'s far edge). The end is then neither
/// `g`'s to trim nor a rail leaving between the edge's ends. Read in closed form from the
/// round's section: the rail is the line, or the circle about the edge's axis, through its foot.
/// Empty where there is no such end, or the round is not the crease trim's.
///
/// # Errors
///
/// [`InsertError`] only where the budget runs out or the call is stopped.
pub(crate) fn past_sides(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<PastSide>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = Flats::default();
    let mut found = Vec::new();
    for c in plan.corners() {
        if c.kind() != CornerKind::End(EndKind::RunsOut) {
            continue;
        }
        let ([e], Some(vx)) = (c.blended(), body.vertex(c.vertex())) else {
            continue;
        };
        let Some((chain, planned)) = plan
            .chains()
            .iter()
            .enumerate()
            .find(|(_, p)| p.chain().links().iter().any(|l| l.covers(*e)))
        else {
            continue;
        };
        if planned.bend() != Bend::Convex {
            continue;
        }
        let Some(ask) = asks.get(planned.ask()) else {
            continue;
        };
        let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        es.sort_unstable();
        es.dedup();
        let Some(g) = end_face(body, *e, &es) else {
            continue;
        };
        budget.charge(1)?;
        let Ok(r) = section(
            body,
            chain,
            planned.ask(),
            ask,
            *e,
            false,
            &Nets::default(),
            &mut flats,
            budget,
            cx,
        )?
        else {
            continue;
        };
        let v = c.vertex();
        let (_, feet, _) = at_end(&r, v);
        for (foot, face) in feet.into_iter().zip(r.faces) {
            let Some(run) = rail_past_side(body, &r, v, (foot, face), g, &es) else {
                continue;
            };
            let Some(end) = body.vertex(run.far).map(scx_brep::Vertex::point) else {
                continue;
            };
            let straight = r.walls.iter().all(Option::is_none) && r.taper.is_none();
            found.push(PastSide {
                overflow: Overflow::End {
                    chain,
                    vertex: v,
                    face: g,
                    met: Some(run.across),
                },
                edge: *e,
                vertex: v,
                ask: planned.ask(),
                face,
                across: run.across,
                far: end,
                at: run.at,
                reaches: straight
                    .then(|| reaches(&r, vx.point(), foot, end))
                    .flatten(),
                stop: stop_wall(body, face, run.wall, end, tol),
            });
        }
    }
    Ok(found)
}

/// A side edge a rail runs past the far end of ([`rail_past_side`]), and what lies there: one
/// rail of one round at one of its ends, so what it admits is admitted for these alone.
#[derive(Debug, Clone, Copy)]
struct SideRun {
    /// The side's edge at the round's end.
    side: EdgeId,
    /// The side's far end.
    far: VertexId,
    /// The edge of the rail's face past `far`, the one the rail leaves it across.
    across: EdgeId,
    /// The face across it.
    wall: FaceId,
    /// Where the rail meets the end face's plane.
    at: Point3,
}

/// Where the rail through `foot` on `face` from `r`'s end `v` runs past the side edge `face`
/// shares there with the planar end face `g` the edge runs into. `None` where it does not, `g`
/// faces the way the edge runs out, or the way on across the side's far end is not one edge
/// between `face` and one other (a face whose boundary passes that vertex twice).
fn rail_past_side(
    body: &Brep,
    r: &Round,
    v: VertexId,
    (foot, face): (Vec3, FaceId),
    g: FaceId,
    es: &[EdgeId],
) -> Option<SideRun> {
    let pv = body.vertex(v)?.point();
    let n = crate::runout::outward(body, g)?;
    let (d, _, _) = at_end(r, v);
    // the wall faces the chain: the edge runs into it
    if n.dot(d).partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let (side, far, last) = side_run(body, v, face, g, es)?;
    let along = body.vertex(far)?.point() - pv;
    let at = rail_on_plane(r, d, pv, foot, n)?;
    if (at - pv).dot(along) <= along.dot(along) {
        return None;
    }
    let mut on: Vec<EdgeId> = body
        .vertex(far)?
        .edges()
        .filter(|x| x.id() != last && x.fins().any(|f| f.face == face))
        .map(scx_brep::Edge::id)
        .collect();
    on.sort_unstable();
    on.dedup();
    let [across] = on[..] else {
        return None;
    };
    let mut faces = body.edge(across)?.fins().map(|f| f.face);
    let (Some(a), Some(b), None) = (faces.next(), faces.next(), faces.next()) else {
        return None;
    };
    let wall = if a == face { b } else { a };
    (wall != face).then_some(SideRun {
        side,
        far,
        across,
        wall,
        at,
    })
}

/// The part of `r`'s size at which its rail, `foot` from the edge's point `pv`, passes through
/// `q` on the same face: the section scales about the edge, so it is `q`'s distance in from the
/// edge over the foot's. About an axis the distances are those of the section's plane.
fn reaches(r: &Round, pv: Point3, foot: Vec3, q: Point3) -> Option<f64> {
    let u = unit(foot)?;
    let w = match r.turned {
        None => q - pv,
        Some(t) => {
            let polar = |p: Point3| {
                let c = p - t.centre;
                let h = c.dot(t.axis);
                ((c - t.axis * h).length(), h)
            };
            let ((r0, h0), (r1, h1)) = (polar(pv), polar(q));
            let c = pv - t.centre;
            unit(c - t.axis * c.dot(t.axis))? * (r1 - r0) + t.axis * (h1 - h0)
        }
    };
    let x = w.dot(u) / foot.length();
    (x.is_finite() && x > 0.0).then_some(x)
}

/// The plane of the wall `w` past `face`'s corner `far`, a blend that stops on it is kept on
/// the open side of. `None` for another kind of wall, or where `face` is not proved to lie on
/// the plane's open side: cut there, the region would leave a band the wall does not stand
/// over. A planar face reaches no farther along the plane's normal than its boundary, whose
/// extremes are read to half of `tol` ([`scx_curve::AxialRange`]); a curved one is not read.
fn stop_wall(body: &Brep, face: FaceId, w: FaceId, far: Point3, tol: f64) -> Option<StopWall> {
    let is_plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    if !(is_plane(w) && is_plane(face)) {
        return None;
    }
    let open = crate::runout::outward(body, w)?;
    let mut reach = scx_curve::AxialRange::new(far, open.normalized()?, 0.5 * tol)?;
    for u in body.face(face)?.uses() {
        let e = body.edge(u.record().edge)?;
        match e.shape() {
            EdgeShape::Curve { curve, interval } => reach.add(curve, *interval)?,
            EdgeShape::Collapsed => reach.add_point(e.start().point())?,
        }
    }
    held_open(reach, tol).then_some(StopWall {
        wall: Continued::Plane {
            at: far,
            normal: -open,
        },
        face: w,
    })
}

/// Whether the curves `reach` holds, read along a wall's outward normal from a point of it to
/// half of `tol`, are proved to stay on its open side, within `tol`.
fn held_open(reach: scx_curve::AxialRange, tol: f64) -> bool {
    reach
        .extent()
        .is_some_and(|x| x.within_tolerance && x.range[0] >= -0.5 * tol)
}

/// The stretch of `r`'s rail `k` that `curve` over `interval` lies along, within `tol` at every
/// point: the distances of its ends along the rail's line, or their angles about the edge's
/// axis from the edge's start. `None` where it is not proved along it: for a line, its hull is
/// bounded ([`Curve::farthest_from_segment`]), for a circle about an axis, a coaxial circle's
/// frame; a curve that only crosses or touches the rail is along none of it.
fn along_rail(
    r: &Round,
    k: usize,
    curve: &Curve,
    interval: Extent1d,
    tol: f64,
) -> Option<[f64; 2]> {
    // a law's rails are no copies of the edge
    if r.taper.is_some() {
        return None;
    }
    let o = r.start + *r.feet.get(k)?;
    let (lo, hi) = (interval.min(), interval.max());
    let Some(t) = r.turned else {
        let u = unit(r.dir)?;
        let at = |s: f64| (curve.point(s) - o).dot(u);
        let (a, b) = (at(lo), at(hi));
        let far = curve.farthest_from_segment(lo, hi, o + u * a, o + u * b)?;
        return (far <= tol).then_some([a.min(b), a.max(b)]);
    };
    let Curve::Circle(c) = curve else {
        return None;
    };
    let split = |w: Vec3| {
        let h = w.dot(t.axis);
        (w - t.axis * h, h)
    };
    let (out, height) = split(o - t.centre);
    let (off, h) = split(c.frame().origin() - t.centre);
    let z: Vec3 = c.frame().z().into();
    let (rail, radius) = (out.length(), c.radius().mm());
    // the farthest a point of the circle stands off the rail's
    let far = off.length()
        + (h - height).abs()
        + (radius - rail).abs()
        + radius * z.cross(t.axis).length();
    if far.is_nan() || far > tol {
        return None;
    }
    let x = unit(out)?;
    let (p, _) = split(c.point(lo) - t.centre);
    let a = fmath::atan2(p.dot(t.axis.cross(x)), p.dot(x));
    let b = a + (hi - lo) * c.sense().sign() * z.dot(t.axis).signum();
    Some([a.min(b), a.max(b)])
}

/// Where the point `p` lies along `r`'s rail `k`, as [`along_rail`] measures it, and the radius
/// its angles are read at (1 for a length).
fn at_on_rail(r: &Round, k: usize, p: Point3) -> Option<(f64, f64)> {
    let o = r.start + *r.feet.get(k)?;
    let Some(t) = r.turned else {
        return Some(((p - o).dot(unit(r.dir)?), 1.0));
    };
    let flat = |w: Vec3| w - t.axis * w.dot(t.axis);
    let (out, w) = (flat(o - t.centre), flat(p - t.centre));
    let x = unit(out)?;
    let angle = fmath::atan2(w.dot(t.axis.cross(x)), w.dot(x));
    Some((angle, out.length()))
}

/// `a` as the angle a whole number of turns off it that is nearest `to`; a length as it is.
fn unwound(r: &Round, a: f64, to: f64) -> f64 {
    if r.turned.is_none() {
        return a;
    }
    a + ((to - a) / std::f64::consts::TAU).round() * std::f64::consts::TAU
}

/// Whether the stretch `met` of `r`'s rail is covered, but for gaps under `tol` (measured at
/// the radius `rho`), by the stretches `held` of its run together ([`on_run`]), in any order.
/// About an axis `met` is read to whole turns: any copy of it covered will do. One of `held`
/// must overlap that copy: a stretch shorter than `tol` is all gap, and nothing held is there.
fn rail_covered(r: &Round, met: [f64; 2], held: &[[f64; 2]], rho: f64, tol: f64) -> bool {
    let mut held = held.to_vec();
    held.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let turns = if r.turned.is_some() { -3..=3 } else { 0..=0 };
    turns.into_iter().any(|n| {
        let met = met.map(|x| x + f64::from(n) * std::f64::consts::TAU);
        let mut reached = met[0];
        for [lo, hi] in &held {
            if (lo - reached) * rho > tol {
                break;
            }
            reached = reached.max(*hi);
        }
        let on_held = held.iter().any(|h| h[0].max(met[0]) < h[1].min(met[1]));
        on_held && (met[1] - reached) * rho <= tol
    })
}

/// What of the stretch `h` of `r`'s rail lies on its run `run`: about an axis `h` is read to whole
/// turns, and each copy of it is cut to the run.
fn on_run(r: &Round, h: [f64; 2], run: [f64; 2]) -> impl Iterator<Item = [f64; 2]> {
    let turns = if r.turned.is_some() { -3..=3 } else { 0..=0 };
    turns.into_iter().filter_map(move |n| {
        let turn = f64::from(n) * std::f64::consts::TAU;
        let cut = [(h[0] + turn).max(run[0]), (h[1] + turn).min(run[1])];
        (cut[0] < cut[1]).then_some(cut)
    })
}

/// Where a rail of a round ends ([`rail_end`]).
struct RailEnd {
    /// How far along the rail from the edge's start, as [`along_rail`] measures it: below 0 where
    /// the rail runs on past the start.
    at: f64,
    /// The planar end face.
    wall: FaceId,
    /// The edges at the end's vertex.
    es: Vec<EdgeId>,
}

/// Where `r`'s rail `k` ends at its end `v`: on the plane of the end face there, from the foot of
/// the section at `v` on where that foot stands on the edge's side of the plane, and back where it
/// is past it. `None` where that is not read: the end face is not one plane, the plane runs along
/// the edge or the rail, or the nearest of the points where the plane cuts the rail's circle is
/// the other way.
fn rail_end(body: &Brep, r: &Round, k: usize, v: VertexId, tol: f64) -> Option<RailEnd> {
    let vx = body.vertex(v)?;
    let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    let (d, feet, _) = at_end(r, v);
    let foot = *feet.get(k)?;
    let wall = end_face(body, r.edge, &es)?;
    let n = crate::runout::outward(body, wall)?;
    let into = n.dot(d);
    if into.is_nan() || into.abs() <= 1e-6 {
        return None;
    }
    // the section's own foot, and the plane's cut nearest to it
    let nominal = match r.turned {
        Some(t) => t.angle(r, v),
        None => at_on_rail(r, k, vx.point() + foot)?.0,
    };
    let hit = rail_on_plane(r, d, vx.point(), foot, n)?;
    let (at, rho) = at_on_rail(r, k, hit)?;
    let at = unwound(r, at, nominal);
    let on = if r.ends[0] == v {
        nominal - at
    } else {
        at - nominal
    };
    let short = n.dot(foot) * into;
    (on.abs() * rho <= tol || on * short > 0.0).then_some(RailEnd { at, wall, es })
}

/// The stretches of `r`'s rail `k` on which its face may give way to the face `g`: those of the
/// edges the two share, as far as the rail runs ([`rail_end`] at both ends, or the whole circle);
/// and past one whose end is the corner the rail leaves its own face at beside a side edge
/// ([`rail_past_side`]), on to where the rail ends. None where the rail's run is not known.
fn shared_on_rail(body: &Brep, r: &Round, k: usize, g: FaceId, tol: f64) -> Vec<[f64; 2]> {
    let Some(&f) = r.faces.get(k) else {
        return Vec::new();
    };
    let shared: Vec<([f64; 2], [VertexId; 2])> = body
        .face(f)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| e.id() != r.edge && e.fins().any(|x| x.face == g))
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some((along_rail(r, k, curve, *interval, tol)?, e.ends()))
            }
            EdgeShape::Collapsed => None,
        })
        .collect();
    let tau = std::f64::consts::TAU;
    if r.turned.is_some_and(|t| t.whole) {
        // every angle [`along_rail`] reads lies in these turns
        let run = [-tau, 2.0 * tau];
        return shared
            .iter()
            .flat_map(|(h, _)| on_run(r, *h, run))
            .collect();
    }
    // the round of several arcs keeps the ends of the one it was read from
    if !r.arcs.is_empty() {
        return Vec::new();
    }
    let ends = r.ends.map(|v| rail_end(body, r, k, v, tol));
    let [Some(first), Some(last)] = &ends else {
        return Vec::new();
    };
    let run = [first.at, last.at];
    if run[0].partial_cmp(&run[1]) != Some(std::cmp::Ordering::Less)
        || r.turned.is_some() && run[1] - run[0] > tau
    {
        return Vec::new();
    }
    let held: Vec<[f64; 2]> = shared
        .iter()
        .flat_map(|(h, _)| on_run(r, *h, run))
        .collect();
    let mut past = Vec::new();
    for (k_end, (v, end)) in r.ends.into_iter().zip([first, last]).enumerate() {
        let across = at_end(r, v)
            .1
            .get(k)
            .and_then(|foot| rail_past_side(body, r, v, (*foot, f), end.wall, &end.es))
            .and_then(|side| body.edge(side.across))
            .map(scx_brep::Edge::ends);
        for w in across.into_iter().flatten() {
            // the corner a shared edge ends at, where what the run keeps of it ends too
            if !shared.iter().any(|(_, ends)| ends.contains(&w)) {
                continue;
            }
            let Some((at, rho)) = body.vertex(w).and_then(|w| at_on_rail(r, k, w.point())) else {
                continue;
            };
            let near = held
                .iter()
                .filter_map(|h| h.get(k_end).copied())
                .find(|x| (unwound(r, at, *x) - x).abs() * rho <= tol);
            past.extend(near.map(|corner| {
                if k_end == 0 {
                    [run[0], corner]
                } else {
                    [corner, run[1]]
                }
            }));
        }
    }
    held.into_iter().chain(past).collect()
}

/// Whether a blend's face meets the face `g` of `body` only where its rail ends on `g`: a
/// chamfer as wide as the wall its face crosses uses that face up there and ends on the face
/// beyond (row PF4948). `contacts` are the edges of the result `g` shares with a made face,
/// each with the blended edge that face is of: every one of them must lie along a rail of that
/// edge's own round, wholly on what the rail's face gives way to `g` on ([`shared_on_rail`]).
/// Any other is an opening the region broke into, whichever else there are.
fn ends_on_rail(
    body: &Brep,
    rounds: &[Round],
    g: FaceId,
    contacts: &[(EdgeId, scx_brep::Edge<'_>)],
) -> bool {
    let tol = body.resolution().approx().mm();
    contacts.iter().all(|(of, e)| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        rounds
            .iter()
            .filter(|r| r.edge == *of || r.arcs.iter().any(|(_, e, _)| e == of))
            .any(|r| {
                (0..r.faces.len()).any(|k| {
                    along_rail(r, k, curve, *interval, tol)
                        .zip(at_on_rail(r, k, r.start))
                        .is_some_and(|(met, (_, rho))| {
                            let held = shared_on_rail(body, r, k, g, tol);
                            rail_covered(r, met, &held, rho, tol)
                        })
                })
            })
    })
}

/// The far end of the run of edges faces `f` and `g` share from the vertex `v` (its edges
/// `es`), between the run's first edge and its last: a side edge split at vertices is one side
/// (the pin's `side_run`). `None` where they share none at `v`, the run closes on itself, or it
/// goes on more than one way.
fn side_run(
    body: &Brep,
    v: VertexId,
    f: FaceId,
    g: FaceId,
    es: &[EdgeId],
) -> Option<(EdgeId, VertexId, EdgeId)> {
    let shared = |e: EdgeId| {
        body.edge(e)
            .is_some_and(|e| e.fins().any(|x| x.face == f) && e.fins().any(|x| x.face == g))
    };
    let first = es.iter().copied().find(|&e| shared(e))?;
    let mut last = first;
    let mut at = v;
    let mut seen = vec![v];
    loop {
        let [a, b] = body.edge(last)?.ends();
        at = if a == at { b } else { a };
        if seen.contains(&at) {
            return None;
        }
        seen.push(at);
        let mut next: Vec<EdgeId> = body
            .vertex(at)?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| e != last && shared(e))
            .collect();
        next.sort_unstable();
        next.dedup();
        match next[..] {
            [] => return Some((first, at, last)),
            [e] => last = e,
            _ => return None,
        }
    }
}

/// The side edges the turned round `r`'s rails run past ([`rail_past_side`]) at its end `only`,
/// or at both. The edge runs into the wall there and the region is cut on the wall's plane, its
/// open side kept: run on past the end to reach that plane, it takes nothing of the part behind
/// the wall, though the side edge is concave.
fn side_runs_past(body: &Brep, r: &Round, only: Option<VertexId>) -> Vec<SideRun> {
    let mut out = Vec::new();
    if r.turned.is_none() {
        return out;
    }
    for v in r.ends {
        if only.is_some_and(|x| x != v) {
            continue;
        }
        let mut es: Vec<EdgeId> = body
            .vertex(v)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
            .map(scx_brep::Edge::id)
            .collect();
        es.sort_unstable();
        es.dedup();
        let Some(g) = end_face(body, r.edge, &es) else {
            continue;
        };
        for at in at_end(r, v).1.into_iter().zip(r.faces) {
            out.extend(rail_past_side(body, r, v, at, g, &es));
        }
    }
    out
}

/// Where the rail of `r` through `foot` from its end `pv` meets the plane through `pv` with
/// normal `n`, the nearest to the foot: on the rail's line along `d`, or its circle about the
/// edge's axis. `None` where it does not, or lies along the plane.
fn rail_on_plane(r: &Round, d: Vec3, pv: Point3, foot: Vec3, n: Vec3) -> Option<Point3> {
    let start = pv + foot;
    let Some(t) = r.turned else {
        let s = n.dot(d);
        return (s.abs() > 1e-6).then(|| start - d * (n.dot(foot) / s));
    };
    let centre = t.centre + t.axis * (start - t.centre).dot(t.axis);
    let u = start - centre;
    let w = t.axis.cross(u);
    // n . (centre + u cos a + w sin a - pv) = 0
    let (p, q, k) = (n.dot(u), n.dot(w), n.dot(pv - centre));
    let size = (p * p + q * q).sqrt();
    if size.is_nan() || size <= 0.0 || k.abs() > size {
        return None;
    }
    let (mid, half) = (fmath::atan2(q, p), fmath::acos(k / size));
    [mid - half, mid + half]
        .into_iter()
        .map(|a| centre + u * fmath::cos(a) + w * fmath::sin(a))
        .min_by(|a, b| (*a - start).length().total_cmp(&(*b - start).length()))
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
pub(crate) const fn overflow_chain(o: &Overflow) -> usize {
    match *o {
        Overflow::Leaves { chain, .. }
        | Overflow::Off { chain, .. }
        | Overflow::Unsettled { chain, .. }
        | Overflow::End { chain, .. }
        | Overflow::Crosses { chain, .. }
        | Overflow::UsesUp { chain, .. }
        | Overflow::Touches { chain, .. }
        | Overflow::Cusp { chain, .. } => chain,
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
/// Asked too of a leave at a low or narrow end (row `PF12152`): a chain's link along a rim that is no
/// line or circle, an edge that starts at a smooth corner, two rounds that meet where the arc between
/// them is used up. There the part is filled out at that end
/// ([`crate::past_opening::past_bevel`]).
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
    match cut_rounds(
        body,
        plan,
        asks,
        overflow,
        (Entry::Overflow, &[], &[]),
        budget,
        cx,
    ) {
        // a cone wall's refusal may still be built by [`crate::cone_wall`] ([`crease`])
        Ok(_)
        | Err(InsertError::Unrolled {
            why: RollWhy::ConeWall { .. } | RollWhy::TracedWall { .. },
            ..
        }) => Ok(false),
        // a round's section is read of one edge: a chain with an edge in two pieces across a
        // seam is not the crease trim's either, and the leave runs out as beside a whole edge
        // (row PF11507)
        Err(
            InsertError::Unrolled { .. }
            | InsertError::Plan(PlanError::Trace {
                cause: crate::TraceError::SeveralEdges { .. },
                ..
            }),
        ) => Ok(true),
        Err(e) => Err(e),
    }
}

/// The crease trim's rounds and their end cuts, every check of them passed ([`prepare`]'s
/// first half).
struct Cuts {
    rounds: Vec<Round>,
    ends_of: Vec<[Option<Cut>; 2]>,
    /// The rounds' ends on the closed form of a net end face ([`held_cut`]).
    net_ends: Vec<NetEnd>,
    /// The walls each round's region is kept behind, by round ([`fill_walls`]).
    walls_of: Vec<Vec<FillWall>>,
    flats: Flats,
    fill: bool,
    /// A chain whose round is off a face another chain rounds: the regions are proved apart.
    near: Option<usize>,
    /// Where a concave round runs on smoothly into the next ([`sides::plain_joins`]).
    joins: BTreeSet<VertexId>,
    /// The rounds whose region runs on past an end on several faces, with where it may stand there
    /// ([`over_ends`]).
    several_of: BTreeMap<usize, Vec<over_ends::Reach>>,
}

/// Whether `planned` is a chamfer of one open straight edge and `face`, which its section
/// found no plane, a NURBS wall ([`crate::cone_wall`] traces it on itself).
fn lone_chamfer(
    body: &Brep,
    planned: &crate::Planned,
    ask: &BlendAsk,
    face: FaceId,
    tol: f64,
) -> bool {
    let [link] = planned.chain().links() else {
        return false;
    };
    let straight = (link.pieces().single())
        .and_then(|e| body.edge(e))
        .is_some_and(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => line_of(curve, *interval, tol).is_some(),
            EdgeShape::Collapsed => false,
        });
    straight
        && !planned.chain().is_closed()
        && ask.section == Section::Chord
        // distances along the faces, which the trace holds; an angle and offsets it does not
        && matches!(
            ask.size,
            Size::Chamfer(crate::Chamfer::Equal(_) | crate::Chamfer::Distances { .. })
        )
        && body
            .face(face)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// The face beside the straight edge `edge`, a net read as a plane ([`Flats::plane`]), whose
/// plane stands more than half the tolerance off the edge (row `PF8120`): the net bows between its
/// edges, and the face put on that plane does not keep them (`flat::edges_stay` holds them to that).
fn off_its_plane(
    body: &Brep,
    edge: EdgeId,
    flats: &mut Flats,
    chain: usize,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<FaceId>, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    if line_of(curve, *interval, tol).is_none() {
        return Ok(None);
    }
    let ends = [curve.point(interval.min()), curve.point(interval.max())];
    for face in e.fins().map(|x| x.face) {
        let net = body
            .face(face)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
        if !net {
            continue;
        }
        let Some(p) = flats.plane(body, face, chain, budget, cx)? else {
            continue;
        };
        let z: Vec3 = p.frame().z().into();
        let off = |x: &Point3| (*x - p.frame().origin()).dot(z).abs();
        if ends.iter().any(|x| off(x) > 0.5 * tol) {
            return Ok(Some(face));
        }
    }
    Ok(None)
}

/// The most whole rims that cross and are cut together (#649): three on either of two flats. A longer
/// call is not read for them, so that no flat of it costs a pass over all its rounds.
pub(crate) const MOST_RIMS: usize = 6;

/// Before the asks are parted, whether the rounds of whole rims that cross must go to the crease
/// trim together (#649), with those of the other end. Only the asks whose first foot is off the
/// flat would go first. Read the same sections as [`cut_rounds`] without building the blends.
///
/// # Errors
///
/// A failed section read, a spent budget or a stop.
pub(crate) fn rims_meet(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let count = plan.chains().len();
    if !(2..=MOST_RIMS).contains(&count)
        || !(2..=count).contains(&asks.len())
        || !asks
            .iter()
            .all(|a| a.section == Section::Circle && matches!(a.size, Size::Radius(_)))
    {
        return Ok(false);
    }
    // the picks' own edges first, each a whole circle: a plan of anything else is not walked
    let single = |c: &crate::plan::Planned| {
        let [link] = c.chain().links() else {
            return None;
        };
        let e = link.pieces().single()?;
        let whole = c.bend() == Bend::Convex
            && c.chain().is_closed()
            && matches!(
                body.edge(e)?.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            );
        whole.then_some((c.ask(), e, body.edge_face_pair(e)?))
    };
    let Some(rims) = plan.chains().iter().map(single).collect::<Option<Vec<_>>>() else {
        return Ok(false);
    };
    // each rim's flat: its other face is a cylinder
    let flat = |pair: &[FaceId; 2]| {
        let mut sides = pair
            .iter()
            .map(|&f| (f, body.face(f).map(scx_brep::Face::surface)));
        match (sides.next()?, sides.next()?) {
            ((flat, Some(Surface::Plane(_))), (_, Some(Surface::Cylinder(_))))
            | ((_, Some(Surface::Cylinder(_))), (flat, Some(Surface::Plane(_)))) => Some(flat),
            _ => None,
        }
    };
    let Some(flats_of) = rims.iter().map(|r| flat(&r.2)).collect::<Option<Vec<_>>>() else {
        return Ok(false);
    };
    // the rims whose rounds are off their flat, as the plan names them
    let mut off = vec![false; count];
    for o in plan.overflows() {
        cx.stop.check()?;
        budget.charge(1)?;
        match *o {
            Overflow::Off { chain, edge, face }
                if rims.get(chain).is_some_and(|r| r.1 == edge)
                    && flats_of.get(chain) == Some(&face)
                    && off.get(chain) == Some(&false) =>
            {
                if let Some(slot) = off.get_mut(chain) {
                    *slot = true;
                }
            }
            Overflow::Leaves { .. } => {}
            _ => return Ok(false),
        }
    }
    let mut named: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (&face, _) in flats_of.iter().zip(&off).filter(|(_, off)| **off) {
        *named.entry(face).or_default() += 1;
    }
    // With both feet off, the two already go first together. A run may name many leaves.
    let waits =
        |(face, off): (&FaceId, &usize)| flats_of.iter().filter(|f| *f == face).count() > *off;
    if !named.iter().any(waits) {
        return Ok(false);
    }
    let mut rounds = Vec::with_capacity(count);
    let mut flats = Flats::default();
    for (i, (((a, edge, _), &face), &off)) in rims.into_iter().zip(&flats_of).zip(&off).enumerate()
    {
        let Some(ask) = asks.get(a) else {
            return Ok(false);
        };
        cx.stop.check()?;
        budget.charge(1)?;
        let mut r = match section(
            body,
            i,
            a,
            ask,
            edge,
            false,
            &Nets::default(),
            &mut flats,
            budget,
            cx,
        ) {
            Ok(Ok(r)) => r,
            Ok(Err(_)) => return Ok(false),
            // Reading either face can spend the last unit. The precheck reports
            // that halt just as it does when walking the walls below.
            Err(InsertError::Plan(PlanError::Exhausted(x))) => {
                return Err(InsertError::Exhausted(x));
            }
            Err(InsertError::Plan(PlanError::Stopped)) => return Err(InsertError::Stopped),
            Err(e) => return Err(e),
        };
        // the plan names the flat itself, and a whole circle has no join to run on across
        let named = r.faces.map(|f| off && f == face);
        r.off = other_side_off(body, &r, named, ask, budget, cx)?;
        rounds.push(r);
    }
    let zone = cx.doc.resolution().zone().mm();
    // (a rim alone on its flat is cut as it is by itself)
    let with_others = |f: &FaceId| flats_of.iter().filter(|g| *g == f).count() > 1;
    for &face in named.keys().filter(|f| with_others(f)) {
        if returning_rims(body, &rounds, face, zone, budget, cx.stop)? != Some(true)
            || !walls_past(body, &rounds, face, zone, budget, cx.stop)?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A whole rim round a plane face, its wall a cylinder square to the plane, as [`returning_rims`] reads
/// it.
struct FlatRim {
    centre: Point3,
    radius: f64,
    /// How far its cut comes in over the plane.
    size: f64,
    /// The plane face is within the rim: a disc's, not a hole's.
    outer: bool,
    /// Its rail starts off the plane face.
    off: bool,
}

impl FlatRim {
    fn of(body: &Brep, r: &Round, face: FaceId) -> Option<Self> {
        let Surface::Plane(plane) = body.face(face)?.surface() else {
            return None;
        };
        let t = r.turned.filter(|t| t.whole)?;
        let size = r.circle.map(|(_, radius)| radius).or(r.equal_chamfer)?;
        let k = r.faces.iter().position(|&f| f == face)?;
        let Surface::Cylinder(c) = body.face(*r.faces.get(1 - k)?)?.surface() else {
            return None;
        };
        if *r.off.get(1 - k)? || plane.frame().z().cross(*c.frame().z()).length() != 0.0 {
            return None;
        }
        let radial = between(r.start, t.centre).dot(held(*r.feet.get(k)?));
        (radial.hi < 0.0 || radial.lo > 0.0).then_some(Self {
            centre: t.centre,
            radius: t.radius,
            size,
            outer: radial.hi < 0.0,
            off: *r.off.get(k)?,
        })
    }

    /// How thick the wall between the two rims is where it is thinnest, on the line of centres, and for a
    /// disc's rim and a hole's in it how wide the flat is at the other end.
    fn walls(&self, other: &Self) -> (Ivl, Option<Ivl>) {
        let distance = between(self.centre, other.centre).norm_squared().sqrt();
        let (r, s) = (Ivl::from(self.radius), Ivl::from(other.radius));
        match (self.outer, other.outer) {
            (true, _) => (r - s - distance, Some(r - s + distance)),
            (false, true) => (s - r - distance, Some(s - r + distance)),
            (false, false) => (distance - r - s, None),
        }
    }

    /// Whether the cuts of the two cross, `Some(false)` where they are clear of one another. `None` where
    /// they touch, where the walls do, and where the two together leave no flat at the wide end.
    fn crosses(&self, other: &Self, zone: f64) -> Option<bool> {
        let (thin, wide) = self.walls(other);
        let (r, s) = (Ivl::from(self.size), Ivl::from(other.size));
        let (both, margin) = (r + s, Ivl::from(zone));
        if thin.lo > (both + margin).hi {
            return Some(false);
        }
        let flat = wide.is_none_or(|wide| {
            let (disc, hole) = if self.outer {
                (self, other)
            } else {
                (other, self)
            };
            let rail = Ivl::from(disc.radius) - Ivl::from(disc.size);
            // For unequal sizes also check that the outer rail has not shrunk clear of the bore on its
            // near side.
            let distance = between(disc.centre, hole.centre).norm_squared().sqrt();
            wide.lo > (both + margin).hi
                && rail.lo > zone
                && (r == s || (rail + Ivl::from(hole.radius) - distance).lo > zone)
        });
        (thin.lo > zone && thin.hi < (both - margin).lo && flat).then_some(true)
    }
}

/// Whether two or three whole rims of the plane face `face` come back to it though their cuts cross
/// (#649, row `PF9841`): a disc's and a hole's off its centre, which cross at the thin end and leave flat
/// between them at the wide end, two holes' side by side, or either beside a third. A closed rail that
/// starts off the flat there comes back to it, and the regions are the ones taken away where the first
/// stations lie on the flat and the trace records two leaves: none has end cuts to be parted at in
/// [`all_apart`]. A rail off the flat at its start has to reach another rim, or touch it, one of these or
/// one left sharp ([`over_sharp_rim`]): it is off for no other reason. The walls are cylinders square to
/// the face, and [`walls_past`] checks their depth. The rounds of other flats are clear of them
/// ([`beyond_flat`]).
///
/// `Some(false)` where every two of them are clear of each other, which is proof enough that their regions
/// are apart: a rail may be off the flat over a sharp rim all the same. `None` where any of this is not so.
///
/// # Errors
///
/// A spent budget or a stop, in the search for a sharp rim.
fn returning_rims(
    body: &Brep,
    rounds: &[Round],
    face: FaceId,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    if rounds.len() > MOST_RIMS {
        return Ok(None);
    }
    let (on, away): (Vec<&Round>, Vec<&Round>) =
        rounds.iter().partition(|r| r.faces.contains(&face));
    let Some(first) = on.first().filter(|_| (2..=3).contains(&on.len())) else {
        return Ok(None);
    };
    // On square walls equal chamfers have the same insets as rounds of that radius. The sections
    // remain chords: two cones meet in a ridge. Keep mixed sections and unequal chamfers out.
    if on.iter().any(|r| r.equal_chamfer != first.equal_chamfer) {
        return Ok(None);
    }
    let Some(rims) = (on.iter().map(|r| FlatRim::of(body, r, face))).collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    let discs = rims.iter().filter(|r| r.outer).count();
    if discs > 1 {
        return Ok(None);
    }
    let sharp = |e: EdgeId| on.iter().all(|r| r.edge != e);
    let mut crossing = false;
    for (i, a) in rims.iter().enumerate() {
        for b in rims.iter().skip(i + 1) {
            let Some(crosses) = a.crosses(b, zone) else {
                return Ok(None);
            };
            crossing |= crosses;
        }
        let margin = Ivl::from(zone);
        let reaches =
            |(j, b): (usize, &FlatRim)| i != j && a.walls(b).0.hi < (Ivl::from(a.size) + margin).lo;
        if a.off
            && !rims.iter().enumerate().any(reaches)
            && !over_sharp_rim(body, a, (face, zone), sharp, budget, stop)?
        {
            return Ok(None);
        }
    }
    // the chamfers of holes alone go together only where they are clear
    let kept = (!crossing || discs > 0 || first.equal_chamfer.is_none())
        && away.iter().all(|r| beyond_flat(body, &on, r, face, zone));
    Ok(kept.then_some(crossing))
}

/// Whether the rail of `rim` reaches an edge of the plane `face` that `sharp` says is not cut: a whole
/// circle, or a line. The trace starts half round from the rim's seam, and where the flat ends short of the
/// rail there, the round is off it though it comes back (#649: two holes side by side, the one near the
/// disc's rim). A rail alone on its flat is cut there the same.
///
/// # Errors
///
/// A spent budget or a stop: every use of the face up to the edge found is charged.
fn over_sharp_rim(
    body: &Brep,
    rim: &FlatRim,
    (face, zone): (FaceId, f64),
    sharp: impl Fn(EdgeId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let own = if rim.outer { -rim.size } else { rim.size };
    let rail = Ivl::from(rim.radius) + Ivl::from(own);
    for u in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
        stop.check()?;
        budget.charge(1)?;
        let edge = u.edge();
        if !sharp(edge.id()) {
            continue;
        }
        let met = match edge.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } if edge.ends()[0] == edge.ends()[1] => {
                let apart = between(rim.centre, c.frame().origin()).norm_squared();
                let (apart, other) = (apart.sqrt(), Ivl::from(c.radius().mm()));
                apart.lo <= (rail + other).hi + zone && apart.hi >= (rail - other).mig() - zone
            }
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {
                let [a, b] = [edge.start().point(), edge.end().point()];
                near_segment(rim.centre, a, b, rail.hi + zone)
            }
            _ => false,
        };
        if met {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the round `r` of another flat, about an axis square to the plane `face`, stays on the side of
/// that plane the rounds `on` it are on, and takes nothing as near it as they reach: a disc's lower rim
/// under its upper ones (#649). Rounds of one size may come as near on a low disc: each is then what it is
/// alone, and the wall between them is a ridge. A round of a convex rim is between the heights of its edge
/// and of its feet.
fn beyond_flat(body: &Brep, on: &[&Round], r: &Round, face: FaceId, zone: f64) -> bool {
    let plane = |f: FaceId| match body.face(f)?.surface() {
        Surface::Plane(p) => Some(p.frame()),
        _ => None,
    };
    let Some(top) = plane(face) else {
        return false;
    };
    // its own flat, square to the same axis
    let level = |&f: &FaceId| {
        let own = plane(f).filter(|own| own.z().cross(*top.z()).length() == 0.0);
        own.and_then(|_| FlatRim::of(body, r, f))
    };
    let Some(rim) = r.faces.iter().find_map(level) else {
        return false;
    };
    let up = held(top.z().into());
    let edge = between(rim.centre, top.origin()).dot(up);
    let own = r.feet.map(|foot| edge + held(foot).dot(up));
    let (low, high) = own.iter().fold((edge.lo, edge.hi), |(low, high), h| {
        (low.min(h.lo), high.max(h.hi))
    });
    // how far the rounds of the plane reach from it, on their side
    let feet = on
        .iter()
        .flat_map(|o| o.feet)
        .map(|foot| held(foot).dot(up));
    let (down, over) = feet.fold((0.0_f64, 0.0_f64), |(down, over), h| {
        (down.min(h.lo), over.max(h.hi))
    });
    let size = |r: &Round| r.circle.map(|(_, radius)| radius).or(r.equal_chamfer);
    let one = on.iter().all(|o| size(o) == size(r));
    if -down > over {
        high < if one { -zone } else { down - zone }
    } else {
        low > if one { zone } else { over + zone }
    }
}

/// The rounds of whole rims that cross on one flat at unequal sizes ([`FlatRim::crosses`]), flat by flat
/// and the shallower first (#649): so they are to be cut, where in plan order the shallower may come
/// second. It leaves the other cylinder intact at the deeper round's wall contact. The deeper cut first can
/// split the opposite wall below the shallow round and leave a short span beside its seam for the second
/// Boolean to follow.
///
/// Under Sample only, none otherwise. Where proofs run the cuts stay in plan order: what stops them there is
/// two tori that nearly touch, not proved apart or crossing, and either order builds some sizes the other
/// refuses.
fn shallower_second(body: &Brep, rounds: &[Round], zone: f64, cx: &Cx<'_>) -> Vec<Vec<usize>> {
    if !cx.samples() || rounds.len() > MOST_RIMS {
        return Vec::new();
    }
    let mut flats: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (i, r) in rounds.iter().enumerate() {
        if r.circle.is_some() && r.turned.is_some_and(|t| t.whole) {
            for face in r.faces {
                flats.entry(face).or_default().push(i);
            }
        }
    }
    let by_depth = |(face, on): (FaceId, Vec<usize>)| {
        if !(2..=3).contains(&on.len()) {
            return None;
        }
        let mut rims = on
            .into_iter()
            .map(|i| Some((i, FlatRim::of(body, rounds.get(i)?, face)?)))
            .collect::<Option<Vec<_>>>()?;
        let uneven = rims.iter().enumerate().any(|(k, (_, a))| {
            let mut rest = rims.iter().skip(k + 1);
            rest.any(|(_, b)| a.size != b.size && a.crosses(b, zone) == Some(true))
        });
        rims.sort_by(|(_, a), (_, b)| a.size.total_cmp(&b.size));
        uneven.then(|| rims.into_iter().map(|(i, _)| i).collect())
    };
    flats.into_iter().filter_map(by_depth).collect()
}

/// The input rims and their start vertices beside a crossing, the nearer first.
#[derive(Clone, Copy)]
struct Ridge {
    nearest: (EdgeId, VertexId),
    other: Option<(EdgeId, VertexId)>,
}

/// Two equal rounds on a disc and a hole in it (#3604, #4243). Each tool's seam starts at its
/// rim's start, on the flat rail ([`turned_profile`]). Read where the rails cross nearest each
/// start. This chooses a cut order and a site to name if the two rounds cannot be intersected.
/// It does not move a seam or decide any contact for the Boolean.
fn order_at_ridge(
    body: &Brep,
    rounds: &[Round],
    tools: &mut [Tool],
    res: Resolution,
) -> Option<Ridge> {
    use scx_planar::loop_corner::circles_cross;
    use scx_planar::sketch_geom::Circle as RailCircle;

    let [a, b] = rounds else { return None };
    if tools.len() != 2 || a.circle?.1 != b.circle?.1 {
        return None;
    }
    let flat = a.faces.into_iter().find(|f| b.faces.contains(f))?;
    let Surface::Plane(plane) = body.face(flat)?.surface() else {
        return None;
    };
    let here = |p| {
        let local = plane.frame().to_local(p);
        Point2::new(local.x, local.y)
    };
    let read = |r: &Round| {
        let rim = FlatRim::of(body, r, flat)?;
        let k = r.faces.iter().position(|&f| f == flat)?;
        let foot = here(r.start + *r.feet.get(k)?);
        let rail = RailCircle {
            centre: here(rim.centre),
            radius: rim.radius + if rim.outer { -rim.size } else { rim.size },
        };
        let [v, w] = r.ends;
        (v == w).then_some((rim, rail, foot, (r.edge, v)))
    };
    let (a, b) = (read(a)?, read(b)?);
    let zone = res.zone().mm();
    if a.0.outer == b.0.outer || a.0.crosses(&b.0, zone) != Some(true) {
        return None;
    }
    let ((disc, outer, p, disc_seam), (_, hole, q, hole_seam), i, j) = if a.0.outer {
        (a, b, 0, 1)
    } else {
        (b, a, 1, 0)
    };
    let at_p = circles_cross(outer, hole, 0.0, p)?;
    let at_q = circles_cross(outer, hole, 0.0, q)?;
    let (s, t) = (p.distance(at_p), q.distance(at_q));
    // A start a chord d from the crossing is at most d from the other rail. On the full
    // torus of tube radius r that leaves a gap at most hypot(r, d) - r. Use this zone
    // only to recognise nearby seams. Neither test below accepts a point on a surface.
    let near = |d: f64| d * d <= zone * (2.0 * disc.size + zone);
    // The bore goes first where the disc's seam alone is near, clear of the crossing, and starts past the
    // bore's rail by less than the two rails' bounds together: its seam is then on the second tool and
    // leaves no short span on the part. Any other pair keeps the order it has. With both seams near, or the
    // disc's within the bounds of the crossing, either order builds places the other refuses, and no
    // distance read here tells which (#4589).
    let past = hole.radius - p.distance(hole.centre);
    let both_bounds = 2.0 * res.xsect().mm();
    if near(s) && !near(t) && s > both_bounds && past > 0.0 && past <= both_bounds {
        in_order(tools, &[j, i]);
    }
    // Two seams cut the same end of the ridge only where both starts stand past the
    // other's rail at the same crossing. The two calls above choose from the same
    // pair of points, so compare the choices exactly.
    let both =
        near(s.max(t)) && at_p == at_q && past > 0.0 && q.distance(outer.centre) > outer.radius;
    let (nearest, other) = if s <= t {
        (disc_seam, hole_seam)
    } else {
        (hole_seam, disc_seam)
    };
    near(s.min(t)).then_some(Ridge {
        nearest,
        other: both.then_some(other),
    })
}

/// The two round faces could not be intersected, or the loop on the first wound round
/// its seam. Check the faces against the tools: a torus elsewhere on the part keeps the
/// Boolean's own cause. With both seams at the crossing any cause is told at them. A stop
/// or a spent budget never is.
fn ridge_pair(ridge: Ridge, e: &BooleanError, changes: Option<&Changes>, tools: &[Tool]) -> bool {
    use scx_boolean::{BooleanDefect, BooleanUnsupported};
    use scx_ssi::SsiError;
    use scx_surface::SurfaceKind::Torus;

    // Both seams cut the ridge at this crossing: the span between them can be shorter than its own
    // recorded accuracy, or left undecided (#4243), and the Boolean names no edge there. The rails
    // cross and leave flat between them, so the size is not the reason, whatever the cause is.
    if ridge.other.is_some() {
        return !matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted);
    }
    let [first, second] = tools else { return false };
    let on_first = |face| {
        let Some(from) = changes.and_then(|c| c.faces.origins(face)) else {
            return false;
        };
        first
            .rounds()
            .any(|(f, _)| from.contains(Origin::Operand(Operand::from_raw(1), Entity::Face(f))))
    };
    match e {
        BooleanError::Unsupported(BooleanUnsupported::SsiPair {
            a,
            b,
            kinds: [Torus, Torus],
            cause: SsiError::Uncertified { .. } | SsiError::Unresolved { .. },
        }) => on_first(*a) && second.rounds().any(|(f, _)| f == *b),
        BooleanError::Defect(BooleanDefect::Loops {
            operand,
            face,
            cause: "pcurve_loop_winds",
        }) => operand.index() == 0 && on_first(*face),
        _ => false,
    }
}

/// Puts the tools of `order`'s rounds in that order, in the places they have among `tools`. Only the tools
/// change places: each still names its own round in the plan. A round cut with others stays where it is, and
/// so do the rest.
fn in_order(tools: &mut [Tool], order: &[usize]) {
    let of = |tools: &[Tool], i: usize| tools.iter().position(|t| t.members == [i]);
    let slots: Option<Vec<usize>> = order.iter().map(|&i| of(tools, i)).collect();
    let Some(mut slots) = slots else { return };
    slots.sort_unstable();
    for (&i, slot) in order.iter().zip(slots) {
        if let Some(now) = of(tools, i) {
            tools.swap(now, slot);
        }
    }
}

/// Whether the wall of each of `rounds` at the plane `face` reaches down past the round's foot all
/// round: every edge of it but the rim and its seam is further than that from the plane. A floor, a
/// step or a slanted bottom above it needs end checks of its own. Every use visited is charged and
/// polls the stop, and a curve read by pieces is charged those besides.
///
/// # Errors
///
/// A spent budget or a stop.
fn walls_past(
    body: &Brep,
    rounds: &[Round],
    face: FaceId,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(Surface::Plane(plane)) = body.face(face).map(scx_brep::Face::surface) else {
        return Ok(false);
    };
    let top = plane.frame();
    for r in rounds {
        // (one of another flat, [`beyond_flat`])
        let Some(k) = r.faces.iter().position(|&f| f == face) else {
            continue;
        };
        let (Some(wall), Some(foot)) = (
            r.faces.get(1 - k).and_then(|f| body.face(*f)),
            r.feet.get(1 - k),
        ) else {
            return Ok(false);
        };
        // A chord has no ball. Bound the depth by the actual setback on this wall.
        let size = match r.circle {
            Some((_, radius)) => radius,
            None => held(*foot).norm_squared().sqrt().hi,
        };
        let below = foot.dot(Vec3::from(top.z())) < 0.0;
        for e in wall.uses().map(scx_brep::Use::edge) {
            // before anything of the use is read, whether it counts or not
            stop.check()?;
            budget.charge(1)?;
            let seam = body.edge_face_pair(e.id()).is_some_and(|[f, g]| f == g);
            if e.id() == r.edge || seam {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(false);
            };
            let reach =
                match curve.heights_over(*interval, top.origin(), top.z(), zone, budget, stop) {
                    Ok(Some(h)) => h,
                    Err(CurveError::Exhausted(x)) => {
                        return Err(InsertError::Exhausted(x));
                    }
                    Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                    Ok(None) | Err(_) => return Ok(false),
                };
            let deep = if below {
                -reach.most.hi
            } else {
                reach.least.lo
            };
            if deep <= size + zone {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Before the band check refuses chamfers, whether the same sections that the
/// crease trim would cut can return to the flat at any seam (#649). Only whole
/// convex rims qualify, at one distance: on each of `flats`, where two bands
/// overlap, a pair that returns ([`returning_rims`]). Two bores have the same
/// radial sign. Answers the rims and their distance ([`crate::plan::RimChamfers`]).
///
/// # Errors
///
/// A failed section read, a stop or a spent budget.
pub(crate) fn chamfer_rims_meet(
    body: &Brep,
    asks: &[BlendAsk],
    flats: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Vec<EdgeId>, Length)>, InsertError> {
    let mut rounds = Vec::new();
    let mut picked = Vec::new();
    let mut planes = Flats::default();
    for (i, ask) in asks.iter().enumerate() {
        let (Size::Chamfer(crate::Chamfer::Equal(d)), Section::Chord) = (&ask.size, ask.section)
        else {
            return Ok(None);
        };
        for &edge in &ask.edges {
            let Some(e) = body.edge(edge) else {
                return Ok(None);
            };
            if e.start().id() != e.end().id()
                || !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
            {
                return Ok(None);
            }
            cx.stop.check()?;
            budget.charge(1)?;
            match crate::plan::convex(body, edge, d.mm(), budget, cx.stop) {
                Ok(true) => {}
                Ok(false) => return Ok(None),
                Err(PlanError::Stopped) => return Err(InsertError::Stopped),
                Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(e) => return Err(InsertError::Plan(e)),
            }
            let Ok(r) = section(
                body,
                rounds.len(),
                i,
                ask,
                edge,
                false,
                &Nets::default(),
                &mut planes,
                budget,
                cx,
            )?
            else {
                return Ok(None);
            };
            // `off` is not asked of the section: wherever the rails start, two that
            // cross on the flat or beyond the opposite rim end the overlap in a ridge
            rounds.push(r);
            picked.push((edge, *d));
        }
    }
    let zone = cx.doc.resolution().zone().mm();
    let Some(&(_, d)) = picked.first() else {
        return Ok(None);
    };
    if picked.iter().any(|(_, e)| *e != d) {
        return Ok(None);
    }
    for &face in flats {
        if returning_rims(body, &rounds, face, zone, budget, cx.stop)? != Some(true)
            || !walls_past(body, &rounds, face, zone, budget, cx.stop)?
        {
            return Ok(None);
        }
    }
    Ok(Some((picked.into_iter().map(|(e, _)| e).collect(), d)))
}

/// Every check of the crease trim's rounds and end cuts, entered by `overflow`: no region yet.
fn cut_rounds(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    (entry, stops, cut_at): (Entry, &[(EdgeId, StopWall)], &[Floor]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cuts, InsertError> {
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    let tol = cx.doc.resolution().approx().mm();
    // a rail leaving past its planar end face: refused here, it runs out at the end face
    // instead (row BL23), so the run-on ([`line_cap`]) is not taken. Past a net the run-on is
    // taken as it always was (row PF7438, [`Plan::beyond_plane`])
    let beyond = matches!(
        overflow,
        Overflow::Leaves { chain, run, leave } if plan.beyond_plane(chain, run, &leave)
    );
    // the edge of the round whose rail leaves past its end face (row PF6220, t2 1221zzQF):
    // the sphere-wall rule below reads that round alone, never another chain's
    let leaving = match overflow {
        Overflow::Leaves { chain, run, .. } if beyond => plan
            .chains()
            .get(chain)
            .and_then(crate::Planned::trace)
            .and_then(|t| t.runs().get(run))
            .map(|r| (chain, r.lead())),
        _ => None,
    };
    let mut rounds = Vec::new();
    let mut flats = Flats::default();
    let mut smooth = over_round::Smooth::default();
    // every chain concave (row `BL36d`): the regions are added. Only an overflow's own
    // chains, every one concave, are taken so; a mix of bends is refused as before.
    let fill = entry == Entry::Overflow
        && plan
            .chains()
            .iter()
            .all(|planned| planned.bend() == Bend::Concave);
    let bend = if fill { Bend::Concave } else { Bend::Convex };
    let joins = if fill {
        sides::plain_joins(plan, budget, cx.stop)?
    } else {
        BTreeSet::new()
    };
    // read by the concave rounds alone ([`fill_walls`])
    let blended = if fill {
        Blended::of(plan, budget, cx.stop)?
    } else {
        Blended::default()
    };
    // the feet that meet another foot's blend, by the plan (row PF10873): each one's whole ring is
    // joined to the body, and what ends it on its floor is read below ([`fill_walls`])
    let meets = |chain: usize| fill && plan.foot(chain).is_some_and(Beside::meets);
    // and those the plan found on their floor all the way round
    let mut paced = Paced::default();
    let named = Named::of(plan, &mut paced, budget, cx.stop)?;
    let stays = |chain: usize| fill && plan.foot(chain).is_some() && !named.any.contains(&chain);
    let mut walls_of: Vec<Vec<FillWall>> = Vec::new();
    let zone = cx.doc.resolution().zone().mm();
    // the edges of the rounds a floor's one wall trims at both ends too ([`floor_wall`])
    let mut floors: Vec<EdgeId> = Vec::new();
    for (chain, planned) in plan.chains().iter().enumerate() {
        if planned.bend() != bend {
            return Err(refuse(RollWhy::Concave));
        }
        // a chain with no trace is one off its face from the start (its blend made here)
        let off = named.off.contains(&chain);
        if planned.trace().is_none() && !off {
            return Err(refuse(RollWhy::Chain));
        }
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        for link in planned.chain().links() {
            budget.charge(1)?;
            let edge = link
                .one()
                .map_err(|c| InsertError::Plan(PlanError::trace(planned.ask(), c)))?;
            // the traced sheet's from the start, as beside a net that is no plane at all: the
            // edges of a face put on a plane this far off them would have to be met again
            if off
                && !beyond
                && !fill
                && matches!(plan.chains(), [one] if one.chain().links().len() == 1)
                && matches!(ask.section, Section::Circle | Section::Chord)
                && let Some(face) = off_its_plane(body, edge, &mut flats, chain, tol, budget, cx)?
            {
                return Err(refuse(RollWhy::TracedWall { face }));
            }
            let mut r = match section(
                body,
                chain,
                planned.ask(),
                ask,
                edge,
                off,
                &Nets::default(),
                &mut flats,
                budget,
                cx,
            )? {
                Ok(r) => r,
                // a chamfer beside a net wall on an open chain of one straight
                // edge (row PF6003): the traced sheet's, as a round's there
                // ([`RollWhy::TracedWall`]). Not where a leave past its planar end face runs
                // out there instead ([`beyond_refused`] reads this refusal), nor on a chain of
                // more links, whose own trims take it (row PF6115)
                Err(RollWhy::NotPlane { face })
                    if !beyond && !fill && lone_chamfer(body, planned, ask, face, tol) =>
                {
                    return Err(refuse(RollWhy::TracedWall { face }));
                }
                Err(why) => return Err(refuse(why)),
            };
            // a leave past its planar end face of a turned round on a sphere wall (row PF6220):
            // not the crease trim's, which takes a sphere wall only for a rail leaving between
            // its ends (the pin's cliff overflow); the leave runs out at its end face, as the
            // pin's corner ends it there. Read from the wall alone, whatever axis the sphere's
            // frame is stored about (t2 1221zzPH: the same wall in another frame answers the
            // same), and of the round that leaves alone (t2 1221zzQF: another round's sphere
            // wall does not change that leave's route)
            if leaving == Some((chain, edge))
                && let Some(face) = sphere_wall(body, &r)
            {
                return Err(refuse(RollWhy::NotPlane { face }));
            }
            if r.turned.is_some() {
                r.off = turned_off(body, plan, &r, ask, budget, cx)?;
                match chord_floors(body, &r, cut_at, tol) {
                    Some(Chord::Cut(cut)) => r.floors = cut,
                    // nothing of the chamfer is left between the two walls (row `PF8362`)
                    Some(Chord::Gone(foot)) => {
                        return Err(refuse(RollWhy::WallFoot { edge: foot }));
                    }
                    None => return Err(refuse(RollWhy::Section)),
                }
                // a face the section is cut at the floor of is used up, though the plan names the
                // other alone (row `PF8362`)
                for (off, cut) in r.off.iter_mut().zip(&r.floors) {
                    *off |= cut.is_some();
                }
            }
            // a flat past a side shorter than its setback goes on to the faces past the side
            if fill {
                for k in 0..2 {
                    let landed = landing::landing(body, &r, k, tol, budget, cx.stop)?;
                    r.across.extend(&landed.onto);
                    if let Some(slot) = r.landed.get_mut(k) {
                        *slot = landed;
                    }
                }
            }
            // a concave turned round is taken only where its rail runs off a plane square to
            // the axis across convex rims onto planar walls, which trim it (row PF2225, the
            // pin's #28050); otherwise not: its region's checks (`strayed`) read what a
            // Boolean took away
            let walls = if fill && r.turned.is_some() {
                match fill_walls(body, (plan, &blended), &r, &joins, tol, budget, cx.stop)? {
                    Fill::Walls(w) => w,
                    // its ring whole: beside another foot's it meets (row PF10873), which the plan
                    // names it off its floor for, or a foot the plan found on its floor all round. Any
                    // other the plan found off its floor for a reason not read here
                    Fill::Stays if meets(chain) || stays(chain) => Vec::new(),
                    Fill::Unread | Fill::Stays | Fill::Crossed(_) => {
                        return Err(refuse(RollWhy::Concave));
                    }
                }
            } else if fill && let Some(w) = floor_wall(body, &r, zone, budget, cx.stop)? {
                // row PF5114: a chamfer over the whole of a floor bounded by a cylinder's arc
                // is kept inside that cylinder, its ends run on past the arc's
                floors.push(r.edge);
                vec![w]
            } else if fill {
                // row PF4458: a concave line round whose rail runs off a plane across a convex
                // rim is kept behind the face past that rim, continued up ([`line_fill_walls`])
                line_fill_walls(body, &r, tol).unwrap_or_default()
            } else {
                // a chamfer that stops on the walls past its side edges (row PF4948)
                stops
                    .iter()
                    .filter(|(e, _)| *e == r.edge)
                    .map(|(_, w)| FillWall {
                        wall: w.wall,
                        face: w.face,
                        within: None,
                    })
                    .collect()
            };
            if fill && let Some(foot) = plan.foot(chain) {
                for g in foot.onto() {
                    paced.pay::<InsertError>(1, budget, cx.stop)?;
                    r.across.push(*g);
                }
            }
            walls_of.push(walls);
            if !fill {
                r.beside = over_round::read(body, &r, (&mut flats, &mut smooth), budget, cx)?.0;
            }
            rounds.push(r);
        }
    }
    // turned arcs with no wall among them (row PF6346): no rail runs past a rim, refused as
    // before. A foot that meets another's blend, or stays on its floor, needs none, and says nothing
    // for the others
    if fill {
        let (mut turned, mut walled) = (false, false);
        for (r, walls) in rounds.iter().zip(&walls_of) {
            paced.pay::<InsertError>(1, budget, cx.stop)?;
            if !meets(r.chain) && !stays(r.chain) {
                turned |= r.turned.is_some();
                walled |= !walls.is_empty();
            }
        }
        if turned && !walled {
            return Err(refuse(RollWhy::Concave));
        }
    }
    // a law's round is taken alone and away (row `PF1092`): its region is not compared with
    // another's, mitred, or added
    // (a net of one size is added as a circular round's region is, row PF5189)
    if rounds.iter().any(|r| r.taper.is_some()) && rounds.len() > 1
        || fill
            && rounds
                .iter()
                .any(|r| r.taper.as_ref().is_some_and(Taper::varies))
    {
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
    let mut asked = passed::Asked::new(body, plan.corners(), &rounds, tol, budget, cx.stop)?;
    for o in plan.overflows() {
        let Overflow::Off { chain, edge, face } = o else {
            continue;
        };
        // a whole ring over its flat floor had every rim of it read ([`fill_walls`]), a smooth one
        // too: it is joined there, not rolled over it, other feet or none
        if fill && rims_all_read(body, plan, (*chain, *face), budget, cx.stop)? {
            continue;
        }
        if let Some(x) = asked.named(*face, *edge, budget, cx.stop)? {
            // a face beyond that does not carry the ball (row `PF80`): no ball of the size.
            // A wall runs on into its own cylinder continued, which carries the ball: it is
            // the rollover's
            let wall = rounds.iter().any(|r| {
                r.walls
                    .iter()
                    .flatten()
                    .any(|w| r.faces.get(w.k) == Some(face))
            });
            if wall {
                return Err(refuse(RollWhy::Rollover { edge: x }));
            }
            if let Some((beyond, most)) = plan.outgrown_onto(*edge, *face) {
                return Err(refuse(RollWhy::Outgrown { face: beyond, most }));
            }
            return Err(refuse(match plan.folded_onto(*edge, *face) {
                Some(beyond) => RollWhy::Folds { face: beyond },
                None => RollWhy::Rollover { edge: x },
            }));
        }
        // nor is the round's other face, over a smooth edge its foot passes (row PF11284)
        if let Some(x) = asked.other(*face, *edge, budget, cx.stop)? {
            return Err(refuse(RollWhy::Rollover { edge: x }));
        }
    }
    // a face a round is off whose other edge another chain rounds: the two rounds may meet
    // over the face (a narrow flat both swallow), which their two cut regions do not build,
    // so the regions are proved apart below
    let mut near = None;
    let mut links = Links::of(body, plan, &named, &mut paced, budget, cx.stop)?;
    let mut trims = over_round::Trims::new(body, &rounds, tol);
    // the flats asked whether their rims return to them, crossing or clear, and the answers
    let mut returning: BTreeMap<FaceId, bool> = BTreeMap::new();
    for o in plan.overflows() {
        let Overflow::Off { chain, edge, face } = o else {
            continue;
        };
        let taken = match returning.get(face) {
            _ if fill => false,
            // one of a hole's rim and one of the edge beside it (issue 3356)
            _ if plan.beside().is_some() => true,
            Some(&taken) => taken,
            None => {
                let taken = returning_rims(body, &rounds, *face, zone, budget, cx.stop)?.is_some()
                    && walls_past(body, &rounds, *face, zone, budget, cx.stop)?;
                returning.insert(*face, taken);
                taken
            }
        };
        if taken {
            continue;
        }
        // two that leave some of the face are trimmed where they cross (row PF12262)
        let mut after = None;
        near = loop {
            let at = (*chain, *edge, *face);
            let found = links.near(plan, at, (fill, tol, after), &mut paced, budget, cx.stop)?;
            match found {
                Some(c)
                    if !fill
                        && trims.part_left([*chain, c], *face, &mut paced, budget, cx.stop)? =>
                {
                    after = found;
                }
                found => break found,
            }
        };
        // the plan names one face a round is off. Wider than the face on its other side too, it meets
        // another round there all the same (row PF12093): which of the two is named goes by the faces' order
        if near.is_none()
            && !fill
            && let Some(other) = trims.beside(*chain, *face, &mut paced, budget, cx.stop)?
        {
            let mut after = None;
            near = loop {
                let at = (*chain, *edge, other);
                let found =
                    links.near(plan, at, (fill, tol, after), &mut paced, budget, cx.stop)?;
                let Some(c) = found else { break None };
                if trims.left([*chain, c], other, &mut paced, budget, cx.stop)? == Some(false) {
                    break found;
                }
                after = found;
            };
        }
        if near.is_some() {
            break;
        }
    }
    // each round's end cuts
    let mut ends_of: Vec<[Option<Cut>; 2]> = Vec::with_capacity(rounds.len());
    let mut net_ends: Vec<NetEnd> = Vec::new();
    let mut several_of: BTreeMap<usize, Vec<over_ends::Reach>> = BTreeMap::new();
    for (i, r) in rounds.iter().enumerate() {
        let mut cuts = [None; 2];
        // a whole circle's region is its section turned a whole turn: no ends to cut
        let whole = r.turned.is_some_and(|t| t.whole);
        for (k, v) in r.ends.into_iter().enumerate() {
            if whole {
                break;
            }
            if floors.contains(&r.edge) {
                if let (Some(slot), Some(at)) = (cuts.get_mut(k), body.vertex(v)) {
                    *slot = Some(past_floor(r, v, at.point()));
                }
                continue;
            }
            // the tangent planes at a crowded end vertex's curved faces ([`short_face`])
            let tangents = curved_tangents(body, r, v, budget, cx.stop)?;
            // the surface that holds the other end face's side edge, and the planes beyond the
            // end faces' side edges, read where they are nets ([`held_cut`], [`creased`])
            let held = held_surface(body, plan, r, v, budget, cx)?;
            if fill && (held.is_some() || body.vertex(v).is_some_and(|x| x.edges().count() == 3)) {
                for f in nets_beyond(body, r, v, tol) {
                    flats.plane(body, f, r.chain, budget, cx)?;
                }
            }
            let ahead = ends_on_wall(body, plan, asks, r, v, budget, cx)?;
            let cut: Cut = loop {
                // an end face written as a NURBS surface is read (`flat`) when a cut first
                // asks for it, and the cut tried again
                match end_cut(
                    body,
                    plan,
                    &rounds,
                    r,
                    (v, ahead),
                    (&flats, cx.promotes()),
                    &tangents,
                    held.as_ref(),
                    tol,
                    (budget, cx.stop),
                ) {
                    Ok(c) => break c,
                    Err(NoCut::Halt(halt)) => return Err(halt.into()),
                    Err(NoCut::Why(RollWhy::NotPlane { face })) if !flats.tried(face) => {
                        flats.plane(body, face, r.chain, budget, cx)?;
                        // a face that is not a NURBS surface (a cylinder, a cone) is never
                        // read, so it never counts as tried: asking again would loop for
                        // good. Its refusal stands.
                        if !flats.tried(face) {
                            return Err(refuse(RollWhy::NotPlane { face }));
                        }
                    }
                    // an end on several faces of which no one ends the round, every edge there
                    // convex or smooth (row PF13001: two rounds, or three bevels, that meet over
                    // an upright edge): the part lies behind all of them, so the region runs on
                    // past them and the Boolean cuts it where it meets each. What it then
                    // changes farther off is refused after it ([`ran_past`])
                    // perf: PF13001: only where such an end is refused as crowded: the convexity
                    // of the edges at it, and a proof over the faces there ([`over_ends`])
                    Err(NoCut::Why(RollWhy::Crowded { vertex }))
                        if vertex == v
                            && !fill
                            && r.taper.is_none()
                            && r.turned.is_none()
                            && plan.corner(v).map(crate::Corner::kind)
                                == Some(CornerKind::End(EndKind::OnEndFace))
                            && let Some(star) =
                                over_ends::star(body, r.edge, v, budget, cx.stop)?
                            && star.ends.len() > 1
                            && over_ends::convex_end(
                                body,
                                v,
                                &star.edges,
                                r.feet[0].length().max(r.feet[1].length()),
                                budget,
                                cx,
                            )? =>
                    {
                        let crowded = RollWhy::Crowded { vertex: v };
                        let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
                            return Err(refuse(crowded));
                        };
                        let (d, feet, _) = at_end(r, v);
                        let middle = r.ends.map(|w| body.vertex(w).map(scx_brep::Vertex::point));
                        let [Some(a), Some(b)] = middle else {
                            return Err(refuse(crowded));
                        };
                        let place = (v, at, a.midpoint(b));
                        let Some(reach) = over_ends::Reach::new(body, place, -d, feet, tol) else {
                            return Err(refuse(crowded));
                        };
                        if let Some(face) = reach.leaning(body, star.ends, budget, cx.stop)? {
                            return Err(refuse(RollWhy::Leans { face }));
                        }
                        several_of.entry(i).or_default().push(reach);
                        break run_on(r, body, v, at, star.first).map_err(refuse)?;
                    }
                    Err(NoCut::Why(why)) => return Err(refuse(why)),
                }
            };
            // a corner of unequal walls on a rail leaving past its planar end face: the rail
            // runs out at the end face (row BL23), as the pin runs it out there before its
            // corner fills the gap, so the gap is not filled here (row PF985)
            // a concave round is cut at end planes and mitres only: a run-on past the end
            // face, a gap's part or a cliff are read for a region taken away
            // a wall cut (row `PF1959`) is read for a region taken away too. A concave round
            // run on past a curved end face alone is kept inside the solid that face bounds
            // where it can be (row PF4687, [`fill_cap`])
            let cut = match cut.past {
                Some(g)
                    if fill
                        && r.turned.is_none()
                        && cut.gap.is_none()
                        && cut.cliff.is_none()
                        && cut.wall.is_none() =>
                {
                    fill_cap(body, r, v, g, &flats, tol).unwrap_or(cut)
                }
                // what is added past a side's rim (issue #3223) ends on the end face's plane where that
                // face has an edge at each corner of its section, as beside one short side
                None if fill && r.turned.is_none() && cut.cliff.is_some() => {
                    let walls = walls_of.get(i).map_or(&[][..], Vec::as_slice);
                    let ends = match cut.on {
                        Some(g) => {
                            let on = (g, cut.at, cut.normal);
                            landing::ends_on(body, (r, walls), on, tol, budget, cx.stop)?
                        }
                        None => false,
                    };
                    let cliff = cut.cliff.filter(|_| !ends);
                    Cut { cliff, ..cut }
                }
                _ => cut,
            };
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
            // (a turned round's short end, row PF2306: [`turned_short_run_on`]); an end
            // plane touching a turned edge (row PF3983) leaves the section run on past v
            // through itself, clear of the body there however the faces at v bend
            // (a rail past the far end of a side edge, row PF4948: only that edge may be
            // concave, [`convex_but_sides`])
            // an end on several faces was asked for more than that where it was run past
            let several =
                (several_of.get(&i).and_then(|x| x.last())).is_some_and(|x| x.vertex == v);
            if let Some(g) = cut.past
                && (beyond
                    || !(cut.touches
                        || several
                        || convex_edges_at(body, v, r, &[], budget, cx)?
                        || convex_but_sides(body, v, r, budget, cx)?
                        || turned_short_run_on(body, r, v, g, budget, cx)?))
            {
                return Err(refuse(RollWhy::Cap { vertex: v }));
            }
            if !fill && parts_body((body, &flats), r, v, &cut, budget, cx)? {
                return Err(refuse(RollWhy::Cap { vertex: v }));
            }
            if let Some((g, s, _)) = &held
                && body.face(*g).is_some_and(|f| f.surface() != s)
            {
                net_ends.extend(NetEnd::of(body, (i, r), v, s, &cut));
            }
            // the plane of the face a rail leaves its support through ends the region too: what
            // stands past it, a plate over a countersunk mouth, stays whole (row PF11822). A blend cut under
            // the walls' feet goes on under that face too, a notch's floor that rises over it
            if !fill
                && plan.wall_foot().is_stop()
                && let Some(past) =
                    ceiling::over_end(body, r, v, &cut, &mut flats, tol, budget, cx)?
                        .map_err(refuse)?
                && let Some(walls) = walls_of.get_mut(i)
            {
                walls.push(past);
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
        net_ends,
        walls_of,
        flats,
        fill,
        near,
        joins,
        several_of,
    })
}

/// Whether a side of the plan rolled over onto a face of another surface (row PF10980). The trim's
/// region is that of the ball between the edge's own faces: cut so, such a round would be another
/// body with nothing found. Two faces of one surface carry one ball.
fn rolled_apart(body: &Brep, plan: &Plan) -> bool {
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    plan.rolled_over()
        .iter()
        .any(|r| surface(r.off) != surface(r.onto))
}

/// Every check of the crease trim, and the regions: no Boolean yet.
fn prepare(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    (entry, given): (Entry, &Given<'_>),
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
        net_ends,
        mut walls_of,
        flats,
        fill,
        near,
        joins,
        several_of,
    } = cut_rounds(
        body,
        plan,
        asks,
        overflow,
        (entry, given.stops, given.floors),
        budget,
        cx,
    )?;
    if rolled_apart(body, plan) {
        return Err(refuse(RollWhy::Partway));
    }
    // entered by [`meet`]'s test, every two regions are proved apart or meet back to back
    let near = near.or_else(|| (entry == Entry::Meet).then_some(overflow_chain(&overflow)));
    let gap = cx.doc.resolution().zone().mm();
    if let Some(chain) = near
        && !all_apart(&rounds, &ends_of, gap, budget)?
    {
        return Err(refuse(RollWhy::Interacts { chain }));
    }
    if fill {
        let mut floors = past_rims::Floors::default();
        for ((r, cuts), walls) in rounds.iter().zip(&ends_of).zip(&mut walls_of) {
            let more = floors.walls_past(body, r, cuts, walls, tol, budget, cx.stop)?;
            walls.extend(more);
        }
    }
    // where one round runs on into the next, the section the two share
    let ends = rounds.iter().map(|r| (r.chain, r.ends));
    let pairs = sides::pairs((&joins, &given.mitred), ends, budget, cx.stop)?;
    let mut sections = Vec::with_capacity(rounds.len());
    // each round's region, cut at both ends
    let mut regions = Vec::with_capacity(rounds.len());
    // the end faces each region runs on through, by round
    let mut cuts_of: Vec<[Option<(FaceId, VertexId)>; 2]> = Vec::with_capacity(rounds.len());
    // the faces each region runs off across a cliff, by round (row BL16-rest)
    let mut cliffs_of: Vec<[Option<FaceId>; 2]> = Vec::with_capacity(rounds.len());
    // the curved end faces each region leaves whole, by round
    let mut besides_of: Vec<[Option<(FaceId, VertexId)>; 2]> = Vec::with_capacity(rounds.len());
    let mut touches_of: Vec<[Option<FaceId>; 2]> = Vec::with_capacity(rounds.len());
    let mut ledges_of: Vec<[Option<Ledged>; 2]> = Vec::with_capacity(rounds.len());
    // a turned round ended on a wall along its axis, the wall still over its other end
    let mut ends_of = ends_of;
    carry_wall_on(body, &rounds, &mut ends_of, tol).map_err(refuse)?;
    // the pairs with a turned round, and the corners' pieces, before any region is made (row
    // PF6244)
    if let Some(chain) = near
        && !clear::all_clear(&rounds, &ends_of, (tol, gap), budget)?.map_err(refuse)?
    {
        return Err(refuse(RollWhy::Interacts { chain }));
    }
    // a wall's real foot carried down (row PF4003), one per chain ended on one: every round
    // of that chain is taken less it, as the pin's `F = B - (R \ P)`
    let mut feet: Vec<(usize, Brep)> = Vec::new();
    for (r, cuts) in rounds.iter().zip(&ends_of) {
        for f in cuts.iter().flatten().filter_map(|c| c.end_wall?.foot()) {
            if feet.iter().any(|(chain, _)| *chain == r.chain) {
                return Err(refuse(RollWhy::NotPlane { face: f.face }));
            }
            let crowded = rounds
                .iter()
                .any(|o| o.chain == r.chain && o.taper.is_some());
            let p = carried_foot(body, &f, budget, cx).map_err(|cause| InsertError::Crease {
                chain: r.chain,
                cause,
            })?;
            match p {
                Some(p) if !crowded => feet.push((r.chain, p)),
                _ => return Err(refuse(RollWhy::NotPlane { face: f.face })),
            }
        }
    }
    // the end faces carried on past a joint, by the rounds beyond it
    let least = cx.doc.resolution().zone().mm();
    let past_joints =
        walls_past::passed((body, plan), &rounds, &ends_of, least, (budget, cx.stop))?
            .map_err(refuse)?;
    let ends_cuts = ends_of.clone();
    for (i, ((r, cuts), walls)) in rounds.iter().zip(ends_of).zip(&walls_of).enumerate() {
        budget.charge(1)?;
        let foot = feet
            .iter()
            .find(|(chain, _)| *chain == r.chain)
            .map(|(_, p)| p);
        let made = if let Some(t) = r.turned {
            turned_region(r, &t, &cuts, walls, foot, budget, cx)
        } else {
            let [Some(c0), Some(c1)] = cuts else {
                return Err(refuse(RollWhy::Short { edge: r.edge }));
            };
            // a law's or a net's fill is not kept behind its walls, as before (row PF11822 reads
            // them for a region taken away)
            let walls = if fill { &[][..] } else { walls.as_slice() };
            region(r, &[c0, c1], walls, foot, body, budget, cx)
        };
        // a line round's fill is kept behind them here, and what they cut of it is known ([`sides::lips`])
        let mut walled = sides::Walled::default();
        let made = match made {
            Ok(Ok(made))
                if fill && r.turned.is_none() && r.taper.is_none() && !walls.is_empty() =>
            {
                match line_behind(made, r, walls, body, budget, cx) {
                    Ok(Ok((w, Some(round), cut))) => {
                        walled = cut;
                        Ok(Ok((w, round)))
                    }
                    // the whole round lies past them: a size too large, named by the one that does not
                    Ok(Ok((_, None, _))) => {
                        let share = past_rims::share_behind(r, &cuts, walls, tol, budget, cx.stop)?;
                        let asked = asks.get(r.ask).map(|a| a.size.scale().mm());
                        let fits = asked.zip(share).map_or(0.0, |(size, share)| size * share);
                        // (of several walls it is not told which leaves nothing)
                        let site = match walls.as_slice() {
                            [w] => Some(crate::FitSite {
                                face: w.face,
                                at: None,
                                from: None,
                            }),
                            _ => None,
                        };
                        return Err(InsertError::too_large_at(r.edge, fits, site));
                    }
                    Ok(Err(why)) => Ok(Err(why)),
                    Err(cause) => Err(cause),
                }
            }
            made => made,
        };
        let over = past_joints.ends.get(i).map_or(&[][..], Vec::as_slice);
        let made = match made {
            Ok(Ok(made)) if !over.is_empty() => {
                // (what these leave of a side a wall cut is asked as any other)
                walled = sides::Walled::default();
                walls_past::end(made, over, (r, body), budget, cx)
            }
            made => made,
        };
        // a region that is not made, run on or not, answers its own cause (row PF1965: a
        // run-on's was named `Cap`, which hid it)
        let made = match made {
            Ok(Ok(w)) => w,
            Ok(Err(why)) => return Err(refuse(why)),
            Err(cause) => {
                return Err(cause.or(|cause| InsertError::Crease {
                    chain: r.chain,
                    cause,
                }));
            }
        };
        let shared = [0, 1].map(|k| pairs.contains_key(&(i, k)));
        let own = sides::sections(&made.0, r, (&cuts, shared), tol, budget, cx.stop)?;
        sections.push((own, walled));
        regions.push(made);
        let mut pasts = [None; 2];
        for ((slot, v), c) in pasts.iter_mut().zip(r.ends).zip(cuts) {
            *slot = c.and_then(|c| c.past).map(|g| (g, v));
        }
        cuts_of.push(pasts);
        let mut besides = [None; 2];
        for ((slot, v), c) in besides.iter_mut().zip(r.ends).zip(cuts) {
            *slot = c.and_then(|c| c.beside).map(|g| (g, v));
            if let Some(owed) = c.and_then(|c| c.owed) {
                cx.scratch.rest_on(owed);
            }
        }
        besides_of.push(besides);
        touches_of.push(cuts.map(|c| c.filter(|c| c.touches).and_then(|c| c.past)));
        let mut ledges = [None; 2];
        for ((slot, c), other) in ledges.iter_mut().zip(cuts).zip([cuts[1], cuts[0]]) {
            *slot = c.filter(|c| c.ledge).map(|c| Ledged {
                at: c.at,
                normal: c.normal,
                far: other.and_then(|o| o.plain()),
            });
        }
        ledges_of.push(ledges);
        // a region off a face across its cliff runs off both faces it rounds: the faces
        // across either one's edges are its creases
        let cliff = cuts.iter().flatten().any(|c| c.cliff.is_some());
        cliffs_of.push(if cliff { r.faces.map(Some) } else { [None; 2] });
    }
    // two circular rounds of unequal radii at a turn ([`crossed`]): their common part past
    // the corner, once for the two
    let mut pieces: Vec<Piece> = Vec::new();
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
                .enumerate()
                .find_map(|(m, c)| Some((m, c.as_ref()?.crossing.filter(|b| b.with == r.edge)?)));
            let (Some((m, ob)), Some(o)) = (ob, rounds.get(j)) else {
                return Err(refuse(RollWhy::NotMirror { vertex: v }));
            };
            // once for the two, read from the round of the lower edge: the body's order, not
            // the plan's (row PF6256)
            if o.edge < r.edge {
                continue;
            }
            budget.charge(1)?;
            // the cut's point is the vertex ([`crossed`])
            let at = c.map_or(r.start, |c| c.at);
            let crease = |cause: CreaseError| {
                cause.or(|cause| InsertError::Crease {
                    chain: r.chain,
                    cause,
                })
            };
            let piece = match corner_piece((r, rb), (o, ob), at, body, budget, cx) {
                Ok(Ok(p)) => p,
                Ok(Err(why)) => return Err(refuse(why)),
                Err(cause) => return Err(crease(cause)),
            };
            // a concave turn's common part is kept behind both rounds' walls, as each
            // round's own region is (row PF6346: every fill capped by the wall continued)
            let walls: Vec<FillWall> = [i, j]
                .iter()
                .filter_map(|x| walls_of.get(*x))
                .flatten()
                .cloned()
                .collect();
            let piece = match (r.turned, walls.is_empty()) {
                (Some(t), false) => {
                    let out = unit(at - t.centre - t.axis * (at - t.centre).dot(t.axis));
                    let size = rb.reach + ob.reach + t.radius;
                    let Some(x0) = out else {
                        return Err(refuse(RollWhy::Concave));
                    };
                    match behind_walls(
                        piece,
                        &walls,
                        (at, t.axis, x0),
                        4.0 * size + 1.0,
                        budget,
                        cx,
                    ) {
                        Ok(Ok(p)) => p,
                        Ok(Err(why)) => return Err(refuse(why)),
                        Err(cause) => return Err(crease(cause)),
                    }
                }
                _ => piece,
            };
            if let (Some(chain), Some(rc), Some(oc)) = (near, ends_cuts.get(i), ends_cuts.get(j)) {
                budget.charge(1)?;
                let stays = clear::piece_stays(&piece, [(rc, k), (oc, m)], body, gap, budget, cx)
                    .map_err(|cause| InsertError::Crease {
                    chain: r.chain,
                    cause,
                })?;
                if !stays {
                    return Err(refuse(RollWhy::Interacts { chain }));
                }
            }
            pieces.push((i, j, piece));
        }
    }
    let mut tools = tools_of(&rounds, (regions, sections), pieces, tol, budget, cx)?;
    if !fill {
        for order in shallower_second(body, &rounds, gap, cx) {
            in_order(&mut tools, &order);
        }
    }
    // the edge's region first, however the two were picked: its round leaves the rim one arc, and
    // the hole's wall whole beside it (issue 3356)
    if plan.beside().is_some() {
        tools.sort_by_key(|t| {
            let mut own = t.members.iter().filter_map(|m| rounds.get(*m));
            own.any(|r| r.turned.is_some())
        });
    }
    let walls = ends_cuts.iter().flatten().flatten();
    let tips = walls
        .filter_map(|c| c.end_wall)
        .flat_map(EndWall::tips)
        .collect();
    Ok(Ready {
        overflow,
        rounds,
        tools,
        cuts_of,
        cliffs_of,
        besides_of,
        touches_of,
        net_ends,
        ledges_of,
        flats,
        tol,
        fill,
        walls_of,
        tips,
        pairs,
        several_of,
        dropped: past_joints.dropped,
    })
}

/// A part of a [`Tool`] and the round each of its faces belongs to ([`Tool::faces`]).
type Part = (
    Brep,
    BTreeMap<FaceId, (usize, bool)>,
    (sides::Sides, sides::Walled),
);

/// The faces of a round's region told apart by what cut them: its shared sections, and what the walls it
/// was kept behind cut.
type Told = (sides::Marked, sides::Walled);

/// A corner piece and the two rounds (indices) whose turn it fills ([`corner_piece`]).
type Piece = (usize, usize, Brep);

/// What the crease trim takes from the body in one Boolean (row `PF6256`): one round's region,
/// or the regions of the rounds the corner pieces of their turns join ([`corner_piece`]) with
/// those pieces, united first. A piece lies across both its rounds' regions, so it is neither
/// one's: joined to one region and taken with it, the other region is then taken from a body
/// that already carries its own round's surface along the piece (a dimple's torus round
/// against the notch's ceiling, cut along a NURBS edge), and which region is taken first
/// followed the order the edges were picked in. United, the rounds and pieces are one solid,
/// taken once: the same body whatever the order.
struct Tool {
    /// The rounds whose regions it holds, by index, in plan order.
    members: Vec<usize>,
    body: Brep,
    /// Each face of `body`: the round it belongs to (an index), and whether it is that round's
    /// round face.
    faces: BTreeMap<FaceId, (usize, bool)>,
    /// The sections of its regions that another round's shares.
    sides: sides::Sides,
    /// Its faces that the walls its regions were kept behind cut.
    walled: sides::Walled,
}

impl Tool {
    /// The round faces of the tool, each with its round's index.
    fn rounds(&self) -> impl Iterator<Item = (FaceId, usize)> + '_ {
        self.faces
            .iter()
            .filter(|(_, (_, round))| *round)
            .map(|(f, (k, _))| (*f, *k))
    }

    /// The tool's faces by the edge each is made along ([`own_tools`]).
    fn owned(&self, rounds: &[Round]) -> Owned {
        let edge = |k: usize| rounds.get(k).map(|r| r.edge);
        let mut owned = Owned {
            rounds: Vec::new(),
            others: BTreeMap::new(),
            edge: self.members.first().and_then(|k| edge(*k)),
        };
        for (f, (k, round)) in &self.faces {
            let Some(e) = edge(*k) else {
                continue;
            };
            if *round {
                owned.rounds.push((*f, e));
            } else {
                owned.others.insert(*f, e);
            }
        }
        owned
    }
}

/// The [`Tool`]s of the regions and corner pieces, in plan order of each one's first round:
/// a region no piece joins alone, as before; every set of regions the pieces join (two rounds
/// are joined by the piece of their turn) united with its pieces, in the body's order of the
/// rounds' edges, so the union does not follow the order the edges were picked in.
fn tools_of(
    rounds: &[Round],
    (regions, mut sections): (Vec<(Brep, FaceId)>, Vec<Told>),
    pieces: Vec<Piece>,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Tool>, InsertError> {
    // each round's set: the least index of the rounds the pieces join it to
    let mut set: Vec<usize> = (0..regions.len()).collect();
    for (i, j, _) in &pieces {
        join(&mut set, *i, *j);
    }
    let edge = |k: usize| rounds.get(k).map(|r| r.edge);
    let mut tools: Vec<Tool> = Vec::new();
    let mut regions: Vec<Option<(Brep, FaceId)>> = regions.into_iter().map(Some).collect();
    let mut pieces: Vec<Option<Piece>> = pieces.into_iter().map(Some).collect();
    for k in 0..regions.len() {
        if root(&mut set, k) != k {
            continue;
        }
        let mut members: Vec<usize> = (0..regions.len())
            .filter(|m| root(&mut set, *m) == k)
            .collect();
        // the body's order of the edges, not the plan's
        let mut by_edge = members.clone();
        by_edge.sort_by_key(|m| edge(*m));
        let mut mine: Vec<Option<Piece>> = pieces
            .iter_mut()
            .filter(|p| p.as_ref().is_some_and(|(i, _, _)| root(&mut set, *i) == k))
            .map(Option::take)
            .collect();
        mine.sort_by_key(|p| {
            p.as_ref().map(|(i, j, _)| {
                let (a, b) = (edge(*i), edge(*j));
                (a.min(b), a.max(b))
            })
        });
        // a piece's face on either round's surface is that round's; its other faces belong
        // to the round of the lower edge
        let piece = |(i, j, p): Piece| {
            let (low, high) = if edge(i) <= edge(j) { (i, j) } else { (j, i) };
            let on = |m: usize, s: &Surface| rounds.get(m).is_some_and(|r| on_round(r, s, tol));
            let faces = p
                .faces()
                .map(|f| {
                    let s = f.surface();
                    let owner = if on(low, s) {
                        (low, true)
                    } else if on(high, s) {
                        (high, true)
                    } else {
                        (low, false)
                    };
                    (f.id(), owner)
                })
                .collect();
            (p, faces, Default::default())
        };
        // each region in the body's order of the edges, after the pieces that join it to the
        // regions before it: a region meets the rest through its pieces, so each union is of
        // a piece and the region it lies against
        let mut parts: Vec<Part> = Vec::new();
        let mut taken: Vec<usize> = Vec::new();
        for &m in &by_edge {
            for slot in &mut mine {
                let joins = slot.as_ref().is_some_and(|(i, j, _)| {
                    (*i == m && taken.contains(j)) || (*j == m && taken.contains(i))
                });
                if joins && let Some(p) = slot.take() {
                    parts.push(piece(p));
                }
            }
            let Some((w, round)) = regions.get_mut(m).and_then(Option::take) else {
                continue;
            };
            let faces = w.faces().map(|f| (f.id(), (m, f.id() == round))).collect();
            let mut own = sides::Sides::default();
            let (marked, walled) = sections.get_mut(m).map_or_default(core::mem::take);
            for (f, k) in marked {
                own.insert(f, (m, k));
            }
            parts.push((w, faces, (own, walled)));
            taken.push(m);
        }
        let mut parts = parts.into_iter();
        let Some(first) = parts.next() else {
            continue;
        };
        let chain = rounds.get(k).map_or(0, |r| r.chain);
        let (body, faces, (sides, walled)) =
            parts.try_fold(first, |a, b| united(a, b, rounds, chain, budget, cx))?;
        members.sort_unstable();
        tools.push(Tool {
            members,
            body,
            faces,
            sides,
            walled,
        });
    }
    Ok(tools)
}

/// The union of two parts of a [`Tool`], each face of it given the round of the face it came
/// from (a round face where any of them is one; between two rounds, the one of the lower body
/// edge, so the owner does not follow the plan's order).
fn united(
    (a, of_a, (mut sides, mut walled)): Part,
    (b, of_b, (sides_b, walled_b)): Part,
    rounds: &[Round],
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Part, InsertError> {
    let done = step_of((&a, &b), BooleanOp::Union, chain, budget, cx)?;
    let mut faces: BTreeMap<FaceId, (usize, bool)> = BTreeMap::new();
    let edge = |k: usize| rounds.get(k).map(|r| r.edge);
    let mut give = |f: FaceId, (k, round): (usize, bool)| {
        let slot = faces.entry(f).or_insert((k, round));
        if (round, core::cmp::Reverse(edge(k))) > (slot.1, core::cmp::Reverse(edge(slot.0))) {
            *slot = (k, round);
        }
    };
    for (g, owner) in &of_a {
        for f in done.changes.faces.kept(*g) {
            give(f, *owner);
        }
    }
    for (f, origins) in &done.changes.faces.created {
        for o in origins {
            if let Origin::Operand(op, Entity::Face(g)) = *o
                && op.raw() == 1
                && let Some(owner) = of_b.get(&g)
            {
                give(*f, *owner);
            }
        }
    }
    faces.retain(|f, _| done.body.face(*f).is_some());
    // a section run together with another face is no section any more
    sides.follow(&done.changes, &done.body, &sides_b, budget, cx.stop)?;
    if !(walled.is_empty() && walled_b.is_empty()) {
        walled.follow(&done.changes, &done.body, &walled_b, budget, cx.stop)?;
    }
    Ok((done.body, faces, (sides, walled)))
}

/// The tangent contacts of region `w` (its round face `round`, a blend net) with `at`, the
/// body the region is taken from: each edge of the round that lies on one of `r`'s planar
/// supports, on each face of `at` on that plane. The supports are planes the round was
/// built tangent to, its rails on them (`crease_net::law_rail`); the Boolean proves each.
///
/// A circle section is stated: the ball's arc is tangent to its supports to the first
/// order, the contact the Boolean proves (the net's rows past the rim's two off the plane).
/// A Gⁿ section meets them to the nth order, the (n + 1)th between two planes (row PF1753:
/// its rim row and the n, or n + 1, next lie on the plane), which the Boolean proves as such
/// (row PF5204). Each fact is stated only
/// where its proof holds before the Boolean runs ([`Fact::proved_alone`]), so a contact it
/// does not prove is traced as before, never refused. A chord crosses its supports, and a
/// conic's net is not known to keep its third row off: neither is stated, and their pairs
/// are traced as before.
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
    // the order of contact:
    // a Gⁿ section strays from a support by `h^(n+1)`, and by `h^(n+2)` between two planes
    // (scx-surface's `smooth_section_meets_its_supports_with_contact_of_order_n_plus_1`),
    // so its net's rim row and the n (n + 1) next lie on the plane
    let planes = r.faces.iter().all(|&f| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    });
    let smooth = |n: u8| if planes { n + 1 } else { n };
    let order = match b.base().blend().section() {
        Section::Circle => 1,
        Section::Smooth {
            order: SmoothOrder::G2,
            ..
        } => smooth(2),
        Section::Smooth {
            order: SmoothOrder::G3,
            ..
        } => smooth(3),
        Section::Smooth {
            order: SmoothOrder::G4,
            ..
        } => smooth(4),
        // a chord crosses its supports; a conic's third row is not known off them
        _ => return Incidences::NONE,
    };
    // perf: the proof is made here and again in the Boolean, one pass over the net's control
    // points and an enclosure of the strip each
    let stated = |fact: Fact| fact.proved_alone(w, at);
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
                    let tangent = Fact::TangentAlong {
                        operand: Operand::from_raw(1),
                        edge: edge.id(),
                        own: round,
                        face: f.id(),
                        order,
                    };
                    if stated(tangent) {
                        facts.push(tangent);
                    }
                    for &own in &sides {
                        let crossing = Fact::CrossesAlong {
                            operand: Operand::from_raw(1),
                            edge: edge.id(),
                            own,
                            face: f.id(),
                        };
                        if stated(crossing) {
                            facts.push(crossing);
                        }
                    }
                }
            }
        }
    }
    facts.into_iter().collect()
}

/// [`taken`] on the solids the asks are on: another that stands in a region is set aside meanwhile
/// and put back as it was ([`crate::set_aside`], row `PF9243`), and so is a lone vertex in space or in a
/// hollow while material is cut away. Refused by name, before any Boolean on the body, where the solid cannot
/// be, where a concave round's region would run into it, and where an arm of the blended solid itself
/// stands in a region past the edge's end ([`crate::past_opening::past_bevel::arm`]).
fn take(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    ready: Ready,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let first = ready.rounds.first().map(|r| (r.edge, r.chain));
    let Some((edge, chain)) = first else {
        return taken(body, plan, asks, ready, budget, cx);
    };
    let blocked = InsertError::InTheWay { edge };
    // cut under what stands on a wall, the whole section goes: that is asked for
    let ready = if plan.wall_foot().is_stop() {
        short_of_walls(body, ready, budget, cx)?
    } else {
        ready
    };
    let tools: Vec<&Brep> = ready.tools.iter().map(|t| &t.body).collect();
    let picked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let way = crate::set_aside::in_the_way(body, &picked, &tools, budget, cx)
        .map_err(|e| of_chain(CreaseError::Boolean(e), chain, cx))?;
    let parts = match way {
        Way::Clear => None,
        Way::Aside(_) if ready.fill => return Err(blocked),
        Way::Aside(parts) => Some(parts),
        Way::Held => return Err(blocked),
    };
    let part = parts.as_ref().map_or(body, |p| &p.part);
    if !ready.fill && crate::past_opening::past_bevel::arm(part, plan, asks, &tools, budget, cx)? {
        return Err(blocked);
    }
    let points = if ready.fill {
        None
    } else {
        crate::set_aside::points(part, budget, cx)?
    };
    let part = points.as_ref().map_or(part, |p| &p.part);
    let (mut out, mut changes, made, fills) = taken(part, plan, asks, ready, budget, cx)?;
    if let Some(points) = points {
        let Some(whole) = points.put_back(&out, &mut changes, chain, budget, cx)? else {
            return Err(blocked);
        };
        out = whole;
    }
    if let Some(parts) = parts {
        out = parts.put_back(&out, &mut changes, cx)?;
    }
    Ok((out, changes, made, fills))
}

/// The Boolean `how` of `a` and `b` for the round of `chain`, on what `budget` has left ([`paid`]): a stop
/// and a spent budget are the blend's own.
fn step_of(
    (a, b): (&Brep, &Brep),
    how: BooleanOp,
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, InsertError> {
    let made = nested(budget, cx, |cx| {
        boolean(a, b, how, cx).map_err(CreaseError::Boolean)
    });
    made.map_err(|cause| of_chain(cause, chain, cx))
}

/// `cause` as the blend's refusal at `chain`: a stop and a spent budget are the blend's own.
fn of_chain(cause: CreaseError, chain: usize, cx: &Cx<'_>) -> InsertError {
    match cause {
        CreaseError::Exhausted(x) => InsertError::Exhausted(x),
        cause if crate::carry_on::stops(cause.kind()) => crate::carry_on::stopped(cause.kind(), cx),
        cause => InsertError::Crease { chain, cause },
    }
}

/// `ready` with each region that goes on past a wall something stands on ended at that wall
/// ([`crate::past_wall`], row `PF8065`). The straight rounds and chamfers of one size, taken away.
fn short_of_walls(
    body: &Brep,
    mut ready: Ready,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Ready, InsertError> {
    if ready.fill {
        return Ok(ready);
    }
    for tool in &mut ready.tools {
        let Some(reach) = tool.body.bounding_box() else {
            continue;
        };
        let members: Vec<(usize, &Round)> = (tool.members.iter())
            .filter_map(|&k| Some((k, ready.rounds.get(k)?)))
            .collect();
        if members
            .iter()
            .any(|(_, r)| r.turned.is_some() || r.taper.is_some())
        {
            continue;
        }
        let sides: BTreeSet<FaceId> = members.iter().flat_map(|(_, r)| r.faces).collect();
        for (k, r) in members {
            let Some(end) = body.edge(r.edge).map(|e| {
                [e.start(), e.end()]
                    .map(|v| (v.point() - r.start).dot(r.dir))
                    .into_iter()
                    .fold(0.0, f64::max)
            }) else {
                continue;
            };
            let size = r.feet[0].length().max(r.feet[1].length());
            let run = crate::past_wall::Run {
                sides: &sides,
                origin: r.start,
                along: r.dir,
                picks: [0.0, end],
                size,
            };
            let walls = crate::past_wall::walls(body, &run, &reach, budget, cx.stop)?;
            if walls.is_empty() {
                continue;
            }
            // what this cut takes of the part
            let both = (body, &tool.body);
            let met = step_of(both, BooleanOp::Intersect, r.chain, budget, cx)?;
            for wall in walls {
                let (face, at, n) = (wall.face, wall.at, wall.out);
                let blocked = InsertError::Unrolled {
                    overflow: Box::new(ready.overflow),
                    why: RollWhy::Blocked { face },
                };
                let taken = (&met.body, &[&met.changes][..]);
                match crate::past_wall::takes_standing(body, &run, &wall, taken, budget, cx.stop)? {
                    Meets::No => continue,
                    Meets::Yes => {}
                    Meets::NotTold => return Err(blocked),
                }
                let long = reach.max_length() + size;
                let line = (r.start, r.dir);
                // the block past the wall: its six faces, twelve edges and eight vertices
                budget.charge(26)?;
                let past = crate::carry_on::beyond((at, n), line, long, r.edge, budget, cx)?;
                let Some(past) = past else {
                    return Err(blocked);
                };
                let both = (&tool.body, &past);
                let done = step_of(both, BooleanOp::Subtract, r.chain, budget, cx)?;
                let mut faces: BTreeMap<FaceId, (usize, bool)> = BTreeMap::new();
                for (g, owner) in &tool.faces {
                    faces.extend(done.changes.faces.kept(*g).into_iter().map(|f| (f, *owner)));
                }
                // the face on the wall's plane is no round's own
                for f in done.body.faces() {
                    budget.charge(1)?;
                    faces.entry(f.id()).or_insert((k, false));
                }
                faces.retain(|f, _| done.body.face(*f).is_some());
                tool.sides.follow(
                    &done.changes,
                    &done.body,
                    &sides::Sides::default(),
                    budget,
                    cx.stop,
                )?;
                if !tool.walled.is_empty() {
                    let none = sides::Walled::default();
                    (tool.walled).follow(&done.changes, &done.body, &none, budget, cx.stop)?;
                }
                tool.faces = faces;
                tool.body = done.body;
            }
        }
    }
    Ok(ready)
}

/// The Booleans of [`crease`]: each region of `ready` taken away from `body`, and the checks
/// of what they changed.
fn taken(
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
        mut tools,
        cuts_of,
        cliffs_of,
        besides_of,
        touches_of,
        net_ends,
        ledges_of,
        flats,
        tol,
        fill,
        walls_of,
        tips,
        pairs,
        several_of,
        dropped,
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
    // the Booleans, in tool order, their changes composed into one edit of `body`
    // (step `i`'s region is the composed edit's operand `i + 1`)
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    // the NURBS faces read as planes put on them, so the Booleans meet planes: refused where
    // a vertex would move past the tolerance (two such planes near parallel)
    if let (with, Some(chain)) = flats.proved() {
        cx.stop.check()?;
        // The lines shared with faces left nets are kept where they are proved on both, not
        // traced (row PF838).
        let given = crate::flat::kept_lines(body, &with, tol, budget, cx.stop);
        let done = crate::flat::replaced(body, &with, given, budget, cx)
            .map_err(|e| of_chain(CreaseError::Flatten(e), chain, cx))?;
        for (face, _) in &with {
            budget.charge(1)?;
            if moved(body, &done.body, *face, tol) {
                return Err(refuse(RollWhy::NotPlane { face: *face }));
            }
        }
        at = done.body;
        changes = Some(done.changes);
    }
    let mut waiting = sides::Waiting::new(&pairs);
    let beside = if fill {
        Some(sides::Beside::of(body, &net_ends, budget, cx.stop)?)
    } else {
        None
    };
    let seam = if fill {
        None
    } else {
        order_at_ridge(body, &rounds, &mut tools, cx.doc.resolution())
    };
    let mut table = Vec::with_capacity(tools.len());
    // what the Booleans left out under the resolution, by a picked edge of each tool ([`pick_of`])
    let mut left_out = BTreeSet::new();
    // the faces a region run on past an end goes through where a rail stopped there ([`stopped_at`])
    let mut crossed: BTreeSet<FaceId> = BTreeSet::new();
    for (step, tool) in tools.iter().enumerate() {
        budget.charge(1)?;
        cx.stop.check()?;
        let Some(first) = tool.members.first().and_then(|k| rounds.get(*k)) else {
            continue;
        };
        let w = &tool.body;
        // The region's rails lie on the supports, its round tangent to them there: stated
        // to the Boolean, which proves each such pair meets only along its rail and does not
        // trace it (row AR-24; PF1215, SD7: the trace of that tangent contact was most of a
        // curved law's cost).
        // perf: PF1215 (SD7): a curved law past a cliff still costs 2.30x the pin's op (cubic
        // 2, 4, 9, 11; quadratic 2, 6, 11 1.41x) with the crossing facts; the rest is the
        // region's net (`to_nurbs`, about 27%), the block's edges against the round (about
        // 20%), the balls' fold proofs (about 17%) and the transverse pairs.
        let facts: Incidences = tool
            .rounds()
            .filter_map(|(round, k)| {
                let r = rounds.get(k)?;
                Some(tangent_facts(body, r, w, round, &at).facts().to_vec())
            })
            .flatten()
            .collect();
        // a Boolean that does not finish, run on or not, answers its own typed cause (row
        // PF1965: a run-on's was named `Cap`, which hid an `SsiPair` refusal)
        let done = nested(budget, cx, |cx| {
            boolean_given(&at, w, op, &facts, cx).map_err(|e| {
                if step == 1
                    && let Some(ridge) = seam
                    && ridge_pair(ridge, &e, changes.as_ref(), &tools)
                {
                    let (edge, vertex) = ridge.nearest;
                    CreaseError::RidgeSeam {
                        edge,
                        vertex,
                        other: ridge.other,
                        cause: Box::new(e),
                    }
                } else {
                    CreaseError::Boolean(e)
                }
            })
        })
        .map_err(|cause| of_chain(cause, first.chain, cx))?;
        let pick = pick_of(tool, &rounds, asks).unwrap_or(first.edge);
        left_out.extend(done.report.warnings.iter().filter_map(|w| match w.kind {
            scx_brep::op::WarningKind::FeatureRemoved { how } => Some((pick, how)),
            _ => None,
        }));
        // a region that takes the whole part keeps nothing (the pin's
        // `OverflowKeepsNothing`), whatever else it cuts
        if solids(&done.body) == 0 {
            return Err(refuse(RollWhy::KeepsNothing { edge: first.edge }));
        }
        let cut = without_rewritten(&at, &done.body, &done.changes, &mut || {
            cx.stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)
        })?;
        let mut reach: Option<past_touch::Reach> = None;
        // where the faces of this step's input came from, for the rounds run past several faces
        let mut came: Option<over_ends::CameFrom> = None;
        for &i in &tool.members {
            let Some(r) = rounds.get(i) else {
                continue;
            };
            let pasts = cuts_of.get(i).copied().unwrap_or([None; 2]);
            let ran_on = pasts.iter().flatten().map(|(_, v)| *v).next();
            let walls = walls_of.get(i).map_or(&[][..], Vec::as_slice);
            // the faces the tool's other rounds' regions may change, each by its own checks
            // (row PF6256: one Boolean takes them all, `done.changes` names their cuts too);
            // none for a region taken alone
            let others: Vec<FaceId> = tool
                .members
                .iter()
                .filter(|o| **o != i)
                .filter_map(|o| Some((*o, rounds.get(*o)?)))
                .flat_map(|(o, x)| {
                    let walls = walls_of.get(o).map_or(&[][..], Vec::as_slice);
                    let pasts = cuts_of
                        .get(o)
                        .copied()
                        .unwrap_or([None; 2])
                        .map(|p| p.map(|(g, _)| g));
                    let cliffs = cliffs_of.get(o).copied().unwrap_or([None; 2]);
                    let mut ok = stray_ok(body, plan, x, walls);
                    ok.extend(past_ok(body, plan, x, &pasts).into_iter().flatten());
                    ok.extend(past_ok(body, plan, x, &cliffs).into_iter().flatten());
                    ok
                })
                .collect();
            let step = (&at, changes.as_ref());
            // the strayed and run-past checks read the faces `done.changes` names on this
            // step's input `at`, a face an earlier step split or made from one of `body`'s
            // traced back to it through the steps so far (row PF5598, as
            // [`crate::room::opened`])
            if r.turned.is_some() {
                let mut ok = stray_ok(body, plan, r, walls);
                ok.extend(&others);
                if let Some(face) = changed_off(body, step, &ok, &cut) {
                    // a wall the round's rail only touches took the touch, wherever its rim
                    // starts; the edit's other faces are read once more, against those walls too
                    let zone = cx.doc.resolution().zone().mm();
                    let touch = if fill {
                        BTreeSet::new()
                    } else {
                        touched_walls(body, r, zone, budget, cx.stop)?
                    };
                    // nor does the plan name an opening the rail on the one face runs over where the
                    // ball is off the other (row PF13327): each face changed has to be one of its own
                    let mouths = if fill {
                        None
                    } else {
                        Mouths::of(body, r, zone, cx)
                    };
                    let strays = if touch.contains(&face) || mouths.is_some() {
                        all_strayed(body, step, (&ok, &touch), &cut, mouths.is_none(), |n| {
                            cx.stop.check()?;
                            budget.charge(n as u64)?;
                            Ok::<(), InsertError>(())
                        })?
                    } else {
                        vec![face]
                    };
                    for face in strays {
                        let own = match &mouths {
                            Some(m) => m.owns(face, budget)?,
                            None => false,
                        };
                        if !own {
                            return Err(refuse(RollWhy::Blocked { face }));
                        }
                    }
                }
            }
            // a region run on out through an end plane that touches its edge, past that face's own
            // edge into the body beside it (row PF11417)
            for g in (touches_of.get(i).into_iter().flatten()).filter_map(|g| *g) {
                let reach = match &mut reach {
                    Some(reach) => reach,
                    none => none.insert(past_touch::Reach::of(step.1, &cut, budget, cx.stop)?),
                };
                if let Some(face) = reach.past(body, r, g, budget, cx.stop)? {
                    return Err(refuse(RollWhy::Blocked { face }));
                }
            }
            // a run-on that changed a face farther off answers the refusal it had before
            let ran = pasts.map(|p| p.map(|(g, _)| g));
            let several = several_of.get(&i).map_or(&[][..], Vec::as_slice);
            if !several.is_empty() && came.is_none() {
                came = Some(over_ends::CameFrom::read(body, step.1, budget, cx.stop)?);
            }
            let came = came.as_ref().filter(|_| !several.is_empty());
            if let Some(v) = ran_on {
                let off = if let Some(came) = came {
                    let ends = (r.chain, r.faces, r.ends);
                    let ok = past_ok_of(body, plan, ends, &ran, |n| pay(budget, cx.stop, n))?;
                    match ok {
                        Some(mut ok) => {
                            ok.extend(&others);
                            came.changed_off(body, &ok, &cut, budget, cx.stop)?
                        }
                        None => None,
                    }
                } else {
                    // perf: PF14120: on an end cut for its section alone: the edges there, and those of
                    // the blend's own faces against the points its rails stopped at past that end
                    let stops = if matches!(overflow, Overflow::End { .. }) {
                        stopped_at(body, plan, r.edge, &pasts, tol, budget, cx.stop)?
                    } else {
                        Vec::new()
                    };
                    let allowed = (others.as_slice(), stops.as_slice(), &mut crossed);
                    ran_past(body, step, plan, (r, &ran), &cut, allowed, |n| {
                        pay(budget, cx.stop, n)
                    })?
                };
                if off.is_some() {
                    return Err(refuse(RollWhy::Cap { vertex: v }));
                }
            }
            // a face across one of theirs that it cut too is asked what those at the end were
            if let Some(came) = came {
                let (of, own) = ((r.chain, r.edge), (r.faces, r.ends));
                let mut known = over_ends::known(body, plan, of, own, budget, cx.stop)?;
                known.extend(&others);
                for reach in several {
                    let off = reach.strayed(body, came, &known, &cut, budget, cx.stop)?;
                    if let Some(face) = off {
                        return Err(refuse(RollWhy::Leans { face }));
                    }
                }
            }
            // nor may a region run on past several faces use up a face of its edge: then no rail
            // of the blend is left there (row PF13001; a chamfer longer than a bar's rounded top)
            if let Some(end) = several.first()
                && used_up(step, &done, &r.faces, |n| pay(budget, cx.stop, n))?
            {
                return Err(refuse(RollWhy::Crowded { vertex: end.vertex }));
            }
            // nor may it take a piece of the edge past the end that nobody picked, though that piece
            // lies on the edge's own faces (rows PF12205, PF12131)
            // perf: on a region run on past its end only: each edge of the part held against the pick's line,
            // the poles of one on it read, and the earlier steps' changes once
            if ran_on.is_some()
                && let Some((unpicked, wall)) =
                    ran_into(body, step, r, asks, (&pasts, tol), &done, budget, cx.stop)?
            {
                return Err(InsertError::RunsIntoUnpicked {
                    edge: r.edge,
                    unpicked,
                    wall,
                });
            }
            // a region run off a face across its cliff that changed a face farther off: the
            // roll's refusal (row BL16-rest)
            let cliffs = cliffs_of.get(i).copied().unwrap_or([None; 2]);
            // unless each face from the edge's own to that one is the part's outline (row PF13048)
            // perf: only where that refusal stood: the edges of the faces changed along the outline
            if let Some(mut ok) = past_ok(body, plan, r, &cliffs) {
                ok.extend(&others);
                if changed_off(body, step, &ok, &cut).is_some() {
                    let reach = match &mut reach {
                        Some(reach) => reach,
                        none => none.insert(past_touch::Reach::of(step.1, &cut, budget, cx.stop)?),
                    };
                    let mut on = BTreeSet::new();
                    for x in tool.members.iter().filter_map(|&o| rounds.get(o)) {
                        on.extend(narrow_run::faces(body, reach, x, tol, budget, cx.stop)?);
                    }
                    let farther = all_strayed(body, step, (&ok, &on), &cut, true, |n| {
                        sides::pay(n, budget, cx.stop)
                    })?;
                    if let Some(&face) = farther.first() {
                        return Err(refuse(RollWhy::Blocked { face }));
                    }
                }
            }
            // a convex region that opened other air (a closed hollow, or past a sealed
            // cavity's walls): refused as the room check refuses a round built on its faces
            // (row PF5554, [`crate::room::opened`]); read on this step's input `at`, whose
            // faces `done.changes` names (earlier steps' faces among them), the picked edge
            // resolved there through the steps so far
            if !fill
                && r.turned.is_none()
                && let Some(refused) = crate::room::opened(
                    body,
                    (&at, changes.as_ref()),
                    (r.edge, r.ask),
                    constant_circle(r),
                    &done.body,
                    &done.changes,
                )
            {
                return Err(refused);
            }
            // a region capped on one end face alone beside a curved one, decided from that
            // face's tangent plane at the vertex: had the round met the curved face, the
            // Boolean would have changed it, and the end is crowded after all (row `LB54`)
            // `g` is `body`'s, `done.changes` names faces of this step's input `at`: `g` is
            // read there as what it went to through the steps so far (row PF5610, as
            // [`changed_off`])
            for (g, v) in besides_of
                .get(i)
                .copied()
                .unwrap_or([None; 2])
                .into_iter()
                .flatten()
            {
                if changed_on((&at, changes.as_ref()), g, &cut) {
                    return Err(refuse(RollWhy::Crowded { vertex: v }));
                }
            }
        }
        // a concave round's region adds only its round: a face left of the region alone, not
        // its round (its side on a support past the face's edge, over a pocket or past a rim),
        // is a lip standing where the body is not, which the pin refuses ("adds material").
        // Where the round runs on into the next, the section they share may stand until that
        // round's region lies against it, and is read as soon as it does ([`sides`])
        if let Some(beside) = &beside {
            let step = (&done.changes, &done.body);
            let free = sides::lips(step, tool, beside, tol, budget, cx.stop)?;
            let new = (&tool.members[..], &tool.sides);
            if !waiting.added(step, new, &free, budget, cx.stop)? {
                return Err(refuse(RollWhy::Concave));
            }
        }
        // what stood only on the part taken away is not left loose (row PF819); where the
        // body came apart across a strip thinner than the resolution, the strip is named with
        // the size that keeps it (row PF1290, the pin's `strip_below_resolution`, #2404)
        if solids(&done.body) > solids(&at) {
            for (round, k) in tool.rounds() {
                let Some(r) = rounds.get(k) else {
                    continue;
                };
                if let Some(strip) = strip_below_resolution(body, &at, (w, round), r, budget, cx)? {
                    return Err(refuse(RollWhy::StripBelowResolution {
                        edge: r.edge,
                        strip,
                        fits: strip_fit(body, asks, &rounds),
                    }));
                }
            }
            return Err(refuse(RollWhy::Loose { edge: first.edge }));
        }
        let k = u32::try_from(step + 1).unwrap_or(u32::MAX);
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
        table.push(tool.owned(&rounds));
        at = done.body;
    }
    if !waiting.is_done() {
        return Err(refuse(RollWhy::Concave));
    }
    let changes = changes.unwrap_or_default();
    let (mut changes, round_faces) = own_tools(changes, &table);
    // a face of a round along several arcs of one circle is made along those it runs beside
    // (row PF6404)
    let zone = cx.doc.resolution().zone();
    for r in rounds.iter().filter(|r| r.arcs.len() > 1) {
        for (face, os) in &mut changes.faces.created {
            if round_faces.contains(face) && os.contains(Origin::Edge(r.edge)) {
                let kept = os.iter().copied().filter(|o| *o != Origin::Edge(r.edge));
                let along = rings::arcs_beside(body, &at, r, *face, zone, budget)?;
                // never named as taken, nor left without its face, because rounding hid it
                if let Some(edge) = along.undecided {
                    return Err(refuse(RollWhy::BesideUndecided { edge }));
                }
                let along = along.beside.into_iter().map(Origin::Edge);
                *os = Origins::new(kept.chain(along).collect());
            }
        }
    }
    // an arc the plan has no trace of (its foot is off its face, over a neighbour's flat) takes
    // its definition from its own section, or its pick would be told as not honoured though the
    // face made along it is there (row PF7129)
    let mut own: BTreeMap<EdgeId, Blend> = BTreeMap::new();
    let mut nets = Nets::new(cx.promotes());
    for r in rounds.iter().filter(|r| r.blend.is_none()) {
        for &(chain, edge, k) in &r.arcs {
            if traced(plan, chain, edge).is_none()
                && let Some(ask) = asks.get(k)
            {
                // on the balls and planes the arc's nets are, as its round was read (PF6508)
                nets.read_beside(
                    body,
                    [edge],
                    cx.doc.resolution().approx().mm(),
                    budget,
                    cx.stop,
                )?;
                if let Some(blend) = blend_of(body, k, ask, edge, &nets, budget, cx)? {
                    own.insert(edge, blend);
                }
            }
        }
    }
    let made = made_faces(plan, &rounds, &changes, &round_faces, &own);
    if matches!(overflow, Overflow::End { .. }) {
        // an end wall parted by lines in its plane is one wall (#4597)
        let mut walls: BTreeSet<FaceId> = walls_of.iter().flatten().map(|w| w.face).collect();
        // (nets past the first line, which nothing before had to read)
        let mut more = Flats::default();
        for r in &rounds {
            for v in r.ends {
                let rest = loop {
                    let mut unread = None;
                    let flat = |f| {
                        if flats.tried(f) || more.tried(f) {
                            return flats.facing(body, f).is_some()
                                || more.facing(body, f).is_some();
                        }
                        let read = more.facing_read(body, f, cx.promotes());
                        unread = read.as_ref().err().copied().or(unread);
                        read.is_ok_and(|n| n.is_some())
                    };
                    let pay = |n| crate::flat::pay(n, budget, cx.stop);
                    let rest = rest_of_wall(body, (v, r.faces), flat, pay)?;
                    // (each turn reads a face more)
                    let Some(f) = unread else { break rest };
                    more.plane(body, f, r.chain, budget, cx)?;
                    if !more.tried(f) {
                        break rest;
                    }
                };
                walls.extend(rest);
            }
        }
        let met = opened(
            body,
            &at,
            (&rounds, &ledges_of),
            (walls, &crossed),
            &changes,
            &made,
        );
        if let Some(&face) = met.first()
            && !crate::mouth_strip::alone(body, plan, &met, budget, cx.stop)?
        {
            return Err(refuse(RollWhy::Blocked { face }));
        }
    }
    // an arc of a circle whose round the others took away whole is named (row PF6404)
    let on = |e: EdgeId, f: FaceId| body.edge(e).is_some_and(|x| x.fins().any(|g| g.face == f));
    for (k, e) in rounds
        .iter()
        .enumerate()
        .flat_map(|(k, r)| r.arcs.iter().map(move |(_, e, _)| (k, e)))
    {
        if !made.iter().any(|m| m.edge == *e) {
            // the first asked arc of another round beside a face of `e` that is gone
            let by = rounds
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != k)
                .flat_map(|(_, r)| r.arcs.iter().map(|(_, o, _)| *o))
                .find(|o| {
                    body.edge(*e).is_some_and(|x| {
                        x.fins()
                            .any(|g| at.face(g.face).is_none() && on(*o, g.face))
                    })
                });
            cx.scratch.note_warning(scx_brep::op::Warning {
                entity: Entity::Edge(*e),
                kind: scx_brep::op::WarningKind::PickNotHonoured {
                    why: scx_brep::op::NotHonoured::TakenByRound { by },
                },
            });
        }
    }
    // the chamfers beside bending walls read on the straight section (row PF4830), once the
    // trim is built; an edge the chain's trace already named is not named again (PF4823)
    for w in rounds.iter().filter_map(|r| r.note) {
        if !plan.straight().any(|s| s.entity == w.entity) {
            cx.scratch.note_warning(w);
        }
    }
    // the flat ends the rule before D166 drops past a turn (#3729)
    for d in dropped {
        cx.scratch.note_warning(scx_brep::op::Warning {
            entity: Entity::Edge(d.edge),
            kind: scx_brep::op::WarningKind::PickNotHonoured {
                why: scx_brep::op::NotHonoured::EndPlaneDropped {
                    vertex: d.end,
                    joint: d.joint,
                    by: scx_brep::op::Mm::new(d.by),
                },
            },
        });
    }
    // the body records each removal itself; the Booleans' faces are not the caller's to name
    for (edge, how) in left_out {
        cx.scratch.note_warning(scx_brep::op::Warning {
            entity: Entity::Edge(edge),
            kind: scx_brep::op::WarningKind::FeatureRemoved { how },
        });
    }
    let (at, changes) = match (tip::noted(at, changes, &tips, cx)?, rounds.first()) {
        (Some(done), _) => done,
        (None, Some(r)) => return Err(refuse(RollWhy::Loose { edge: r.edge })),
        (None, None) => return Err(refuse(RollWhy::Section)),
    };
    Ok((at, changes, made, Vec::new()))
}

/// A picked edge that stands for `tool` in what is said of its Boolean (PF10170): of the edges its rounds
/// run along that were picked, the first by id, else the first pick of their asks. Which of a tool's rounds
/// left a feature out is not known; the choice does not follow the order of the picks.
fn pick_of(tool: &Tool, rounds: &[Round], asks: &[BlendAsk]) -> Option<EdgeId> {
    let mut on: Option<EdgeId> = None;
    let mut any: Option<EdgeId> = None;
    for r in tool.members.iter().filter_map(|&i| rounds.get(i)) {
        let alone = [(r.chain, r.edge, r.ask)];
        let along = if r.arcs.is_empty() {
            &alone[..]
        } else {
            &r.arcs
        };
        for &(_, edge, ask) in along {
            let Some(picks) = asks.get(ask).map(|a| &a.edges) else {
                continue;
            };
            any = any.into_iter().chain(picks.iter().copied()).min();
            if picks.contains(&edge) {
                on = Some(on.map_or(edge, |e| e.min(edge)));
            }
        }
    }
    on.or(any)
}

/// The definition the plan's trace of `chain` has for its run along `edge`.
fn traced(plan: &Plan, chain: usize, edge: EdgeId) -> Option<&Blend> {
    let trace = plan.chains().get(chain)?.trace()?;
    trace
        .runs()
        .iter()
        .find(|r| r.covers(edge))
        .map(crate::trace::Run::blend)
}

/// The made faces: those the rounds' surfaces left in `changes`, by the edge each was made
/// along. `own` has the definitions of arcs neither the plan's trace nor their round has.
fn made_faces(
    plan: &Plan,
    rounds: &[Round],
    changes: &Changes,
    round_faces: &BTreeSet<FaceId>,
    own: &BTreeMap<EdgeId, Blend>,
) -> Vec<MadeFace> {
    let mut by_edge: BTreeMap<EdgeId, &Round> = BTreeMap::new();
    for r in rounds {
        by_edge.insert(r.edge, r);
        by_edge.extend(r.arcs.iter().map(|(_, e, _)| (*e, r)));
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
        // the round's own edge, or each arc the face runs beside (row PF6404)
        let alone = [(r.chain, r.edge, r.ask)];
        let arcs = if r.arcs.is_empty() {
            &alone[..]
        } else {
            &r.arcs
        };
        for &(chain, edge, ask) in arcs {
            if !origins.contains(Origin::Edge(edge)) {
                continue;
            }
            let blend = traced(plan, chain, edge)
                .or(r.blend.as_ref())
                .or_else(|| own.get(&edge))
                .cloned();
            if let Some(blend) = blend {
                made.push(MadeFace {
                    wedge: None,
                    face: *face,
                    edge,
                    chain,
                    ask,
                    blend: crate::MadeBlend::Rolled(blend),
                });
            }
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
    let Some(edge) = link.pieces().single() else {
        return Ok(None);
    };
    let mut flats = Flats::default();
    // a section this module does not turn is the cut route's: read before anything is built,
    // so a choice of route, not a retry
    let Ok(r) = section(
        body,
        0,
        planned.ask(),
        ask,
        edge,
        false,
        &Nets::default(),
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
    };
    let region = turned_region(&r, &t, &[Some(cut), None], &[], None, budget, cx)
        .map_err(|cause| InsertError::Crease { chain: 0, cause })?;
    let Ok((w, round)) = region else {
        return Err(corner);
    };
    let done = step_of((body, &w), BooleanOp::Union, 0, budget, cx)?;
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
    let made = made_faces(
        plan,
        std::slice::from_ref(&r),
        &changes,
        &round_faces,
        &BTreeMap::new(),
    );
    Ok(Some((done.body, changes, made, Vec::new())))
}

/// The faces of `body`, ascending, that a made face of `out` shares an edge with and that are not one of a
/// round's faces, at one of its ends, one of `walls` (its region is kept behind it, or its end wall goes on in
/// it), or one its rail ends on ([`ends_on_rail`]): the round opened a pocket or a cavity there (row
/// `PF819`), which the room check ([`crate::room`]) refuses of a round trimmed on its own
/// faces, or it runs over the chamfer or round at a hole's mouth ([`crate::mouth_strip`]).
///
/// The faces `crossed` are no pocket: a region run on past its end goes through them, its rail having
/// stopped there ([`stopped_at`]).
///
/// Where a round is cut on a ledge ([`Ledged`]), what stands in that corner, a slot's or a
/// pocket's walls, is cut with it: the contacts of that round there are its end's own
/// ([`at_ledges`]). What air the cut opens is [`crate::room::opened`]'s, read at each step.
fn opened(
    body: &Brep,
    out: &Brep,
    (rounds, ledges_of): (&[Round], &[[Option<Ledged>; 2]]),
    (walls, crossed): (BTreeSet<FaceId>, &BTreeSet<FaceId>),
    changes: &Changes,
    made: &[MadeFace],
) -> Vec<FaceId> {
    let ends = rounds
        .iter()
        .flat_map(|r| r.ends)
        .filter_map(|v| body.vertex(v))
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(|e| e.fins().map(|f| f.face));
    let own: BTreeSet<FaceId> = rounds
        .iter()
        .flat_map(|r| r.faces)
        .chain(ends)
        .chain(walls)
        .chain(crossed.iter().copied())
        .collect();
    let mut contacts: Vec<(FaceId, EdgeId, scx_brep::Edge<'_>)> = Vec::new();
    for (of, e) in made
        .iter()
        .filter_map(|m| Some((m.edge, out.face(m.face)?)))
        .flat_map(|(of, f)| f.uses().map(move |u| (of, u.edge())))
    {
        for g in e.fins().map(|x| x.face) {
            let from: Vec<FaceId> = match changes.faces.origins(g) {
                Some(from) => from
                    .iter()
                    .filter_map(|o| match o {
                        Origin::Face(f) => Some(*f),
                        _ => None,
                    })
                    .collect(),
                None => vec![g],
            };
            for f in from.into_iter().filter(|f| !own.contains(f)) {
                contacts.push((f, of, e));
            }
        }
    }
    let tol = body.resolution().approx().mm();
    let theirs = at_ledges(out, (rounds, ledges_of), made, &contacts, tol);
    let mut met: BTreeMap<FaceId, Vec<(EdgeId, scx_brep::Edge<'_>)>> = BTreeMap::new();
    for (f, of, e) in contacts {
        if !theirs.contains(&(of, e.id())) {
            met.entry(f).or_default().push((of, e));
        }
    }
    met.into_iter()
        .filter(|(g, contacts)| !ends_on_rail(body, rounds, *g, contacts))
        .map(|(g, _)| g)
        .collect()
}

/// The end of a round on the cylinder a net end face stands for ([`held_surface`]), kept only where
/// the end's cut is by that cylinder.
#[derive(Debug, Clone)]
struct NetEnd {
    /// The round, by its place in [`Cuts::rounds`].
    round: usize,
    /// The cylinder.
    surface: Surface,
    /// The end vertex's point, the direction along the edge into it, and half its length.
    at: Point3,
    into: Vec3,
    half: f64,
}

impl NetEnd {
    /// `None` where `cut` ends the round `round`, `r`, on something else at `v`.
    fn of(
        body: &Brep,
        (round, r): (usize, &Round),
        v: VertexId,
        surface: &Surface,
        cut: &Cut,
    ) -> Option<Self> {
        let Surface::Cylinder(c) = surface else {
            return None;
        };
        if !cut.end_wall?.on_cylinder(c) {
            return None;
        }
        let (into, _, _) = at_end(r, v);
        let [a, b] = r.ends.map(|x| body.vertex(x).map(scx_brep::Vertex::point));
        Some(Self {
            round,
            surface: surface.clone(),
            at: body.vertex(v)?.point(),
            into: unit(into)?,
            half: 0.5 * a?.distance(b?),
        })
    }

    /// Whether the made face `f` is this end's: on the cylinder all over its own box, and its
    /// middle on this end's side of the edge's.
    fn made(&self, f: scx_brep::Face<'_>, tol: f64) -> bool {
        f.bounding_box().is_some_and(|b| {
            crate::free_cap::agree(f.surface(), &self.surface, b.corners(), tol)
                && (b.mid() - self.at).dot(self.into) < self.half
        })
    }
}

/// A ledge a round's region is cut on: the cut's plane through `at`, and the plane that ends the
/// region at the round's other end, kept on its normal's side ([`Cut::plain`]).
#[derive(Debug, Clone, Copy)]
struct Ledged {
    at: Point3,
    normal: Vec3,
    far: Option<(Point3, Vec3)>,
}

/// The `contacts` of rounds cut on a ledge that belong to that cut: each an edge of the result a
/// round of blended edge `of` shares with a face that is none of the round's own.
///
/// They are the rims of the openings the cut itself goes through. From each edge the round shares
/// with the cut's own face (a plane face of `out` on the ledge's plane), the rim is followed
/// along the round, from one wall of the opening to the next ([`rim_on`]), until it leaves the
/// round's contacts. A second opening that only touches the first at a vertex is another rim. A
/// rim is the ledge's however far it runs, where the whole of it is proved clear of the plane that
/// ends the round at its other end ([`clear_of`]). One that is not proved clear, or a round
/// whose other end is no plane alone, is left to the ordinary check, as is every other contact of
/// the same round and every contact of another.
fn at_ledges(
    out: &Brep,
    (rounds, ledges_of): (&[Round], &[[Option<Ledged>; 2]]),
    made: &[MadeFace],
    contacts: &[(FaceId, EdgeId, scx_brep::Edge<'_>)],
    tol: f64,
) -> BTreeSet<(EdgeId, EdgeId)> {
    let mut theirs = BTreeSet::new();
    for (r, ledges) in rounds.iter().zip(ledges_of) {
        let own = |of: EdgeId| r.edge == of || r.arcs.iter().any(|(_, e, _)| *e == of);
        for ledge in ledges.iter().flatten() {
            let Some(far) = ledge.far else {
                continue;
            };
            let faces: BTreeSet<FaceId> = made
                .iter()
                .filter(|m| own(m.edge))
                .map(|m| m.face)
                .collect();
            let met: BTreeMap<EdgeId, EdgeId> = contacts
                .iter()
                .filter(|c| own(c.1))
                .map(|c| (c.2.id(), c.1))
                .collect();
            let contact = |e: EdgeId| met.contains_key(&e);
            theirs.extend(
                ledge_rims(out, &faces, &contact, (ledge, far), tol)
                    .into_iter()
                    .filter_map(|e| Some((*met.get(&e)?, e))),
            );
        }
    }
    theirs
}

/// The rims of the openings `ledge` goes through ([`at_ledges`]) in the outline of the round's
/// `faces`, of the edges `contact` holds, each proved clear of the plane `far`.
fn ledge_rims(
    out: &Brep,
    faces: &BTreeSet<FaceId>,
    contact: &dyn Fn(EdgeId) -> bool,
    (ledge, far): (&Ledged, (Point3, Vec3)),
    tol: f64,
) -> BTreeSet<EdgeId> {
    let mut theirs = BTreeSet::new();
    for start in cut_edges(out, faces, ledge, tol) {
        for from in start.ends() {
            let mut rim: Vec<EdgeId> = Vec::new();
            let (mut edge, mut at) = (start.id(), from);
            while let Some(next) = rim_on(out, faces, edge, at)
                && contact(next)
                && !rim.contains(&next)
                && let Some(x) = out.edge(next)
            {
                rim.push(next);
                let [a, b] = x.ends();
                (edge, at) = (next, if a == at { b } else { a });
            }
            let clear = |&e: &EdgeId| out.edge(e).is_some_and(|e| clear_of(e, far, tol));
            if rim.iter().all(clear) {
                theirs.extend(rim);
            }
        }
    }
    theirs
}

/// The edges the round's `faces` share with a plane face of `out` that lies on the ledge's plane:
/// the boundary of the cut the ledge made.
fn cut_edges<'a>(
    out: &'a Brep,
    faces: &'a BTreeSet<FaceId>,
    ledge: &'a Ledged,
    tol: f64,
) -> impl Iterator<Item = scx_brep::Edge<'a>> {
    faces
        .iter()
        .filter_map(|&f| out.face(f))
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(move |e| {
            e.ends().iter().all(|&v| {
                out.vertex(v)
                    .is_some_and(|v| (v.point() - ledge.at).dot(ledge.normal).abs() <= tol)
            }) && e.fins().any(|x| {
                !faces.contains(&x.face)
                    && matches!(out.face(x.face).map(scx_brep::Face::surface),
                        Some(Surface::Plane(p)) if Vec3::from(p.frame().z())
                            .cross(ledge.normal)
                            .length() <= crate::corner::FLUSH)
            })
        })
}

/// The edge the outline of the round's `faces` goes on along past `v`, the end of its edge `e`,
/// round the other faces at `v`: from the face across `e`, over each edge between two faces that
/// are none of the round's, to the next edge of the round. `None` where the faces do not
/// lead there (a face at `v` twice, an edge of more than two faces).
///
/// Where two openings touch at `v`, the faces beyond `e` lead back to the round along the rim of
/// the one `e` bounds, never the other's.
fn rim_on(out: &Brep, faces: &BTreeSet<FaceId>, e: EdgeId, v: VertexId) -> Option<EdgeId> {
    let across = |y: EdgeId, g: FaceId| -> Option<FaceId> {
        let fins: Vec<FaceId> = out.edge(y)?.fins().map(|f| f.face).collect();
        match *fins.as_slice() {
            [a, b] if a == g => Some(b),
            [a, b] if b == g => Some(a),
            _ => None,
        }
    };
    let beside: Vec<FaceId> = out
        .edge(e)?
        .fins()
        .map(|f| f.face)
        .filter(|f| !faces.contains(f))
        .collect();
    let &[mut g] = beside.as_slice() else {
        return None;
    };
    let mut at = e;
    for _ in 0..out.vertex(v)?.edges().count() {
        // `g`'s corner at `v` between `at` and its other edge there
        let mut corners = out.face(g)?.uses().filter_map(|u| {
            let next = u.next();
            (u.end().id() == v).then(|| [u.edge().id(), next.edge().id()])
        });
        let mut of = corners.by_ref().filter(|c| c.contains(&at));
        let (Some([a, b]), None) = (of.next(), of.next()) else {
            return None;
        };
        at = if a == at { b } else { a };
        g = across(at, g)?;
        if faces.contains(&g) {
            return Some(at);
        }
    }
    None
}

/// Whether the whole edge `e` is proved farther than `tol` inside the plane through `at`, on
/// the side of its unit normal `n`: over halvings of the edge, each piece's enclosure. `false` where a piece
/// reaches the plane, or is not told within [`PIECES`].
fn clear_of(e: scx_brep::Edge<'_>, (at, n): (Point3, Vec3), tol: f64) -> bool {
    /// The most pieces an edge is read in.
    const PIECES: usize = 256;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return false;
    };
    let out = e.accuracy().map_or(0.0, |x| x.acc.length().mm());
    let mut left = vec![(interval.min(), interval.max())];
    for _ in 0..PIECES {
        let Some((a, b)) = left.pop() else {
            return true;
        };
        let p = curve.enclose_over(a, b);
        let part = |q: Ivl, o: f64, n: f64| (q - Ivl::from(o)) * Ivl::from(n);
        let off = part(p.x, at.x, n.x) + part(p.y, at.y, n.y) + part(p.z, at.z, n.z);
        if off.lo > tol + out {
            continue;
        }
        let m = 0.5 * (a + b);
        // a point of the edge that is not clear, or no piece left to halve
        if (curve.point(m) - at).dot(n) <= tol + out || !(a < m && m < b) {
            return false;
        }
        left.extend([(a, m), (m, b)]);
    }
    false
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
/// section is not one this module reads. A net in `nets` is read as what it is there.
///
/// # Errors
///
/// A spent budget or a stop, or a reading of the edge that fails.
pub(crate) fn blend_of(
    body: &Brep,
    ask_index: usize,
    ask: &BlendAsk,
    edge: EdgeId,
    nets: &Nets,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Blend>, InsertError> {
    let mut flats = Flats::default();
    Ok(section(
        body, 0, ask_index, ask, edge, true, nets, &mut flats, budget, cx,
    )?
    .ok()
    .and_then(|r| r.blend))
}

/// The round of `edge`: its section from the edge's faces and the ask's size.
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one decision of the section, by the faces and the size"
)]
fn section(
    body: &Brep,
    chain: usize,
    ask_index: usize,
    ask: &BlendAsk,
    edge: EdgeId,
    off: bool,
    nets: &Nets,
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
            // perf: each pole read is paid for, at every call: the edge is read anew by each
            let line = curve.line_within_paid(*interval, tol, || {
                #[cfg(test)]
                crate::trace::sets_the_stop(cx.stop, budget.used());
                crate::insert::spend(budget, cx.stop)
            })?;
            let Some((start, dir)) = line else {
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
    let mut reading = read(body, edge, interval.mid(), budget, cx.stop)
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
                Some(p) => {
                    if matches!(
                        body.face(f).map(scx_brep::Face::surface),
                        Some(Surface::Nurbs(_))
                    ) {
                        reading.stand_on(k, &p, dir);
                    }
                    Some(Surface::Plane(p))
                }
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
                        if matches!(ask.section, Section::Circle | Section::Chord) =>
                    {
                        traced.get_or_insert(f);
                        Some(s.clone())
                    }
                    _ => None,
                },
            },
            // or a sphere or torus about the axis: a wall in every plane through it
            Some(t) => match turned_support(
                body,
                f,
                (&t, ask.section),
                chain,
                tol,
                (nets, flats),
                budget,
                cx,
            )? {
                Some(s) if about_axis(&t, &s, tol) => Some(s),
                Some(s) if matches!(ask.section, Section::Circle | Section::Chord) => {
                    meridian(&t, &s, start, tol).and_then(|(centre, radius)| {
                        *walls.get_mut(k)? = Some(Wall { k, centre, radius });
                        Some(s)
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
    if let Some(face) = traced.or_else(|| other_cone.map(|(_, f, _)| f)) {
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
    // a chamfer read on the straight section beside a wall that bends (below)
    let mut note = None;
    let constant;
    let size = match &ask.size {
        Size::Law(l) => {
            let ends = [e.start().id(), e.end().id()];
            let span = interval.max() - interval.min();
            let on_spine = l
                .on(edge, curve, [interval.min(), interval.max()], ends)
                .ok()
                // (a law read along a curve's arc length, row PF5833, is no law of the
                // straight spine's length below: its edge is no line)
                .filter(|x| len > 0.0 && x.arc_length().is_none())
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
    let mut stands = None;
    let at = if cusp {
        let (_, gap) = decide_sides(body, edge, &reading, size.scale().mm()).map_err(|cause| {
            InsertError::Plan(PlanError::Trace {
                ask: ask_index,
                cause,
            })
        })?;
        // a chamfer's distances along the faces from the edge (row PF5657, the trace's
        // `chamfer_section::knife_at`), its refusals the trace's
        let knife =
            gap.is_some() && ask.section == Section::Chord && matches!(size, Size::Chamfer(_));
        if knife {
            crate::chamfer_section::knife_at(body, edge, &reading, size, budget, cx.stop).map_err(
                |cause| {
                    InsertError::Plan(PlanError::Trace {
                        ask: ask_index,
                        cause,
                    })
                },
            )?
        } else {
            match gap.and_then(|gap| in_cusp(size, ask.section, gap)) {
                Some(at) => at,
                None => return Ok(Err(RollWhy::Section)),
            }
        }
    } else {
        let at = match &law {
            Some(x) => law_at_wedge(x, edge, 0.0, wedge),
            None => size.at_wedge(edge, reading.faces, wedge, ask.section),
        };
        // two distances need no chamfer on the straight section, their feet stand on the faces'
        // curves (below); every other size is taken only where it has one there
        let two = matches!(size, Size::Chamfer(crate::Chamfer::Distances { .. }));
        let at = match at {
            Ok(at) => Some(at),
            Err(_) if two => None,
            Err(_) => return Ok(Err(RollWhy::Section)),
        };
        // a chamfer beside a wall that bends in the section is measured on its curve (row
        // PF2094, [`crate::chamfer_section`]), as the trace measures it; sizes with no chamfer
        // there are refused as the trace refuses them
        match (&law, walls.iter().any(Option::is_some)) {
            (None, true) => {
                match crate::chamfer_section::measured(
                    body,
                    edge,
                    &reading,
                    wedge,
                    size,
                    |f| nets.of(f),
                    budget,
                    cx.stop,
                ) {
                    Ok(m) => {
                        // the trace refuses it on the face (`SizeError::ChamferThroughFace`)
                        if m.through(ask.section).is_some() {
                            return Ok(Err(RollWhy::Section));
                        }
                        // the offsets of its feet belong to nearer feet too (row PF9405: placed by
                        // them it came out as a sliver past two arcs cut short by a flat), or no
                        // offsets state them (row PF11621: 1.8 down a flat and 9.2 round a shaft of
                        // 15 were built as 6.1 and 14.6): the feet stand where they are asked, as
                        // the trace holds them
                        let curved = m.curved().filter(|_| !m.twinned());
                        let asked = match curved {
                            Some(_) => None,
                            None => m.feet_as_asked(reading.faces),
                        };
                        if let Some(feet) = asked {
                            let Ok(Some(law)) = size.held(edge, reading.faces, wedge, ask.section)
                            else {
                                return Ok(Err(RollWhy::Section));
                            };
                            stands = Some(feet);
                            let setbacks = feet.map(Vec3::length);
                            crate::size::AtWedge {
                                size: law.size(),
                                offsets: setbacks,
                                setbacks,
                            }
                        } else if let Some(c) = curved {
                            crate::size::AtWedge {
                                size: scx_surface::blend::Size::Offsets(
                                    c.offsets.map(Length::from_mm),
                                ),
                                offsets: c.offsets,
                                setbacks: c.setbacks,
                            }
                        } else {
                            // read on the straight section: named where its sizes are not the
                            // ones asked (row PF4830, as the trace names its links, PF4823)
                            if let crate::chamfer_section::Measure::Exact { exact, .. } = m {
                                // two distances with no feet on the faces' curves have no chamfer
                                if exact.of_distances() {
                                    return Ok(Err(RollWhy::Section));
                                }
                                note = exact.note(tol);
                            }
                            let Some(at) = at else {
                                return Ok(Err(RollWhy::Section));
                            };
                            at
                        }
                    }
                    Err(e) if crate::carry_on::stops(e.kind()) => {
                        return Err(crate::carry_on::stopped(e.kind(), cx));
                    }
                    Err(_) => return Ok(Err(RollWhy::Section)),
                }
            }
            _ => match at {
                Some(at) => at,
                None => return Ok(Err(RollWhy::Section)),
            },
        }
    };
    // the section's growth per unit length: the law's value at the edge's end over its start's
    let grow = match &law {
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
    // the ball across the edge's wedge; on a wall [`walled`] places it below instead, so a
    // knife edge (a cusp: no wedge to read it across) needs none here (row PF4426: a round
    // on the knife edge, its ball outside the wall's circle as the pin's continued wall
    // places it, was refused as no section)
    // perf: PF4426: a cusp round that keeps nothing (1000 on the 851 knife part) now builds
    // its region and Boolean before the trim refuses it, 2.34x main's refusal (0.16x the pin's)
    let mut circle = if circle {
        let [r, r1] = at.offsets;
        if !matches!(
            (r - r1).abs().partial_cmp(&(1e-12 * r.max(1.0))),
            Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
        ) {
            return Ok(Err(RollWhy::Section));
        }
        if cusp {
            // a cusp always has a wall (`cusp` above), whose [`walled`] sets the centre
            Some((Vec3::new(0.0, 0.0, 0.0), r))
        } else {
            let Some(bis) = unit(ia + ib) else {
                return Ok(Err(RollWhy::Section));
            };
            let half = fmath::sin(0.5 * wedge);
            if half.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return Ok(Err(RollWhy::Section));
            }
            Some((bis * (r / half), r))
        }
    } else {
        None
    };
    // on a wall, the ball (a chord's offsets' meet) is placed on the plane and the wall's
    // circle, or on the two walls' circles; a chord width is the feet's distance there, not
    // across the edge's wedge
    if let Some(at_feet) = stands {
        feet = at_feet.map(back);
    } else if walls.iter().any(Option::is_some) {
        let offsets = match ask.size {
            Size::ChordWidth(width) => match wall_width(walls, [ia, ib], dir, width.mm()) {
                Some(r) => [r; 2],
                None => return Ok(Err(RollWhy::Section)),
            },
            _ => at.offsets,
        };
        let Some((at_feet, centre)) = walled(walls, [ia, ib], dir, offsets, cusp) else {
            return Ok(Err(RollWhy::Section));
        };
        feet = at_feet;
        circle = circle.map(|_| (centre, offsets[0]));
    }
    // a circle's section lies on the axis's one side
    let mut pole = None;
    if let Some(t) = turned {
        let x0 = unit(start - t.centre).unwrap_or(dir);
        let least = feet
            .iter()
            .map(|f| t.radius + f.dot(x0))
            .fold(t.radius, f64::min);
        if least < -tol {
            return Ok(Err(RollWhy::Section));
        }
        // row PF5630: a section reaching the axis within the tolerance is refused, but for the
        // fixed ball ([`fixed_ball`]): a circular round inside its coaxial cylinder as wide as
        // the ball, against the plane square to the axis, its plane foot and centre on the
        // axis to arithmetic precision (#34105's corner rounded past its thickness, the second
        // pass's arc; the pin's sheet there is that sphere). Its plane foot and centre are put
        // on the axis, so the region turns to a pole on the sphere. A foot in the band by any
        // other way (a frustum's rim rounded to its axis, a chord) is not a collapsed offset
        // (review 1218zzBG) and stays refused.
        if least <= tol {
            let Some((k, exact)) = fixed_ball(&t, x0, &on, &walls, circle, &feet)
                .filter(|_| law.is_none() && matches!(ask.size, Size::Radius(_)))
            else {
                return Ok(Err(RollWhy::Section));
            };
            let onto = |v: &mut Vec3| *v -= x0 * (t.radius + v.dot(x0));
            if let Some(f) = feet.get_mut(k) {
                onto(f);
            }
            if let Some((c, _)) = circle.as_mut() {
                onto(c);
            }
            pole = Some((k, exact));
        }
    }
    let blend = if off || law.is_some() || smooth {
        let most = 1.0_f64.max(1.0 + grow * len);
        let reach = most * (2.0 * sa.max(sb) + at.offsets[0].max(at.offsets[1]));
        let (sides, _) = decide_sides(body, edge, &reading, at.offsets[0].max(at.offsets[1]))
            .map_err(|cause| InsertError::Plan(PlanError::trace(ask_index, cause)))?;
        let rails: Vec<Option<(Curve, Option<Extent1d>)>> = feet
            .iter()
            .map(|foot| match &law {
                // the rail is the foot's scaled copy, a line through the cone's apex
                Some(x) if linear(x.values()) => Line::new(start + *foot, dir + *foot * grow)
                    .ok()
                    .map(|l| (Curve::Line(l), Extent1d::new(-reach, len + reach))),
                // or a curved law's, the polynomial `start + dir x + foot law(x) / law(0)`
                Some(x) => {
                    let over = Extent1d::new(-reach, len + reach);
                    over.and_then(|o| crate::crease_net::law_rail(start, dir, *foot, x, o))
                        .map(|c| (c, over))
                }
                None => rail(curve, *interval, start, dir, *foot, reach, turned),
            })
            .collect();
        // row PF5630: the fixed ball's plane foot, on the axis, rails at one point, the
        // sphere's pole on the plane square to the axis; its rail circle has no radius
        let mut supports = Vec::with_capacity(2);
        for (k, (((s, rail), side), foot)) in on.iter().zip(rails).zip(sides).zip(&feet).enumerate()
        {
            let at_pole = pole.is_some_and(|(p, _)| p == k);
            let pc = match (at_pole, s, rail) {
                (true, Surface::Plane(pl), _) => match pl.closest(start + *foot) {
                    Closest::One(f) => crate::closed::constant2(f.at),
                    _ => None,
                },
                (false, _, Some((c, Some(over)))) => {
                    pcurve_of(&c, s, over, cx.doc.resolution()).ok()
                }
                // a pole on a curved support, or no rail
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
    // row PF5630: the fixed ball's definition is that sphere, its centre where the section's
    // ball is and of its radius (review 1218zzBG: the face and its record one analytic class)
    if let Some((_, exact)) = pole {
        let same = |b: &Blend| match (b.exact(), circle) {
            (Some(ExactRound::Sphere(sp)), Some((c, r))) => {
                (sp.frame().origin() - (start + c)).length() <= exact
                    && (sp.radius().mm() - r).abs() <= exact
            }
            _ => false,
        };
        if !blend.as_ref().is_some_and(same) {
            return Ok(Err(RollWhy::Section));
        }
    }
    let taper = match (&law, &blend) {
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
                let (Some(x), Some(run)) = (&law, Extent1d::new(0.0, len)) else {
                    return Ok(Err(RollWhy::NotExact));
                };
                let folds = b
                    .balls_fold(run, tol, [false; 2], cx.stop)
                    .map_err(|_| InsertError::Stopped)?;
                // a linear rolling-ball law is its cone (above); a cross-section law's
                // sections are square to the edge, linear or not
                let rolling = x.round() == LawRound::RollingBall;
                if (rolling && linear(x.values())) || !folds.is_clear() {
                    return Ok(Err(RollWhy::Section));
                }
                Some(Taper::Net {
                    law: x.clone(),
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
        equal_chamfer: match (&ask.size, ask.section) {
            (Size::Chamfer(crate::Chamfer::Equal(d)), Section::Chord) => Some(d.mm()),
            _ => None,
        },
        ends: [e.start().id(), e.end().id()],
        faces: reading.faces,
        blend,
        turned,
        walls,
        taper,
        off: [false; 2],
        floors: [None; 2],
        note,
        arcs: Vec::new(),
        across: Vec::new(),
        beside: Vec::new(),
        landed: <[_; 2]>::default(),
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
    dir: Vec3,
    offsets: [f64; 2],
    cusp: bool,
) -> Option<([Vec3; 2], Vec3)> {
    let w = match walls {
        [Some(a), Some(b)] => return two_walls([a, b], into, dir, offsets),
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
///
/// The circles meet on a line square to the axes' own line and to the edge `dir`, and it is read
/// from those two (row `PF8943`). It was read from the walls' tangents, which say nothing where the
/// wedge's middle runs along the axes' line: at a square corner of a hollow and a bulging wall of
/// one radius only rounding was left of it, and the feet stood anywhere on the walls.
fn two_walls(
    w: [Wall; 2],
    into: [Vec3; 2],
    dir: Vec3,
    offsets: [f64; 2],
) -> Option<([Vec3; 2], Vec3)> {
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
    let across = unit(dir.cross(e))?;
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
fn wall_width(walls: [Option<Wall>; 2], into: [Vec3; 2], dir: Vec3, width: f64) -> Option<f64> {
    let apart =
        |r: f64| walled(walls, into, dir, [r; 2], false).map(|([a, b], _)| (a - b).length());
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

/// The fixed ball of a turned section reaching the axis (row `PF5630`, review 1218zzBG): a
/// circular round (`circle`, the ball's centre and radius `r` from the edge's start) between
/// the plane square to `t`'s axis and the coaxial cylinder as wide as the ball, the plane's
/// foot and the centre on the axis and the cylinder's radius `r`, each to arithmetic precision
/// (`1e-12` of the larger radius, as the section's two offsets are compared), both feet on the
/// ball and the cylinder's foot on the cylinder. Every ball that touches both supports is then
/// the one sphere about the axis (the pin's collapsed-offset ball, its sheet's sphere). The
/// plane's index among `on`, and that precision; `None` for any other section (a wall's, a
/// chord's, a cone's, or a foot only within the tolerance of the axis).
fn fixed_ball(
    t: &Turned,
    x0: Vec3,
    on: &[Surface],
    walls: &[Option<Wall>; 2],
    circle: Option<(Vec3, f64)>,
    feet: &[Vec3; 2],
) -> Option<(usize, f64)> {
    let (c, r) = circle?;
    if walls.iter().any(Option::is_some) {
        return None;
    }
    let [a, b] = *feet;
    let (k, cy, plane, wall) = match on {
        [Surface::Plane(_), Surface::Cylinder(cy)] => (0, cy, a, b),
        [Surface::Cylinder(cy), Surface::Plane(_)] => (1, cy, b, a),
        _ => return None,
    };
    let big = cy.radius().mm();
    let exact = 1e-12 * big.max(r);
    let from_axis = |v: Vec3| t.radius + v.dot(x0);
    let on_ball = |f: Vec3| ((f - c).length() - r).abs() <= exact;
    ((big - r).abs() <= exact
        && from_axis(plane).abs() <= exact
        && from_axis(c).abs() <= exact
        && (from_axis(wall) - big).abs() <= exact
        && on_ball(plane)
        && on_ball(wall))
    .then_some((k, exact))
}

/// The surface of `f` a turned round stands on: its reading or its own, and where that is a net, the plane
/// ([`Flats::plane`]), cylinder or cone it is proved to be over the face ([`crate::flat::read_as`]), where
/// the operation promotes geometry (row PF13352). Only for a round along an arc: a full circle's rim and a
/// chamfer's have their own readings of the nets beside them, which come after this one's refusal.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
///
/// perf: at most two recognitions per net face beside a turned edge, each paid.
fn turned_support(
    body: &Brep,
    f: FaceId,
    (t, section): (&Turned, Section),
    chain: usize,
    tol: f64,
    (nets, flats): (&Nets, &mut Flats),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Surface>, InsertError> {
    let own = nets.surface(body, f);
    let arc_round = matches!(section, Section::Circle) && !t.whole;
    if !matches!(own, Some(Surface::Nurbs(_))) || !arc_round || !cx.promotes() {
        return Ok(own.cloned());
    }
    if let Some(p) = flats.plane(body, f, chain, budget, cx)? {
        return Ok(Some(Surface::Plane(p)));
    }
    Ok(crate::flat::read_as(body, f, tol, budget, cx.stop)?)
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
    z.cross(t.axis).length() <= 1e-9 && centre_on_axis(t, f.origin(), tol)
}

/// Whether `o` lies on `t`'s axis, within `tol` across it.
fn centre_on_axis(t: &Turned, o: Point3, tol: f64) -> bool {
    let off = o - t.centre;
    let across = off - t.axis * off.dot(t.axis);
    across.length() <= tol
}

/// The support of the turned round `r` that is a sphere wall (row PF6220: taken by
/// [`meridian`] about any line through its centre), whatever its frame.
fn sphere_wall(body: &Brep, r: &Round) -> Option<FaceId> {
    r.turned?;
    r.walls.iter().flatten().find_map(|w| {
        let f = *r.faces.get(w.k)?;
        match body.face(f)?.surface() {
            Surface::Sphere(_) => Some(f),
            _ => None,
        }
    })
}

/// A sphere or torus `s` about `t`'s axis as a [`Wall`] of the circular edge starting at
/// `start`: in the plane through the axis there it is one circle through the edge (the
/// sphere's great circle, the torus's tube on the edge's side of the axis), the same in every
/// such plane, so the section is still one, turned with the edge. The vector from `start` to
/// that circle's centre, and its radius; `None` for another surface or one not through the
/// edge within `tol`.
fn meridian(t: &Turned, s: &Surface, start: Point3, tol: f64) -> Option<(Vec3, f64)> {
    let (o, radius) = match s {
        // a sphere is turned into itself about every line through its centre: its frame's
        // own axis is not asked (rows PF5936, PF6220: a dimple's sphere met by a notch's walls, whose
        // edges turn about the lines through the centre square to each wall)
        Surface::Sphere(sp) if centre_on_axis(t, sp.frame().origin(), tol) => {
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
pub(crate) const SMOOTH: f64 = 1e-6;

/// Whether the blend of `e` stops at `v` ([`Plan::stops_at`]) before its rail on `face` comes to `p`, where the
/// rail leaves that face toward `v`: the wall there faces the blend, `p` lies behind its plane by more than the
/// resolution, and the face goes on past the rail ([`contact_clear`]). The blend ends on that plane, so `p` is
/// outside the stretch of the rail that is kept, and the wall the rail would run into there has no part in it (row
/// PF11166). Behind the plane of an outer side of the part, which faces away from the blend, is all of the blend, and
/// that tells nothing. The caller asks of a leave the end it belongs to ([`crate::Leave::end`]), never the other: from
/// there a wall between the two ends would look to be behind it.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn stops_before(
    body: &Brep,
    plan: &Plan,
    (e, v, face): (EdgeId, VertexId, FaceId),
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(x) = body.vertex(v).filter(|_| plan.stops_at(e, v)) else {
        return Ok(false);
    };
    let mut es: Vec<EdgeId> = Vec::new();
    for o in x.edges() {
        cx.stop.check()?;
        budget.charge(1)?;
        es.push(o.id());
    }
    es.sort_unstable();
    es.dedup();
    let Some(n) = end_face(body, e, &es).and_then(|g| crate::runout::outward(body, g)) else {
        return Ok(false);
    };
    let Some(along) = crate::round_into_wall::leaving(body, e, v) else {
        return Ok(false);
    };
    let out = p - x.point();
    let faces_it = n
        .dot(along)
        .partial_cmp(&(SMOOTH * n.length() * along.length()))
        == Some(std::cmp::Ordering::Greater);
    if !faces_it || out.dot(n) >= -cx.doc.resolution().approx().mm() {
        return Ok(false);
    }
    contact_clear(body, (e, face), out - along * out.dot(along), budget, cx)
}

/// Whether some of `face` is left past the contact of a blend of `e`, `foot` in from it, at the edge's middle.
/// Not so for a contact on the face's far edge: an end there keeps the route it has without this.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn contact_clear(
    body: &Brep,
    (e, face): (EdgeId, FaceId),
    foot: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let (Some(into), Some(edge)) = (unit(foot), body.edge(e)) else {
        return Ok(false);
    };
    let (a, b) = (edge.start().point(), edge.end().point());
    let past = a + (b - a) * 0.5 + foot + into * (2.0 * cx.doc.resolution().zone().mm());
    let on = scx_bodyq::face_contains(body, face, past, budget, cx.stop);
    Ok(!crate::insert::not_on(on)?)
}

/// Whether the straight round `r` of one size ends at `v` on a planar wall its edge runs into with both its
/// rails coming to the wall's plane: each on its face, that face's boundary included, or carried on
/// past `v` in the line of the edge between its face and the wall ([`runs_into`]). It ends on that
/// plane whichever way the trace read the end: a contact on the far edge of its face, or a blend
/// deeper down the other face than its edge's side is long, is not traced to the wall (row PF7818).
/// Not where a rail leaves its face on the way, over a wall between the edge's ends: that blend is
/// not on its faces, and stays refused (row PF4948), but for a leave behind the plane of an end the blend stops
/// at ([`stops_before`]). Nor where another chain of the plan blends an
/// edge of one of its faces: two rounds that use up the face between them on a floor meet in one
/// edge there, which their own route writes (rows PF5201, PF7192). Nor where the contact leaves a
/// strip of its face the ask keeps ([`strip_stays`]).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF7818: at an end on a wall not traced to run out, up to four points read in the faces
fn ends_on_wall(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    r: &Round,
    v: VertexId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let end = CornerKind::End(EndKind::OnEndFace);
    let straight = r.turned.is_none() && r.taper.is_none();
    if !straight || plan.corner(v).map(crate::Corner::kind) != Some(end) {
        return Ok(false);
    }
    let Some(x) = body.vertex(v) else {
        return Ok(false);
    };
    let mut es: Vec<EdgeId> = x.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    let Some((g, n)) =
        end_face(body, r.edge, &es).and_then(|g| Some((g, crate::runout::outward(body, g)?)))
    else {
        return Ok(false);
    };
    let (d, at) = (at_end(r, v).0, x.point());
    if n.dot(d).partial_cmp(&(SMOOTH * n.length() * d.length()))
        != Some(std::cmp::Ordering::Greater)
    {
        return Ok(false);
    }
    let shares = |f: FaceId| {
        body.face(f).is_some_and(|f| {
            f.uses().any(|u| {
                plan.chains().iter().enumerate().any(|(c, other)| {
                    c != r.chain
                        && other
                            .chain()
                            .links()
                            .iter()
                            .any(|l| l.covers(u.record().edge))
                })
            })
        })
    };
    if r.faces.into_iter().any(shares) {
        return Ok(false);
    }
    let tol = cx.doc.resolution().approx().mm();
    let (Some(run), Some(edge)) = (unit(d), body.edge(r.edge)) else {
        return Ok(false);
    };
    let (a, b) = (edge.start().point(), edge.end().point());
    let length = (b - a).length();
    // the trace starts at the edge's middle, so a rail not on its face all along is off it there or
    // is found to leave it between the edge's ends
    for o in plan.overflows() {
        cx.stop.check()?;
        budget.charge(1)?;
        let Overflow::Leaves {
            chain,
            run: k,
            leave,
        } = o
        else {
            continue;
        };
        let along = (leave.point - at).dot(run);
        if *chain != r.chain || along <= tol || along >= length - tol {
            continue;
        }
        // the end the rail runs to there, where it is this edge's own
        let toward = (plan.chains().get(*chain))
            .and_then(|c| c.trace()?.runs().get(*k)?.pieces().ends(body))
            .and_then(|x| x.get(leave.end()).copied())
            .filter(|w| r.ends.contains(w));
        let (Some(w), Some(&face)) = (toward, r.faces.get(leave.rail())) else {
            return Ok(false);
        };
        if !stops_before(body, plan, (r.edge, w, face), leave.point(), budget, cx)? {
            return Ok(false);
        }
    }
    let on = |face, q, budget: &mut Budget| match scx_bodyq::face_contains(
        body, face, q, budget, cx.stop,
    ) {
        Ok(on) => Ok(on),
        Err(scx_bodyq::BodyqError::Cancelled) => Err(InsertError::Stopped),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(InsertError::Exhausted(Exhausted { limit }))
        }
        Err(_) => Ok(false),
    };
    let middle = a + (b - a) * 0.5;
    for (k, (face, foot)) in r.faces.into_iter().zip(r.feet).enumerate() {
        if !on(face, middle + foot, budget)?
            || strip_stays(body, asks, r, (face, middle + foot), budget, cx)?
        {
            return Ok(false);
        }
        if runs_into(body, r, k, &es, at, (g, n), tol) {
            continue;
        }
        let (o, rd) = r.rail(k);
        let q = o + rd * (n.dot(at - o) / n.dot(rd));
        if !on(face, q, budget)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `r`'s contact at `foot` on `face`, at its edge's middle, leaves a strip there beside
/// another edge of the face that the size asked keeps ([`crate::asked_rail::stands`], row PF6447),
/// though it is no wider than two zones: the trim's Booleans would close it, and split that edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn strip_stays(
    body: &Brep,
    asks: &[BlendAsk],
    r: &Round,
    (face, foot): (FaceId, Point3),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    use crate::asked_rail::{Asked, Built, stands};
    let (Some(ask), Some(f)) = (asks.get(r.ask), body.face(face)) else {
        return Ok(false);
    };
    let reach = 2.0 * cx.doc.resolution().zone().mm();
    for g in f.uses().map(|u| u.record().edge).filter(|g| *g != r.edge) {
        let Some(e) = body.edge(g) else { continue };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if !near_segment(foot, e.start().point(), e.end().point(), reach) {
            continue;
        }
        let (at, beside) = ((r.edge, face), (curve, *interval));
        match stands(
            body,
            at,
            &ask.size,
            Built::Foot(foot),
            beside,
            budget,
            cx.stop,
        ) {
            Ok(Some(Asked::Past | Asked::Open(_))) => return Ok(true),
            Ok(Some(Asked::Within) | None) => {}
            Err(Halt::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(Halt::Stopped) => return Err(InsertError::Stopped),
        }
    }
    Ok(false)
}

/// The edges at `v` that make its corner, each once. A face's seam ending there (one face on both
/// sides) is none of them: the face runs on smoothly across it (row PF6346: a sphere's seam
/// through a box's corner). A sheet's free edge has one side, so it is one.
pub(crate) fn corner_edges(body: &Brep, v: VertexId) -> Option<Vec<EdgeId>> {
    let mut es: Vec<EdgeId> = body
        .vertex(v)?
        .edges()
        .filter(|e| {
            let mut faces = e.fins().map(|f| f.face);
            let [Some(one), Some(other)] = [faces.next(), faces.next()] else {
                return true;
            };
            one != other || faces.any(|f| f != one)
        })
        .map(scx_brep::Edge::id)
        .collect();
    es.sort_unstable();
    es.dedup();
    Some(es)
}

/// Whether the trim cuts the regions of the edges `on`, those of a request at `v`, at that corner,
/// `others` the corner's other edges: the one answer for the trim itself ([`end_cut`]), for who
/// asks it, and for the ends it leaves to the faces' route ([`crate::plan::cut_in_turn`]).
/// - Where one edge ends: not on two end faces, which that route cuts.
/// - Where edges meet: at three edges, or where an edge split between the same two faces runs on.
///
/// An end of still more faces is the trim's to answer, from its section.
pub(crate) fn takes_corner(body: &Brep, on: &[EdgeId], others: &[EdgeId], v: VertexId) -> bool {
    if let &[e] = on {
        let faces: Vec<FaceId> = body
            .edge(e)
            .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
        return <[FaceId; 2]>::try_from(faces)
            .ok()
            .and_then(|s| crate::corner::two_end_faces(body, others, s))
            .is_none();
    }
    match corner_edges(body, v).as_deref() {
        Some(&[a, b]) => crate::plan::continues_at(body, a, b, v),
        Some(es) => es.len() == 3,
        None => false,
    }
}

/// Whether the turn at `v` of the straight edges `on`, one other edge there, is one whose two
/// regions run on past the vertex and leave the part there (row `PF12247`): the two share a plane,
/// whose corner at `v` is convex, and each one's other face is a plane or a cylinder along the
/// edge with the part inside it. [`turn_walls`] cuts each region on the other's wall, on the tangent
/// plane along the edge of a cylinder: so the edge runs along the cylinder over the whole part, to
/// its resolution.
///
/// # Errors
///
/// A spent budget: the part's box, read where such a cylinder is beside the turn, is paid for.
pub(crate) fn runs_on_at_turn(
    body: &Brep,
    on: &[EdgeId],
    v: VertexId,
    budget: &mut Budget,
) -> Result<bool, Halt> {
    // the largest sine off a cylinder's axis, over the walls that are one
    let mut lean: Option<f64> = None;
    let mut read = || {
        let &[a, b] = on else { return None };
        let at = body.vertex(v)?.point();
        let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
            let f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
            f.try_into().ok()
        };
        let (fa, fb) = (faces(a)?, faces(b)?);
        let mut both = fa.iter().filter(|f| fb.contains(f));
        let (shared, None) = (*both.next()?, both.next()) else {
            return None;
        };
        if !matches!(body.face(shared)?.surface(), Surface::Plane(_)) {
            return None;
        }
        // the direction away from the vertex, and the other face's normal out of the part
        let mut side = |e: EdgeId, fs: [FaceId; 2]| {
            let edge = body.edge(e)?;
            let EdgeShape::Curve {
                curve: Curve::Line(line),
                ..
            } = edge.shape()
            else {
                return None;
            };
            // the line's own, from the end the vertex is: a chord to the vertex turns on a short edge by
            // what the vertex is off the line
            let d = unit(line.direction())?;
            let d = if edge.start().id() == v { d } else { -d };
            let g = fs.into_iter().find(|f| *f != shared)?;
            let n = crate::cliff::outward_at(body, g, at)?;
            let bulges = match body.face(g)?.surface() {
                Surface::Plane(_) => true,
                Surface::Cylinder(c) => {
                    let (z, out) = (c.frame().z().as_vec(), at - c.frame().origin());
                    let off = z.cross(d).length();
                    lean = Some(lean.map_or(off, |l| l.max(off)));
                    off <= 1e-9 && n.dot(out - z * out.dot(z)) > 0.0
                }
                _ => false,
            };
            bulges.then_some((d, n))
        };
        let ((da, na), (db, nb)) = (side(a, fa)?, side(b, fb)?);
        // only a margin for the sign: the corner is convex, no distance is read from it
        Some(da.dot(nb) < -1e-6 && db.dot(na) < -1e-6)
    };
    if read() != Some(true) {
        return Ok(false);
    }
    let Some(lean) = lean else { return Ok(true) };
    // the body's boxes are read all at once where none was asked for yet
    let records = body.faces().len() + body.edges().len();
    budget.charge(records as u64).map_err(Halt::Exhausted)?;
    let tol = body.resolution().approx().mm();
    Ok(body.bounding_box().is_some_and(|b| {
        let [first, rest @ ..] = b.corners();
        let across = rest.iter().map(|p| (*p - first).length());
        lean * across.fold(0.0, f64::max) <= tol
    }))
}

/// The first turn of two straight chamfers whose rails on the plane they share meet off that
/// face (row `PF12247`: round the back of a slot in a post, the corner its top's chamfers mitre at
/// lies past the post's rim), as the overflow of one of them: the face ends there in more pieces
/// than its rails, which the crease trim cuts. Read from the two sections before anything is built.
///
/// Or the first turn of two straight blends, chamfers or rounds, one of whose other rails meets
/// the corner's third edge at its far end or past it (row `PF12081`): a short edge that the top's
/// blend passes on its way to the next side, while the upright's still leaves some of the side
/// between them. That rail ends on an edge that is not at the corner, whatever the angle the next
/// side turns by, so no trim of the third edge holds its end ([`past_third`]). The third edge is
/// convex: about a concave one, a pocket's upright as long as its rim's rounds are wide, the blends
/// turn.
///
/// `None` where every such turn's rails meet on the face and end on the third edge, or none is read.
///
/// # Errors
///
/// [`InsertError`] only where the budget runs out or the call is stopped.
pub(crate) fn turn_off(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Overflow>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = Flats::default();
    // the chain each edge is on, read where there is such a turn
    let mut chain_of: Option<BTreeMap<EdgeId, usize>> = None;
    for c in plan.corners() {
        // two corners an asked edge at most, each read by the plan already: a turn is paid for
        let (&[a, b], &[third], v) = (c.blended(), c.others(), c.vertex()) else {
            continue;
        };
        if c.kind() != CornerKind::Turn {
            continue;
        }
        pay(budget, cx.stop, 1)?;
        if chain_of.is_none() {
            let mut of = BTreeMap::new();
            for (k, p) in plan.chains().iter().enumerate() {
                for l in p.chain().links() {
                    pay(budget, cx.stop, 1)?;
                    for e in l.pieces().iter() {
                        of.entry(e).or_insert(k);
                    }
                }
            }
            chain_of = Some(of);
        }
        let mut pair = Vec::with_capacity(2);
        let mut chords = true;
        for e in [a, b] {
            budget.charge(1)?;
            let line = straight(body, e, tol, budget, cx.stop)?;
            let of = chain_of
                .as_ref()
                .and_then(|of| of.get(&e))
                .and_then(|&k| Some((k, plan.chains().get(k)?)))
                .filter(|(_, p)| line && p.bend() == Bend::Convex)
                .and_then(|(k, p)| Some((k, p.ask(), asks.get(p.ask())?)))
                .filter(|(_, _, ask)| {
                    matches!(ask.section, Section::Chord | Section::Circle)
                        && !matches!(ask.size, Size::Law(_))
                });
            let Some((chain, at, ask)) = of else { break };
            chords &= ask.section == Section::Chord;
            let nets = Nets::default();
            let Ok(r) = section(
                body, chain, at, ask, e, false, &nets, &mut flats, budget, cx,
            )?
            else {
                break;
            };
            pair.push(r);
        }
        let ([r, o], Some(at)) = (pair.as_slice(), body.vertex(v)) else {
            continue;
        };
        let (dr, fr, _) = at_end(r, v);
        let (d, fo, _) = at_end(o, v);
        let mut shared = (0..2).flat_map(|i| (0..2).map(move |j| (i, j)));
        let feet = shared
            .find(|(i, j)| r.faces.get(*i) == o.faces.get(*j))
            .filter(|(i, _)| r.walls.get(*i).is_some_and(Option::is_none))
            .and_then(|(i, j)| Some((*r.faces.get(i)?, *fr.get(i)?, *fo.get(j)?)));
        let Some((face, p, q)) = feet else { continue };
        for (r, d, feet) in [(r, dr, fr), (o, d, fo)] {
            if let Some(off) = past_third(body, r, (v, third), (d, feet), face, tol)
                && straight(body, third, tol, budget, cx.stop)?
                && crate::carry_on::concave_edge(body, third, chord(body, third), budget, cx)?
                    == Some(false)
            {
                return Ok(Some(off));
            }
        }
        if !chords {
            continue;
        }
        // `p + s dr` on the other rail, `q` along `d`: square to `d` in the plane they share
        let across = dr - d * dr.dot(d);
        let l = across.dot(across);
        if l <= 1e-12 {
            continue;
        }
        let met = at.point() + p + dr * ((q - p).dot(across) / l);
        let on = crate::tight::on_face_within(body, face, met, tol, false, budget, cx.stop)
            .map_err(|h| match h {
                Halt::Exhausted(x) => InsertError::Exhausted(x),
                Halt::Stopped => InsertError::Stopped,
            })?;
        if on == Some(false) {
            return Ok(Some(Overflow::Off {
                chain: r.chain,
                edge: r.edge,
                face,
            }));
        }
    }
    Ok(None)
}

/// Whether the edge `e` is straight within `tol`, a spline drawn straight among them: a unit paid
/// before each pole is read.
fn straight(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(false);
    };
    let line = curve.line_within_paid(*interval, tol, || pay(budget, stop, 1))?;
    Ok(line.is_some())
}

/// The length of the edge `e` from end to end, the size its bend is read at.
fn chord(body: &Brep, e: EdgeId) -> f64 {
    body.edge(e)
        .map_or(0.0, |e| (e.end().point() - e.start().point()).length())
}

/// The overflow of the blend `r` at the turn `v`, away from it along `d` with its feet at `feet`,
/// where its rail on the face it does not share (`shared` is the turn's own) meets the line of the
/// corner's `third` edge, taken as straight, at that edge's far end, within `tol`, or past it
/// ([`turn_off`]).
fn past_third(
    body: &Brep,
    r: &Round,
    (v, third): (VertexId, EdgeId),
    (d, feet): (Vec3, [Vec3; 2]),
    shared: FaceId,
    tol: f64,
) -> Option<Overflow> {
    let side = r.faces.iter().position(|f| *f != shared)?;
    // on a wall that bends the foot is off the rail's own line on it
    r.walls.get(side).filter(|w| w.is_none())?;
    let (&face, foot) = (r.faces.get(side)?, *feet.get(side)?);
    let edge = body
        .edge(third)
        .filter(|e| e.fins().any(|f| f.face == face))?;
    let (at, far) = match edge.ends() {
        [a, b] if a == v && b != v => (a, b),
        [a, b] if b == v && a != v => (b, a),
        _ => return None,
    };
    let run = body.vertex(far)?.point() - body.vertex(at)?.point();
    let len = run.length();
    let u = run * (1.0 / len);
    // the third edge's part square to the rail, in the plane they share
    let across = u - d * u.dot(d);
    let l = across.dot(across);
    (len > 0.0 && l > 1e-12 && foot.dot(across) / l >= len - tol).then_some(Overflow::Off {
        chain: r.chain,
        edge: r.edge,
        face,
    })
}

/// The plane cutting `r`'s region at its end vertex `v` (module docs), `ahead` where it ends
/// there on a wall ([`ends_on_wall`]).
#[allow(clippy::too_many_arguments)]
fn end_cut(
    body: &Brep,
    plan: &Plan,
    rounds: &[Round],
    r: &Round,
    (v, ahead): (VertexId, bool),
    (flats, promotes): (&Flats, bool),
    tangents: &[(FaceId, Vec3)],
    held: Option<&(FaceId, Surface, f64)>,
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Cut, NoCut> {
    let (Some(vx), Some(es)) = (body.vertex(v), corner_edges(body, v)) else {
        return Err(RollWhy::Crowded { vertex: v }.into());
    };
    // an end on two end faces at a vertex of four edges, cut by one of them alone (row
    // PF1436, [`short_face`]; a turned round's, row PF2306, [`turned_short_face`]), or run on
    // past both where the rails reach them in crossing order (row PF4499); any other
    // vertex of more than three edges is crowded. A vertex of two edges only splits the
    // chain's edge between the same two faces (row PF4004: a straight edge split where its
    // side face is one plane across the split): a plain join of the chain's links, cut on
    // the shared section as at any other ([`section_cut`])
    let short = es.len() == 4
        && r.taper.is_none()
        && plan.corner(v).map(crate::Corner::kind) == Some(CornerKind::End(EndKind::OnEndFace));
    let split = es.len() == 2
        && plan.corner(v).map(crate::Corner::kind)
            == Some(CornerKind::Join(crate::JoinKind::Plain));
    // the picked edge stored in pieces, the next one not asked: it ends on its section there
    // (row PF9308, Brett D166)
    let split = split
        || plan.stops()
            && es.len() == 2
            && matches!(
                plan.corner(v).map(crate::Corner::kind),
                Some(CornerKind::End(EndKind::AtSmooth { .. }))
            );
    // asked to stop there, it ends on the plane of the level top, one face or several, also where the top
    // beside it comes to rise before the feet (row PF12983). Where the top rises so flat that a rail, followed past
    // the vertex, runs out before it comes to it, the end is the same one (#4598)
    if es.len() > 2
        && r.turned.is_none()
        && plan.stops_at(r.edge, v)
        && matches!(
            plan.corner(v).map(crate::Corner::kind),
            Some(CornerKind::End(EndKind::OnEndFace | EndKind::RunsOut))
        )
        && let Some(cut) = stopped_under_rise(body, &es, r, v, flats, tol, (&mut *budget, stop))?
    {
        return Ok(cut);
    }
    // one curved end face's surface holds the other's side edge, which ends short of the rail
    // (row PF6974)
    if let Some(held) = held
        && let Some(c) = plan.corner(v)
        && let Some(cut) = held_cut(body, c.others(), r, v, held, flats, tol)
    {
        return Ok(cut?);
    }
    // one plane end face's plane holds the other's short side edge (row PF7331)
    if held.is_none()
        && es.len() >= 4
        && r.taper.is_none()
        && r.turned.is_none()
        && let Some(cut) = held_plane_cap(body, plan, r, v, tol)
    {
        return Ok(cut?);
    }
    // one flat end written as several faces of its plane (row PF6974: the outline split through
    // the vertex)
    if es.len() > 3
        && r.taper.is_none()
        && r.turned.is_none()
        && plan.corner(v).map(crate::Corner::kind) == Some(CornerKind::End(EndKind::OnEndFace))
        && let Some(cut) = flat_pieces_cap(body, &es, r, v, tol)
    {
        return Ok(cut);
    }
    let taken = match plan.corner(v) {
        Some(c) if c.blended().len() > 1 => takes_corner(body, c.blended(), c.others(), v),
        _ => es.len() == 3 || short || split,
    };
    if !taken {
        return Err(RollWhy::Crowded { vertex: v }.into());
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
        Some(CornerKind::Turn) | None if law => Err(RollWhy::Section.into()),
        Some(CornerKind::Turn) | None => {
            let Some(o) = other.or_else(|| {
                let c = corner?;
                let e2 = c.blended().iter().find(|e| **e != r.edge)?;
                rounds.iter().find(|o| o.edge == *e2)
            }) else {
                return Err(RollWhy::Corner { vertex: v }.into());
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
            // two turned rounds that do not mirror, turning on the face they share where it
            // turns back at the vertex, their walls planes (row PF5936): the two run on past
            // the vertex and meet along their crossing curve ([`crossed`], the pin's two
            // sheets trimmed at their creases), whatever their axes
            if mirror.is_err()
                && let Some(w) = turned_walls(body, r, o, tol)
                && !w.convex
                && r.turned.is_some_and(|t| w.n.dot(t.axis).abs() <= 1e-9)
                && let Some(cut) = crossed(r, o, at, &w)
            {
                return Ok(cut);
            }
            match (mirror, walls) {
                (Ok(cut), _) => Ok(cut),
                (Err(_), Some(w)) if w.convex => Ok(w.wall_cut(o, at)),
                (Err(why), Some(w)) if uneq => crossed(r, o, at, &w).ok_or_else(|| why.into()),
                (Err(why), Some(w)) => uneven(o, at, &w, tol).ok_or_else(|| why.into()),
                (Err(why), None) => Err(why.into()),
            }
        }
        Some(CornerKind::End(kind @ (EndKind::OnEndFace | EndKind::RunsOut))) => {
            // the ledge a round ends on in place of a curved end face (row PF6133,
            // [`crate::free_cap::ledge_plane`]: the end face's tangent plane along the
            // junction, which it lies past): the region is cut on that plane, not on the one
            // square to the edge, which it leaves by its tilt times the round's width; as the free cap ends a round short of it,
            // so the end is one law at every size, the round at the end cap's whole width and
            // past it too (rows PF6165, PF6378). Read before the end face's own plane, as the
            // run-out's proof reads it (`open_run_outs`)
            // Read before the end's faces are counted: the end face is one of several where a support
            // is split at the vertex (row PF7373).
            if !law
                && r.turned.is_none()
                && let Some((_, n)) = crate::free_cap::ledge_plane(body, plan, v, r.edge)
            {
                let (d, _, _) = at_end(r, v);
                let s = n.dot(d);
                if s.abs().partial_cmp(&1e-6) != Some(std::cmp::Ordering::Greater) {
                    return Err(RollWhy::Corner { vertex: v }.into());
                }
                return Ok(Cut {
                    at,
                    normal: if s > 0.0 { n } else { -n },
                    past: None,
                    cliff: None,
                    on: None,
                    gap: None,
                    crossing: None,
                    wall: None,
                    beside: None,
                    end_wall: None,
                    touches: false,
                    against: None,
                    ledge: true,
                    owed: None,
                });
            }
            if crate::free_cap::follows_past_split(plan, v, r.edge) {
                return Err(RollWhy::Crowded { vertex: v }.into());
            }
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
                    return turned_cap(plan, r, &t, &es, body, (v, g), at, n, tol, (budget, stop));
                }
                [f0, f1] if short => {
                    let short = short_face(body, r, v, at, [*f0, *f1], tangents, tol);
                    // each rail reaches the other plane first (row PF4499, the pin's sheet
                    // continued past the vertex and trimmed by the faces there): the region
                    // runs on, every edge at `v` convex (checked by [`cut_rounds`])
                    let (g, n, flat) = match short {
                        Some(Short::Crossed) => return Ok(run_on(r, body, v, at, *f0)?),
                        // on the face's own plane, not the parallel one through `v`: the
                        // region's end is that face carried on
                        Some(Short::Beside(g))
                            if plan
                                .chains()
                                .get(r.chain)
                                .is_some_and(|c| c.bend() == Bend::Concave) =>
                        {
                            let crowded = RollWhy::Crowded { vertex: v };
                            let Some(Surface::Plane(p)) = body.face(g).map(scx_brep::Face::surface)
                            else {
                                return Err(crowded.into());
                            };
                            let n = Vec3::from(p.frame().z());
                            let foot = at - n * (at - p.frame().origin()).dot(n);
                            return plane_cap(r, v, foot, g, n).ok_or_else(|| crowded.into());
                        }
                        Some(Short::First(g, n, flat)) => (g, n, flat),
                        // (a round that takes away is the into-wall route's there, which reads
                        // this refusal: a wedge closing at a wall's foot)
                        Some(Short::Beside(_)) | None => {
                            return Err(RollWhy::Crowded { vertex: v }.into());
                        }
                    };
                    let other = if g == *f0 { *f1 } else { *f0 };
                    let curved = !matches!(
                        body.face(other).map(scx_brep::Face::surface),
                        Some(Surface::Plane(_))
                    );
                    let cut = if flat {
                        plane_cap(r, v, at, g, n).map(|c| Cut {
                            beside: curved.then_some(other),
                            ..c
                        })
                    } else {
                        end_wall(body, r, v, at, g, Some(other))
                    };
                    return cut.ok_or_else(|| RollWhy::Crowded { vertex: v }.into());
                }
                _ if short => return Err(RollWhy::Crowded { vertex: v }.into()),
                _ => return Err(RollWhy::Corner { vertex: v }.into()),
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
                return Err(RollWhy::NotPlane { face: *g }.into());
            }
            let into = (kind == EndKind::RunsOut || ahead)
                && r.turned.is_none()
                && p.is_some_and(|p| {
                    let n: Vec3 = p.frame().z().into();
                    (0..2).any(|k| runs_into(body, r, k, &es, at, (*g, n), tol))
                });
            // a run-out's cap on the end face's plane holds any section; a rail run on into
            // the end face, or a curved end face, compares sections of one size
            // A concave chain's net of one size ends on a curved end face as a circular
            // round does, its region added under that face (row PF5189); a convex one's is
            // not built there yet
            let concave = plan
                .chains()
                .get(r.chain)
                .is_some_and(|c| c.bend() == Bend::Concave);
            let one_size = concave && !r.taper.as_ref().is_some_and(Taper::varies);
            if law && (into || (p.is_none() && !one_size)) {
                return Err(RollWhy::Section.into());
            }
            // a blend wider than its end face, a chamfer or a round (row PF8133), runs on
            // across it and is capped where that face ends (row PF2702, beyond the pin:
            // [`crate::narrow_end`]): a plane cut past `v`,
            // its region reaching no farther than the end face's own edge from `v`. A convex
            // chain's only: a concave chain's region is added under the faces over its end,
            // which a cap on the face beyond would leave standing proud of a lower end face
            // (row PF5189: a hole's apex chamfer ending on an earlier round's band and the flat
            // top past its tangent line), so it ends as a round's does, below
            let convex = plan
                .chains()
                .get(r.chain)
                .is_some_and(|c| c.bend() == Bend::Convex);
            if convex
                && let Some(cap) = narrow_cap(
                    body,
                    plan,
                    r,
                    (v, at),
                    *g,
                    (flats, promotes),
                    tol,
                    (&mut *budget, stop),
                )?
            {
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
                    touches: false,
                    against: None,
                    ledge: false,
                    owed: None,
                });
            }
            // a turned round's rail running out on a plane along its axis is capped on that
            // plane as any turned round's end ([`turned_cap`], row PF5936: a dimple's torus
            // round whose sphere rail leaves the notch's ceiling, the ceiling run on to it)
            if kind == EndKind::RunsOut && !into && r.turned.is_none() {
                return Ok(ran_out(body, r, (v, at), *g)?);
            }
            let Some(p) = p else {
                // a NURBS end face is read first (the caller's `NotPlane` turn): one that is
                // a plane is capped on, not run on past
                let unread = matches!(
                    body.face(*g).map(scx_brep::Face::surface),
                    Some(Surface::Nurbs(_))
                ) && !flats.tried(*g);
                if r.turned.is_none() && !unread {
                    return Ok(curved_cap(plan, r, &es, body, v, at, *g, tol)?);
                }
                // a turned round's end on a wall standing along its axis (row PF3898)
                if let Some(t) = r.turned
                    && let Some(cut) = turned_end_wall(r, &t, body, (v, *g), at, tol)
                {
                    return Ok(cut);
                }
                return Err(RollWhy::NotPlane { face: *g }.into());
            };
            let n: Vec3 = p.frame().z().into();
            match r.turned {
                None => line_cap(
                    plan,
                    r,
                    &es,
                    body,
                    (v, into),
                    at,
                    (*g, n),
                    (flats, promotes),
                    tol,
                    (budget, stop),
                ),
                Some(t) => turned_cap(plan, r, &t, &es, body, (v, *g), at, n, tol, (budget, stop)),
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
        Some(_) => Err(RollWhy::Corner { vertex: v }.into()),
    }
}

/// The end of the concave straight round `r` at `v` on the curved end face `g`, whose surface
/// holds the side edge of the other end face `f`, where the rail over that side edge runs on
/// past its far end (row PF6974: a level edge shorter than the round's radius, a plane falling
/// or rising from there on) or ends at it, or `g`'s own rail does so at its side edge's end.
/// `None` where neither reaches so far: the end is read as before.
///
/// The surface goes on along the held edge's line, so it ends the round over its whole width,
/// the crease included ([`slab_cap`]) where `g` itself stops short of its own rail. A plane
/// beyond the held edge that falls away from its line leaves that end as it is, the rail ending
/// on the line inside its own face; one that rises from it meets the rail first, and the end is
/// the higher of the two past their crease ([`Crease::both`]). Refused ([`RollWhy::Crowded`])
/// where the face beyond is no plane along straight edges, or `g`'s surface does not end the
/// region.
///
/// [`Crease::both`]: crate::crease_end::Crease::both
fn held_cut(
    body: &Brep,
    others: &[EdgeId],
    r: &Round,
    v: VertexId,
    (g, surface, off): &(FaceId, Surface, f64),
    flats: &Flats,
    tol: f64,
) -> Option<Check<Cut>> {
    let g = *g;
    let (_, ends) = crate::corner::end_faces(body, others, r.faces)?;
    let k = ends.iter().position(|&f| f != g)?;
    let (f, support, foot) = (*ends.get(k)?, *r.faces.get(k)?, *r.feet.get(k)?);
    let (at, w) = (body.vertex(v)?.point(), side_end(body, (f, support), v)?);
    let corner = body.vertex(w)?.point();
    let (d, _, _) = at_end(r, v);
    let d = unit(d)?;
    // along the held edge, square to the round's
    let along = corner - at;
    let out = unit(along - d * along.dot(d))?;
    let own = ends
        .iter()
        .zip(r.faces)
        .zip(r.feet)
        .find_map(|((&e, s), foot)| (e == g).then_some((s, foot)))
        .and_then(|(s, foot)| {
            let to = body.vertex(side_end(body, (g, s), v)?)?.point() - at;
            let out = unit(to - d * to.dot(d))?;
            Some((foot - to).dot(out))
        });
    let short = (foot - along).dot(out);
    let past = short > tol;
    // a rail that ends on its side edge's far vertex is on the surface too
    if short < -tol && own.is_none_or(|own| own < -tol) {
        return None;
    }
    let own_past = own.is_some_and(|own| own > tol);
    let refused = RollWhy::Crowded { vertex: v };
    let made = || -> Option<Cut> {
        let cut = end_wall_on(surface, r, v, at, None)?;
        let cut = match surface {
            Surface::Cylinder(c) => slab_cap(body, r, v, g, (c, *off), flats, &cut, tol)?,
            _ if own_past => return None,
            _ => cut,
        };
        // a rail that ends within the held edge is on the surface; so is one at its end
        let told = foot_told(body, r, v, support);
        let across = body.face(support).and_then(|x| match x.surface() {
            Surface::Plane(p) => Some(Vec3::from(p.frame().z())),
            _ => None,
        });
        let across = tip::square(across.unwrap_or_else(|| along.cross(d)), d, out)?;
        let over = tip::past(at, told, corner, across);
        let stand = tip::stand(over, (at + foot, d), corner, body.resolution().zone().mm());
        match stand {
            tip::Stand::Short => return Some(cut),
            tip::Stand::Untold => return None,
            tip::Stand::At | tip::Stand::Past => {}
        }
        let beyond = beyond_line(body, (f, support), w)
            .and_then(|(_, p, l, on)| Some((p, plane_at(body, flats, p)?, l, on)));
        let Some((p, plane, l, on)) = beyond else {
            return (stand == tip::Stand::At).then_some(cut);
        };
        // a face that falls away or goes on level leaves the rail on the held edge's line
        let falls = on.dot(d) <= 0.0;
        if falls && !past {
            return Some(cut);
        }
        let into = unit(l.cross(d))?;
        let into = if into.dot(out) < 0.0 { -into } else { into };
        // a step up along the edge ends no rail past it
        if !falls && on.dot(into) <= 1e-12 {
            return (stand == tip::Stand::At).then_some(cut);
        }
        let np: Vec3 = plane.frame().z().into();
        let up = if np.dot(d) < 0.0 { -np } else { np };
        let origin = plane.frame().origin();
        if up.dot(d).partial_cmp(&1e-6) != Some(core::cmp::Ordering::Greater)
            || l.dot(d).abs() > 1e-9
            || into.dot(out) <= 1e-9
        {
            return None;
        }
        let o = at + foot;
        let q = o + d * ((origin - o).dot(up) / up.dot(d));
        let miss = rail_miss(body, support, q, |x| x == p).filter(|m| *m <= tol)?;
        if falls {
            return Some(cut);
        }
        // the plane rises: the rail ends on it, or on the surface where the two are one to the
        // resolution along the rail from the crease on
        let zone = body.resolution().zone().mm();
        let other = r.feet.iter().zip(r.faces).find(|(_, x)| *x != support)?.0;
        let run = tip::past(at, told, corner, tip::square(l, d, into)?).hi;
        let tip = |(back, thick): (Vec3, Vec3)| -> Option<(f64, Tip)> {
            let Surface::Cylinder(c) = surface else {
                return None;
            };
            let sides = tip::Sides {
                cylinder: (c.frame().origin(), c.frame().z().into(), c.radius().mm()),
                off: *off,
                plane: (origin, up),
                edge: d,
            };
            let still = Vec3::new(0.0, 0.0, 0.0);
            let moved = sides.parted(o + back, o, still)?;
            let [end, on] = sides.ends(o)?;
            let section = 0.5 * back.cross(thick).length();
            let left = Tip {
                end,
                on,
                moved,
                area: section * sides.lean()?,
                volume: section * sides.parted(o + back, o, thick)?,
            };
            Some((moved + miss, left))
        };
        let thin = thin_past(r, (foot, *other), run, (into, d), zone);
        let near = thin
            .or_else(|| chord_past((foot, *other), run, into))
            .and_then(tip);
        if let Some((_, left)) = near.filter(|(far, _)| *far <= zone) {
            // at the edge's end, which is on both surfaces: nothing moved
            if stand == tip::Stand::At {
                return Some(cut);
            }
            // beside a tip the holding face's own rail may have left
            let wall = cut.end_wall?;
            return Some(Cut {
                end_wall: Some(wall.with_tip(left)?),
                ..cut
            });
        }
        if thin.is_some() {
            return None;
        }
        let (wall, plane) = cut.end_wall?.creased(crate::crease_end::Crease {
            at: corner - up * (corner - origin).dot(up),
            beyond: into,
            up,
            both: true,
            then: None,
        })?;
        Some(Cut {
            at: at + d * plane,
            end_wall: Some(wall),
            ..cut
        })
    };
    Some(made().ok_or(refused))
}

/// The end of the concave straight round `r` at `v` on the plane of an end face that holds the short
/// side edge of the other plane end face ([`crate::free_cap::plane_over_side`], rows PF7331 and
/// PF7669), where the rail over a held edge runs on past its far end, measured square to the round's
/// edge. Past each side edge that a rail leaves, one or both, the plane beyond falls away from the
/// edge's line, so the rail ends on that line, inside its own face, and the one plane ends the
/// round over its whole width. Refused ([`RollWhy::Crowded`]) where a face beyond is no plane along
/// straight edges, or rises: the round would end on the higher of three planes, which is not built
/// (solidcore refuses it as too large). `None` at any other end.
fn held_plane_cap(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    v: VertexId,
    tol: f64,
) -> Option<Check<Cut>> {
    use crate::free_cap::PlaneHold;
    let concave = plan
        .chains()
        .get(r.chain)
        .is_some_and(|c| c.bend() == Bend::Concave);
    let c = plan.corner(v).filter(|_| concave)?;
    let hold = crate::free_cap::plane_over_side(body, c, r.faces)?;
    let (_, ends) = crate::corner::end_faces(body, c.others(), r.faces)?;
    let at = body.vertex(v)?.point();
    let d = unit(at_end(r, v).0)?;
    // the side edges a rail runs past: the face, its support, the far end, the edge and its way out
    let mut past = Vec::with_capacity(2);
    for ((f, support), foot) in ends.into_iter().zip(r.faces).zip(r.feet) {
        let w = side_end(body, (f, support), v)?;
        let along = body.vertex(w)?.point() - at;
        let out = unit(along - d * along.dot(d))?;
        if (foot - along).dot(out) > tol {
            past.push((f, support, w, along, out));
        }
    }
    let is_past = |f: FaceId| past.iter().any(|p| p.0 == f);
    // the plane is the holding face's, whose rail over the held edge is the one past it; of two in
    // one plane, a face whose own rail stays on its side edge
    let g = match hold {
        PlaneHold::One(g) if ends.iter().any(|&f| f != g && is_past(f)) => g,
        PlaneHold::Either if !past.is_empty() => {
            ends.into_iter().find(|&f| !is_past(f)).unwrap_or(ends[0])
        }
        PlaneHold::One(_) | PlaneHold::Either => return None,
    };
    let falls = |&(f, support, w, along, out): &(FaceId, FaceId, VertexId, Vec3, Vec3)| {
        let (_, p, _, on) = beyond_line(body, (f, support), w)?;
        // away from the edge's own line, not only from the level
        let line = unit(along)?;
        let falls = (on - line * (on.dot(out) / line.dot(out))).dot(d) <= 0.0;
        Some(falls && matches!(body.face(p)?.surface(), Surface::Plane(_)))
    };
    let made = || {
        let Surface::Plane(plane) = body.face(g)?.surface() else {
            return None;
        };
        past.iter()
            .all(|p| falls(p) == Some(true))
            .then(|| plane_cap(r, v, at, g, plane.frame().z().into()))?
    };
    Some(made().ok_or(RollWhy::Crowded { vertex: v }))
}

/// The cap of the straight round `r` at `v` where every face there but its own two lies in one
/// plane, facing one way, and both rails end on straight edges between their faces and faces of
/// that plane: the end is flat, however many pieces it is written in. `None` for any other end.
fn flat_pieces_cap(body: &Brep, es: &[EdgeId], r: &Round, v: VertexId, tol: f64) -> Option<Cut> {
    let at = body.vertex(v)?.point();
    let theirs = |e: &EdgeId| -> Vec<FaceId> {
        body.edge(*e).map_or_else(Vec::new, |e| {
            e.fins()
                .map(|f| f.face)
                .filter(|f| !r.faces.contains(f))
                .collect()
        })
    };
    let first = es.iter().flat_map(theirs).next()?;
    let n = crate::runout::outward(body, first)?;
    let flat = |f: FaceId| {
        crate::runout::outward(body, f).is_some_and(|m| m.dot(n) > 0.0)
            && crate::corner::flush_with(body, f, n)
            && matches!(
                body.face(f).map(scx_brep::Face::surface),
                Some(Surface::Plane(p)) if (p.frame().origin() - at).dot(n).abs() <= tol
            )
    };
    if !es.iter().flat_map(theirs).all(flat) {
        return None;
    }
    let (d, feet, _) = at_end(r, v);
    let s = n.dot(d);
    if s.abs().partial_cmp(&1e-6) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let ends = feet.iter().zip(r.faces).all(|(f, k)| {
        let o = at + *f;
        rail_ends_on(body, k, o + d * ((at - o).dot(n) / s), tol, flat)
    });
    if !ends {
        return None;
    }
    plane_cap(r, v, at, first, n)
}

/// The cap of the straight round `r` at `v`, asked to stop there, on the one plane of all the faces there
/// but its own two, or the one of them square to the edge, each a plane or a net read as one, where the top beside it comes to rise over that plane
/// before the feet and nowhere falls below it (row `PF12983`): the end is flat, whatever rises past it.
/// `None` for any other end.
///
/// # Errors
///
/// [`RollWhy::NotPlane`] for a net not read yet; a spent budget and a stop.
fn stopped_under_rise(
    body: &Brep,
    es: &[EdgeId],
    r: &Round,
    v: VertexId,
    flats: &Flats,
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Cut>, NoCut> {
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let (into, feet, _) = at_end(r, v);
    let room = feet[0].length().max(feet[1].length());
    let away = unit(into).map(|d| -d);
    let mut found: Vec<(FaceId, Vec3)> = Vec::new();
    for f in es
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !r.faces.contains(f))
    {
        crate::flat::pay(1, budget, stop)?;
        let plane = match body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Plane(p)) => Some(*p),
            Some(Surface::Nurbs(_)) if !flats.tried(f) => {
                return Err(RollWhy::NotPlane { face: f }.into());
            }
            _ => flats.get(f).copied(),
        };
        let Some((p, n)) = plane.and_then(|p| Some((p, crate::runout::outward_of(body, f, &p)?)))
        else {
            return Ok(None);
        };
        if (p.frame().origin() - at).dot(n).abs() > tol {
            return Ok(None);
        }
        found.push((f, n));
    }
    // the one plane of them all, or the one square to the edge ([`rising::at`])
    let one = |a: Vec3, b: Vec3| a.dot(b) > 0.0 && a.cross(b).length() * room <= tol;
    let level = found
        .first()
        .filter(|a| found.iter().all(|b| one(a.1, b.1)))
        .or_else(|| found.iter().find(|a| away.is_some_and(|d| one(a.1, d))));
    let Some(&(g, n)) = level else {
        return Ok(None);
    };
    if !rising::only_rises(body, r, (v, at, n), tol, (budget, stop))? {
        return Ok(None);
    }
    Ok(plane_cap(r, v, at, g, n))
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
/// is planar (a curved one is capped on its surface, [`end_wall`]), as [`Short::First`].
/// Where both faces are planar and each rail reaches the other's plane first, more than `tol`
/// before its own (a pyramid's apex, row PF4499), [`Short::Crossed`]: no one face ends the
/// round, its rails run on past `v` across the edges there, and the pin's sheet continued
/// past the vertex is trimmed where it meets the faces beyond ([`run_on`]). Where one rail
/// reaches both planes within `tol`, and the two stored planes at one place and the other rail
/// does not ([`tied_end::telling_rail`]), it ends at the same place on either, and the round ends on
/// the face beside the other rail's own support, planar both ([`Short::Beside`], taken for a
/// round that adds material, row `PF7802`,
/// pin #37816: a chamfer at the foot of a wall a hair wider at its top than the plate it stands
/// on): that rail then ends on its support's own edge, where the other plane would cut it short
/// of that edge and leave a strip. `None` where a rail runs along a plane, or both reach the two
/// planes within `tol`.
fn short_face(
    body: &Brep,
    r: &Round,
    v: VertexId,
    at: Point3,
    faces: [FaceId; 2],
    tangents: &[(FaceId, Vec3)],
    tol: f64,
) -> Option<Short> {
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
    // the face each rail reaches first, more than `tol` before the other
    let mut first = [None; 2];
    for (k, slot) in first.iter_mut().enumerate() {
        let (b0, b1) = (back(k, n0)?, back(k, n1)?);
        *slot = if b0 > b1 + tol {
            Some(0)
        } else if b1 > b0 + tol {
            Some(1)
        } else {
            None
        };
    }
    match first {
        [Some(0), Some(0)] => Some(Short::First(faces[0], n0, flat0)),
        [Some(1), Some(1)] => Some(Short::First(faces[1], n1, flat1)),
        [Some(_), None] | [None, Some(_)] if flat0 && flat1 => {
            // the round is capped on the stored plane, so the tie has to be of the stored two
            let stored = |f: FaceId| match body.face(f)?.surface() {
                Surface::Plane(p) => Some((p.frame().origin(), Vec3::from(p.frame().z()))),
                _ => None,
            };
            let told = tied_end::telling_rail(
                [r.rail(0), r.rail(1)],
                [stored(faces[0])?, stored(faces[1])?],
                body.edge(r.edge)?
                    .accuracy()
                    .map_or(tol, |a| a.acc.length().mm().max(tol)),
                body.resolution().zone().mm(),
            )?;
            first.get(told).copied().flatten()?;
            let support = *r.faces.get(told)?;
            let mut beside = faces.into_iter().filter(|&g| {
                body.vertex(v).is_some_and(|x| {
                    x.edges().any(|e| {
                        e.fins().any(|f| f.face == g) && e.fins().any(|f| f.face == support)
                    })
                })
            });
            match (beside.next(), beside.next()) {
                (Some(g), None) => Some(Short::Beside(g)),
                _ => None,
            }
        }
        [Some(a), Some(b)] if a != b && flat0 && flat1 => Some(Short::Crossed),
        _ => None,
    }
}

/// [`short_face`]'s answer.
#[derive(Clone, Copy)]
enum Short {
    /// The face both rails reach first, its plane's normal and whether it is planar.
    First(FaceId, Vec3, bool),
    /// The planar face beside the support of the one rail that tells the two apart.
    Beside(FaceId),
    /// Two planar faces, each reached first by one rail.
    Crossed,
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
/// may take it or not. On a curved end face whose solid the edge runs outside of (a plug's
/// cylinder standing on the edge's end, row `PF9077`) the cap is that surface continued
/// ([`end_wall`]), as at an end where every rail meets the end face ([`curved_cap`]). Refused
/// ([`RollWhy::Corner`]) for a turned round, an edge along the plane, or another surface.
fn ran_out(body: &Brep, r: &Round, (v, at): (VertexId, Point3), g: FaceId) -> Check<Cut> {
    let refused = RollWhy::Corner { vertex: v };
    if r.turned.is_some() {
        return Err(refused);
    }
    let cut = match body.face(g).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => plane_cap(r, v, at, g, p.frame().z().into()),
        _ => end_wall(body, r, v, at, g, None).filter(|c| c.end_wall.is_some_and(|w| !w.inside)),
    };
    cut.ok_or(refused)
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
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
    end_wall_on(body.face(g)?.surface(), r, v, at, other)
}

/// [`end_wall`] on the surface `s` of the end face, as it is or as the closed form it stands for.
fn end_wall_on(
    s: &Surface,
    r: &Round,
    v: VertexId,
    at: Point3,
    other: Option<FaceId>,
) -> Option<Cut> {
    let (d, hull) = end_hull(r, v)?;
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
    })
}

/// The direction along the straight round `r`'s edge from its end `v` and its section's hull
/// there ([`end_wall`]); `None` for a turned round or a law's that varies.
fn end_hull(r: &Round, v: VertexId) -> Option<(Vec3, [Vec3; 4])> {
    if r.turned.is_some() || r.taper.as_ref().is_some_and(Taper::varies) {
        return None;
    }
    section_hull(r, v)
}

/// [`end_hull`] of any straight round: a tapered one's section as large as it is at `v`.
fn section_hull(r: &Round, v: VertexId) -> Option<(Vec3, [Vec3; 4])> {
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
    Some((d, hull))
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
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
/// ([`runs_into`]); otherwise such a rail runs on as below. So does a rail that comes down past the
/// end face on a face level with it ([`lands_flush`]). So does a convex blend's rail that passes the
/// end face's corner beside a wall that turns back from its plane there, or lies in it
/// ([`crate::narrow_end`], rule 3): nothing of the body stands out of the plane beside it.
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
    nets: (&Flats, bool),
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Cut, NoCut> {
    let (d, feet, _) = at_end(r, v);
    let s = n.dot(d);
    if s.abs().partial_cmp(&1e-6) != Some(std::cmp::Ordering::Greater) {
        return Err(RollWhy::Corner { vertex: v }.into());
    }
    let mut runs_on = false;
    let mut cliff = None;
    // a rail meeting the end face's plane at or past the edge's other end has no run on its
    // face before this end, so the end face caps none of it (the wedge on a floor rounded at
    // the top's full width, row PF5469: the slant end face's plane meets the top's rail at
    // the far end's corner, on that face's edge there, and the region cut at both ends to
    // that one point left an edge of four faces)
    let length = body
        .edge(r.edge)
        .map(|e| (e.end().point() - e.start().point()).length());
    let across = |q: Point3| {
        unit(d)
            .zip(length)
            .is_some_and(|(u, l)| (q - at).dot(u) >= l - tol)
    };
    for k in 0..2 {
        let (o, rd) = r.rail(k);
        let q = o + rd * (n.dot(at - o) / n.dot(rd));
        // decided by where the rail meets the plane alone, so whether an edge at `v` holds the place, or
        // was read, says nothing there (row PF5469)
        let ends = if across(q) {
            Some(false)
        } else {
            on_end(body, r, es, q, tol, budget, stop)?
        };
        if ends == Some(true)
            || left(plan, r, k, o, at, d, tol)
            // over an earlier round the ball does not fit in, short of which the side edge ends
            // (row PF12262): the round ends on the end face, as beside the whole edge
            || r.beside.iter().any(|b| b.holds(k, q, tol))
            || (into && runs_into(body, r, k, es, at, (g, n), tol))
        {
            continue;
        }
        if let Some(&f) = r.faces.get(k)
            && lands_flush(body, (f, g), d, q, tol, budget, stop)?
        {
            continue;
        }
        // past the end face's corner, over a wall that turns back there or goes on in the same plane (#4597)
        let convex = (plan.chains().get(r.chain)).is_some_and(|c| c.bend() == Bend::Convex);
        if convex
            && let (Some(&f), Some(foot)) = (r.faces.get(k), feet.get(k))
            && turns_back(
                body,
                (v, -d, *foot),
                (g, f),
                nets,
                tol,
                (&mut *budget, stop),
            )?
        {
            continue;
        }
        // not known to end there nor to miss, and nothing else tells where it goes: an edge not read is
        // no ground for a cliff or a run-on
        if ends.is_none() {
            return Err(RollWhy::EndUnread { vertex: v }.into());
        }
        match r.faces.get(k).copied() {
            Some(f)
                if cliff.is_none()
                    && ended_past_side(body, r, es, (f, g), at, (o, q), nets, tol)
                        .map_err(|face| RollWhy::NotPlane { face })? =>
            {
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
            touches: false,
            against: None,
            ledge: false,
            owed: None,
        });
    }
    // run on: square to the edge, past every point of the body; a circular round at a
    // smooth vertex (a shallow crease) ends on the plane through the crease instead (a
    // law's round, whose section changes along the edge, runs on)
    if r.taper.is_none() && r.circle.is_some() && smooth(body, r, es, v, d) {
        return crease_end(r, es, body, at, (g, d, n), tol)
            .ok_or_else(|| RollWhy::Cap { vertex: v }.into());
    }
    Ok(run_on(r, body, v, at, g)?)
}

/// Whether the rail on the face `f` meets the plane of the end face `g`, at `q`, on an edge of `f`
/// with a face in that plane that looks back along the round (`d`): the part goes on beyond it, as
/// under a step that stands out over the corner of the block below. The round that takes the
/// overhang away ends flush on that face; run on past the plane it would cut the block.
///
/// The face level with it may be a net that is a plane, as an import's: it is read as that plane.
///
/// # Errors
///
/// The budget's and the stop's: each boundary is paid for before it is read.
// perf: PF13338: one look at each edge of a rail's face, only where nothing else ends the rail; the two
// faces' planes only at an edge the rail comes to
fn lands_flush(
    body: &Brep,
    (f, g): (FaceId, FaceId),
    d: Vec3,
    q: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    crate::flat::pay_boundary(face, budget, stop)?;
    for u in face.uses() {
        let Some(e) = body.edge(u.record().edge) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // where the edge stands first: most of a face's edges are nowhere near, and end there
        let near = match curve.invert_within(q, Some(interval), budget, stop) {
            Ok(foot) => curve.foot_within(interval, q, foot).distance <= tol,
            Err(CurveError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(Halt::Stopped),
            Err(_) => false,
        };
        if !near {
            continue;
        }
        for h in e.fins().map(|x| x.face).filter(|h| *h != f && *h != g) {
            if !level_with(body, [g, h], budget, stop)? {
                continue;
            }
            // (which side of a net is out is read on its plane too)
            let read = crate::flat::read_as(body, h, tol, budget, stop)?;
            let out = read.and_then(|s| crate::cliff::outward_on(body, h, &s, q));
            if out.is_some_and(|m| m.dot(d) > 0.0) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether the faces `of` lie on one surface ([`crate::free_cap::one_wall`]), nets that are planes read as
/// those ([`crate::flat::proved_plane`]). An approximate test, and no bound on the two faces: their planes are
/// compared where the faces' boxes end, in rounded numbers, and how far each net is from its plane is left out.
///
/// # Errors
///
/// The budget's and the stop's: both boundaries are paid for before they are read.
fn level_with(
    body: &Brep,
    of: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for face in of.into_iter().filter_map(|x| body.face(x)) {
        crate::flat::pay_boundary(face, budget, stop)?;
    }
    if crate::free_cap::one_wall(body, of, &[]) {
        return Ok(true);
    }
    let [a, b] = of.map(|x| body.face(x).and_then(scx_brep::Face::bounding_box));
    let tol = body.resolution().approx();
    let (Some(a), Some(b), Some(acc)) = (a, b, Accuracy::new(tol)) else {
        return Ok(false);
    };
    let [g, h] = of;
    let (Some(p), Some(q)) = (
        crate::flat::proved_plane(body, g, acc, budget, stop)?,
        crate::flat::proved_plane(body, h, acc, budget, stop)?,
    ) else {
        return Ok(false);
    };
    let over = a.corners().into_iter().chain(b.corners());
    let [p, q] = [p, q].map(Surface::Plane);
    Ok(crate::free_cap::agree(&p, &q, over, tol.mm()))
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
    past_end(body, r.edge, es, at, (*f, g), q, tol)
}

/// Whether `q` lies past the vertex `at` on the line of the edge the faces `f` and `g` share
/// there (one of `es`, not the blended `edge`), away from that edge.
fn past_end(
    body: &Brep,
    edge: EdgeId,
    es: &[EdgeId],
    at: Point3,
    (f, g): (FaceId, FaceId),
    q: Point3,
    tol: f64,
) -> bool {
    es.iter().filter(|e| **e != edge).any(|e| {
        let Some(edge) = body.edge(*e) else {
            return false;
        };
        let mut faces = edge.fins().map(|x| x.face);
        if !(faces.clone().any(|x| x == f) && faces.any(|x| x == g)) {
            return false;
        }
        let (a, b) = (edge.start().point(), edge.end().point());
        let far = if (a - at).length() <= tol { b } else { a };
        let Some(c) = unit(at - far) else {
            return false;
        };
        let w = q - at;
        if !(w.dot(c) > tol && (w - c * w.dot(c)).length() <= tol) {
            return false;
        }
        // on a straight one: between two planes it is, beside a curved wall only where proved,
        // so closely that its line carried on is known to `tol` as far as `q`
        let plane = |f: FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        match edge.shape() {
            EdgeShape::Curve { curve, interval } => {
                (plane(f) && plane(g))
                    || carries_on_straight(curve, *interval, (a - b).length(), w.length(), tol)
            }
            EdgeShape::Collapsed => false,
        }
    })
}

/// Whether `curve` over `interval`, its ends `len` apart, is proved a line ([`line_of`]) so
/// closely that carried on `past` its end it is known to `tol` there.
fn carries_on_straight(curve: &Curve, interval: Extent1d, len: f64, past: f64, tol: f64) -> bool {
    line_of(curve, interval, tol * (len / past).min(1.0)).is_some()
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
                && crate::runout::leaving(body, *e, v)
                    .is_some_and(|t| crate::chain::within_tangency(-t, d))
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
    let most = r.taper.as_ref().map_or(1.0, Taper::most);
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
    })
}

/// Whether the edge of the straight round `r` only touches at its end at `at` the solid
/// that `g`'s surface bounds: its line, as the edge's curve is stored, is shown to go no deeper
/// into it than `tol`, a length ([`crate::crease_end::edge_touches`]). So a flat top runs on smoothly into the round of its front edge,
/// and the top's side edge ends along the round's ruling (row `PF9554`). The line's two
/// crossings with the surface are then one point but for rounding, which does not say on
/// which side of the solid the edge runs.
fn touches_wall(body: &Brep, r: &Round, at: Point3, g: FaceId, tol: f64) -> bool {
    let (Some(wall), Some(e)) = (body.face(g), body.edge(r.edge)) else {
        return false;
    };
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        return false;
    };
    crate::crease_end::edge_touches(wall.surface(), at, curve, tol)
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
/// Where the edge only touches that solid at `v` it neither runs in nor out ([`touches_wall`]):
/// it is run on, checked as above.
/// (`_plan` and `_es` are its caller's, kept so the call in `end_cut` is unchanged.)
#[allow(clippy::too_many_arguments)]
fn curved_cap(
    _plan: &Plan,
    r: &Round,
    _es: &[EdgeId],
    body: &Brep,
    v: VertexId,
    at: Point3,
    g: FaceId,
    tol: f64,
) -> Check<Cut> {
    // perf: end_wall is asked first at every curved end, and now builds five cases main ran
    // on (`cylinder_end_overflow`'s four, `crease_curved_end`'s pin case): their whole tests
    // cost 5% to 43% more (+0.39G to +2.41G instructions, docs/research/88 PF3039/PF3043
    // review fixes); SD row to be filed
    if !touches_wall(body, r, at, g, tol)
        && let Some(cut) = end_wall(body, r, v, at, g, None)
        && cut.end_wall.is_some_and(|w| !w.inside)
    {
        return Ok(cut);
    }
    run_on(r, body, v, at, g)
}

/// The end of the concave straight round `r` at `v` on the curved end face `g` it runs on
/// past (row PF4687, beyond the pin, which refuses it as too large: a hole's apex edge ending
/// on a rim round): the round adds its region, kept inside the solid `g`'s surface bounds
/// ([`end_wall`] where the edge runs inside it), so the region is capped by that surface
/// continued over it, as the material it fills is. `None` where the edge does not run inside
/// the solid (the run-on stays refused).
///
/// A torus's tube is its hull only away from the axis ([`crate::crease_end`]). Where a rail
/// crosses the hull's disc nearer the axis than the core circle, the end is taken only where
/// that rail ends there on a planar face lying on the disc and bounding `g` (a disc's top
/// beside its rim round, [`rail_ends_on_disc`]): that face and `g` close over the region as
/// the hull's disc and tube do, and the region is kept in the whole hull
/// ([`EndWall::capped`]). A cylinder's end is kept in its slab with a plane face tangent to it
/// that a rail ends on past the tangent line ([`slab_cap`], row PF5188).
fn fill_cap(
    body: &Brep,
    r: &Round,
    v: VertexId,
    g: FaceId,
    flats: &Flats,
    tol: f64,
) -> Option<Cut> {
    let at = body.vertex(v)?.point();
    if matches!(
        body.face(g).map(scx_brep::Face::surface),
        Some(Surface::Nurbs(_) | Surface::Procedural(_))
    ) {
        return band_cap(body, r, v, at, g, tol);
    }
    let cut = end_wall(body, r, v, at, g, None)?;
    let wall = cut.end_wall?;
    if !wall.inside {
        return None;
    }
    let t = match body.face(g).map(scx_brep::Face::surface) {
        Some(Surface::Torus(t)) => t,
        Some(Surface::Cylinder(c)) => return slab_cap(body, r, v, g, (c, 0.0), flats, &cut, tol),
        _ => return Some(cut),
    };
    let (centre, axis): (Point3, Vec3) = (t.frame().origin(), t.frame().z().into());
    let (major, minor) = (t.major().mm(), t.minor().mm());
    let (_, d, _) = wall.lines();
    let (_, feet, _) = at_end(r, v);
    // the disc on the end vertex's side of the core plane
    let disc = if (at - centre).dot(axis) >= 0.0 {
        minor
    } else {
        -minor
    };
    let rise = d.dot(axis);
    if rise == 0.0 {
        return None;
    }
    let rho = |q: Point3| {
        let e = q - centre;
        (e - axis * e.dot(axis)).length()
    };
    let mut inner = false;
    for (f, k) in feet.iter().zip(r.faces) {
        let o = at + *f;
        let q = o + d * ((disc - (o - centre).dot(axis)) / rise);
        if rho(q) >= major {
            continue;
        }
        inner = true;
        if !rail_ends_on_disc(body, k, g, q, (centre, axis, disc), tol) {
            return None;
        }
    }
    if !inner {
        return Some(cut);
    }
    Some(Cut {
        end_wall: Some(wall.capped()?),
        ..cut
    })
}

/// Whether the rail on the face `k`, crossing at `q` the plane square to the unit `axis`
/// at `disc` from `centre`, ends there on a straight edge of `k` whose other face is a plane
/// lying on that plane and bounding `g` ([`fill_cap`], row PF4687).
fn rail_ends_on_disc(
    body: &Brep,
    k: FaceId,
    g: FaceId,
    q: Point3,
    (centre, axis, disc): (Point3, Vec3, f64),
    tol: f64,
) -> bool {
    // a face sharing an edge with `g`
    let beside_g = |f: FaceId| {
        body.face(f).is_some_and(|f| {
            f.uses().any(|u| {
                body.edge(u.record().edge)
                    .is_some_and(|e| e.fins().any(|n| n.face == g))
            })
        })
    };
    let on_disc = |f: FaceId| {
        matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Plane(p))
                if Vec3::from(p.frame().z()).cross(axis).length() <= 1e-12
                    && ((p.frame().origin() - centre).dot(axis) - disc).abs() <= tol
        )
    };
    rail_ends_on(body, k, q, tol, |f| on_disc(f) && beside_g(f))
}

/// Whether the rail on the face `k`, crossing a face's plane at `q`, ends there on a straight
/// edge of `k` (within `tol` of `q`) whose other face `accept` takes ([`rail_ends_on_disc`],
/// [`slab_cap`]).
fn rail_ends_on(
    body: &Brep,
    k: FaceId,
    q: Point3,
    tol: f64,
    accept: impl Fn(FaceId) -> bool,
) -> bool {
    rail_miss(body, k, q, accept).is_some_and(|m| m <= tol)
}

/// How far `q` is from the nearest straight edge of the face `k`, between its ends, whose other
/// face `accept` takes ([`rail_ends_on`]). `None` where there is none.
fn rail_miss(body: &Brep, k: FaceId, q: Point3, accept: impl Fn(FaceId) -> bool) -> Option<f64> {
    let miss = |u: scx_brep::Use<'_>| {
        let e = body.edge(u.record().edge)?;
        let other = e.fins().map(|n| n.face).find(|f| *f != k)?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } = e.shape()
        else {
            return None;
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        accept(other).then(|| scx_num::line::distance_to_segment(q, a, b))
    };
    body.face(k)?.uses().filter_map(miss).min_by(f64::total_cmp)
}

/// The end of the concave straight round `r` at `v` on the cylinder `c` of the end face `g`,
/// its region kept inside the cylinder's solid ([`fill_cap`]), where `g` is a round's band
/// running on smoothly into a plane face `p` along a line of the cylinder (row PF5188, a
/// SolidCraft user design: a hole's edge ending on an earlier round of the top's edge, the
/// round of the hole's edge reaching back past that round's tangent line onto the flat top).
/// The cylinder continued past the tangent line is not the body's end there: the flat top
/// is. Where a rail crosses `p`'s plane past the tangent line and ends there on a straight
/// edge of its face whose other face is `p`, `p` and `g` close over the region as the slab
/// of the cylinder and that plane do ([`EndWall::slab`]), and the region is kept in it: under
/// the flat top before the tangent line, under the cylinder past it. The plain cylinder end
/// where no rail crosses; `None` where one crosses but does not end on `p` (the caller keeps
/// the plain cylinder end, as before the row).
#[allow(clippy::too_many_arguments)]
fn slab_cap(
    body: &Brep,
    r: &Round,
    v: VertexId,
    g: FaceId,
    (c, off): (&scx_surface::Cylinder, f64),
    flats: &Flats,
    cut: &Cut,
    tol: f64,
) -> Option<Cut> {
    let wall = cut.end_wall?;
    let (foot, axis): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
    let radius = c.radius().mm();
    let (at, d, _) = wall.lines();
    let (_, feet, _) = at_end(r, v);
    let crease = creased(body, r, v, (g, c, off), flats, cut, tol);
    if matches!(crease, Beyond::Off) {
        return None;
    }
    for u in body.face(g)?.uses() {
        let Some(e) = body.edge(u.record().edge) else {
            continue;
        };
        for p in e.fins().map(|n| n.face).filter(|f| *f != g) {
            let Some(Surface::Plane(pl)) = body.face(p).map(scx_brep::Face::surface) else {
                continue;
            };
            // a plane along the axis at the cylinder's radius from it: tangent along a line
            let np: Vec3 = pl.frame().z().into();
            let off = (pl.frame().origin() - foot).dot(np);
            if np.dot(axis).abs() > 1e-12 || (off.abs() - radius).abs() > tol {
                continue;
            }
            // from the axis to the tangent line, and along the plane into the face
            let n = np * off.signum();
            let side = axis.cross(n);
            let Some(inner) = body.face(p).and_then(scx_brep::Face::inner_point) else {
                continue;
            };
            let s = (inner - foot).dot(side);
            if s.abs() <= tol {
                continue;
            }
            let toward = side * s.signum();
            let rise = d.dot(n);
            if rise == 0.0 {
                continue;
            }
            let mut onto = false;
            for (f, k) in feet.iter().zip(r.faces) {
                let o = at + *f;
                let q = o + d * ((radius - (o - foot).dot(n)) / rise);
                if (q - foot).dot(toward) <= tol {
                    continue;
                }
                onto = true;
                if !rail_ends_on(body, k, q, tol, |f| f == p) {
                    return None;
                }
            }
            if onto {
                if !matches!(crease, Beyond::Clear) {
                    return None;
                }
                let (wall, plane) = wall.slab(toward)?;
                return Some(Cut {
                    at: at + d * plane,
                    end_wall: Some(wall),
                    ..*cut
                });
            }
        }
    }
    Some(match crease {
        Beyond::On(cut) => *cut,
        Beyond::Clear | Beyond::Off => *cut,
    })
}

/// Where a round's end on a cylinder stands to a plane face beyond a crease ([`creased`]).
enum Beyond {
    /// No rail runs past a crease onto a plane.
    Clear,
    /// The end on the cylinder up to the crease and on the plane past it.
    On(Box<Cut>),
    /// A rail runs past a crease and the end past it is not built.
    Off,
}

/// The end `cut` of the concave straight round `r` at `v` on the cylinder `c` of the end face
/// `g` that stops at a crease, a line of the cylinder, where a plane face goes on (row PF7049: a
/// wing on a deep wall whose underside is a short arc and then a plane). A rail that runs past
/// the crease ends on the plane, so the round does there: on the cylinder up to the crease and on
/// the plane past it, each continued over its own side of the crease and no further
/// ([`end_walls`]), whichever of the two is lower there: a plane can cross the cylinder continued
/// between the crease and the rail.
///
/// The crease is the one the rail's own side of the end leads to: the edges between the rail's
/// face and `g` from `v` on end at it, and the plane face's edge with the rail's face starts
/// there and holds the rail's end. Whether a rail is past it is read about its own foot
/// ([`tip::past`]), to that foot's rounding wherever the body stands, and one that may be past it
/// or not is taken as none only where the rail's line is put at the crease's vertex ([`tip::stand`]).
/// A part past the crease too thin to cut ([`thin_past`]) is left on the cylinder only where the
/// plane is within the resolution of it all over that part, what the rail's end is off the plane
/// face's own edge added ([`tip::Sides::parted`]); the end carries what it left out
/// ([`EndWall::tips`]). Cut on the plane there, the tool has a strip thinner than the resolution,
/// which the Boolean refuses.
/// [`Beyond::Off`] where it is not, where the plane
/// does not hold the rail's end (it stops short of the rail, and no second plane face goes on to
/// it, [`second_crease`]), where an overrun is not told from
/// none, where the two rails run past two
/// creases, or where a crease is not square to the round's edge.
fn creased(
    body: &Brep,
    r: &Round,
    v: VertexId,
    (g, c, off): (FaceId, &scx_surface::Cylinder, f64),
    flats: &Flats,
    cut: &Cut,
    tol: f64,
) -> Beyond {
    let Some(wall) = cut.end_wall else {
        return Beyond::Clear;
    };
    let (at, d, _) = wall.lines();
    let (_, feet, _) = at_end(r, v);
    let (centre, axis): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
    let radius = c.radius().mm();
    let zone = body.resolution().zone().mm();
    let mut found: Option<(EdgeId, crate::crease_end::Crease)> = None;
    let mut tips = [None; 2];
    let sides = feet.iter().zip(feet.iter().rev()).zip(r.faces);
    for (((f, other), k), left) in sides.zip(&mut tips) {
        let Some(w) = side_end(body, (g, k), v) else {
            continue;
        };
        // the plane face across a line of the cylinder at `w`, not tangent there, that shares
        // a line with the rail's face from `w` on
        let Some((x, p, l, on)) = beyond_line(body, (g, k), w) else {
            continue;
        };
        let Some(pl) = plane_at(body, flats, p) else {
            continue;
        };
        let np: Vec3 = pl.frame().z().into();
        let origin = pl.frame().origin();
        if ((origin - centre).dot(np).abs() - radius).abs() <= tol {
            continue;
        }
        let Some(corner) = body.vertex(w).map(scx_brep::Vertex::point) else {
            continue;
        };
        // from the vertex past the crease, square to the crease and to the round's edge: what
        // lies past the crease is then one part of every section
        let Some(into) = unit(l.cross(d)) else {
            return Beyond::Off;
        };
        let into = if (corner - at).dot(into) < 0.0 {
            -into
        } else {
            into
        };
        let Some(square) = tip::square(l, d, into) else {
            return Beyond::Off;
        };
        let past = tip::past(at, foot_told(body, r, v, k), corner, square);
        let stand = tip::stand(past, (at + *f, d), corner, zone);
        match stand {
            tip::Stand::Short => continue,
            tip::Stand::Untold => return Beyond::Off,
            tip::Stand::At | tip::Stand::Past => {}
        }
        // a step along the edge, or a plane that turns back under: no rail past the crease ends on
        // it. One at the crease's own vertex ends there
        if on.dot(into) <= 1e-12 {
            if stand == tip::Stand::Past {
                return Beyond::Off;
            }
            continue;
        }
        if l.dot(d).abs() > 1e-9 || np.dot(axis).abs() > 1e-9 {
            return Beyond::Off;
        }
        let up = if np.dot(d) < 0.0 { -np } else { np };
        let o = at + *f;
        let sides = tip::Sides {
            cylinder: (centre, axis, radius),
            off,
            plane: (origin, up),
            edge: d,
        };
        let Some([end, q]) = sides.ends(o) else {
            return Beyond::Off;
        };
        let miss = rail_miss(body, k, q, |f| f == p);
        // the plane face stops short of the rail's end, and another goes on
        let then = if miss.is_some_and(|m| m <= tol) {
            None
        } else {
            second_crease(body, r, v, flats, (k, p, w), (into, d), tol)
        };
        let miss = if then.is_some() { Some(0.0) } else { miss };
        let Some(miss) = miss else {
            return Beyond::Off;
        };
        if let Some((back, thick)) = thin_past(r, (*f, *other), past.hi, (into, d), zone) {
            if then.is_some() {
                return Beyond::Off;
            }
            // no piece of its own to cut: the same end only where the cylinder and the plane
            // are one to the resolution over all of it, the rail's end included
            let bound = sides.parted(o + back, o, thick);
            let (Some(moved), Some(lean)) = (bound, sides.lean()) else {
                return Beyond::Off;
            };
            if moved + miss > zone {
                return Beyond::Off;
            }
            // a rail's end at the crease's vertex is on both surfaces: nothing moved
            if stand == tip::Stand::Past {
                let section = 0.5 * back.cross(thick).length();
                *left = Some(Tip {
                    end,
                    on: q,
                    moved,
                    area: section * lean,
                    volume: section * moved,
                });
            }
            continue;
        }
        let rise = up.dot(d);
        if miss > tol || rise.partial_cmp(&1e-6) != Some(core::cmp::Ordering::Greater) {
            return Beyond::Off;
        }
        if found.is_some_and(|(y, _)| y != x) {
            return Beyond::Off;
        }
        found = Some((
            x,
            crate::crease_end::Crease {
                // on the plane as it is stored, not at the vertex within the body's accuracy of it
                at: corner - up * (corner - origin).dot(up),
                beyond: into,
                up,
                both: false,
                then,
            },
        ));
    }
    let wall = wall.with_tips(tips);
    let Some((_, crease)) = found else {
        if tips.iter().all(Option::is_none) {
            return Beyond::Clear;
        }
        return Beyond::On(Box::new(Cut {
            end_wall: Some(wall),
            ..*cut
        }));
    };
    match wall.creased(crease) {
        Some((wall, plane)) => Beyond::On(Box::new(Cut {
            at: at + d * plane,
            end_wall: Some(wall),
            ..*cut
        })),
        None => Beyond::Off,
    }
}

/// Where the plane face `p` beyond the crease at `w` stops short of the rail of `r` on the face
/// `k`, the crease at its far end and the plane face that goes on from there and holds the rail's
/// end ([`creased`]): a point of that crease on the second plane, and the plane's unit normal
/// toward the region. `into` is the way past the first crease and `d` the edge's direction. `None`
/// where the second crease does not run along the first, a step or a plane that turns back goes on,
/// the rail is not told past it by more than a tip too thin to cut, or a third face holds its end.
fn second_crease(
    body: &Brep,
    r: &Round,
    v: VertexId,
    flats: &Flats,
    (k, p, w): (FaceId, FaceId, VertexId),
    (into, d): (Vec3, Vec3),
    tol: f64,
) -> Option<(Point3, Vec3)> {
    let zone = body.resolution().zone().mm();
    let at = body.vertex(v)?.point();
    let [a, b] = at_end(r, v).1;
    let (foot, other) = if r.faces[0] == k { (a, b) } else { (b, a) };
    let to = side_end(body, (p, k), w)?;
    let corner = body.vertex(to)?.point();
    let (_, next, l, on) = beyond_line(body, (p, k), to)?;
    if l.cross(unit(into.cross(d))?).length() > 1e-9 || on.dot(into) <= 1e-12 {
        return None;
    }
    let plane = plane_at(body, flats, next)?;
    let n: Vec3 = plane.frame().z().into();
    let up = if n.dot(d) < 0.0 { -n } else { n };
    let rise = up.dot(d);
    let past = tip::past(
        at,
        foot_told(body, r, v, k),
        corner,
        tip::square(l, d, into)?,
    );
    if tip::stand(past, (at + foot, d), corner, zone) != tip::Stand::Past
        || rise.partial_cmp(&1e-6) != Some(core::cmp::Ordering::Greater)
        || thin_past(r, (foot, other), past.hi, (into, d), zone).is_some()
    {
        return None;
    }
    let (o, origin) = (at + foot, plane.frame().origin());
    let end = o + d * ((origin - o).dot(up) / rise);
    let on = corner - up * (corner - origin).dot(up);
    rail_miss(body, k, end, |f| f == next)
        .is_some_and(|m| m <= tol)
        .then_some((on, up))
}

/// The foot of `r` on its face `k` at `v`, from the vertex, in outward intervals
/// ([`tip::foot`]) where both faces are planes about a straight edge; as computed elsewhere.
fn foot_told(body: &Brep, r: &Round, v: VertexId, k: FaceId) -> [Ivl; 3] {
    let (d, feet, circle) = at_end(r, v);
    let normal = |f: FaceId| match body.face(f)?.surface() {
        Surface::Plane(p) => Some(Vec3::from(p.frame().z())),
        _ => None,
    };
    let [a, b] = r.faces;
    let (own, [f, other]) = if a == k {
        ([a, b], feet)
    } else {
        ([b, a], [feet[1], feet[0]])
    };
    let told = || {
        let normals = [normal(own[0])?, normal(own[1])?];
        tip::foot([f, other], d, normals, circle.map(|(_, radius)| radius))
    };
    told().unwrap_or_else(|| [f.x.into(), f.y.into(), f.z.into()])
}

/// The plane of face `f`: its own surface, or the one its net was read as ([`Flats`]).
fn plane_at<'a>(body: &'a Brep, flats: &'a Flats, f: FaceId) -> Option<&'a scx_surface::Plane> {
    match body.face(f)?.surface() {
        Surface::Plane(p) => Some(p),
        _ => flats.get(f),
    }
}

/// The curved end face at `v` whose surface holds the other end face's side edge
/// ([`crate::free_cap::EndHold`]) and that surface, a net's as the closed form it stands for
/// within the body's tolerance; `None` where no face does, or at an end of a round that is
/// convex, turned or of a law.
fn held_surface(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    v: VertexId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(FaceId, Surface, f64)>, InsertError> {
    use crate::free_cap::{EndHold, Held};
    let concave = plan
        .chains()
        .get(r.chain)
        .is_some_and(|c| c.bend() == Bend::Concave);
    let Some(c) = plan.corner(v).filter(|c| {
        concave
            && r.taper.is_none()
            && r.turned.is_none()
            && c.kind() == CornerKind::End(EndKind::OnEndFace)
    }) else {
        return Ok(None);
    };
    let Some(EndHold::Two(g) | EndHold::Crowded(Held { face: g, .. })) = c.hold() else {
        return Ok(None);
    };
    let Some(face) = body.face(g) else {
        return Ok(None);
    };
    let own = face.surface();
    let (Surface::Nurbs(_), Some(over), Some(acc)) = (
        own,
        face.uv_box(),
        Accuracy::new(body.resolution().approx()),
    ) else {
        return Ok(Some((g, own.clone(), 0.0)));
    };
    // promotion (PF6194): with it disabled the net stands as it is, as where it has no closed form
    if !cx.promotes() {
        return Ok(Some((g, own.clone(), 0.0)));
    }
    // The form is proved over the face's own box. Past the face the round ends on the form
    // continued, not on the net's own values there, which nothing bounds: the choice made for a net
    // that stands for a cylinder.
    match scx_surface::recognize(own, &over, acc, budget, cx.stop) {
        Ok(Some(x)) if x.deviation <= acc.length() => Ok(Some((g, x.surface, x.deviation.mm()))),
        Err(scx_surface::SurfaceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => Err(InsertError::Stopped),
        // no closed form: the net as it is
        Ok(_) | Err(_) => Ok(Some((g, own.clone(), 0.0))),
    }
}

/// The net faces a rail of `r` reaches past the far end of its end face's side edge at `v`
/// ([`beyond_line`]).
fn nets_beyond(body: &Brep, r: &Round, v: VertexId, tol: f64) -> Vec<FaceId> {
    let Some(vx) = body.vertex(v) else {
        return Vec::new();
    };
    let at = vx.point();
    let mut out = Vec::new();
    for (k, foot) in r.faces.into_iter().zip(r.feet) {
        for e in vx.edges().filter(|e| e.id() != r.edge) {
            if !e.fins().any(|f| f.face == k) {
                continue;
            }
            let Some(p) = e.fins().map(|f| f.face).find(|f| *f != k).and_then(|g| {
                let w = side_end(body, (g, k), v)?;
                let to = body.vertex(w)?.point() - at;
                let (_, p, ..) = beyond_line(body, (g, k), w)?;
                ((foot - to).dot(foot) > tol * foot.length()).then_some(p)
            }) else {
                continue;
            };
            if matches!(
                body.face(p).map(scx_brep::Face::surface),
                Some(Surface::Nurbs(_))
            ) && !out.contains(&p)
            {
                out.push(p);
            }
        }
    }
    out
}

/// Where the round `r`'s section past a line up to `past` short of its foot `foot`, measured
/// along the unit `into` square to the line, is no thicker than `zone` ([`creased`]): a round runs
/// onto its foot along the face it is tangent to, so its last stretch is far thinner than it is
/// long, and no Boolean cuts it. From the foot back to the line along the face, and how far along
/// the line the section reaches at most: that part lies in the triangle of the three points.
/// `other` is the round's other foot, `edge` its edge's direction. That says nothing of where the
/// rail along it ends ([`tip::Sides::parted`]).
fn thin_past(
    r: &Round,
    (foot, other): (Vec3, Vec3),
    past: f64,
    (into, edge): (Vec3, Vec3),
    zone: f64,
) -> Option<(Vec3, Vec3)> {
    // along the foot's face, which touches the circle at the foot
    let out = unit(foot)?;
    let along = into.dot(out);
    if along.partial_cmp(&1e-9) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let half = past / along;
    let line = unit(into.cross(edge))?;
    if let Some((centre, radius)) = r.circle
        && (foot - centre).dot(out).abs() <= zone
    {
        // the arc stands off that face by its sagitta, and a line leaning away from the foot
        // meets it that much further back
        let far = half + zone * (1.0 - along * along).max(0.0).sqrt() / along;
        if far < radius {
            let sagitta = far * far / (radius + (radius * radius - far * far).sqrt());
            if sagitta <= zone {
                return Some((out * -half, line * (sagitta / along)));
            }
        }
    }
    (past <= zone)
        .then(|| chord_past((foot, other), past, into))
        .flatten()
}

/// The triangle of [`thin_past`] for a section of any shape and however thick: it lies within the
/// triangle of the corner and its two feet.
fn chord_past((foot, other): (Vec3, Vec3), past: f64, into: Vec3) -> Option<(Vec3, Vec3)> {
    let out = unit(foot)?;
    let along = into.dot(out);
    let chord = other - foot;
    let by = past / -chord.dot(into);
    (along > 1e-9 && by > 0.0 && by <= 1.0).then(|| {
        let half = out * (past / along);
        (-half, chord * by + half)
    })
}

/// The vertex where the edges between the faces `g` and `k` end, followed from `v`; `None` where
/// none starts there.
pub(crate) fn side_end(body: &Brep, (g, k): (FaceId, FaceId), v: VertexId) -> Option<VertexId> {
    let mut path: Vec<EdgeId> = Vec::new();
    let mut at = v;
    while let Some(e) = body.vertex(at)?.edges().find(|e| {
        !path.contains(&e.id()) && e.fins().any(|f| f.face == g) && e.fins().any(|f| f.face == k)
    }) {
        path.push(e.id());
        let [a, b] = e.ends();
        at = if a == at { b } else { a };
    }
    (at != v).then_some(at)
}

/// The straight edge at `w` between `g` and a face that shares a straight edge at `w` with `k`,
/// that face, the first edge's unit direction, and the second's from `w` on ([`creased`]).
fn beyond_line(
    body: &Brep,
    (g, k): (FaceId, FaceId),
    w: VertexId,
) -> Option<(EdgeId, FaceId, Vec3, Vec3)> {
    let line = |e: &EdgeShape| match e {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } => unit(l.direction()),
        _ => None,
    };
    let vx = body.vertex(w)?;
    vx.edges().find_map(|x| {
        if !x.fins().any(|f| f.face == g) {
            return None;
        }
        let p = x.fins().map(|f| f.face).find(|f| *f != g && *f != k)?;
        let l = line(x.shape())?;
        let on = vx.edges().find(|y| {
            y.fins().any(|f| f.face == p)
                && y.fins().any(|f| f.face == k)
                && line(y.shape()).is_some()
        })?;
        let (a, b) = (on.start().point(), on.end().point());
        let on = if on.start().id() == w { b - a } else { a - b };
        Some((x.id(), p, l, unit(on)?))
    })
}

/// The end of the concave straight round `r` at `v` (at `at`) on the end face `g` where `g`
/// is a band of one section carried along a line ([`Band`]) running on smoothly into a plane
/// face `p` along a line (row PF5189, the SolidCraft user design `sharp_corner_in_fillet`: a
/// hole's edge ending on an earlier curvature-continuous round of the top's edge, the round
/// or chamfer of the hole's edge reaching back past that round's tangent line onto the flat
/// top), as [`slab_cap`] ends one on a circular round's cylinder: the region is kept inside
/// the solid under the band and the plane face, under the flat top before the tangent line
/// and under the band past it. `None` where no such plane face runs on from `g`, where the
/// edge does not run inside that solid, or where a rail crosses `p`'s plane past the
/// tangent line but does not end there on a straight edge of its face whose other face is
/// `p`.
fn band_cap(body: &Brep, r: &Round, v: VertexId, at: Point3, g: FaceId, tol: f64) -> Option<Cut> {
    let s = body.face(g).map(scx_brep::Face::surface)?;
    let (d, hull) = end_hull(r, v)?;
    let (_, feet, _) = at_end(r, v);
    for u in body.face(g)?.uses() {
        let Some(e) = body.edge(u.record().edge) else {
            continue;
        };
        for p in e.fins().map(|n| n.face).filter(|f| *f != g) {
            let Some(Surface::Plane(pl)) = body.face(p).map(scx_brep::Face::surface) else {
                continue;
            };
            let Some(up) = crate::runout::outward(body, p) else {
                continue;
            };
            let Some(band) = Band::of(g, s, pl.frame().origin(), up, tol) else {
                continue;
            };
            let (wall, plane) = EndWall::cut_in(&EndSolid::Band(band), at, d, hull)?;
            if !wall.inside {
                return None;
            }
            // each rail crossing the plane face's plane past the tangent line ends there on
            // an edge of its face shared with the plane face
            let rise = d.dot(up);
            for (f, k) in feet.iter().zip(r.faces) {
                let o = at + *f;
                if rise == 0.0 {
                    continue;
                }
                let q = o + d * ((pl.frame().origin() - o).dot(up) / rise);
                if band.past_tangent(q, tol) && !rail_ends_on(body, k, q, tol, |f| f == p) {
                    return None;
                }
            }
            return Some(Cut {
                at: at + d * plane,
                normal: d,
                past: None,
                cliff: None,
                on: None,
                gap: None,
                crossing: None,
                wall: None,
                beside: None,
                end_wall: Some(wall),
                touches: false,
                against: None,
                ledge: false,
                owed: None,
            });
        }
    }
    None
}

/// The end of the turned round `r` at `v` (at `at`) on the curved end face `g` where `g` is
/// a cylinder along the turn's axis standing over the face the round rolls on (row PF3898,
/// the pin's `wall_carried_down`, #30079 for solidcraft#24512: an arm's rim arc running
/// tangentially into a taller cylinder's foot). The turn stops on the plane through the axis
/// at `v` and the region is taken less the cylinder's solid ([`EndWall::turned`]): the round
/// ends where it meets the wall carried on down through it, and what stands under the wall
/// stays. The pin builds the same body another way: the round on the body cut down to the
/// face, less the wall's foot carried down, taken off the body, with wedges built on local
/// models at the touch points; here the region's Boolean is the whole of it. `None` where
/// [`EndWall::turned`] does not take the end, or where `g` does not cover every angle about
/// the wall's axis at which the region meets the solid ([`EndWall::covers_turn`]): there
/// another face stands over the band (a plane running on from the wall: the solid would
/// undercut it), or `g` is no wall (the side face of a disc the round's own face tops).
/// Carrying such a wall's real foot is row PF4003.
fn turned_end_wall(
    r: &Round,
    t: &Turned,
    body: &Brep,
    (v, g): (VertexId, FaceId),
    at: Point3,
    tol: f64,
) -> Option<Cut> {
    let face = body.face(g)?;
    let near = turned_section(r, t, t.angle(r, v))?;
    if (near.0 - at).length() > tol {
        return None;
    }
    let wall = EndWall::turned(face.surface(), face.uv_extent()?, t.axis, near, tol)?;
    // the wall's face over every angle where the region meets its solid (the 12-14 guard)
    let (o, out, [lo, hi]) = turned_section(r, t, 0.0)?;
    let rho = (o - t.centre).dot(out);
    let wall = if wall.covers_turn(t.centre, out, t.axis, t.sweep, [rho + lo, rho + hi], tol) {
        wall
    } else {
        // another face of the wall stands over part of the band (row PF4003: a D-wall, the
        // cylinder running on as its tangent plane): the wall's real foot is carried down,
        // the pin's `P`, where the round rolls on a flat face square to the axis and `g`
        // stands above it at `v`
        wall.on_foot(turned_foot(
            r,
            t,
            body,
            (g, face.surface(), face.uv_extent()?),
            at,
            tol,
        )?)
    };
    let (d, _, _) = at_end(r, v);
    Some(Cut {
        at,
        normal: d,
        past: None,
        cliff: None,
        on: None,
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: Some(wall),
        touches: false,
        against: None,
        ledge: false,
        owed: None,
    })
}

/// The foot ([`Foot`], row PF4003) a turned round `r` ended at `at` on the face `g` (surface
/// `s`, a cylinder along the turn's axis, its uv extent `uv`) carries down: where one of the
/// round's faces is a plane square to the axis (the face it rolls on, its outward normal
/// `up`) and `g` stands above that plane (its extent along the axis past `at`'s level on
/// the side of `up`), so a wall stands on the face there. `None` otherwise: `g` is no wall
/// (the side face of a disc the round's own face tops, below the level).
fn turned_foot(
    r: &Round,
    t: &Turned,
    body: &Brep,
    (g, s, uv): (FaceId, &Surface, Extent2d),
    at: Point3,
    tol: f64,
) -> Option<Foot> {
    let (_, radius) = r.circle?;
    let Surface::Cylinder(c) = s else {
        return None;
    };
    let up = r.faces.iter().find_map(|&f| {
        let n = crate::runout::outward(body, f)?;
        (n.cross(t.axis).length() <= 1e-12).then_some(n)
    })?;
    let z: Vec3 = c.frame().z().into();
    let level = (at - c.frame().origin()).dot(z);
    let [lo, hi] = [c.to_step(uv.min()).y, c.to_step(uv.max()).y];
    let above = if up.dot(z) > 0.0 {
        hi > level + tol
    } else {
        lo < level - tol
    };
    above.then(|| Foot::of(at, up, radius, g))
}

/// The turned round `r`'s section turned to `angle` from the edge's start: the edge's point
/// there, the unit direction from it square to the axis away from the axis, and the
/// section's extent along it from the edge's point (widened by a wall support's bulge).
fn turned_section(r: &Round, t: &Turned, angle: f64) -> Option<(Point3, Vec3, [f64; 2])> {
    let bulge = bulge(r)?;
    let w = t.turn(r.start - t.centre, angle);
    let out = unit(w - t.axis * w.dot(t.axis))?;
    let (lo, hi) = [Vec3::new(0.0, 0.0, 0.0), r.feet[0], r.feet[1]]
        .into_iter()
        .map(|f| t.turn(f, angle).dot(out))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
    Some((t.centre + w, out, [lo - bulge, hi + bulge]))
}

/// A turned round ended on a wall along its axis ([`turned_end_wall`], row PF3898) whose
/// section at the edge's other end is not clear of the wall's solid: the round its chain runs
/// on into there (#24512 at radius 1: the straight edge, its contact line still under the
/// wall where the arc ends, as the pin's `chain_of` takes it) is taken less that solid too,
/// as one round ended on the wall. Taken where that round is straight and every line of its
/// region runs on away from the wall's axis from that vertex ([`EndWall::moves_off`]): the
/// solid then takes only the part next to the vertex, the arc's own continued, and where the
/// wall's face covers every angle at which that region meets the solid
/// ([`EndWall::covers_hull`]). Any other such end is [`RollWhy::Crowded`].
fn carry_wall_on(
    body: &Brep,
    rounds: &[Round],
    ends_of: &mut [[Option<Cut>; 2]],
    tol: f64,
) -> Check<()> {
    for (i, r) in rounds.iter().enumerate() {
        let Some(t) = r.turned else {
            continue;
        };
        let walls: Vec<(usize, EndWall)> = ends_of
            .get(i)
            .into_iter()
            .flat_map(|cuts| cuts.iter().enumerate())
            .filter_map(|(k, c)| Some((k, c.as_ref()?.end_wall?)))
            .collect();
        for (k, wall) in walls {
            // a wall's real foot is carried down through the whole chain ([`carried_foot`])
            if wall.foot().is_some() {
                continue;
            }
            let Some(&far_v) = r.ends.get(1 - k) else {
                continue;
            };
            let crowded = RollWhy::Crowded { vertex: far_v };
            let far = turned_section(r, &t, t.angle(r, far_v)).ok_or(crowded)?;
            if wall.clear(far, tol) {
                continue;
            }
            // the far end run on past its vertex out of the part ([`turned_cap`]'s touching
            // plane, row PF3983) with no round asked there (row PF4012, #24512's arc alone at
            // radius 0.8 to 1): the region run on is the same turn continued, taken less the
            // wall's solid with the rest, as the pin's `F = B - (R \ P)` takes the round run
            // on less the wall's foot; where the wall's face covers the run on too
            if let Some(c) = ends_of
                .get(i)
                .and_then(|cuts| cuts.get(1 - k))
                .and_then(Option::as_ref)
                .filter(|c| c.touches)
            {
                let end = if k == 0 { t.sweep } else { 0.0 };
                let run = run_past(r, &t, end, c.at, c.normal, tol).ok_or(crowded)?;
                let from = if k == 0 { 0.0 } else { -run };
                let (o, out, [lo, hi]) = turned_section(r, &t, from).ok_or(crowded)?;
                let rho = (o - t.centre).dot(out);
                let sweep = t.sweep + run;
                if !wall.covers_turn(t.centre, out, t.axis, sweep, [rho + lo, rho + hi], tol) {
                    return Err(crowded);
                }
                continue;
            }
            // the straight rounds the chain runs on into, each taken less the solid, until one's
            // section at its far end is clear of it (row PF4004: the straight edge split while
            // still under the wall, the pin's chain carried on round after round)
            let (mut from, mut prev) = (far_v, r.edge);
            loop {
                let j = rounds
                    .iter()
                    .position(|o| o.chain == r.chain && o.edge != prev && o.ends.contains(&from))
                    .ok_or(crowded)?;
                let Some(next) =
                    carry_straight(body, rounds, ends_of, &wall, (j, from), (crowded, tol))?
                else {
                    break;
                };
                prev = rounds.get(j).ok_or(crowded)?.edge;
                from = next;
            }
        }
    }
    Ok(())
}

/// The straight round `rounds[j]` that a turned round's chain runs on into at `from`, its
/// section there under the wall's solid ([`carry_wall_on`]): its region taken less that solid
/// too, at its end at `from`, where every line of it runs on away from the wall's axis
/// ([`EndWall::moves_off`]) and the wall's face covers every angle at which it meets the solid
/// ([`EndWall::covers_hull`]). Its other end where its section there is still under the solid
/// (the chain carried on again), else `None`; `crowded` (at the turned round's far end) for
/// any other.
fn carry_straight(
    body: &Brep,
    rounds: &[Round],
    ends_of: &mut [[Option<Cut>; 2]],
    wall: &EndWall,
    (j, from): (usize, VertexId),
    (crowded, tol): (RollWhy, f64),
) -> Check<Option<VertexId>> {
    let o = rounds.get(j).ok_or(crowded)?;
    if o.turned.is_some() || o.taper.is_some() {
        return Err(crowded);
    }
    let section = |v: VertexId| -> Check<(Vec3, Vec<Point3>)> {
        let at = body.vertex(v).ok_or(crowded)?.point();
        let (d, feet, _) = at_end(o, v);
        let bulge = bulge(o).ok_or(crowded)?;
        let mut pts = vec![at, at + feet[0], at + feet[1]];
        if bulge > 0.0 {
            let (ua, ub) = (unit(feet[0]).ok_or(crowded)?, unit(feet[1]).ok_or(crowded)?);
            pts.extend([
                at - (ua + ub) * bulge,
                at + feet[0] + ua * bulge,
                at + feet[1] + ub * bulge,
            ]);
        }
        Ok((d, pts))
    };
    let (d, pts) = section(from)?;
    if !wall.moves_off(&pts, d) {
        return Err(crowded);
    }
    // the wall's face over every angle where that region meets its solid
    let other = *o.ends.iter().find(|&&e| e != from).ok_or(crowded)?;
    let at = body.vertex(from).ok_or(crowded)?.point();
    let run = body.vertex(other).ok_or(crowded)?.point() - at;
    let ends: Vec<Point3> = pts.iter().flat_map(|&p| [p, p + run]).collect();
    if !wall.covers_hull(&ends, tol) {
        return Err(crowded);
    }
    let kk = usize::from(o.ends.first() != Some(&from));
    let slot = ends_of
        .get_mut(j)
        .and_then(|cuts| cuts.get_mut(kk))
        .and_then(Option::as_mut)
        .ok_or(crowded)?;
    if slot.end_wall.is_some() {
        return Err(crowded);
    }
    slot.end_wall = Some(*wall);
    // its section at the other end, in a plane holding the axis's direction
    let (_, far) = section(other)?;
    Ok((!wall.clear_of(&far, tol)).then_some(other))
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
            touches: false,
            against: None,
            ledge: false,
            owed: None,
        });
    }
    None
}

/// Whether end face `g`'s plane ends the rail of `r` on face `f` past the far end of their
/// side edge at the end vertex `at`: the rail (through `o`) crosses that plane at `q` on the
/// edge's line past its far end, and either it lies past that end already at the vertex's
/// station, `f` ending short of it there (row `BL16-rest`, the pin's cliff overflow
/// `cut_fillet_at_open_end`), or `f` goes on beside the edge's line past its far vertex while
/// `g` stops there (the turned-back end, [`crate::turned_back`]). A rail on `f` at the vertex
/// that only crosses `g`'s plane past the end of an edge `f` ends at (a shallow crease,
/// [`crease_end`]) is neither. A side edge written as a NURBS curve is read as the line it is
/// within `tol`, and a net `f` as the plane it is (row PF8606).
///
/// # Errors
///
/// `f`, a NURBS face to read as a plane first ([`Flats::plane`]), where the operation `promotes`
/// nets to the planes they are.
#[allow(clippy::too_many_arguments)]
fn ended_past_side(
    body: &Brep,
    r: &Round,
    es: &[EdgeId],
    (f, g): (FaceId, FaceId),
    at: Point3,
    (o, q): (Point3, Point3),
    (flats, promotes): (&Flats, bool),
    tol: f64,
) -> Result<bool, FaceId> {
    // along the rail through `o` and `q` (a law's leans with its section)
    let rd = if r.taper.is_some() { q - o } else { r.dir };
    let uu = rd.dot(rd);
    if uu.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Ok(false);
    }
    let pv = o + rd * ((at - o).dot(rd) / uu);
    for e in es.iter().filter(|e| **e != r.edge) {
        let Some(edge) = body.edge(*e) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        if line_of(curve, *interval, tol).is_none() {
            continue;
        }
        let mut faces = edge.fins().map(|x| x.face);
        if !(faces.clone().any(|x| x == f) && faces.any(|x| x == g)) {
            continue;
        }
        let (a, b) = (edge.start().point(), edge.end().point());
        let far = if (a - at).length() <= tol { b } else { a };
        let c = far - at;
        let len2 = c.dot(c);
        if len2 <= tol * tol {
            continue;
        }
        let t = (q - at).dot(c) / len2;
        let off = q - (at + c * t);
        let tv = (pv - at).dot(c) / len2;
        if !(t > 1.0 && off.dot(off) <= tol * tol) {
            continue;
        }
        if tv > 1.0 && (pv - far).length() > tol {
            return Ok(true);
        }
        // the turned-back end: `f` goes on beside the edge's line past its far vertex, where
        // `g` stops
        let w = if (a - at).length() <= tol {
            edge.end().id()
        } else {
            edge.start().id()
        };
        if crate::turned_back::stops_at(body, *e, w, (f, g), c) == Some(true)
            && flats.reflex_read(body, f, w, promotes)? == Some(true)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `q` lies on one of the edges `es` at the vertex other than `r`'s own, within `tol` and what the
/// edge is recorded off its faces of the edge itself ([`near_edge`]): `None` where it was found on none and
/// one could not be read.
///
/// # Errors
///
/// [`Halt`] where the budget runs out (a unit an edge and each search's own) or the call is stopped.
fn on_end(
    body: &Brep,
    r: &Round,
    es: &[EdgeId],
    q: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Halt> {
    let mut found = Some(false);
    for e in es.iter().filter(|e| **e != r.edge) {
        #[cfg(test)]
        crate::trace::sets_the_stop(stop, budget.used());
        crate::flat::pay(1, budget, stop)?;
        let Some(edge) = body.edge(*e) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        #[cfg(test)]
        if tests::is_unread(stop, *e) {
            found = None;
            continue;
        }
        let near = tol + off_faces(&edge);
        match near_edge(curve, *interval, q, near, budget, stop)? {
            Some(true) => return Ok(Some(true)),
            Some(false) => {}
            None => found = None,
        }
    }
    Ok(found)
}

/// The end face's plane (normal `n`) as the cap of the turned round `r` at `v` (module
/// docs): a plane through the axis ends the region where the edge ends; a plane along the
/// axis, or slanting across it (row PF13352: a corner cut off across a narrow arc), is taken
/// where it leaves the whole section before it at the edge's other end and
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
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Cut, NoCut> {
    let angle = t.angle(r, v);
    let other = t.sweep - angle;
    let tangent = t.turn(r.dir, angle);
    let through = n.cross(tangent).length() <= 1e-9;
    let w = r.start - t.centre;
    // a plane along the axis touching the edge at `v` (row PF3983: a concave rim arc running
    // on tangentially into a straight side wall, the wall's plane the end face): the edge's
    // circle lies on one side of it, its distance from the axis the plane's to within `tol`,
    // and an edge not asked continues the edge there, the round run on past `v` leaving the
    // part ([`crate::Corner::runs_out`]; a taller wall touching the edge, which stands over
    // the round's face past `v`, is no such end: it keeps the edge's middle as any other).
    // The plane then cuts the section all along the edge, so it cuts nothing: as the pin's
    // End on the end face runs the blend on (tangency-labs/solidcore#2656), the region runs
    // on past `v` until its whole section has crossed the plane onto the circle's side, out
    // of the part, the Boolean taking off what it meets of the part on the way
    let off = n.dot(t.centre - at);
    let touch = touching(t, at, n, tol);
    let touches = touch && plan.corner(v).is_some_and(crate::Corner::runs_out);
    // the side kept: the edge's middle; where the plane touches the edge, the side away
    // from the edge's circle, which the section run on leaves
    let n = if touches {
        if off > 0.0 { -n } else { n }
    } else {
        let mid = t.centre + t.turn(w, 0.5 * t.sweep);
        let side = n.dot(mid - at);
        if side.abs() <= tol {
            return Err(RollWhy::Corner { vertex: v }.into());
        }
        if side > 0.0 { n } else { -n }
    };
    let mut past = None;
    if !through {
        // the section at the other end on the kept side; else (row PF2306) somewhere along
        // the sweep, the cut then kept to its own part of the turn ([`turned_region`]). A
        // touching plane cuts nothing, so keeps every section.
        if !touches
            && !section_kept(r, t, other, at, n, tol)
            && (t.whole || kept_turns(r, t, at, n, tol, vec![(0.0, t.sweep)]).is_empty())
        {
            return Err(RollWhy::Cap { vertex: v }.into());
        }
        let run = run_past(r, t, angle, at, n, tol).ok_or(RollWhy::Cap { vertex: v })?;
        if run > 0.0 {
            past = Some(g);
        }
    }
    let out = plan
        .corner(v)
        .is_some_and(|c| c.kind() == CornerKind::End(EndKind::RunsOut));
    let mut owed = None;
    for (k, foot) in r.feet.into_iter().enumerate() {
        if r.off.get(k).copied().unwrap_or(false) {
            continue;
        }
        let Some(q) = crossing(t, w + foot, angle, at, n) else {
            return Err(RollWhy::Cap { vertex: v }.into());
        };
        // a rail run on past `v` through the end face that leaves its face onto another
        // before it reaches the plane (#19967's V then the chain: the bottom rail runs onto
        // the V's bevel past `P`) runs on there, as a line's rail does ([`line_cap`]); the
        // region is cut by the plane and the faces it changes are checked after the Boolean
        // ([`ran_past`]). A rail that left its face before `v` is past it too, as a line's is
        // ([`left`]): it meets the plane beyond the end face's own edge (row PF9482: a chamfer
        // of a slot's round end wider than the box beside and under it)
        let leaves = || {
            leaves_turned(body, plan, r, t, k, (v, &EndPlane { q, at, n }), tol)
                .filter(|(at, _)| *at == TurnedLeave::Before || past.is_some())
        };
        // a rail past the far end of its face's side edge on a wall the edge runs into ends on
        // that wall's plane carried on, as a line's does; so does the other face's, which runs
        // on past `v` beside the wall's continued side ([`runs_into`], as [`line_cap`]) (row
        // PF4948)
        let past_side = || {
            let Some(f) = r.faces.get(k).copied() else {
                return false;
            };
            let foot = at_end(r, v).1.get(k).copied();
            foot.is_some_and(|foot| rail_past_side(body, r, v, (foot, f), g, es).is_some())
                || (out && past_end(body, r.edge, es, at, (f, g), q, tol))
        };
        let ends = on_end(body, r, es, q, tol, budget, stop)?;
        if ends == Some(true) {
            continue;
        }
        if let Some((_, by)) = leaves() {
            owed = owed.or(by);
        } else if !past_side() {
            return Err(match ends {
                Some(_) => RollWhy::Cap { vertex: v },
                None => RollWhy::EndUnread { vertex: v },
            }
            .into());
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
        touches,
        against: (touch && !touches).then_some(g),
        ledge: false,
        owed,
    })
}

/// Whether the plane through `at`, an end of the turned round `t`'s edge, with unit normal `n` touches the
/// edge's circle there to `tol`: along the axis, and no nearer to it than the circle.
fn touching(t: &Turned, at: Point3, n: Vec3, tol: f64) -> bool {
    let q = at - t.centre;
    let from_axis = (q - t.axis * q.dot(t.axis)).length();
    n.dot(t.axis).abs() <= 1e-9 && from_axis - n.dot(q).abs() <= tol
}

/// Whether the region of the convex turned round `r`, cut at `v` on the plane of its end face
/// ([`Cut::against`]) that touches its edge there and kept on the side of the edge's middle, leaves a part of
/// the body behind that plane: the end face meets a face of the round's at `v` in a convex edge and looks into
/// the side kept, so the body goes on behind it, and the plane, carried on back along the edge, would part the
/// round from it (row PF11417). A wall that stands on the round's face past `v` meets it in a concave edge,
/// and ends the round so (row PF3983); a face that looks the other way is the body's own back, nothing behind
/// it (the wall of a plate that a hollow arc runs into, tangency-labs/solidcraft#851). The other faces at `v`
/// say nothing of the plane.
///
/// **Cost.** A unit an edge at `v` and one a fin of each, and what the edges' own readings cost.
fn parts_body(
    (body, flats): (&Brep, &Flats),
    r: &Round,
    v: VertexId,
    cut: &Cut,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let (Some(g), Some(x)) = (cut.against, body.vertex(v)) else {
        return Ok(false);
    };
    let beside_another = cut.wall.is_some() || cut.gap.is_some() || cut.crossing.is_some();
    let into = || {
        flats
            .facing(body, g)
            .is_some_and(|m| m.dot(cut.normal) > 0.0)
    };
    if cut.ledge || beside_another || !into() {
        return Ok(false);
    }
    let size = r.feet[0].length().max(r.feet[1].length());
    for e in x.edges() {
        budget.charge(1)?;
        cx.stop.check()?;
        if e.id() == r.edge {
            continue;
        }
        // an edge of the end face with one face of the round's
        let (mut own, mut end) = (0, 0);
        for f in e.fins() {
            budget.charge(1)?;
            cx.stop.check()?;
            own += usize::from(r.faces.contains(&f.face));
            end += usize::from(f.face == g);
        }
        if (own, end) != (1, 1) {
            continue;
        }
        match crate::plan::character(body, e.id(), size, budget, cx.stop) {
            Ok(crate::plan::Character::Sharp(Bend::Convex)) => return Ok(true),
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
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
/// (towards the side kept), to `tol`. Closed form, as [`run_past`]: turned by
/// `s`, a point `x` out from the axis is `x (p cos s + q sin s) + k` from the plane, so each of
/// the points that decide for the section ([`plane_reach`]) is kept over one arc of turns
/// about `atan2(q, p)`, and the section is kept where all are.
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
    for (x, up) in plane_reach(r, t, w, x0, n) {
        let k = k + up;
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
/// the sweep) before the plane through `at` (unit normal `n`, towards the side kept:
/// [`turned_cap`]) leaves its whole section behind: 0 where it already does at
/// `angle`, `None` where part of the section never crosses the plane before the region would
/// close on itself. Both the section straddling the end face at `v` (a slanted end face,
/// row `PF1886`, #19967's notched arc) and the section not yet reaching it (an end plane
/// along the axis past a round rolled fully over a curved face, row `PF1890`: the pin's
/// `process_full_roll_over` with the cliff's side faces extended,
/// `create_cliff_roll_over_side_fg`) take this run-on.
///
/// Closed form: the section lies in a plane through the axis, so each of its points is a
/// signed distance `x` out from the axis along the section's own direction `x0`, and turned
/// by `a` its distance to the plane is `x (x0(a) . n) + k`, `k` with its height's share where the
/// plane slants: linear in the point. The section is past the plane at a turn when the points
/// that decide for it are ([`plane_reach`]), so the run is the latest of those circles' first
/// crossings, each where `x (p cos a + q sin a) + k` changes sign.
fn run_past(r: &Round, t: &Turned, angle: f64, at: Point3, n: Vec3, tol: f64) -> Option<f64> {
    let w = r.start - t.centre;
    let x0 = unit(w - t.axis * w.dot(t.axis))?;
    let y0 = t.axis.cross(x0);
    let out = if angle > 0.0 { 1.0 } else { -1.0 };
    let tau = core::f64::consts::TAU;
    let room = tau - t.sweep;
    let (p, q, k) = (x0.dot(n), y0.dot(n), (t.centre - at).dot(n));
    let mut run: f64 = 0.0;
    for (x, up) in plane_reach(r, t, w, x0, n) {
        let k = k + up;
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

/// The points of the turned round `r`'s section that decide on which side of a plane of unit normal `n`
/// the whole section lies at any turn: how far out from the axis each is, and what its height along the
/// axis adds to its distance from the plane. A plane along the axis asks the least and the greatest way
/// out alone ([`section_reach`]). One that slants across the axis asks the section's corners, whose
/// triangle holds it, or where a wall's arc bulges past that triangle the corners of the box about it.
fn plane_reach(r: &Round, t: &Turned, w: Vec3, x0: Vec3, n: Vec3) -> Vec<(f64, f64)> {
    let slant = n.dot(t.axis);
    if slant.abs() <= 1e-9 {
        return section_reach(r, w, x0).map(|x| (x, 0.0)).into();
    }
    if r.walled() {
        let up = section_reach(r, w, t.axis);
        return section_reach(r, w, x0)
            .into_iter()
            .flat_map(|x| up.map(|y| (x, y * slant)))
            .collect();
    }
    [Vec3::new(0.0, 0.0, 0.0), r.feet[0], r.feet[1]]
        .map(|c| ((w + c).dot(x0), (w + c).dot(t.axis) * slant))
        .into()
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
/// of a whole turn runs over ([`openings`]), the wall past the far end of a side edge a rail
/// runs past ([`side_runs_past`]), or a face at one of the edge's ends. Its region turns through the material about
/// the axis, so it may reach another feature there (a second hole, a boss), whose faces the
/// trim does not certify. `step` is the step's input and the edit to it from `body`, on which
/// `changes` is read ([`changed_off`]); the face named is `body`'s. `also`: faces other
/// regions taken in the same Boolean may change (row PF6256, [`Tool`]).
#[cfg(test)]
fn strayed(
    body: &Brep,
    step: (&Brep, Option<&Changes>),
    plan: &Plan,
    r: &Round,
    walls: &[FillWall],
    changes: &Changes,
    also: &[FaceId],
) -> Option<FaceId> {
    let mut ok = stray_ok(body, plan, r, walls);
    ok.extend(also);
    changed_off(body, step, &ok, changes)
}

/// The faces of `body` `r`'s region may change; [`changed_off`] names one that is not.
fn stray_ok(body: &Brep, plan: &Plan, r: &Round, walls: &[FillWall]) -> Vec<FaceId> {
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
    // the wall past the far end of a side edge a rail runs past (row PF4948), no other face there
    ok.extend(side_runs_past(body, r, None).iter().map(|x| x.wall));
    // the walls a concave round is kept behind, its region added up against them
    ok.extend(walls.iter().map(|w| w.face));
    // the balls and walls a round along several arcs of one circle runs over (row PF6404)
    ok.extend(&r.across);
    ok
}

/// The walls of the openings a rail of the whole circle `r` runs over (row `PF676`): the
/// faces across the loop it leaves its face through, also where that loop holds the rounded
/// edge, joined to it by the face's seam (row PF4686). Such a rail comes back onto its face
/// through the same loop, and the plan names only the face it left onto: an opening of
/// several walls (two holes that overlap) is left over one and come back to from another, and
/// the round is cut at each.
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
            // the loop the rail leaves through, whether or not it holds the rounded edge
            // too: a seam from the edge to an opening joins them in one loop (row PF4686, a
            // dimple's rim over the holes through it)
            if !has(leave.edge) {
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

/// The cylinder walls the rail of the whole circle `r` touches the rim of on a flat, from within or
/// from outside (#649, a wall between two rims as thick as the round). The region then reaches the
/// wall at the touch alone, and the Boolean joins the two there. [`openings`] names the walls a rail
/// runs over; this one runs over none.
///
/// A wall counts where all of it is shown, each within `zone` and what rounding adds to a gap of
/// exactly that:
/// - its rim is an arc of a circle tangent to the rail, the lean of either counted, the whole
///   enclosed error inside;
/// - the arc itself comes to the point they touch at ([`arc_comes_to`]), inside it or at an end (a
///   joint of two);
/// - it is a cylinder square to the flat that stands at the rail's point of the touch: its axis,
///   its radius and the lean of both share the one allowance. Below the rim it goes straight down,
///   and the round only draws back from it.
///
/// # Errors
///
/// A spent budget or a stop: every use of the flats and every fin of an arc touched is charged.
fn touched_walls(
    body: &Brep,
    r: &Round,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    let Some(t) = r.turned.filter(|t| t.whole) else {
        return Ok(out);
    };
    for (f, foot) in r.faces.iter().zip(r.feet) {
        let Some(flat) = body.face(*f) else {
            continue;
        };
        let Surface::Plane(plane) = flat.surface() else {
            continue;
        };
        let normal = held(Vec3::from(plane.frame().z()));
        let rail = (between(r.start, t.centre) + held(foot))
            .norm_squared()
            .sqrt();
        let rail = Rail {
            centre: t.centre,
            axis: t.axis,
            radius: rail,
            normal,
        };
        for u in flat.uses() {
            stop.check()?;
            budget.charge(1)?;
            let edge = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = edge.shape()
            else {
                continue;
            };
            if edge.id() == r.edge {
                continue;
            }
            let Some(touch) = rail.touch(c, interval, zone) else {
                continue;
            };
            for g in edge.fins() {
                stop.check()?;
                budget.charge(1)?;
                let own = match body.face(g.face).map(scx_brep::Face::surface) {
                    Some(Surface::Cylinder(w)) => rail.stands(&touch, w),
                    _ => false,
                };
                if own {
                    out.insert(g.face);
                }
            }
        }
    }
    Ok(out)
}

/// The openings in the faces `r` stands on that its strip runs over, where `r` turns about an axis (row
/// `PF13327`: a ball with two flats whose rims pass close by, the one rounded on to the other over a small
/// hole). Where the ball is off one face the plan says that alone, so [`openings`] has no leave to read the
/// hole in the other face from, and the wall was taken for a feature the round strays into.
///
/// The leave is the opening's alone, and each face the cut changed has to have it by itself ([`Self::owns`]):
/// what stands in the opening, a post on its floor or a rib along its wall, is a feature the round strays
/// into as one beside the opening is.
struct Mouths<'a> {
    body: &'a Brep,
    r: &'a Round,
    /// The faces the ball is not off, each with its strip.
    strips: Vec<(FaceId, Strip)>,
    whole: bool,
    size: f64,
    zone: f64,
    stop: &'a Stop,
}

impl<'a> Mouths<'a> {
    /// `None` where no face `r` stands on has a strip to read.
    fn of(body: &'a Brep, r: &'a Round, zone: f64, cx: &Cx<'a>) -> Option<Self> {
        let t = r.turned?;
        // every face beside one the ball is off may change already ([`stray_ok`])
        let strips: Vec<_> = (r.faces.iter().zip(r.feet).zip(r.off))
            .filter(|(_, off)| !off)
            .filter_map(|((f, foot), _)| Some((*f, Strip::of(&t, r.start, foot, zone)?)))
            .collect();
        (!strips.is_empty()).then(|| Self {
            body,
            r,
            strips,
            whole: t.whole,
            size: r.feet[0].length().max(r.feet[1].length()),
            zone,
            stop: cx.stop,
        })
    }

    /// Whether `f` is a wall of an opening the strip runs over ([`Self::wall`]), or the floor of one
    /// ([`Self::floor`]).
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: each use, each place read and each fin is charged first.
    fn owns(&self, f: FaceId, budget: &mut Budget) -> Result<bool, InsertError> {
        Ok(self.wall(f, budget)? || self.floor(f, budget)?)
    }

    fn pay(&self, budget: &mut Budget) -> Result<(), InsertError> {
        #[cfg(test)]
        crate::trace::sets_the_stop(self.stop, budget.used());
        self.stop.check()?;
        budget.charge(1)?;
        Ok(())
    }

    /// The face across `edge` from `f`; `None` for a seam, and where there are not two.
    fn across(
        &self,
        edge: scx_brep::Edge<'_>,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<FaceId>, InsertError> {
        let mut other = None;
        for g in edge.fins() {
            self.pay(budget)?;
            if g.face != f {
                other = Some(g.face);
            }
        }
        Ok(other)
    }

    /// Whether `f` stands at a sharp convex edge of a face of the round, and the edge comes into the strip
    /// between the rounded edge and the rail by more than the zone, between the rounded edge's own ends
    /// ([`Strip`]): `f` goes down from there into what the round takes. A boss's wall, at a concave edge,
    /// does not.
    ///
    /// Round an arc, the loop that holds the arc is not read: past the arc's ends it is the face's own
    /// outline, whose walls [`side_runs_past`] and the ends' cuts answer for, not an opening's. A whole
    /// circle has no ends, and its loop may hold an opening joined to it by the face's seam (as in
    /// [`openings`]).
    ///
    /// The edge is searched at [`Strip::STATIONS`] places and between the best of them. A place found in
    /// the strip shows that the edge enters it; an entry between the places that is not found leaves the
    /// refusal.
    fn wall(&self, f: FaceId, budget: &mut Budget) -> Result<bool, InsertError> {
        let Some(face) = self.body.face(f) else {
            return Ok(false);
        };
        for u in face.uses() {
            self.pay(budget)?;
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let Some(on) = self.across(edge, f, budget)? else {
                continue;
            };
            let Some((_, strip)) = self.strips.iter().find(|(g, _)| *g == on) else {
                continue;
            };
            if edge.id() != self.r.edge
                && (self.whole || !self.outline(on, edge.id(), budget)?)
                && strip.entered(curve, interval, self.zone, |b| self.pay(b), budget)?
                && self.bend(edge.id(), budget)? == Some(Bend::Convex)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether one loop of the round's face `on` holds both `e` and the rounded edge.
    fn outline(&self, on: FaceId, e: EdgeId, budget: &mut Budget) -> Result<bool, InsertError> {
        let Some(face) = self.body.face(on) else {
            return Ok(false);
        };
        for l in face.loops() {
            let mut held = [false; 2];
            for u in l.uses() {
                self.pay(budget)?;
                held[0] |= u.record().edge == e;
                held[1] |= u.record().edge == self.r.edge;
            }
            if held == [true; 2] {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `f` closes such an opening below: it meets a wall of it ([`Self::wall`]) at an edge whose
    /// whole loop is sharp and concave, and it does not bulge out of the material ([`Self::bulges`]). A
    /// round may take some of a shallow pocket's floor.
    ///
    /// What stands in the opening is told from the floor by that. A rib's sides and its top, and a step's,
    /// meet at convex edges in the loop they meet the wall at. A cone or a dome has concave edges only, and
    /// bulges. A post on the floor meets the floor alone, no wall.
    fn floor(&self, f: FaceId, budget: &mut Budget) -> Result<bool, InsertError> {
        let Some(face) = self.body.face(f) else {
            return Ok(false);
        };
        for l in face.loops() {
            let mut beside: Vec<(EdgeId, FaceId)> = Vec::new();
            let mut concave = true;
            for u in l.uses() {
                self.pay(budget)?;
                let edge = u.edge();
                // a seam or a pole is no edge of the face
                let (EdgeShape::Curve { .. }, Some(g)) =
                    (edge.shape(), self.across(edge, f, budget)?)
                else {
                    continue;
                };
                if self.bend(edge.id(), budget)? != Some(Bend::Concave) {
                    concave = false;
                    break;
                }
                beside.push((edge.id(), g));
            }
            if !concave {
                continue;
            }
            for (e, g) in beside {
                if !self.r.faces.contains(&g) && self.wall(g, budget)? {
                    return Ok(!self.bulges(f, e, budget)?);
                }
            }
        }
        Ok(false)
    }

    /// Whether `f`, read at the middle of its edge `e`, bulges out of the material: a post's cone and a
    /// dome do, a plane and a drilled hole's cone do not. A net is read as the surface it stands for. One
    /// that stands for none is taken to bulge.
    fn bulges(&self, f: FaceId, e: EdgeId, budget: &mut Budget) -> Result<bool, InsertError> {
        let Some(face) = self.body.face(f) else {
            return Ok(true);
        };
        let Some(acc) = Accuracy::new(self.body.resolution().approx()) else {
            return Ok(true);
        };
        // over all the face uses, but for the narrow strip a proof is drawn in by at a pole: a drilled
        // hole's cone has one
        let stands = if face.uv_box() == face.uv_cover() {
            crate::stand_in::stands_for(&face, acc, budget, self.stop)
        } else {
            crate::stand_in::stands_for_whole(&face, acc, budget, self.stop)
        };
        let stands = match stands {
            Ok(s) => s.value,
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(true),
        };
        let s = stands
            .as_ref()
            .map_or_else(|| face.surface(), scx_surface::StandIn::surface);
        let Some(EdgeShape::Curve { curve, interval }) =
            self.body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(true);
        };
        let (t, p) = (interval.mid(), curve.point(interval.mid()));
        // the way out of the surface's own centre or axis at `p`
        let from = match s {
            Surface::Plane(_) => return Ok(false),
            Surface::Sphere(b) => p - b.frame().origin(),
            Surface::Cylinder(c) => off_axis(c.frame(), p),
            Surface::Cone(c) => off_axis(c.frame(), p),
            _ => return Ok(true),
        };
        let Some(n) = face
            .uv_on_edge(e, t)
            .and_then(|uv| face.surface().normal(uv, [Approach::Above; 2]))
        else {
            return Ok(true);
        };
        let out = if face.shell(scx_brep::FaceSide::Front).region().is_solid() {
            -n.as_vec()
        } else {
            n.as_vec()
        };
        Ok(out.dot(from) >= 0.0)
    }

    fn bend(&self, e: EdgeId, budget: &mut Budget) -> Result<Option<Bend>, InsertError> {
        bend_read(self.body, e, self.size, budget, self.stop)
    }
}

/// The way to `p` from the nearest point of `f`'s z axis.
fn off_axis(f: &Frame, p: Point3) -> Vec3 {
    let (w, z) = (p - f.origin(), f.z().as_vec());
    w - z * w.dot(z)
}

/// The bend of the sharp edge `e` beside a round of `size`; `None` where it is smooth or not read.
fn bend_read(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Bend>, InsertError> {
    match crate::plan::character(body, e, size, budget, stop) {
        Ok(crate::plan::Character::Sharp(bend)) => Ok(Some(bend)),
        Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        Ok(crate::plan::Character::Smooth) | Err(_) => Ok(None),
    }
}

/// The strip of a face between a rounded circle and the round's rail on it, both about one axis: told by
/// the distance from the axis on a flat square to it, and by the height along it on a wall round it. The
/// face may turn back, a ring's top say, and hold the same heights again elsewhere: a place counts only
/// where its distance and its height both lie between the circle's and the rail's.
struct Strip {
    turn: Turned,
    /// The way from the axis to the rounded edge's start.
    from: Vec3,
    /// The face is a flat square to the axis.
    flat: bool,
    /// The rounded edge's place, and the rail's ([`Self::place`]).
    edge: (f64, f64),
    rail: (f64, f64),
}

impl Strip {
    /// The places along an edge read first.
    const STATIONS: u32 = 32;
    /// The halvings of the stretch round the best of them.
    const CLOSER: usize = 40;
    /// How many zones a place may be off the strip crosswise, along which nothing is told: an edge lies on
    /// its face only so closely.
    const ASIDE: f64 = 10.0;

    /// The strip from `start` on the edge to its foot; `None` where it is no wider than `zone`.
    fn of(t: &Turned, start: Point3, foot: Vec3, zone: f64) -> Option<Self> {
        let flat = foot.dot(t.axis).abs() <= zone;
        let strip = Self {
            turn: *t,
            from: start - t.centre,
            flat,
            edge: Self::place(t, flat, start),
            rail: Self::place(t, flat, start + foot),
        };
        ((strip.edge.0 - strip.rail.0).abs() > zone).then_some(strip)
    }

    /// `p`'s distance from the axis and its height along it over the centre, the one first that tells how
    /// deep in the strip a place is: the distance on a flat, else the height.
    fn place(t: &Turned, flat: bool, p: Point3) -> (f64, f64) {
        let w = p - t.centre;
        let up = w.dot(t.axis);
        let far = (w - t.axis * up).length();
        if flat { (far, up) } else { (up, far) }
    }

    /// Whether `p` lies between the half planes through the axis and the rounded edge's ends.
    fn beside(&self, p: Point3) -> bool {
        let (w, axis) = (p - self.turn.centre, self.turn.axis);
        let angle = fmath::atan2(axis.dot(self.from.cross(w)), self.from.dot(w));
        self.turn.whole || angle.rem_euclid(core::f64::consts::TAU) <= self.turn.sweep
    }

    /// How far `p` is past the rail towards the rounded edge; no number for a place past that edge, on
    /// another part of the face or past the edge's ends.
    fn deep(&self, p: Point3, zone: f64) -> f64 {
        let (along, aside) = Self::place(&self.turn, self.flat, p);
        let way = (self.edge.0 - self.rail.0).signum();
        let slack = Self::ASIDE * zone;
        let (lo, hi) = (
            self.edge.1.min(self.rail.1) - slack,
            self.edge.1.max(self.rail.1) + slack,
        );
        if (self.edge.0 - along) * way < -zone || aside < lo || aside > hi || !self.beside(p) {
            f64::NEG_INFINITY
        } else {
            (along - self.rail.0) * way
        }
    }

    /// Whether a place of `curve` is found in the strip, past the rail by more than `zone`. `pay` is asked
    /// before each place.
    fn entered(
        &self,
        curve: &Curve,
        over: &Extent1d,
        zone: f64,
        pay: impl Fn(&mut Budget) -> Result<(), InsertError>,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let mut deep = |t: f64| -> Result<f64, InsertError> {
            pay(budget)?;
            Ok(self.deep(curve.point(t), zone))
        };
        let step = over.length() / f64::from(Self::STATIONS);
        let mut best = (over.min(), f64::NEG_INFINITY);
        for k in 0..=Self::STATIONS {
            let t = (over.min() + step * f64::from(k)).min(over.max());
            let d = deep(t)?;
            if d > zone {
                return Ok(true);
            }
            if d > best.1 {
                best = (t, d);
            }
        }
        let (mut at, mut half) = (best, 0.5 * step);
        for _ in 0..Self::CLOSER {
            for t in [at.0 - half, at.0 + half] {
                let t = t.clamp(over.min(), over.max());
                let d = deep(t)?;
                if d > zone {
                    return Ok(true);
                }
                if d > at.1 {
                    at = (t, d);
                }
            }
            half *= 0.5;
        }
        Ok(false)
    }
}

/// The whole circle a round's rail runs on a flat of the unit `normal`.
struct Rail {
    centre: Point3,
    axis: Vec3,
    radius: Ivl,
    normal: Vec3<Ivl>,
}

/// Where a [`Rail`] touches a rim.
struct RimTouch {
    /// The rail's own point of the touch, from the rail's centre.
    at: Vec3<Ivl>,
    /// The rim's radius.
    radius: Ivl,
    /// The resolution, and what rounding adds to a gap of exactly that.
    band: f64,
}

impl Rail {
    /// How far a circle of radius `by` about `axis` stands off the flat's own.
    fn lean(&self, axis: Vec3, by: Ivl) -> Ivl {
        by * held(axis).cross(self.normal).norm_squared().sqrt()
    }

    /// Where the rail touches the rim `over` of `c`, from within or from outside, to within `zone`:
    /// the whole enclosed gap, the lean of either counted, and shown on the arc itself
    /// ([`arc_comes_to`]). All of it is read from the two centres' difference, so where the two
    /// lie in space, along their axes or across them, buys no allowance.
    fn touch(&self, c: &Circle, over: &Extent1d, zone: f64) -> Option<RimTouch> {
        let centre = c.frame().origin();
        let radius = Ivl::from(c.radius().mm());
        let apart = between(centre, self.centre);
        let d = apart.norm_squared().sqrt();
        // the few roundings of the distance and the radii in the gap
        let band = zone + 32.0 * f64::EPSILON * (d.hi + radius.hi + self.radius.hi);
        // round one centre the rail misses the rim or runs along it
        if d.lo <= band {
            return None;
        }
        let off = self.lean(Vec3::from(c.frame().z()), radius) + self.lean(self.axis, self.radius);
        let touches = |far: Ivl| {
            let gap = d - far;
            gap.lo - off.hi >= -band && gap.hi + off.hi <= band
        };
        // the way from the rim's centre to the touch: on from the rail's where the rim lies
        // within it, else back towards it
        let way = if touches(self.radius - radius) {
            centre - self.centre
        } else if touches(radius - self.radius) || touches(self.radius + radius) {
            self.centre - centre
        } else {
            return None;
        };
        let foot = way * (c.radius().mm() / way.length());
        if !arc_comes_to(c, over, foot, band) {
            return None;
        }
        let at = times((apart + held(foot)).unit()?, self.radius);
        Some(RimTouch { at, radius, band })
    }

    /// Whether the cylinder `w` stands square to the flat at the touch: its axis, its radius and
    /// the leans share the touch's one allowance.
    fn stands(&self, touch: &RimTouch, w: &scx_surface::Cylinder) -> bool {
        let axis = Vec3::from(w.frame().z());
        let from = between(self.centre, w.frame().origin()) + touch.at;
        let aside = from.cross(held(axis)).norm_squared().sqrt();
        let off = Ivl::from((aside - Ivl::from(w.radius().mm())).mag());
        let leans = self.lean(axis, touch.radius) + self.lean(self.axis, self.radius);
        (off + leans).hi <= touch.band
    }
}

/// Whether the arc `over` of `c` comes within `near` of the point `foot` from its centre: shown by
/// a parameter of the arc whose point is read again, from the centre too. A parameter far out is
/// rounded to its last digit, which may be a good part of the arc, so that an angle just past an
/// end can fall on it.
fn arc_comes_to(c: &Circle, over: &Extent1d, foot: Vec3, near: f64) -> bool {
    let (x, y) = (Vec3::from(c.frame().x()), Vec3::from(c.frame().y()));
    let (r, turned) = (c.radius().mm(), c.sense().sign());
    let angle = fmath::atan2(turned * foot.dot(y), foot.dot(x));
    let from_start = (angle - over.min()).rem_euclid(std::f64::consts::TAU);
    [over.min() + from_start, over.min(), over.max()]
        .into_iter()
        .filter(|t| over.min() <= *t && *t <= over.max())
        .any(|t| {
            let on = x * (r * fmath::cos(t)) + y * (turned * r * fmath::sin(t));
            (on - foot).length() <= near
        })
}

/// The faces [`changed_off`] names against `ok` and `also` together, all of them or with `first` the one it
/// finds first, in one reading of the edits: `pay` is asked for
/// a unit before each face allowed, each entry of the edit so far, each face of `body`, each face
/// one of those went to and each face the step changed, so that the caller's budget and stop end
/// it between any two.
///
/// # Errors
///
/// The first `pay` gives.
fn all_strayed<E>(
    body: &Brep,
    (at, so_far): (&Brep, Option<&Changes>),
    (ok, also): (&[FaceId], &BTreeSet<FaceId>),
    changes: &Changes,
    first: bool,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<FaceId>, E> {
    let mut allowed: BTreeSet<FaceId> = BTreeSet::new();
    for f in ok.iter().chain(also) {
        pay(1)?;
        allowed.insert(*f);
    }
    let index = match so_far {
        Some(c) => Some(c.faces.kept_index(&mut pay)?),
        None => None,
    };
    // the faces of `body` outside those that each face of the step's input came from
    let mut from: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for f in body.faces().map(scx_brep::Face::id) {
        pay(1)?;
        if allowed.contains(&f) {
            continue;
        }
        let Some(index) = &index else {
            from.insert(f, vec![f]);
            continue;
        };
        for n in index.of(f) {
            pay(1)?;
            if at.face(n).is_some() {
                from.entry(n).or_default().push(f);
            }
        }
    }
    let (mut out, mut seen) = (Vec::new(), BTreeSet::new());
    for g in touched(changes) {
        pay(1)?;
        for f in from.get(&g).into_iter().flatten() {
            if seen.insert(*f) {
                out.push(*f);
            }
            if first {
                return Ok(out);
            }
        }
    }
    Ok(out)
}

/// The radius of `r` where it is a circle of constant size on its two planes along a line
/// (no law, no wall, not turned): the round [`crate::room::opened`] reads in closed form.
fn constant_circle(r: &Round) -> Option<f64> {
    match (r.circle, &r.taper, r.walls, r.turned) {
        (Some((_, radius)), None, [None, None], None) => Some(radius),
        _ => None,
    }
}

/// Whether two edges, each used in its sense, are one circle run once round the same way,
/// started anywhere. A turn is told to an angle of 1e-9: the ends of an interval are rounded,
/// so a seam at 6.7e-16 leaves it a last digit short of `TAU`.
fn turned_start(old: (&EdgeShape, Sense), new: (&EdgeShape, Sense)) -> bool {
    let circle = |(shape, sense): (&EdgeShape, Sense)| {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = shape
        else {
            return None;
        };
        let sweep = interval.max() - interval.min();
        ((sweep - std::f64::consts::TAU).abs() <= 1e-9).then(|| {
            (
                c.frame().origin(),
                c.radius(),
                c.frame().z().as_vec() * (c.sense().sign() * sense.sign()),
            )
        })
    };
    circle(old).is_some_and(|c| circle(new) == Some(c))
}

/// A face of `body` a run-on region (one cut past an end face `pasts`, [`line_cap`]) changed
/// that is none of: the edge's faces, a face at one of the edge's ends, the end face run
/// through, or a face across one of its edges, nor a face a rail of `r`'s chain leaves onto
/// (the crease it is cut at, as [`stray_ok`] allows) or one across that face's edges (the
/// rest of the crease the region cuts along the edge), nor a face the round is wider than
/// (an [`Overflow::Off`] of its chain) or one across that face's edges (row `PF2007`). The
/// run-on carries the round on through the end face to the creases beyond it, the pin's
/// crease trim; a face farther off is another feature the prism reached, which the trim does
/// not take. A region run off a face across its cliff may also change the faces that follow on the
/// part's outline ([`narrow_run`], row `PF13048`): its caller reads this check's parts itself. Read
/// on the step's input `step` as [`stray_ok`]; the face named is `body`'s.
///
/// The faces `also` and `stops` may change too. Where there are `stops`, the faces a rail stopped at past
/// the end ([`stopped_at`]), the region's own there and those are put to `crossed` ([`opened`]).
///
/// # Errors
///
/// `pay`'s, as [`past_ok_of`] asks it.
fn ran_past<E>(
    body: &Brep,
    step: (&Brep, Option<&Changes>),
    plan: &Plan,
    (r, pasts): (&Round, &[Option<FaceId>; 2]),
    changes: &Changes,
    (also, stops, crossed): (&[FaceId], &[FaceId], &mut BTreeSet<FaceId>),
    pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<FaceId>, E> {
    let ends = (r.chain, r.faces, r.ends);
    let Some(mut ok) = past_ok_of(body, plan, ends, pasts, pay)? else {
        return Ok(None);
    };
    if !stops.is_empty() {
        crossed.extend(ok.iter().chain(stops));
    }
    ok.extend(also);
    ok.extend(stops);
    Ok(changed_off(body, step, &ok, changes))
}

/// The faces across the edges a rail of the blend of `edge` stopped at past one of the ends `pasts` (each the end's face
/// and vertex), past the far end of its side edge there ([`crate::runout::overflows_real_edge`], row
/// `PF14120`): a groove's back wall, where the strip between the blended edge and the groove is narrower
/// than the blend and the edge ends before the groove does. The region run on past that end cuts them
/// as it does a face a rail leaves onto before the end ([`past_ok`]). The plan names no leave there, the
/// rail having left past the vertex.
///
/// # Errors
///
/// A spent budget or a stop: what [`crate::end_fits::pay_sides`] asks at each end, a unit for each span of
/// the run and for each edge of a face a rail stopped on, before it is read, and
/// [`crate::foot::near_edge`]'s.
fn stopped_at(
    body: &Brep,
    plan: &Plan,
    edge: EdgeId,
    pasts: &[Option<(FaceId, VertexId)>; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, InsertError> {
    let mut across = Vec::new();
    for &(g, v) in pasts.iter().flatten() {
        crate::end_fits::pay_sides(body, plan, (v, edge, g), budget, stop)?;
        for k in 0..2 {
            if !crate::runout::overflows_real_edge(body, plan, v, edge, k, g) {
                continue;
            }
            // (the run that was judged: looked up by its edge, no chain searched)
            let (Some((run, _)), Some(end)) = (
                crate::runout::run_of(plan, edge),
                crate::runout::end_at(body, edge, v),
            ) else {
                continue;
            };
            let stopped = run.ends().get(k).and_then(|ends| ends.get(end)).copied();
            let Some(crate::TraceEnd::Boundary { bracket: [_, t] }) = stopped else {
                continue;
            };
            let (Some(support), Some(&on)) = (run.blend().supports().get(k), run.faces().get(k))
            else {
                continue;
            };
            let at = support.surface().point(support.rail().point(t));
            let reach = run.one_point_paid(tol, budget, stop)?;
            for u in body.face(on).into_iter().flat_map(scx_brep::Face::uses) {
                pay(budget, stop, 1)?;
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    continue;
                };
                if near_edge(curve, *interval, at, reach, budget, stop)? == Some(true) {
                    across.extend(u.edge().fins().map(|x| x.face).filter(|f| *f != on));
                }
            }
        }
    }
    Ok(across)
}

/// The piece past an end of the straight round `r` that nobody picked and its region took too, and
/// the end's face: `r`'s region was run on through that end (`pasts`, each the end's face and
/// vertex), and the step `done` did not leave the piece as it was. `step` as [`ran_past`]'s; lengths
/// within `tol` are none.
///
/// Such a piece is a straight edge of `body` on the picked one's line. It lies on the edge's own
/// faces, or on ones across the opening's wall, which [`ran_past`] lets the region change.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each pick, and [`unpicked_past`]'s.
#[allow(clippy::too_many_arguments)]
fn ran_into(
    body: &Brep,
    (at, so_far): (&Brep, Option<&Changes>),
    r: &Round,
    asks: &[BlendAsk],
    (pasts, tol): (&[Option<(FaceId, VertexId)>; 2], f64),
    done: &Done<NoItems>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, FaceId)>, InsertError> {
    if r.turned.is_some() {
        return Ok(None);
    }
    let mut ends = Vec::new();
    for &(wall, v) in pasts.iter().flatten() {
        // out of the round
        let (d, _, _) = at_end(r, v);
        if let (Some(v), Some(d)) = (body.vertex(v), unit(d)) {
            ends.push((v.point(), -d, wall));
        }
    }
    let mut pay = || {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)
    };
    let mut picked = BTreeSet::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        pay()?;
        picked.insert(e);
    }
    let before = so_far.map(|c| &c.edges);
    unpicked_past(body, (at, before, &done.body), &picked, &ends, tol, pay)
}

/// The first straight edge of `body` past one of `ends` on its line, not of `picked`, that the step
/// from `at` to `after` did not leave as it was, and that end's wall. An end is its point, the way out of
/// the round and its wall; `before` is what the steps up to `at` did to the edges of `body`.
///
/// # Errors
///
/// `pay`'s, which is asked for each edge slot of `body`, empty ones too, before it is looked up; for a
/// curve's ends and each of its poles, a line's none; for each entry of `before`, read once and only where
/// such an edge is found; and for each edge that came of it.
fn unpicked_past(
    body: &Brep,
    (at, before, after): (&Brep, Option<&EntityChanges<EdgeId>>, &Brep),
    picked: &BTreeSet<EdgeId>,
    ends: &[(Point3, Vec3, FaceId)],
    tol: f64,
    mut pay: impl FnMut() -> Result<(), InsertError>,
) -> Result<Option<(EdgeId, FaceId)>, InsertError> {
    let stands = |b: &Brep, e: EdgeId| b.edge(e).map(|x| [x.start().point(), x.end().point()]);
    let mut index = None;
    for slot in 0..body.edge_slots() {
        pay()?;
        let Some(x) = body.edge(EdgeId::from_raw(slot as u32)) else {
            continue;
        };
        if picked.contains(&x.id()) {
            continue;
        }
        let (a, b) = (x.start().point(), x.end().point());
        let past = |(from, out, _): &&(Point3, Vec3, FaceId)| {
            [a - *from, b - *from]
                .iter()
                .all(|w| w.dot(*out) > tol && w.cross(*out).length() <= tol)
        };
        let Some(&(_, _, wall)) = ends.iter().find(past) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            continue;
        };
        if curve.line_within_paid(*interval, tol, &mut pay)?.is_none() {
            continue;
        }
        let Some(before) = before else {
            if stands(at, x.id()) != stands(after, x.id()) {
                return Ok(Some((x.id(), wall)));
            }
            continue;
        };
        let index = match &mut index {
            Some(index) => index,
            none => none.insert(before.kept_index(|_| pay())?),
        };
        let mut left = false;
        for now in index.of(x.id()) {
            pay()?;
            left = stands(at, now) == stands(after, now);
            if !left {
                break;
            }
        }
        if !left {
            return Ok(Some((x.id(), wall)));
        }
    }
    Ok(None)
}

/// The faces of `body` [`ran_past`] lets `r`'s region change; `None` where nothing is run
/// past (`pasts` empty: no check).
fn past_ok(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    pasts: &[Option<FaceId>; 2],
) -> Option<Vec<FaceId>> {
    let read = past_ok_of(body, plan, (r.chain, r.faces, r.ends), pasts, |_| {
        Ok::<_, core::convert::Infallible>(())
    });
    match read {
        Ok(ok) => ok,
        Err(never) => match never {},
    }
}

/// [`past_ok`] of the blend of `chain` on `faces`, its edge's ends `ends`.
///
/// # Errors
///
/// `pay`'s, which is asked for each edge at the ends, each overflow of the plan and each edge round a
/// face listed, before it is read.
fn past_ok_of<E>(
    body: &Brep,
    plan: &Plan,
    (chain, faces, ends): (usize, [FaceId; 2], [VertexId; 2]),
    pasts: &[Option<FaceId>; 2],
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<Vec<FaceId>>, E> {
    if pasts.iter().all(Option::is_none) {
        return Ok(None);
    }
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let mut ok: Vec<FaceId> = faces.to_vec();
    for v in ends {
        if let Some(x) = body.vertex(v) {
            for e in x.edges() {
                pay(1)?;
                ok.extend(faces_of(e.id()));
            }
        }
    }
    pay(2 * plan.overflows().len())?;
    let onto = plan.overflows().iter().filter_map(|o| match o {
        Overflow::Leaves {
            chain: c, leave, ..
        } if *c == chain => Some(leave.onto),
        _ => None,
    });
    // a face the chain's round is wider than (an `Off`): the region runs on across its edges
    // to the creases beyond, as along the edge (row `PF2007`: a front top round over a
    // groove behind the front, run on through the plate's corner cylinders)
    // perf: those cases cost 1.1x to 3.5x the pin's op, all in the region's Boolean, SD196
    let off = plan.overflows().iter().filter_map(|o| match o {
        Overflow::Off { chain: c, face, .. } if *c == chain => Some(*face),
        _ => None,
    });
    for g in pasts.iter().flatten().copied().chain(onto).chain(off) {
        ok.push(g);
        if let Some(face) = body.face(g) {
            for u in face.uses() {
                pay(1)?;
                ok.extend(faces_of(u.record().edge));
            }
        }
    }
    Ok(Some(ok))
}

/// Whether the region of `chain`'s blend of `edge`, run on past the ends `over` (each with the first
/// of its faces and where the region may stand there), changed a face farther off ([`ran_past`]'s
/// reading; at the end `through` the faces its rails stopped at are none, [`stopped_at`]) in the step `done` from `at`, or one not proved clear of its section
/// ([`over_ends::Reach::strayed`]).
///
/// # Errors
///
/// [`InsertError::RunsIntoUnpicked`] where it took a piece past an end that nobody picked
/// ([`unpicked_past`]); a spent budget or a stop.
#[allow(clippy::too_many_arguments)]
pub(crate) fn strays_past(
    body: &Brep,
    (at, so_far): (&Brep, Option<&Changes>),
    (plan, chain, asks): (&Plan, usize, &[BlendAsk]),
    (edge, over, through): (EdgeId, &[(FaceId, over_ends::Reach)], Option<VertexId>),
    done: &Done<NoItems>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(true);
    };
    let mut fins = e.fins();
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(true);
    };
    let own = [a.face, b.face];
    let ends = e.ends();
    let pasts = ends.map(|v| over.iter().find(|(_, r)| r.vertex == v).map(|(f, _)| *f));
    let mut ok = past_ok_of(body, plan, (chain, own, ends), &pasts, |n| {
        pay(budget, stop, n)
    })?
    .unwrap_or_default();
    if let Some((face, _)) = over.iter().find(|(_, reach)| Some(reach.vertex) == through) {
        let pasts = [through.map(|v| (*face, v)), None];
        ok.extend(stopped_at(body, plan, edge, &pasts, tol, budget, stop)?);
    }
    let cut = without_rewritten(at, &done.body, &done.changes, &mut || pay(budget, stop, 1))?;
    let came = over_ends::CameFrom::read(body, so_far, budget, stop)?;
    if (came.changed_off(body, &ok, &cut, budget, stop)?).is_some()
        || used_up((at, so_far), done, &own, |n| pay(budget, stop, n))?
    {
        return Ok(true);
    }
    let known = over_ends::known(body, plan, (chain, edge), (own, ends), budget, stop)?;
    for (_, reach) in over {
        if (reach.strayed(body, &came, &known, &cut, budget, stop)?).is_some() {
            return Ok(true);
        }
    }
    let points = [e.start().point(), e.end().point()];
    let ways = [points[0] - points[1], points[1] - points[0]];
    let mut ends = Vec::new();
    for ((past, at), way) in pasts.into_iter().zip(points).zip(ways) {
        if let (Some(face), Some(out)) = (past, unit(way)) {
            ends.push((at, out, face));
        }
    }
    let mut picked = BTreeSet::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        pay(budget, stop, 1)?;
        picked.insert(e);
    }
    let before = so_far.map(|c| &c.edges);
    let paid = || pay(budget, stop, 1);
    match unpicked_past(body, (at, before, &done.body), &picked, &ends, tol, paid)? {
        Some((unpicked, wall)) => Err(InsertError::RunsIntoUnpicked {
            edge,
            unpicked,
            wall,
        }),
        None => Ok(false),
    }
}

/// Whether the step `done` from `step` left nothing of one of `faces`, faces of the body the steps
/// began with, of which something was there before it.
///
/// # Errors
///
/// `pay`'s, which is asked before each look at the changes for as many faces as they name.
fn used_up(
    step: (&Brep, Option<&Changes>),
    done: &Done<NoItems>,
    faces: &[FaceId],
    mut pay: impl FnMut(usize) -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    let named = |c: &Changes| {
        let f = &c.faces;
        1 + f.removed.len() + f.merged.len() + f.split.len() + f.created.len()
    };
    for f in faces {
        pay(step.1.map_or(1, named))?;
        let before = now_in(step, *f);
        let mut left = before.is_empty();
        for p in before {
            pay(named(&done.changes))?;
            left |= !now_in((&done.body, Some(&done.changes)), p).is_empty();
        }
        if !left {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The first face a step changed (`changes`: replaced, split or removed) that came from a
/// face of `body` outside `ok` (faces of `body`), named by that face of `body`: [`stray_ok`]'s
/// and [`ran_past`]'s reading. `changes` is the step's edit of its input `at`, and `so_far`
/// the edit from `body` to `at` (`None`: `at` is `body`). After earlier steps (the crease's
/// earlier rounds, its flattened faces) a face of `body` may stand in `at` as pieces or new
/// faces with new ids: each is read as the face it came from (row PF5598, the lineage
/// [`crate::room::opened`] reads). A face of `at` that came from several faces of `body` (a
/// merge, a new face of several origins) is read as all of them: one outside `ok` names it,
/// though the change may lie on an allowed one's part, since the edit does not say which part
/// it changed (review 1218zz72: one allowed origin let a cut wholly on a forbidden one pass). A
/// face with no face of `body` behind it (an earlier round's own faces, made by its region) is
/// none of these checks' business, as before.
fn changed_off(
    body: &Brep,
    step: (&Brep, Option<&Changes>),
    ok: &[FaceId],
    changes: &Changes,
) -> Option<FaceId> {
    let Some(so_far) = step.1 else {
        return touched(changes).find(|g| !ok.contains(g) && body.face(*g).is_some());
    };
    let ok_now: BTreeSet<FaceId> = ok.iter().flat_map(|f| now_in(step, *f)).collect();
    // a face of `at` some allowed face went to stands for it alone unless it may have come
    // from several faces of `body`
    let shared = |g: FaceId| {
        so_far.faces.merged.iter().any(|m| m.survivor == g) || so_far.faces.origins(g).is_some()
    };
    // the faces of `body` each face of `at` came from, in `body`'s order: built once, when
    // a changed face is not plainly an allowed one's
    let mut from: Option<BTreeMap<FaceId, Vec<FaceId>>> = None;
    for g in touched(changes) {
        if ok_now.contains(&g) && !shared(g) {
            continue;
        }
        let from = from.get_or_insert_with(|| {
            let mut m: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
            for f in body.faces().map(scx_brep::Face::id) {
                for n in now_in(step, f) {
                    m.entry(n).or_default().push(f);
                }
            }
            m
        });
        if let Some(f) = from
            .get(&g)
            .and_then(|fs| fs.iter().copied().find(|f| !ok.contains(f)))
        {
            return Some(f);
        }
    }
    None
}

/// Removing a seam on a sphere can join arcs on a distant plane.
/// The cut did not reach that plane if its whole boundary is the same:
/// each changed edge must cover precisely the consecutive parameter
/// intervals it replaces on the very same circle, in traversal order.
/// No allowance for a gap, a change of side or a different arc. An arc that runs on over the
/// circle's own start is counted on from there by a whole turn, exactly (#649: the disc's seam, where
/// its circle starts, goes with its wall).
/// `charge` pays for each loop and each edge before it is read.
fn joined_arcs(
    at: &Brep,
    out: &Brep,
    id: FaceId,
    charge: &mut dyn FnMut() -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    charge()?;
    let (Some(a), Some(b)) = (at.face(id), out.face(id)) else {
        return Ok(false);
    };
    if !matches!(a.surface(), Surface::Plane(_))
        || a.surface() != b.surface()
        || a.record().sides != b.record().sides
        || a.loops().len() != b.loops().len()
    {
        return Ok(false);
    }
    let mut fewer = false;
    for (old, new) in a.loops().zip(b.loops()) {
        charge()?;
        fewer |= old.len() > new.len();
    }
    if !fewer {
        return Ok(false);
    }
    for (old, new) in a.loops().zip(b.loops()) {
        let mut pieces = old.uses();
        for now in new.uses() {
            charge()?;
            let Some(first) = pieces.next() else {
                return Ok(false);
            };
            if first.start().id() != now.start().id()
                || first.start().point() != now.start().point()
            {
                return Ok(false);
            }
            if first.sense() == now.sense()
                && first.edge().id() == now.edge().id()
                && first.edge().shape() == now.edge().shape()
                && first.end().id() == now.end().id()
            {
                continue;
            }
            let EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            } = now.edge().shape()
            else {
                return Ok(false);
            };
            let span = |i: &Extent1d| match now.sense() {
                Sense::Forward => (i.min(), i.max()),
                Sense::Reversed => (i.max(), i.min()),
            };
            let (mut from, to) = span(interval);
            let mut retained = false;
            let mut piece = first;
            loop {
                let EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval: part,
                } = piece.edge().shape()
                else {
                    return Ok(false);
                };
                let (start, end) = span(part);
                let turn = [0.0, std::f64::consts::TAU, -std::f64::consts::TAU];
                let turn = turn.into_iter().find(|t| start + t == from);
                let Some(turn) = turn.filter(|_| piece.sense() == now.sense() && c == circle)
                else {
                    return Ok(false);
                };
                let end = end + turn;
                retained |= piece.edge().id() == now.edge().id();
                if end == to {
                    if !retained || piece.end().id() != now.end().id() {
                        return Ok(false);
                    }
                    break;
                }
                from = end;
                charge()?;
                let Some(next) = pieces.next() else {
                    return Ok(false);
                };
                piece = next;
            }
        }
        if pieces.next().is_some() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `changes`, a Boolean's edit from `at` to `out`, less the net faces it wrote as the plane,
/// cone or ball each is (geometry promotion, row `PF6194`) and did not cut: the Boolean writes
/// every net of its result so, however far from the region, and the face keeps its edges, each
/// as it was; and less the faces whose whole circles only start at another point
/// ([`turned_start`]; rows `PF9205`, `PF9554`: the region takes the vertex at a hole's mouth, the
/// wall's seam moves round, and the floor's circle starts under the new one). For the checks of what a
/// region reached ([`changed_off`], [`changed_on`]; row PF6508).
///
/// perf: a pass over the edges of the faces replaced, on each region's Boolean; `charge` is asked
/// before each is read ([`joined_arcs`], [`same_edges`]).
pub(crate) fn without_rewritten<'c>(
    at: &Brep,
    out: &Brep,
    changes: &'c Changes,
    charge: &mut dyn FnMut() -> Result<(), InsertError>,
) -> Result<Cow<'c, Changes>, InsertError> {
    let mut rewritten = BTreeSet::new();
    for (f, _) in &changes.faces.replaced {
        if joined_arcs(at, out, *f, charge)? || same_edges(at, out, *f, charge)? {
            rewritten.insert(*f);
        }
    }
    if rewritten.is_empty() {
        return Ok(Cow::Borrowed(changes));
    }
    let mut cut = changes.clone();
    cut.faces.replaced.retain(|(f, _)| !rewritten.contains(f));
    Ok(Cow::Owned(cut))
}

/// Whether face `f` is in `out` on the surface it has in `at`, or on another where that was a net,
/// with each edge as it was, or a whole circle started at another point ([`turned_start`]).
/// `charge` pays for each loop, and for the edges of both sides at each place on it, before they
/// are read.
fn same_edges(
    at: &Brep,
    out: &Brep,
    f: FaceId,
    charge: &mut dyn FnMut() -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    let (Some(a), Some(b)) = (at.face(f), out.face(f)) else {
        return Ok(false);
    };
    let net = |s: &Surface| matches!(s, Surface::Nurbs(_));
    if !(net(a.surface()) && !net(b.surface()) || a.surface() == b.surface())
        || a.record().loops.len() != b.record().loops.len()
    {
        return Ok(false);
    }
    let round = |x: &scx_brep::Edge<'_>| x.ends()[0] == x.ends()[1];
    for (was, now) in a.record().loops.iter().zip(&b.record().loops) {
        charge()?;
        if was.uses.len() != now.uses.len() {
            return Ok(false);
        }
        for (u, v) in was.uses.iter().zip(&now.uses) {
            charge()?;
            let (Some(x), Some(y)) = (at.edge(u.edge), out.edge(v.edge)) else {
                return Ok(false);
            };
            if u.edge != v.edge
                || !(u.sense == v.sense && x.shape() == y.shape()
                    || round(&x)
                        && round(&y)
                        && turned_start((x.shape(), u.sense), (y.shape(), v.sense)))
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether a step (`changes`, an edit of its input `at`) changed face `g` of `body`, or any
/// piece or new face of `at` it went to through the steps so far (`so_far`; `None`: `at` is
/// `body`): the `besides_of` reading in [`take`] (row PF5610, the lineage of [`changed_off`]).
/// A changed face `g` merged into, or that a new face of several origins names, counts as `g`
/// changed, as [`changed_off`] reads a face of several origins: the edit does not say which
/// part changed.
fn changed_on(step: (&Brep, Option<&Changes>), g: FaceId, changes: &Changes) -> bool {
    let now = now_in(step, g);
    touched(changes).any(|id| now.contains(&id))
}

/// What face `f` of `body` went to in a step's input `at`, through `so_far` (the edit from
/// `body` to `at`; `None`: `at` is `body`): its pieces, the face it merged into and the new
/// faces naming it as origin, and the survivors whose `taken` names it (a piece of `f` made
/// within `so_far` and merged on into a survivor, `f`'s own id gone: review 1218zz82), those
/// live in `at`, each once (row PF5598): [`scx_brep::EntityChanges::kept`], the lineage the
/// room check reads too (row PF5617).
fn now_in((at, so_far): (&Brep, Option<&Changes>), f: FaceId) -> Vec<FaceId> {
    let Some(c) = so_far else {
        return if at.face(f).is_some() {
            vec![f]
        } else {
            Vec::new()
        };
    };
    let mut out = c.faces.kept(f);
    out.retain(|g| at.face(*g).is_some());
    out
}

/// [`convex_edges_at`] of the edges at `v` but the sides `r`'s rails run past the far ends of
/// ([`side_runs_past`]), where there is one: the wall's plane keeps the region off the part
/// behind each of these, and says nothing of another edge at `v`.
fn convex_but_sides(
    body: &Brep,
    v: VertexId,
    r: &Round,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let sides: Vec<EdgeId> = side_runs_past(body, r, Some(v))
        .iter()
        .map(|x| x.side)
        .collect();
    Ok(!sides.is_empty() && convex_edges_at(body, v, r, &sides, budget, cx)?)
}

/// Whether every edge at `v` other than `rounded` and `but` is convex, or smooth with neither face
/// bending out past the other's tangent plane ([`bulges_not`]): the body lies behind the end
/// face there either way (row `PF1854`, #10843: a plate's side wall running on smoothly into
/// its corner's cylinder, the cylinder the end face of a round of the side's top edge).
fn convex_edges_at(
    body: &Brep,
    v: VertexId,
    r: &Round,
    but: &[EdgeId],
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
    for e in es.into_iter().filter(|e| *e != r.edge && !but.contains(e)) {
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
    bulges_not_at(body, e, interval.mid(), size, budget, cx)
}

/// [`bulges_not`] at the edge's parameter `t`.
fn bulges_not_at(
    body: &Brep,
    e: EdgeId,
    t: f64,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let rd = match read(body, e, t, budget, cx.stop) {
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
    let off = [0, 1].map(|k| off_face(body, plan, r, k));
    other_side_off(body, r, off, ask, budget, cx)
}

/// [`turned_off`] with the sides the plan names, `off`, read already: where it names one of the two,
/// whether the round is off the other as well, read on its own face.
fn other_side_off(
    body: &Brep,
    r: &Round,
    mut off: [bool; 2],
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[bool; 2], InsertError> {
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

/// A floor a turned chamfer or round stops on (rows `PF7856`, `PF8766`): a concave circle about the axis of the
/// picked edge's own, the far side of a face shorter than the chamfer reaches (the foot of a low
/// boss, of a shallow counterbore's wall). [`coaxial_floor`] reads it; the judgement of a wall's
/// foot under [`crate::WallFoot::Stop`] names it, and the section is cut there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Floor {
    /// The picked edge.
    pub(crate) edge: EdgeId,
    /// Its short face.
    pub(crate) face: FaceId,
    /// The face's far circle, where the floor starts.
    pub(crate) foot: EdgeId,
}

/// A floor read by [`coaxial_floor`] in the half plane through the picked edge's start. Its
/// lengths are upper bounds, enclosed from the stored frame: a cone whose origin stands 2^40
/// from the foot rounds the foot's height there by more than the tolerance.
pub(crate) struct ReadFloor {
    /// The foot there, from the edge's start.
    far: Vec3,
    /// The unit outward normal there of the floor moved onto the edge's axis
    /// ([`ReadFloor::about`]), enclosed: square to its generator in the half plane, which is the
    /// section's line.
    n: Vec3<Ivl>,
    /// How far the foot stands off the floor's own surface.
    gap: f64,
    /// How far the floor's axis stands off the edge's.
    shift: f64,
    /// How far a place moves, over its distance from the point the floor leans about, when the
    /// floor's axis is turned onto the edge's.
    lean: f64,
    /// The edge's start, from that point.
    from: Vec3<Ivl>,
}

/// `v` as an enclosure of itself.
fn held(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `a - b`, enclosed.
fn between(a: Point3, b: Point3) -> Vec3<Ivl> {
    held(a.to_vec()) - held(b.to_vec())
}

/// `v` times `by`, enclosed.
fn times(v: Vec3<Ivl>, by: Ivl) -> Vec3<Ivl> {
    v.map(|x| x * by)
}

/// The direction of `w`'s part square to the unit `axis`, enclosed. By two products, not by taking
/// the part along the axis away: that would leave the rounding of a tall `w` in it.
fn out_from(axis: Vec3<Ivl>, w: Vec3<Ivl>) -> Option<Vec3<Ivl>> {
    axis.cross(w.cross(axis)).unit()
}

/// An upper bound on how far a frame's three stored directions, as they are used, move a unit
/// vector from where a square frame near it does: the size of `M^T M - 1`, `M` their matrix.
fn out_of_square(frame: &Frame) -> f64 {
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|d| held(d.as_vec()));
    let off = |d: Vec3<Ivl>| d.norm_squared() - Ivl::from(1.0);
    let two = Ivl::from(2.0);
    [
        off(x),
        off(y),
        off(z),
        two * x.dot(y),
        two * y.dot(z),
        two * z.dot(x),
    ]
    .into_iter()
    .fold(Ivl::from(0.0), |sum, e| sum + Ivl::from(e.mag()))
    .hi
}

impl ReadFloor {
    /// The floor `surface` about the edge's circle `(centre, axis, start)`, at the foot `far` from
    /// `start` in that half plane, `outward` the floor's own normal there. `None` for a surface
    /// that is no plane, cylinder or cone, or one that does not lie along the axis.
    ///
    /// The section's line is the generator of the floor's surface moved rigidly onto the edge's
    /// axis, never the floor's own normal at the foot: beside its axis a cone's normal turns out of
    /// the half plane, by the offset over the foot's radius, and the line square to it there
    /// leans off every generator, however parallel the axes are.
    fn about(
        surface: &Surface,
        (centre, axis, start): (Point3, Vec3, Point3),
        far: Vec3,
        outward: Vec3,
    ) -> Option<Self> {
        let about = held(axis).unit()?;
        let w = between(start, centre);
        let x0 = out_from(about, w)?;
        let foot = |o: Point3| between(start, o) + held(far);
        let off_axis = |o: Point3| between(o, centre).cross(about).norm().hi;
        // how far the foot is out from the line through `o` along the unit `z`, and along it
        let radial = |o: Point3, z: Vec3<Ivl>| {
            let d = foot(o);
            (d.cross(z).norm(), d.dot(z))
        };
        // an axis's direction, and how far its frame's stored directions move the surface about it
        let axis_of = |f: &Frame| Some((held(f.z().as_vec()).unit()?, out_of_square(f)));
        // the floor's axis, the point it leans about, how far that stands off the edge's axis,
        // how far the foot is off the floor, and the normal of the floor about the edge's axis
        let ((z, skew), o, shift, gap, n) = match surface {
            Surface::Plane(p) => {
                // its points are its origin and its stored x and y alone: far from the origin the
                // stored z is not square to them, and the plane has no other skew
                let [x, y] = [p.frame().x(), p.frame().y()].map(|d| held(d.as_vec()));
                let (z, o) = (x.cross(y).unit()?, p.frame().origin());
                // a plane turns about where it meets the axis, here to rounding
                let along = between(o, centre).dot(z).mid() / held(axis).dot(z).mid();
                let on = centre + axis * along;
                let off = between(on, o).dot(z).mag();
                ((z, 0.0), on, off, foot(o).dot(z).mag(), about)
            }
            Surface::Cylinder(c) => {
                let o = c.frame().origin();
                let (across, _) = radial(o, held(c.frame().z().as_vec()).unit()?);
                let gap = (across - Ivl::from(c.radius().mm())).mag();
                (axis_of(c.frame())?, o, off_axis(o), gap, x0)
            }
            Surface::Cone(c) => {
                let (z, o) = (held(c.frame().z().as_vec()).unit()?, c.frame().origin());
                let (across, v) = radial(o, z);
                let there = Ivl::from(c.radius().mm()) + Ivl::from(c.slope()) * v;
                // the nappe the foot is on, and how fast its radius grows along the edge's axis
                let nappe = match there {
                    Ivl { lo, .. } if lo > 0.0 => 1.0,
                    Ivl { hi, .. } if hi < 0.0 => -1.0,
                    _ => return None,
                };
                let along = c.frame().z().dot(axis).signum();
                let grows = Ivl::from(c.slope() * along * nappe);
                let n = (x0 - times(about, grows)).unit()?;
                let gap = (across - there * Ivl::from(nappe)).mag();
                (axis_of(c.frame())?, o, off_axis(o), gap, n)
            }
            _ => return None,
        };
        let sine = z.cross(about).norm().hi;
        let faces = n.dot(held(outward));
        // a turn moves a place by its chord, twice the sine of half the angle: at most twice the
        // angle's own sine, being acute. The stored directions move it by `skew` more, their
        // axis turned by at most twice that and the surface about it by as much again.
        let lean = (Ivl::from(2.0 * sine) + Ivl::from(4.0) * Ivl::from(skew)).hi;
        (sine <= DIR_TOL && faces.mig() > 0.0).then_some(Self {
            far,
            n: if faces.hi < 0.0 { n.map(|x| -x) } else { n },
            gap,
            shift,
            lean,
            from: between(start, o),
        })
    }

    /// The most the floor stands, anywhere about the axis, from what the section's straight line
    /// out of the foot along `S`'s generator to `to` (from the edge's start) sweeps.
    ///
    /// `S` is the floor's surface moved rigidly onto the edge's axis, by `shift` and a turn
    /// about a point: a place `x` from that point by at most `shift + lean |x|`. So the
    /// foot, `gap` off the floor, is within `gap + shift + lean |x|` of `S`, and the line, along
    /// `S`'s own generator, keeps that distance from it over its whole length. The floor is off
    /// `S` by the same bound once more, at the farther of the line's ends.
    fn strays(&self, to: Vec3) -> f64 {
        let reach = |v: Vec3| (self.from + held(v)).norm().hi;
        let (gap, shift) = (Ivl::from(self.gap), Ivl::from(self.shift));
        let two = Ivl::from(2.0);
        // a place turned about the edge's axis, and its own on `S`, stand this much farther
        let far = Ivl::from(reach(self.far).max(reach(to))) + two * shift + gap;
        (gap + two * (shift + Ivl::from(self.lean) * far)).hi
    }

    /// Where the chord from `fa` to `fb` (from the edge's start) meets the section's line, as its
    /// share of the chord and its place. `None` where it does not surely cross the line, or the
    /// floor itself may meet the chord farther than `tol` from there: the floor keeps within
    /// [`Self::strays`] of the line, and the place found stands off the line by what its own
    /// residual reads, so the chord meets the floor within the two over the sine between them.
    fn meets(&self, [fa, fb]: [Vec3; 2], tol: f64) -> Option<(f64, Vec3)> {
        let off = |p: Vec3| (held(p) - held(self.far)).dot(self.n);
        let (a, b) = (off(fa), off(fb));
        if !((a.lo > 0.0 && b.hi < 0.0) || (a.hi < 0.0 && b.lo > 0.0)) {
            return None;
        }
        let s = a.mid() / (a.mid() - b.mid());
        let to = fa + (fb - fa) * s;
        let chord = held(fb) - held(fa);
        let sine = chord.unit()?.dot(self.n).mig();
        let stray = Ivl::from(self.strays(to)) + Ivl::from(off(to).mag());
        (stray.hi <= (Ivl::from(tol) * Ivl::from(sine)).lo).then_some((s, to))
    }

    /// [`Self::meets`] for a round's section (row `PF8766`): where the arc from `fa` to `fb` of the
    /// circle about `centre` of radius `radius` meets the section's line, as its share of the
    /// arc's turn and its place. The feet lie on either side of the line, and the arc is shorter
    /// than half the circle, so it meets the line once. A floor off the line by at most
    /// [`Self::strays`] meets the circle no farther along than half the chord it cuts changes by.
    fn meets_arc(
        &self,
        [fa, fb]: [Vec3; 2],
        (centre, radius): (Vec3, f64),
        tol: f64,
    ) -> Option<(f64, Vec3)> {
        let off = |p: Vec3| (held(p) - held(self.far)).dot(self.n);
        let (a, b) = (off(fa), off(fb));
        if !((a.lo > 0.0 && b.hi < 0.0) || (a.hi < 0.0 && b.lo > 0.0)) {
            return None;
        }
        let n = unit(self.n.map(Ivl::mid))?;
        let (ca, cb) = (fa - centre, fb - centre);
        let along = unit(ca.cross(cb).cross(n))?;
        let depth = off(centre);
        // half the chord cut by a line up to `stray` off this one
        let half = |stray: f64| {
            let d = depth + Ivl::new(-stray, stray);
            let left = Ivl::from(radius) * Ivl::from(radius) - d * d;
            (left.lo > 0.0).then(|| left.sqrt())
        };
        let middle = centre - n * depth.mid();
        // of the line's two places on the circle, the one within the arc's turn
        let turn = |q: Vec3| fmath::atan2(ca.cross(q).length(), ca.dot(q));
        let whole = turn(cb);
        let reach = half(0.0)?.mid();
        let within = |q: &Vec3| {
            let v = *q - centre;
            ca.cross(v).dot(ca.cross(cb)) > 0.0 && turn(v) < whole
        };
        let to = [middle + along * reach, middle - along * reach]
            .into_iter()
            .find(within)?;
        let stray = (Ivl::from(self.strays(to)) + Ivl::from(off(to).mag())).hi;
        let cut = half(stray)?;
        let moved = Ivl::from(cut.hi) - Ivl::from(cut.lo) + Ivl::from(stray);
        (moved.hi <= tol).then(|| (turn(to - centre) / whole, to))
    }
}

/// `f`'s far point in the half plane through `start` and the floor there. `None` unless the picked edge and the foot are circles about the axis
/// `(centre, axis)`, the foot whole or covering the edge's turn, and the face across the foot is
/// a plane square to that axis, or a cylinder or a cone about it, that faces back up the face.
/// Directions alike to [`DIR_TOL`] do not make two circles one about the axis: at a radius of
/// 1e5 a floor leaning by 8e-10 is 8e-5 mm off a quarter turn away. So the foot's circle and the
/// floor beside it are held to `tol` as lengths, about the whole turn ([`ReadFloor::strays`]).
pub(crate) fn coaxial_floor(
    body: &Brep,
    f: Floor,
    (centre, axis, start): (Point3, Vec3, Point3),
    tol: f64,
) -> Option<ReadFloor> {
    let w = start - centre;
    let x0 = unit(w - axis * w.dot(axis))?;
    let about = held(axis).unit()?;
    let up = |o: Point3| between(o, centre).dot(about);
    // the most a circle about `o` along `z`, `r` in radius, stands off one about the axis, a turn
    // moving it by at most twice its sine ([`ReadFloor::about`]); `None` where it leans
    let off_axis = |o: Point3, z: Vec3, r: f64| {
        let sine = Ivl::from(held(z).unit()?.cross(about).norm().hi);
        let turned = Ivl::from(2.0) * sine * Ivl::from(r);
        (sine.hi <= DIR_TOL).then_some((between(o, centre).cross(about).norm() + turned).hi)
    };
    // an edge's circle about the axis: its radius, its height and its turn
    let turn_of = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } if off_axis(c.frame().origin(), c.frame().z().into(), c.radius().mm())
            .is_some_and(|off| off <= tol) =>
        {
            Some((
                c.radius().mm(),
                up(c.frame().origin()),
                arc_about(centre, axis, x0, c, *interval),
            ))
        }
        _ => None,
    };
    let (_, _, own) = turn_of(body.edge(f.edge)?)?;
    let x = body.edge(f.foot)?;
    let (rho, h, turn) = turn_of(x)?;
    let whole = x.start().id() == x.end().id();
    if !(rho > tol && (whole || arc_covers(turn, own, tol / rho))) {
        return None;
    }
    let far = x0 * rho + axis * h.mid() - w;
    // the foot itself, enclosed: what `far` is off it by is the floor's too
    let from = between(start, centre);
    let out = out_from(about, from)?;
    let true_far = times(out, Ivl::from(rho)) + times(about, h) - from;
    let missed = (true_far - held(far)).norm().hi;
    let g = x.fins().map(|u| u.face).find(|g| *g != f.face)?;
    let foot = start + far;
    let outward = crate::cliff::outward_at(body, g, foot)?;
    let mut read = ReadFloor::about(body.face(g)?.surface(), (centre, axis, start), far, outward)?;
    read.gap = (Ivl::from(read.gap) + Ivl::from(missed)).hi;
    let up_the_face = read.n.dot(held(unit(far)?)).hi < -DIR_TOL;
    (read.strays(far) <= tol && up_the_face).then_some(read)
}

/// What the floors leave of a turned chamfer's chord ([`chord_floors`]).
enum Chord {
    /// For each face whose floor cuts it, the face's far circle's point and the chord's on the
    /// floor, from the edge at its start.
    Cut([Option<[Vec3; 2]>; 2]),
    /// Nothing: it lies past the corner the two floors meet in, or through it. The foot of
    /// one is named.
    Gone(EdgeId),
}

/// Where the section of the turned chamfer or round `r` is cut by `floors`. `None` where a floor it
/// reaches does not cut it so.
fn chord_floors(body: &Brep, r: &Round, floors: &[Floor], tol: f64) -> Option<Chord> {
    let mut cut = [None; 2];
    let mut last = None;
    let mut at = [0.0, 1.0];
    let t = r.turned.as_ref()?;
    for f in floors.iter().filter(|f| f.edge == r.edge) {
        let k = r.faces.iter().position(|x| *x == f.face)?;
        let foot = *r.feet.get(k)?;
        let (into, reach) = (unit(foot)?, foot.length());
        let floor = coaxial_floor(body, *f, (t.centre, t.axis, r.start), tol)?;
        let far = floor.far;
        let width = far.dot(into);
        if width >= reach - tol {
            continue; // the chamfer ends on the face, short of the floor
        }
        if !(width > tol && (far - into * width).length() <= tol) {
            return None;
        }
        let (s, to) = match r.circle {
            Some(circle) => floor.meets_arc(r.feet, circle, tol)?,
            None => floor.meets(r.feet, tol)?,
        };
        *cut.get_mut(k)? = Some([far, to]);
        *at.get_mut(k)? = s;
        last = Some(f.foot);
    }
    // a strip no wider than the tolerance is none: the chord through the floors' own corner
    let ([a, b], [fa, fb]) = (at, r.feet);
    match last {
        Some(f) if (b - a) * (fb - fa).length() <= tol => Some(Chord::Gone(f)),
        _ => Some(Chord::Cut(cut)),
    }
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
    let link_edges: Vec<EdgeId> = links.iter().flat_map(|l| l.pieces().iter()).collect();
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

/// Where a point on a turned round's rail lies about one end of the edge ([`RailCircle::place`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TurnedLeave {
    /// Within the edge's sweep, in the half of it at that end.
    Before,
    /// Past the end, before the rail's crossing with the end plane.
    After,
}

/// The end plane a rail run on past the edge's end stops at.
struct EndPlane {
    /// The rail's crossing with it ([`crossing`]).
    q: Point3,
    /// A point of the plane, and its unit normal towards the side kept.
    at: Point3,
    n: Vec3,
}

/// The circle a rail of a turned round runs on, read from one end of the edge.
struct RailCircle {
    centre: Point3,
    axis: Vec3,
    /// The rail's direction from the axis at the edge's start, and square to it along the edge.
    from: [Vec3; 2],
    /// Its radius and its height along the axis from `centre`.
    radius: f64,
    height: f64,
    /// The end's angle, 0 or the sweep.
    angle: f64,
    sweep: f64,
    /// How far rounding may turn the end's angle, or a point's about the centre.
    slack: f64,
}

impl RailCircle {
    /// The circle of the rail `k` of `r`, from its end at `v`.
    fn new(r: &Round, t: &Turned, k: usize, v: VertexId) -> Option<Self> {
        let w = r.start - t.centre + r.feet.get(k).copied()?;
        let height = w.dot(t.axis);
        let across = w - t.axis * height;
        let u = unit(across)?;
        Some(Self {
            centre: t.centre,
            axis: t.axis,
            from: [u, t.axis.cross(u)],
            radius: across.length(),
            height,
            angle: t.angle(r, v),
            sweep: t.sweep,
            slack: Self::slack(t.centre, r.start, across.length()),
        })
    }

    /// [`RailCircle::slack`] of a rail of `radius` on an edge that starts at `start`: the rounding
    /// of both points over the lesser of the two circles' radii.
    fn slack(centre: Point3, start: Point3, radius: f64) -> f64 {
        (rounding(centre) + rounding(start)) / radius.min((start - centre).length())
    }

    /// The way past the end: on past the sweep at the end, back past 0 at the start.
    fn out(&self) -> f64 {
        if self.angle > 0.0 { 1.0 } else { -1.0 }
    }

    /// The turn of `p` past the end, away from the edge, in `(-pi, pi]`, and how far `p` stands
    /// off the circle.
    fn past(&self, p: Point3) -> (f64, f64) {
        let x = p - self.centre;
        let z = x.dot(self.axis);
        let flat = x - self.axis * z;
        let off = fmath::hypot(flat.length() - self.radius, z - self.height);
        let [u, s] = self.from;
        let a = fmath::atan2(flat.dot(s), flat.dot(u));
        (wrap_angle(self.out() * (a - self.angle)), off)
    }

    /// Whether the rail `d` past the end is still on the side of `end` it is kept on, by more than
    /// rounding. Read on the plane itself: where the rail only grazes it, rounding moves
    /// [`EndPlane::q`] along the rail by far more than it moves the rail off the plane.
    fn short_of(&self, d: f64, end: &EndPlane) -> bool {
        let a = self.angle + self.out() * d;
        let [u, s] = self.from;
        let flat = u * fmath::cos(a) + s * fmath::sin(a);
        let x = self.centre + self.axis * self.height + flat * self.radius;
        end.n.dot(x - end.at) > rounding(x) + rounding(end.at) + rounding(self.centre)
    }

    /// Where a leave at `p` lies on the circle, the crossing itself anywhere on it within `reach`
    /// of `p`: before the end, or past it and before the end plane, wherever in that stretch it is
    /// and however the angles are rounded. `None` where that is open, off the circle, at the end
    /// itself, from the end plane on, and where the stretch reaches back past the middle of the
    /// sweep: the march reads each end from the rail's middle out, so a leave there may be the
    /// other end's.
    fn place(&self, p: Point3, reach: f64, end: &EndPlane) -> Option<TurnedLeave> {
        let (a, off) = self.past(p);
        // the crossing's turn is within `w` of `a`. A comparison with a NaN fails: such a leave,
        // or one with a reach over the radius, is nowhere
        let w = fmath::asin((reach + rounding(p)) / self.radius) + self.slack;
        let on = off <= reach;
        if on && a - w > 0.0 && a + w < self.past(end.q).0 && self.short_of(a + w, end) {
            Some(TurnedLeave::After)
        } else if on && a + w < 0.0 && w - a <= 0.5 * self.sweep {
            Some(TurnedLeave::Before)
        } else {
            None
        }
    }
}

/// Where the rail `k` of the turned round `r` leaves its face about the edge's end `v`, `end` the
/// end plane there: a Leaves of the plan on `r`'s chain, its point on the rail's circle
/// ([`RailCircle::place`]).
///
/// Before `v`, a crossing the run's own rail makes at that end, not a contact
/// ([`crate::Leave::contact`]). Past `v`, a leave before `end`; onto an edge the plan also blends
/// only as a crossing. That is #19967's one feature past its short wall (row PF9482): the arc's
/// rail runs on past `P` and leaves across the V's edge, which is picked too. The two bands
/// overlap there past both edges' ends, so what is left is what either blend alone leaves, the
/// same as the two built one after the other.
///
/// With it the proof the leave owes: a crossing found at samples counts as a certified one does,
/// and the body made rests on it ([`Cut::owed`]).
fn leaves_turned(
    body: &Brep,
    plan: &Plan,
    r: &Round,
    t: &Turned,
    k: usize,
    (v, end): (VertexId, &EndPlane),
    tol: f64,
) -> Option<(TurnedLeave, Option<Owed>)> {
    let circle = RailCircle::new(r, t, k, v)?;
    let at_v = |run: usize, e: usize| {
        plan.chains()
            .get(r.chain)
            .and_then(crate::plan::Planned::trace)
            .and_then(|trace| trace.runs().get(run))
            .and_then(|run| run.pieces().ends(body))
            .is_some_and(|ends| ends.get(e) == Some(&v))
    };
    let blended = |e: EdgeId| {
        plan.chains()
            .iter()
            .any(|c| c.chain().links().iter().any(|l| l.covers(e)))
    };
    let mut found = None;
    for o in plan.overflows() {
        let Overflow::Leaves { chain, run, leave } = o else {
            continue;
        };
        if *chain != r.chain {
            continue;
        }
        let crosses = leave.contact().is_none();
        match circle.place(leave.point, tol + leave.bound, end) {
            Some(TurnedLeave::Before) if crosses && at_v(*run, leave.end) => {
                return Some((TurnedLeave::Before, leave.owed()));
            }
            Some(TurnedLeave::After) if crosses || !blended(leave.edge) => {
                found = Some((TurnedLeave::After, leave.owed()));
            }
            _ => {}
        }
    }
    found
}

/// Whether `q` lies within `tol` of the segment `a`-`b`.
fn near_segment(q: Point3, a: Point3, b: Point3, tol: f64) -> bool {
    let off = q - scx_num::line::nearest_on_segment(q, a, b).0;
    off.dot(off) <= tol * tol
}

/// The mitre plane of `r` and `o` at `v`, certified: `o`'s section is `r`'s mirrored in it.
fn mitre(r: &Round, o: &Round, v: VertexId, at: Point3, tol: f64) -> Check<Cut> {
    // a round on a wall is not mirrored: the walls' circles are not compared
    // (nor is where a flat lands past a side's rim)
    if r.walled() || o.walled() || r.lands() != o.lands() {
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
    let lands = |x: &Round, y: &Round, by: &dyn Fn(Vec3) -> Vec3| {
        x.landed.iter().filter_map(landing::Landing::end).all(|p| {
            let mut ends = y.landed.iter().filter_map(landing::Landing::end);
            ends.any(|q| near(by(p), q))
        })
    };
    let landed = lands(r, o, &mirror) && lands(o, r, &mirror);
    if !(feet && circles && landed) {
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
    })
}

/// Whether every two straight rounds' regions are proved apart ([`apart`]), their end cuts
/// `ends`: the Booleans then take each away on its own, in any order. A turned round's region
/// may pass a plane through its axis again, so a pair with one is [`clear::all_clear`]'s, as the
/// corner pieces are.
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
            let straight = r.turned.is_none() && o.turned.is_none();
            if straight && !apart((r, &[c0, c1]), (o, theirs), gap) {
                return Ok(false);
            }
        }
        seen.push((r, [c0, c1]));
    }
    Ok(true)
}

/// #1983: the two square corners on opposite edges of one wall, rounded
/// equally. In the direction of the foot on the wall each cut extends one
/// radius from its edge. Equality leaves just the common generator. Use the
/// radius itself, as the setback computed through tan(pi/4) can round up.
/// The test is for the whole straight sweeps between the end cuts, whatever way those stand:
/// the directions to the rounding of a body that leans ([`crate::trace::PLACED`]), the width
/// as [`two_radii_between`] proves it.
fn opposite_rounds((r, rc): (&Round, &[Cut; 2]), (o, oc): (&Round, &[Cut; 2]), zone: f64) -> bool {
    use crate::trace::PLACED;

    let (Some((_, a)), Some((_, b))) = (r.circle, o.circle) else {
        return false;
    };
    if a != b || r.edge == o.edge || r.taper.is_some() || o.taper.is_some() {
        return false;
    }
    let foot = |x: &Round, face| match x.faces {
        [f, g] if f == face && g != face => Some(x.feet),
        [f, g] if g == face && f != face => Some([x.feet[1], x.feet[0]]),
        _ => None,
    };
    let Some(wall) = r.faces.into_iter().find(|f| o.faces.contains(f)) else {
        return false;
    };
    let (Some([across, side]), Some([back, other])) = (foot(r, wall), foot(o, wall)) else {
        return false;
    };
    // Both axes and both outer feet must be parallel to the separating plane.
    let square = |v: Vec3| v.dot(across).abs() <= PLACED * v.length() * across.length();
    (across + back).length() <= PLACED * a
        && (side - other).length() <= PLACED * a
        && [r.dir, o.dir, side].into_iter().all(square)
        && {
            let far = |p: Point3| (p - r.start).length().max((p - o.start).length());
            let run = rc.iter().chain(oc).map(|c| far(c.at)).fold(0.0, f64::max);
            two_radii_between([r, o].map(|x| (x.start, x.dir)), across, a, run, zone)
        }
}

/// Whether two straight edges, each a point and a unit direction, stand two radii apart along
/// `across`, over `run` from either point: proved of the numbers as they are stored, less what
/// they lost when the body was placed. That is a few roundings of each coordinate as much as goes
/// into the width, of the radii and of the run, and never more than a sixteenth of the resolution:
/// how far out the body stands licenses no overlap.
fn two_radii_between(
    [(a, da), (b, db)]: [(Point3, Vec3); 2],
    across: Vec3,
    radius: f64,
    run: f64,
    zone: f64,
) -> bool {
    use crate::trace::PLACED;

    let n = across.map(Ivl::from);
    let long = (n.x.square() + n.y.square() + n.z.square()).sqrt();
    let wide = Vec3::new(
        Ivl::difference(b.x, a.x),
        Ivl::difference(b.y, a.y),
        Ivl::difference(b.z, a.z),
    );
    let wide = wide.dot(n);
    // what the edges close in over the run, neither being square to `across` to the last bit
    let [one, two] = [da, db].map(|d| Ivl::from(d.map(Ivl::from).dot(n).mag()));
    let closing = (one + two) * Ivl::from(run);
    let share = |a: f64, b: f64, n: f64| a.abs().max(b.abs()) * n.abs();
    let shares = share(a.x, b.x, across.x) + share(a.y, b.y, across.y) + share(a.z, b.z, across.z);
    let lost = 16.0 * f64::EPSILON * (shares / across.length() + radius) + PLACED * run;
    let lost = lost.min(zone / 16.0);
    let least = (Ivl::from(2.0) * Ivl::from(radius) - Ivl::from(lost)) * long;
    long.lo > 0.0 && (wide - closing).lo >= least.hi
}

/// Whether the regions of two straight rounds, each between its end cuts, are proved apart:
/// - the equal halves of a full round or short of it ([`opposite_rounds`]); or
/// - the two are cut by one plane, each kept on its own side (the mitre where they meet, or
///   one planar end face both end on from either side, [`back_to_back`], row `PF989`), so
///   they share a face there and nothing else; or
/// - a plane lies between them, with more than `gap` left. A region lies in the prism on its
///   section's triangle (the edge and its two feet, the round bulging towards the edge) cut
///   at both ends, run-ons past the body among them, so in the hull of that prism's six
///   corners ([`region`] refuses cuts that cross inside it). The normals of both prisms'
///   sides and ends are tried, the corners' heights bounded by intervals. Beside a cylinder
///   wall the section has one corner more ([`Round::bulge`], row `PF12247`).
///
/// A turned round is not read here: its region may pass a plane through its axis again
/// ([`clear::all_clear`] reads it).
fn apart((r, rc): (&Round, &[Cut; 2]), (o, oc): (&Round, &[Cut; 2]), gap: f64) -> bool {
    if r.turned.is_some() || o.turned.is_some() {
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
    // An added corner can reach beyond the straight section.
    let lands = r.lands() || o.lands();
    if !lands
        && rc.iter().chain(oc).all(|c| c.gap.is_none())
        && opposite_rounds((r, rc), (o, oc), gap)
    {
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

/// Bounds on the heights along `n` of the prism on `r`'s section triangle between `cuts`. A
/// corner piece past a crossing's cut is no part of it: [`clear::all_clear`] compares the pieces.
fn heights(r: &Round, cuts: &[Cut; 2], n: Vec3) -> Option<(f64, f64)> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let (start, dir, up) = (iv(r.start.to_vec()), iv(r.dir), iv(n));
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut corners: Vec<Vec3> = r.corners().collect();
    for wall in r.walls.iter().flatten() {
        corners.push(r.bulge(wall)?);
    }
    for &corner in &corners {
        let q = start + iv(corner);
        for c in cuts {
            // on along the edge from the ridge's point to the cut
            let m = iv(c.normal);
            let t = (iv(c.at.to_vec()) - q).dot(m) / dir.dot(m);
            let h = q.dot(up) + t * dir.dot(up);
            if !h.is_finite() {
                return None;
            }
            (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
        }
    }
    for c in cuts {
        let Some(gap) = c.gap else {
            continue;
        };
        // a piece in a turn's gap lies in both rounds' prisms: in the wedge on the neighbour's, and in
        // `r`'s own over as much of its edge's line as that wedge spans
        let wedge = gap.corners(c.at)?.map(|q| iv(q.to_vec()));
        let over = |n: Vec3<Ivl>| {
            wedge
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let h = q.dot(n);
                    (lo.min(h.lo), hi.max(h.hi))
                })
        };
        let (near, far) = over(dir);
        let (mut own_lo, mut own_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for corner in &corners {
            let q = start + iv(*corner);
            for t in [near, far] {
                let h = q.dot(up) + (Ivl::from(t) - q.dot(dir)) * dir.dot(up) / dir.dot(dir);
                if !h.is_finite() {
                    return None;
                }
                (own_lo, own_hi) = (own_lo.min(h.lo), own_hi.max(h.hi));
            }
        }
        let (gap_lo, gap_hi) = over(up);
        (lo, hi) = (lo.min(gap_lo.max(own_lo)), hi.max(gap_hi.min(own_hi)));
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

/// The [`TurnWalls`] of `r` and `o`; `None` for a turned round, rounds that share no face or
/// both, or feet on the shared face not both on one side of the other's wall. A wall that is a
/// cylinder ([`Wall`]) counts at a convex turn only, and only with the part inside it (row
/// `PF12247`): the part then lies on one side of the wall's tangent plane along the edge, so that
/// plane is where the other round's region has left it.
fn turn_walls(r: &Round, o: &Round, tol: f64) -> Option<TurnWalls> {
    if r.turned.is_some() || o.turned.is_some() {
        return None;
    }
    if !r.walled() && !o.walled() {
        return walls_at(r, o, tol);
    }
    walls_at(&flat_wall(r, o)?, &flat_wall(o, r)?, tol).filter(|w| w.convex)
}

/// `r` with its foot on a cylinder it does not share with `o` moved onto the cylinder's tangent
/// plane at the edge ([`turn_walls`]); `None` where the part lies outside the cylinder, or the
/// face they share is one.
fn flat_wall(r: &Round, o: &Round) -> Option<Round> {
    let mut flat = r.clone();
    for (k, wall) in r.walls.iter().enumerate() {
        let Some(wall) = wall else { continue };
        let c = wall.centre;
        let foot = *r.feet.get(k)?;
        if o.faces.contains(r.faces.get(k)?) || r.feet.get(1 - k)?.dot(c) <= 0.0 {
            return None;
        }
        *flat.feet.get_mut(k)? = foot - c * (foot.dot(c) / c.dot(c));
    }
    Some(flat)
}

/// The [`TurnWalls`] of two turned rounds `r` and `o` (row PF5936: a dimple's sphere met by a
/// notch's two walls, each wall's edge a circle about the line through the sphere's centre
/// square to that wall), where each one's wall (its support that is not the face the two
/// share) is a plane: the shared face may be a wall of either ([`meridian`]), the sections
/// read at the vertex turned there ([`at_end`]). `None` otherwise, as [`turn_walls`].
fn turned_walls(body: &Brep, r: &Round, o: &Round, tol: f64) -> Option<TurnWalls> {
    if r.turned.is_none() || o.turned.is_none() || r.taper.is_some() || o.taper.is_some() {
        return None;
    }
    let mut shared = (0..2).flat_map(|i| (0..2).map(move |j| (i, j)));
    let (i, j) = shared.find(|(i, j)| r.faces.get(*i) == o.faces.get(*j))?;
    let plane = |x: &Round, k: usize| {
        x.walls.get(k).is_some_and(Option::is_none)
            && x.faces
                .get(k)
                .and_then(|f| body.face(*f))
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    if !(plane(r, 1 - i) && plane(o, 1 - j)) {
        return None;
    }
    walls_at(r, o, tol)
}

/// The [`TurnWalls`] of `r` and `o` read at their common vertex, each wall taken as the plane
/// through its edge's direction and its foot there ([`turn_walls`], [`turned_walls`]).
fn walls_at(r: &Round, o: &Round, tol: f64) -> Option<TurnWalls> {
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
            touches: false,
            against: None,
            ledge: false,
            owed: None,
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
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
        touches: false,
        against: None,
        ledge: false,
        owed: None,
    })
}

/// The two regions' common part at a turn of two circular rounds of unequal radii
/// ([`crossed`]): each region within its reach of the vertex either way (where the two prisms
/// may meet, [`Gap::reach`]), run on past its end there, and the two intersected.
fn corner_piece(
    (r, rb): (&Round, Crossing),
    (o, ob): (&Round, Crossing),
    at: Point3,
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let past = |x: &Round, reach: f64, cx: &mut Cx<'_>, budget: &mut Budget| {
        // the prism within the reach of the vertex either way
        let cuts = clear::window_cuts(x, at, reach);
        region(x, &cuts, &[], None, body, budget, cx)
    };
    // two turned rounds (row PF5936): each section turned about its own axis through the
    // angle its reach spans at its nearest to the axis, either way from the vertex
    if r.turned.is_some() || o.turned.is_some() {
        let Some(v) = r.ends.into_iter().find(|v| o.ends.contains(v)) else {
            return Ok(Err(RollWhy::Section));
        };
        let window = |x: &Round, reach: f64, cx: &mut Cx<'_>| {
            let Some(t) = x.turned else {
                return Ok(None);
            };
            let Some((reg, frame, x0)) = turned_profile(x, &t, cx)? else {
                return Ok(None);
            };
            let Some(span) = clear::window(x, &t, reach, x0) else {
                return Ok(None);
            };
            let a = t.angle(x, v);
            let turn = Turn::Partial {
                from: a - span,
                to: a + span,
            };
            revolve(&reg, &frame, turn, cx)
                .map(|m| Some(m.body))
                .map_err(CreaseError::Make)
        };
        let (Some(a), Some(b)) = (window(r, rb.reach, cx)?, window(o, ob.reach, cx)?) else {
            return Ok(Err(RollWhy::NotMirror { vertex: v }));
        };
        return Ok(Ok(combined(&a, &b, BooleanOp::Intersect, budget, cx)?));
    }
    let a = match past(r, rb.reach, cx, budget)? {
        Ok((a, _)) => a,
        Err(why) => return Ok(Err(why)),
    };
    let b = match past(o, ob.reach, cx, budget)? {
        Ok((b, _)) => b,
        Err(why) => return Ok(Err(why)),
    };
    Ok(Ok(combined(&a, &b, BooleanOp::Intersect, budget, cx)?))
}

/// `slab` with the parts of `r`'s region past its neighbours' walls ([`Gap`]) joined to it, each
/// ended at `r`'s other end as the slab is: at a slight turn a gap is longer than the edge. Each
/// Boolean runs on what `budget` has left and is charged to it ([`paid`]).
fn with_gaps(
    r: &Round,
    slab: Brep,
    cuts: &[Cut; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let mut wedges = [None, None];
    for (c, slot) in cuts.iter().zip(&mut wedges) {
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
        *slot = Some((wedge, corners));
    }
    let mut slab = slab;
    let mut join = |piece: &Brep, budget: &mut Budget, cx: &mut Cx<'_>| {
        if solids(piece) > 0 {
            slab = paid(budget, cx, |cx| {
                boolean(&slab, piece, BooleanOp::Union, cx).map_err(CreaseError::Boolean)
            })?;
        }
        Ok::<(), CreaseError>(())
    };
    let mut shortened = 0;
    for (made, far) in wedges.iter().zip(cuts.iter().rev()) {
        let Some((wedge, corners)) = made else {
            continue;
        };
        if corners.iter().all(|q| (*q - far.at).dot(far.normal) >= 0.0) {
            join(wedge, budget, cx)?;
            continue;
        }
        shortened += 1;
        // perf: a half-space cut more, where a gap may pass the round's other end only
        let big = 1.0
            + 2.0
                * corners
                    .iter()
                    .map(|q| (*q - far.at).length())
                    .fold(0.0, f64::max);
        let flat = far.normal.any_perp().into();
        let short = paid(budget, cx, |cx| {
            half_of(wedge, far.at, far.normal, flat, big, cx)
        })?;
        join(&short, budget, cx)?;
    }
    // past both walls, what lies in both gaps: one joined whole has it already
    if let [Some((a, _)), Some((b, _))] = &wedges
        && shortened == 2
    {
        let both = paid(budget, cx, |cx| {
            boolean(a, b, BooleanOp::Intersect, cx).map_err(CreaseError::Boolean)
        })?;
        join(&both, budget, cx)?;
    }
    Ok(Ok(slab))
}

/// `w`, the region of `r` between `cuts`, ended on each curved end face ([`end_wall`]): less
/// the solid its surface bounds, or kept inside it, made as long as the region along its axis.
fn end_walls(
    r: &Round,
    cuts: &[Cut; 2],
    mut w: Brep,
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let mut walled = None;
    for (c, (far, v)) in cuts.iter().zip(cuts.iter().rev().zip(r.ends)) {
        let Some(e) = c.end_wall.filter(|e| e.foot().is_none()) else {
            continue;
        };
        if !e.holds(far.at, far.normal) {
            return Ok(Err(RollWhy::Crowded { vertex: v }));
        }
        walled = Some(v);
        w = match ended_on(&w, &e, body, budget, cx)? {
            Ok(w) => w,
            Err(why) => return Ok(Err(why)),
        };
    }
    if let Some(vertex) = walled
        && !in_one_piece(&w, budget, cx.stop)?
    {
        return Ok(Err(RollWhy::Cap { vertex }));
    }
    Ok(Ok(w))
}

/// The region `w` ended on the end wall `e` ([`end_walls`], [`walls_past`]).
fn ended_on(
    w: &Brep,
    e: &EndWall,
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let Some(b) = w.bounding_box() else {
        return Ok(Err(RollWhy::Section));
    };
    let made = swept(budget, cx, |cx| {
        let made = if e.is_capped() {
            e.solid.hull_made(cx)
        } else {
            e.solid.made_on(&b, body, cx)
        };
        made.map_err(CreaseError::Make)
    })?;
    let Some(solid) = made else {
        return Ok(Err(RollWhy::Section));
    };
    let op = if e.inside {
        BooleanOp::Intersect
    } else {
        BooleanOp::Subtract
    };
    let Some(c) = e.crease() else {
        return combined(w, &solid, op, budget, cx).map(Ok);
    };
    // past a crease the plane face beyond it ends the region (row PF7049): the region is
    // split at the crease, and each surface cuts its own side only
    // perf: three half-space cuts and a union more, at such an end only
    let big = 1.0
        + 2.0
            * b.corners()
                .iter()
                .map(|q| (*q - c.at).length())
                .fold(0.0, f64::max);
    let Some(along) = unit(c.beyond.cross(c.up)) else {
        return Ok(Err(RollWhy::Section));
    };
    let near = keep_side(w, c.at, -c.beyond, along, big, budget, cx)?;
    let near = combined(&near, &solid, op, budget, cx)?;
    let beyond = keep_side(w, c.at, c.beyond, along, big, budget, cx)?;
    let beyond = if c.both {
        combined(&beyond, &solid, op, budget, cx)?
    } else {
        beyond
    };
    // a second crease parts what lies beyond the first in two (row PF6974)
    // perf: three half-space cuts and a union more, at an end past two creases only
    let beyond = if let Some((at, up)) = c.then {
        let mid = keep_side(&beyond, at, -c.beyond, along, big, budget, cx)?;
        let mid = keep_side(&mid, c.at, c.up, along, big, budget, cx)?;
        let last = keep_side(&beyond, at, c.beyond, along, big, budget, cx)?;
        let last = keep_side(&last, at, up, along, big, budget, cx)?;
        combined(&mid, &last, BooleanOp::Union, budget, cx)?
    } else {
        keep_side(&beyond, c.at, c.up, along, big, budget, cx)?
    };
    combined(&near, &beyond, BooleanOp::Union, budget, cx).map(Ok)
}

/// Whether the solid `w` holds together: its faces are joined over edges of two uses. One of two
/// pieces does not, nor one whose pieces only meet along a line. A region whose end's wall reaches
/// through to its other end between the blend's feet comes apart so, and the piece away from the
/// picked edge is no part of the blend (row `PF12130`).
///
/// # Errors
///
/// A spent budget or a stop: a unit for each live edge, and one for each step from a face reached to one
/// beside it, before it is taken. The faces are not walked a second time, only counted.
fn in_one_piece(w: &Brep, budget: &mut Budget, stop: &Stop) -> Result<bool, CreaseError> {
    let mut pay = || {
        stop.check().map_err(|_| CreaseError::Stopped)?;
        budget.charge(1).map_err(CreaseError::Exhausted)
    };
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for e in w.edges() {
        pay()?;
        let mut fins = e.fins().map(|f| f.face);
        if let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) {
            beside.entry(a).or_default().push(b);
            beside.entry(b).or_default().push(a);
        }
    }
    let mut reached: BTreeSet<FaceId> = BTreeSet::new();
    let mut next: Vec<FaceId> = w
        .faces()
        .next()
        .map(scx_brep::Face::id)
        .into_iter()
        .collect();
    while let Some(f) = next.pop() {
        if reached.insert(f) {
            for &g in beside.get(&f).into_iter().flatten() {
                pay()?;
                next.push(g);
            }
        }
    }
    Ok(!reached.is_empty() && reached.len() == w.faces().len())
}

/// `w`, the region of the straight round `r`, kept behind each of `walls`, each Boolean on the
/// crease's own budget, and its faces that they cut.
fn region_behind(
    r: &Round,
    mut w: Brep,
    walls: &[FillWall],
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, sides::Walled)>, CreaseError> {
    let mut walled = sides::Walled::default();
    for wall in walls {
        let done = match wall.wall {
            Continued::Plane { at, normal } => {
                ceiling::pay_box(&w, budget, cx.stop).map_err(|h| match h {
                    Halt::Exhausted(e) => CreaseError::Exhausted(e),
                    Halt::Stopped => CreaseError::Stopped,
                })?;
                let Some(b) = w.bounding_box() else {
                    return Ok(Err(RollWhy::Concave));
                };
                let corners = b.corners();
                let mid = corners
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |acc, q| acc + (*q - r.start))
                    * (1.0 / 8.0);
                let big = 2.0
                    * corners
                        .iter()
                        .map(|q| (*q - r.start).length())
                        .fold(0.0, f64::max)
                    + 1.0;
                let n = -normal;
                // a direction in the wall: across the edge, but where the wall stands square to it
                // (row PF10771) that is nothing but rounding, and across the foot it is not
                let (edge, foot) = (
                    r.dir.cross(n),
                    r.feet[0].cross(n) * (1.0 / r.feet[0].length()),
                );
                let far = if edge.dot(edge) < foot.dot(foot) {
                    foot
                } else {
                    edge
                };
                let Some(e1) = unit(far) else {
                    return Ok(Err(RollWhy::Concave));
                };
                let c = r.start + mid;
                // (read off the wall's own plane, whose origin may lie far off along it)
                let level = past_rims::Level::of(body, wall.face, (at, normal));
                let foot = c - normal * level.height(c).mid();
                nested(budget, cx, |cx| half_of(&w, foot, n, e1, big, cx))?
            }
            Continued::Cone {
                origin,
                axis,
                radius,
                tan,
                inside,
            } => match cut_by_cone(&w, r.start, origin, axis, (radius, tan), inside, budget, cx)? {
                Some(done) => done,
                None => continue,
            },
        };
        walled
            .cut(&done.changes, &done.body, budget, cx.stop)
            .map_err(|h| match h {
                Halt::Exhausted(e) => CreaseError::Exhausted(e),
                Halt::Stopped => CreaseError::Stopped,
            })?;
        w = done.body;
    }
    Ok(Ok((w, walled)))
}

/// A region kept behind walls with its face on the round, if they leave any, and its faces that they cut.
type Behind = (Brep, Option<FaceId>, sides::Walled);

/// `made`, the region of the line round `r` and its face on the round, kept behind `walls`
/// ([`region_behind`]), and its faces that they cut; no face on the round where they leave none of it.
fn line_behind(
    (w, _): (Brep, FaceId),
    r: &Round,
    walls: &[FillWall],
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<Behind>, CreaseError> {
    let (w, walled) = match region_behind(r, w, walls, body, budget, cx)? {
        Ok(kept) => kept,
        Err(why) => return Ok(Err(why)),
    };
    let tol = cx.doc.resolution().approx().mm();
    cx.stop.check().map_err(|_| CreaseError::Stopped)?;
    let faces = w.faces().len() as u64;
    budget.charge(faces).map_err(CreaseError::Exhausted)?;
    let round = w
        .faces()
        .find(|f| on_round(r, f.surface(), tol))
        .map(scx_brep::Face::id);
    Ok(Ok((w, round, walled)))
}

/// `r`'s region between `cuts` and the face of it on the round, or the check that refuses.
fn region(
    r: &Round,
    cuts: &[Cut; 2],
    walls: &[FillWall],
    foot: Option<&Brep>,
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    match &r.taper {
        Some(Taper::Cone { grow, cone, .. }) => {
            return cone_region(r, *grow, cone, (cuts, walls), body, budget, cx);
        }
        Some(Taper::Net { law, square, .. }) => {
            let square = *square;
            // the region is cut by each end's plane, square to the edge or not (row PF1437)
            let Some(blend) = &r.blend else {
                return Ok(Err(RollWhy::NotExact));
            };
            let (w, round) = match crate::crease_net::net_region(
                &crate::crease_net::NetRound {
                    start: r.start,
                    dir: r.dir,
                    feet: r.feet,
                    law: law.clone(),
                    square,
                    blend,
                },
                [(cuts[0].at, cuts[0].normal), (cuts[1].at, cuts[1].normal)],
                budget,
                cx,
            )? {
                Ok(made) => made,
                Err(why) => return Ok(Err(why)),
            };
            if walls.is_empty() && cuts.iter().all(|c| c.end_wall.is_none()) {
                return Ok(Ok((w, round)));
            }
            // a net of one size on a curved end face (row PF5189): its round is the region's
            // one procedural face, as [`crate::crease_net::net_region`] finds it
            let w = match end_walls(r, cuts, w, body, budget, cx)? {
                Ok(w) => w,
                Err(why) => return Ok(Err(why)),
            };
            let w = match region_behind(r, w, walls, body, budget, cx)? {
                Ok((w, _)) => w,
                Err(why) => return Ok(Err(why)),
            };
            // not the face a band's solid left on its band's surface ([`band_cap`])
            let bands: Vec<&Surface> = cuts
                .iter()
                .filter_map(|c| match c.end_wall?.solid {
                    EndSolid::Band(b) => body.face(b.face()).map(scx_brep::Face::surface),
                    _ => None,
                })
                .collect();
            let round = w
                .faces()
                .filter(|f| !bands.contains(&f.surface()))
                .find(|f| matches!(f.surface(), Surface::Procedural(_)))
                .map(scx_brep::Face::id)
                .ok_or(CreaseError::NoRound)?;
            return Ok(Ok((w, round)));
        }
        None => {}
    }
    let doc = cx.doc;
    let [fa, fb] = r.feet;
    let size = r.corners().map(Vec3::length).fold(0.0, f64::max);
    let (Some(ua), Some(ub)) = (unit(fa), unit(fb)) else {
        return Ok(Err(RollWhy::Section));
    };
    // a wall's arc lies within its sagitta of its chord, the foot: that far out along either
    // side of the parallelogram ([`bulge`])
    let Some(bulge) = bulge(r) else {
        return Ok(Err(RollWhy::Section));
    };
    // a chamfer's region passes clear of its supports where nothing stands there ([`Clear`])
    // perf: PF9562: one descent of the body's face boxes a chamfer, which its Boolean reads too,
    // and the edges or net of each face whose box meets what the region passes over
    let wide = match Clear::of(r, cuts).filter(|_| walls.is_empty() && foot.is_none() && !r.lands())
    {
        Some(c) if c.holds_nothing(body, budget, cx.stop)? => Some(c),
        _ => None,
    };
    // a parallelogram about the section, a little wider: the slab's lines along the edge
    let eps = 0.05 * size + bulge + if wide.is_some() { CLEAR * size } else { 0.0 };
    // (a flat that lands past a rim reaches past both feet's directions)
    let across = ua.cross(ub);
    let square = across.dot(across);
    let ([mut la, mut lb], [mut sa, mut sb]) = ([0.0_f64; 2], [fa.length(), fb.length()]);
    for q in r.landed.iter().flat_map(|l| &l.over) {
        let (a, b) = (
            q.cross(ub).dot(across) / square,
            ua.cross(*q).dot(across) / square,
        );
        (la, sa) = (la.min(a), sa.max(a));
        (lb, sb) = (lb.min(b), sb.max(b));
    }
    let quad = [
        ua * (la - eps) + ub * (lb - eps),
        ua * (sa + eps) + ub * (lb - eps),
        ua * (sa + eps) + ub * (sb + eps),
        ua * (la - eps) + ub * (sb + eps),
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
    let slab = match with_gaps(r, slab, cuts, budget, cx)? {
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
    let segs = match &wide {
        // along the faces to where the flat lands on either side, and back along the flat
        None if r.lands() => {
            let [out, back] = &r.landed;
            let side = |l: &landing::Landing, foot: Point2| -> Vec<Point2> {
                if l.over.is_empty() {
                    vec![foot]
                } else {
                    l.over.iter().map(|q| local(*q)).collect()
                }
            };
            let mut ring = vec![p];
            ring.extend(side(out, a));
            ring.extend(side(back, b).into_iter().rev());
            let next = ring.iter().cycle().skip(1);
            ring.iter()
                .zip(next)
                .map(|(from, to)| Segment::line(*from, *to))
                .collect()
        }
        Some(c) => {
            let [p, a, b] = c.section.map(local);
            vec![
                Segment::line(p, a),
                Segment::line(a, b),
                Segment::line(b, p),
            ]
        }
        None => vec![side(0, p, a), mid, side(1, b, p)],
    };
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
    let mut w = combined(&prism, &slab, BooleanOp::Intersect, budget, cx)?;
    // an end on a curved end face ([`end_wall`])
    w = match end_walls(r, cuts, w, body, budget, cx)? {
        Ok(w) => w,
        Err(why) => return Ok(Err(why)),
    };
    // a wall's real foot carried down through the chain (row PF4003)
    if let Some(p) = foot {
        w = less_foot(w, p, budget, cx)?;
    }
    // each wall a concave line round is kept behind ([`line_fill_walls`], row PF4458,
    // [`past_rims`]), and the plane a rail leaves its support through (row PF11822)
    w = match region_behind(r, w, walls, body, budget, cx)? {
        Ok((w, _)) => w,
        Err(why) => return Ok(Err(why)),
    };
    let round = w
        .faces()
        .find(|f| on_round(r, f.surface(), doc.resolution().approx().mm()));
    let Some(round) = round else {
        return Err(CreaseError::NoRound);
    };
    let id = round.id();
    Ok(Ok((w, id)))
}

/// How far a chamfer's region passes over its supports, in its shorter foot ([`Clear`]).
const CLEAR: f64 = 0.1;

/// The section of a chamfer's region passed clear of the two planes it stands on (row `PF9562`):
/// its chord carried on past both feet and its corner moved out from the edge, so no side of the
/// region lies on a face of the body. With sides on the supports the chord's foot is an edge in a
/// face's own plane, and where the face ends within a resolution or two of it (what a chamfer
/// before this one left of a flat, `carry_on::cutter` in one call) the Boolean cannot tell the two
/// lines apart. The chord's plane crosses every face, as the pin sections the body's faces by the
/// chamfer's sheet.
struct Clear {
    /// The corner and the chord's ends, from the edge.
    section: [Vec3; 3],
    /// The planes through these points square to these unit vectors, which what a face reaches is
    /// read from ([`Reaches`]): the two that end the region, towards it; then for each support the
    /// support, away from the region's own side, and the edge, along the foot.
    from: [(Point3, Vec3); 6],
    /// For each support how far the region goes past it, and its reach along the foot there.
    over: [(f64, [f64; 2]); 2],
}

/// How far something reaches along each of [`Clear::from`].
type Reaches = [Ivl; 6];

impl Clear {
    /// `r`'s, where it is a chamfer of one size between two planes along a line, each end cut by a
    /// plane alone or run on through one. `None` for any other: the region stands on its supports.
    fn of(r: &Round, cuts: &[Cut; 2]) -> Option<Self> {
        let chord = r.circle.is_none()
            && r.turned.is_none()
            && r.taper.is_none()
            && r.walls.iter().all(Option::is_none);
        let ends = cuts.iter().all(|c| {
            c.gap.is_none() && c.crossing.is_none() && c.wall.is_none() && c.end_wall.is_none()
        });
        if !(chord && ends) {
            return None;
        }
        let [fa, fb] = r.feet;
        let (ua, ub) = (unit(fa)?, unit(fb)?);
        let (la, lb) = (fa.length(), fb.length());
        // over both supports by the same height
        let by = CLEAR * la.min(lb);
        let section = [
            (ua + ub) * -by,
            fa + (fa - fb) * (by / lb),
            fb + (fb - fa) * (by / la),
        ];
        let over = |(f, u): (Vec3, Vec3), other: Vec3, [own, far]: [Vec3; 2]| {
            let n = unit(u * other.dot(u) - other)?;
            let [p, h] = [section[0], far].map(|q| (q.dot(u), q.dot(n)));
            // where the side from the corner to the other end comes through the support
            let through = p.0 + (h.0 - p.0) * (p.1 / (p.1 - h.1));
            let reach = [p.0.min(through), own.dot(u).max(f.dot(u))];
            reach
                .iter()
                .all(|x| x.is_finite())
                .then_some((n, u, (p.1, reach)))
        };
        let [_, a, b] = section;
        let (na, ua, over_a) = over((fa, ua), fb, [a, b])?;
        let (nb, ub, over_b) = over((fb, ub), fa, [b, a])?;
        let [c, d] = cuts;
        let towards = |c: &Cut, other: &Cut| c.normal * (other.at - c.at).dot(c.normal).signum();
        Some(Self {
            section,
            from: [
                (c.at, towards(c, d)),
                (d.at, towards(d, c)),
                (r.start, na),
                (r.start, ua),
                (r.start, nb),
                (r.start, ub),
            ],
            over: [over_a, over_b],
        })
    }

    /// How far the box `q` reaches.
    fn reach(&self, q: [Ivl; 3]) -> Reaches {
        let [x, y, z] = q;
        self.from.map(|(o, d)| {
            (x - Ivl::from(o.x)) * Ivl::from(d.x)
                + (y - Ivl::from(o.y)) * Ivl::from(d.y)
                + (z - Ivl::from(o.z)) * Ivl::from(d.z)
        })
    }

    /// Whether what reaches no farther than `reach` by more than `gap` is all outside what the
    /// region passes over: past an end or under a support, or on it, within the approximation
    /// tolerance (the support itself is there), or a zone clear of the rest, more than the region's
    /// own places round by.
    fn is_outside(&self, reach: &Reaches, gap: f64, res: Resolution) -> bool {
        let [c, d, ha, wa, hb, wb] = reach;
        let (on, off) = (res.approx().mm(), gap + res.zone().mm());
        c.hi + gap <= on
            || d.hi + gap <= on
            || [(ha, wa), (hb, wb)]
                .iter()
                .zip(self.over)
                .all(|((h, w), (height, [from, to]))| {
                    h.hi + gap <= on
                        || h.lo - off >= height
                        || w.lo - off >= to
                        || w.hi + off <= from
                })
    }

    /// Whether no face of `body` is where the region passes over a support: what is there is all
    /// air at a convex edge and all material at a concave one, so the region takes, or adds, what
    /// it does with its sides on the supports. Each face is held in its box, then in
    /// [`Clear::reach_of`]; one not shown outside so is one in the way. A face its box may not
    /// hold ([`past_its_box`]) is read by itself first, since neither its box nor a node's over it
    /// can clear it, and not again in the descent.
    ///
    /// # Errors
    ///
    /// [`CreaseError::Exhausted`] and [`CreaseError::Stopped`]: a unit for each node, face, span
    /// of an edge or a net, and use, weight and point of a pcurve read.
    fn holds_nothing(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CreaseError> {
        let res = body.resolution();
        // a face's box is grown by all its rim records and the zone
        let boxed = |b: &Extent3d| {
            let (lo, hi) = (b.min(), b.max());
            let q = [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)].map(|(lo, hi)| Ivl::new(lo, hi));
            self.is_outside(&self.reach(q), 0.0, res)
        };
        let tree = body.face_tree();
        if !tree.unboxed().is_empty() {
            return Ok(false);
        }
        let mut read = BTreeSet::new();
        for f in body.faces() {
            step(budget, stop)?;
            if let Some(uv) = past_its_box(f, budget, stop)? {
                if !self.is_clear_of(f, Some(uv), res, budget, stop)? {
                    return Ok(false);
                }
                read.insert(f.id());
            }
        }
        let mut stack: Vec<_> = tree.root().into_iter().collect();
        while let Some(node) = stack.pop() {
            step(budget, stop)?;
            if boxed(&node.bounding_box()) {
                continue;
            }
            if let Some(two) = node.children() {
                stack.extend(two);
                continue;
            }
            for (id, b) in node.faces() {
                step(budget, stop)?;
                if boxed(b) || read.contains(id) {
                    continue;
                }
                let Some(f) = body.face(*id) else {
                    return Ok(false);
                };
                if !self.is_clear_of(f, f.uv_box(), res, budget, stop)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether the face `f`, held by `uv`, is shown outside by [`Clear::reach_of`], its rim's
    /// records included.
    fn is_clear_of(
        &self,
        f: scx_brep::Face<'_>,
        uv: Option<Extent2d>,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CreaseError> {
        let gap = f.rim_accuracy().map_or(0.0, |a| a.length().mm());
        let reach = self.reach_of(f, uv, budget, stop)?;
        Ok(reach.is_some_and(|x| self.is_outside(&x, gap, res)))
    }

    /// How far the bounded face `f`, held by `uv`, reaches, to within its records: a plane's in the hull of its
    /// edges, each in its own hull ([`Curve::hull_points`]) or its box; a net's in the certified
    /// hulls of the spans it lies over, its points divided by positive weights with their rounding.
    /// `None` for a face on another surface, one that runs on past an open end of its net, which
    /// no span holds, and one on a piece that is read by the formula of the net it is cut from and
    /// not by its own points.
    fn reach_of(
        &self,
        f: scx_brep::Face<'_>,
        uv: Option<Extent2d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Reaches>, CreaseError> {
        let mut all: Option<Reaches> = None;
        let mut take = |q: [Ivl; 3]| {
            let x = self.reach(q);
            match &mut all {
                None => all = Some(x),
                Some(all) => all.iter_mut().zip(x).for_each(|(a, x)| *a = a.hull(x)),
            }
        };
        match f.surface() {
            Surface::Plane(_) => {
                for e in f.uses().map(scx_brep::Use::edge) {
                    step(budget, stop)?;
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        continue;
                    };
                    let (lo, hi) = (interval.min(), interval.max());
                    let inner = match curve {
                        Curve::Nurbs(n) => {
                            let ks = n.knots();
                            let ends = [
                                ks.partition_point(|k| *k <= lo),
                                ks.partition_point(|k| *k < hi),
                            ];
                            ks.get(ends[0]..ends[1]).unwrap_or_default()
                        }
                        _ => &[],
                    };
                    // span by span, since one edge can have any number of them
                    let mut from = lo;
                    for &to in inner.iter().chain([&hi]) {
                        step(budget, stop)?;
                        if to == from && from > lo {
                            continue;
                        }
                        let Some((points, by)) = curve.hull_points(from, to) else {
                            let Some(b) = e.curve_box() else {
                                return Ok(None);
                            };
                            let (lo, hi) = (b.min(), b.max());
                            take(
                                [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)]
                                    .map(|(lo, hi)| Ivl::new(lo, hi)),
                            );
                            break;
                        };
                        for p in points {
                            take([p.x, p.y, p.z].map(|x| Ivl::from(x) + Ivl::new(-by, by)));
                        }
                        from = to;
                    }
                }
            }
            Surface::Nurbs(n) if core::ptr::eq(n.formula(), &raw const **n) => {
                let Some(uv) = uv else {
                    return Ok(None);
                };
                let d = n.domain();
                let held = |axis, [lo, hi]: [f64; 2], [from, to]: [f64; 2]| {
                    n.period(axis).is_some() || (from <= lo && hi <= to)
                };
                let (u, v) = (ParamAxis::U, ParamAxis::V);
                if !(held(u, [uv.x_min(), uv.x_max()], [d.x_min(), d.x_max()])
                    && held(v, [uv.y_min(), uv.y_max()], [d.y_min(), d.y_max()]))
                {
                    return Ok(None);
                }
                let mut halt = None;
                let seen = n.visit_hulls_over(&uv, |hull| {
                    halt = step(budget, stop).err();
                    if halt.is_some() {
                        return None;
                    }
                    hull.points().iter().for_each(|q| take(*q));
                    Some(())
                });
                if let Some(e) = halt {
                    return Err(e);
                }
                if seen.is_none() {
                    return Ok(None);
                }
            }
            _ => return Ok(None),
        }
        Ok(all)
    }
}

/// The parameters `f` reaches ([`scx_brep::Face::uv_reach_by`]) where it may run on past the box it is
/// stored with, which holds the surface over [`scx_brep::Face::uv_box`] alone: that is cut to the open
/// ends of the surface's domain, and at a net's period by a few roundings of its parameters, however
/// wide those are (rows `PF7782`, `PF9314`). `None` where the stored box holds the face.
///
/// Of the analytic surfaces only the sphere has a bounded direction that is cut there, at its poles. A
/// face past a pole goes no farther from it than its records and the zone, which the stored box is
/// grown by, and the pole is in the box.
///
/// perf: the loops' stored numbers read once for each side that was cut, and charged.
fn past_its_box(
    f: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, CreaseError> {
    if !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok(None);
    }
    let reach = f.uv_reach_by(|n| steps(n, budget, stop))?;
    Ok(reach.filter(|_| reach != f.uv_box()))
}

/// One unit of the budget, and whether the call is stopped.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), CreaseError> {
    steps(1, budget, stop)
}

/// `n` units of the budget, and whether the call is stopped.
fn steps(n: u64, budget: &mut Budget, stop: &Stop) -> Result<(), CreaseError> {
    stop.check().map_err(|_| CreaseError::Stopped)?;
    budget.charge(n).map_err(CreaseError::Exhausted)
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

/// The corners of the triangle [`cone_region`] sweeps, from the edge's start, and how far it backs
/// off both supports; `cone` is the round's cone's apex and axis ([`apex_axis`]). `None` where the
/// round has no section there.
fn cone_corners(r: &Round, (apex, w): (Point3, Vec3)) -> Option<(f64, [Vec3; 3])> {
    let [fa, fb] = r.feet;
    let (sa, sb) = (fa.length(), fb.length());
    let (ua, ub) = (unit(fa)?, unit(fb)?);
    // the corner point stays on the apex's far side along the cone's axis (a steep law leans
    // the axis towards the corner): within half the way there
    let base = (r.start - apex).dot(w);
    let lean = (ua + ub).dot(w);
    let mut e = 0.05 * sa.max(sb);
    if lean > 0.0 {
        e = e.min(0.5 * base / lean);
    }
    let tri = [
        (ua + ub) * -e,
        ua * (sa * (1.0 + e / sb)) - ub * e,
        ub * (sb * (1.0 + e / sa)) - ua * e,
    ];
    (e > 0.0).then_some((e, tri))
}

/// How far along the edge the line [`cone_region`] sweeps its corner `w` along, growing by `grow`,
/// meets the plane through `at` with the normal `normal`: `None` where the line runs along the plane
/// or meets it only past the apex.
fn cone_meets(r: &Round, (w, grow): (Vec3, f64), (at, normal): (Point3, Vec3)) -> Option<f64> {
    let den = (r.dir + w * grow).dot(normal);
    let x = (at - (r.start + w)).dot(normal) / den;
    (den.abs() > 1e-9 && x.is_finite() && r.scale(x) > 0.0).then_some(x)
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
    (cuts, walls): (&[Cut; 2], &[FillWall]),
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let doc = cx.doc;
    let [Some(ua), Some(_)] = r.feet.map(unit) else {
        return Ok(Err(RollWhy::Section));
    };
    let Some((apex, w, k)) = apex_axis(cone) else {
        return Ok(Err(RollWhy::NotExact));
    };
    let Some((e, tri)) = cone_corners(r, (apex, w)) else {
        return Ok(Err(RollWhy::Section));
    };
    // each corner's line along the edge, from the start, and where each end plane cuts it
    let mut corners = Vec::with_capacity(6);
    for c in cuts {
        for w in tri {
            let Some(x) = cone_meets(r, (w, grow), (c.at, c.normal)) else {
                return Ok(Err(RollWhy::Short { edge: r.edge }));
            };
            corners.push(r.start + w + (r.dir + w * grow) * x);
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
    let w_body = combined(&slab, &solid, BooleanOp::Subtract, budget, cx)?;
    let w_body = match region_behind(r, w_body, walls, body, budget, cx)? {
        Ok((w, _)) => w,
        Err(why) => return Ok(Err(why)),
    };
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
/// The foot `f` of what stands on the flat face a round rolls on ([`Foot`], row PF4003): the
/// pin's `P` of `wall_carried_down` (#30079), the body's slab from the face's plane up by the
/// foot's height, moved down by its depth through the round's band. `None` where nothing
/// stands there, or where what stands there is not upright (a face of the slab not a plane
/// along or square to the face's normal, nor a cylinder along it): the pin's plan asks the
/// walls to stand upright over the slab (`stands_upright`), else it has no plan.
fn carried_foot(
    body: &Brep,
    f: &Foot,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, CreaseError> {
    let Some(b) = body.bounding_box() else {
        return Ok(None);
    };
    let Some(e1) = unit(f.up.cross(Vec3::X)).or_else(|| unit(f.up.cross(Vec3::Y))) else {
        return Ok(None);
    };
    let e2 = f.up.cross(e1);
    // a square about the face's point past the body's extent
    let big = b.max_distance_to_point(f.level) + 1.0;
    let mut corners = Vec::with_capacity(8);
    for lift in [0.0, f.height] {
        for (s1, s2) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            corners.push(f.level + e1 * (s1 * big) + e2 * (s2 * big) + f.up * lift);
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
    let slab = polyhedron(&corners, &rings, cx)
        .map_err(CreaseError::Make)?
        .body;
    let above = combined(body, &slab, BooleanOp::Intersect, budget, cx)?;
    if above.faces().next().is_none() {
        return Ok(None);
    }
    let upright = above.faces().all(|face| match face.surface() {
        Surface::Plane(p) => {
            let n: Vec3 = p.frame().z().into();
            n.dot(f.up).abs() <= 1e-12 || n.cross(f.up).length() <= 1e-12
        }
        Surface::Cylinder(c) => Vec3::from(c.frame().z()).cross(f.up).length() <= 1e-12,
        _ => false,
    });
    if !upright {
        return Ok(None);
    }
    let mut draft = above.edit();
    if draft
        .transform(&Affine::translation(f.up * -f.depth), cx.doc)
        .is_err()
    {
        return Ok(None);
    }
    let Ok((moved, _)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some(moved))
}

/// `w` less the foot `p` carried down ([`carried_foot`]); `w` itself where their boxes are
/// apart (the Boolean would take nothing).
// perf: PF4003: one more Boolean per region of a chain under a foot (and the foot's own slab
// Boolean and move once per chain); taken only where the wall's face does not cover the band
// (refused before), 0.08x to 0.11x the pin's op on the 24512 D-wall cases.
fn less_foot(w: Brep, p: &Brep, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<Brep, CreaseError> {
    let (Some(a), Some(b)) = (w.bounding_box(), p.bounding_box()) else {
        return Ok(w);
    };
    if a.min_distance(&b) > 0.0 {
        return Ok(w);
    }
    combined(&w, p, BooleanOp::Subtract, budget, cx)
}

/// `w` cut to the side of the plane through `foot` that `n` points to, `e1` a unit direction in
/// the plane and `big` past the size of `w`.
pub(crate) fn keep_side(
    w: &Brep,
    foot: Point3,
    n: Vec3,
    e1: Vec3,
    big: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, CreaseError> {
    paid(budget, cx, |cx| half_of(w, foot, n, e1, big, cx))
}

/// The body of the operation `f`, run on what `budget` has left ([`nested`]).
///
/// # Errors
///
/// `f`'s, or a spent budget.
fn paid(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<Done<NoItems>, CreaseError>,
) -> Result<Brep, CreaseError> {
    nested(budget, cx, f).map(|d| d.body)
}

/// The body of `a` and `b` by `how` ([`paid`]).
fn combined(
    a: &Brep,
    b: &Brep,
    how: BooleanOp,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, CreaseError> {
    paid(budget, cx, |cx| {
        boolean(a, b, how, cx).map_err(CreaseError::Boolean)
    })
}

/// [`keep_side`], with the Boolean's report.
pub(crate) fn half_of(
    w: &Brep,
    foot: Point3,
    n: Vec3,
    e1: Vec3,
    big: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, CreaseError> {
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
    boolean(w, &half, BooleanOp::Intersect, cx).map_err(CreaseError::Boolean)
}

/// `w` kept on the material side of the cone about the line through `origin` along `axis`
/// of radius `size.0` at `origin` gaining `size.1` per length along `axis` (a cylinder for
/// 0), continued past `w`'s extent (up to its apex): `w` with the solid cone (`inside`) or
/// less it (a bore). Its seam ruling is put on the far side from `centre`, the turned round's.
fn keep_in_cone(
    w: &Brep,
    centre: Point3,
    origin: Point3,
    axis: Vec3,
    size: (f64, f64),
    inside: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, CreaseError> {
    let cut = cut_by_cone(w, centre, origin, axis, size, inside, budget, cx)?;
    Ok(cut.map_or_else(|| w.clone(), |d| d.body))
}

/// [`keep_in_cone`] with what the Boolean changed, the solid cone its second operand. `None` for a
/// region without a box, which stays as it is.
fn cut_by_cone(
    w: &Brep,
    centre: Point3,
    origin: Point3,
    axis: Vec3,
    size: (f64, f64),
    inside: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, CreaseError> {
    let (radius, tan) = size;
    let Some(b) = w.bounding_box() else {
        return Ok(None);
    };
    // the box's extent along the axis, from `origin`
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for q in b.corners() {
        let s = (q - origin).dot(axis);
        lo = lo.min(s);
        hi = hi.max(s);
    }
    let margin = 1.0 + (hi - lo);
    let (mut lo, mut hi) = (lo - margin, hi + margin);
    // a cone ends at its apex (its radius 0 exactly there)
    let apex = -radius / tan;
    let (mut r_lo, mut r_hi) = (radius + tan * lo, radius + tan * hi);
    if tan > 0.0 && lo <= apex {
        (lo, r_lo) = (apex, 0.0);
    } else if tan < 0.0 && hi >= apex {
        (hi, r_hi) = (apex, 0.0);
    }
    if hi <= lo {
        return Err(CreaseError::NoRound);
    }
    let away = centre - origin;
    let away = away - axis * away.dot(axis);
    let hint = unit(-away)
        .or_else(|| unit(axis.cross(Vec3::new(1.0, 0.0, 0.0))))
        .or_else(|| unit(axis.cross(Vec3::new(0.0, 1.0, 0.0))))
        .ok_or(CreaseError::NoRound)?;
    let frame = Frame::new(origin + axis * lo, axis, hint).ok_or(CreaseError::NoRound)?;
    let height = Length::from_mm(hi - lo);
    let solid = if tan == 0.0 {
        scx_make::cylinder(&frame, Length::from_mm(radius), height, cx)
            .map_err(CreaseError::Make)?
            .body
    } else {
        let radii = [Length::from_mm(r_lo), Length::from_mm(r_hi)];
        scx_make::cone(&frame, radii, height, cx)
            .map_err(CreaseError::Make)?
            .body
    };
    let op = if inside {
        BooleanOp::Intersect
    } else {
        BooleanOp::Subtract
    };
    nested(budget, cx, |cx| {
        boolean(w, &solid, op, cx).map_err(CreaseError::Boolean)
    })
    .map(Some)
}

/// A wall a concave turned round's rail runs past ([`fill_walls`]): its surface continued past
/// its face ([`Continued`]), and its face.
#[derive(Clone, Debug)]
struct FillWall {
    wall: Continued,
    face: FaceId,
    /// Where the wall alone, continued as its whole plane or cylinder, does not say what ends
    /// the round ([`fill_walls`]): the outline it is a side of, which is what the round is kept
    /// within, all its sides carried on together.
    within: Option<Arc<Outline>>,
}

/// The rim of a flat floor all the way round, each side's wall standing square to it, continued
/// up: a prism.
#[derive(Debug)]
struct Outline {
    region: Region,
    frame: Frame,
}

/// A wall's surface continued past its face, with its outward side (the pin's
/// `fillet_overflow::ContinuedWall`, #31695, #32764): a plane, or a cylinder or cone (which
/// continues as itself) about an axis along the turned round's.
#[derive(Clone, Copy, Debug)]
enum Continued {
    /// A plane through `at`, `normal` its unit normal away from the material.
    Plane { at: Point3, normal: Vec3 },
    /// A cone about the line through `origin` along the unit `axis`, of `radius` at `origin`
    /// and gaining `tan` (the tangent of its semi-angle) per length along `axis`: a cylinder
    /// for `tan = 0` (the pin's `ContinuedWall::Cone`, #32764). `inside` where the material
    /// lies inside it (an outer rim), not where outside (a bore).
    Cone {
        origin: Point3,
        axis: Vec3,
        radius: f64,
        tan: f64,
        inside: bool,
    },
}

impl Continued {
    /// The wall of face `g` continued past it: a plane, or a cylinder or cone whose axis runs
    /// along `along` (a unit vector); `None` for any other face (the pin's
    /// `ContinuedWall::of`, here kept to the walls square to the round's face).
    fn of(body: &Brep, g: FaceId, along: Vec3) -> Option<Self> {
        let face = body.face(g)?;
        // the axis, the radius at the frame's origin, the slope, and a point of the surface
        // with its normal there (on the nappe's side of positive radius)
        let (frame, axis, radius, tan, p, n) = match face.surface() {
            Surface::Plane(q) => {
                let normal = crate::runout::outward(body, g)?;
                return Some(Self::Plane {
                    at: q.frame().origin(),
                    normal,
                });
            }
            Surface::Cylinder(c) => {
                let uv = Point2::new(0.0, 0.0);
                let n = Vec3::from(c.normal(uv));
                let frame = *c.frame();
                (
                    frame,
                    Vec3::from(frame.z()),
                    c.radius().mm(),
                    0.0,
                    c.point(uv),
                    n,
                )
            }
            Surface::Cone(c) => {
                let (radius, tan) = (c.radius().mm(), c.slope());
                // the cone's height runs along its frame's z in its sense; a cone of radius 0
                // at the origin (its apex) is read a unit along its nappe
                let v = if radius > 0.0 { 0.0 } else { tan.signum() };
                let uv = Point2::new(0.0, v);
                let n = Vec3::from(c.normal(uv)?);
                let frame = *c.frame();
                let axis = Vec3::from(frame.z()) * c.sense().sign();
                (frame, axis, radius, tan, c.point(uv), n)
            }
            _ => return None,
        };
        if axis.cross(along).length() > crate::fill_past_rim::SQUARE {
            return None;
        }
        let w = p - frame.origin();
        let s = w.dot(axis);
        let radial = w - axis * s;
        let out = if face.shell(scx_brep::FaceSide::Front).region().is_solid() {
            -n
        } else {
            n
        };
        let dot = radial.dot(out);
        // (the point is on the cone's side of positive radius)
        let here = radius + tan * s;
        if dot == 0.0 || !(here.is_finite() && here > 0.0) {
            return None;
        }
        Some(Self::Cone {
            origin: frame.origin(),
            axis,
            radius,
            tan,
            inside: dot > 0.0,
        })
    }

    /// Whether the wall is ruled along its axis (a plane or a cylinder, not a cone): what a
    /// line round's wall must be to hold the edge's direction ([`line_fill_walls`]).
    fn ruled(&self) -> bool {
        match *self {
            Self::Plane { .. } => true,
            Self::Cone { tan, .. } => tan == 0.0,
        }
    }

    /// Whether the circle of centre `c` and radius `rho` in a plane square to `axis` (the
    /// round's) lies wholly on the material side of the wall, at least `tol` from it.
    fn behind(&self, c: Point3, rho: f64, axis: Vec3, tol: f64) -> bool {
        match *self {
            Self::Plane { at, normal } => {
                let along = normal.dot(axis);
                let across = (normal - axis * along).length();
                (c - at).dot(normal) + rho * across <= -tol
            }
            Self::Cone {
                origin,
                axis: a,
                radius,
                tan,
                inside,
            } => {
                // the circle's plane cuts the cone in the circle of radius `here`; the
                // circle's farthest (nearest) point from the axis lies `slant` times its
                // radial gap from the cone along the cone's normal (the pin's
                // `signed_outward_distance`)
                let w = c - origin;
                let s = w.dot(a);
                let d = (w - a * s).length();
                let here = radius + tan * s;
                let slant = (1.0 + tan * tan).sqrt();
                here > 0.0
                    && if inside {
                        (d + rho - here) / slant <= -tol
                    } else {
                        (here - (d - rho)) / slant <= -tol
                    }
            }
        }
    }

    /// [`Self::behind`] for the arc of that circle from `from` (a point on it) turned
    /// right-handed about `axis` through `sweep`, centre `c`: a plane's farthest point over
    /// the arc read in closed form (its ends, and the circle's farthest point where the arc
    /// holds it); a cone's read on the whole circle (sufficient).
    fn arc_behind(&self, c: Point3, from: Point3, axis: Vec3, sweep: f64, tol: f64) -> bool {
        let w = from - c;
        let rho = w.length();
        let Self::Plane { at, normal } = *self else {
            return self.behind(c, rho, axis, tol);
        };
        // the arc's height over the plane at `a`: k + p cos a + q sin a
        let k = (c - at).dot(normal);
        let (p, q) = (w.dot(normal), axis.cross(w).dot(normal));
        let at_angle = |a: f64| k + p * fmath::cos(a) + q * fmath::sin(a);
        let mut most = at_angle(0.0).max(at_angle(sweep));
        let peak = fmath::atan2(q, p).rem_euclid(core::f64::consts::TAU);
        if peak <= sweep {
            most = most.max(k + fmath::hypot(p, q));
        }
        most <= -tol
    }

    /// The wall's outward direction at `p` on it, in a plane square to its axis.
    fn outward_at(&self, p: Point3) -> Vec3 {
        match *self {
            Self::Plane { normal, .. } => normal,
            Self::Cone {
                origin,
                axis,
                inside,
                ..
            } => {
                let w = p - origin;
                let out = w - axis * w.dot(axis);
                let out = unit(out).unwrap_or(out);
                if inside { out } else { -out }
            }
        }
    }

    /// The line or circle the wall cuts the plane of `swath` in (square to the axis, through
    /// `on`), run along the edge `e` of the two; `None` where the wall is that plane, or the
    /// edge is a point.
    fn trace(
        &self,
        e: scx_brep::Edge<'_>,
        swath: &Swath,
        on: Point3,
        across: Vec3,
    ) -> Option<Trace> {
        let (a, b) = (e.start().point(), e.end().point());
        match *self {
            Self::Plane { normal, .. } => {
                if normal.cross(across).length() <= crate::fill_past_rim::SQUARE {
                    return None;
                }
                swath.line(a, b)
            }
            Self::Cone {
                origin,
                axis,
                radius,
                tan,
                ..
            } => {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let h = (on - origin).dot(axis);
                let mid = curve.point(0.5 * (interval.min() + interval.max()));
                let closed = e.start().id() == e.end().id();
                Some(swath.circle((origin + axis * h, radius + tan * h), [a, mid, b], closed))
            }
        }
    }

    /// Whether the wall faces away from the axis through `c` (a point of the round's floor) all
    /// along its rim `e`, run as `trace` in the floor: every ray from the axis leaves the floor
    /// where it crosses the rim.
    fn faces_out(&self, c: Point3, e: scx_brep::Edge<'_>, trace: &Trace, tol: f64) -> bool {
        match *self {
            Self::Plane { normal, .. } => (e.start().point() - c).dot(normal) > tol,
            Self::Cone { inside, .. } => trace.outward(inside).is_some_and(|d| d > tol),
        }
    }

    /// Whether the wall stands square to a face square to `axis`: a plane holding `axis`, a
    /// cylinder or cone about a line along it.
    fn square(&self, axis: Vec3) -> bool {
        match *self {
            Self::Plane { normal, .. } => normal.dot(axis).abs() <= crate::fill_past_rim::SQUARE,
            Self::Cone { axis: a, .. } => a.cross(axis).length() <= crate::fill_past_rim::SQUARE,
        }
    }
}

/// What a concave turned round's faces say of its fill ([`fill_walls`]).
enum Fill {
    /// The walls it is kept behind; none where its rail stays on its faces.
    Walls(Vec<FillWall>),
    /// Not the trim's to read: a neighbour's surface, or an end, whose rims are not read, and no
    /// rim of `Walls` or `Crossed` found.
    Unread,
    /// The round runs all the way round on its faces: no rim is reached.
    Stays,
    /// The round reaches a rim of this face, and what ends it there is not resolved.
    Crossed(FaceId),
}

/// How a rim the round reaches ends it ([`fill_walls`]); at least one of the two.
#[derive(Clone, Copy, Debug)]
struct EndsRound {
    /// Its wall's whole plane, cylinder or cone does.
    alone: bool,
    /// It does as a side of the floor's outline: its wall stands square and is ruled, and faces
    /// away from the round's axis all along the rim.
    side: bool,
}

/// What an edge of the round's face says of the round ([`rim_wall`]).
enum RimWall {
    Clear,
    /// It ends the round, by its wall continued alone or as a side of the floor's outline.
    Wall(FillWall, EndsRound),
    Unread,
    Crossed,
}

/// The walls that trim a concave turned round whose rail runs off its face (row PF2225, the
/// pin's `concave_blend_walls_past`, #28050): on each of the round's faces that is a plane
/// square to the axis, the other face across each edge the round reaches there. Reached is read
/// from the edge itself, not from its neighbour's surface continued: some of the edge lies in
/// the part of the face between the round's edge and its rail ([`Swath`]), whether the rail
/// crosses it or passes wholly beyond it. A roof strip whose plane, continued, cuts the rail far
/// from the strip ends nothing (row PF6346). Past an arc's end that part runs on to the end's
/// own rim where that leans out ([`ends_run_out`]).
///
/// Each such wall is a plane, square to the face or leaning (row PF10754: a plate with drafted sides), or a cylinder about a line along the axis (row
/// PF3042, the pin's #31695: a boss's foot running out over a round disc's rim) or a cone about
/// one (row PF4580, the pin's #32764: the disc's wall leaning), the edge's circle lies wholly
/// behind it (so the rim is convex and the round stands on the face where it starts), and what
/// the wall, continued, cuts off the round lies past a real rim all along ([`rim_ends`]). The
/// round is then the whole ring less what lies past the walls, continued up into the void. As
/// in the pin, the other foot may meet a wall continued (a cone leaning in over the face reaches
/// the boss above it): what lies past the wall is taken off there too.
///
/// Where a wall alone does not say it (row PF9584: a plate's side that runs on into its corner's
/// arc, whose whole cylinder does not hold the boss), but every rim reached is a side whose wall
/// stands square to the face and faces away from the axis, every ray from the axis leaves the
/// face at the rim it crosses, once. What lies past the rims is then what lies outside the face's
/// outline, and the round is the ring kept within the outline continued up ([`Outline`]): the
/// same solid wherever both readings hold. The rims are those of one loop: what lies past an opening's
/// rim is not outside the outline, so its wall must say it alone, and cuts by itself
/// ([`kept_behind`]). Only for a round that runs all the way round, or an
/// arc that runs on at both ends into the next of its chain (row PF10754), whose part of the ring lies
/// between two planes through the axis: another arc's end is another face's to cut. A rim reached that is neither is [`Fill::Crossed`]: no
/// route builds the round as if it stayed on the face.
///
/// The pin decides per rail end where its trace leaves the face, and tries the trimmed
/// round first, then (on any failure) the untrimmed one; here the walls are read from the
/// face's own edges up front and the trimmed round is the only one taken (no retry).
///
/// **Another foot** (row `PF10873`, Brett D97). A rim across which the floor runs on up into
/// another blend (the contact line of another boss's foot, which the plan read,
/// [`crate::foot_on_foot::Beside::rims`]) ends nothing: the material goes
/// on under it. The ring is joined to the body whole there, so the two blends meet in the line where
/// their surfaces cross, sharp, and the material added is both rings together; the ball is not
/// rolled over the other blend. So does the circle of a foot blended in the same call. The floor's sides beside such a rim are carried on under it
/// ([`crate::fill_past_rim::outline_at`]). Where the body has no such side there, the ring stands out of it,
/// and is refused ([`sides::lips`]). The ring may pass the other blend and run up the wall above it: the same
/// union, in the same line run on.
///
/// # Errors
///
/// A spent budget and a stop.
fn fill_walls(
    body: &Brep,
    (plan, blended): (&Plan, &Blended),
    r: &Round,
    joins: &BTreeSet<VertexId>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fill, InsertError> {
    let Some(t) = r.turned else {
        return Ok(Fill::Unread);
    };
    // the rims of a foot's floor that end nothing for it
    let none = BTreeSet::new();
    let up = plan.foot(r.chain).map_or(&none, Beside::rims);
    let mut paced = Paced::default();
    // a turn the outline alone may end: the whole of it, or an arc that runs on at both ends into
    // the next of its chain, which ends it on a plane through the axis (row PF10754)
    let runs_on = t.whole || r.ends.iter().all(|v| joins.contains(v));
    let mut walls: Vec<FillWall> = Vec::new();
    let mut unread = false;
    let mut walled = None;
    for (f, foot) in r.faces.iter().zip(&r.feet) {
        let Some(face) = body.face(*f) else {
            return Ok(Fill::Unread);
        };
        let Surface::Plane(p) = face.surface() else {
            continue;
        };
        if Vec3::from(p.frame().z()).cross(t.axis).length() > crate::fill_past_rim::SQUARE {
            continue;
        }
        let rail = r.start + *foot;
        let centre = t.centre + t.axis * (rail - t.centre).dot(t.axis);
        let sweep = (!t.whole).then_some(t.sweep);
        let Some(swath) = Swath::new(centre, t.axis, (r.start, rail), sweep, tol) else {
            unread = true;
            continue;
        };
        let (swath, ends_read) = ends_run_out(body, blended, *f, r, &t, swath);
        let mut reached: Vec<(EdgeId, FillWall, EndsRound)> = Vec::new();
        let mut over = false;
        for u in face.uses() {
            paced.pay::<InsertError>(1, budget, stop)?;
            let e = u.record().edge;
            // an arc's: an edge of the face at either of the arc's ends is that end's (the
            // turn or end face there cuts the region, [`end_cut`]), not a wall the rail
            // runs past (row PF6346: a box's upright edge where two foot rounds turn)
            if e == r.edge || !t.whole && at_ends(body, r, e) {
                continue;
            }
            if up.contains(&e) {
                over |= (body.edge(e)).is_some_and(|x| !rim_clear(x, &swath, t.axis));
                continue;
            }
            match rim_wall(body, *f, e, r, (&t, runs_on), &swath, tol) {
                // an end not read: a rim anywhere in the ring may be reached past it
                RimWall::Clear if !ends_read => {
                    unread |= !matches!(
                        rim_wall(body, *f, e, r, (&t, runs_on), &swath.ring(), tol),
                        RimWall::Clear
                    );
                }
                RimWall::Clear => {}
                RimWall::Unread => unread = true,
                // the insert's to close, with the End it is part of
                RimWall::Crossed if end_runs_on(body, plan, *f, r, e, t.axis) => unread = true,
                RimWall::Crossed => return Ok(Fill::Crossed(*f)),
                RimWall::Wall(w, ends) => {
                    walled = Some(*f);
                    reached.push((e, w, ends));
                }
            }
        }
        if over {
            walled = Some(*f);
        }
        let up = if over { up } else { &none };
        let reach = (rail - centre).length() + tol;
        let mut halt: Option<InsertError> = None;
        let mut step = || {
            let paid = paced.pay::<InsertError>(1, budget, stop);
            paid.map_err(|e| halt = Some(e)).ok()
        };
        let kept = kept_behind(body, *f, reached, (up, reach), r, &t, &mut step);
        let (kept, on) = kept.map_or((None, Vec::new()), |(k, on)| (Some(k), on));
        if let Some(e) = halt {
            return Err(e);
        }
        let Some(reached) = kept else {
            return Ok(Fill::Crossed(*f));
        };
        // the outline is carried on from the sides beside the rims left out: taken only where the body's
        // walls under those blends are those sides
        if over
            && let Some(section) = plan.foot(r.chain).and_then(Beside::section)
            && !section.is_told::<InsertError>(
                body,
                (*f, up),
                &on,
                (&swath, t.axis),
                &mut paced,
                budget,
                stop,
            )?
        {
            return Ok(Fill::Crossed(*f));
        }
        for w in reached {
            let same = |x: &FillWall| {
                x.face == w.face
                    && x.within.as_ref().map(Arc::as_ptr) == w.within.as_ref().map(Arc::as_ptr)
            };
            if !walls.iter().any(same) {
                walls.push(w);
            }
        }
    }
    Ok(match walled {
        // a wall it reaches beside a rim not read: what ends the round is not known
        Some(f) if unread => Fill::Crossed(f),
        _ if unread => Fill::Unread,
        // an arc whose rail stays on its face between its ends has no wall: its region is turned
        // as any other's, beside a round of the plan that has (row PF6346)
        None if t.whole => Fill::Stays,
        _ => Fill::Walls(walls),
    })
}

/// The chains the overflows of a plan name.
pub(crate) struct Named {
    /// Those with an overflow of any kind.
    any: BTreeSet<usize>,
    /// Those off a face from the start.
    off: BTreeSet<usize>,
}

impl Named {
    pub(crate) fn of(
        plan: &Plan,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let (mut any, mut off) = (BTreeSet::new(), BTreeSet::new());
        for o in plan.overflows() {
            paced.pay::<InsertError>(1, budget, stop)?;
            any.insert(overflow_chain(o));
            if let Overflow::Off { chain, .. } = o {
                off.insert(*chain);
            }
        }
        Ok(Self { any, off })
    }
}

/// Row `PF11330`: whether the turned round `r` is past no rim of its flat faces by the resolution or
/// more ([`Swath::clears`]): the document's own, not `tol`, by which the swath is grown. A rail that touches one at the most stays on its face, and the touch is the insert's
/// to make (`Insert::touches_at_ends`, row `PF11009`), for an arc of a ring as for a whole one. The
/// ring kept behind such a wall would be cut along no width. `false` where a rim or an end is not read.
///
/// # Errors
///
/// A spent budget and a stop.
fn only_touches(
    body: &Brep,
    blended: &Blended,
    r: &Round,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let Some(t) = r.turned else {
        return Ok(false);
    };
    for (f, foot) in r.faces.iter().zip(&r.feet) {
        let Some(face) = body.face(*f) else {
            return Ok(false);
        };
        let Surface::Plane(p) = face.surface() else {
            continue;
        };
        if Vec3::from(p.frame().z()).cross(t.axis).length() > crate::fill_past_rim::SQUARE {
            continue;
        }
        let rail = r.start + *foot;
        let centre = t.centre + t.axis * (rail - t.centre).dot(t.axis);
        let sweep = (!t.whole).then_some(t.sweep);
        let Some(swath) = Swath::new(centre, t.axis, (r.start, rail), sweep, tol) else {
            return Ok(false);
        };
        // the walk of the face's rims in `ends_run_out`, which a whole ring has none of
        if !t.whole {
            for _ in face.uses() {
                crate::insert::spend(budget, cx.stop)?;
            }
        }
        let (swath, true) = ends_run_out(body, blended, *f, r, &t, swath) else {
            return Ok(false);
        };
        let radii = [r.start, rail].map(|p| (p - centre).length());
        for u in face.uses() {
            crate::insert::spend(budget, cx.stop)?;
            let e = u.record().edge;
            if e == r.edge || !t.whole && at_ends(body, r, e) {
                continue;
            }
            let rim = body.edge(e).and_then(|x| rim_trace(x, &swath, t.axis));
            if !rim.is_some_and(|x| swath.clears(&x, radii, zone)) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The links of a plan by the edges they round, and by the faces those bound: each chain's edges and each
/// face's rims are read once.
pub(crate) struct Links<'a> {
    body: &'a Brep,
    /// The chain and link of each edge; empty for a plan with no round off its face.
    of: BTreeMap<EdgeId, Vec<(usize, usize)>>,
    /// The links with an edge on each face asked of, by chain.
    on: BTreeMap<FaceId, BTreeMap<usize, BTreeSet<usize>>>,
}

impl<'a> Links<'a> {
    pub(crate) fn of(
        body: &'a Brep,
        plan: &Plan,
        named: &Named,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut of: BTreeMap<EdgeId, Vec<(usize, usize)>> = BTreeMap::new();
        let chains = plan.chains().iter().enumerate();
        for (c, planned) in chains.filter(|_| !named.off.is_empty()) {
            for (l, link) in planned.chain().links().iter().enumerate() {
                for e in link.pieces().iter() {
                    paced.pay::<InsertError>(1, budget, stop)?;
                    of.entry(e).or_default().push((c, l));
                }
            }
        }
        let on = BTreeMap::new();
        Ok(Self { body, of, on })
    }

    /// The first chain that rounds another edge of `face`, which the round of `edge` in `chain` is off, by a
    /// link that does not hold `edge`; not one of two feet known to meet, or to lie apart on their
    /// floor, where the regions are added (`fill`, row `PF10873`). Only chains past `after` are asked: a
    /// search goes on from the last one found.
    pub(crate) fn near(
        &mut self,
        plan: &Plan,
        (chain, edge, face): (usize, EdgeId, FaceId),
        (fill, tol, after): (bool, f64, Option<usize>),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, InsertError> {
        if !self.on.contains_key(&face) {
            let mut links: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
            for u in (self.body.face(face).into_iter()).flat_map(scx_brep::Face::uses) {
                paced.pay::<InsertError>(1, budget, stop)?;
                for (c, l) in self.of.get(&u.record().edge).into_iter().flatten() {
                    links.entry(*c).or_default().insert(*l);
                }
            }
            self.on.insert(face, links);
        }
        let own = self.of.get(&edge);
        let from = after.map_or(Bound::Unbounded, Bound::Excluded);
        let on = self.on.get(&face).into_iter();
        for (c, links) in on.flat_map(|on| on.range((from, Bound::Unbounded))) {
            paced.pay::<InsertError>(1, budget, stop)?;
            if *c == chain {
                continue;
            }
            if fill
                && let (Some(foot), Some(with)) = (plan.foot(chain), plan.foot(*c))
                && foot.settled(*c, with, tol)
            {
                continue;
            }
            for l in links {
                paced.pay::<InsertError>(1, budget, stop)?;
                if !own.is_some_and(|own| own.contains(&(*c, *l))) {
                    return Ok(Some(*c));
                }
            }
        }
        Ok(None)
    }
}

/// Whether every rim of the flat face `face` was read for the whole of `chain` ([`fill_walls`]): a closed
/// chain of circles only, each piece's round turned on it.
fn rims_all_read(
    body: &Brep,
    plan: &Plan,
    (chain, face): (usize, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(chain) = plan.chains().get(chain).map(crate::Planned::chain) else {
        return Ok(false);
    };
    let flat = matches!(
        body.face(face).map(scx_brep::Face::surface),
        Some(Surface::Plane(_))
    );
    if !flat || !chain.is_closed() {
        return Ok(false);
    }
    let mut paced = Paced::default();
    for e in chain.links().iter().flat_map(|l| l.pieces().iter()) {
        paced.pay::<InsertError>(1, budget, stop)?;
        let Some(EdgeShape::Curve {
            curve: Curve::Circle(_),
            ..
        }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
    }
    Ok(true)
}

/// The walls of the rims of the flat face `f` a turned round reaches (`reached`), each with what
/// the round is kept behind it by ([`FillWall::within`]). Where a wall alone does not say it, the
/// loop its rim lies on does, for the rims of that loop, all of them its sides; a rim of another loop
/// (an opening in the face) is none of that prism's, and ends the round by its own wall. `None` where a
/// rim is ended by neither. `up`: the rims that end nothing where it reaches one of them ([`Beside::rims`]), and how far from its
/// axis the round reaches. Where one lies on a loop with other rims, that loop says it: past the rim the
/// round is over sides that are no rims of the face.
fn kept_behind(
    body: &Brep,
    f: FaceId,
    reached: Vec<(EdgeId, FillWall, EndsRound)>,
    up: (&BTreeSet<EdgeId>, f64),
    r: &Round,
    t: &Turned,
    step: &mut dyn FnMut() -> Option<()>,
) -> Option<(Vec<FillWall>, Vec<CarriedOn>)> {
    let not_alone = reached.iter().find(|(.., ends)| !ends.alone).map(|x| x.0);
    let Some(shared) = up_beside_sides(body, f, up.0, step).ok()?.or(not_alone) else {
        let walls = reached.into_iter().map(|(_, w, _)| w).collect();
        return Some((walls, Vec::new()));
    };
    let (outline, along, lines) = outline_of(body, f, shared, up, r, t, step)?;
    let outline = Arc::new(outline);
    let on: BTreeSet<EdgeId> = along.iter().copied().collect();
    let mut kept: Option<Vec<FillWall>> = reached
        .into_iter()
        .map(|(rim, mut wall, ends)| {
            let on_loop = on.contains(&rim);
            if on_loop {
                wall.within = Some(Arc::clone(&outline));
            }
            (if on_loop { ends.side } else { ends.alone }).then_some(wall)
        })
        .collect();
    // no side reached before the rims that end nothing: the outline holds the round past them
    if let Some(kept) = kept
        .as_mut()
        .filter(|k| k.iter().all(|w| w.within.is_none()))
    {
        let side = |e: &EdgeId| {
            let mut across = body.edge(*e)?.fins().map(|x| x.face).filter(|g| *g != f);
            let face = across.next()?;
            let wall = Continued::of(body, face, t.axis)?;
            Some(FillWall {
                wall,
                face,
                within: Some(Arc::clone(&outline)),
            })
        };
        kept.push(along.iter().filter(|e| !up.0.contains(e)).find_map(side)?);
    }
    Some((kept?, lines))
}

/// The first of the rims `up` of `f` that lies on a loop with rims not among them, if any.
///
/// # Errors
///
/// `step` is halted.
fn up_beside_sides(
    body: &Brep,
    f: FaceId,
    up: &BTreeSet<EdgeId>,
    step: &mut dyn FnMut() -> Option<()>,
) -> Result<Option<EdgeId>, ()> {
    if up.is_empty() {
        return Ok(None);
    }
    for l in body.face(f).into_iter().flat_map(scx_brep::Face::loops) {
        let (mut first, mut sides) = (None, false);
        for u in l.uses() {
            step().ok_or(())?;
            let e = u.record().edge;
            if up.contains(&e) {
                first = first.or(Some(e));
            } else {
                sides = true;
            }
        }
        if sides && first.is_some() {
            return Ok(first);
        }
    }
    Ok(None)
}

/// The outline of the flat face `f` whose rim `rim` a turned round reaches, where it holds the
/// round's edge (not a hole of the face), and the edges it runs along.
fn outline_of(
    body: &Brep,
    f: FaceId,
    rim: EdgeId,
    up: (&BTreeSet<EdgeId>, f64),
    r: &Round,
    t: &Turned,
    step: &mut dyn FnMut() -> Option<()>,
) -> Option<(Outline, Vec<EdgeId>, Vec<CarriedOn>)> {
    let frame = crate::fill_past_rim::frame_square_to(t.centre, t.axis)?;
    let (region, along, on) = crate::fill_past_rim::outline_at(body, &[f], rim, &frame, up, step)?;
    let start = crate::fill_past_rim::seen(&frame, r.start);
    matches!(region.classify(start), Ok(Place::Inside)).then_some((
        Outline { region, frame },
        along,
        on,
    ))
}

/// Whether the rim `e` of the arc's face `f` is one its End runs on into: the rim `n` of `f` at a
/// vertex where the arc's chain ends ([`CornerKind::End`]) meets `e` at its other end, the two
/// run on into each other there without turning, and so do the walls standing on them
/// ([`walls_run_on`]). The end's face and the wall across `e` are then one smooth wall, and the
/// insert closes the round on it, as at a ledge's cliff (row PF901: the bore runs on into the
/// flat wall over it). The rims alone do not say so: a wall leaning off the bore's side has the
/// same rim as an upright one (t2 1222bA). A rim that turns off the end's (row PF6346, t2
/// 1221zzVW), or stands anywhere else, is none of the end's.
fn end_runs_on(body: &Brep, plan: &Plan, f: FaceId, r: &Round, e: EdgeId, axis: Vec3) -> bool {
    let (Some(face), Some(rim)) = (body.face(f), body.edge(e)) else {
        return false;
    };
    let ends_at = |v: VertexId| {
        plan.corner(v)
            .is_some_and(|c| matches!(c.kind(), CornerKind::End(_)))
    };
    face.uses().map(|u| u.record().edge).any(|n| {
        if n == r.edge || n == e {
            return false;
        }
        let Some([a, b]) = body.edge(n).map(scx_brep::Edge::ends) else {
            return false;
        };
        [(a, b), (b, a)].into_iter().any(|(v, w)| {
            r.ends.contains(&v)
                && ends_at(v)
                && rim.ends().contains(&w)
                && match (
                    crate::runout::leaving(body, n, w),
                    crate::runout::leaving(body, e, w),
                ) {
                    (Some(p), Some(q)) => {
                        p.dot(q) < 0.0 && p.cross(q).length() <= crate::fill_past_rim::SQUARE
                    }
                    _ => false,
                }
                && walls_run_on(body, f, [n, e], w, axis)
        })
    })
}

/// Whether the walls across the rims `n` and `e` of `f`, which meet at `w`, run on smoothly into
/// each other along a generator they share: each is ruled along `axis` (a plane or a cylinder,
/// [`Continued`]), an edge from `w` along `axis` parts the two, and their outward normals at `w`
/// agree. A wall so ruled has one normal all along that edge, so they agree on the whole of it.
/// `false` where any of it is not read, a cone or a leaning plane included.
fn walls_run_on(body: &Brep, f: FaceId, [n, e]: [EdgeId; 2], w: VertexId, axis: Vec3) -> bool {
    let across = |x: EdgeId| {
        let mut faces = body.edge(x)?.fins().map(|x| x.face).filter(|&g| g != f);
        let (g, None) = (faces.next()?, faces.next()) else {
            return None;
        };
        let wall = Continued::of(body, g, axis)?;
        (wall.ruled() && wall.square(axis)).then_some((g, wall))
    };
    let (Some((g, one)), Some((h, other)), Some(at)) = (
        across(n),
        across(e),
        body.vertex(w).map(scx_brep::Vertex::point),
    ) else {
        return false;
    };
    let shared = body.edges().any(|x| {
        x.ends().contains(&w)
            && x.fins().any(|u| u.face == g)
            && x.fins().any(|u| u.face == h)
            && x.fins().all(|u| u.face == g || u.face == h)
            && crate::runout::leaving(body, x.id(), w)
                .is_some_and(|d| d.cross(axis).length() <= crate::fill_past_rim::SQUARE)
    });
    let (p, q) = (one.outward_at(at), other.outward_at(at));
    g != h && shared && p.dot(q) > 0.0 && p.cross(q).length() <= crate::fill_past_rim::SQUARE
}

/// Whether the edge `e` ends at either end of `r`'s edge.
fn at_ends(body: &Brep, r: &Round, e: EdgeId) -> bool {
    body.edge(e)
        .is_some_and(|x| x.ends().iter().any(|v| r.ends.contains(v)))
}

/// What a plan blends, looked up by every rim of a round's face ([`ends_run_out`]): read off the plan
/// once, or each rim searches every chain.
#[derive(Default)]
struct Blended {
    edges: BTreeSet<EdgeId>,
    /// The vertices where a chain runs on smoothly into the next.
    smooth: BTreeSet<VertexId>,
}

impl Blended {
    /// Each edge and each corner of `plan` is paid for as it is read.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn of(plan: &Plan, budget: &mut Budget, stop: &Stop) -> Result<Self, InsertError> {
        let mut edges = BTreeSet::new();
        for l in plan.chains().iter().flat_map(|p| p.chain().links()) {
            for e in l.pieces().iter() {
                crate::insert::spend(budget, stop)?;
                edges.insert(e);
            }
        }
        let mut smooth = BTreeSet::new();
        for c in plan.corners() {
            crate::insert::spend(budget, stop)?;
            if matches!(c.kind(), CornerKind::Join(_)) {
                smooth.insert(c.vertex());
            }
        }
        Ok(Self { edges, smooth })
    }
}

/// `swath` on `f` run on past each end of the arc to the face's own rim there, continued
/// ([`Swath::run_out`]): the end's cut leaves the round whole up to it, over a part of the face
/// past the sweep where the rim leans out. `false` where an end's rim is not a line read from
/// its neighbour, or is blended too and turns there: the round runs on up to the two rounds'
/// mitre, which is not read here. Where the chain runs on smoothly into it the round ends at
/// the ray.
fn ends_run_out(
    body: &Brep,
    blended: &Blended,
    f: FaceId,
    r: &Round,
    t: &Turned,
    mut swath: Swath,
) -> (Swath, bool) {
    if t.whole {
        return (swath, true);
    }
    let mut read = true;
    let uses = body.face(f).into_iter().flat_map(scx_brep::Face::uses);
    for edge in uses.filter_map(|u| body.edge(u.record().edge)) {
        if edge.id() == r.edge {
            continue;
        }
        if blended.edges.contains(&edge.id()) {
            let turns = |v: &VertexId| !blended.smooth.contains(v);
            read &= !r.ends.iter().any(|v| edge.ends().contains(v) && turns(v));
            continue;
        }
        for (k, v) in r.ends.iter().enumerate() {
            let [a, b] = edge.ends();
            let (at, to) = match (a == *v, b == *v) {
                (true, false) => (edge.start(), edge.end()),
                (false, true) => (edge.end(), edge.start()),
                (true, true) => {
                    read = false;
                    continue;
                }
                (false, false) => continue,
            };
            let flat = edge.fins().filter(|x| x.face != f).all(|x| {
                matches!(Continued::of(body, x.face, t.axis), Some(Continued::Plane { normal, .. })
                    if normal.cross(t.axis).length() > crate::fill_past_rim::SQUARE)
            });
            let out = flat
                .then(|| swath.line(at.point(), to.point()))
                .flatten()
                .and_then(|l| swath.run_out(k, &l));
            match out {
                Some(s) => swath = s,
                None => read = false,
            }
        }
    }
    (swath, read)
}

/// Whether the rim `e`, a line or a circle in the plane of `swath` (square to `axis`), stays outside
/// it.
pub(crate) fn rim_clear(e: scx_brep::Edge<'_>, swath: &Swath, axis: Vec3) -> bool {
    rim_trace(e, swath, axis).is_some_and(|t| matches!(swath.met(&t), Rim::Clear))
}

/// The rim `e` in the plane of `swath` (square to `axis`); `None` for any but a line or a circle in it.
fn rim_trace(e: scx_brep::Edge<'_>, swath: &Swath, axis: Vec3) -> Option<Trace> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let ends = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
    let [a, _, b] = ends;
    match curve {
        Curve::Line(_) => swath.line(a, b),
        Curve::Circle(c)
            if Vec3::from(c.frame().z()).cross(axis).length() <= crate::fill_past_rim::SQUARE =>
        {
            let closed = e.start().id() == e.end().id();
            Some(swath.circle((c.frame().origin(), c.radius().mm()), ends, closed))
        }
        _ => None,
    }
}

/// What the edge `e` of the round's face `f` is to the round over `swath` ([`fill_walls`]);
/// `runs_on` whether the turn ends nowhere but where another round of its chain goes on.
fn rim_wall(
    body: &Brep,
    f: FaceId,
    e: EdgeId,
    r: &Round,
    (t, runs_on): (&Turned, bool),
    swath: &Swath,
    tol: f64,
) -> RimWall {
    let Some(edge) = body.edge(e) else {
        return RimWall::Unread;
    };
    let mut found = RimWall::Clear;
    for g in edge.fins().map(|x| x.face).filter(|&g| g != f) {
        // a plane, or a cylinder or cone along the axis (the pin's #31695, #32764); any other
        // face across is not read
        let Some((wall, trace)) = Continued::of(body, g, t.axis)
            .and_then(|w| Some((w, w.trace(edge, swath, r.start, t.axis)?)))
        else {
            // a wall not read ends nothing where the rim itself, a line or a circle, stays outside
            // (row PF9584: the contact of another boss's foot round, on a torus)
            if rim_clear(edge, swath, t.axis) {
                continue;
            }
            return RimWall::Unread;
        };
        let met = match swath.met(&trace) {
            Rim::Clear => continue,
            Rim::Met(m) => Some(m),
            // its line or circle enters the swath elsewhere too: the wall alone does not say
            Rim::Apart => None,
        };
        // the edge's circle, over an arc's sweep only (row PF6346)
        let c = t.centre + t.axis * (r.start - t.centre).dot(t.axis);
        let behind = if t.whole {
            wall.behind(c, (r.start - c).length(), t.axis, tol)
        } else {
            wall.arc_behind(c, r.start, t.axis, t.sweep, tol)
        };
        let ended = met.is_some_and(|met| {
            met.past.into_iter().enumerate().all(|(end, past)| {
                past.is_none_or(|past| {
                    let v = if end == 0 { edge.start() } else { edge.end() };
                    let leaving = swath.leaving(&trace, end);
                    rim_ends(body, f, e, v.id(), (leaving, past), t.axis, tol) == Some(true)
                })
            })
        });
        let square = wall.square(t.axis);
        let ends = EndsRound {
            alone: (square || matches!(wall, Continued::Plane { .. })) && behind && ended,
            side: square && runs_on && wall.ruled() && wall.faces_out(c, edge, &trace, tol),
        };
        if !ends.alone && !ends.side {
            return RimWall::Crossed;
        }
        found = RimWall::Wall(
            FillWall {
                wall,
                face: g,
                within: None,
            },
            ends,
        );
    }
    found
}

/// Whether the rim `e` of face `f` ends at its vertex `v` where the face does: the line or
/// circle it lies on, run on from `v` in the direction `leaving` as far as `past`, lies past
/// the face across the rim's one next edge there, continued. So a wall continued beyond the end
/// of its own rim takes off only what the next wall takes off too (or what the end face takes
/// off, where the next edge is the round's end's). At a corner turned into the face (a valley in
/// a roof) the wall continued would cut the round where the face runs on under it. `None` where
/// the next edge or the face across it is not read.
fn rim_ends(
    body: &Brep,
    f: FaceId,
    e: EdgeId,
    v: VertexId,
    (leaving, past): (Vec3, Point3),
    axis: Vec3,
    tol: f64,
) -> Option<bool> {
    let mut nexts = body
        .face(f)?
        .uses()
        .map(|u| u.record().edge)
        .filter(|&u| u != e && body.edge(u).is_some_and(|x| x.ends().contains(&v)));
    let (next, None) = (nexts.next()?, nexts.next()) else {
        return None;
    };
    let mut across = body.edge(next)?.fins().map(|x| x.face).filter(|&g| g != f);
    let (g, None) = (across.next()?, across.next()) else {
        return None;
    };
    let wall = Continued::of(body, g, axis)?;
    let at = body.vertex(v)?.point();
    Some(
        leaving.dot(wall.outward_at(at)) >= -crate::fill_past_rim::SQUARE
            && !wall.behind(past, 0.0, axis, tol),
    )
}

/// Row `PF4458`: the walls that trim a concave line round whose rail runs off its face
/// across a convex rim, the pin's `ContinuedWall` past that rim (SMLib fills the region up to
/// the face's end continued, the pin's
/// `a_two_distance_chamfer_by_a_wall_runs_on_past_the_tops_end`): on each of the round's
/// faces that is a plane, every other face across one of its edges whose surface, continued
/// ([`Continued`]) and holding the edge's direction, the rail's line reaches past. The edge's
/// line and the other foot's lie wholly behind each such wall (the rim is convex and the
/// round stands on the face where it starts), and the region is kept behind them, continued
/// up into the void. A face across that does not hold the edge's direction trims the region too
/// where it is a hollow cylinder square to the round's face whose rim runs along all that the
/// rail passes ([`square_rim`]: a wall's dished top); any other such face is an end's, which
/// the end cuts take. `None` (the region as before) where a wall the rail reaches is not so,
/// or no wall is reached. As [`fill_walls`], read up front from the face's own edges: no
/// retry.
fn line_fill_walls(body: &Brep, r: &Round, tol: f64) -> Option<Vec<FillWall>> {
    if r.turned.is_some() {
        return None;
    }
    let mut walls: Vec<FillWall> = Vec::new();
    for (k, f) in r.faces.iter().enumerate() {
        let face = body.face(*f)?;
        // (a flat that lands past the rim ends there: [`landing`])
        if !matches!(face.surface(), Surface::Plane(_)) || r.landed.get(k)?.end().is_some() {
            continue;
        }
        let rail = r.start + r.feet.get(k).copied()?;
        let other = r.start + r.feet.get(1 - k).copied()?;
        for u in face.uses() {
            let e = u.record().edge;
            if e == r.edge {
                continue;
            }
            for g in body.edge(e)?.fins().map(|x| x.face) {
                if g == *f || walls.iter().any(|w| w.face == g) {
                    continue;
                }
                // a dished rim the rail crosses, or may (row PF7802, pin #37816)
                match square_rim(body, r, k, (e, g), tol) {
                    Some(SquareRim::Clear) => continue,
                    Some(SquareRim::Wall(w)) => {
                        walls.push(w);
                        continue;
                    }
                    None => {}
                }
                // (a cone does not hold the edge's direction: not read, the region as before)
                let wall = Continued::of(body, g, r.dir).filter(Continued::ruled);
                // an end face (across the edge's end): the end cuts take it
                if wall.is_some_and(|w| !w.square(r.dir)) {
                    continue;
                }
                if wall.is_some_and(|w| w.behind(rail, 0.0, r.dir, tol)) {
                    continue;
                }
                let wall = wall?;
                if !wall.behind(r.start, 0.0, r.dir, tol) || !wall.behind(other, 0.0, r.dir, tol) {
                    return None;
                }
                // the rail nowhere on the face, past a rim along the edge's whole length (the
                // case the pin fills over the face, its rims read by
                // [`crate::rims::rims_of_face`]; here wider: a face with another concave edge
                // is filled too, where the pin refuses, row PF4500). Past a shorter rim the rail runs off the
                // face and back onto it, which the pin trims by the walls of the rims it
                // crosses (`concave_blend_walls_past`), not by this one: the region as before
                // (row PF4521: a notched floor's back wall cut the fill over the whole edge)
                if !runs_along(body, e, r, tol)? {
                    return None;
                }
                walls.push(FillWall {
                    wall,
                    face: g,
                    within: None,
                });
            }
        }
    }
    (!walls.is_empty()).then_some(walls)
}

/// Whether the rail of the concave blend of `edge`, in `chain`, runs off the face `f` over a rim the
/// blend is kept under whole ([`square_rim`]: a wall's dished top), so the crease trim takes it. A
/// class that refuses every concave blend past its face does not (scx issue 1189).
///
/// # Errors
///
/// As [`section`].
pub(crate) fn under_dished_top(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    (chain, edge, f): (usize, EdgeId, FaceId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(planned) = plan.chains().get(chain) else {
        return Ok(false);
    };
    let (Some(ask), Bend::Concave) = (asks.get(planned.ask()), planned.bend()) else {
        return Ok(false);
    };
    // a law is read as its one size: reading it for the edge may walk all of the edge's curve, and
    // the trim takes no concave blend of a size that varies
    let one;
    let ask = if let Size::Law(l) = &ask.size {
        let mut size = None;
        for v in (0..l.pieces()).flat_map(|j| l.values(j)) {
            crate::insert::spend(budget, cx.stop)?;
            if size.is_some_and(|s: f64| s.total_cmp(v).is_ne()) {
                return Ok(false);
            }
            size = Some(*v);
        }
        let Some(v) = size.map(Length::from_mm) else {
            return Ok(false);
        };
        one = BlendAsk {
            edges: vec![edge],
            size: match l.measure() {
                Measure::Radius => Size::Radius(v),
                Measure::ChordWidth => Size::ChordWidth(v),
            },
            section: ask.section,
        };
        &one
    } else {
        ask
    };
    let (nets, mut flats) = (Nets::default(), Flats::default());
    let read = section(
        body,
        chain,
        planned.ask(),
        ask,
        edge,
        true,
        &nets,
        &mut flats,
        budget,
        cx,
    )?;
    let (Ok(r), Some(face)) = (read, body.face(f)) else {
        return Ok(false);
    };
    let Some(k) = r.faces.iter().position(|&g| g == f) else {
        return Ok(false);
    };
    if r.turned.is_some() {
        return Ok(false);
    }
    let tol = cx.doc.resolution().approx().mm();
    for u in face.uses() {
        crate::insert::spend(budget, cx.stop)?;
        let e = u.record().edge;
        if e == r.edge {
            continue;
        }
        let across = body
            .edge(e)
            .and_then(|x| x.fins().map(|x| x.face).find(|&g| g != f));
        if let Some(g) = across
            && matches!(
                square_rim(body, &r, k, (e, g), tol),
                Some(SquareRim::Wall(_))
            )
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Row `PF5114`: the one wall about the flat face `f` beside `edge`, where every other edge of
/// the face leads to it: a cylinder about an axis square to the face, its material inside.
/// Topology and the surfaces' frames only, left at the first edge that leads elsewhere.
fn closed_floor(body: &Brep, f: FaceId, edge: EdgeId) -> Option<FillWall> {
    let face = body.face(f)?;
    if !matches!(face.surface(), Surface::Plane(_)) {
        return None;
    }
    let mut only = None;
    for u in face.uses() {
        let e = u.record().edge;
        if e == edge {
            continue;
        }
        for g in body.edge(e)?.fins().map(|x| x.face) {
            if g != f && *only.get_or_insert(g) != g {
                return None;
            }
        }
    }
    let g = only?;
    let wall = Continued::of(body, g, crate::runout::outward(body, f)?)?;
    (wall.ruled() && matches!(wall, Continued::Cone { inside: true, .. })).then_some(FillWall {
        wall,
        face: g,
        within: None,
    })
}

/// Row `PF5114`: the one wall about a floor a concave straight chamfer replaces whole (the pin's
/// `concave_blend_rims_of_face`, #24779, #31660: the chamfer's rail nowhere on its face, every
/// other edge of the face a convex rim, each rim's wall continued trims the fill): a slot's
/// flat floor between its wall's straight foot and an arc of the body's outer cylinder, whose
/// axis is square to it ([`closed_floor`]). The foot is a chord of the arc, so both the
/// chamfer's ends are on the cylinder, and the fill is its section run on past them, kept
/// inside the cylinder: neither end has a face of its own to be cut on. The rims are read by
/// [`crate::rims::rims_of_face`]. The rail reaches the arc's far point or passes it, to within
/// `zone`: a floor no wider than the resolution is not left. `None` for a round, or where the
/// floor has any other wall or the rail stays on it.
fn floor_wall(
    body: &Brep,
    r: &Round,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FillWall>, InsertError> {
    if r.turned.is_some() || r.taper.is_some() || r.circle.is_some() {
        return Ok(None);
    }
    for (f, foot) in r.faces.into_iter().zip(r.feet) {
        let Some(floor) = closed_floor(body, f, r.edge) else {
            continue;
        };
        let Continued::Cone {
            origin,
            axis,
            radius,
            ..
        } = floor.wall
        else {
            continue;
        };
        // from the axis to a line along the edge
        let Some(across) = unit(r.dir.cross(axis)) else {
            continue;
        };
        // The floor's width at the arc's far point, and what the chamfer's foot covers of it.
        // Each is read from its own vector, never from a point of the rail, so where the body
        // stands does not change the answer.
        let from_axis = r.start - origin;
        let covers = foot.dot(across);
        let width = radius - covers.signum() * from_axis.dot(across);
        // What rounding alone can put on `width - |covers|`: 8 units of roundoff on each
        // vector (its difference 1, the dot product 3, the unit `across` 4), more than the
        // radius's own. It adds no width: a floor left exactly `zone` wide counts as covered,
        // and this decides that tie the same way however the body is turned.
        let rounding = 4.0 * f64::EPSILON * (radius + from_axis.length() + foot.length());
        if !(width > 0.0 && width - covers.abs() <= zone + rounding) {
            continue;
        }
        let ask = (Section::Chord, Bend::Concave, foot.length());
        if crate::rims::rims_of_face(body, f, r.edge, ask, budget, stop)?.is_some() {
            return Ok(Some(floor));
        }
    }
    Ok(None)
}

/// The end at `v` (at `at`) of a chamfer [`floor_wall`] trims: a plane square to the edge, the
/// section's size past `v`, clear of the wall that ends the fill there.
fn past_floor(r: &Round, v: VertexId, at: Point3) -> Cut {
    let (d, feet, _) = at_end(r, v);
    let size = feet.iter().map(|f| f.length()).fold(0.0, f64::max);
    section_cut(r, v, at - d * size)
}

/// The chamfers of a plan whose every chain is one straight concave edge and replaces a whole
/// floor ([`floor_wall`]), as the overflow the crease trim takes them by: read before the
/// corners and the overflows are routed, so a rail that only touches the floor's far point,
/// which leaves nothing and overflows nothing, takes the same route as one past it. `None` for
/// any other plan, one whose section does not read included: the routes after this one read
/// the edge themselves and answer for it.
///
/// # Errors
///
/// [`InsertError`] only where the budget runs out or the call is stopped.
pub(crate) fn floor_gone(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Overflow>, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut flats = Flats::default();
    let mut first = None;
    for (chain, planned) in plan.chains().iter().enumerate() {
        let ([link], Some(ask)) = (planned.chain().links(), asks.get(planned.ask())) else {
            return Ok(None);
        };
        if planned.bend() != Bend::Concave || ask.section != Section::Chord {
            return Ok(None);
        }
        budget.charge(1)?;
        // an edge that is no line, or beside no floor one cylinder closes: nothing to read
        // no floor read beside a pair a seam parts (row PF7118)
        let Some(edge) = link.pieces().single() else {
            return Ok(None);
        };
        let Some(e) = body.edge(edge) else {
            return Ok(None);
        };
        let straight = matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_) | Curve::Nurbs(_),
                ..
            }
        );
        if !straight || !e.fins().any(|x| closed_floor(body, x.face, edge).is_some()) {
            return Ok(None);
        }
        let off = planned.trace().is_none();
        let r = match section(
            body,
            chain,
            planned.ask(),
            ask,
            edge,
            off,
            &Nets::default(),
            &mut flats,
            budget,
            cx,
        ) {
            Ok(Ok(r)) => r,
            Err(x @ InsertError::Plan(PlanError::Exhausted(_) | PlanError::Stopped)) => {
                return Err(x);
            }
            Ok(Err(_)) | Err(InsertError::Plan(_)) => return Ok(None),
            Err(x) => return Err(x),
        };
        let Some(w) = floor_wall(body, &r, zone, budget, cx.stop)? else {
            return Ok(None);
        };
        first.get_or_insert(Overflow::End {
            chain,
            vertex: r.ends[0],
            face: w.face,
            met: None,
        });
    }
    Ok(first)
}

/// Whether edge `rim` runs the whole length of round `r`'s straight edge: its ends, read
/// along the edge's direction, reach both of the edge's ends to within `tol`.
fn runs_along(body: &Brep, rim: EdgeId, r: &Round, tol: f64) -> Option<bool> {
    let rim = body.edge(rim)?;
    let len = (body.vertex(r.ends[1])?.point() - r.start).dot(r.dir);
    let a = (rim.start().point() - r.start).dot(r.dir);
    let b = (rim.end().point() - r.start).dot(r.dir);
    Some(a.min(b) <= tol && a.max(b) >= len - tol)
}

/// [`Round::floors`] as the section ends on them: within the resolution of the face's far point
/// there is no floor between, and the chord or arc ends at that point.
fn floor_ends(r: &Round, doc: scx_brep::Document) -> [Option<[Vec3; 2]>; 2] {
    let res = doc.resolution().approx().mm();
    r.floors
        .map(|f| f.map(|[far, q]| [far, if (q - far).length() > res { q } else { far }]))
}

/// The turned round `r`'s section as a region in the plane through the axis at the edge's
/// start (x out from the axis, y along it), that plane's frame and `x0`, its direction out
/// from the axis; `None` where the section has no such plane.
fn turned_profile(
    r: &Round,
    t: &Turned,
    cx: &Cx<'_>,
) -> Result<Option<(Region, Frame, Vec3)>, CreaseError> {
    let doc = cx.doc;
    let w = r.start - t.centre;
    let Some(x0) = unit(w - t.axis * w.dot(t.axis)) else {
        return Ok(None);
    };
    // the region's plane: x out from the axis at the start, y along the axis
    let Some(frame) = Frame::new(t.centre, x0.cross(t.axis), x0) else {
        return Ok(None);
    };
    let local = |q: Vec3| Point2::new(q.dot(x0), q.dot(t.axis));
    let [fa, fb] = r.feet;
    let (p, a, b) = (local(w), local(w + fa), local(w + fb));
    // the blend's own side, or the part of it between two floors
    let mid = |from: Point2, to: Point2| match r.circle {
        Some((c, _)) => {
            let c2 = local(w + c);
            let (u, v) = (a - c2, b - c2);
            let sense = if u.x * v.y - u.y * v.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, from, to, sense)
        }
        None => Segment::line(from, to),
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
    let mut segs = Vec::with_capacity(5);
    if r.floors == [None; 2] {
        segs.extend([side(0, p, a), mid(a, b), side(1, b, p)]);
    } else {
        // the chord or arc cut off at a floor (rows `PF7856`, `PF8766`): along the floor from the
        // face's far side to it, but where they meet at that side there is no floor between
        let [fl0, fl1] = floor_ends(r, *doc).map(|f| f.map(|f| f.map(|v| local(w + v))));
        let from = if let Some([far, q]) = fl0 {
            segs.push(Segment::line(p, far));
            if q != far {
                segs.push(Segment::line(far, q));
            }
            q
        } else {
            segs.push(side(0, p, a));
            a
        };
        if let Some([far, q]) = fl1 {
            segs.push(mid(from, q));
            if q != far {
                segs.push(Segment::line(q, far));
            }
            segs.push(Segment::line(far, p));
        } else {
            segs.extend([mid(from, b), side(1, b, p)]);
        }
    }
    let reg =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| CreaseError::Make(e.into()))?;
    Ok(Some((reg, frame, x0)))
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
    foot: Option<&Brep>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let doc = cx.doc;
    let tol = doc.resolution().approx().mm();
    let w = r.start - t.centre;
    let Some((reg, frame, x0)) = turned_profile(r, t, cx)? else {
        return Ok(Err(RollWhy::Section));
    };
    let [fa, fb] = r.feet;
    // the turns it covers, split where each end cut is kept to its own part
    let clear::Turns { from, to, middle } = match clear::turns(r, t, cuts, tol) {
        Ok(x) => x,
        Err(why) => return Ok(Err(why)),
    };
    let halves: &[(Turn, &[usize])] = if t.whole {
        &[(Turn::Full, &[0, 1])]
    } else if let Some(middle) = middle {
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
            if !clear::along(r, t, k, c) {
                continue;
            }
            let n = c.normal;
            let Some(e1) = unit(t.axis.cross(n)).or_else(|| unit(x0.cross(n))) else {
                return Ok(Err(RollWhy::Short { edge: r.edge }));
            };
            let foot = t.centre - n * (t.centre - c.at).dot(n);
            half = keep_side(&half, foot, n, e1, big, budget, cx)?;
        }
        joined = Some(match joined {
            None => half,
            Some(w0) => combined(&w0, &half, BooleanOp::Union, budget, cx)?,
        });
    }
    let Some(w_body) = joined else {
        return Err(CreaseError::NoRound);
    };
    let mut w_body = match behind_walls(w_body, walls, (t.centre, t.axis, x0), big, budget, cx)? {
        Ok(w) => w,
        Err(why) => return Ok(Err(why)),
    };
    // an end on a wall along the axis ([`turned_end_wall`]): less the solid it bounds
    for e in cuts
        .iter()
        .flatten()
        .filter_map(|c| c.end_wall)
        .filter(|e| e.foot().is_none())
    {
        let Some(b) = w_body.bounding_box() else {
            return Ok(Err(RollWhy::Section));
        };
        let made = swept(budget, cx, |cx| {
            e.solid.made(&b, cx).map_err(CreaseError::Make)
        })?;
        let Some(solid) = made else {
            return Ok(Err(RollWhy::Section));
        };
        w_body = combined(&w_body, &solid, BooleanOp::Subtract, budget, cx)?;
    }
    // a wall's real foot carried down through the chain (row PF4003)
    if let Some(p) = foot {
        w_body = less_foot(w_body, p, budget, cx)?;
    }
    // the round's face: the torus (the fixed ball's sphere, row PF5630; or the chord's cone,
    // plane or cylinder) through the section's ends and middle, each taken at another angle.
    // The ends are the feet, or where a floor cuts the section off: past it a torus that
    // crosses itself is not carried on
    let [fl0, fl1] = floor_ends(r, *doc);
    let (ea, eb) = (fl0.map_or(fa, |[_, q]| q), fl1.map_or(fb, |[_, q]| q));
    let middle = match r.circle {
        Some((c, rad)) => {
            let m = unit((ea + eb) * 0.5 - c).unwrap_or(ea);
            c + m * rad
        }
        None => (ea + eb) * 0.5,
    };
    let samples =
        [(ea, 0.3), (middle, 0.5), (eb, 0.7)].map(|(f, s)| t.centre + t.turn(w + f, s * t.sweep));
    // a sphere only for the fixed ball (row PF5630, review 1218zzBV): the round's definition is
    // that same sphere, centre and radius to the precision `fixed_ball` snaps to; any other
    // circular section's face is its torus, so the face and its record are one analytic class
    let ball = |s: &Surface| match (s, r.blend.as_ref().and_then(Blend::exact), r.circle) {
        (Surface::Sphere(sp), Some(ExactRound::Sphere(def)), Some((_, rad))) => {
            let exact = 1e-12 * rad;
            (sp.frame().origin() - def.frame().origin()).length() <= exact
                && (sp.radius().mm() - def.radius().mm()).abs() <= exact
        }
        _ => false,
    };
    let mut round = None;
    for f in w_body.faces() {
        let s = f.surface();
        let kind = match (s, r.circle) {
            (Surface::Sphere(_), Some(_)) => ball(s),
            // a ball wider than its centre's circle: its torus crosses itself, and its arc is
            // turned as it is, cut off at a floor or whole (row PF9205: a hole across the
            // contact circle of a rim rounded wider than half its bar)
            (Surface::Torus(_) | Surface::Procedural(_), Some(_))
            | (Surface::Cone(_) | Surface::Plane(_) | Surface::Cylinder(_), None) => true,
            _ => false,
        };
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

/// `w` kept behind each wall a concave round is kept behind ([`fill_walls`]): a box on a
/// plane's inner side, a cylinder or cone continued past the region's height on a cylinder's
/// or cone's (the pin's #31695, #32764), a prism for the outline several walls are sides of, once
/// for them all. `frame` is the round's centre and axis and the
/// section's direction out from the axis, which place each plane's box; `big` its size.
fn behind_walls(
    mut w: Brep,
    walls: &[FillWall],
    (centre, axis, x0): (Point3, Vec3, Vec3),
    big: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let mut within: Option<&Arc<Outline>> = None;
    for wall in walls {
        if let Some(o) = &wall.within {
            if within.is_some_and(|x| Arc::ptr_eq(x, o)) {
                continue;
            }
            within = Some(o);
            let h = (centre - o.frame.origin()).dot(axis);
            let span = Span::new(Length::from_mm(h - big), Length::from_mm(h + big));
            let prism = extrude(&o.region, &o.frame, span, cx)
                .map_err(CreaseError::Make)?
                .body;
            w = combined(&w, &prism, BooleanOp::Intersect, budget, cx)?;
            continue;
        }
        match wall.wall {
            Continued::Plane { at, normal } => {
                let n = -normal;
                let Some(e1) = unit(axis.cross(n)).or_else(|| unit(x0.cross(n))) else {
                    return Ok(Err(RollWhy::Concave));
                };
                let foot = centre - n * (centre - at).dot(n);
                w = keep_side(&w, foot, n, e1, big, budget, cx)?;
            }
            Continued::Cone {
                origin,
                axis: a,
                radius,
                tan,
                inside,
            } => {
                w = keep_in_cone(&w, centre, origin, a, (radius, tan), inside, budget, cx)?;
            }
        }
    }
    Ok(Ok(w))
}

/// Whether `s` is `r`'s round: its cylinder, or its chord's plane.
fn on_round(r: &Round, s: &Surface, tol: f64) -> bool {
    let [fa, fb] = r.feet;
    if let Some(t) = &r.taper {
        // a law's cone: the same apex, axis and opening (a net's region names its round)
        let (Surface::Cone(k), Taper::Cone { cone, .. }) = (s, t) else {
            return false;
        };
        return match (apex_axis(k), apex_axis(cone)) {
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
        // a turned round's torus (rows PF5936, PF6220: a corner piece joined to its region)
        (Surface::Torus(to), Some((c, rad))) if r.turned.is_some() => {
            let Some(t) = r.turned else {
                return false;
            };
            let w = r.start + c - t.centre;
            let up = w.dot(t.axis);
            let major = (w - t.axis * up).length();
            let o = to.frame().origin() - t.centre;
            on_axis(&t, to.frame(), tol)
                && (o.dot(t.axis) - up).abs() <= tol
                && (to.major().mm() - major).abs() <= tol
                && (to.minor().mm() - rad).abs() <= tol
        }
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
pub(crate) fn own(c: Changes, table: &[(FaceId, EdgeId)]) -> (Changes, BTreeSet<FaceId>) {
    let table: Vec<Owned> = table
        .iter()
        .map(|&(round, e)| Owned::one(round, e))
        .collect();
    own_tools(c, &table)
}

/// [`own`], one operand holding every region: its round faces and its other faces, each with
/// the edge it is made along (row `PF6388`).
pub(crate) fn own_region(
    c: Changes,
    rounds: Vec<(FaceId, EdgeId)>,
    others: BTreeMap<FaceId, EdgeId>,
) -> (Changes, BTreeSet<FaceId>) {
    own_tools(
        c,
        &[Owned {
            rounds,
            others,
            edge: None,
        }],
    )
}

/// [`own`], operand `i + 1`'s round given as one face or its pieces, made along its edge.
pub(crate) fn own_pieces(c: Changes, table: &[(&[FaceId], EdgeId)]) -> (Changes, BTreeSet<FaceId>) {
    let table: Vec<Owned> = table
        .iter()
        .map(|&(rounds, e)| Owned {
            rounds: rounds.iter().map(|&round| (round, e)).collect(),
            others: BTreeMap::new(),
            edge: Some(e),
        })
        .collect();
    own_tools(c, &table)
}

/// One Boolean operand's faces by the edge each is made along ([`own_tools`]): its round faces,
/// each its round's edge, and its other faces, each the edge of the round it belongs to
/// (`edge` for a face not named).
pub(crate) struct Owned {
    rounds: Vec<(FaceId, EdgeId)>,
    others: BTreeMap<FaceId, EdgeId>,
    edge: Option<EdgeId>,
}

impl Owned {
    /// An operand's round faces, each with the edge it is made along; its other faces are no edge's.
    pub(crate) fn rounds(rounds: Vec<(FaceId, EdgeId)>) -> Self {
        Self {
            rounds,
            others: BTreeMap::new(),
            edge: None,
        }
    }

    /// An operand of one round, `face`, made along `edge` as its other faces are.
    pub(crate) fn one(face: FaceId, edge: EdgeId) -> Self {
        Self {
            rounds: vec![(face, edge)],
            others: BTreeMap::new(),
            edge: Some(edge),
        }
    }
}

/// [`own`], operand `i + 1` given by `table[i]` with any number of rounds (row `PF6256`: a
/// [`Tool`] that holds several regions).
pub(crate) fn own_tools(mut c: Changes, table: &[Owned]) -> (Changes, BTreeSet<FaceId>) {
    // each operand's rounds by their faces, the first of a face that is named twice
    let mut index: BTreeMap<(usize, FaceId), EdgeId> = BTreeMap::new();
    for (i, t) in table.iter().enumerate() {
        for (f, e) in &t.rounds {
            index.entry((i, *f)).or_insert(*e);
        }
    }
    let round = |op: Operand, f: FaceId| {
        let i = op.index().checked_sub(1)?;
        index.get(&(i, f)).copied()
    };
    let map = |o: &Origin| match *o {
        Origin::Operand(op, Entity::Face(f)) => round(op, f).map_or(Origin::Free, Origin::Edge),
        Origin::Operand(..) => Origin::Free,
        o => o,
    };
    // a face is made along its region's edge, whichever of the region's faces it is
    let made = |o: &Origin| match *o {
        Origin::Operand(op, Entity::Face(f)) => op
            .index()
            .checked_sub(1)
            .and_then(|i| table.get(i))
            .and_then(|t| {
                round(op, f)
                    .or_else(|| t.others.get(&f).copied())
                    .or(t.edge)
            })
            .map_or(Origin::Free, Origin::Edge),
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
        if !rounds.contains(f) {
            *os = Origins::new(os.iter().map(made).collect());
        }
    }
    c.map_origins(|o| vec![map(&o)]);
    (c, rounds)
}

impl scx_brep::Located for CreaseError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Make(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::RidgeSeam {
                edge,
                vertex,
                other,
                ..
            } => [edge.loci(), vertex.loci(), other.loci()].concat(),
            Self::Flatten(c0) => c0.loci(),
            Self::Region(c0) => c0.loci(),
            Self::SideUnread { face } => {
                vec![scx_brep::Locus::Entity(Entity::Face(*face))]
            }
            Self::NoRound
            | Self::PastEnds
            | Self::Net(..)
            | Self::Surface(..)
            | Self::Exhausted(_)
            | Self::Stopped => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test

    use core::f64::consts::PI;

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    mod dished_top;
    mod lands_flush;
    mod over_supports;
    mod past_piece;
    mod short_of_walls;
    mod touching_end;
    mod turn_drift;

    /// The edges that count as not read on a stop (by its address).
    static UNREAD: std::sync::Mutex<BTreeMap<usize, Vec<EdgeId>>> =
        std::sync::Mutex::new(BTreeMap::new());

    pub(super) fn is_unread(stop: &Stop, e: EdgeId) -> bool {
        let at = core::ptr::from_ref(stop).addr();
        UNREAD
            .lock()
            .unwrap()
            .get(&at)
            .is_some_and(|es| es.contains(&e))
    }

    /// What `run` gives where `edges` are not read.
    fn with_unread<T>(edges: &[EdgeId], run: impl FnOnce(&Stop) -> T) -> T {
        let stop = Stop::new();
        let at = core::ptr::from_ref(&stop).addr();
        UNREAD.lock().unwrap().insert(at, edges.to_vec());
        let got = run(&stop);
        UNREAD.lock().unwrap().remove(&at);
        got
    }

    /// A slab under a ball pocket: its lower circle is in two arcs, and one once the rim's chamfer
    /// has moved the ball's seam. Each edge read is paid for first, whether the circle is the same
    /// or not.
    #[test]
    fn the_arcs_of_a_circle_are_paid_for_as_they_are_read() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(-8.0, -8.0, 4.5), Vec3::Z, Vec3::X).unwrap();
        let slab = scx_make::block(&at, [9.7, 16.0, 0.3].map(mm), cx)
            .unwrap()
            .body;
        // The ball's seam runs down the bore, where the slab's lower circle passes it.
        let seam = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let ball = scx_make::sphere(&seam, mm(5.0), cx).unwrap().body;
        let op = BooleanOp::Subtract;
        let slab = boolean(&slab, &ball, op, cx).unwrap().body;
        let low = slab
            .faces()
            .find(|f| f.outward_flat().is_some_and(|(_, n)| n.z < -0.5))
            .unwrap();
        let rim = slab
            .edges()
            .find(|e| e.ends()[0] == e.ends()[1] && (e.start().point().z - 4.8).abs() < 1e-9)
            .unwrap();
        let ask = BlendAsk {
            edges: vec![rim.id()],
            size: Size::Chamfer(crate::Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        };
        let out = crate::blend_with(&slab, &[ask], &crate::BlendOptions::default(), cx)
            .unwrap()
            .done
            .body;
        let count = |b: &Brep| b.face(low.id()).unwrap().uses().count();
        let edges = count(&slab);
        assert_eq!(edges, count(&out) + 1);
        for (from, to, joined) in [(&slab, &out, true), (&out, &slab, false)] {
            let run = |grant: usize| {
                let mut asked = 0;
                let read = joined_arcs(from, to, low.id(), &mut || {
                    asked += 1;
                    if asked > grant {
                        return Err(InsertError::Stopped);
                    }
                    Ok(())
                });
                (read.ok(), asked)
            };
            let (read, all) = run(usize::MAX);
            assert_eq!(read, Some(joined));
            assert!(all >= if joined { edges } else { 2 }, "{all}");
            for grant in 0..all {
                assert_eq!(run(grant), (None, grant + 1));
            }
        }
    }

    /// A circle once round is the same started at any point; a part of it, two turns of it,
    /// the other way round or another circle is not.
    #[test]
    fn a_circle_is_the_same_started_elsewhere_only_once_round() {
        use core::f64::consts::TAU;
        let arc = |radius: f64, from: f64, to: f64| EdgeShape::Curve {
            curve: Curve::Circle(
                Circle::new(Frame::WORLD, Length::from_mm(radius), Sense::Forward).unwrap(),
            ),
            interval: Extent1d::new(from, to).unwrap(),
        };
        let (old, same) = (arc(2.0, 0.0, TAU), Sense::Forward);
        let is = |new: &EdgeShape, sense| turned_start((&old, same), (new, sense));
        for from in [6.7e-16, 1.0, -2.5, 0.75 * TAU] {
            assert!(is(&arc(2.0, from, from + TAU), same), "{from}");
        }
        // a last digit short of a turn
        assert!(is(&arc(2.0, 6.7e-16, TAU), same));
        for (from, sweep) in [(1.0, 0.5 * TAU), (1.0, 2.0 * TAU), (0.0, TAU - 1e-6)] {
            let new = arc(2.0, from, from + sweep);
            assert!(!is(&new, same), "{from} {sweep}");
            assert!(!turned_start((&new, same), (&new, same)), "{from} {sweep}");
        }
        assert!(!is(&arc(2.0, 1.0, 1.0 + TAU), Sense::Reversed));
        assert!(!is(&arc(2.1, 1.0, 1.0 + TAU), same));
    }

    /// The rail of a disc's round, half a millimetre in, touches the rim of a hole whose wall is that
    /// thick, to the tolerance. The search over the flat pays a unit a use, here with the hole's
    /// rim cut into 40 arcs, and polls the stop.
    #[test]
    fn a_rail_that_touches_a_dense_rim_names_its_walls_and_pays_a_use() {
        let mm = Length::from_mm;
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for (off, touches) in [
            (9.5, true),
            (9.5 - 1e-6, true),
            (9.5 - 1e-5, true),
            (9.4, false),
            (9.6, false),
        ] {
            let mut post = |x: f64, z: f64, r: f64, h: f64| {
                let f = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
                scx_make::cylinder(&f, mm(r), mm(h), &mut cx).unwrap().body
            };
            let (disc, hole) = (post(0.0, 0.0, 15.0, 5.0), post(off, -1.0, 5.0, 7.0));
            let bored = boolean(&disc, &hole, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
            let circle = |r: f64| {
                let at_top = |e: &scx_brep::Edge<'_>| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } => c.frame().origin().z == 5.0 && c.radius() == mm(r),
                    _ => false,
                };
                bored.edges().find(at_top).unwrap()
            };
            let (outer, inner) = (circle(15.0).id(), circle(5.0));
            let EdgeShape::Curve { interval, .. } = inner.shape() else {
                unreachable!()
            };
            let mut draft = bored.edit();
            for k in (1..40).rev() {
                let t = interval.min() + interval.length() * f64::from(k) / 40.0;
                draft.split_edge(inner.id(), t).unwrap();
            }
            let body = draft.finish(&doc).unwrap().0;
            let ask = BlendAsk {
                edges: vec![outer],
                size: Size::Radius(mm(0.5)),
                section: Section::Circle,
            };
            let (nets, mut flats) = (Nets::default(), Flats::default());
            let mut free = Budget::unlimited();
            let r = section(
                &body, 0, 0, &ask, outer, true, &nets, &mut flats, &mut free, &cx,
            )
            .unwrap()
            .unwrap();
            let tol = body.resolution().zone().mm();
            let mut free = Budget::unlimited();
            let walls = touched_walls(&body, &r, tol, &mut free, &stop).unwrap();
            assert_eq!(walls.len(), usize::from(touches), "{off}");
            // the disc's rim and the 40 arcs, and the two faces at each arc of the joint the rail
            // touches at; the disc's other face is no flat
            let paid = if touches { 45 } else { 41 };
            assert_eq!(free.used(), paid, "{off}");
            assert!(touched_walls(&body, &r, tol, &mut Budget::new(paid), &stop).is_ok());
            let short = touched_walls(&body, &r, tol, &mut Budget::new(paid - 1), &stop);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            let set = Stop::new();
            set.set();
            let mut free = Budget::unlimited();
            let stopped = touched_walls(&body, &r, tol, &mut free, &set);
            assert_eq!(stopped, Err(InsertError::Stopped));
            assert_eq!(free.used(), 0);
        }
    }

    /// #649. The search for a sharp rim the bore's rail reaches: one unit a use of the flat, the stop
    /// polled before each, and a spent budget or a stop comes out as itself, on a hit and on a miss.
    #[test]
    fn the_search_for_a_sharp_rim_pays_each_edge_it_reads() {
        let mm = Length::from_mm;
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let disc = scx_make::cylinder(&Frame::WORLD, mm(15.0), mm(5.0), &mut cx).unwrap();
        let low = Frame::new(Point3::new(9.9, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let bore = scx_make::cylinder(&low, mm(5.0), mm(7.0), &mut cx).unwrap();
        let body = minus(&disc.body, &bore.body).0;
        let top = |f: &scx_brep::Face<'_>| {
            matches!(f.surface(), Surface::Plane(_)) && f.bounding_box().unwrap().min().z > 4.0
        };
        let face = body.faces().find(top).unwrap();
        let own = |u: scx_brep::Use<'_>| match u.edge().shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => c.radius() == mm(5.0),
            _ => false,
        };
        let own = face.uses().find(|&u| own(u)).unwrap().edge().id();
        let uses = face.uses().count() as u64;
        // the wall is 0.1 thick: a rail 0.5 out is off the flat over the disc's rim, one 0.05 out is not
        for (size, meets) in [(0.5, true), (0.05, false)] {
            let rim = FlatRim {
                centre: Point3::new(9.9, 0.0, 5.0),
                radius: 5.0,
                size,
                outer: false,
                off: true,
            };
            let search = |budget: &mut Budget, stop: &Stop| {
                over_sharp_rim(&body, &rim, (face.id(), 1e-5), |e| e != own, budget, stop)
            };
            let mut free = Budget::unlimited();
            assert_eq!(search(&mut free, &stop), Ok(meets));
            let paid = free.used();
            assert!(paid > 0 && if meets { paid <= uses } else { paid == uses });
            assert_eq!(search(&mut Budget::new(paid), &stop), Ok(meets));
            for grant in 0..paid {
                let short = search(&mut Budget::new(grant), &stop);
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            }
            let (set, mut none) = (Stop::new(), Budget::unlimited());
            set.set();
            assert_eq!(search(&mut none, &set), Err(InsertError::Stopped));
            assert_eq!(none.used(), 0);
        }
    }

    /// The first face [`all_strayed`] names.
    fn first_past(
        body: &Brep,
        step: (&Brep, Option<&Changes>),
        ok: (&[FaceId], &BTreeSet<FaceId>),
        changes: &Changes,
        pay: impl FnMut(usize) -> Result<(), InsertError>,
    ) -> Result<Option<FaceId>, InsertError> {
        Ok(all_strayed(body, step, ok, changes, true, pay)?
            .first()
            .copied())
    }

    /// A post up z from `(x, y, z)`, `r` its radius below and `top` above.
    fn up_post([x, y, z]: [f64; 3], [r, top]: [f64; 2], h: f64, cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        if r.total_cmp(&top).is_eq() {
            scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body
        } else {
            scx_make::cone(&f, [mm(r), mm(top)], mm(h), cx)
                .unwrap()
                .body
        }
    }

    /// The round of `size` on the circle of radius `r` about `(x, y)` at height `z` of `body`.
    fn rim_round(body: &Brep, [x, y, z]: [f64; 3], r: f64, size: f64, cx: &Cx<'_>) -> Round {
        let mm = Length::from_mm;
        let rim = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => c.frame().origin() == Point3::new(x, y, z) && c.radius() == mm(r),
            _ => false,
        };
        let edge = body.edges().find(rim).unwrap().id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(size)),
            section: Section::Circle,
        };
        let (nets, mut flats) = (Nets::default(), Flats::default());
        let mut free = Budget::unlimited();
        section(
            body, 0, 0, &ask, edge, true, &nets, &mut flats, &mut free, cx,
        )
        .unwrap()
        .unwrap()
    }

    /// The faces of `body` that are `r`'s openings', and what reading every face paid.
    fn owned_faces(
        body: &Brep,
        r: &Round,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<FaceId>, InsertError> {
        let (doc, settings) = (Document::default(), Settings::new());
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let m = Mouths::of(body, r, body.resolution().zone().mm(), &cx).unwrap();
        let mut out = BTreeSet::new();
        for f in body.faces().map(scx_brep::Face::id) {
            if !r.faces.contains(&f) && m.owns(f, budget)? {
                out.insert(f);
            }
        }
        Ok(out)
    }

    /// The wall and the floor of a blind hole in a disc whose mouth comes into the strip of the round on
    /// the disc's rim are its opening's, however little past the resolution it does; those of a hole short
    /// of the rail or a tenth of the resolution past it, and a boss's wall, are not. Every use, place and
    /// fin is paid first, and a stop set after any of them ends the reading there.
    #[test]
    fn a_strip_that_runs_over_a_mouth_names_its_wall_and_pays_each_place() {
        let mm = Length::from_mm;
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        // the rail stands 14.5 from the axis; the hole's radius is 2
        for (off, turn, boss, named) in [
            (12.7, 0.0, false, true),
            (12.7, 1.234, false, true),
            (12.51, 1.234, false, true),
            (12.5 + 1e-4, 0.05, false, true),
            (12.5, 1.234, false, false),
            (12.5 + 1e-6, 1.234, false, false),
            (12.0, 0.0, false, false),
            (12.7, 0.0, true, false),
        ] {
            let (x, y) = (off * fmath::cos(turn), off * fmath::sin(turn));
            let disc = up_post([0.0; 3], [15.0; 2], 5.0, &mut cx);
            let tool = up_post([x, y, 1.0], [2.0; 2], 7.0, &mut cx);
            let op = if boss {
                BooleanOp::Union
            } else {
                BooleanOp::Subtract
            };
            let body = boolean(&disc, &tool, op, &mut cx).unwrap().body;
            let r = rim_round(&body, [0.0, 0.0, 5.0], 15.0, 0.5, &cx);
            let mut free = Budget::unlimited();
            let walls = owned_faces(&body, &r, &mut free, &stop).unwrap();
            let what = format!("{off} {turn} {boss}");
            // the wall, and the floor it stands on 4 below the mouth
            assert_eq!(walls.len(), if named { 2 } else { 0 }, "{what}");
            for f in &walls {
                let own = match body.face(*f).unwrap().surface() {
                    Surface::Cylinder(c) => c.radius() == mm(2.0),
                    Surface::Plane(p) => p.frame().origin().z == 1.0,
                    _ => false,
                };
                assert!(own, "{what}");
            }
            let paid = free.used();
            let read = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let got = owned_faces(&body, &r, &mut budget, stop);
                (got, budget.used())
            };
            assert_eq!(read(paid, &stop).0.unwrap(), walls, "{what}");
            let short = read(paid - 1, &stop).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            for at in [0, 1, paid / 3, paid / 2] {
                let (got, used) = crate::trace::stops_after(at, |stop| read(paid, stop));
                assert_eq!(got, Err(InsertError::Stopped), "{what}: {at}");
                assert!(used >= at && used < paid, "{what}: {at} {used} {paid}");
            }
        }
    }

    /// What stands in an opening is none of it: a cone and a post on the floor, a cone from the wall half
    /// over the floor, a rib along the floor from the wall. The wall and the floor stay the opening's, and a
    /// drilled hole's cone below is its floor. So on the body, on its mirror image and on its spline copy.
    #[test]
    fn what_stands_in_an_opening_is_not_its_own() {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let disc = up_post([0.0; 3], [15.0; 2], 5.0, &mut cx);
        let hole = up_post([12.7, 0.0, 1.0], [2.0; 2], 7.0, &mut cx);
        let blind = boolean(&disc, &hole, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&f, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let mut stood = vec![("nothing", blind.clone(), 2)];
        for (what, on) in [
            (
                "a cone",
                up_post([13.0, 0.3, 0.5], [0.6, 0.0], 2.4, &mut cx),
            ),
            ("a post", up_post([13.0, 0.3, 0.5], [0.6; 2], 2.4, &mut cx)),
            (
                "a cone at the wall",
                up_post([12.7, 1.9, 0.5], [0.6, 0.0], 2.4, &mut cx),
            ),
            ("a rib", block([12.5, -2.5, 0.5], [0.4, 2.0, 2.0], &mut cx)),
            (
                "a rib across",
                block([12.5, -2.5, 0.5], [0.4, 5.0, 2.0], &mut cx),
            ),
        ] {
            let body = boolean(&blind, &on, BooleanOp::Union, &mut cx)
                .unwrap()
                .body;
            // the rib across parts the floor in two
            stood.push((what, body, if what == "a rib across" { 3 } else { 2 }));
        }
        // a drill's point, 1 deep below a wall 3 deep
        let bore = up_post([12.7, 0.0, 2.0], [2.0; 2], 7.0, &mut cx);
        let tip = up_post([12.7, 0.0, 1.0], [0.0, 2.0], 1.0, &mut cx);
        let bored = boolean(&disc, &bore, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let drilled = boolean(&bored, &tip, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        stood.push(("a drilled hole", drilled, 2));
        let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Y).unwrap();
        for (what, body, own) in stood {
            let mut draft = body.clone().into_draft();
            draft.transform(&mirror, &doc).unwrap();
            let image = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            // the round's own faces stay: an operation puts them on their surfaces first
            let r = rim_round(&body, [0.0, 0.0, 5.0], 15.0, 0.5, &cx);
            let copy = scx_bodyq::nurbs_twin(&body, &r.faces).unwrap().body;
            for (how, b) in [("as made", body), ("mirrored", image), ("splines", copy)] {
                let what = format!("{what}, {how}");
                let r = rim_round(&b, [0.0, 0.0, 5.0], 15.0, 0.5, &cx);
                let mut free = Budget::unlimited();
                let named = owned_faces(&b, &r, &mut free, &stop).unwrap();
                let mut deep: Vec<f64> = named
                    .iter()
                    .map(|f| {
                        let uses = b.face(*f).unwrap().uses();
                        uses.map(|u| u.edge().start().point().z)
                            .fold(f64::NEG_INFINITY, f64::max)
                    })
                    .collect();
                deep.sort_by(f64::total_cmp);
                // the wall comes up to the mouth and the floor does not
                assert_eq!(deep.len(), own, "{what}: {deep:?}");
                assert!(
                    (deep[deep.len() - 1] - 5.0).abs() < 1e-9,
                    "{what}: {deep:?}"
                );
                assert!(deep[0] < 2.1, "{what}: {deep:?}");
                for f in &named {
                    // nothing of what was added: its faces all have a place at 1 < z < 5 off the wall
                    let face = b.face(*f).unwrap();
                    for u in face.uses() {
                        let p = u
                            .edge()
                            .middle()
                            .unwrap_or_else(|| u.edge().start().point());
                        let wall = fmath::hypot(p.x - 12.7, p.y);
                        assert!(
                            (wall - 2.0).abs() < 1e-6 || p.z <= 2.0 + 1e-6,
                            "{what}: {p:?}"
                        );
                    }
                }
            }
        }
    }

    /// The opening of one pick is read at the same cost whether the plate holds 2 such picks or 8.
    #[test]
    fn an_opening_is_read_without_walking_the_plate() {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let paid = [2_u32, 8].map(|n| {
            let far = f64::from(n) * 40.0;
            let f = Frame::new(Point3::new(-20.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let size = [far, 40.0, 5.0].map(Length::from_mm);
            let plate = scx_make::block(&f, size, &mut cx).unwrap().body;
            let body = (0..n).fold(plate, |b, k| {
                let x = f64::from(k) * 40.0;
                [([x, 0.0, -1.0], 6.0), ([x + 8.0, 0.0, 1.0], 1.0)]
                    .into_iter()
                    .fold(b, |b, (at, r)| {
                        let tool = up_post(at, [r; 2], 9.0, &mut cx);
                        boolean(&b, &tool, BooleanOp::Subtract, &mut cx)
                            .unwrap()
                            .body
                    })
            });
            // each rail stands 8 from its hole's axis
            let mut total = 0;
            for k in 0..n {
                let x = f64::from(k) * 40.0;
                let r = rim_round(&body, [x, 0.0, 5.0], 6.0, 2.0, &cx);
                let m = Mouths::of(&body, &r, body.resolution().zone().mm(), &cx).unwrap();
                let wall = body.faces().find(|f| match f.surface() {
                    Surface::Cylinder(c) => {
                        c.radius() == Length::from_mm(1.0) && c.frame().origin().x == x + 8.0
                    }
                    _ => false,
                });
                let mut free = Budget::unlimited();
                assert_eq!(m.owns(wall.unwrap().id(), &mut free), Ok(true));
                total += free.used();
            }
            total
        });
        assert_eq!(paid[1], 4 * paid[0]);
    }

    /// A place counts between the rail and the rounded circle only, on a face that turns back too: a ring's
    /// tube has every height twice, and a flat goes on past the circle.
    #[test]
    fn a_place_past_the_circle_or_on_the_far_side_is_not_in_the_strip() {
        let turn = Turned {
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            radius: 15.0,
            sweep: core::f64::consts::TAU,
            whole: true,
        };
        let zone = 1e-5;
        let at = |r: f64, z: f64| Point3::new(0.0, r, z);
        let flat = |foot: Vec3| Strip::of(&turn, Point3::new(15.0, 0.0, 0.0), foot, zone).unwrap();
        // the rail within the circle, and without it
        for (way, name) in [(-1.0, "within"), (1.0, "without")] {
            let s = flat(Vec3::X * (2.0 * way));
            assert!(s.deep(at(15.0 + way, 0.0), zone) > 0.9, "{name}");
            assert!(s.deep(at(15.0, 0.0), zone) > 1.9, "{name}");
            assert!(s.deep(at(15.0 + 3.0 * way, 0.0), zone) < 0.0, "{name}");
            let past = s.deep(at(15.0 - 0.5 * way, 0.0), zone);
            assert_eq!(past, f64::NEG_INFINITY, "{name}");
            assert_eq!(
                s.deep(at(15.0 + way, 1.0), zone),
                f64::NEG_INFINITY,
                "{name}"
            );
        }
        // a tube of radius 5 about the circle of radius 10: from its outermost place up by 30 degrees
        let tube = |a: f64| {
            let a = f64::to_radians(a);
            (10.0 + 5.0 * fmath::cos(a), 5.0 * fmath::sin(a))
        };
        let foot = tube(30.0);
        let s = flat(Vec3::new(foot.0 - 15.0, 0.0, foot.1));
        let on = |a: f64| {
            let (r, z) = tube(a);
            s.deep(at(r, z), zone)
        };
        assert!(on(10.0) > 1.0 && on(29.0) > 0.0);
        assert!(on(31.0) < 0.0 && on(90.0) < 0.0);
        for a in [-10.0, 160.0, 170.0, 185.0] {
            assert_eq!(on(a), f64::NEG_INFINITY, "{a}");
        }
        // an edge that runs over the far side alone, and one that comes into the strip
        let entered = |r: f64, z: f64| {
            let f = Frame::new(at(r, z), Vec3::Y, Vec3::Z).unwrap();
            let c = Curve::Circle(Circle::new(f, Length::from_mm(0.5), Sense::Forward).unwrap());
            let over = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
            let mut free = Budget::unlimited();
            let pay = |b: &mut Budget| Ok(b.charge(1)?);
            s.entered(&c, &over, zone, pay, &mut free).unwrap()
        };
        let ((r, z), (far, up)) = (tube(12.0), tube(168.0));
        assert!(entered(r, z) && !entered(far, up));
    }

    /// A hole whose wall is two faces, the disc's rail touching its rim at `(14.5, 0)`: with the
    /// walls split fore and aft of it only the wall the rail touches may change, with the split
    /// at the touch both. A cut into the remote wall is named, one into the touched wall is not,
    /// and the reading pays a unit a face and polls the stop. A gap of the resolution is a touch
    /// from either side, a tenth more is none.
    #[test]
    fn a_rail_that_touches_one_of_two_walls_lets_only_that_one_change() {
        use scx_planar::{Region, Segment, Sense};
        let mm = Length::from_mm;
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let disc = scx_make::cylinder(&Frame::WORLD, mm(15.0), mm(5.0), &mut cx).unwrap();
        // the hole's axis at `off`, its walls split at the ends of the diameter along `(x, y)`
        let bored = |off: f64, [x, y]: [f64; 2]| {
            let mid = Point2::new(off, 0.0);
            let ends = [1.0, -1.0].map(|k| Point2::new(off + 5.0 * k * x, 5.0 * k * y));
            let half = |a, b| Segment::arc(mid, a, b, Sense::Forward);
            let segs = vec![half(ends[0], ends[1]), half(ends[1], ends[0])];
            let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
            let span = Span::new(mm(-1.0), mm(6.0));
            let mut plain = scx_brep::op::PlainCx::new();
            let tool = extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc)).unwrap();
            minus(&disc.body, &tool.body).0
        };
        let wall_at = |body: &Brep, q: Point3| -> FaceId {
            let on = |f: &scx_brep::Face<'_>| {
                let b = f.bounding_box().unwrap();
                let mid = b.min().to_vec() + (b.max() - b.min()) * 0.5;
                matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(5.0))
                    && (mid.x - q.x).abs() < 2.6
                    && (mid.y - q.y).abs() < 2.6
            };
            body.faces().find(on).unwrap().id()
        };
        let round = |body: &Brep, cx: &mut Cx<'_>| {
            let rim = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => c.frame().origin().z == 5.0 && c.radius() == mm(15.0),
                _ => false,
            };
            let edge = body.edges().find(rim).unwrap().id();
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Radius(mm(0.5)),
                section: Section::Circle,
            };
            let (nets, mut flats) = (Nets::default(), Flats::default());
            let mut free = Budget::unlimited();
            section(
                body, 0, 0, &ask, edge, true, &nets, &mut flats, &mut free, cx,
            )
            .unwrap()
            .unwrap()
        };
        let zone = doc.resolution().zone().mm();
        let read = |body: &Brep, r: &Round| {
            touched_walls(body, r, zone, &mut Budget::unlimited(), &stop).unwrap()
        };
        // split across the touch: the near wall alone
        let body = bored(9.5, [0.0, 1.0]);
        let (near, remote) = (
            wall_at(&body, Point3::new(12.0, 0.0, 2.5)),
            wall_at(&body, Point3::new(7.0, 0.0, 2.5)),
        );
        assert_ne!(near, remote);
        let r = round(&body, &mut cx);
        let touch = read(&body, &r);
        assert_eq!(touch, BTreeSet::from([near]));
        // a notch in either wall, half way down
        let notch = |x: f64| minus(&body, &cuboid([x - 0.2, -0.5, 2.0], [0.4, 1.0, 1.0])).1;
        let (fore, aft) = (notch(14.5), notch(4.5));
        let past = |step: &Changes, budget: &mut Budget, stop: &Stop| {
            first_past(&body, (&body, None), (&r.faces, &touch), step, |n| {
                stop.check()?;
                budget.charge(n as u64)?;
                Ok::<(), InsertError>(())
            })
        };
        assert_eq!(
            changed_off(&body, (&body, None), &r.faces, &fore),
            Some(near)
        );
        for (step, named) in [(&fore, None), (&aft, Some(remote))] {
            let mut free = Budget::unlimited();
            assert_eq!(past(step, &mut free, &stop), Ok(named));
            let paid = free.used();
            assert!(paid > body.faces().count() as u64, "{paid}");
            assert_eq!(past(step, &mut Budget::new(paid), &stop), Ok(named));
            let short = past(step, &mut Budget::new(paid - 1), &stop);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            let set = Stop::new();
            set.set();
            let stopped = past(step, &mut Budget::unlimited(), &set);
            assert_eq!(stopped, Err(InsertError::Stopped));
        }
        // split at the touch: the walls on both sides of the joint
        let body = bored(9.5, [1.0, 0.0]);
        let sides = [2.5, -2.5].map(|y| wall_at(&body, Point3::new(9.5, y, 2.5)));
        assert_ne!(sides[0], sides[1]);
        let r = round(&body, &mut cx);
        assert_eq!(read(&body, &r), BTreeSet::from(sides));
        // the band, to either side
        let gaps = [(1.0, true), (1.000_05, false), (1.1, false)];
        for (gap, touches) in gaps.into_iter().flat_map(|(g, t)| [(g, t), (-g, t)]) {
            let body = bored(9.5 + gap * zone, [0.0, 1.0]);
            let r = round(&body, &mut cx);
            assert_eq!(read(&body, &r).len(), usize::from(touches), "{gap}");
        }
    }

    /// A rail of radius 14.5 and a bore of radius 5 at any height on their common axis direction: a
    /// gap of the resolution is a touch from either side, and a hair more is none, however far from
    /// the origin the flat lies. The wall stands at the touch, and one as far off as the gap is
    /// wide again does not.
    #[test]
    fn a_touch_is_no_wider_for_a_flat_far_from_the_origin() {
        let mm = Length::from_mm;
        let zone = Document::default().resolution().zone().mm();
        let over = Extent1d::new(-1.5, 1.5).unwrap();
        for z in [0.0, 5.0, 1e5, f64::from(1 << 28), f64::from(1 << 30)] {
            let rail = Rail {
                centre: Point3::new(0.0, 0.0, z),
                axis: Vec3::Z,
                radius: Ivl::from(14.5),
                normal: held(Vec3::Z),
            };
            let bore = |x: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let wall =
                |x: f64| scx_surface::Cylinder::new(bore(x), mm(5.0), Sense::Forward).unwrap();
            let gaps = [(1.0, true), (1.000_05, false), (1.1, false), (2.0, false)];
            for (gap, touches) in gaps.into_iter().flat_map(|(g, t)| [(g, t), (-g, t)]) {
                let x = 9.5 + gap * zone;
                let rim = Circle::new(bore(x), mm(5.0), Sense::Forward).unwrap();
                let touch = rail.touch(&rim, &over, zone);
                assert_eq!(touch.is_some(), touches, "{z} {gap}");
                if let Some(touch) = touch {
                    assert!(rail.stands(&touch, &wall(x)), "{z} {gap}");
                    assert!(!rail.stands(&touch, &wall(9.5 + 1.000_05 * gap * zone)));
                    assert!(!rail.stands(&touch, &wall(9.5 + 2.0 * gap * zone)));
                }
            }
        }
    }

    /// The arc of the rim of radius 5 round `(9.5, 0)` that starts at a parameter of `2^47` and
    /// ends short of the point `(14.5, 0)`, where a unit in the last place is a 32nd: that point's
    /// angle rounds onto its end, and it is not there. An arc through the point comes to it, also
    /// one that starts a million turns out.
    #[test]
    fn an_arc_comes_to_a_point_only_where_it_runs() {
        let f = Frame::new(Point3::new(9.5, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
        let rim = Circle::new(f, Length::from_mm(5.0), Sense::Forward).unwrap();
        let at = Point3::new(14.5, 0.0, 5.0);
        let comes = |from: f64, sweep: f64| {
            let over = Extent1d::new(from, from + sweep).unwrap();
            arc_comes_to(&rim, &over, at - f.origin(), 1e-5)
        };
        let far = f64::from(1 << 24) * f64::from(1 << 23);
        let over = Extent1d::new(far, far + 3.0625).unwrap();
        assert!(rim.invert(at, Some(&over)).is_inside());
        assert!((rim.point(far + 3.0625) - at).length() > 0.07);
        assert!(!comes(far, 3.0625));
        assert!(comes(-1.0, 2.0) && comes(5.5, 1.5) && comes(6e6, 6.0));
        // an end of it, and one just short
        assert!(comes(0.0, 3.0) && comes(1e-6, 3.0) && !comes(3e-6, 3.0));
    }

    /// A step's input whose edit so far left one face in thousands of pieces, most of them gone
    /// since, and made another of all the walls: every entry and piece is paid for and polls the
    /// stop, and the wall not allowed among that face's origins, the last of them, is named.
    #[test]
    fn a_long_edit_so_far_is_read_once_and_paid_by_the_entry() {
        let body = cuboid([0.0; 3], [1.0; 3]);
        let f: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let [split, made, .., last] = f[..] else {
            unreachable!()
        };
        let mut so_far = Changes::default();
        let pieces = (0..5000).map(|k| FaceId::from_raw(100 + k)).chain([split]);
        so_far.faces.split = vec![scx_brep::Split {
            from: split,
            pieces: pieces.collect(),
        }];
        let origins = f.iter().map(|g| Origin::Face(*g)).collect();
        so_far.faces.created = vec![(made, Origins::new(origins))];
        let mut step = Changes::default();
        step.faces.removed = vec![made];
        let read = |ok: &[FaceId], also: &BTreeSet<FaceId>, limit: usize, halt: usize| {
            let (mut used, stop) = (0, Stop::new());
            let got = first_past(&body, (&body, Some(&so_far)), (ok, also), &step, |n| {
                stop.check()?;
                used += n;
                if used == halt {
                    stop.set();
                }
                if used > limit {
                    return Err(InsertError::Exhausted(
                        Budget::new(0).charge(1).unwrap_err(),
                    ));
                }
                Ok::<(), InsertError>(())
            });
            (got, used)
        };
        let (all, but_last) = (BTreeSet::from([last]), BTreeSet::new());
        let ok = &f[..f.len() - 1];
        for (also, named) in [(&all, None), (&but_last, Some(last))] {
            let (got, used) = read(ok, also, usize::MAX, 0);
            assert_eq!(got, Ok(named));
            // the faces allowed, the split and its pieces, the origins, the body's faces, and the
            // face changed; of the wall left out, itself and the face made of it
            let left_out = if named.is_some() { 2 } else { 0 };
            assert_eq!(
                used,
                ok.len() + also.len() + 1 + 5001 + 2 * f.len() + left_out + 1
            );
            assert_eq!(read(ok, also, used, 0).0, Ok(named));
            let short = read(ok, also, used - 1, 0).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            // a stop in the walk ends it at the next entry
            for halt in [1, 2500, 5010, used - 1] {
                let (got, at) = read(ok, also, usize::MAX, halt);
                assert_eq!((got, at), (Err(InsertError::Stopped), halt));
            }
        }
        // the split face not allowed: each piece is walked, and only the live one is named
        step.faces.removed = vec![split];
        let step_named = first_past(
            &body,
            (&body, Some(&so_far)),
            (&f[1..], &but_last),
            &step,
            |_| Ok::<(), InsertError>(()),
        );
        assert_eq!(step_named, Ok(Some(split)));
    }

    /// Two unequal rounds on a disc's rim and an eccentric hole's, only the disc's first foot off the
    /// flat, read at the same cost whether the flat has 24 more holes or none (#649): every unit is
    /// paid and the stop is polled, also where the last look, down the disc's wall, says no. Where
    /// both feet are off, the plan's own list says no, and reading it is paid for too.
    #[test]
    fn unequal_rims_are_read_without_walking_the_flat() {
        let mm = Length::from_mm;
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut read = |hole: Vec3, notched: bool, more: u32, third: Option<f64>, meets: bool| {
            let mut post = |[x, y, z]: [f64; 3], r: f64, high: f64, seam: Vec3| {
                let f = Frame::new(Point3::new(x, y, z), Vec3::Z, seam).unwrap();
                let made = scx_make::cylinder(&f, mm(r), mm(high), &mut cx);
                made.unwrap().body
            };
            let mut tools = vec![post([9.9, 0.0, -1.0], 5.0, 7.0, hole)];
            if let Some(x) = third {
                tools.push(post([x, 0.0, -1.0], 2.0, 7.0, Vec3::Y));
            }
            if notched {
                // up to 0.3 below the top, less than the disc's round reaches down
                tools.push(post([-15.0, 0.0, -1.0], 1.0, 5.7, Vec3::X));
            }
            tools.extend((0..more).map(|k| {
                let (x, y) = (f64::from(k % 4) * 1.5 - 8.0, f64::from(k / 4) * 1.5 - 4.0);
                post([x, y, -1.0], 0.4, 7.0, Vec3::X)
            }));
            let disc = post([0.0; 3], 15.0, 5.0, -Vec3::X);
            let body = tools.iter().fold(disc, |b, tool| {
                let cut = boolean(&b, tool, BooleanOp::Subtract, &mut cx);
                cut.unwrap().body
            });
            let ask = |(r, size)| {
                let rim = |e: &scx_brep::Edge<'_>| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } => c.frame().origin().z == 5.0 && c.radius() == mm(r),
                    _ => false,
                };
                BlendAsk {
                    edges: vec![body.edges().find(rim).unwrap().id()],
                    size: Size::Radius(mm(size)),
                    section: Section::Circle,
                }
            };
            let mut asks = [(15.0, 0.5), (5.0, 0.3)].map(ask).to_vec();
            if third.is_some() {
                asks.push(ask((2.0, 0.2)));
            }
            let tol = doc.resolution().approx();
            let mut free = Budget::unlimited();
            let plan = crate::plan::plan(&body, &asks, tol, &mut free, &stop).unwrap();
            let meet = |budget: &mut Budget, stop: &Stop| {
                let mut scratch = Scratch::new();
                let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                rims_meet(&body, &plan, &asks, budget, &cx)
            };
            let mut free = Budget::unlimited();
            assert_eq!(meet(&mut free, &stop), Ok(meets));
            let paid = free.used();
            assert!(paid > 0);
            assert_eq!(meet(&mut Budget::new(paid), &stop), Ok(meets));
            for grant in 0..paid {
                let short = meet(&mut Budget::new(grant), &stop);
                assert_eq!(
                    short,
                    Err(InsertError::Exhausted(Exhausted { limit: grant })),
                    "{grant} of {paid}, third at {third:?}, seam {hole:?}, notched {notched}, {more} extra holes"
                );
            }
            let set = Stop::new();
            set.set();
            let mut free = Budget::unlimited();
            assert_eq!(meet(&mut free, &set), Err(InsertError::Stopped));
            assert_eq!(free.used(), 0);
            paid
        };
        for (hole, notched) in [(Vec3::X, false), (Vec3::X, true), (-Vec3::X, false)] {
            let case = format!("hole's seam {hole:?}, notched {notched}");
            let meets = hole == Vec3::X && !notched;
            assert_eq!(
                read(hole, notched, 0, None, meets),
                read(hole, notched, 24, None, meets),
                "{case}"
            );
        }
        // A third round clear of both, then reaching the disc's round or the bore's: these two it is
        // cut with. In the latter two the rims themselves are still apart by 0.6 and 0.4.
        for x in [-8.0, -12.4, 2.5] {
            read(Vec3::X, false, 0, Some(x), true);
        }
    }

    /// Every use of both walls is paid for and polls the stop, the rims and seams passed over among
    /// them, though a circle's heights cost nothing (row `PF9841`): on a disc with a blind hole 3
    /// deep, both top rims whole, the disc's lower one in 20 arcs. A round of 1 clears both floors;
    /// for one of 4 the hole's floor, the last edge that counts, is too high.
    #[test]
    fn the_walk_down_two_walls_is_charged_a_use_and_polls_the_stop() {
        let mm = Length::from_mm;
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut post = |x: f64, z: f64, r: f64| {
            let f = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            scx_make::cylinder(&f, mm(r), mm(5.0), &mut cx)
                .unwrap()
                .body
        };
        let (disc, hole) = (post(0.0, 0.0, 15.0), post(9.9, 2.0, 5.0));
        let bored = boolean(&disc, &hole, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let circle = |z: f64, r: f64| {
            let at_height = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => c.frame().origin().z == z && c.radius() == mm(r),
                _ => false,
            };
            bored.edges().find(at_height).unwrap()
        };
        let rims = [circle(5.0, 15.0).id(), circle(5.0, 5.0).id()];
        let low = circle(0.0, 15.0);
        let EdgeShape::Curve { interval, .. } = low.shape() else {
            unreachable!()
        };
        let mut draft = bored.edit();
        for k in (1..20).rev() {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 20.0;
            draft.split_edge(low.id(), t).unwrap();
        }
        let body = draft.finish(&doc).unwrap().0;
        let top = body
            .faces()
            .find(|f| rims.iter().all(|r| f.uses().any(|u| u.edge().id() == *r)))
            .unwrap()
            .id();
        let rounds = |sizes: [f64; 2]| -> Vec<Round> {
            let one = |(i, (e, size)): (usize, (EdgeId, f64))| {
                let ask = BlendAsk {
                    edges: vec![e],
                    size: Size::Radius(mm(size)),
                    section: Section::Circle,
                };
                let (nets, mut flats) = (Nets::default(), Flats::default());
                let mut free = Budget::unlimited();
                section(
                    &body, i, 0, &ask, e, true, &nets, &mut flats, &mut free, &cx,
                )
                .unwrap()
                .unwrap()
            };
            rims.into_iter().zip(sizes).enumerate().map(one).collect()
        };
        let walls = body.faces().filter(|f| f.id() != top);
        let uses: usize = walls
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(|f| f.uses().count())
            .sum();
        assert!(uses >= 25, "{uses}");
        // The hole is only 3 deep. A 4 mm round fits on the disc alone.
        for (outer, inner, clears) in [
            (1.0, 1.0, true),
            (4.0, 4.0, false),
            (4.0, 1.0, true),
            (1.0, 4.0, false),
        ] {
            let size = format!("{outer}/{inner}");
            let rounds = rounds([outer, inner]);
            let walk = |budget: &mut Budget, stop: &Stop| {
                walls_past(&body, &rounds, top, 1e-5, budget, stop)
            };
            let mut free = Budget::unlimited();
            assert_eq!(walk(&mut free, &stop), Ok(clears), "{size}");
            let paid = free.used();
            if clears {
                assert_eq!(paid, uses as u64);
            } else {
                // all of the disc's wall, and the hole's down to its floor
                assert!(paid > 20 && paid <= uses as u64, "{paid} of {uses}");
            }
            assert_eq!(walk(&mut Budget::new(paid), &stop), Ok(clears), "{size}");
            // short by one and by all of it: never an answer
            for grant in [paid - 1, 0] {
                let short = walk(&mut Budget::new(grant), &stop);
                assert!(
                    matches!(short, Err(InsertError::Exhausted(_))),
                    "{size}: {short:?}"
                );
            }
            let set = Stop::new();
            set.set();
            let mut free = Budget::unlimited();
            assert_eq!(walk(&mut free, &set), Err(InsertError::Stopped), "{size}");
            assert_eq!(free.used(), 0);
        }

        // The chord must clear the same floor. With the rail starting off the
        // flat, contact alone and mixed sections must not qualify as a return.
        let [outer, inner] = rims;
        let chamfer = |edge, size| BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(crate::Chamfer::Equal(mm(size))),
            section: Section::Chord,
        };
        let pair = |asks: [BlendAsk; 2]| {
            rims.into_iter()
                .zip(asks)
                .enumerate()
                .map(|(i, (e, ask))| {
                    let mut r = section(
                        &body,
                        i,
                        i,
                        &ask,
                        e,
                        true,
                        &Nets::default(),
                        &mut Flats::default(),
                        &mut Budget::unlimited(),
                        &cx,
                    )
                    .unwrap()
                    .unwrap();
                    r.off = r.faces.map(|f| f == top);
                    r
                })
                .collect::<Vec<_>>()
        };
        let returns = |asks| {
            let budget = &mut Budget::unlimited();
            returning_rims(&body, &pair(asks), top, 1e-5, budget, &stop).unwrap() == Some(true)
        };
        assert!(returns(rims.map(|edge| chamfer(edge, 0.5))));
        // the wall is 0.1 thick: as thick as the chamfer, each rail touches the other rim (#2365)
        assert!(returns(rims.map(|edge| chamfer(edge, 0.1))));
        assert!(!returns(rims.map(|edge| chamfer(edge, 0.099))));
        assert!(!returns([chamfer(outer, 0.5), chamfer(inner, 0.3)]));
        let round = BlendAsk {
            edges: vec![outer],
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        };
        assert!(!returns([round, chamfer(inner, 0.5)]));
        for (size, clears) in [(0.5, true), (3.0, false)] {
            let asks = rims.map(|edge| chamfer(edge, size));
            let flats = BTreeSet::from([top]);
            let meets = |budget: &mut Budget| chamfer_rims_meet(&body, &asks, &flats, budget, &cx);
            let both = clears.then_some((rims.to_vec(), mm(size)));
            assert_eq!(meets(&mut Budget::unlimited()), Ok(both));
            assert!(matches!(
                meets(&mut Budget::new(0)),
                Err(InsertError::Exhausted(_))
            ));
            let cuts = pair(rims.map(|edge| chamfer(edge, size)));
            let walk = |budget: &mut Budget, stop: &Stop| {
                walls_past(&body, &cuts, top, 1e-5, budget, stop)
            };
            assert_eq!(walk(&mut Budget::unlimited(), &stop), Ok(clears));
            assert!(matches!(
                walk(&mut Budget::new(0), &stop),
                Err(InsertError::Exhausted(_))
            ));
            let set = Stop::new();
            set.set();
            assert_eq!(
                walk(&mut Budget::unlimited(), &set),
                Err(InsertError::Stopped)
            );
        }
    }

    /// The side of a cylinder of radius 5 and height 2 is what a net end's cylinder made at the end
    /// beside it, not at the edge's other end, nor where that cylinder leans or is another.
    #[test]
    fn a_side_is_a_net_ends_only_on_its_cylinder_and_at_its_end() {
        let doc = Document::default();
        let size = [5.0, 2.0].map(Length::from_mm);
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, size[0], size[1], &doc)
            .unwrap()
            .body;
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let end = |lean: f64, r: f64, low: bool| NetEnd {
            round: 0,
            surface: Surface::Cylinder(
                scx_surface::Cylinder::new(
                    Frame::new(
                        Point3::new(0.0, 0.0, 0.0),
                        Vec3::new(lean, 0.0, 1.0),
                        Vec3::new(1.0, 0.0, 0.0),
                    )
                    .unwrap(),
                    Length::from_mm(r),
                    Sense::Forward,
                )
                .unwrap(),
            ),
            at: Point3::new(5.0, 0.0, if low { 0.0 } else { 10.0 }),
            into: if low { z } else { -z },
            half: 5.0,
        };
        assert!(end(0.0, 5.0, true).made(side, 1e-5));
        assert!(!end(0.0, 5.0, false).made(side, 1e-5));
        assert!(!end(1e-4, 5.0, true).made(side, 1e-5));
        assert!(!end(0.0, 5.0001, true).made(side, 1e-5));
    }

    /// A block x 0..10, y 0..5, z 0..20 with a notch through it along y, its outline the
    /// points `notch` from (3, 0) to (5, 0) or, with `arch`, straight sides to z = 5 under a half round of 1.
    fn notched(notch: &[[f64; 2]], arch: bool) -> Brep {
        let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
        let mut at = vec![[0.0, 0.0]];
        at.extend(notch);
        at.extend([[10.0, 0.0], [10.0, 20.0], [0.0, 20.0], [0.0, 0.0]]);
        let segs = at
            .windows(2)
            .map(|w| {
                if arch && w[0][1] == 5.0 && w[1][1] == 5.0 {
                    let mid = Point2::new(0.5 * (w[0][0] + w[1][0]), 5.0);
                    Segment::arc(mid, p(w[0]), p(w[1]), Sense::Reversed)
                } else {
                    Segment::line(p(w[0]), p(w[1]))
                }
            })
            .collect();
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        // the plane x, z, its normal -y
        let o = Point3::new(0.0, 5.0, 0.0);
        let f = Frame::new(o, Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let mm = Length::from_mm;
        let over = Span::new(mm(0.0), mm(5.0));
        extrude(&region, &f, over, &mut cx).unwrap().body
    }

    /// The edges of the face y = 0 of `b`, read as a round's face cut on the ledge z = 0, that are
    /// the ledge's own opening where the round ends on the plane through `at` of normal `n`; every
    /// edge but those on z = 0 and the block's own outline is a contact.
    fn theirs(b: &Brep, at: [f64; 3], n: [f64; 3]) -> usize {
        let v = |q: [f64; 3]| Vec3::new(q[0], q[1], q[2]);
        let front = b
            .faces()
            .find(|f| {
                (f.uses().map(scx_brep::Use::edge)).all(|e| {
                    e.ends()
                        .iter()
                        .all(|&v| b.vertex(v).unwrap().point().y.abs() < 1e-9)
                })
            })
            .unwrap();
        let ledge = Ledged {
            at: Point3::new(0.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 1.0),
            far: None,
        };
        let outline =
            |q: Point3| q.z < 1e-9 || q.x < 1e-9 || q.x > 10.0 - 1e-9 || q.z > 20.0 - 1e-9;
        let contact = |e: EdgeId| {
            let [p, q] = b
                .edge(e)
                .unwrap()
                .ends()
                .map(|v| b.vertex(v).unwrap().point());
            !(outline(p) && outline(q))
        };
        let far = (Point3::new(at[0], at[1], at[2]), unit(v(n)).unwrap());
        ledge_rims(
            b,
            &BTreeSet::from([front.id()]),
            &contact,
            (&ledge, far),
            1e-6,
        )
        .len()
    }

    const DOWN: [f64; 3] = [0.0, 0.0, -1.0];

    /// A notch 18 high is one opening of the ledge under a far end at 20. A far end that slants
    /// down to meet the notch's roof, though its height over the edge x = 0 is 20 yet, is reached.
    #[test]
    fn a_rim_is_the_ledge_s_until_the_far_end_itself() {
        let b = notched(&[[3.0, 0.0], [3.0, 18.0], [5.0, 18.0], [5.0, 0.0]], false);
        assert_eq!(theirs(&b, [0.0, 0.0, 20.0], DOWN), 3);
        // z = 20 - x: 15 over the notch's far side, 17 over its near one
        assert_eq!(theirs(&b, [0.0, 0.0, 20.0], [-1.0, 0.0, -1.0]), 0);
        // z = 20 - x / 4: 18.75 there, clear
        assert_eq!(theirs(&b, [0.0, 0.0, 20.0], [-1.0, 0.0, -4.0]), 3);
    }

    /// An arched roof whose ends are at 5 and whose crown is at 6: a far end at 5.5 is reached
    /// between its vertices, one within the tolerance of the crown is not told, one past it is clear.
    #[test]
    fn a_rim_is_read_between_its_vertices() {
        let b = notched(&[[3.0, 0.0], [3.0, 5.0], [5.0, 5.0], [5.0, 0.0]], true);
        assert_eq!(theirs(&b, [0.0, 0.0, 5.5], DOWN), 0);
        assert_eq!(theirs(&b, [0.0, 0.0, 6.0 + 5e-7], DOWN), 0);
        assert_eq!(theirs(&b, [0.0, 0.0, 6.0 + 1e-5], DOWN), 3);
    }

    /// A second pocket whose corner touches the notch's roof at one point of the face: the
    /// notch's four edges, its roof now in two, and none of the pocket's.
    #[test]
    fn a_rim_goes_on_round_its_own_opening_at_a_shared_point() {
        let b = notched(&[[3.0, 0.0], [3.0, 5.0], [5.0, 5.0], [5.0, 0.0]], false);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        // a cube on its corner (4, 0, 5), its diagonal up
        let turn = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 1.0, 1.0),
            Vec3::new(1.0, -1.0, 0.0),
        )
        .unwrap();
        let [x, y, z] = [turn.x().as_vec(), turn.y().as_vec(), turn.z().as_vec()];
        let up = |v: Vec3| Vec3::new(v.dot(x), v.dot(y), v.dot(z));
        let f = Frame::new(
            Point3::new(4.0, 0.0, 5.0),
            up(Vec3::new(0.0, 0.0, 1.0)),
            up(Vec3::new(1.0, 0.0, 0.0)),
        )
        .unwrap();
        let cube = scx_make::block(&f, [Length::from_mm(1.0); 3], &mut cx)
            .unwrap()
            .body;
        let b = boolean(&b, &cube, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        assert_eq!(theirs(&b, [0.0, 0.0, 20.0], DOWN), 4);
    }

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
            touches: false,
            against: None,
            ledge: false,
            owed: None,
        };
        let r = Round {
            chain: 0,
            edge: edge.id(),
            ask: 0,
            start: at(x0),
            dir: Vec3::new(1.0, 0.0, 0.0),
            feet: [Vec3::new(0.0, side, 0.0), Vec3::new(0.0, 0.0, -1.0)],
            circle: None,
            equal_chamfer: None,
            ends: [edge.start().id(), edge.end().id()],
            faces: [face.id(); 2],
            blend: None,
            turned: None,
            walls: [None; 2],
            taper: None,
            off: [false; 2],
            floors: [None; 2],
            note: None,
            arcs: Vec::new(),
            across: Vec::new(),
            beside: Vec::new(),
            landed: <[_; 2]>::default(),
        };
        (r, [cut(x0, 1.0), cut(x0 + 10.0, -1.0)])
    }

    /// A slab of 2 along x between its two ends, and past each neighbour's wall a wedge longer than
    /// it, from the plane that leans 0.3 outwards: over the triangle (0, 0), (2, 0), (0, -0.5) of y
    /// and z the parts end at both planes, over the rest of the slab at 0 and at 2. By hand
    /// `2 (1.25^2 + 0.125) + 2 * 0.3 / 3`. Each of the six Booleans is on the one balance, and one
    /// that ends before any of them ends the blend as spent.
    #[test]
    fn gaps_cut_at_both_ends_are_on_the_blends_balance() {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let low = Frame::new(
            Point3::new(0.0, -0.25, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let slab = scx_make::block(&low.unwrap(), [mm(2.0), mm(1.25), mm(1.25)], &mut cx)
            .unwrap()
            .body;
        let (r, mut cuts) = chamfer(&slab, 0.0, 0.0, 1.0);
        cuts[1].at = Point3::new(2.0, 0.0, 0.0);
        for (c, end) in cuts.iter_mut().zip([1.0, -1.0]) {
            c.gap = Some(Gap {
                vertex: r.ends[0],
                with: r.edge,
                wedge: [
                    Vec3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 2.0, 0.0),
                    Vec3::new(0.0, 0.0, -0.5),
                ],
                along: Vec3::new(-end, 0.0, 0.0),
                at: c.at,
                normal: Vec3::new(end, 0.3, 0.0),
                reach: 3.0,
            });
        }
        let run = |limit: u64, stop: &Stop| {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let made = with_gaps(&r, slab.clone(), &cuts, &mut budget, &mut cx);
            (made.map(|b| b.unwrap()), budget.used())
        };
        let (made, work) = run(u64::MAX, &stop);
        let made = made.unwrap();
        let got = scx_mass::volume(
            &made,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        );
        let by_hand = 2.0 * (1.25 * 1.25 + 0.125) + 0.2;
        assert!((got.unwrap().value - by_hand).abs() < 1e-9);

        // the work of each step, asked on its own
        let mut steps = Vec::new();
        let mut step = |d: Done<NoItems>| {
            steps.push(d.report.work);
            d.body
        };
        let mut whole = slab.clone();
        let mut wedges = Vec::new();
        for (c, far) in cuts.iter().zip(cuts.iter().rev()) {
            let corners = c.gap.unwrap().corners(c.at).unwrap();
            let rings = vec![
                vec![0, 1, 2],
                vec![3, 4, 5],
                vec![0, 1, 4, 3],
                vec![1, 2, 5, 4],
                vec![2, 0, 3, 5],
            ];
            let wedge = polyhedron(&corners, &oriented(&corners, rings), &mut cx);
            let wedge = wedge.unwrap().body;
            let size = corners.iter().map(|q| (*q - far.at).length());
            let big = 1.0 + 2.0 * size.fold(0.0, f64::max);
            let flat = far.normal.any_perp().into();
            let short = step(half_of(&wedge, far.at, far.normal, flat, big, &mut cx).unwrap());
            whole = step(boolean(&whole, &short, BooleanOp::Union, &mut cx).unwrap());
            wedges.push(wedge);
        }
        let both = step(boolean(&wedges[0], &wedges[1], BooleanOp::Intersect, &mut cx).unwrap());
        step(boolean(&whole, &both, BooleanOp::Union, &mut cx).unwrap());
        assert_eq!(steps.len(), 6);
        assert!(steps.iter().all(|w| *w > 0), "{steps:?}");
        assert_eq!(steps.iter().sum::<u64>(), work, "{steps:?}");

        // spent before each step, between the clips and at the common part too, and in the last
        let mut before = 0;
        for limit in steps.iter().map(|w| {
            before += w;
            before - w
        }) {
            for limit in [limit, limit + 1] {
                let (short, used) = run(limit, &stop);
                let kind = short.map(|_| ()).unwrap_err().kind();
                assert_eq!(kind, ErrorKind::Exhausted, "{limit} of {work}: {steps:?}");
                assert!(used > limit, "{used} of {limit}");
            }
        }
        let kind = |limit: u64, stop: &Stop| run(limit, stop).0.map(|_| ()).map_err(|e| e.kind());
        assert_eq!(kind(work - 1, &stop), Err(ErrorKind::Exhausted));
        assert_eq!(kind(work, &stop), Ok(()));
        let asked = Stop::new();
        asked.set();
        assert_eq!(kind(u64::MAX, &asked), Err(ErrorKind::Cancelled));
    }

    /// A cubic from (0, 0) to (3, 0), its controls evenly spaced along x at the ordinates
    /// 0, `h`, -`h`, 0 (t2 1222eN): its ends and its middle lie on the x axis, and at one
    /// quarter it stands `9 h / 32` off it.
    fn wave(h: f64) -> Curve {
        let at = |x: f64, y: f64| [x, y, 0.0];
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![at(0.0, 0.0), at(1.0, h), at(2.0, -h), at(3.0, 0.0)];
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    /// An edge whose middle lies on its chord is no straight one (row PF4948, t2 1222eN); a
    /// line held as a cubic is, and a bow `tol` holds along the edge it does not hold ten
    /// lengths past it.
    #[test]
    fn a_wave_through_its_chord_does_not_carry_on_straight() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let straight = |h: f64, past: f64| carries_on_straight(&wave(h), over, 3.0, past, 1e-5);
        assert!((wave(0.5).point(0.25).y - 4.5 / 32.0).abs() < 1e-12);
        assert!(wave(0.5).point(0.5).y.abs() < 1e-12);
        assert!(!straight(0.5, 1.0));
        assert!(straight(0.0, 1.0));
        assert!(straight(0.0, 30.0));
        assert!(straight(5e-6, 1.0));
        assert!(!straight(5e-6, 30.0));
    }

    /// A face's edge that dips behind the wall's plane between its ends and its middle is not
    /// held on its open side (row PF4948, t2 1222eN); one on the plane, and an arc that only
    /// touches it, are.
    #[test]
    fn a_wave_through_the_walls_plane_is_not_held_open() {
        let tol = 1e-5;
        let y = Vec3::new(0.0, 1.0, 0.0).normalized().unwrap();
        let held = |curve: &Curve, over: Extent1d| {
            let mut reach = scx_curve::AxialRange::new(Point3::ORIGIN, y, 0.5 * tol).unwrap();
            reach.add(curve, over).unwrap();
            // the rest of the face, on the open side
            reach.add_point(Point3::new(0.0, 4.0, 0.0)).unwrap();
            held_open(reach, tol)
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        assert!(!held(&wave(0.5), over));
        assert!(!held(&wave(-0.5), over));
        assert!(!held(&wave(1e-3), over));
        assert!(held(&wave(0.0), over));
        let circle = |y: f64| {
            let z = Vec3::new(0.0, 0.0, 1.0);
            let f = Frame::new(Point3::new(0.0, y, 0.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap())
        };
        let turn = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
        assert!(held(&circle(2.0), turn));
        assert!(!held(&circle(1.99), turn));
    }

    /// A small bore's mouth the rail crosses is along none of it, wherever its seam is (row
    /// PF4948, t2 1222eN: with the seam on the rail its ends and its middle are on it); a line
    /// along the rail is, over its own stretch, and so is a coaxial arc on a turned round's.
    #[test]
    fn a_bores_mouth_across_a_rail_is_not_along_it() {
        let tol = 1e-5;
        let z = Vec3::new(0.0, 0.0, 1.0);
        let circle = |c: [f64; 3], x: Vec3, r: f64| {
            let f = Frame::new(Point3::new(c[0], c[1], c[2]), z, x).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let (ex, ey) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let turn = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_make::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &mut cx)
            .unwrap()
            .body;
        // its rail 0 runs along x at y = 1
        let (mut r, _) = chamfer(&body, 0.0, 0.0, 1.0);
        for x in [ex, ey] {
            let mouth = circle([5.0, 1.0, 0.0], x, 0.05);
            assert_eq!(along_rail(&r, 0, &mouth, turn, tol), None);
        }
        let line = |y: f64| Curve::Line(Line::new(Point3::new(2.0, y, 0.0), ex).unwrap());
        let over = Extent1d::new(0.0, 3.0).unwrap();
        let on = along_rail(&r, 0, &line(1.0), over, tol).unwrap();
        assert!((on[0] - 2.0).abs() < 1e-12 && (on[1] - 5.0).abs() < 1e-12);
        assert_eq!(along_rail(&r, 0, &line(1.1), over, tol), None);
        assert_eq!(
            at_on_rail(&r, 0, Point3::new(2.0, 1.0, 0.0)),
            Some((2.0, 1.0))
        );
        // covered whole by one stretch or by several, in either order; not by one that only
        // overlaps it, nor beside a gap
        let on_a_run = |r: &Round, met: [f64; 2], held: &[[f64; 2]], rho: f64, run: [f64; 2]| {
            let mut held: Vec<_> = held.iter().flat_map(|h| on_run(r, *h, run)).collect();
            let ahead = rail_covered(r, met, &held, rho, tol);
            held.reverse();
            assert_eq!(
                ahead,
                rail_covered(r, met, &held, rho, tol),
                "{met:?} {held:?}"
            );
            ahead
        };
        let covered = |r: &Round, met: [f64; 2], held: &[[f64; 2]], rho: f64| {
            on_a_run(r, met, held, rho, [0.0, 10.0])
        };
        assert!(covered(&r, on, &[[0.0, 10.0]], 1.0));
        assert!(covered(&r, on, &[[0.0, 3.0], [3.0, 4.5], [4.5, 5.0]], 1.0));
        assert!(!covered(&r, on, &[[0.0, 3.0], [3.5, 9.0]], 1.0));
        assert!(!covered(&r, on, &[[4.0, 9.0]], 1.0));
        assert!(!covered(&r, on, &[[0.0, 4.0]], 1.0));
        assert!(!covered(&r, on, &[[5.0, 9.0]], 1.0));
        assert!(!covered(&r, on, &[], 1.0));
        // a contact shorter than the tolerance is held only where a stretch overlaps it, not by
        // nothing, by one far off or by one it only meets (t2 1222uQ)
        let short = [2.0, 2.0 + 0.5 * tol];
        assert!(covered(&r, short, &[[0.0, 10.0]], 1.0));
        assert!(covered(&r, short, &[[2.0 + 0.25 * tol, 10.0]], 1.0));
        for held in [&[][..], &[[6.0, 9.0]], &[[0.0, 1.0]], &[[0.0, 2.0]]] {
            assert!(!covered(&r, short, held, 1.0), "{held:?}");
        }

        // the edge turned about (0, -10): its rail 0 the circle of radius 11
        let axis = -z;
        r.turned = Some(Turned {
            centre: Point3::new(0.0, -10.0, 0.0),
            axis,
            radius: 10.0,
            sweep: 1.0,
            whole: false,
        });
        let arc = circle([0.0, -10.0, 0.0], ey, 11.0);
        // angles about +z from +y, the edge's about -z
        let part = Extent1d::new(-0.75, -0.25).unwrap();
        let on = along_rail(&r, 0, &arc, part, tol).unwrap();
        assert!((on[0] - 0.25).abs() < 1e-12 && (on[1] - 0.75).abs() < 1e-12);
        let tau = std::f64::consts::TAU;
        // over the seam: the stretches as read a turn off
        assert!(covered(
            &r,
            on,
            &[[0.2 - tau, 0.5 - tau], [0.5, 0.75]],
            11.0
        ));
        assert!(!covered(&r, on, &[[0.5 - tau, 0.9 - tau]], 11.0));
        assert!(!covered(&r, on, &[[0.75, 0.9]], 11.0));
        // a rail over a quarter turn, or over 5.5, beside one coaxial edge of 5.5, whole or split
        // at 3 and 4, each as read or a turn off (t2 1222qU): a contact is held only on the run
        let pieces = [vec![[0.0, 5.5]], vec![[0.0, 3.0], [3.0, 4.0], [4.0, 5.5]]];
        for (whole, off) in [(0, 0.0), (1, 0.0), (0, -tau), (1, -tau), (0, tau), (1, tau)] {
            let held: Vec<_> = pieces[whole].iter().map(|h| h.map(|x| x + off)).collect();
            let on = |met: [f64; 2], run: [f64; 2]| on_a_run(&r, met, &held, 11.0, run);
            let quarter = [0.0, 0.5 * PI];
            assert!(on([0.0, 0.5 * PI], quarter));
            assert!(on([0.5 - tau, 1.0 - tau], quarter));
            assert!(!on([2.0, 3.0], quarter));
            assert!(!on([1.0, 2.0], quarter));
            assert!(!on([4.0, 5.5], quarter));
            assert!(!on([-0.5, 0.5], quarter));
            assert!(on([0.0, 5.5], [0.0, 5.5]));
            assert!(on([4.0, 5.5], [0.0, 5.5]));
            assert!(on([4.0 - tau, 5.5 - tau], [0.0, 5.5]));
            assert!(!on([5.0, 5.6], [0.0, 5.5]));
            assert!(!on([-0.1, 0.5], [0.0, 5.5]));
        }
        // the same of a short contact on the quarter turn, as read or a turn off
        let quarter =
            |met: [f64; 2], held: &[[f64; 2]]| on_a_run(&r, met, held, 11.0, [0.0, 0.5 * PI]);
        for off in [0.0, -tau, tau] {
            let short = [1.0 + off, 1.0 + off + 0.5 * tol / 11.0];
            assert!(quarter(short, &[[0.0, 5.5]]));
            assert!(quarter(short, &[[0.5 - tau, 1.2 - tau]]));
            for held in [&[][..], &[[1.3, 5.5]], &[[0.0, 0.5]], &[[2.0, 5.5]]] {
                assert!(!quarter(short, held), "{held:?}");
            }
        }
        for off in [
            circle([0.0, -10.0, 0.0], ey, 11.1),
            circle([0.0, -10.0, 0.1], ey, 11.0),
            circle([0.1, -10.0, 0.0], ey, 11.0),
            circle([0.0, 1.0, 0.0], ex, 0.05),
            circle([0.0, 1.0, 0.0], ey, 0.05),
        ] {
            assert_eq!(along_rail(&r, 0, &off, turn, tol), None);
        }
    }

    /// A face past the ceiling is met where the rail ends on it only if every edge of the
    /// contact is covered by the edges the ceiling shares with it (row PF4948, t2 1222lI): a
    /// 10 x 1 ceiling, its far edge broken by a notch from 3 to 7. Contacts on what is left
    /// pass, whole or split; one more over the notch, one that spills into it, one off the rail
    /// and one of another edge's face do not, whichever order they come in.
    #[test]
    fn every_edge_of_a_contact_is_on_what_the_ceiling_shares() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let mut block = |at: [f64; 3], size: [f64; 3]| {
            let f = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
            scx_make::block(&f, size.map(mm), &mut cx).unwrap().body
        };
        let whole = block([0.0, 0.0, -1.0], [10.0, 1.0, 1.0]);
        // half way down only, so that the far side stays one face
        let notch = block([3.0, 0.5, -0.5], [4.0, 1.0, 1.0]);
        // a contact: the top edge at y of a block from a to b
        let mut top = |a: f64, b: f64, y: f64| block([a, y - 1.0, -1.0], [b - a, 1.0, 1.0]);
        let (low, high) = (top(0.0, 3.0, 1.0), top(7.0, 10.0, 1.0));
        let (first, rest) = (top(0.0, 1.0, 1.0), top(1.0, 3.0, 1.0));
        let (over, spill) = (top(4.0, 6.0, 1.0), top(0.0, 4.0, 1.0));
        let (all, off) = (top(0.0, 10.0, 1.0), top(0.0, 3.0, 0.9));
        let body = boolean(&whole, &notch, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let along = |b: &Brep, y: f64| {
            let on = |p: Point3| (p.y - y).abs() < 1e-9 && p.z.abs() < 1e-9;
            b.edges()
                .find(|e| on(e.start().point()) && on(e.end().point()))
                .unwrap()
                .id()
        };
        let facing = |y: f64| {
            let e = body.edge(along(&body, y)).unwrap();
            e.fins()
                .map(|f| f.face)
                .find(|f| {
                    let n = crate::runout::outward(&body, *f).unwrap();
                    n.y.abs() > 0.5
                })
                .unwrap()
        };
        let edge = body.edge(along(&body, 0.0)).unwrap();
        let ceiling = edge
            .fins()
            .map(|f| f.face)
            .find(|f| *f != facing(0.0))
            .unwrap();
        let (mut r, _) = chamfer(&body, 0.0, 0.0, 1.0);
        r.start = edge.start().point();
        r.dir = unit(edge.end().point() - r.start).unwrap();
        r.edge = edge.id();
        r.ends = [edge.start().id(), edge.end().id()];
        r.faces = [ceiling, facing(0.0)];
        let rounds = [r];
        let far = facing(1.0);
        let other = along(&body, 1.0);
        let ends = |of: EdgeId, contact: &[(&Brep, f64)]| {
            let mut on: Vec<_> = contact
                .iter()
                .map(|(b, y)| (of, b.edge(along(b, *y)).unwrap()))
                .collect();
            let ahead = ends_on_rail(&body, &rounds, far, &on);
            on.reverse();
            assert_eq!(ahead, ends_on_rail(&body, &rounds, far, &on));
            ahead
        };
        let own = rounds[0].edge;
        assert!(ends(own, &[(&low, 1.0)]));
        assert!(ends(own, &[(&low, 1.0), (&high, 1.0)]));
        assert!(ends(own, &[(&first, 1.0), (&rest, 1.0), (&high, 1.0)]));
        assert!(!ends(own, &[(&low, 1.0), (&over, 1.0)]));
        assert!(!ends(own, &[(&spill, 1.0), (&high, 1.0)]));
        assert!(!ends(own, &[(&all, 1.0)]));
        assert!(!ends(own, &[(&low, 1.0), (&off, 0.9)]));
        assert!(!ends(other, &[(&low, 1.0)]));
    }

    /// A round's rail runs from one end plane to the other, whatever turn each is read at (row
    /// PF4948, t2 1222qU): a ring of radii 5 and 10, cut to a quarter or to three, its outer top
    /// edge's rail the bore's mouth. The whole of its own mouth is shared, and no more. Nothing is
    /// where a rod cuts the ring, its ends on no plane, nor on a round of several arcs.
    #[test]
    fn a_turned_rail_runs_from_its_start_plane_to_its_end_plane() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let rod = |at: f64, r: f64, cx: &mut Cx<'_>| {
            let f = Frame::new(Point3::new(at, 0.0, 0.0), z, x).unwrap();
            scx_make::cylinder(&f, mm(r), mm(5.0), cx).unwrap().body
        };
        let (outer, bore) = (rod(0.0, 10.0, &mut cx), rod(0.0, 5.0, &mut cx));
        let ring = boolean(&outer, &bore, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let post = rod(7.5, 3.0, &mut cx);
        let corner = Frame::new(Point3::new(0.0, 0.0, -1.0), z, x).unwrap();
        let quarter = scx_make::block(&corner, [mm(20.0), mm(20.0), mm(7.0)], &mut cx)
            .unwrap()
            .body;
        let tol = doc.resolution().approx().mm();
        let shared = |tool: &Brep, op: BooleanOp, cx: &mut Cx<'_>| {
            let body = boolean(&ring, tool, op, cx).unwrap().body;
            let top = |r: f64| {
                body.edges()
                    .find(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            ..
                        } => (c.radius().mm() - r).abs() < 1e-9 && e.start().point().z > 4.0,
                        _ => false,
                    })
                    .unwrap()
            };
            let (edge, mouth) = (top(10.0), top(5.0));
            let faces = |e: scx_brep::Edge<'_>| e.fins().map(|f| f.face).collect::<Vec<_>>();
            let ceiling = faces(edge)
                .into_iter()
                .find(|f| faces(mouth).contains(f))
                .unwrap();
            let side = faces(edge).into_iter().find(|f| *f != ceiling).unwrap();
            let wall = faces(mouth).into_iter().find(|f| *f != ceiling).unwrap();
            let (start, end) = (edge.start(), edge.end());
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                unreachable!()
            };
            let sweep = interval.max() - interval.min();
            let centre = Point3::new(0.0, 0.0, 5.0);
            let out = unit(start.point() - centre).unwrap();
            let dir = unit(curve.point(interval.min() + 1e-6) - start.point()).unwrap();
            let axis = z * z.dot(out.cross(dir)).signum();
            let (mut r, _) = chamfer(&body, 0.0, 0.0, 1.0);
            r.edge = edge.id();
            r.start = start.point();
            r.dir = axis.cross(out);
            r.feet = [out * -5.0, z * -5.0];
            r.ends = [start.id(), end.id()];
            r.faces = [ceiling, side];
            r.turned = Some(Turned {
                centre,
                axis,
                radius: 10.0,
                sweep,
                whole: false,
            });
            let held = shared_on_rail(&body, &r, 0, wall, tol);
            r.arcs = vec![(0, r.edge, 0)];
            assert!(shared_on_rail(&body, &r, 0, wall, tol).is_empty());
            r.arcs.clear();
            let rail = |met: [f64; 2]| rail_covered(&r, met, &held, 5.0, tol);
            (
                sweep,
                [
                    rail([0.0, sweep]),
                    rail([0.1 * sweep, 0.9 * sweep]),
                    rail([-0.1, 0.1]),
                    rail([sweep - 0.1, sweep + 0.1]),
                ],
            )
        };
        let (_, on) = shared(&post, BooleanOp::Subtract, &mut cx);
        assert_eq!(on, [false; 4]);
        for (op, turn) in [
            (BooleanOp::Intersect, 0.5 * PI),
            (BooleanOp::Subtract, 1.5 * PI),
        ] {
            let (sweep, on) = shared(&quarter, op, &mut cx);
            assert!((sweep - turn).abs() < 1e-9, "{sweep}");
            assert_eq!(on, [true, true, false, false], "{turn}");
        }
    }

    /// Row PF8943: the ball between a bulging and a hollow wall, whatever their radii and their
    /// angle. Where the radii are the same the wedge's middle runs along the axes' line, and the
    /// feet stood anywhere on the walls (3.9 along one and 2.9 along the other for 1 at a square
    /// corner of r 10).
    #[test]
    fn a_ball_between_a_bulging_and_a_hollow_wall_stands_its_offset_off_both() {
        let along = Vec3::new(0.0, 0.0, 1.0);
        for turn in [40.0_f64, 60.0, 90.0, 130.0].map(f64::to_radians) {
            for (bulging, hollow) in [(10.0, 10.0), (10.0, 10.0 + 1e-9), (10.0, 11.0), (15.0, 9.0)]
            {
                // the hollow wall leaves along x, the bulging one `turn` round from it
                let into = [
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
                ];
                let to_x = Vec3::new(fmath::sin(turn), -fmath::cos(turn), 0.0);
                let walls = [
                    Wall {
                        k: 0,
                        centre: Vec3::new(0.0, -hollow, 0.0),
                        radius: hollow,
                    },
                    Wall {
                        k: 1,
                        centre: to_x * bulging,
                        radius: bulging,
                    },
                ];
                for r in [0.1, 1.0, 2.0] {
                    for dir in [along, -along] {
                        let (feet, c) = two_walls(walls, into, dir, [r; 2]).unwrap();
                        let at = format!("{turn} {bulging} {hollow} {r}: {feet:?} {c:?}");
                        let off = [
                            (c - walls[0].centre).length() - hollow,
                            bulging - (c - walls[1].centre).length(),
                        ];
                        assert!(off.iter().all(|d| (d - r).abs() < 1e-12), "{at}");
                        for (foot, w) in feet.iter().zip(&walls) {
                            assert!(((*foot - c).length() - r).abs() < 1e-12, "{at}");
                            let on = (*foot - w.centre).length() - w.radius;
                            assert!(on.abs() < 1e-12, "{at}");
                        }
                        // the meeting beside the edge, not the walls' other one
                        assert!(c.length() < 5.0 * r, "{at}");
                    }
                }
            }
        }
    }

    /// The pin's `continued_wall_classifies_planes_outer_cylinders_and_bores` (#31695): a
    /// cylinder's wall keeps its material inside, a bore's outside, and a circle about an axis
    /// along the wall is behind it only wholly on the material side, `tol` clear; a wall about
    /// an axis across the round's is not read.
    #[test]
    fn continued_walls_read_outer_cylinders_and_bores() {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let mm = Length::from_mm;
        let rod = scx_make::cylinder(&Frame::WORLD, mm(9.0), mm(5.0), &mut cx).unwrap();
        let block = scx_make::block(
            &Frame::new(Point3::new(-10.0, -10.0, 0.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            [mm(20.0), mm(20.0), mm(5.0)],
            &mut cx,
        )
        .unwrap()
        .body;
        let hole = scx_make::cylinder(&Frame::WORLD, mm(4.0), mm(5.0), &mut cx)
            .unwrap()
            .body;
        let bored = boolean(&block, &hole, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let tol = doc.resolution().approx().mm();
        let outer = Continued::of(&rod.body, rod.faces.wall, z).unwrap();
        assert!(
            matches!(outer, Continued::Cone { inside: true, tan, .. } if tan == 0.0),
            "{outer:?}"
        );
        // the circle of radius 2 about (6, 0) reaches 8 < 9: behind; about (7.5, 0), 9.5: not
        assert!(outer.behind(Point3::new(6.0, 0.0, 9.0), 2.0, z, tol));
        assert!(!outer.behind(Point3::new(7.5, 0.0, 9.0), 2.0, z, tol));
        // a wall across the round's axis is not read
        assert!(Continued::of(&rod.body, rod.faces.wall, Vec3::new(1.0, 0.0, 0.0)).is_none());
        let bore = bored
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let inner = Continued::of(&bored, bore, z).unwrap();
        assert!(
            matches!(inner, Continued::Cone { inside: false, tan, .. } if tan == 0.0),
            "{inner:?}"
        );
        // the circle of radius 1 about (6, 0) keeps 5 > 4 from the axis: behind; about (4.5, 0),
        // 3.5: not
        assert!(inner.behind(Point3::new(6.0, 0.0, 1.0), 1.0, z, tol));
        assert!(!inner.behind(Point3::new(4.5, 0.0, 1.0), 1.0, z, tol));
        // a plane: the block's +x side, its outward normal +x
        let side = bored
            .faces()
            .find(|f| match f.surface() {
                Surface::Plane(p) => {
                    (p.frame().origin().x - 10.0).abs() < 1e-12
                        && Vec3::from(p.frame().z())
                            .cross(Vec3::new(1.0, 0.0, 0.0))
                            .length()
                            < 1e-12
                }
                _ => false,
            })
            .unwrap()
            .id();
        let plane = Continued::of(&bored, side, z).unwrap();
        assert!(plane.square(z));
        assert!(plane.behind(Point3::new(5.0, 0.0, 1.0), 4.0, z, tol));
        assert!(!plane.behind(Point3::new(5.0, 0.0, 1.0), 6.0, z, tol));
    }

    /// The pin's #32764 (row PF4580): a cone's wall continues as the cone, its material
    /// inside for a truncated cone and outside for a tapered hole, and a circle about an axis
    /// along it is behind it only wholly on the material side at its own height (the cone's
    /// radius there), `tol` clear. A line round does not read it (it does not hold the
    /// edge's direction).
    #[test]
    fn continued_walls_read_cones_and_tapered_holes() {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let mm = Length::from_mm;
        let tol = doc.resolution().approx().mm();
        // radius 30 at z = 0 to 25 at z = 15: 25 + (15 - z) / 3 at z
        let cone = scx_make::cone(&Frame::WORLD, [mm(30.0), mm(25.0)], mm(15.0), &mut cx).unwrap();
        let wall = Continued::of(&cone.body, cone.faces.wall, z).unwrap();
        let Continued::Cone { inside, tan, .. } = wall else {
            panic!("{wall:?}")
        };
        assert!(inside && (tan + 1.0 / 3.0).abs() < 1e-12, "{wall:?}");
        assert!(wall.square(z) && !wall.ruled());
        // at z = 15 the cone's radius is 25: a circle of 17.5 about (6.5, 0) reaches 24,
        // behind; of 18.6, 25.1: not; at z = 12 the radius is 26, so 19 (25.5) is behind
        assert!(wall.behind(Point3::new(6.5, 0.0, 15.0), 17.5, z, tol));
        assert!(!wall.behind(Point3::new(6.5, 0.0, 15.0), 18.6, z, tol));
        assert!(wall.behind(Point3::new(6.5, 0.0, 12.0), 19.0, z, tol));
        // continued past its rim at z = 18 the radius is 24: 18 about (6.5, 0) reaches 24.5
        assert!(!wall.behind(Point3::new(6.5, 0.0, 18.0), 18.0, z, tol));
        assert!(Continued::of(&cone.body, cone.faces.wall, Vec3::new(1.0, 0.0, 0.0)).is_none());
        // a hole from radius 7 at z = 0 to 10 at z = 15 in a disc of radius 40
        let disc = scx_make::cylinder(&Frame::WORLD, mm(40.0), mm(15.0), &mut cx)
            .unwrap()
            .body;
        let tool = scx_make::cone(&Frame::WORLD, [mm(7.0), mm(10.0)], mm(15.0), &mut cx)
            .unwrap()
            .body;
        let holed = boolean(&disc, &tool, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let bore = holed
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .id();
        let hole = Continued::of(&holed, bore, z).unwrap();
        let Continued::Cone { inside, tan, .. } = hole else {
            panic!("{hole:?}")
        };
        assert!(!inside && (tan - 0.2).abs() < 1e-12, "{hole:?}");
        // at z = 15 the hole's radius is 10: a circle of 8 about (19, 0) keeps 11 from the
        // axis, behind; of 9.5, 9.5: not; continued to z = 20 the radius is 11, so 8 (11) is
        // not behind
        assert!(hole.behind(Point3::new(19.0, 0.0, 15.0), 8.0, z, tol));
        assert!(!hole.behind(Point3::new(19.0, 0.0, 15.0), 9.5, z, tol));
        assert!(!hole.behind(Point3::new(19.0, 0.0, 20.0), 8.0, z, tol));
    }

    #[test]
    fn opposite_rounds_may_touch_but_not_overlap() {
        let body = scx_make::block(
            &Frame::WORLD,
            [Length::from_mm(1.0); 3],
            &mut scx_brep::op::PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let gap = body.resolution().zone().mm();
        let mut faces = body.faces().map(scx_brep::Face::id);
        let [wall, low, high] = core::array::from_fn(|_| faces.next().unwrap());
        let (mut r, rc) = chamfer(&body, 0.0, 0.0, 1.0);
        r.faces = [wall, low];
        r.circle = Some((r.feet[0] + r.feet[1], 1.0));
        for (width, expected) in [
            (2.0 - 1e-12, false),
            (2.0_f64.next_down(), true),
            (2.0, true),
            (2.0_f64.next_up(), true),
        ] {
            let (mut o, oc) = chamfer(&body, 0.0, width, -1.0);
            o.edge = body.edges().nth(1).unwrap().id();
            o.faces = [high, wall];
            o.feet.swap(0, 1);
            o.circle = Some((o.feet[0] + o.feet[1], 1.0));
            assert_eq!(apart((&r, &rc), (&o, &oc), gap), expected);
            assert_eq!(apart((&o, &oc), (&r, &rc), gap), expected);
            o.faces = [high, low];
            assert!(!apart((&r, &rc), (&o, &oc), gap));
        }
        // The same pair 2^30 along its edges: the full round still is one, and an overlap over
        // the resolution is none, though it is less than the rounding of a length that large.
        let far = f64::from(1 << 30);
        for (width, expected) in [(2.0 - f64::from(1 << 16).recip(), false), (2.0, true)] {
            let (mut r, rc) = chamfer(&body, far, 0.0, 1.0);
            r.faces = [wall, low];
            r.circle = Some((r.feet[0] + r.feet[1], 1.0));
            let (mut o, oc) = chamfer(&body, far, width, -1.0);
            o.edge = body.edges().nth(1).unwrap().id();
            o.faces = [high, wall];
            o.feet.swap(0, 1);
            o.circle = Some((o.feet[0] + o.feet[1], 1.0));
            assert_eq!(apart((&r, &rc), (&o, &oc), gap), expected, "{width}");
            assert_eq!(apart((&o, &oc), (&r, &rc), gap), expected, "{width}");
        }
        // Across a direction that leans, where the coordinates' own rounding does count, what is
        // let through stays under the resolution: moved along the edges, square to them on the
        // wall's plane, and both.
        let far = |i: u32| {
            if i == 0 {
                0.0
            } else {
                f64::from(1 << 16) * f64::from(1 << i)
            }
        };
        for (dir, n, up) in [
            ([0.8, -0.6, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, -1.0]),
            ([0.0, 0.8, -0.6], [0.6, 0.48, 0.64], [-0.8, 0.36, 0.48]),
            ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]),
        ] {
            let [dir, n, up] = [dir, n, up].map(Vec3::from_array);
            for way in [dir, n, up, dir + n + up] {
                for i in [0, 4, 14, 16, 17] {
                    let base = Point3::ORIGIN + way * far(i);
                    let pair = [(base, n), (base, -n)].map(|(at, foot)| (at, foot, dir));
                    let is = |width: f64| {
                        let stood = |(at, foot, dir): (Point3, Vec3, Vec3), by: f64| {
                            let (mut r, mut cuts) = chamfer(&body, 0.0, 0.0, 1.0);
                            r.start = at + n * by;
                            r.dir = dir;
                            r.feet = [foot, up];
                            r.circle = Some((foot + up, 1.0));
                            r.faces = [wall, low];
                            for (c, x) in cuts.iter_mut().zip([0.0, 10.0]) {
                                c.at = r.start + dir * x;
                                c.normal = dir * (1.0 - 0.2 * x);
                            }
                            (r, cuts)
                        };
                        let (r, rc) = stood(pair[0], 0.0);
                        let (mut o, oc) = stood(pair[1], width);
                        o.edge = body.edges().nth(1).unwrap().id();
                        o.faces = [wall, high];
                        let got = apart((&r, &rc), (&o, &oc), gap);
                        assert_eq!(got, apart((&o, &oc), (&r, &rc), gap));
                        got
                    };
                    let case = format!("2^{} along {way:?}, across {n:?}", 16 + i);
                    assert!(!is(2.0 - f64::from(1 << 16).recip()), "{case}");
                    // past 2^30 a wall of two radii is itself read to more than is let through
                    if i <= 14 {
                        assert!(is(2.0), "{case}");
                    }
                }
            }
        }
        // the pair of the review, 2^33 along the edges: its wall of two radii is one still
        let (u, n) = (Vec3::new(0.8, -0.6, 0.0), Vec3::new(0.6, 0.8, 0.0));
        let a = Point3::ORIGIN + u * far(17);
        let between = |width: f64, turned: bool| {
            let pair = [(a, u), (a + n * width, u)];
            if turned {
                two_radii_between([pair[1], pair[0]], -n, 1.0, 10.0, gap)
            } else {
                two_radii_between(pair, n, 1.0, 10.0, gap)
            }
        };
        for turned in [false, true] {
            assert!(between(2.0, turned) && !between(2.0 - f64::from(1 << 16).recip(), turned));
        }
        // edges that close in on each other by their directions alone
        let lean = Vec3::new(1.0, -1e-9, 0.0);
        let pair = [
            (Point3::ORIGIN, Vec3::X),
            (Point3::new(0.0, 2.0, 0.0), lean),
        ];
        assert!(!two_radii_between(pair, Vec3::Y, 1.0, 1e3, gap));
        assert!(two_radii_between(pair, Vec3::Y, 1.0, 1e-7, gap));
    }

    #[test]
    fn regions_that_touch_are_not_apart() {
        let doc = Document::default();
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

    /// Row PF3534: two rounds' run-out ends on the plane `x + y = 0`, 45 degrees aslant to
    /// their edges along x. A: the edge from `(-10, 0, 0)` to the origin between the planes
    /// `z = 0` and `y = 0`, a cross-section radius law from 2 at `x = -10` to 0.5 at its end,
    /// its feet towards +y and -z. B: a round of 0.5 about the edge through `(-1.05, 1.05,
    /// 0)` its feet towards -y. Their end sections carried onto the plane stand
    /// `0.05 sqrt 2 = 0.0707` apart, so the constant-size slack proved them apart, but A's
    /// region crosses the plane out to `y = 0.5 / (1 - 0.15) = 0.588` (the station at
    /// `x = -y` has radius `0.5 + 0.15 y`), past B's foot at `y = 0.55`: they meet. The
    /// law's carry is at least that excess (0.088 in y, 0.125 along the plane), so the pair
    /// is not proved apart.
    #[test]
    fn a_law_round_aslant_its_end_is_not_proved_apart_from_one_its_region_reaches() {
        let gap = Document::default().resolution().zone().mm();
        let law = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[2.0, 0.5],
            -10.0,
            0.1,
        )
        .unwrap();
        let interval = Extent1d::new(-10.0, 0.0).unwrap();
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let n = Vec3::new(h, h, 0.0);
        let carry = law_carry(&law, 0.0, interval, 1.0, h, 0.5).unwrap();
        assert!(carry >= (0.5 / 0.85 - 0.5) / h, "{carry}");
        let a = |slack| EndSection {
            tri: [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(-0.5, 0.5, 0.0),
                Point3::new(0.0, 0.0, -0.5),
            ],
            slack,
            shares: true,
        };
        let b = EndSection {
            tri: [
                Point3::new(-1.05, 1.05, 0.0),
                Point3::new(-0.55, 0.55, 0.0),
                Point3::new(-1.05, 1.05, -0.5),
            ],
            slack: 0.0,
            shares: true,
        };
        assert!(apart_on(&a(0.0), &b, n, gap));
        assert!(!apart_on(&a(carry), &b, n, gap));
        // a law that does not vary carries nothing (to its rate enclosure's rounding); a plane square to the edge cuts only
        // the end's station; a law zero at the end gives no bound
        let flat = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[0.5, 0.5],
            -10.0,
            0.1,
        )
        .unwrap();
        assert!(law_carry(&flat, 0.0, interval, 1.0, h, 0.5).unwrap() < 1e-290);
        assert_eq!(law_carry(&law, 0.0, interval, 1.0, 1.0, 0.5), Some(0.0));
        let zero = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[2.0, 0.0],
            -10.0,
            0.1,
        )
        .unwrap();
        assert_eq!(law_carry(&zero, 0.0, interval, 1.0, h, 0.0), None);
    }

    /// Row PF5936: material between `x = -2` and `x = 2` outside a sphere of radius 10 about
    /// the origin, both its sphere/wall edges rounded `r`, in the plane `y = 0`. In `(x, z)`
    /// a round's section has the edge `(2, sqrt 96)`, its foot on the wall `(2, W)`, `W` the
    /// height of its centre `(2 - r, W)`, `10 + r` from the origin, and its foot on the
    /// sphere at `10 / (10 + r)` of the centre. Past `r = 2` the feet on the sphere have
    /// crossed, by 0.083 at 2.05, less than the two sagittas: the rounds overlap and are
    /// neither apart nor two halves of a full round.
    #[test]
    fn rounds_whose_feet_cross_on_a_sphere_are_not_two_halves() {
        let gap = Document::default().resolution().zone().mm();
        let ends = |r: f64| {
            let w = ((10.0 + r) * (10.0 + r) - (2.0 - r) * (2.0 - r)).sqrt();
            let k = 10.0 / (10.0 + r);
            let edge = Point3::new(2.0, 0.0, 96.0_f64.sqrt());
            let foot = Point3::new((2.0 - r) * k, 0.0, w * k);
            let l = (foot - edge).length();
            let at = |s: f64| EndSection {
                tri: [edge, Point3::new(2.0, 0.0, w), foot].map(|q| Point3::new(s * q.x, q.y, q.z)),
                slack: 10.0 - (100.0 - 0.25 * l * l).sqrt(),
                shares: false,
            };
            (at(1.0), at(-1.0))
        };
        let (a, b) = ends(1.8);
        assert!(apart_on(&a, &b, Vec3::Y, gap));
        for r in [2.0, 2.05, 2.2] {
            let (a, b) = ends(r);
            assert!(!apart_on(&a, &b, Vec3::Y, gap), "{r}");
            assert!(!full_round_halves(&a, &b, Vec3::Y, gap), "{r}");
        }
        // read as shared feet, the overlap at 2.05 would pass as a full round's
        let (a, b) = ends(2.05);
        let shared = |s: EndSection| EndSection { shares: true, ..s };
        assert!(full_round_halves(&shared(a), &shared(b), Vec3::Y, gap));
    }

    /// Row `PF11330`: the route of a foot in two arcs, asked where it is decided. The boss has radius 10
    /// and the foot is rounded 2 and `past`: the ring passes the plate's side, straight or with a vertex
    /// where it is nearest, or the rim of a hole of radius 0.1, whole or cut there, by `past`. Within the
    /// resolution it is the insert's; from exactly the resolution on it is the crease trim's, as it was.
    #[test]
    fn an_arc_goes_to_the_crease_trim_from_the_resolution_on() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let post = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let post = scx_testkit::bodies::made::cylinder(&post, mm(10.0), mm(20.0), &doc);
        let post = post.unwrap().body;
        // a bare vertex on the edge of the top that passes `p`
        let pricked = |b: &Brep, p: Point3| {
            let (e, t) = (b.edges())
                .find_map(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return None;
                    };
                    let foot = curve
                        .invert_within(p, Some(interval), &mut Budget::unlimited(), &Stop::new())
                        .ok()?;
                    let foot = curve.foot_within(interval, p, foot);
                    (foot.distance < 1e-9).then_some((e.id(), foot.at))
                })
                .unwrap();
            let mut plain = scx_brep::op::PlainCx::new();
            let done = scx_local::split_edge(b, e, t, &mut plain.cx(&doc));
            done.unwrap().done.body
        };
        let near = Point3::new(0.0, -12.0, 0.0);
        let bare = |side: f64| {
            let plate = cuboid([-30.0, side, -10.0], [60.0, 30.0 - side, 10.0]);
            let done = boolean(
                &plate,
                &post,
                BooleanOp::Union,
                &mut scx_brep::op::PlainCx::new().cx(&doc),
            );
            pricked(&done.unwrap().body, Point3::new(0.0, -10.0, 0.0))
        };
        // its seam at the far side
        let drill = Frame::new(Point3::new(0.0, -12.1, -20.0), Vec3::Z, -Vec3::Y).unwrap();
        let drill = scx_testkit::bodies::made::cylinder(&drill, mm(0.1), mm(30.0), &doc);
        let holed = minus(&bare(-30.0), &drill.unwrap().body).0;
        let side = bare(-12.0);
        let bodies = [
            ("a cut side", pricked(&side, near)),
            ("a side", side),
            ("a cut hole", pricked(&holed, near)),
            ("a hole", holed),
        ];
        for (what, body) in &bodies {
            let feet: Vec<EdgeId> = (body.edges())
                .filter(|e| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        interval,
                    } => c.radius().mm() == 10.0 && curve_z(e, interval.mid()).abs() < 1e-9,
                    _ => false,
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(feet.len(), 2, "{what}");
            for (past, crease) in [
                (0.0, false),
                (4e-6, false),
                (6e-6, false),
                (9.9999e-6, false),
                (1e-5, true),
                (1.0001e-5, true),
                (2e-5, true),
            ] {
                let asks = [BlendAsk {
                    edges: feet.clone(),
                    size: Size::Radius(mm(2.0 + past)),
                    section: Section::Circle,
                }];
                let approx = doc.resolution().approx();
                let budget = &mut Budget::unlimited();
                let plan = crate::plan::plan(body, &asks, approx, budget, &Stop::new()).unwrap();
                let mut plain = scx_brep::op::PlainCx::new();
                let cx = plain.cx(&doc);
                let got = walled_off(body, &plan, &asks, approx.mm(), budget, &cx).unwrap();
                assert_eq!(got.is_some(), crease, "{what}, past by {past:e}");
                let stop = Stop::new();
                stop.set();
                let settings = Settings::new();
                let mut scratch = Scratch::new();
                let stopped = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = walled_off(body, &plan, &asks, approx.mm(), budget, &stopped);
                assert!(matches!(got, Err(InsertError::Stopped)), "{what}");
            }
        }
    }

    /// Row `PF11330`: what the rims of a round's face are looked up in is read off the plan once, each edge
    /// and corner paid for and the stop polled, however many of either have nothing to do with the round.
    /// The foot in two arcs just touches the plate's side; the posts beside it, each with its four
    /// top edges blended, are rims of the same face, all of them misses.
    #[test]
    fn blends_that_have_nothing_to_do_with_a_round_are_paid_for_once() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let mut used = Vec::new();
        for posts in [2_u32, 4, 8] {
            let mut body = cuboid([-30.0, -12.0, -10.0], [100.0, 60.0, 10.0]);
            let boss = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
            let boss = scx_testkit::bodies::made::cylinder(&boss, mm(10.0), mm(20.0), &doc);
            let mut tools = vec![boss.unwrap().body];
            tools.extend(
                (0..posts).map(|k| cuboid([20.0 + 6.0 * f64::from(k), 0.0, 0.0], [3.0, 3.0, 5.0])),
            );
            for tool in &tools {
                let mut plain = scx_brep::op::PlainCx::new();
                let done = boolean(&body, tool, BooleanOp::Union, &mut plain.cx(&doc));
                body = done.unwrap().body;
            }
            let foot = |b: &Brep| -> Vec<EdgeId> {
                (b.edges())
                    .filter(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(_),
                            interval,
                        } => curve_z(e, interval.mid()).abs() < 1e-9,
                        _ => false,
                    })
                    .map(scx_brep::Edge::id)
                    .collect()
            };
            let [ring] = foot(&body)[..] else {
                panic!("one ring")
            };
            let EdgeShape::Curve { interval, .. } = body.edge(ring).unwrap().shape() else {
                panic!("a circle")
            };
            let middle = interval.mid();
            let mut plain = scx_brep::op::PlainCx::new();
            let done = scx_local::split_edge(&body, ring, middle, &mut plain.cx(&doc));
            let body = done.unwrap().done.body;
            let tops: Vec<EdgeId> = (body.edges())
                .filter(|e| {
                    e.ends()
                        .iter()
                        .all(|v| (body.vertex(*v).unwrap().point().z - 5.0).abs() < 1e-9)
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(tops.len(), 4 * posts as usize);
            let ask = |edges, r| BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let asks = [ask(foot(&body), 2.0), ask(tops, 0.5)];
            let approx = doc.resolution().approx();
            let budget = &mut Budget::unlimited();
            let plan = crate::plan::plan(&body, &asks, approx, budget, &Stop::new()).unwrap();
            let entries = 2 + 4 * u64::from(posts) + plan.corners().len() as u64;
            let mut budget = Budget::unlimited();
            let all = Blended::of(&plan, &mut budget, &Stop::new()).unwrap();
            assert_eq!(all.edges.len(), 2 + 4 * posts as usize);
            assert_eq!(budget.used(), entries);
            for grant in 0..entries {
                let short = Blended::of(&plan, &mut Budget::new(grant), &Stop::new());
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{grant}");
            }
            let stop = Stop::new();
            stop.set();
            let stopped = Blended::of(&plan, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(InsertError::Stopped)));
            // the whole decision: a touch, each rim of the face a miss up to the last
            let route = |budget: &mut Budget| {
                let mut plain = scx_brep::op::PlainCx::new();
                walled_off(&body, &plan, &asks, approx.mm(), budget, &plain.cx(&doc))
            };
            let mut budget = Budget::unlimited();
            assert!(route(&mut budget).unwrap().is_none());
            let whole = budget.used();
            for grant in [0, whole / 2, whole - 1] {
                // by its kind: a section read short says so as the plan's error
                let short = route(&mut Budget::new(grant)).map_err(|e| e.kind());
                assert!(
                    matches!(short, Err(ErrorKind::Exhausted)),
                    "{grant}: {short:?}"
                );
            }
            used.push(whole);
        }
        // so much a post
        assert_eq!(used[2] - used[1], 2 * (used[1] - used[0]), "{used:?}");
    }

    /// The height of the edge `e` at `t`.
    fn curve_z(e: &scx_brep::Edge<'_>, t: f64) -> f64 {
        match e.shape() {
            EdgeShape::Curve { curve, .. } => curve.point(t).z,
            EdgeShape::Collapsed => f64::NAN,
        }
    }

    /// A block of `size` with its least corner at `lo`.
    fn cuboid(lo: [f64; 3], size: [f64; 3]) -> Brep {
        let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
        scx_testkit::bodies::made::block(&frame, size.map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    /// `a` with `b` taken away, and the edit.
    fn minus(a: &Brep, b: &Brep) -> (Brep, Changes) {
        let doc = Document::default();
        let done = boolean(
            a,
            b,
            BooleanOp::Subtract,
            &mut scx_brep::op::PlainCx::new().cx(&doc),
        )
        .unwrap();
        (done.body, done.changes)
    }

    /// The face of `body` flat at `at` along `axis` (0, 1, 2 for x, y, z).
    fn flat_at(body: &Brep, axis: usize, at: f64) -> FaceId {
        let near = |v: f64| (v - at).abs() < 1e-2;
        body.faces()
            .find(|f| {
                f.bounding_box().is_some_and(|b| {
                    near(b.min().to_array()[axis]) && near(b.max().to_array()[axis])
                })
            })
            .unwrap()
            .id()
    }

    /// A round of 1 on the straight edge of `body` through `p` along x, its feet `feet`, and
    /// the plan for it.
    fn round_through(body: &Brep, p: Point3, feet: [Vec3; 2]) -> (Round, Plan) {
        let edge = body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - p).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap();
        let faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        let r = Round {
            chain: 0,
            edge: edge.id(),
            ask: 0,
            start: edge.start().point(),
            dir: Vec3::new(1.0, 0.0, 0.0),
            feet,
            circle: None,
            equal_chamfer: None,
            ends: [edge.start().id(), edge.end().id()],
            faces: [faces[0], faces[1]],
            blend: None,
            turned: None,
            walls: [None; 2],
            taper: None,
            off: [false; 2],
            floors: [None; 2],
            note: None,
            arcs: Vec::new(),
            across: Vec::new(),
            beside: Vec::new(),
            landed: <[_; 2]>::default(),
        };
        let asks = [BlendAsk {
            edges: vec![edge.id()],
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];
        let tol = Document::default().resolution().approx();
        let plan =
            crate::plan::plan(body, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
        (r, plan)
    }

    /// The spline of `degree` through these poles, one span a turn of its `degree` poles.
    #[allow(clippy::cast_precision_loss)] // a few thousand spans
    fn spline(degree: usize, poles: Vec<[f64; 3]>, weights: Option<Vec<f64>>) -> Curve {
        let spans = (poles.len() - 1) / degree;
        let mut knots = vec![0.0; degree + 1];
        for k in 1..spans {
            knots.extend(vec![k as f64 / spans as f64; degree]);
        }
        knots.extend(vec![1.0; degree + 1]);
        let knots = KnotVector::new(degree, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(knots, poles, weights).unwrap().into())
    }

    /// A straight end edge is met alike as a line and as a spline of degree 1 or 2; a bowed one on the
    /// bow and not on its chord, as a polynomial and as a quarter circle with weights. A point off by
    /// more than the tolerance, or past the edge's end on its own line, is a miss. Where the point
    /// is no number, nothing is told.
    #[test]
    fn a_rails_end_is_looked_for_on_the_edge_itself_whatever_its_curve() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let near = |c: &Curve, over: &Extent1d, q: [f64; 3]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let q = Point3::new(q[0], q[1], q[2]);
            near_edge(c, *over, q, 1e-5, &mut budget, &stop).unwrap()
        };
        let (a, m, b) = ([0.0; 3], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]);
        for c in [spline(1, vec![a, b], None), spline(2, vec![a, m, b], None)] {
            assert_eq!(near(&c, &unit, m), Some(true));
            assert_eq!(near(&c, &unit, [0.3, 9e-6, 0.0]), Some(true));
            assert_eq!(near(&c, &unit, [0.3, 2e-5, 0.0]), Some(false));
            assert_eq!(near(&c, &unit, [1.1, 0.0, 0.0]), Some(false));
            let half = Extent1d::new(0.0, 0.5).unwrap();
            assert_eq!(near(&c, &half, [0.75, 0.0, 0.0]), Some(false));
            assert_eq!(near(&c, &unit, [f64::NAN, 0.0, 0.0]), None);
        }
        let bow = spline(2, vec![a, [0.5, 1.0, 0.0], b], None);
        assert_eq!(near(&bow, &unit, [0.5, 0.5, 0.0]), Some(true));
        assert_eq!(near(&bow, &unit, m), Some(false));
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let corner = [1.0, 1.0, 0.0];
        let quarter = spline(
            2,
            vec![b, corner, [0.0, 1.0, 0.0]],
            Some(vec![1.0, half, 1.0]),
        );
        assert_eq!(near(&quarter, &unit, [half, half, 0.0]), Some(true));
        assert_eq!(near(&quarter, &unit, m), Some(false));
    }

    /// The search along an edge of 2000 bends is paid for whether the point is at its start, at its end
    /// or on none of it: a grant one short ends in a spent budget, and a stop ends it.
    #[test]
    fn a_rails_end_on_a_long_edge_is_paid_for_early_and_late() {
        let bends = 2000;
        let poles: Vec<[f64; 3]> = (0..=2 * bends)
            .map(|k| [f64::from(k), f64::from(k % 2), 0.0])
            .collect();
        let long = spline(2, poles, None);
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let last = f64::from(2 * bends) - 1.0;
        for (x, y, found) in [(1.0, 0.5, true), (last, 0.5, true), (last, 0.9, false)] {
            let q = Point3::new(x, y, 0.0);
            let ask =
                |budget: &mut Budget, stop: &Stop| near_edge(&long, unit, q, 1e-5, budget, stop);
            let mut all = Budget::unlimited();
            assert_eq!(ask(&mut all, &Stop::new()), Ok(Some(found)), "{x}");
            assert!(all.used() > 0, "{x}");
            for grant in [0, all.used() / 2, all.used() - 1] {
                let got = ask(&mut Budget::new(grant), &Stop::new());
                assert!(matches!(got, Err(Halt::Exhausted(_))), "{x} {grant}");
            }
            let stop = Stop::new();
            stop.set();
            assert_eq!(ask(&mut Budget::unlimited(), &stop), Err(Halt::Stopped));
        }
    }

    /// The edges at the vertex are walked at a unit each, the round's own left out: found on the first
    /// it costs one, found on the last or on none all of them, and a stop between two ends the walk.
    #[test]
    fn the_edges_a_rail_may_end_on_are_paid_for_one_by_one() {
        let doc = Document::default();
        let body =
            scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
                .unwrap()
                .body;
        let along = body
            .edges()
            .find(|e| {
                let d = e.end().point() - e.start().point();
                d.x.abs() > 1.0
            })
            .unwrap();
        let mid = along.start().point().midpoint(along.end().point());
        let (r, _) = round_through(&body, mid, [Vec3::Z, Vec3::Y]);
        let mut es: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        es.retain(|e| *e != r.edge);
        let middle = |e: EdgeId| {
            let e = body.edge(e).unwrap();
            e.start().point().midpoint(e.end().point())
        };
        let (first, last) = (middle(es[0]), middle(es[es.len() - 1]));
        let count = es.len() as u64;
        es.insert(1, r.edge);
        let ask = |q: Point3, budget: &mut Budget, stop: &Stop| {
            on_end(&body, &r, &es, q, 1e-5, budget, stop)
        };
        for (q, found, units) in [(first, true, 1), (last, true, count), (mid, false, count)] {
            let mut budget = Budget::unlimited();
            assert_eq!(ask(q, &mut budget, &Stop::new()), Ok(Some(found)));
            assert_eq!(budget.used(), units);
            let short = ask(q, &mut Budget::new(units - 1), &Stop::new());
            assert!(matches!(short, Err(Halt::Exhausted(_))));
            let mut budget = Budget::unlimited();
            let got = crate::trace::stops_after(units - 1, |stop| ask(q, &mut budget, stop));
            assert_eq!((got, budget.used()), (Err(Halt::Stopped), units - 1));
        }
    }

    /// An edge not read stays unknown through the misses after it, and an edge further on that holds the
    /// point still decides it.
    #[test]
    fn an_edge_not_read_is_forgotten_only_where_another_holds_the_rails_end() {
        let body = slab([10.0; 3]);
        let (r, _) = round_through(&body, Point3::new(5.0, 0.0, 0.0), [Vec3::Z, Vec3::Y]);
        let es: Vec<EdgeId> = (body.edges().map(scx_brep::Edge::id))
            .filter(|e| *e != r.edge)
            .take(4)
            .collect();
        let [a, b, c, d] = es[..] else { panic!() };
        let middle = |e: EdgeId| {
            let e = body.edge(e).unwrap();
            e.start().point().midpoint(e.end().point())
        };
        let ask = |unread: &[EdgeId], q: Point3| {
            with_unread(unread, |stop| {
                on_end(&body, &r, &es, q, 1e-5, &mut Budget::unlimited(), stop).unwrap()
            })
        };
        let away = Point3::new(50.0, 50.0, 50.0);
        assert_eq!(ask(&[], away), Some(false));
        for one in [a, b, c, d] {
            assert_eq!(ask(&[one], away), None);
            assert_eq!(ask(&[one], middle(one)), None);
        }
        assert_eq!(ask(&[a], middle(d)), Some(true));
        assert_eq!(ask(&[a, c], middle(d)), Some(true));
        assert_eq!(ask(&[c, d], middle(a)), Some(true));
    }

    /// The block from the origin of these sizes.
    fn slab(size: [f64; 3]) -> Brep {
        let doc = Document::default();
        scx_testkit::bodies::made::block(&Frame::WORLD, size.map(Length::from_mm), &doc)
            .unwrap()
            .body
    }

    /// [`round_through`] with its direction the edge's and its foot on the face of outward normal `up`
    /// `feet[0]`, on the other `feet[1]`.
    fn round_with_feet(body: &Brep, p: Point3, up: Vec3, feet: [Vec3; 2]) -> (Round, Plan) {
        let (mut r, plan) = round_through(body, p, feet);
        let first = crate::runout::outward(body, r.faces[0]).is_some_and(|n| n.dot(up) > 0.9);
        let edge = body.edge(r.edge).unwrap();
        r.dir = unit(edge.end().point() - edge.start().point()).unwrap();
        r.feet = if first { feet } else { [feet[1], feet[0]] };
        (r, plan)
    }

    /// The other edges at `v`, and the face there that is none of `r`'s.
    fn end_at(body: &Brep, r: &Round, v: VertexId) -> (Vec<EdgeId>, FaceId) {
        let es = corner_edges(body, v).unwrap();
        let faces = es.iter().flat_map(|e| body.edge(*e).unwrap().fins());
        let mut ends = faces.map(|f| f.face).filter(|f| !r.faces.contains(f));
        (es.clone(), ends.next().unwrap())
    }

    fn edge_through(body: &Brep, es: &[EdgeId], q: Point3) -> EdgeId {
        let holds = |e: &&EdgeId| {
            let e = body.edge(**e).unwrap();
            near_segment(q, e.start().point(), e.end().point(), 1e-6)
        };
        *es.iter().find(holds).unwrap()
    }

    /// A straight round's cap on the end `x = 0` of a block. Both rails end on that face's edges, and an
    /// edge of them not read refuses the cap by name. A rail that ends nowhere there runs on, but
    /// not where an edge was not read; one that runs into the face past the corner, or that the plan
    /// shows off its own face, needs no edge.
    #[test]
    fn a_straight_rounds_end_on_an_edge_not_read_is_refused_unless_told_otherwise() {
        let cap_on = |n: Vec3, body: &Brep, feet: [Vec3; 2], into: bool, unread: Option<Point3>| {
            let top = Point3::new(5.0, 0.0, 10.0);
            let (r, plan) = round_with_feet(body, top, Vec3::Z, feet);
            let near = |v: &VertexId| body.vertex(*v).unwrap().point().x.abs() < 1e-9;
            let v = r.ends.into_iter().find(near).unwrap();
            let (es, g) = end_at(body, &r, v);
            let lost: Vec<EdgeId> = unread
                .map(|q| edge_through(body, &es, q))
                .into_iter()
                .collect();
            let at = body.vertex(v).unwrap().point();
            let tol = body.resolution().approx().mm();
            with_unread(&lost, |stop| {
                let (flats, paid) = ((&Flats::default(), false), (&mut Budget::unlimited(), stop));
                line_cap(
                    &plan,
                    &r,
                    &es,
                    body,
                    (v, into),
                    at,
                    (g, n),
                    flats,
                    tol,
                    paid,
                )
            })
        };
        let cap = |body: &Brep, feet: [Vec3; 2], into: bool, unread: Option<Point3>| {
            cap_on(Vec3::X, body, feet, into, unread)
        };
        let body = slab([10.0; 3]);
        let (over_top, down) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, -1.0));
        let (on_top, on_side) = (Point3::new(0.0, 1.0, 10.0), Point3::new(0.0, 0.0, 9.0));
        let unread =
            |c: Result<Cut, NoCut>| matches!(c, Err(NoCut::Why(RollWhy::EndUnread { .. })));
        let capped = |c: Result<Cut, NoCut>| c.is_ok_and(|c| c.past.is_none() && c.cliff.is_none());
        let runs_on = |c: Result<Cut, NoCut>| c.is_ok_and(|c| c.past.is_some());
        assert!(capped(cap(&body, [over_top, down], false, None)));
        for q in [on_top, on_side] {
            assert!(unread(cap(&body, [over_top, down], false, Some(q))));
        }
        // the foot outside the block: past the corner on the line of the end's own edge
        let outside = -over_top;
        assert!(runs_on(cap(&body, [outside, down], false, None)));
        assert!(unread(cap(&body, [outside, down], false, Some(on_top))));
        for lost in [None, Some(on_top)] {
            assert!(capped(cap(&body, [outside, down], true, lost)));
        }
        // the end's plane leaned until it meets the rail over the top `x` along the edge. At the edge's other
        // end, 10 on, the edges here have no say (row PF5469): the rail runs on, read or not. Just
        // short of there a rail that was a miss is unknown where an edge was not read.
        let tol = body.resolution().approx().mm();
        for (x, told) in [
            (10.0, true),
            (10.0 - 0.5 * tol, true),
            (10.0 - 2.0 * tol, false),
        ] {
            let n = unit(Vec3::new(1.0, -x, 0.0)).unwrap();
            assert!(
                runs_on(cap_on(n, &body, [over_top, down], false, None)),
                "{x}"
            );
            let lost = cap_on(n, &body, [over_top, down], false, Some(on_top));
            assert!(if told { runs_on(lost) } else { unread(lost) }, "{x}");
        }
        // a side 0.6 high: the plan of the round of 1 has its foot off it
        let at = Frame::new(Point3::new(0.0, 0.0, 9.4), Vec3::Z, Vec3::X).unwrap();
        let low = scx_testkit::bodies::made::block(
            &at,
            [10.0, 10.0, 0.6].map(Length::from_mm),
            &Document::default(),
        )
        .unwrap()
        .body;
        for lost in [None, Some(Point3::new(0.0, 0.0, 9.7))] {
            assert!(capped(cap(&low, [over_top, down], false, lost)));
        }
    }

    /// A turned round's cap on the end `y = 0` of a quarter disc, as the straight one's: an edge not read
    /// refuses it by name, where the rail was a miss it is refused as one, and a rail that is past
    /// the far end of its face's side along a wall, or that the plan shows leaving its face before
    /// the end, needs no edge.
    #[test]
    fn a_turned_rounds_end_on_an_edge_not_read_is_refused_unless_told_otherwise() {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let (p, mm, doc) = (Point2::new, Length::from_mm, Document::default());
        // the outline from the arc's end (0, 10) back to its start
        let disc = |back: &[[f64; 2]]| {
            let (from, to) = (p(10.0, 0.0), p(0.0, 10.0));
            let mut outline = vec![Segment::arc(p(0.0, 0.0), from, to, Sense::Forward)];
            let mut last = to;
            for next in back.iter().map(|q| p(q[0], q[1])).chain([from]) {
                outline.push(Segment::line(last, next));
                last = next;
            }
            let region = Region::new(outline, vec![], doc.resolution()).unwrap();
            let span = Span::new(mm(0.0), mm(5.0));
            made::extrude(&region, &Frame::WORLD, span, &doc)
                .unwrap()
                .body
        };
        let half = core::f64::consts::FRAC_1_SQRT_2 * 10.0;
        let cap = |body: &Brep, over: f64, unread: Option<Point3>| {
            let top = Point3::new(half, half, 5.0);
            let (mut r, plan) = round_with_feet(body, top, Vec3::Z, [Vec3::Z; 2]);
            let near = |v: &VertexId| body.vertex(*v).unwrap().point().y.abs() < 1e-9;
            let v = r.ends.into_iter().find(near).unwrap();
            let axis = if r.ends[0] == v { Vec3::Z } else { -Vec3::Z };
            let t = Turned {
                centre: Point3::new(0.0, 0.0, 5.0),
                axis,
                radius: 10.0,
                sweep: 0.5 * PI,
                whole: false,
            };
            let out = unit(r.start - t.centre).unwrap();
            r.dir = axis.cross(out);
            let flat = crate::runout::outward(body, r.faces[0]).is_some_and(|n| n.z > 0.9);
            let feet = [out * -over, -Vec3::Z];
            r.feet = if flat { feet } else { [feet[1], feet[0]] };
            r.turned = Some(t);
            let es = corner_edges(body, v).unwrap();
            let (_, g) = end_at(body, &r, v);
            let lost: Vec<EdgeId> = unread
                .map(|q| edge_through(body, &es, q))
                .into_iter()
                .collect();
            let at = body.vertex(v).unwrap().point();
            let tol = body.resolution().approx().mm();
            with_unread(&lost, |stop| {
                let paid = (&mut Budget::unlimited(), stop);
                turned_cap(&plan, &r, &t, &es, body, (v, g), at, Vec3::Y, tol, paid)
            })
        };
        let unread =
            |c: Result<Cut, NoCut>| matches!(c, Err(NoCut::Why(RollWhy::EndUnread { .. })));
        let missed = |c: Result<Cut, NoCut>| matches!(c, Err(NoCut::Why(RollWhy::Cap { .. })));
        let (on_top, on_side) = (Point3::new(9.9, 0.0, 5.0), Point3::new(10.0, 0.0, 4.0));
        let quarter = disc(&[[0.0, 0.0]]);
        assert!(cap(&quarter, 1.0, None).is_ok());
        for q in [on_top, on_side] {
            assert!(unread(cap(&quarter, 1.0, Some(q))));
        }
        // the end 0.5 wide and the top wider from there on: the rail leaves the top before the end
        let wedge = disc(&[[0.0, 5.0], [9.5, 0.0]]);
        for lost in [None, Some(on_top)] {
            assert!(cap(&wedge, 1.0, lost).is_ok());
        }
        // against a wall at the end, higher than the top: the rail 3 in passes the ring 2 wide
        let ring = disc(&[[0.0, 8.0], [8.0, 0.0]]);
        let at = Frame::new(Point3::new(0.0, -5.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let wall = made::block(&at, [15.0, 5.0, 11.0].map(mm), &doc)
            .unwrap()
            .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let walled = boolean(&ring, &wall, BooleanOp::Union, cx).unwrap().body;
        for lost in [None, Some(on_top)] {
            assert!(cap(&walled, 3.0, lost).is_ok());
        }
        // on the bare ring the same rail is a miss, and unknown where the edge is not read
        assert!(missed(cap(&ring, 3.0, None)));
        assert!(unread(cap(&ring, 3.0, Some(on_top))));
    }

    /// Row PF6346 (t2 1222bA): the rims of the top `z = 0` do not say how the walls under them
    /// stand. The block's bore, of radius 12 about `x = -12`, is tangent at the origin to the
    /// wall over it, whose rim is `x = 0` whether the wall is upright or leans to `x = k z`: the
    /// rims leave the origin alike for every `k`, and the walls part by `atan |k|`. The round's
    /// chain ends at the bore's other end. Only the upright wall is the bore run on.
    #[test]
    fn an_end_runs_on_into_an_upright_wall_only() {
        use scx_planar::{Region, Segment, Sense};
        let p = Point2::new;
        let mm = Length::from_mm;
        let doc = Document::default();
        let region = Region::new(
            vec![
                Segment::line(p(-12.0, -20.0), p(6.0, -20.0)),
                Segment::line(p(6.0, -20.0), p(6.0, 12.0)),
                Segment::line(p(6.0, 12.0), p(0.0, 12.0)),
                Segment::line(p(0.0, 12.0), p(0.0, 0.0)),
                Segment::arc(p(-12.0, 0.0), p(0.0, 0.0), p(-12.0, -12.0), Sense::Reversed),
                Segment::line(p(-12.0, -12.0), p(-12.0, -20.0)),
            ],
            Vec::new(),
            doc.resolution(),
        )
        .unwrap();
        let upright = extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(-10.0), mm(0.0)),
            &mut scx_brep::op::PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // what lies behind x = k z over y >= 0, taken off
        let leaning = |k: f64| {
            let normal = Vec3::new(1.0, 0.0, -k) / (1.0 + k * k).sqrt();
            let up = normal.cross(Vec3::Y);
            let at = Point3::ORIGIN - normal * 5.0 - up * 20.0;
            let frame = Frame::new(at, up, normal).unwrap();
            let size = [5.0, 20.0, 40.0].map(mm);
            let tool = scx_testkit::bodies::made::block(&frame, size, &doc).unwrap();
            minus(&upright, &tool.body).0
        };
        let bodies = [
            (0.0, upright.clone()),
            (-0.01, leaning(-0.01)),
            (-0.5, leaning(-0.5)),
        ];
        for (k, body) in bodies {
            let (r, plan) = round_through(&body, Point3::new(-12.0, -16.0, 0.0), [Vec3::ZERO; 2]);
            let top = flat_at(&body, 2, 0.0);
            let rim = |q: Point3| {
                body.edges()
                    .find(|e| match e.shape() {
                        EdgeShape::Curve { curve, interval } => {
                            (curve.point(interval.mid()) - q).length() < 1e-6
                        }
                        EdgeShape::Collapsed => false,
                    })
                    .unwrap()
                    .id()
            };
            let h = 12.0 * 0.5_f64.sqrt();
            let bore = rim(Point3::new(h - 12.0, -h, 0.0));
            let wall = rim(Point3::new(0.0, 6.0, 0.0));
            let w = body
                .vertices()
                .find(|v| (v.point() - Point3::ORIGIN).length() < 1e-9)
                .unwrap()
                .id();
            // the rims run on into each other, whichever way the wall stands
            let [a, b] = [bore, wall].map(|e| crate::runout::leaving(&body, e, w).unwrap());
            assert!(
                a.dot(b) < 0.0 && a.cross(b).length() < 1e-12,
                "{k}: {a:?} {b:?}"
            );
            // and the wall leans by k
            let leans = body
                .edge(wall)
                .unwrap()
                .fins()
                .find(|u| u.face != top)
                .and_then(|u| crate::runout::outward(&body, u.face))
                .unwrap();
            assert!((leans.z / leans.x + k).abs() < 1e-12, "{k}: {leans:?}");
            assert_eq!(
                end_runs_on(&body, &plan, top, &r, wall, Vec3::Z),
                k == 0.0,
                "{k}"
            );
        }
    }

    /// Row PF5598: two real steps, the earlier one splitting a face of `body` that the later
    /// one changes. `body` is the block `40 x 30 x 15` with a pocket `15 <= x <= 25`, `10 <= y
    /// <= 20` up to `z = 5` from its bottom; the round is on its top front edge (faces the top
    /// and the front, ends at `x = 0` and `x = 40`). The earlier step cuts a groove `19.5 <= x
    /// <= 20.5` up into the pocket's ceiling `z = 5`, splitting it in two: the piece with a new
    /// id is not a face of `body`. The later step notches that piece. Returns `body`, the
    /// round, the ceiling, the step's input `at` with the edit to it, and the later step's
    /// edit of `at`.
    fn split_then_notched() -> (Brep, Round, Plan, FaceId, (Brep, Changes), Changes) {
        let body = minus(
            &cuboid([0.0; 3], [40.0, 30.0, 15.0]),
            &cuboid([15.0, 10.0, -1.0], [10.0, 10.0, 6.0]),
        )
        .0;
        let ceiling = flat_at(&body, 2, 5.0);
        let (r, plan) = round_through(
            &body,
            Point3::new(20.0, 0.0, 15.0),
            [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, -1.0)],
        );
        let (at, so_far) = minus(&body, &cuboid([19.5, 9.0, 4.0], [1.0, 12.0, 2.0]));
        let pieces: Vec<FaceId> = so_far
            .faces
            .kept(ceiling)
            .into_iter()
            .filter(|g| at.face(*g).is_some())
            .collect();
        assert_eq!(pieces.len(), 2, "{pieces:?}");
        let piece = pieces
            .iter()
            .copied()
            .find(|g| body.face(*g).is_none())
            .unwrap();
        let b = at.face(piece).unwrap().bounding_box().unwrap();
        let c = b.min().to_vec() + (b.max() - b.min()) * 0.5;
        let (_, step) = minus(&at, &cuboid([c.x - 1.0, c.y - 1.0, 4.0], [2.0, 2.0, 1.5]));
        // the notch changed the new piece only, not the ceiling's old id
        let changed: Vec<FaceId> = touched(&step).collect();
        assert!(changed.contains(&piece), "{changed:?}");
        assert!(!changed.contains(&ceiling), "{changed:?}");
        (body, r, plan, ceiling, (at, so_far), step)
    }

    /// [`super::ran_past`] with no rail stopped past the end and nothing to pay.
    fn ran_past(
        body: &Brep,
        step: (&Brep, Option<&Changes>),
        plan: &Plan,
        r: &Round,
        pasts: &[Option<FaceId>; 2],
        changes: &Changes,
        also: &[FaceId],
    ) -> Option<FaceId> {
        let allowed = (also, &[][..], &mut BTreeSet::new());
        let Ok(off) = super::ran_past(body, step, plan, (r, pasts), changes, allowed, |_| {
            Ok::<_, core::convert::Infallible>(())
        });
        off
    }

    /// Row PF14120: what a region run on past its end may change is read once and paid for: every grant
    /// short of it and a stop at any payment of it are told as themselves and put nothing to the faces
    /// run through. A rail's stop there puts the region's own faces and the one it stopped at to them.
    #[test]
    fn the_faces_a_run_on_may_change_are_paid_for_once() {
        let (body, r, plan, ceiling, (at, so_far), step) = split_then_notched();
        let pasts = [Some(flat_at(&body, 0, 40.0)), None];
        let run = |grant: u64, stop_at: Option<usize>, stops: &[FaceId]| {
            let (mut budget, stop, mut payments) = (Budget::new(grant), Stop::new(), 0);
            let mut crossed = BTreeSet::new();
            let allowed = (&[][..], stops, &mut crossed);
            let input = (&at, Some(&so_far));
            let off = super::ran_past(&body, input, &plan, (&r, &pasts), &step, allowed, |n| {
                if stop_at == Some(payments) {
                    stop.set();
                }
                payments += 1;
                pay(&mut budget, &stop, n)
            });
            (off, crossed, budget.used(), payments)
        };
        let (off, crossed, whole, payments) = run(u64::MAX, None, &[]);
        assert_eq!(off.unwrap(), Some(ceiling));
        assert!(crossed.is_empty() && whole > 4, "{crossed:?}, {whole}");
        for grant in 0..whole {
            let (off, crossed, ..) = run(grant, None, &[ceiling]);
            assert!(matches!(off, Err(InsertError::Exhausted(_))), "{grant}");
            assert!(crossed.is_empty(), "{grant}");
        }
        for k in 0..payments {
            let (off, crossed, ..) = run(u64::MAX, Some(k), &[ceiling]);
            assert!(matches!(off, Err(InsertError::Stopped)), "{k}");
            assert!(crossed.is_empty(), "{k}");
        }
        let (off, crossed, used, _) = run(whole, None, &[ceiling]);
        assert_eq!((off.unwrap(), used), (None, whole));
        let own = past_ok(&body, &plan, &r, &pasts).unwrap();
        let want: BTreeSet<FaceId> = own.into_iter().chain([ceiling]).collect();
        assert_eq!(crossed, want);
    }

    /// Row PF5598: a turned round's region that changed a piece an earlier step split off a
    /// face it has no business with strays, the face named as `body`'s; read on `body` alone
    /// (as before) the piece, not a face of `body`, was missed. A step that changes only the
    /// round's own faces does not stray.
    #[test]
    fn a_stray_into_a_face_an_earlier_step_split_is_seen() {
        let (body, r, plan, ceiling, (at, so_far), step) = split_then_notched();
        assert_eq!(
            strayed(&body, (&at, Some(&so_far)), &plan, &r, &[], &step, &[]),
            Some(ceiling)
        );
        assert_eq!(
            strayed(&body, (&body, None), &plan, &r, &[], &step, &[]),
            None
        );
        // a notch in the top by the edge, after the same earlier step: the round's own face
        let (_, own) = minus(&at, &cuboid([5.0, -1.0, 14.0], [2.0, 3.0, 2.0]));
        assert_eq!(
            strayed(&body, (&at, Some(&so_far)), &plan, &r, &[], &own, &[]),
            None
        );
    }

    /// Row PF5598: a run-on past the end face `x = 40` that changed a piece an earlier step
    /// split off a face farther off ran past, named as `body`'s face; read on `body` alone the
    /// piece was missed. With no end face run through, nothing is read.
    #[test]
    fn a_run_on_past_into_a_face_an_earlier_step_split_is_seen() {
        let (body, r, plan, ceiling, (at, so_far), step) = split_then_notched();
        let pasts = [Some(flat_at(&body, 0, 40.0)), None];
        assert_eq!(
            ran_past(&body, (&at, Some(&so_far)), &plan, &r, &pasts, &step, &[]),
            Some(ceiling)
        );
        assert_eq!(
            ran_past(&body, (&body, None), &plan, &r, &pasts, &step, &[]),
            None
        );
        assert_eq!(
            ran_past(
                &body,
                (&at, Some(&so_far)),
                &plan,
                &r,
                &[None; 2],
                &step,
                &[]
            ),
            None
        );
    }

    /// The index names the face the search names, for each list of allowed faces of one, all but one
    /// and none; it takes a unit for each entry of the changes before, however many, and ends on one
    /// unit less than it takes and at a stop.
    #[test]
    fn the_index_of_where_faces_came_from_answers_as_the_search_does() {
        let (body, _, _, _, (at, so_far), step) = split_then_notched();
        let (joined, _, (joined_at, joined_so_far), _, _) = chamfers_joined();
        let (_, over) = minus(&joined_at, &cuboid([14.0, 0.4, -0.6], [2.0, 0.2, 0.2]));
        let (_, direct) = minus(&body, &cuboid([16.0, 11.0, 4.0], [2.0, 2.0, 1.5]));
        let read = |body: &Brep,
                    so_far: Option<&Changes>,
                    ok: &[FaceId],
                    step: &Changes,
                    grant: u64,
                    stop: &Stop| {
            let mut budget = Budget::new(grant);
            let got = over_ends::CameFrom::read(body, so_far, &mut budget, stop)
                .and_then(|came| came.changed_off(body, ok, step, &mut budget, stop));
            (got, budget.used())
        };
        let go = Stop::new();
        let mut named = 0;
        for (body, at, so_far, step) in [
            (&body, &at, Some(&so_far), &step),
            (&joined, &joined_at, Some(&joined_so_far), &over),
            (&body, &body, None, &direct),
        ] {
            let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
            let mut oks = vec![Vec::new(), all.clone()];
            for f in &all {
                oks.push(vec![*f]);
                oks.push(all.iter().copied().filter(|g| g != f).collect());
            }
            for ok in oks {
                let want = changed_off(body, (at, so_far), &ok, step);
                let (got, units) = read(body, so_far, &ok, step, u64::MAX, &go);
                assert_eq!(got.unwrap(), want, "{ok:?}");
                named += usize::from(want.is_some());
                assert_eq!(read(body, so_far, &ok, step, units, &go).0.unwrap(), want);
                let short = read(body, so_far, &ok, step, units - 1, &go).0;
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            }
        }
        assert!(named > 0);
        let units = |n: usize| {
            let mut long = so_far.clone();
            let gone = FaceId::from_raw(u32::MAX);
            long.faces.removed.extend(vec![gone; n]);
            read(&body, Some(&long), &[], &step, u64::MAX, &go).1
        };
        assert_eq!(units(1000), units(0) + 1000);
        assert_eq!(units(4000), units(0) + 4000);
        go.set();
        let (got, used) = read(&body, Some(&so_far), &[], &step, u64::MAX, &go);
        assert!(matches!(got, Err(InsertError::Stopped)) && used == 0);
    }

    /// Row PF5610: a region capped beside a curved end face `g` is crowded when the Boolean
    /// changed `g`; after an earlier step split `g`, a change to its piece under a new id is a
    /// change to `g`. Read on `body` alone (the old reading: `g`'s id among the step's changes)
    /// the piece was missed. A step changing only the round's own face leaves `g` alone.
    #[test]
    fn a_change_to_a_piece_an_earlier_step_split_off_the_face_besides_is_seen() {
        let (body, _, _, ceiling, (at, so_far), step) = split_then_notched();
        assert!(changed_on((&at, Some(&so_far)), ceiling, &step));
        assert!(!changed_on((&body, None), ceiling, &step));
        let (_, own) = minus(&at, &cuboid([5.0, -1.0, 14.0], [2.0, 3.0, 2.0]));
        assert!(!changed_on((&at, Some(&so_far)), ceiling, &own));
        // the ceiling's old-id piece changed by a step on `body` itself: seen either way
        let (_, direct) = minus(&body, &cuboid([16.0, 11.0, 4.0], [2.0, 2.0, 1.5]));
        assert!(changed_on((&body, None), ceiling, &direct));
    }

    /// Review 1218zz72's merge: the block `30 x 20 x 15` (top `z = 0`, front `y = 0`) with
    /// chamfers of leg 1 on its front top edge over `0 <= x <= 10` and `20 <= x <= 30`, cut
    /// square: `body`, its left and right chamfer faces. The earlier step chamfers `10 <= x <=
    /// 20`, joining both faces into one: `at`, the edit, the survivor and the absorbed face;
    /// last, that step's wedge (the solid it subtracts).
    #[allow(clippy::type_complexity)] // test fixture
    fn chamfers_joined() -> (Brep, [FaceId; 2], (Brep, Changes), [FaceId; 2], Brep) {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let wedge = |b: &Brep, x0: f64, cx: &mut Cx<'_>| {
            // its sides on the two faces, whatever section [`region`] takes: which piece of a split
            // chamfer keeps the face's id hangs on it, and the tests need the one they cut away to
            let (r, _) = chamfer(b, x0, 0.0, 1.0);
            let [fa, fb] = r.feet;
            let frame = Frame::new(r.start, r.dir, unit(fa).unwrap()).unwrap();
            let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
            let local = |w: Vec3| Point2::new(w.dot(x), w.dot(y));
            let (p, q, t) = (Point2::ORIGIN, local(fa), local(fb));
            let sides = vec![
                Segment::line(p, q),
                Segment::line(q, t),
                Segment::line(t, p),
            ];
            let section = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
            extrude(&section, &frame, span, cx).unwrap().body
        };
        let block = cuboid([0.0, 0.0, -15.0], [30.0, 20.0, 15.0]);
        let w = wedge(&block, 0.0, &mut cx);
        let left = minus(&block, &w).0;
        let w = wedge(&left, 20.0, &mut cx);
        let body = minus(&left, &w).0;
        // the chamfer face over `x0 <= x <= x0 + 10`
        let slant = |b: &Brep, x0: f64| {
            let near = |a: f64, v: f64| (a - v).abs() < 1e-2;
            b.faces()
                .find(|f| {
                    f.bounding_box().is_some_and(|bx| {
                        let (lo, hi) = (bx.min(), bx.max());
                        near(lo.x, x0)
                            && near(hi.x, x0 + 10.0)
                            && near(lo.y, 0.0)
                            && near(hi.y, 1.0)
                            && near(lo.z, -1.0)
                            && near(hi.z, 0.0)
                    })
                })
                .unwrap()
                .id()
        };
        let faces = [slant(&body, 0.0), slant(&body, 20.0)];
        let w = wedge(&body, 10.0, &mut cx);
        let (at, so_far) = minus(&body, &w);
        let m = so_far
            .faces
            .merged
            .iter()
            .find(|m| faces.contains(&m.survivor))
            .unwrap();
        let joined = [m.survivor, m.absorbed[0]];
        assert_eq!(m.absorbed.len(), 1, "{m:?}");
        assert!(faces.contains(&joined[1]), "{m:?}");
        assert!(at.face(joined[0]).is_some() && at.face(joined[1]).is_none());
        (body, faces, (at, so_far), joined, w)
    }

    /// Review 1218zz72: after the earlier step joined the two chamfer faces, a notch into the
    /// old left part of the joined face changes only the survivor; a round of the top edge of
    /// the right chamfer, which may change the right face, must still name the left face it
    /// strays into, as a notch on `body` itself does. Mirrored (the left chamfer's edge, the
    /// notch on the right) the right face is named. The survivor is the forbidden face in one
    /// orientation and the allowed one in the other.
    #[test]
    fn a_change_on_a_forbidden_part_of_a_joined_face_is_seen() {
        let (body, [left, right], (at, so_far), [survivor, absorbed], _) = chamfers_joined();
        let notch = |b: &Brep, x: f64| minus(b, &cuboid([x, 0.4, -0.6], [2.0, 0.2, 0.2])).1;
        let feet = [
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(
                0.0,
                -std::f64::consts::FRAC_1_SQRT_2,
                -std::f64::consts::FRAC_1_SQRT_2,
            ),
        ];
        for (x_edge, x_notch, x_end, named) in [(25.0, 4.0, 30.0, left), (5.0, 24.0, 0.0, right)] {
            let (r, plan) = round_through(&body, Point3::new(x_edge, 1.0, 0.0), feet);
            let pasts = [Some(flat_at(&body, 0, x_end)), None];
            let direct = notch(&body, x_notch);
            assert_eq!(
                strayed(&body, (&body, None), &plan, &r, &[], &direct, &[]),
                Some(named)
            );
            assert_eq!(
                ran_past(&body, (&body, None), &plan, &r, &pasts, &direct, &[]),
                Some(named)
            );
            let step = notch(&at, x_notch);
            // the notch changed the joined face, which stands for both
            assert_eq!(touched(&step).collect::<Vec<_>>(), vec![survivor]);
            assert_eq!(
                strayed(&body, (&at, Some(&so_far)), &plan, &r, &[], &step, &[]),
                Some(named),
                "edge at x = {x_edge}"
            );
            assert_eq!(
                ran_past(&body, (&at, Some(&so_far)), &plan, &r, &pasts, &step, &[]),
                Some(named),
                "edge at x = {x_edge}"
            );
            // `besides_of`: the joined face changed is the named face changed
            assert!(changed_on((&at, Some(&so_far)), named, &step));
        }
        // either survivor order: the survivor is named when forbidden, the absorbed face when
        // the survivor is allowed
        let step = notch(&at, 14.0);
        assert_eq!(
            changed_off(&body, (&at, Some(&so_far)), &[absorbed], &step),
            Some(survivor)
        );
        assert_eq!(
            changed_off(&body, (&at, Some(&so_far)), &[survivor], &step),
            Some(absorbed)
        );
        // both faces allowed: the joined face's change is theirs
        assert_eq!(
            changed_off(&body, (&at, Some(&so_far)), &[left, right], &step),
            None
        );
    }

    /// Row PF7052: a part's round face taken in by the other part at one end and joined to a face
    /// beside it at the other gives its round to the joined face. A block slotted across its top
    /// at `12..14`; the other part swallows it up to `x = 6` and fills the slot flush.
    #[test]
    fn a_united_parts_face_buried_and_joined_keeps_its_round_on_the_joined_face() {
        let doc = Document::default();
        let join = |a: &Brep, b: &Brep| {
            boolean(
                a,
                b,
                BooleanOp::Union,
                &mut scx_brep::op::PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body
        };
        // the same shape mirrored in x: whichever piece of the face keeps its id, one of the two
        // buries it
        for mirrored in [false, true] {
            let cube = |[x, y, z]: [f64; 3], size: [f64; 3]| {
                let x = if mirrored { 20.0 - x - size[0] } else { x };
                cuboid([x, y, z], size)
            };
            let x = |x: f64| if mirrored { 20.0 - x } else { x };
            // the faces flat across `axis` at `at` that hold `x`
            let flat = |b: &Brep, axis: usize, at: f64, x: f64| -> FaceId {
                b.faces()
                    .find(|f| {
                        f.bounding_box().is_some_and(|e| {
                            let near = |p: Point3| (p.to_array()[axis] - at).abs() < 1e-2;
                            near(e.min())
                                && near(e.max())
                                && e.min().x < x + 0.1
                                && x - 0.1 < e.max().x
                        })
                    })
                    .unwrap()
                    .id()
            };
            let a = minus(
                &cube([0.0, 0.0, -4.0], [20.0, 4.0, 4.0]),
                &cube([12.0, -1.0, -2.0], [2.0, 6.0, 3.0]),
            )
            .0;
            let fill = cube([12.0, 0.0, -2.0], [2.0, 4.0, 2.0]);
            let tool = join(&fill, &cube([5.0, 1.0, -1.5], [8.0, 2.0, 1.0]));
            let tool = join(&tool, &cube([-1.0, -1.0, -2.0], [7.0, 6.0, 3.0]));
            let owner = (0, true);
            let top = flat(&a, 2, 0.0, x(3.0));
            assert_ne!(top, flat(&a, 2, 0.0, x(17.0)));
            let (body, faces, _) = united(
                (a, BTreeMap::from([(top, owner)]), Default::default()),
                (tool, BTreeMap::new(), Default::default()),
                &[],
                0,
                &mut Budget::unlimited(),
                &mut scx_brep::op::PlainCx::new().cx(&doc),
            )
            .unwrap();
            let joined = flat(&body, 2, 0.0, x(17.0));
            assert_eq!(joined, flat(&body, 2, 0.0, x(9.0)));
            assert_eq!(faces, BTreeMap::from([(joined, owner)]), "{mirrored}");
        }
    }

    /// Review 1218zz82: a piece an earlier step cut off the left chamfer face, merged by a
    /// later step into the right one, the left face's own remnant then cut away: the joined
    /// face holds the left face only through its merge's `taken` (no id of it is left, so no
    /// split or absorbed entry names it). On `chamfers_joined`'s body: a box at `3 <= x <= 4`
    /// splits the left face, the middle chamfer joins its piece `4 <= x <= 10` into the right
    /// face, a box over `x <= 3.5` removes the remnant. A notch at `x = 7`, on the old left
    /// face, changes only the survivor; a round of the right chamfer's top edge (run through
    /// its end `x = 30`) must name the left face, and `besides_of` see it changed.
    #[test]
    fn a_change_on_a_piece_taken_into_a_joined_face_is_seen() {
        let (body, [left, right], _, _, middle) = chamfers_joined();
        let (b1, c1) = minus(&body, &cuboid([3.0, -1.0, -2.0], [1.0, 3.0, 3.0]));
        let (b2, c2) = minus(&b1, &middle);
        let (at, c3) = minus(&b2, &cuboid([-1.0, -1.0, -2.0], [4.5, 3.0, 3.0]));
        let so_far = c1.then(c2, &b2, |o| o).then(c3, &at, |o| o);
        // the left face is gone with no id left: only the merge's `taken` names it
        assert!(so_far.faces.removed.contains(&left) && at.face(left).is_none());
        let m = so_far
            .faces
            .merged
            .iter()
            .find(|m| m.taken.contains(&Origin::Face(left)))
            .unwrap();
        assert!(at.face(m.survivor).is_some(), "{m:?}");
        assert_eq!(so_far.faces.kept(left), vec![m.survivor]);
        assert_eq!(now_in((&at, Some(&so_far)), left), vec![m.survivor]);
        assert!(now_in((&at, Some(&so_far)), right).contains(&m.survivor));
        let step = minus(&at, &cuboid([7.0, 0.4, -0.6], [1.0, 0.2, 0.2])).1;
        assert_eq!(touched(&step).collect::<Vec<_>>(), vec![m.survivor]);
        let feet = [
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(
                0.0,
                -std::f64::consts::FRAC_1_SQRT_2,
                -std::f64::consts::FRAC_1_SQRT_2,
            ),
        ];
        let (r, plan) = round_through(&body, Point3::new(25.0, 1.0, 0.0), feet);
        let pasts = [Some(flat_at(&body, 0, 30.0)), None];
        assert_eq!(
            strayed(&body, (&at, Some(&so_far)), &plan, &r, &[], &step, &[]),
            Some(left)
        );
        assert_eq!(
            ran_past(&body, (&at, Some(&so_far)), &plan, &r, &pasts, &step, &[]),
            Some(left)
        );
        assert!(changed_on((&at, Some(&so_far)), left, &step));
    }

    /// Review 1218zz82: a face lost to a merge in the step itself is changed, though a merge's
    /// absorbed faces are not listed as removed. The middle chamfer on `chamfers_joined`'s body
    /// as the step: with every face but the absorbed one allowed, the absorbed face is named,
    /// and `besides_of` sees it changed.
    #[test]
    fn a_face_absorbed_by_the_step_itself_is_changed() {
        let (body, _, (_, step), [_, absorbed], _) = chamfers_joined();
        let ok: Vec<FaceId> = body
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| *f != absorbed)
            .collect();
        assert!(touched(&step).any(|f| f == absorbed));
        assert_eq!(
            changed_off(&body, (&body, None), &ok, &step),
            Some(absorbed)
        );
        assert!(changed_on((&body, None), absorbed, &step));
    }

    /// A cone beside the rim's axis (review 1244I): the rim about Z, the foot 100 tolerances out,
    /// the floor a cone of slope 2 (its radius grows by 2 a height of 1) on the parallel axis a
    /// tenth of a tolerance over, through the foot. Its normal at the foot leans off the half
    /// plane, and the line square to that normal there leaves the cone by nearly 9 tolerances at
    /// the chord's crossing 4e7 out; the generator about the rim's axis stays within a tenth.
    #[test]
    fn a_cone_beside_the_axis_is_followed_along_its_generator() {
        let tol = 1e-5;
        let a = 1e8 * tol; // both setbacks
        let (rho, off) = (100.0 * tol, 0.1 * tol);
        let foot = Point3::new(rho, 0.0, 0.0);
        let start = Point3::new(rho, 0.0, 0.8 * a);
        let feet = [Vec3::new(0.0, 0.0, -a), Vec3::new(a, 0.0, 0.0)];
        let far = foot - start;
        let radius = fmath::hypot(rho, off);
        // the distance off a cone of slope 2 about the line along Z at that y
        let from_cone = |p: Point3, y: f64| {
            ((fmath::hypot(p.x, p.y - y) - radius - 2.0 * p.z) / 5f64.sqrt()).abs()
        };
        let outward = unit(Vec3::new(-rho / radius, off / radius, 2.0)).unwrap();
        let read = |z: Vec3, y: f64| {
            let turned = fmath::atan(2.0) * z.z.signum();
            let frame = Frame::new(Point3::new(0.0, y, 0.0), z, Vec3::X).unwrap();
            let r = Length::from_mm(radius);
            let cone = scx_surface::Cone::new(frame, r, turned, Sense::Reversed).unwrap();
            let about = (Point3::ORIGIN, Vec3::Z, start);
            ReadFloor::about(&Surface::Cone(cone), about, far, outward)
        };
        for z in [Vec3::Z, -Vec3::Z] {
            let floor = read(z, off).unwrap();
            // the generator climbs by 1 in 2
            let along = Vec3::new(2.0, 0.0, 1.0);
            let tilt = floor.n.dot(held(along));
            assert!(
                tilt.lo <= 0.0 && tilt.hi >= 0.0 && tilt.mag() < 1e-13,
                "{tilt:?}"
            );
            let (s, to) = floor.meets(feet, tol).unwrap();
            // the chord z = x - a / 5 and the generator z = x / 2
            assert!((s - 0.4).abs() < 1e-9, "{s}");
            let p = start + to;
            for k in 0..16 {
                let (sin, cos) = fmath::sin_cos(f64::from(k) * PI / 8.0);
                let r = p.x;
                let turned = Point3::new(r * cos, r * sin, p.z);
                let d = from_cone(turned, off);
                assert!(d < 0.101 * tol, "{k}: {d}");
            }
        }
        // the floor's own normal, as it was read before: off by nearly 9 tolerances
        let n = outward;
        let (fa, fb) = ((feet[0] - far).dot(n), (feet[1] - far).dot(n));
        let to = feet[0] + (feet[1] - feet[0]) * (fa / (fa - fb));
        let d = from_cone(start + to, off);
        assert!(d > 8.5 * tol && d < 9.0 * tol, "{d}");
        // farther over than the sine between chord and floor (1 / sqrt 10) leaves: refused
        assert!(read(Vec3::Z, 2.0 * off).unwrap().meets(feet, tol).is_none());
        // on the axis but leaning, over the 447 mm to the crossing, to a tenth of the tolerance:
        // 1e-10 is 4.5e-8 mm and taken, 9e-10 is 4e-7 mm and refused
        let lean = |by: f64| read(unit(Vec3::new(0.0, by, 1.0)).unwrap(), 0.0).unwrap();
        assert!(lean(1e-10).meets(feet, tol / 10.0).is_some());
        assert!(lean(9e-10).meets(feet, tol / 10.0).is_none());
    }

    /// A cone whose origin stands far below the foot (review 1247U): at 2^40 the foot's height
    /// over it rounds away, and the cone read there passes through a foot nearly 3 tolerances off
    /// it. At 2^20 what is lost is a hair: the same foot off the cone is refused for its gap, and
    /// a foot on it is taken.
    #[test]
    fn a_cone_with_its_origin_far_off_is_read_to_what_its_frame_holds() {
        let tol = 1e-5;
        let k = fmath::tan(fmath::atan(2.0));
        let feet = [Vec3::new(0.0, 0.0, -10.0), Vec3::new(10.0, 0.0, 0.0)];
        let read = |high: f64, h: f64, on: bool| {
            let base = 2.0 * high + 100.0;
            let rho = base - k * high;
            let start = Point3::new(rho + if on { k * h } else { 0.0 }, 0.0, 8.0 + h);
            let frame = Frame::new(Point3::new(0.0, 0.0, high), Vec3::Z, Vec3::X).unwrap();
            let r = Length::from_mm(base);
            let cone = scx_surface::Cone::new(frame, r, fmath::atan(2.0), Sense::Reversed).unwrap();
            assert_eq!(cone.slope().to_bits(), k.to_bits());
            let outward = unit(Vec3::new(-1.0, 0.0, k)).unwrap();
            let about = (Point3::ORIGIN, Vec3::Z, start);
            let far = Vec3::new(0.0, 0.0, -8.0);
            ReadFloor::about(&Surface::Cone(cone), about, far, outward).unwrap()
        };
        let h = fmath::powi(2.0, -15);
        // as the plain subtraction has it: the height is the origin's alone
        let high = fmath::powi(2.0, 40);
        assert_eq!((h - high).to_bits(), (-high).to_bits());
        let floor = read(high, h, false);
        assert!(floor.gap > k * h, "{}", floor.gap);
        assert!(floor.meets(feet, tol).is_none());
        let high = fmath::powi(2.0, 20);
        let floor = read(high, h, false);
        assert!((floor.gap - k * h).abs() < 1e-8, "{}", floor.gap);
        assert!(floor.meets(feet, tol).is_none());
        let floor = read(high, h, true);
        assert!(floor.gap < 1e-8, "{}", floor.gap);
        // the chord z = x - 10 and the generator z = x / 2 - 8, from the start: at x = 4
        let (s, to) = floor.meets(feet, tol).unwrap();
        assert!((s - 0.4).abs() < 1e-9, "{s}");
        assert!((to - Vec3::new(4.0, 0.0, -6.0)).length() < 1e-9, "{to:?}");
    }

    /// A plane whose origin stands far off along it (review 1254D): its x climbs by 2^-50, within
    /// what a frame may hold, so 2^33 from the origin it stands 7.6e-6 over where its z says. The
    /// foot is within the tolerance of it, the chord's crossing at 45 degrees is not: refused.
    /// The same plane with its x square to the axis is taken from there.
    #[test]
    fn a_plane_with_its_origin_far_off_is_read_by_its_own_two_directions() {
        let tol = 1e-5;
        let feet = [Vec3::new(0.0, 0.0, -10.0), Vec3::new(10.0, 0.0, 0.0)];
        let read = |away: f64, climb: f64| {
            let origin = Point3::new(-away, 0.0, 0.0);
            let frame = Frame::from_axes(origin, Vec3::new(1.0, 0.0, climb), Vec3::Z).unwrap();
            assert_eq!(frame.x().z.to_bits(), climb.to_bits());
            let start = Point3::new(100.0, 0.0, 8.0);
            let about = (Point3::new(0.0, 0.0, 8.0), Vec3::Z, start);
            let plane = Surface::Plane(scx_surface::Plane::new(frame));
            ReadFloor::about(&plane, about, Vec3::new(0.0, 0.0, -8.0), Vec3::Z).unwrap()
        };
        let (away, climb) = (fmath::powi(2.0, 33), fmath::powi(2.0, -50));
        let floor = read(away, climb);
        let off = (away + 100.0) * climb;
        assert!((floor.gap - off).abs() < 1e-9 && off < tol, "{}", floor.gap);
        assert!(floor.meets(feet, tol).is_none());
        // farther off, the foot itself is off the plane
        assert!(read(fmath::powi(2.0, 40), climb).gap > 9e-4);
        // the chord from 10 down to 10 out crosses 8 down at 2 out
        for away in [0.0, away, fmath::powi(2.0, 40)] {
            let floor = read(away, 0.0);
            assert!(floor.gap < 1e-9, "{}", floor.gap);
            let (s, to) = floor.meets(feet, tol).unwrap();
            assert!((s - 0.2).abs() < 1e-12, "{s}");
            assert!((to - Vec3::new(2.0, 0.0, -8.0)).length() < 1e-9, "{to:?}");
        }
    }

    /// A leave on a turned rail (row PF9482), the edge a turn of radius 5 and the end plane crossed
    /// 0.3 past its end: before the end within the half of the edge there, past it up to the
    /// crossing, and nowhere else. From either end, for a short turn, a quarter and all but a whole
    /// one, at home and 2^30 off. A leave that may be on either side of the end or of the plane is
    /// nowhere: at the end and at the crossing whatever the last bits say, and wherever its reach
    /// takes in either.
    #[test]
    fn a_turned_rails_leave_is_placed_about_the_end() {
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let (before, after) = (Some(TurnedLeave::Before), Some(TurnedLeave::After));
        for (away, sweep, start) in [0.0, fmath::powi(2.0, 30)].into_iter().flat_map(|away| {
            [0.2, 0.6, 0.5 * PI, 2.0 * PI - 0.004]
                .into_iter()
                .flat_map(move |sweep| [(away, sweep, false), (away, sweep, true)])
        }) {
            let centre = Point3::new(1.0 + away, 2.0 + away, 3.0);
            let dir = |a: f64| Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
            let at = |a: f64, r: f64, z: f64| centre + dir(a) * r + axis * z;
            let circle = RailCircle {
                centre,
                axis,
                from: [dir(0.0), dir(0.5 * PI)],
                radius: 5.0,
                height: 0.5,
                angle: if start { 0.0 } else { sweep },
                sweep,
                slack: RailCircle::slack(centre, at(0.0, 5.0, 0.0), 5.0),
            };
            // `x` past the end
            let turned = |x: f64| if start { -x } else { sweep + x };
            let on = |x: f64| at(turned(x), 5.0, 0.5);
            let what = format!("sweep {sweep}, start {start}, {away} off");
            // the plane through the axis `x` past the end, the end on the side kept
            let across = |x: f64| EndPlane {
                q: on(x),
                at: on(x),
                n: dir(turned(x)).cross(axis) * circle.out(),
            };
            let end = across(0.3);
            for (x, reach, want) in [
                (0.1, 1e-6, after),
                (0.299, 1e-6, after),
                (0.301, 1e-6, None),
                (1.5, 1e-6, None),
                (-0.01, 1e-6, before),
                (-0.49 * sweep, 1e-6, before),
                (-0.51 * sweep, 1e-6, None),
                // the end and the crossing themselves, and next to them
                (0.0, 1e-6, None),
                (0.0, 0.0, None),
                (1e-8, 1e-6, None),
                (-1e-8, 1e-6, None),
                (0.3, 1e-6, None),
                (0.3, 0.0, None),
                // 5e-8 short of the crossing or past the end, and the reach on past it
                (0.3 - 1e-8, 1e-7, None),
                (1e-8, 1e-7, None),
                // a wide reach over the end, over the crossing, and clear of both
                (0.01, 0.06, None),
                (0.29, 0.06, None),
                (-0.01, 0.06, None),
                (0.02, 0.06, after),
                (0.28, 0.06, after),
                (-0.02, 0.06, before),
                // short of the middle and the reach on past it: 0.099 back on the turn of 0.2,
                // whose middle is 0.1 back
                (0.001 - 0.5 * sweep, 0.06, None),
                (0.013 - 0.5 * sweep, 0.06, before),
            ] {
                assert_eq!(circle.place(on(x), reach, &end), want, "{x} past, {what}");
            }
            // 5e-8 clear is clear where the coordinates tell it, and not 2^30 off
            for x in [1e-8, 0.3 - 1e-8] {
                let want = if away > 0.0 { None } else { after };
                assert_eq!(circle.place(on(x), 1e-8, &end), want, "{x} past, {what}");
            }
            // off the circle, along the axis and across it
            for p in [at(circle.angle, 5.0, 0.6), at(circle.angle, 4.9, 0.5)] {
                assert_eq!(circle.place(p, 1e-6, &end), None, "{what}");
            }
            // a plane the rail grazes, 2.5e-8 deep: 5e-5 before the crossing the rail is 5e-9 over
            // it, which 2^30 off is less than rounding, so the crossing may as well be before
            let dip = 1e-4;
            let graze = EndPlane {
                q: on(0.3),
                at: at(turned(0.3 + dip), 5.0 * fmath::cos(dip), 0.5),
                n: -dir(turned(0.3 + dip)),
            };
            let want = if away > 0.0 { None } else { after };
            let near = circle.place(on(0.3 - 1e-5), 1e-6, &graze);
            assert_eq!(near, want, "{what}");
            assert_eq!(circle.place(on(0.28), 1e-6, &graze), after, "{what}");
        }
    }
}
