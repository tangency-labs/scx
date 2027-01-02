// Written for solidcorex. Apache-2.0.
//! Where a blend ends (rows `PF9234`, `PF7967`, `PF9308`, Brett D166 to D168), read before it
//! is built: each place a picked edge stops with no picked edge meeting it, what the blend does
//! there, what the caller may ask instead ([`EndStyle`]), and what the rule before D166 did
//! ([`OldRule`]), for a design saved under it.
//!
//! A caller who says nothing gets that rule still ([`EndStyle::AsBefore`]), until a blend that stopped
//! square can be edited wherever the old one can; [`EndStyle::Square`] and [`EndStyle::RunOn`] are asked
//! for by name. The rule is chosen once for each end, before anything is built: a request all of whose
//! ends keep the old rule is built by it, and one that asks another style at some end is built by the
//! new ones, each old end by the style that gives the same there, or refused by name where none does
//! ([`EndAtWhy::RuleBefore`]).
//!
//! An end is square, on the plane through the vertex and square to the edge, where the part
//! goes on beside the edge within the fillet tangency of 10 degrees, that angle included
//! ([`crate::chain::within_tangency`], the builder's own test). Elsewhere it ends on the faces
//! across the vertex, as a box corner's does.
//!
//! The seam of a face the edge lies on, a ball's or a cylinder's own closing line, ends nothing: it
//! parts the edge in two stored pieces that are one edge of the part. A blend of either piece
//! covers both, in every style, and its ends are those of the two together ([`past_seams`]).

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, LeftUnderRise, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::crease::rising;
use crate::flat::Halt;
use crate::insert::{InsertError, asks_unread};
use crate::opening::pay;
use crate::plan::{Bend, BlendAsk, Character, Earlier, Reach};
use crate::{BlendOptions, EdgeOverflow, PlanError, RollWhy, Size};

/// How a blend ends at the end of a picked edge past which the part goes on (row `PF7967`,
/// Brett D166: "Add an option to run on, but the kernel default should stay stopping at the edge
/// you've selected").
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum EndStyle {
    /// The rule before D166, as the pin has it: the blend stops square at the end, or runs on past it
    /// where the next edge leaves the part to it ([`OldRule`] tells which). The default for now, and the
    /// rule of a design saved under it. Not a choice to offer: [`EndStyle::OFFERED`] leaves it out.
    ///
    /// Where it would cap a chamfer or round square to the edge at the bend of an end wall that leans out, and
    /// further out above the bend, the blend goes up the wall as under [`EndStyle::RunOn`] (#3610). Where that
    /// can't be built it is capped there, or beside an end with a style of its own ends as under [`EndStyle::Square`].
    #[default]
    AsBefore,
    /// The blend stops at the end of the edge picked: square to it, or on the face across it
    /// ([`EndsNow`] tells which). Where only a support's seam parts the edge, the
    /// edge picked is all of it, over the seam.
    ///
    /// At 10 degrees the two change over, that angle itself still square, so what the blend takes makes a jump
    /// there. Where the chamfer of an upright edge picked with it parts two picks (row `PF13019`), each new
    /// end is read so on the part with the upright cut, by itself; the short edge between two square ends stays
    /// sharp, and the blend says so ([`WarningKind::BlendLeftLand`]).
    ///
    /// A wall across the end holds the blend on its whole plane, at every angle and also past where the
    /// wall itself ends (Brett D193). Beside a shelf that leans over the edge at a small angle the blend so
    /// fades in past the shelf's end, over the stations the shelf's plane is still within it, where
    /// [`EndStyle::AsBefore`] has the whole section from the shelf's end on.
    ///
    /// Where such a wall steps out above a narrower end, the blend ends on that end's front if the step runs along
    /// the edge, which is read within an angle of 1e-6 radians. Past that angle it ends farther out, on the lowest
    /// part's plane: what the blend takes makes a jump there, on purpose. [`EndStyle::AsBefore`] does the same.
    Square,
    /// The blend's section at the end goes straight on along the edge's line, through the piece
    /// of stock it starts in, until that piece ends. It never follows the next edge.
    ///
    /// Where a wall ends the edge and the opening beside it widens behind that wall, it goes on over
    /// the opening alone, to the wall that stands there, and the blend says how far
    /// ([`WarningKind::BlendRanPastEnd`], row `PF11166`, Brett D193). That wall holds the blend as any wall it
    /// meets does ([`crate::WallFoot`]): under [`crate::WallFoot::Stop`] it is cut off along that wall, also where
    /// the wall comes back inside the front wall's plane; under [`crate::WallFoot::CutUnder`] it takes the wider of
    /// that cut and the one up to the front wall's plane. Under neither does it cut on through the stock behind.
    /// An end beside it that is not asked to run on keeps the cut its own style gives it.
    ///
    /// Where the edge ends on a level top that comes to rise beside it within the blend's width, it goes on up
    /// to the top there (row `PF12983`, Brett D209), and says how far; [`EndStyle::Square`] stops on the level
    /// top and says what stays ([`WarningKind::BlendStoppedUnderRise`]).
    ///
    /// Where the foot of a wall ends at the end of the plate it stands on and the wall goes on over an underside
    /// that rises by more than 10 degrees, a run-on goes on to that underside's plane, or to the wall's far end
    /// (row `PF13257`); [`EndStyle::Square`] stops on the plate's end face, carried on, and says so.
    RunOn,
}

impl EndStyle {
    /// The styles a user chooses from.
    pub const OFFERED: [Self; 2] = [Self::Square, Self::RunOn];

    /// Whether the blend itself, any run-on aside, stops at the ends of the edges picked.
    pub(crate) const fn stops(self) -> bool {
        !matches!(self, Self::AsBefore)
    }

    /// The stable code, to save with a feature.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::AsBefore => "as_before",
            Self::Square => "square",
            Self::RunOn => "run_on",
        }
    }

    /// The style of a saved [`Self::code`]; `None` for any other word.
    #[must_use]
    pub fn from_code(code: &str) -> Option<Self> {
        [Self::AsBefore, Self::Square, Self::RunOn]
            .into_iter()
            .find(|s| s.code() == code)
    }
}

/// The style asked at one end ([`BlendOptions::end_at`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EndAt {
    /// The picked edge.
    pub edge: EdgeId,
    /// Its end: an open edge has two different ones.
    pub vertex: VertexId,
    /// The style there.
    pub style: EndStyle,
}

/// One end of a blend ([`blend_ends`]).
#[derive(Debug, Clone, PartialEq)]
pub struct BlendEnd {
    /// The picked edge.
    pub edge: EdgeId,
    /// The vertex it ends at: the edge's own, or, where a support's seam parts the edge there, the
    /// end of the piece past the seam.
    pub vertex: VertexId,
    /// Where that is.
    pub point: Point3,
    /// The unit direction the edge leaves its end in, away from the edge: where a run-on goes.
    pub direction: Vec3,
    /// The faces the blend stands on there.
    pub faces: [FaceId; 2],
    /// What [`EndStyle::Square`] gives.
    pub default: EndsNow,
    /// Whether [`EndStyle::RunOn`] may be asked.
    pub choice: EndChoice,
    /// What the rule before Brett's D166 did there, for the size and the options asked.
    pub old_rule: OldRule,
    /// The piece of the edge that ends at `vertex`: `edge` itself, or the last one past the seams of a
    /// support. What is read or built there is asked of it, and what is said names `edge`.
    pub(crate) piece: EdgeId,
    /// Whether the edge ends on a level top that rises beside it ([`crate::crease::rising`]).
    pub(crate) rises: bool,
    /// Whether the rule before D166 may cap the blend square to the edge at the bend of an end wall that leans out,
    /// by neither style: only the finished blend tells. Where it does, the blend goes on up the wall (#3610).
    pub(crate) capped: Capped,
    /// The first of the faces a chamfer asked to run on goes on over there ([`End::over_foot`]), or the
    /// underside that rises from the end, where the end face isn't square to the edge ([`End::under_overhang`]).
    pub(crate) foot: Option<Foot>,
    /// Whether a blend that stops ends on the plate's end face itself under an overhang there
    /// ([`End::under_overhang`]), so that nothing it made is past the end.
    pub(crate) held: bool,
    /// Where a blend asked to run on may go into both of two flat walls ([`crate::round_into_wall::corners`]): whether it does,
    /// or only its nets are to be put on their planes, and the underside of `foot` ends it there.
    pub(crate) walls: Option<bool>,
}

/// Where a blend asked to run on goes on over faces that carry both its own on, or under a wall's overhang.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Foot {
    /// The first of those faces.
    pub(crate) face: FaceId,
    /// The unit normal, out along the edge, of the plane through its end that a blend which stops ends on.
    pub(crate) normal: Vec3,
    /// Under an overhang ([`End::under_overhang`]): what it leaves.
    pub(crate) under: Option<Under>,
}

/// A blend that stops under an overhang whose underside rises from its end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Under {
    /// The plate's end face, on whose plane it stops.
    end: FaceId,
    /// What stays past it.
    pub(crate) left: LeftUnderRise,
}

/// Whether the rule before D166 may cap a blend at the bend of the wall its edge ends on ([`BlendEnd::capped`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Capped {
    No,
    Yes,
    /// The same, with another edge of that wall picked, whose blend may move where this one ends.
    BesidePick,
}

impl BlendEnd {
    /// Whether a blend found on a body, with a square end here or (`capped` false) without one, ended here
    /// as the rule before D166 ends it. Where that rule was not read, a square end is kept as the body
    /// shows it, and any other goes back by the rule. The options read under keep no far edge ([`EdgeOverflow::RollPast`]): then that rule ran on wherever no style gives what it did.
    #[must_use]
    pub fn as_before(&self, capped: bool) -> bool {
        if matches!(self.choice, EndChoice::Unread(_)) {
            return !capped;
        }
        match (&self.default, self.old_rule) {
            (EndsNow::Square, OldRule::Is(style)) => capped == (style == EndStyle::Square),
            (EndsNow::Square, OldRule::NoEquivalent { .. } | OldRule::Unknown) => !capped,
            _ => true,
        }
    }
}

/// What a blend that stops at its edge's end ([`EndStyle::Square`]) does there.
#[derive(Debug, Clone, PartialEq)]
pub enum EndsNow {
    /// It stops on the plane through the end, square to the edge.
    Square,
    /// It ends on the faces across the end.
    OnFace {
        /// The end's plane, where that is one flat face.
        plane: Option<Plane>,
    },
}

/// Whether an end has a choice.
#[derive(Debug, Clone, PartialEq)]
pub enum EndChoice {
    /// [`EndStyle::RunOn`] may be asked.
    Offered,
    /// It changes nothing there.
    None(NoChoice),
    /// The end could not be read, which is not the same as no choice.
    Unread(Box<PlanError>),
}

/// Why an end has no choice.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NoChoice {
    /// The sides turn in by more than 10 degrees, as at a box's corner: the blend already runs
    /// out there.
    EndsOnFace,
    /// The end is on the open border of a sheet.
    SheetEdge,
    /// A wall ends the edge, the opening does not widen behind it to another, and a run-on straight on into the stock
    /// behind, at this size, comes out through no outer side: at the side of a window or a pocket. The blend ends
    /// on that wall. At a step to a wider part, whose own side is an outer one, [`EndStyle::RunOn`] is offered.
    EndsOnWall,
    /// The opening widens behind the wall there, and a blend of this size's kind, or beside turns that have rules of
    /// their own, can't be built on over it. Asked to run on, for the end or for the whole blend, it is refused.
    NotFollowed,
    /// A wall ends the edge, and whether the opening goes on behind it could not be read. Asked to run on, for the end
    /// or for the whole blend, it is refused.
    BehindUnread,
    /// The edge ends on a level top that rises beside it within the blend's width, and the blend can't be built on up
    /// to it: the top bends there, or the blend is of a kind that is not followed. Asked to run on, for the end or for
    /// the whole blend, it is refused.
    RiseNotFollowed,
}

impl EndChoice {
    /// Whether every style gives the same at the end.
    const fn settled(&self) -> bool {
        matches!(
            self,
            Self::None(NoChoice::EndsOnFace | NoChoice::SheetEdge | NoChoice::EndsOnWall)
        )
    }
}

/// What the rule before Brett's D166 did at an end. A reading of the old rule, not of a body
/// built by it: an application replays a design saved without a style by it, and compares.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum OldRule {
    /// What this style gives.
    Is(EndStyle),
    /// What neither style gives; `nearest` is the closer by what the rule did at the end.
    NoEquivalent {
        /// The closer style.
        nearest: EndStyle,
    },
    /// Not read: keep the rule itself ([`EndStyle::AsBefore`]).
    Unknown,
}

/// Why an end's style is refused before anything is built ([`InsertError::EndStyle`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum EndAtWhy {
    /// The end is listed twice in [`BlendOptions::end_at`].
    Twice,
    /// The edge is not picked, or not in the body.
    NotPicked,
    /// The edge is closed: it has no ends.
    Closed,
    /// The vertex is no end of the edge, or another picked edge meets it there.
    NotAnEnd,
    /// A run-on is asked where it changes nothing.
    NoChoice(NoChoice),
    /// A run-on is asked at an end that could not be read.
    Unread(Box<PlanError>),
    /// The end keeps the rule before D166 while another of the request asks a style by name, and no style
    /// gives here what that rule does, or it was not read. All the ends can keep the rule.
    RuleBefore(OldRule),
}

impl EndAtWhy {
    /// The stable code.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::Twice => "blend_end_at_twice",
            Self::NotPicked => "blend_end_at_not_picked",
            Self::Closed => "blend_end_at_closed",
            Self::NotAnEnd => "blend_end_at_not_an_end",
            Self::NoChoice(_) => "blend_end_at_no_choice",
            Self::Unread(_) => "blend_end_at_unread",
            Self::RuleBefore(_) => "blend_end_at_rule_before",
        }
    }
}

impl core::fmt::Display for EndAtWhy {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Twice => f.write_str("the end is picked twice"),
            Self::NotPicked => f.write_str("its edge is not blended"),
            Self::Closed => f.write_str("a closed edge has no ends"),
            Self::NotAnEnd => f.write_str("the blend does not end there"),
            Self::NoChoice(NoChoice::EndsOnFace) => {
                f.write_str("the blend already runs out of the part there")
            }
            Self::NoChoice(NoChoice::EndsOnWall) => f.write_str("a wall ends the blend there"),
            Self::NoChoice(NoChoice::NotFollowed) => {
                f.write_str("such a blend can't follow the opening behind the wall there")
            }
            Self::NoChoice(NoChoice::BehindUnread) => {
                f.write_str("whether the opening goes on behind the wall there could not be read")
            }
            Self::NoChoice(NoChoice::RiseNotFollowed) => {
                f.write_str("such a blend can't follow the top that rises beside its end")
            }
            Self::NoChoice(NoChoice::SheetEdge) => {
                f.write_str("the sheet ends there, with nothing to run on into")
            }
            Self::Unread(why) => write!(f, "the end could not be read: {why}"),
            Self::RuleBefore(_) => f.write_str(
                "it ends as in older designs, which can't be mixed with the style asked elsewhere",
            ),
        }
    }
}

/// Why a blend can't run on past an end as asked ([`InsertError::RunOn`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RunOnWhy {
    /// The edge is no straight line between two planes.
    NotStraight,
    /// The edge is an inside one, and past its end the part does not stand behind both its faces'
    /// planes, across all the fill covers and as far as an end square to them or flat.
    Unbacked,
    /// The size is no chamfer or constant round, or its section can't be laid out there.
    Section,
    /// One pick may be filled where another cuts, one of them run on, or the bend of a pick there is not
    /// told.
    MeetsOtherBlend,
    /// The edge's other end is no square one and lies on no flat face.
    OtherEnd,
    /// A net beside the edge can't be put on its plane.
    NotFlat,
    /// A wall or a boss stands on a face of the edge where the blend would pass.
    MeetsWall,
    /// Past the end the side goes out, and no outer side of the same stock ends the cut.
    NoOuterSide,
    /// The cut could not be made.
    NotCut,
    /// The end runs on over an opening to the wall behind it, and another of the request goes straight on.
    OverOpening,
    /// The end named does not run on, and the walls another one runs on to would change the cut there: one line of
    /// walls ends the edge at both, or they stand too near.
    TakesOtherEnd,
    /// The top rises beside the end, and what the blend has up to it can't be built there: something in the
    /// wall under the slope is open.
    RiseNotCut,
}

impl RunOnWhy {
    /// The stable code.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::NotStraight => "blend_run_on_not_straight",
            Self::Unbacked => "blend_run_on_unbacked",
            Self::Section => "blend_run_on_section",
            Self::MeetsOtherBlend => "blend_run_on_meets_other_blend",
            Self::OtherEnd => "blend_run_on_other_end",
            Self::NotFlat => "blend_run_on_not_flat",
            Self::MeetsWall => "blend_run_on_meets_wall",
            Self::NoOuterSide => "blend_run_on_no_outer_side",
            Self::NotCut => "blend_run_on_not_cut",
            Self::OverOpening => "blend_run_on_over_opening",
            Self::TakesOtherEnd => "blend_run_on_takes_other_end",
            Self::RiseNotCut => "blend_run_on_rise_not_cut",
        }
    }
}

impl core::fmt::Display for RunOnWhy {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NotStraight => "the edge is not a straight line between two flat faces",
            Self::Unbacked => "past the end the part does not stand behind the fill on both sides",
            Self::Section => "only a chamfer or a constant round can be run on",
            Self::MeetsOtherBlend => "the blend of another picked edge fills where it would cut",
            Self::OtherEnd => "its other end lies on no flat face",
            Self::NotFlat => "a face beside it can't be read as flat",
            Self::MeetsWall => "a wall or a boss stands in its way",
            Self::NoOuterSide => "the part goes out there with no outer side to stop at",
            Self::NotCut => "the cut could not be made",
            Self::OverOpening => {
                "it follows an opening there, which can't be mixed with an end that goes straight on"
            }
            Self::TakesOtherEnd => "running on at another end would change the blend there",
            Self::RiseNotCut => "it can't be built on up to the top that rises beside the end",
        })
    }
}

/// How a blend ended at one end ([`crate::Blended::ends`]): what the application saves with the
/// feature, so that a later edit keeps the choice and does not read it back from the shape.
#[derive(Debug, Clone, PartialEq)]
pub struct EndRecord {
    /// The picked edge.
    pub edge: EdgeId,
    /// The vertex it ended at, as [`BlendEnd::vertex`] and [`EndAt::vertex`] name it.
    pub vertex: VertexId,
    /// The faces the blend made on it.
    pub made: Vec<FaceId>,
    /// Where the edge ended.
    pub station: Point3,
    /// The unit direction it ended in.
    pub direction: Vec3,
    /// The faces it stood on, in the body given.
    pub faces: [FaceId; 2],
    /// The rule it was built by: the style asked, or [`EndStyle::AsBefore`] where none was.
    pub style: EndStyle,
    /// What [`EndStyle::Square`] gives there. `None` where no end of the request asked for a style, so
    /// that this was not read: such a blend costs and refuses what it did before.
    pub default: Option<EndsNow>,
}

/// The ends of the blend of `asks` on `body` under `opts`, in the order of the edges: each
/// vertex where one picked open edge stops and no other picked edge meets it. A closed edge has
/// none, nor has the joint of two picked edges.
///
/// perf: two edge readings an end, and the next edges' bends where one goes on within the
/// tangency; nothing is traced or built.
///
/// # Errors
///
/// A spent budget, a stop, or a picked edge that is not in the body. An end that can't be read
/// is [`EndChoice::Unread`].
pub fn blend_ends(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Vec<BlendEnd>, InsertError> {
    crate::picked_wedge::ends(body, asks, opts, ends_listed, cx)
}

/// [`blend_ends`] of asks whose every edge is one wedge.
fn ends_listed(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Vec<BlendEnd>, InsertError> {
    let mut budget = cx.budget();
    let read = crate::touching::read(asks, &mut budget, cx.stop).map_err(asks_unread);
    let out = read.and_then(|read| match read {
        Some(read) => ends_at(body, &read.asks, opts, &mut budget, cx).map_err(|e| read.refused(e)),
        None => ends_at(body, asks, opts, &mut budget, cx),
    });
    cx.scratch.note_charged(budget.uncounted());
    out
}

/// [`blend_ends`] of asks by no circle.
fn ends_at(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<BlendEnd>, InsertError> {
    // a chamfer by a radius ends as the chamfer of the distances it is built as
    let read = crate::by_radius::read(body, asks, budget, cx)?;
    let asks = read.as_ref().map_or(asks, |r| r.asks.as_slice());
    ends_of(body, asks, opts, Openings::Read, budget, cx)
}

/// An end as the body's own edges tell it, before its rule is read.
struct Place<'a> {
    /// The picked edge.
    picked: EdgeId,
    /// The piece that ends there ([`past_seams`]), and its vertex.
    at: (EdgeId, VertexId),
    point: Point3,
    direction: Vec3,
    faces: [FaceId; 2],
    ask: &'a BlendAsk,
    /// Whether the edge has a direction of its own there; else `direction` is its chord's.
    read: bool,
}

/// The first request for each edge, also used to recognise other picks at an end.
fn first_asks(asks: &[BlendAsk]) -> BTreeMap<EdgeId, &BlendAsk> {
    let mut picked = BTreeMap::new();
    for ask in asks {
        for &edge in &ask.edges {
            picked.entry(edge).or_insert(ask);
        }
    }
    picked
}

/// Where the blend on `body` ends, in the order of the edges.
fn places<'a>(
    body: &Brep,
    picked: &BTreeMap<EdgeId, &'a BlendAsk>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Place<'a>>, InsertError> {
    let mut out = Vec::new();
    for (&picked_edge, &ask) in picked {
        let edge = body
            .edge(picked_edge)
            .ok_or(InsertError::Plan(PlanError::Read {
                edge: picked_edge,
                cause: crate::TraceError::NoEdge { edge: picked_edge },
            }))?;
        let ends = [edge.start().id(), edge.end().id()];
        if ends[0] == ends[1] {
            continue;
        }
        for v in ends {
            let Some((e, v)) = past_seams(body, picked, (picked_edge, v), budget, stop)
                .map_err(InsertError::Plan)?
            else {
                continue;
            };
            let (Some(edge), Some(vertex)) = (body.edge(e), body.vertex(v)) else {
                continue;
            };
            if vertex
                .edges()
                .any(|o| o.id() != e && picked.contains_key(&o.id()))
            {
                continue;
            }
            let faces = match edge.fins().map(|f| f.face).collect::<Vec<_>>()[..] {
                [a, b] => [a, b],
                [a] => [a, a],
                _ => continue,
            };
            // an edge with no direction at its end is told by its chord, and is not read
            let leaving = crate::runout::leaving(body, e, v).and_then(Vec3::normalized);
            let chord = || {
                let far = if v == edge.start().id() {
                    edge.end()
                } else {
                    edge.start()
                };
                (far.point() - vertex.point()).normalized()
            };
            let read = leaving.is_some();
            let Some(leaving) = leaving.or_else(chord) else {
                continue;
            };
            out.push(Place {
                picked: picked_edge,
                at: (e, v),
                point: vertex.point(),
                direction: -*leaving,
                faces,
                ask,
                read,
            });
        }
    }
    Ok(out)
}

/// What an end beside `walls` has to choose from (row `PF11166`, Brett D193): where the opening widens behind the
/// wall there a run-on goes over it. At every other wall it goes straight on, as D166 has it, and there is no choice
/// where that is always refused: a step to a wider part keeps it, a window's side has none (row `PF12622`).
fn over_opening(
    walls: &crate::insert::AtOpening,
    followed: bool,
    (default, choice, old): &mut (EndsNow, EndChoice, OldRule),
) {
    if walls.fill {
        return;
    }
    if !walls.widens.is_empty() {
        *choice = if followed {
            EndChoice::Offered
        } else {
            EndChoice::None(NoChoice::NotFollowed)
        };
        // the rule before stopped where the blend fits on the front, and followed where it does not
        let fits = walls.widens.iter().filter(|x| x.fits).count();
        *old = match fits {
            0 => OldRule::Is(EndStyle::RunOn),
            n if n == walls.widens.len() => OldRule::Is(EndStyle::Square),
            _ => OldRule::Unknown,
        };
    } else if walls.wall && *default != EndsNow::Square && *choice == EndChoice::Offered {
        match walls.unread {
            Some(_) => *choice = EndChoice::None(NoChoice::BehindUnread),
            None if walls.shut => *choice = EndChoice::None(NoChoice::EndsOnWall),
            None => {}
        }
    }
}

/// Whether the choice an end has is read with what the openings beside it do ([`over_opening`]).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Openings {
    /// As a caller is offered it.
    Read,
    /// The straight run-on alone, for a pass that builds that one.
    Unread,
}

fn ends_of(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    openings: Openings,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<BlendEnd>, InsertError> {
    let stop = cx.stop;
    let mut flats = crate::flat::Flats::default();
    let picked = first_asks(asks);
    // one edge alone keeps its face's far edge; every larger request rolls past it
    let keeps = opts.edge_overflow == EdgeOverflow::KeepEdges && picked.len() == 1;
    let mut out = Vec::new();
    let mut boxes = Boxes::new();
    for place in places(body, &picked, budget, stop)? {
        let (e, v) = place.at;
        let end = End {
            body,
            e,
            v,
            ask: place.ask,
            keeps,
            direction: place.direction,
        };
        let found = if place.read {
            end.read(&mut boxes, budget, stop)
        } else {
            Err(PlanError::Read {
                edge: e,
                cause: crate::TraceError::NoEdge { edge: e },
            })
        };
        let (default, choice, old_rule) = match found {
            Ok(read) => read,
            Err(cause) if matches!(cause.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => {
                return Err(InsertError::Plan(cause));
            }
            Err(cause) => (
                EndsNow::OnFace { plane: None },
                EndChoice::Unread(Box::new(cause)),
                OldRule::Unknown,
            ),
        };
        // a wall that ends the edge ends every blend of it, but one that runs on behind it
        let mut said = (default, choice, old_rule);
        let mut opened = false;
        if openings == Openings::Read
            && place.read
            && !matches!(
                said.1,
                EndChoice::None(NoChoice::SheetEdge) | EndChoice::Unread(_)
            )
        {
            let at = (e, v, place.faces);
            let walls = crate::insert::at_opening(body, place.ask, at, &mut flats, budget, cx)?;
            // (the route into the walls takes none of them, nor a pick that ends past a seam:
            // [`crate::round_into_wall::blend_into_walls`])
            let followed = !matches!(place.ask.size, Size::Law(_))
                && opts.edge_turns.is_empty()
                && e == place.picked;
            over_opening(&walls, followed, &mut said);
            opened = !walls.fill && (walls.wall || !walls.widens.is_empty());
        }
        // a level top that rises beside the end is one to run on up to
        let (mut rises, mut capped) = (false, Capped::No);
        if openings == Openings::Read
            && place.read
            && !opened
            && matches!(said.0, EndsNow::OnFace { .. })
            && matches!(
                said.1,
                EndChoice::None(NoChoice::EndsOnFace) | EndChoice::Offered
            )
            && let Some(rise) = rising::at(
                body,
                place.ask,
                (place.picked, e, v),
                &mut flats,
                budget,
                cx,
            )?
        {
            rises = true;
            said.1 = if rise.followed() {
                EndChoice::Offered
            } else {
                EndChoice::None(NoChoice::RiseNotFollowed)
            };
            if rise.slope && !rise.fill && rise.followed() {
                let tol = body.resolution().approx().mm();
                let paid = |n| crate::flat::pay(n, budget, stop);
                let walls: BTreeSet<FaceId> = (rising::bends(body, e, v, tol, paid)?.iter())
                    .map(|b| b.wall)
                    .collect();
                let mut alone = true;
                for u in (walls.iter().filter_map(|f| body.face(*f))).flat_map(scx_brep::Face::uses)
                {
                    pay(budget, stop)?;
                    alone &= !picked.contains(&u.record().edge);
                }
                capped = match (walls.is_empty(), alone) {
                    (true, _) => Capped::No,
                    (false, true) => Capped::Yes,
                    (false, false) => Capped::BesidePick,
                };
            }
            // the rule before stopped on a level top in one piece, and followed the slope past a split one
            said.2 = match (rise.splits.is_empty(), rise.fill && rise.followed()) {
                // as a run-on where it is capped and that is built, which only the building tells
                _ if capped != Capped::No => OldRule::Unknown,
                (true, _) => OldRule::Is(EndStyle::Square),
                (false, true) => OldRule::Is(EndStyle::RunOn),
                (false, false) => OldRule::Unknown,
            };
        }
        // a chamfer may go on over rounds that carry both its faces on past the end
        let mut foot = None;
        if place.read
            && !opened
            && !rises
            && said.1 == EndChoice::None(NoChoice::EndsOnFace)
            && let Some(over) = end
                .over_foot(place.faces, budget, stop)
                .map_err(InsertError::Plan)?
        {
            foot = Some(over);
            said.1 = EndChoice::Offered;
            said.2 = OldRule::Is(EndStyle::RunOn);
        }
        // the wall goes on past the end over an underside that rises from it: every blend but one that stops
        // runs on there to the underside's plane. Where the end face is square to the edge it is the level top
        // above; in a cavity the opening widens there too, and it is this end all the same
        let mut held = false;
        if place.read
            && foot.is_none()
            && (rises || opened || said.1 == EndChoice::None(NoChoice::EndsOnFace))
            && let Some(over) = end
                .under_overhang(place.faces, budget, stop)
                .map_err(InsertError::Plan)?
        {
            held = true;
            let plane = over
                .under
                .and_then(|x| crate::free_cap::flat_plane(body, x.end, place.point, over.normal));
            if !rises {
                foot = Some(over);
                said.1 = EndChoice::Offered;
            }
            said.0 = EndsNow::OnFace { plane };
            said.2 = OldRule::Is(EndStyle::RunOn);
        }
        let (default, choice, old_rule) = said;
        out.push(BlendEnd {
            edge: place.picked,
            vertex: v,
            point: place.point,
            direction: end.direction,
            faces: place.faces,
            default,
            choice,
            old_rule,
            piece: e,
            rises,
            capped,
            foot,
            held,
            walls: None,
        });
    }
    // at a corner of two flat walls that neither ends alone, a run-on goes into both
    if openings == Openings::Read && !out.is_empty() {
        let corners = crate::round_into_wall::corners(body, asks, opts, budget, cx)?;
        for x in &mut out {
            pay(budget, stop)?;
            let Some(&sure) = corners.get(&(x.edge, x.vertex)) else {
                continue;
            };
            // (under an overhang too, where the rule before ends on the underside alone)
            let other = x.foot.is_some_and(|f| f.under.is_none());
            if x.rises || other || x.piece != x.edge || matches!(x.choice, EndChoice::Unread(_)) {
                continue;
            }
            if x.choice != EndChoice::Offered {
                x.old_rule = OldRule::Is(EndStyle::Square);
            }
            x.choice = EndChoice::Offered;
            x.walls = Some(sure || x.foot.is_none());
        }
    }
    Ok(out)
}

/// The picked edges' ends under an overhang whose underside rises from there ([`End::under_overhang`]) at which
/// another picked edge meets the one: no end of the blend, so that no style is asked there. A pass that blends the
/// one alone would take it for one, and is told to end by the rule before.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF13257: of a blend that stops, each vertex where just one other pick meets: its faces' normals once an edge
pub(crate) fn met_under_overhangs(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EndAt>, InsertError> {
    let mut picked: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for ask in asks {
        for &e in &ask.edges {
            pay(budget, stop)?;
            let Some(edge) = body.edge(e).filter(|_| !picked.contains_key(&e)) else {
                continue;
            };
            picked.insert(e, ask);
            let [a, b] = edge.ends();
            if a != b {
                at.entry(a).or_default().push(e);
                at.entry(b).or_default().push(e);
            }
        }
    }
    let mut out = Vec::new();
    for (v, edges) in at {
        pay(budget, stop)?;
        if edges.len() < 2 {
            continue;
        }
        for e in edges {
            pay(budget, stop)?;
            let (Some(edge), Some(&ask)) = (body.edge(e), picked.get(&e)) else {
                continue;
            };
            let Ok(faces) =
                <[FaceId; 2]>::try_from(edge.fins().map(|f| f.face).collect::<Vec<_>>())
            else {
                continue;
            };
            let end = End {
                body,
                e,
                v,
                ask,
                keeps: false,
                direction: Vec3::ZERO,
            };
            match end.under_overhang(faces, budget, stop) {
                Ok(Some(_)) => out.push(EndAt {
                    edge: e,
                    vertex: v,
                    style: EndStyle::AsBefore,
                }),
                Err(cause)
                    if matches!(cause.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) =>
                {
                    return Err(InsertError::Plan(cause));
                }
                // what can't be read is the blend's own to refuse
                Ok(None) | Err(_) => {}
            }
        }
    }
    Ok(out)
}

/// The end of the edge `e` past its stored end `v`, and the piece that ends there: `(e, v)` itself but
/// where the edge is parted at `v` by nothing except the seam of a face it lies on, the next piece
/// then between the same two faces. `None` where that piece is picked too, or the pieces close on
/// themselves: there is no end.
fn past_seams(
    body: &Brep,
    picked: &BTreeMap<EdgeId, &BlendAsk>,
    from: (EdgeId, VertexId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, VertexId)>, PlanError> {
    let until = |x| picked.contains_key(&x);
    let Pieces { at, closed, on, .. } = pieces(body, from, own_seam, until, budget, stop)?;
    Ok((!closed && !on).then_some(at))
}

/// The pieces of one edge stored in several, from one of them on ([`pieces`]).
struct Pieces {
    /// The last piece, and its end.
    at: (EdgeId, VertexId),
    /// All of them.
    all: BTreeSet<EdgeId>,
    /// Whether they close on themselves.
    closed: bool,
    /// Whether the piece after `at` is one the walk was told to stop before.
    on: bool,
}

/// Whether `o` is a seam of a face: both its sides are that face.
pub(crate) fn own_seam(body: &Brep, o: EdgeId) -> bool {
    body.edge(o).is_some_and(|x| {
        let of: Vec<FaceId> = x.fins().map(|f| f.face).collect();
        matches!(of[..], [a, b] if a == b)
    })
}

/// The boxes of the faces read so far.
type Boxes = BTreeMap<FaceId, Option<Extent3d>>;

/// Whether `o` only parts one surface: a face's seam, or an edge between two faces on one surface, so
/// that the two are one support. A face's box is a walk along its uses: read once, and kept in `boxes`.
fn one_surface(body: &Brep, o: EdgeId, boxes: &mut Boxes) -> bool {
    let of: Vec<FaceId> = body
        .edge(o)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    let [a, b] = of[..] else {
        return false;
    };
    if a == b || crate::turn::on_one(body, a, b) {
        return true;
    }
    let (Some(f), Some(g)) = (body.face(a), body.face(b)) else {
        return false;
    };
    // each face within the tolerance of the other's plane all over, not at its corners alone: a half disc
    // hinged on its diameter has both its corners on the plane it leans from
    let tol = body.resolution().approx().mm();
    let mut over = |f: scx_brep::Face<'_>, g: scx_brep::Face<'_>| {
        let (Surface::Plane(p), Surface::Plane(q)) = (f.surface(), g.surface()) else {
            return false;
        };
        boxes
            .entry(g.id())
            .or_insert_with(|| g.bounding_box())
            .is_some_and(|within| height_over(p, q, &within) <= tol)
    };
    over(f, g) && over(g, f)
}

/// At least how far any point of the plane `q` inside the box `within` is from the plane `p`, in enclosed
/// arithmetic. Told from the two planes as they are stored, no anchor chosen from a loop: a vertex may
/// stand off both.
///
/// `p`'s normal is some multiple of `q`'s and a rest, and a point of `q` has no height over `q`'s own origin
/// along `q`'s normal: its height over `p` is that origin's, and its way from there along the rest.
fn height_over(p: &Plane, q: &Plane, within: &Extent3d) -> f64 {
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| {
        let [ax, ay, az] = a;
        let [bx, by, bz] = b;
        ax.mul_ulp(bx)
            .add_ulp(ay.mul_ulp(by))
            .add_ulp(az.mul_ulp(bz))
    };
    let (up, other) = (Vec3::from(p.frame().z()), Vec3::from(q.frame().z()));
    let (base, origin) = (p.frame().origin(), q.frame().origin());
    let (lo, hi) = (within.min(), within.max());
    let along = Ivl::from(up.dot(other));
    let rest = [(up.x, other.x), (up.y, other.y), (up.z, other.z)]
        .map(|(n, m)| Ivl::from(n).sub_ulp(along.mul_ulp(Ivl::from(m))));
    let from = [(origin.x, base.x), (origin.y, base.y), (origin.z, base.z)]
        .map(|(to, at)| Ivl::difference(to, at));
    let reach = [
        (lo.x, hi.x, origin.x),
        (lo.y, hi.y, origin.y),
        (lo.z, hi.z, origin.z),
    ]
    .map(|(lo, hi, at)| Ivl::new(lo, hi).sub_ulp(Ivl::from(at)));
    let normal = [up.x, up.y, up.z].map(Ivl::from);
    let high = dot(from, normal).add_ulp(dot(reach, rest));
    high.div_ulp(dot(normal, normal).sqrt_ulp()).mag()
}

/// The walk from the piece `e` past its end `v`, on to the next piece where nothing parts the two but edges
/// `seam` holds for, of the faces they lie on: the only other edge there, on the same supports, going on
/// from it. It ends before a piece `until` holds for.
///
/// One unit of work for each edge at each vertex it comes to, taken before they are read, and the stop flag
/// asked there.
///
/// # Errors
///
/// A spent budget and a stop.
fn pieces(
    body: &Brep,
    (e, v): (EdgeId, VertexId),
    mut seam: impl FnMut(&Brep, EdgeId) -> bool,
    until: impl Fn(EdgeId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pieces, PlanError> {
    let faces_of = |x: EdgeId| -> Vec<FaceId> {
        let mut all: Vec<FaceId> = body
            .edge(x)
            .map_or_else(Vec::new, |g| g.fins().map(|f| f.face).collect());
        all.sort_unstable();
        all
    };
    let (mut at, mut seen) = ((e, v), BTreeSet::from([e]));
    let (mut closed, mut on) = (false, false);
    loop {
        let (x, v) = at;
        stop.check()?;
        let here = body.vertex(v).map_or(0, |v| v.edges().count());
        budget.charge(here as u64)?;
        let own = faces_of(x);
        // the faces of the seams there: each parts one support in two
        let (mut parted, mut rest) = (BTreeSet::new(), Vec::new());
        let around = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
        for o in around.filter(|o| o.id() != x) {
            if matches!(o.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let of = faces_of(o.id());
            if of.iter().any(|f| own.contains(f)) && seam(body, o.id()) {
                parted.extend(of);
            } else {
                rest.push(o.id());
            }
        }
        let ([next], false) = (&rest[..], parted.is_empty()) else {
            break;
        };
        let to = faces_of(*next);
        let kept = own.len() == to.len()
            && to.iter().all(|f| own.contains(f) || parted.contains(f))
            && own.iter().all(|f| to.contains(f) || parted.contains(f));
        if !kept || !crate::plan::continues_at(body, x, *next, v) {
            break;
        }
        closed = seen.contains(next);
        on = until(*next);
        let far = body
            .edge(*next)
            .and_then(|n| n.ends().into_iter().find(|&w| w != v));
        let (false, false, Some(far)) = (closed, on, far) else {
            closed |= far.is_none();
            break;
        };
        seen.insert(*next);
        at = (*next, far);
    }
    Ok(Pieces {
        at,
        all: seen,
        closed,
        on,
    })
}

/// Where a round comes down on the faces of its edge ([`End::wide`]).
enum Wide {
    /// On both.
    Within,
    /// Past the far side of this one.
    Past(FaceId),
    /// Past some corners of a face only: not read.
    Unread,
}

/// The end `v` of the picked edge `e`, being read.
struct End<'a> {
    body: &'a Brep,
    e: EdgeId,
    v: VertexId,
    ask: &'a BlendAsk,
    /// Whether a round wider than its face keeps the face's far edge.
    keeps: bool,
    direction: Vec3,
}

impl End<'_> {
    /// Where a chamfer ends on faces that carry both its own on, tangent, and bend away from it
    /// ([`crate::free_cap::FallsAway`]: the rounds at the foot of a leaning post, or at a pocket's rim): the
    /// first of them. The two meet in one edge at the end, and the rule before D166 ran on over them (row
    /// `PF12587`). A round ends there by every style. Where a corner's face lies between the two, as at the foot
    /// of a post whose walls are upright, a run-on would have to take that face whole, which is not built: there
    /// a chamfer ends flat by every style too, as before.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    // perf: PF12587: a chamfer's end where four edges meet alone; each face's foot at one vertex
    fn over_foot(
        &self,
        faces: [FaceId; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Foot>, PlanError> {
        let (body, e, v) = (self.body, self.e, self.v);
        if self.ask.section != Section::Chord || matches!(self.ask.size, Size::Law(_)) {
            return Ok(None);
        }
        // the upright, its faces' two side edges and the one the faces beyond meet in
        let mut pay = || -> Result<(), PlanError> {
            stop.check().map_err(|_| PlanError::Stopped)?;
            budget.charge(1).map_err(PlanError::Exhausted)
        };
        let mut around = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
        let (mut star, mut beyond) = (0, None::<FaceId>);
        loop {
            pay()?;
            let Some(o) = around.next() else {
                break;
            };
            star += 1;
            if star > 4 {
                return Ok(None);
            }
            if o.id() == e {
                continue;
            }
            for fin in o.fins() {
                pay()?;
                if !faces.contains(&fin.face) {
                    beyond = Some(beyond.map_or(fin.face, |f| f.min(fin.face)));
                }
            }
        }
        let (4, Some(face)) = (star, beyond) else {
            return Ok(None);
        };
        let size = self.ask.size.scale().mm();
        let Character::Sharp(bend) = crate::plan::character(body, e, size, budget, stop)? else {
            return Ok(None);
        };
        let sized = |wedge| {
            let at = self.ask.size.at_wedge(e, faces, wedge, self.ask.section);
            at.ok().map(|w| w.setbacks)
        };
        let at = crate::free_cap::FallsAway::at(body, (v, e, bend), faces, sized, budget, stop)
            .map_err(|halt| match halt {
                Halt::Exhausted(x) => PlanError::Exhausted(x),
                Halt::Stopped => PlanError::Stopped,
            })?;
        // over side edges that curve the cut on over the rounds is not built (row `PF13441`)
        Ok(at.filter(|at| !at.bent).map(|at| Foot {
            face,
            normal: at.normal(),
            under: None,
        }))
    }

    /// Where a blend ends under an overhang whose underside rises from the end by more than the tangency
    /// ([`crate::free_cap::under_rising`], row `PF13257`): the underside.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop, or an edge that can't be read.
    fn under_overhang(
        &self,
        faces: [FaceId; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Foot>, PlanError> {
        let (body, e, v) = (self.body, self.e, self.v);
        // a unit before each edge of the star is asked for, the end of them included
        let mut star = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
        loop {
            #[cfg(test)]
            crate::trace::sets_the_stop(stop, budget.used());
            stop.check().map_err(|_| PlanError::Stopped)?;
            budget.charge(1).map_err(PlanError::Exhausted)?;
            if star.next().is_none() {
                break;
            }
        }
        let others = crate::plan::others_at(body, v, &[(e, Reach::of_ask(self.ask))])?;
        if others.len() != 3 {
            return Ok(None);
        }
        let size = self.ask.size.scale().mm();
        let Character::Sharp(bend) = crate::plan::character(body, e, size, budget, stop)? else {
            return Ok(None);
        };
        let at = (v, e, bend);
        let found = crate::free_cap::under_rising(body, at, &others, faces, budget, stop)?;
        let Some((face, on)) = found else {
            return Ok(None);
        };
        let sides = crate::plan::same_sides(body, v, e, &others, bend, size, budget, stop)?;
        let cliffs = (sides.value).is_some_and(|s| s.sides.iter().all(|&(_, same)| !same));
        Ok(cliffs.then_some(Foot {
            face,
            normal: on.out,
            under: Some(Under {
                end: on.face,
                left: match bend {
                    Bend::Concave => LeftUnderRise::Ledge,
                    Bend::Convex => LeftUnderRise::Lip,
                },
            }),
        }))
    }

    fn read(
        &self,
        boxes: &mut Boxes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(EndsNow, EndChoice, OldRule), PlanError> {
        let (body, e, v) = (self.body, self.e, self.v);
        let same = OldRule::Is(EndStyle::Square);
        // a collapsed edge, as in a setback's cusp, lies in one face but is no sheet's border
        let others: Vec<EdgeId> = body.vertex(v).map_or_else(Vec::new, |x| {
            x.edges()
                .filter(|o| !matches!(o.shape(), EdgeShape::Collapsed))
                .map(scx_brep::Edge::id)
                .filter(|&o| o != e)
                .collect()
        });
        let faces_of = |x: EdgeId| -> Vec<FaceId> {
            body.edge(x)
                .map_or_else(Vec::new, |g| g.fins().map(|f| f.face).collect())
        };
        let own = faces_of(e);
        let across: Vec<FaceId> = {
            let mut all: Vec<FaceId> = others.iter().flat_map(|&o| faces_of(o)).collect();
            all.retain(|f| !own.contains(f));
            all.sort_unstable();
            all.dedup();
            all
        };
        let plane = match across[..] {
            [f] => body.face(f).and_then(|f| match f.surface() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            }),
            _ => None,
        };
        if own.len() != 2 || others.iter().any(|&o| faces_of(o).len() == 1) {
            return Ok((
                EndsNow::OnFace { plane },
                EndChoice::None(NoChoice::SheetEdge),
                same,
            ));
        }
        let beside: Vec<EdgeId> = others
            .iter()
            .copied()
            .filter(|&o| faces_of(o).iter().any(|f| own.contains(f)))
            .collect();
        let size = self.ask.size.scale().mm();
        let (goes_on, turned): (Vec<EdgeId>, Vec<EdgeId>) = beside
            .iter()
            .copied()
            .partition(|&o| crate::plan::continues_at(body, e, o, v));
        if !goes_on.is_empty() {
            let Character::Sharp(mine) = crate::plan::character(body, e, size, budget, stop)?
            else {
                return Ok((EndsNow::OnFace { plane }, EndChoice::Offered, same));
            };
            let square = self.capped(&others, mine, size, budget, stop)?;
            if !square {
                return Ok((EndsNow::OnFace { plane }, EndChoice::Offered, same));
            }
            let old = match self.old_rule(&goes_on, mine, boxes, budget, stop)? {
                // the old run-on of a bent edge, or beside a bent face, followed the faces: no style
                // gives that, and a straight one is not built there (row `PF9507`)
                OldRule::Is(EndStyle::RunOn)
                | OldRule::NoEquivalent {
                    nearest: EndStyle::RunOn,
                } if !self.flat_pick() => OldRule::NoEquivalent {
                    nearest: EndStyle::Square,
                },
                old => old,
            };
            return Ok((EndsNow::Square, EndChoice::Offered, old));
        }
        // an edge past two faces that continue both of the blend's caps it too (row PF11307)
        if others
            .iter()
            .any(|&o| crate::plan::continues_at(body, e, o, v))
            && let Character::Sharp(mine) = crate::plan::character(body, e, size, budget, stop)?
            && self.capped(&others, mine, size, budget, stop)?
        {
            return Ok((EndsNow::Square, EndChoice::Offered, same));
        }
        // a side that turns out goes to the far side of the edge's line from its face
        let at = self.at()?;
        let reading =
            crate::chain::read(body, e, at, budget, stop).map_err(|cause| not_read(e, cause))?;
        let mut out = false;
        for (f, into) in reading.faces.iter().zip(reading.into) {
            for &o in turned.iter().filter(|&&o| faces_of(o).contains(f)) {
                let way = crate::runout::leaving(body, o, v).ok_or(PlanError::Read {
                    edge: o,
                    cause: crate::TraceError::NoEdge { edge: o },
                })?;
                out |= way.dot(into) < 0.0;
            }
        }
        let choice = if out {
            EndChoice::Offered
        } else {
            EndChoice::None(NoChoice::EndsOnFace)
        };
        Ok((EndsNow::OnFace { plane }, choice, same))
    }

    /// Whether a blend of an edge that bends as `mine` stops square at the end, as the corner reads
    /// it ([`crate::plan::at_smooth`]).
    fn capped(
        &self,
        others: &[EdgeId],
        mine: Bend,
        size: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, PlanError> {
        let bend_of = std::iter::once((self.e, mine)).collect();
        let earlier = Earlier {
            stops: true,
            ..Earlier::default()
        };
        let found = crate::plan::at_smooth(
            self.body,
            self.v,
            self.e,
            others,
            (size, Reach::of_ask(self.ask)),
            (&bend_of, earlier),
            budget,
            stop,
        )?;
        Ok(found.value.is_some())
    }

    /// The edge's parameter at the end.
    fn at(&self) -> Result<f64, PlanError> {
        let lost = || PlanError::Read {
            edge: self.e,
            cause: crate::TraceError::NoEdge { edge: self.e },
        };
        let edge = self.body.edge(self.e).ok_or_else(lost)?;
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            return Err(lost());
        };
        Ok(if edge.start().id() == self.v {
            interval.min()
        } else {
            interval.max()
        })
    }

    /// What the rule before D166 did at this square end: the blend ran on where each edge that
    /// goes on leaves the part to it ([`crate::plan::run_on_leaves`], the pin's
    /// `run_on_leaves_the_part`), and stopped square otherwise. A round wider than its face stopped
    /// square too, but beside a curved side with the face's far edge not kept.
    fn old_rule(
        &self,
        goes_on: &[EdgeId],
        mine: Bend,
        boxes: &mut Boxes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OldRule, PlanError> {
        let (body, e, v) = (self.body, self.e, self.v);
        let reach = Reach::of_ask(self.ask);
        let mut leaves = true;
        for &o in goes_on {
            leaves &= crate::plan::run_on_leaves(
                body,
                v,
                e,
                o,
                (reach, crate::earlier_cut::CutEdges::none()),
                budget,
                stop,
            )?;
        }
        let style = |on: bool| {
            if on {
                EndStyle::RunOn
            } else {
                EndStyle::Square
            }
        };
        let wide = match self.wide(goes_on, boxes, budget, stop)? {
            Wide::Past(_) => mine == Bend::Convex,
            Wide::Within => false,
            Wide::Unread => return Ok(OldRule::Unknown),
        };
        if !wide {
            return Ok(OldRule::Is(style(leaves)));
        }
        // stopped, on the far edge kept or, beside a straight side, rolled past it alike
        if self.keeps || goes_on.iter().all(|&o| self.straight(o)) {
            return Ok(OldRule::Is(EndStyle::Square));
        }
        Ok(OldRule::Is(style(leaves)))
    }

    fn straight(&self, o: EdgeId) -> bool {
        self.body.edge(o).is_some_and(|x| {
            matches!(
                x.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
    }

    /// Whether the picked edge is a straight one between two faces that are planes, or nets, which a
    /// run-on reads as planes or refuses ([`crate::straight_on`]).
    fn flat_pick(&self) -> bool {
        let tol = self.body.resolution().approx().mm();
        crate::carry_on::straight(self.body, self.e, tol).is_some_and(|(_, _, faces)| {
            faces.iter().all(|&f| {
                self.body
                    .face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Nurbs(_)))
            })
        })
    }

    /// The face of the edge past whose far side the round of a constant radius comes down, if one:
    /// its contact lies further in than every corner of the face, those of the edges that go on at either
    /// end aside. Every other section keeps no far edge.
    fn wide(
        &self,
        goes_on: &[EdgeId],
        boxes: &mut Boxes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Wide, PlanError> {
        let (Section::Circle, Size::Radius(r)) = (self.ask.section, &self.ask.size) else {
            return Ok(Wide::Within);
        };
        let (body, e) = (self.body, self.e);
        let reading = crate::chain::read(body, e, self.at()?, budget, stop)
            .map_err(|cause| not_read(e, cause))?;
        let [a, b] = reading.into;
        // the contact's distance: r over the tangent of half the angle between the faces
        let foot = r.mm() * (a + b).length() / (a - b).length();
        let Some(at) = body.vertex(self.v).map(scx_brep::Vertex::point) else {
            return Ok(Wide::Unread);
        };
        let tol = body.resolution().zone().mm();
        // a side that goes on from either end comes in from the edge itself: from the last piece of the
        // edge where a seam of the face beside it parts it, whichever of the pieces are picked, together
        // or each by itself
        let mut on: BTreeSet<EdgeId> = goes_on.iter().copied().collect();
        for v in body.edge(e).into_iter().flat_map(|x| x.ends().to_vec()) {
            let run = pieces(
                body,
                (e, v),
                |b, o| one_surface(b, o, boxes),
                |_| false,
                budget,
                stop,
            )?;
            let (last, end) = run.at;
            on.extend(run.all);
            let next = body
                .vertex(end)
                .into_iter()
                .flat_map(scx_brep::Vertex::edges);
            on.extend(
                next.map(scx_brep::Edge::id)
                    .filter(|&o| o != last && crate::plan::continues_at(body, last, o, end)),
            );
        }
        let mut wide = Wide::Within;
        for (&f, into) in reading.faces.iter().zip([a, b]) {
            let Some(face) = body.face(f) else {
                return Ok(Wide::Unread);
            };
            let (mut within, mut past) = (false, false);
            let around = face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(scx_brep::Use::edge);
            for x in around {
                if x.id() == e || on.contains(&x.id()) {
                    continue;
                }
                for p in x.ends().iter().filter_map(|&v| body.vertex(v)) {
                    let next = p.edges().any(|o| o.id() == e || on.contains(&o.id()));
                    let d = (p.point() - at).dot(into);
                    if next || d <= tol {
                        continue;
                    }
                    within |= d < foot - tol;
                    past |= d >= foot - tol;
                }
            }
            match (within, past) {
                (true, false) => wide = Wide::Past(f),
                (true, true) => return Ok(Wide::Unread),
                _ => {}
            }
        }
        Ok(wide)
    }
}

/// Refuses a round asked to stop at the end of its edge that rolls past the far side of a face, beside a
/// side that goes on straight, where geometry promotion is off and a support of it is a net
/// ([`RollWhy::TracedWall`]). Off planes such a round is built as the rule before D166 builds it, and
/// that one ran on: silently, where
/// the side turns in by some degrees (row `PF10122`, still so where no style is asked).
///
/// # Errors
///
/// That refusal; a spent budget, a stop, or an end that can't be read.
pub(crate) fn refuse_wide_on_nets(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let net = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let picked = first_asks(asks);
    if opts.edge_overflow == EdgeOverflow::KeepEdges && picked.len() == 1 {
        return Ok(());
    }
    let mut boxes = Boxes::new();
    for place in places(body, &picked, budget, stop)? {
        let (e, v) = place.at;
        if !place.read || !place.faces.iter().any(net) {
            continue;
        }
        let end = End {
            body,
            e,
            v,
            ask: place.ask,
            keeps: false,
            direction: place.direction,
        };
        let goes_on: Vec<EdgeId> = body.vertex(v).map_or_else(Vec::new, |x| {
            x.edges()
                .map(scx_brep::Edge::id)
                .filter(|&o| o != e && crate::plan::continues_at(body, e, o, v))
                .collect()
        });
        if goes_on.is_empty() || !goes_on.iter().all(|&o| end.straight(o)) {
            continue;
        }
        if let Wide::Past(face) = end
            .wide(&goes_on, &mut boxes, budget, stop)
            .map_err(InsertError::Plan)?
        {
            return Err(InsertError::Unrolled {
                overflow: Box::new(crate::plan::Overflow::Off {
                    chain: 0,
                    edge: e,
                    face,
                }),
                why: RollWhy::TracedWall { face },
            });
        }
    }
    Ok(())
}

/// Refuses a lone round that stops square where its edge goes on, asked to keep a far edge of its faces
/// ([`EdgeOverflow::KeepEdges`]) and rolled past it in `made`: the rule before D166 rolls past there, as a
/// round with no such end does; a stop asked by name keeps the edge or says that it does not.
///
/// # Errors
///
/// [`RollWhy::FarEdge`], a spent budget and a stop.
// perf: a lone round with such an end alone: its two faces' edges, by arithmetic on lines and circles
pub(crate) fn keeps_far_edge(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    made: &[crate::insert::MadeFace],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let [ask] = asks else { return Ok(()) };
    let &[e] = ask.edges.as_slice() else {
        return Ok(());
    };
    let goes_on = || {
        body.edge(e).is_some_and(|x| {
            x.ends()
                .into_iter()
                .any(|v| crate::plan::runs_on_beside(body, e, v))
        })
    };
    if opts.edge_overflow != EdgeOverflow::KeepEdges
        || ask.section != Section::Circle
        || !goes_on()
        || made
            .iter()
            .any(|m| matches!(m.blend, crate::insert::MadeBlend::OnEdge(_)))
    {
        return Ok(());
    }
    let Some(far) = crate::outline::passed_by_round(body, ask, e, budget, stop)? else {
        return Ok(());
    };
    // a foot is not rolled past in silence: what was not kept of one is said by the blend's warnings
    if !far.outer {
        return Ok(());
    }
    let face = body
        .edge(e)
        .into_iter()
        .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
        .find(|f| {
            body.edge(far.edge)
                .is_some_and(|x| x.fins().any(|o| o.face == *f))
        });
    let Some(face) = face else { return Ok(()) };
    Err(InsertError::Unrolled {
        overflow: Box::new(crate::plan::Overflow::Off {
            chain: 0,
            edge: e,
            face,
        }),
        why: RollWhy::FarEdge { edge: far.edge },
    })
}

/// The warning of a blend asked to run on by [`BlendOptions::ends`] none of whose `ends` has a
/// choice.
pub(crate) fn unchanged(
    asks: &[BlendAsk],
    opts: &BlendOptions,
    ends: &[(BlendEnd, EndStyle)],
) -> Option<Warning> {
    let none = |x: &BlendEnd| x.choice.settled();
    if opts.ends != EndStyle::RunOn || !ends.iter().all(|(x, _)| none(x)) {
        return None;
    }
    let edge = asks.iter().flat_map(|a| a.edges.iter().copied()).min()?;
    Some(Warning {
        entity: Entity::Edge(edge),
        kind: WarningKind::RunOnChangedNothing,
    })
}

/// The faces of `made` on the picked `edge`.
fn made_on(made: &[crate::MadeFace], edge: EdgeId) -> Vec<FaceId> {
    let on = made.iter().filter(|m| m.edge == edge);
    on.map(|m| m.face).collect()
}

/// The record of each of `ends` as built, `made` the faces the blend made.
pub(crate) fn records(ends: Vec<(BlendEnd, EndStyle)>, made: &[crate::MadeFace]) -> Vec<EndRecord> {
    ends.into_iter()
        .map(|(x, style)| EndRecord {
            made: made_on(made, x.edge),
            edge: x.edge,
            vertex: x.vertex,
            station: x.point,
            direction: x.direction,
            faces: x.faces,
            style,
            default: Some(x.default),
        })
        .collect()
}

/// The records of the ends of a blend all of whose ends keep the rule before D166. It is read off the
/// body's edges alone and refuses nothing: none where a pick is not told.
pub(crate) fn records_as_before(
    body: &Brep,
    asks: &[BlendAsk],
    made: &[crate::MadeFace],
    stop: &Stop,
) -> Vec<EndRecord> {
    // perf: the walk over the seams an edge is parted by, on no budget: the blend is built
    let places =
        places(body, &first_asks(asks), &mut Budget::unlimited(), stop).unwrap_or_default();
    places
        .into_iter()
        .map(|x| EndRecord {
            made: made_on(made, x.picked),
            edge: x.picked,
            vertex: x.at.1,
            station: x.point,
            direction: x.direction,
            faces: x.faces,
            style: EndStyle::AsBefore,
            default: None,
        })
        .collect()
}

/// Whether every end of a blend keeps the rule before D166, by the style each of `ends` has and not by one
/// no end takes, so that it is that rule's blend. An end without a choice is the same by every rule, and
/// goes by the others. With no end at all it is by the style asked for the whole.
pub(crate) fn all_as_before(opts: &BlendOptions, ends: &[(BlendEnd, EndStyle)]) -> bool {
    let free = |x: &BlendEnd| x.choice.settled();
    let mut choosing = ends
        .iter()
        .filter(|(x, s)| !s.stops() || !free(x))
        .peekable();
    if choosing.peek().is_none() {
        return !opts.ends.stops() && ends.iter().all(|(_, s)| !s.stops());
    }
    choosing.all(|(_, s)| !s.stops())
}

/// How each of `ends` is built, in their order, some of them by the new styles: one that keeps the rule
/// before D166 by the style that gives what that rule did there.
///
/// # Errors
///
/// [`EndAtWhy::RuleBefore`] naming the end where neither gives it.
pub(crate) fn built(
    ends: &[(BlendEnd, EndStyle)],
) -> Result<Vec<(BlendEnd, EndStyle)>, InsertError> {
    let how = |(end, style): &(BlendEnd, EndStyle)| {
        let style = match (style, &end.choice, end.old_rule) {
            (EndStyle::Square | EndStyle::RunOn, ..) => *style,
            // every rule ends on the faces there
            (EndStyle::AsBefore, choice, _) if choice.settled() => EndStyle::Square,
            (EndStyle::AsBefore, ..) if end.capped == Capped::Yes => EndStyle::RunOn,
            (EndStyle::AsBefore, ..) if end.capped == Capped::BesidePick => EndStyle::Square,
            (EndStyle::AsBefore, _, OldRule::Is(style)) => style,
            (EndStyle::AsBefore, _, rule) => {
                return Err(InsertError::EndStyle {
                    edge: end.edge,
                    vertex: end.vertex,
                    why: EndAtWhy::RuleBefore(rule),
                });
            }
        };
        Ok((end.clone(), style))
    };
    ends.iter().map(how).collect()
}

/// `cause` met reading the faces at an end of `e`: a spent budget and a stop are the operation's own.
fn not_read(e: EdgeId, cause: crate::TraceError) -> PlanError {
    match cause {
        crate::TraceError::Exhausted(x) => PlanError::Exhausted(x),
        crate::TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    }
}

/// `own` in the order [`own_style`] looks in, by edge and vertex, each end once: of an end listed again the first
/// style stands. Asked once wherever a list comes in from outside or is made, before anything looks in it; a
/// list in order already is only read.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each end read, and for each a sort may move, once for each halving.
pub(crate) fn in_order<'a>(
    own: &'a [EndAt],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cow<'a, [EndAt]>, Halt> {
    let mut last = None;
    let mut ordered = true;
    for x in own {
        pay(budget, stop)?;
        ordered = last.is_none_or(|was| was < end_key(x));
        if !ordered {
            break;
        }
        last = Some(end_key(x));
    }
    if ordered {
        return Ok(Cow::Borrowed(own));
    }
    let n = own.len() as u64;
    let moves = n.saturating_mul(u64::from(n.ilog2()) + 1);
    stop.check().map_err(|_| Halt::Stopped)?;
    budget.charge(moves).map_err(Halt::Exhausted)?;
    let mut out = own.to_vec();
    // stable: the first of an end's styles stays the first
    out.sort_by_key(end_key);
    out.dedup_by_key(|x| end_key(x));
    Ok(Cow::Owned(out))
}

const fn end_key(x: &EndAt) -> (EdgeId, VertexId) {
    (x.edge, x.vertex)
}

/// Whether `own` is as [`in_order`] leaves it.
pub(crate) fn is_in_order(own: &[EndAt]) -> bool {
    own.is_sorted_by(|a, b| end_key(a) < end_key(b))
}

/// The style `own` has for an end of its own, its edge and its vertex: `own` as [`in_order`] leaves it, so that
/// many such ends are not each looked for among all.
pub(crate) fn own_style(own: &[EndAt], at: (EdgeId, VertexId)) -> Option<EndStyle> {
    let i = own.binary_search_by_key(&at, end_key).ok()?;
    own.get(i).map(|x| x.style)
}

/// The style asked at each end of the blend of `asks`, or the refusal of a style that can't be
/// asked there, before anything is built.
pub(crate) fn asked(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    openings: Openings,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(BlendEnd, EndStyle)>, InsertError> {
    let ends = match ends_of(body, asks, opts, openings, budget, cx) {
        // with no style asked the blend itself says what is wrong with the request
        Err(e)
            if opts.end_at.is_empty()
                && opts.ends == EndStyle::Square
                && !matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) =>
        {
            return Ok(Vec::new());
        }
        Err(InsertError::Plan(PlanError::Exhausted(x))) => return Err(x.into()),
        ends => ends?,
    };
    for (k, pick) in opts.end_at.iter().enumerate() {
        let refuse = |why| {
            Err(InsertError::EndStyle {
                edge: pick.edge,
                vertex: pick.vertex,
                why,
            })
        };
        let same = |p: &EndAt| (p.edge, p.vertex) == (pick.edge, pick.vertex);
        if opts.end_at.iter().take(k).any(same) {
            return refuse(EndAtWhy::Twice);
        }
        let Some(edge) = body
            .edge(pick.edge)
            .filter(|_| asks.iter().any(|a| a.edges.contains(&pick.edge)))
        else {
            return refuse(EndAtWhy::NotPicked);
        };
        if edge.start().id() == edge.end().id() {
            return refuse(EndAtWhy::Closed);
        }
        let Some(end) = ends
            .iter()
            .find(|x| (x.edge, x.vertex) == (pick.edge, pick.vertex))
        else {
            return refuse(EndAtWhy::NotAnEnd);
        };
        if pick.style == EndStyle::RunOn
            && let EndChoice::None(why) = end.choice
        {
            return refuse(EndAtWhy::NoChoice(why));
        }
    }
    let styled: Vec<(BlendEnd, EndStyle)> = ends
        .into_iter()
        .map(|x| {
            let pick = opts
                .end_at
                .iter()
                .find(|p| (p.edge, p.vertex) == (x.edge, x.vertex));
            let style = match (pick, &x.choice) {
                (Some(p), _) => p.style,
                // nothing there to run on into: the blend ends on the faces, as it does by every style
                (None, choice) if opts.ends == EndStyle::RunOn && choice.settled() => {
                    EndStyle::Square
                }
                (None, _) => opts.ends,
            };
            (x, style)
        })
        .collect();
    for (end, style) in &styled {
        let why = match (style, &end.choice) {
            (EndStyle::RunOn, EndChoice::Unread(why)) => EndAtWhy::Unread(why.clone()),
            (EndStyle::RunOn, EndChoice::None(why)) => EndAtWhy::NoChoice(*why),
            _ => continue,
        };
        return Err(InsertError::EndStyle {
            edge: end.edge,
            vertex: end.vertex,
            why,
        });
    }
    Ok(styled)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    #[test]
    fn the_first_pick_of_an_edge_decides_its_ends_in_edge_order() {
        let edges = |ids: &[u32]| ids.iter().copied().map(EdgeId::from_raw).collect();
        let ask = |ids: &[u32], radius| BlendAsk {
            edges: edges(ids),
            size: Size::Radius(Length::from_mm(radius)),
            section: Section::Circle,
        };
        let asks = [ask(&[7, 2, 7], 1.0), ask(&[5, 2], 2.0)];
        let picked = first_asks(&asks);
        assert_eq!(
            picked.keys().copied().collect::<Vec<_>>(),
            edges(&[2, 5, 7])
        );
        assert_eq!(
            picked.values().copied().collect::<Vec<_>>(),
            [&asks[0], &asks[1], &asks[0]]
        );
    }

    fn prism(corners: &[[f64; 2]], frame: &Frame, high: f64) -> Brep {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let at = |k: usize| {
            let [x, y] = corners[k % corners.len()];
            Point2::new(x, y)
        };
        let outer = (0..corners.len()).map(|k| Segment::line(at(k), at(k + 1)));
        let region = Region::new(outer.collect(), Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(high));
        scx_make::extrude(&region, frame, span, &mut cx)
            .unwrap()
            .body
    }

    /// A drum of radius 5 with half its top cut down aslant from the top's diameter: the two halves of the top
    /// meet there, and one has that diameter's ends for its only corners, both on both planes: they are not one surface. A top
    /// parted by nothing but a line is.
    #[test]
    fn two_planes_hinged_on_a_diameter_are_two_surfaces() {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let drum = scx_make::cylinder(
            &Frame::WORLD,
            Length::from_mm(5.0),
            Length::from_mm(10.0),
            &mut cx,
        )
        .unwrap()
        .body;
        // x and z of what goes: over the line from the diameter down to the side
        let up = Frame::new(Point3::new(0.0, 20.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        let wedge = prism(
            &[[0.0, 10.0], [8.0, 7.0], [8.0, 12.0], [0.0, 12.0]],
            &up,
            40.0,
        );
        let cut = boolean(&drum, &wedge, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let hinge = |e: &scx_brep::Edge<'_>| {
            let planes = e.fins().filter(|f| {
                let on = cut.face(f.face).map(scx_brep::Face::surface);
                matches!(on, Some(Surface::Plane(_)))
            });
            planes.count() == 2
        };
        let hinges: Vec<EdgeId> = cut.edges().filter(hinge).map(scx_brep::Edge::id).collect();
        let &[e] = hinges.as_slice() else {
            panic!("{hinges:?}");
        };
        let faces: Vec<FaceId> = cut.edge(e).unwrap().fins().map(|f| f.face).collect();
        let corners = |f: &FaceId| -> usize {
            let uses = cut.face(*f).unwrap().uses();
            uses.flat_map(|u| u.edge().ends())
                .collect::<BTreeSet<VertexId>>()
                .len()
        };
        // the half with no other corner; the drum's seam ends on the other
        assert_eq!(faces.iter().map(corners).min(), Some(2));
        assert!(!one_surface(&cut, e, &mut Boxes::new()));
    }

    /// The edges that meet at an end are paid for one by one as they are read: where many lines run out from a
    /// block's corner over its top, a short grant ends the count and a stop is heard within it.
    #[test]
    fn the_edges_at_an_end_are_paid_for_as_they_are_read() {
        use scx_curve::Line;
        let doc = Document::default();
        let block = prism(
            &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
            &Frame::WORLD,
            10.0,
        );
        let corner = Point3::new(0.0, 0.0, 10.0);
        let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 9.0);
        let top = block.faces().find(top).unwrap().id();
        for lines in [16_u32, 64, 256] {
            let cuts: Vec<scx_boolean::Cut> = (0..lines)
                .map(|i| {
                    let turn = core::f64::consts::FRAC_PI_2 * (f64::from(i) + 0.4);
                    let (y, x) = scx_num::fmath::sin_cos(turn / f64::from(lines));
                    let line = Line::new(corner, Vec3::new(x, y, 0.0)).unwrap();
                    let over = scx_num::extent1d::Extent1d::new(0.0, 20.0).unwrap();
                    scx_boolean::Cut::over(Curve::Line(line), over)
                })
                .collect();
            let mut plain = PlainCx::new();
            let made = scx_boolean::imprint_curves(&block, top, &cuts, &mut plain.cx(&doc));
            let b = made.unwrap().done.body;
            let at = |v: &scx_brep::Vertex<'_>| (v.point() - corner).length() < 1e-9;
            let v = b.vertices().find(at).unwrap();
            assert_eq!(v.edges().count(), lines as usize + 3);
            let down = |e: &scx_brep::Edge<'_>| e.start().point().z.min(e.end().point().z) < 1.0;
            let e = v.edges().find(down).unwrap();
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let faces = <[FaceId; 2]>::try_from(faces).unwrap();
            let ask = BlendAsk {
                edges: vec![e.id()],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            };
            let end = End {
                body: &b,
                e: e.id(),
                v: v.id(),
                ask: &ask,
                keeps: false,
                direction: Vec3::ZERO,
            };
            let read = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let got = end.under_overhang(faces, &mut budget, stop);
                (got, budget.used())
            };
            // a unit for each edge, and one for their end
            let work = u64::from(lines) + 4;
            let (got, used) = read(u64::MAX, &Stop::new());
            assert!(got.unwrap().is_none());
            assert_eq!(used, work);
            assert!(read(work, &Stop::new()).0.is_ok());
            let set = Stop::new();
            set.set();
            assert!(matches!(read(work, &set), (Err(PlanError::Stopped), 0)));
            for units in [0, work / 2, work - 1] {
                let short = read(units, &Stop::new()).0;
                assert!(matches!(short, Err(PlanError::Exhausted(_))), "{units}");
                let (got, used) = crate::trace::stops_after(units, |stop| read(u64::MAX, stop));
                assert!(matches!(got, Err(PlanError::Stopped)), "{units}");
                assert_eq!(used, units);
            }
        }
    }

    /// A wall parted by a line, the planes of its two halves moved apart along their normal: one surface where
    /// they are within the tolerance of each other, two where not, wherever the loops start. The line and its
    /// ends stand half way between the planes, so a corner is no point of either: 0.75 of the zone apart
    /// each is 0.375 off, and the tolerance is half the zone.
    #[test]
    fn two_level_planes_are_told_by_the_planes_and_not_by_a_corner() {
        let doc = Document::default();
        let corners = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]];
        let b = prism(&corners, &Frame::WORLD, 1.0);
        let half = |x: f64| {
            let on = |f: &scx_brep::Face<'_>| {
                f.uses().all(|u| {
                    let p = u.edge().start().point();
                    p.y.abs() < 1e-9 && (p.x - x).abs() < 0.6
                })
            };
            b.faces().find(on).unwrap().id()
        };
        let halves = [half(0.5), half(1.5)];
        let line = b
            .edges()
            .find(|e| halves.iter().all(|h| e.fins().any(|f| f.face == *h)))
            .unwrap()
            .id();
        let zone = b.resolution().zone().mm();
        assert!((b.resolution().approx().mm() - 0.5 * zone).abs() < 1e-12 * zone);
        for (apart, one) in [(0.0, true), (0.25, true), (0.75, false), (-0.75, false)] {
            for turns in 0..4 {
                let mut d = b.edit();
                for (f, side) in halves.into_iter().zip([-0.5, 0.5]) {
                    let face = d.face_mut(f).unwrap();
                    let Surface::Plane(p) = &face.surface else {
                        panic!("no plane");
                    };
                    let (at, z) = (p.frame().origin(), Vec3::from(p.frame().z()));
                    let at = at + Vec3::Y * (side * apart * zone);
                    let frame = Frame::new(at, z, p.frame().x().as_vec()).unwrap();
                    face.surface = Surface::Plane(Plane::new(frame));
                    for l in &mut face.loops {
                        let n = l.uses.len();
                        l.uses.rotate_left(turns % n);
                    }
                }
                let moved = d.finish(&doc).unwrap().0;
                assert_eq!(
                    one_surface(&moved, line, &mut Boxes::new()),
                    one,
                    "{apart} zones, {turns}"
                );
            }
        }
    }

    /// An edge stored in 60 pieces, its wall parted at each: the walk along it takes in all of them, pays for
    /// each as it comes to it, and ends where the budget does or a stop is asked.
    #[test]
    fn the_walk_along_an_edge_in_many_pieces_pays_as_it_goes() {
        let n = 60_u32;
        let mut corners: Vec<[f64; 2]> = (0..=n).map(|k| [f64::from(k), 0.0]).collect();
        corners.extend([[f64::from(n), 10.0], [0.0, 10.0]]);
        let b = prism(&corners, &Frame::WORLD, 5.0);
        let from = Point3::new(0.0, 0.0, 5.0);
        let first = b
            .edges()
            .find(|e| {
                let [p, q] = [e.start().point(), e.end().point()];
                let to = Point3::new(1.0, 0.0, 5.0);
                p.distance(from).min(q.distance(from)) < 1e-9
                    && p.distance(to).min(q.distance(to)) < 1e-9
            })
            .unwrap();
        let on = [first.start(), first.end()]
            .into_iter()
            .find(|v| v.point().x > 0.5)
            .unwrap()
            .id();
        let walk = |budget: &mut Budget, stop: &Stop| {
            let mut boxes = Boxes::new();
            let seam = |b: &Brep, o| one_surface(b, o, &mut boxes);
            pieces(&b, (first.id(), on), seam, |_| false, budget, stop)
        };
        let mut whole = Budget::new(100_000);
        let run = walk(&mut whole, &Stop::new()).unwrap();
        assert_eq!(run.all.len(), n as usize);
        assert!(whole.used() >= u64::from(n));
        // enough for a tenth of it: no more than one step is begun past that
        let mut small = Budget::new(whole.used() / 10);
        assert!(matches!(
            walk(&mut small, &Stop::new()),
            Err(PlanError::Exhausted(_))
        ));
        assert!(small.used() <= whole.used() / 10 + 4, "{}", small.used());
        assert!(walk(&mut Budget::new(whole.used()), &Stop::new()).is_ok());
        assert!(walk(&mut Budget::new(whole.used() - 1), &Stop::new()).is_err());
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            walk(&mut Budget::unlimited(), &stop),
            Err(PlanError::Stopped)
        ));
    }
}
